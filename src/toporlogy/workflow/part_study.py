"""The dimensions of a CAD part as the variables of an optimization
(``docs/foundations/prereg/GP_G11c_parts_by_dimensions.md``).

    duty = Duty(held=("root",), cases={"pull": (("bore", (0.0, 0.0, -900.0)),)}, material=aluminium)
    s = PartStudy(design, duty, size=4.0, limits={"stress": 120.0, "frequency": 90.0})
    r = s.run({"thickness": 6.0})
    r.values, r.part, r.checked, r.history

The least mass of a part under limits: ``stress`` (von Mises, without the cells beside supports and loads),
``compliance`` (sum over the cases), ``frequency`` (none below), ``buckling`` (no factor below, one per case).

**A round.** The part is drawn and meshed. :func:`~toporlogy.workflow.cad_motion.motions` tells how its nodes move with
each dimension, and a :func:`~toporlogy.optimization.shape.shape_study` is improved in a few steps on this mesh, within
a range that is the *trust*. The part is drawn with what came out, meshed again, once with finer cells, and calculated.
If it is worth its promise, the round is taken and the trust grows; otherwise it is taken back and the trust is halved.
A round may end a little beyond a limit when the mass that it saves is worth more; the next one goes back to the limit,
and what the study returns is the lightest part that keeps all of them. So no number is believed that comes from a mesh
that was pulled along. What a coarse mesh or a p-norm gets wrong is corrected in the next round by the ratio of the two.

**A step** needs one solution with its derivatives and no more (``way="approximations"``): around the design the mass is
linear, and so is what a limit loses with a dimension; what it gains goes with the reciprocal of the dimension, as the
stiffness of a wall does. The best design of this small convex problem is the next place. Where the mesh cannot follow
it, the part is drawn there all the same. ``way="gcmma"`` moves the mesh in every trial instead: thin cells hold it back
to small steps, and with several dimensions it can creep along a limit and end before the optimum.

**The end** is not only that the mass stays: ``left`` is what the approximation still promises for moves of a twentieth
of the ranges, and the rounds go on while it promises more than ``enough``.

**The largest stress** of one mesh is worth little: twelve cells around a hole miss a quarter of it. So the part is
meshed again with cells of half the size where the stress was high, and again, until the largest one stays within
``settled``. If it does not, as at a sharp inner corner, where it has no limit, the answer has a note that says where;
the ``quiet`` regions are there for such places.

**What can go wrong is an answer.** Values that give no part, a part whose faces change within a step, a mesh that
cannot be made: the round is taken back, and the reason stands in the history.
"""
from __future__ import annotations

import math
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad.model import CadPart
from toporlogy.cad.parameters import CadDesign, DesignHistory, Made
from toporlogy.fem.mesh.history import StepRejected
from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
from toporlogy.fem.mesh.planar import MeshingError
from toporlogy.fem.mesh.quality import cell_quality
from toporlogy.fem.mesh.recovery import recover_stresses
from toporlogy.fem.mesh.stability import buckling
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import Compliance, Response
from toporlogy.optimization.shape import ShapeModel, ShapeStress, ShapeVolume, shape_study
from toporlogy.optimization.shape_modes import ShapeBuckling, ShapeFrequency
from toporlogy.optimization.study import Constraint, Evaluation, Study
from toporlogy.optimizers._mma_core import mma_multi
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.workflow.cad_motion import TopologyChanged, motions
from toporlogy.workflow.meshing import PartMesh, mesh_part
from toporlogy.workflow.reshape import Duty

__all__ = ["PartResult", "PartStudy", "PartValues"]

LIMITS = ("stress", "compliance", "frequency", "buckling")
Places = Sequence[tuple[np.ndarray, float]]


@dataclass(frozen=True, eq=False)
class PartValues:
    """What a part does: ``mass``; ``used``: for every limit how much of it is used up, 1 at the limit; the numbers
    themselves in ``numbers``; ``around``: places with smaller cells, and their size, that the largest stress needed;
    ``notes``."""

    mass: float
    used: dict[str, float]
    numbers: dict[str, float]
    solution: ModelSolution
    around: tuple[tuple[np.ndarray, float], ...] = ()
    notes: tuple[str, ...] = ()

    @property
    def worst(self) -> float:
        return max(self.used.values(), default=0.0)


@dataclass(frozen=True, eq=False)
class PartResult:
    """``values`` and ``part`` of the best design; ``checked``: on the finer mesh; ``history``: every part that was
    asked for with its results; ``rounds``; ``why`` it ended; ``left``: the part of the mass that the derivatives at the
    end still promise for moves of a twentieth of the ranges, nearly nothing at an optimum."""

    values: dict[str, float]
    part: CadPart
    checked: PartValues
    history: DesignHistory
    rounds: int
    why: str
    seconds: float
    left: float = math.nan


@dataclass(frozen=True, eq=False)
class _OnOneMesh:
    """A study whose shape moves within the trust. ``ratio``: what a finer mesh says over what this one says."""

    shape: ShapeModel
    F: np.ndarray
    rho: np.ndarray
    found: list[tuple[str, Response]]
    names: list[str]
    lower: dict[str, float]
    upper: dict[str, float]
    ratio: dict[str, float]

    @property
    def start(self) -> np.ndarray:
        return np.array([-self.lower[k] / (self.upper[k] - self.lower[k]) for k in self.names])

    def study(self, most: Mapping[str, float]) -> Study:
        limits = [Constraint(r, most[k], name=f"{k} {i}") for i, (k, r) in enumerate(self.found)]
        return shape_study(self.shape, self.F, ShapeVolume(self.rho), limits, GCMMA(max_inner=6))

    def used(self, g: np.ndarray, most: Mapping[str, float]) -> dict[str, float]:
        out: dict[str, float] = {}
        for (k, _), v in zip(self.found, g, strict=True):
            out[k] = max(out.get(k, 0.0), most[k] * (1.0 + float(v)))
        return out


def _lightest(e: Evaluation, x: np.ndarray, p: np.ndarray, wide: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(best x in [0, 1], what the limits g ≤ 0 become there) of the approximations around ``x``, where the dimensions
    have the values ``p`` and x has the scale ``wide``: linear in a dimension that a limit suffers from, linear in the
    reciprocal of one that helps it. If no x keeps every limit, the one that breaks them least. These are the
    approximations of MMA with one asymptote where the dimension is zero and the other far away."""
    far = 1e3
    turn = p - x * wide > 0.0                                                        # no reciprocal of what can be zero
    y, _ = mma_multi(x, np.zeros_like(x), np.ones_like(x), np.where(turn, x - p / wide, x - far), x + far,
                     e.df0 / abs(e.f0), e.g, e.dg, move=1.0, raa0=1e-9)
    here = p / np.where(turn, p + wide * (y - x), p)
    return y, np.asarray(e.g + (np.where(e.dg < 0.0, here, 1.0) * e.dg) @ (y - x))


def _worth(now: PartValues, seen: PartValues | None, used: float, mass: float, price: float, slack: float
           ) -> tuple[bool, float, float]:
    """(is the new design worth going on from, growth of the trust, price). A design costs its mass, and ``price`` times
    this for what it uses beyond a limit; it is worth it when it gives back a tenth at least of what the step had
    promised with ``used`` and ``mass``. So a round may end a little beyond a limit, and the next one goes back to it.
    The price rises until going back pays."""
    if seen is None:
        return False, 1.0, price
    if now.worst > 1.0 + slack and used < now.worst:
        price = max(price, 2.0 * (mass / now.mass - 1.0) / (now.worst - max(used, 1.0)))

    def cost(m: float, w: float) -> float:
        return m * (1.0 + price * max(0.0, w - 1.0))
    hoped, came = cost(now.mass, now.worst) - cost(mass, used), cost(now.mass, now.worst) - cost(seen.mass, seen.worst)
    good = came > max(0.1 * hoped, 1e-6 * now.mass)
    return good, 1.6 if came > 0.7 * hoped else 1.0, price


class PartStudy:
    """``size`` of the cells of the study; the check uses ``finer`` times this. ``quiet``: names of regions whose
    neighbourhood (one and a half cells) says nothing about the stress, besides those that are held or loaded.
    ``margins``: the share of a limit that is kept free, for what the tolerances do. ``settled``: by how much the
    largest stress may still change with a finer mesh there; at most ``resolve`` such meshes are made. ``mesh``: a
    mesher of one's own, called with the part, the size and the places with smaller cells. ``solver``: as in
    :meth:`~toporlogy.fem.mesh.model.ElasticModel.solve`; for parts of thin walls ``"direct"`` is two to four times as
    fast as what ``"auto"`` takes above 100 000 unknowns. ``way``: how a step is found, ``"approximations"`` or
    ``"gcmma"``."""

    def __init__(self, design: CadDesign, duty: Duty, size: float, limits: Mapping[str, float], finer: float = 0.6,
                 quiet: tuple[str, ...] = (), power: float = 12.0, element: str = "T10",
                 margins: Mapping[str, float] | None = None, settled: float = 0.02, resolve: int = 5,
                 mesh: Callable[[CadPart, float, Places], PartMesh] | None = None, path: Path | None = None,
                 solver: str = "auto", way: str = "approximations") -> None:
        if not limits or set(limits) - set(LIMITS) or not all(v > 0.0 for v in limits.values()):
            raise ValueError(f"limits: positive numbers for some of {', '.join(LIMITS)}")
        if not 0.0 < finer <= 1.0:
            raise ValueError("finer: a part of the size, at most 1")
        if way not in ("approximations", "gcmma"):
            raise ValueError('way: "approximations" or "gcmma"')
        self.way = way
        if not settled > 0.0 or resolve < 0:
            raise ValueError("settled > 0 and resolve >= 0 are required")
        if set(margins or {}) - set(limits) or not all(0.0 <= v < 1.0 for v in (margins or {}).values()):
            raise ValueError("margins: from 0 up to, and without, 1, for some of the limits")
        self.design, self.duty, self.asked, self.margins = design, duty, dict(limits), dict(margins or {})
        # a frequency and a buckling factor have to be above their limit
        self.limits = {k: v / (1.0 - self.margins.get(k, 0.0)) if k in ("frequency", "buckling")
                       else v * (1.0 - self.margins.get(k, 0.0)) for k, v in limits.items()}
        self.size, self.finer = float(size), float(finer)
        self.quiet, self.power = tuple(dict.fromkeys([*duty.regions, *quiet])), float(power)
        self.settled, self.resolve, self.solver = float(settled), int(resolve), solver

        def own(part: CadPart, h: float, around: Places) -> PartMesh:
            return mesh_part(part, h, element, around=around)
        self._mesh = mesh or own
        self.history = DesignHistory(getattr(design, "name", type(design).__name__), path=path)

    # ------------------------------------------------------------------------------------------ one part
    def model_of(self, pm: PartMesh) -> ElasticModel:
        m = ElasticModel(pm.mesh, self.duty.material)
        for r in self.duty.held:
            m.fix(self._on(pm, r))
        for case, loads in self.duty.cases.items():
            for r, force in loads:
                m.force(self._on(pm, r), force, case=case)
        return m

    def _on(self, pm: PartMesh, region: str) -> np.ndarray:
        faces = pm.part.faces_called(region)
        if not faces:
            raise ValueError(f"{pm.part.name} has no face called {region!r}")
        return np.concatenate([pm.mesh.facet_sets[f"face {f}"] for f in faces])

    def cells_of_interest(self, pm: PartMesh, size: float) -> np.ndarray:
        """Cells away from supports and loads, where the stress of the model has no limit."""
        from scipy.spatial import cKDTree
        near = np.unique(np.concatenate([pm.mesh.facet_nodes(self._on(pm, r)).ravel() for r in self.quiet]))
        d = cKDTree(pm.mesh.points[near]).query(pm.mesh.points[pm.mesh.cells[:, :4]].reshape(-1, 3))[0].reshape(-1, 4)
        return np.flatnonzero(d.min(axis=1) > 1.5 * size)

    def peak(self, pm: PartMesh, s: ModelSolution) -> tuple[float, tuple[np.ndarray, float]]:
        """The largest von Mises stress of all cases away from the quiet regions, the places that have nine tenths of
        it and more, and half the size of the cells there."""
        at = self.cells_of_interest(pm, self.size)
        vm = np.max([v.von_mises()[at] for v in recover_stresses(s).values()], axis=0)
        top = float(vm.max())
        high = vm >= 0.9 * top
        cells = pm.mesh.cells[at]
        X = pm.mesh.points[cells[high.any(axis=1)][:, :4]]
        size = 0.5 * float(np.median([np.linalg.norm(X[:, i] - X[:, j], axis=1) for i in range(4) for j in range(i)]))
        P = pm.mesh.points[np.unique(cells[high])]
        P = P[np.unique(np.floor(P / size).astype(np.int64), axis=0, return_index=True)[1]]         # one in a box
        return top, (P[:: math.ceil(len(P) / 200)], size)

    def judge(self, part: CadPart, size: float | None = None, around: Places = ()) -> PartValues:
        """The part on meshes of its own. ``around``: where the cells are smaller from the first mesh on, such as that
        of a part that was like this one."""
        h = self.size * self.finer if size is None else float(size)
        places: tuple[tuple[np.ndarray, float], ...] = tuple(around)
        pm = self._mesh(part, h, places)
        m = self.model_of(pm)
        # one factorisation at a time
        first = float(m.modes(1, method=self.solver)[0][0]) if "frequency" in self.limits else None
        s = m.solve(self.solver)
        numbers: dict[str, float] = {}
        rho = np.array([q.rho for q in m.materials])[m.material_of]
        mass = float(rho @ m.problem.geom.dV.sum(axis=1))
        cases = list(self.duty.cases)
        if first is not None:
            numbers["frequency"] = first
        if "compliance" in self.limits:
            numbers["compliance"] = float(sum(s.F[:, i] @ s.U[:, i] for i in range(len(cases))))
        if "buckling" in self.limits:
            numbers["buckling"] = min(float(buckling(s, c, 1, count=False).factors[0]) for c in cases)
        m.forget()
        notes: list[str] = []
        if "stress" in self.limits:
            top, there = self.peak(pm, s)
            for k in range(self.resolve):
                pm = self._mesh(part, h, (*places, there))
                m = self.model_of(pm)
                s = m.solve(self.solver)
                m.forget()
                new, where = self.peak(pm, s)
                change, top = new / top - 1.0, new
                if abs(change) <= self.settled:
                    break
                places, there = (*places, there), where
                if k == self.resolve - 1:
                    p = ", ".join(f"{v:.4g}" for v in where[0].mean(axis=0))
                    notes.append(f"the largest stress still changes by {100 * change:.2g} % with cells of half the "
                                 f"size near ({p}); at a sharp inner corner it has no limit")
            numbers["stress"] = top
        used = {k: (v / numbers[k]) ** 2 if k == "frequency" else v / numbers[k] if k == "buckling" else numbers[k] / v
                for k, v in self.limits.items()}
        return PartValues(mass, used, numbers, s, places, tuple(notes))

    # ------------------------------------------------------------------------------------------ one round
    def _here(self, made: Made, seen: PartValues, trust: Mapping[str, float]) -> _OnOneMesh:
        """The study on a mesh of a design, its numbers from 0 to 1 within the trust."""
        pm = self._mesh(made.part(), self.size, [(P, 2.0 * h) for P, h in seen.around])
        free = {p.name: p for p in self.design.parameters if p.driven_by is None and not p.whole and p.lower < p.upper}
        lower = {k: max(p.lower - made.values[k], -trust[k]) for k, p in free.items()}
        upper = {k: min(p.upper - made.values[k], trust[k]) for k, p in free.items()}
        names = [k for k in free if upper[k] - lower[k] > 1e-9 * max(trust[k], 1e-300)]
        ways = motions(self.design, made, pm, names, check=False)
        m = self.model_of(pm)
        cases, F = m.loads()
        rho = np.array([q.rho for q in m.materials])[m.material_of]
        fixed = np.unique(np.concatenate([(3 * m.nodes(self._on(pm, r))[:, None] + np.arange(3)).ravel()
                                          for r in self.duty.held]))
        flat = float(cell_quality(pm.mesh).mean_ratio_min.min())          # the mesh itself was good enough to be judged
        shape = ShapeModel(pm.mesh, m.problem.D, fixed, ways.fields, [lower[k] for k in names],
                           [upper[k] for k in names], least_quality=min(0.02, 0.5 * flat))
        found: list[tuple[str, Response]] = []
        for k, limit in self.limits.items():
            if k == "stress":
                field_ = ShapeStress(limit, self.cells_of_interest(pm, self.size))
                found.append((k, Aggregated(field_, "pnorm", self.power, weighted=True, name=k)))
            elif k == "compliance":
                found.append((k, Compliance(np.full(len(cases), 1.0 / limit))))
            elif k == "frequency":
                found.append((k, ShapeFrequency(limit, rho, 3)))
            else:
                found += [(k, ShapeBuckling(limit, i)) for i in range(len(cases))]
        here = _OnOneMesh(shape, F, rho, found, names, lower, upper, {})
        plain = dict.fromkeys(self.limits, 1.0)
        own = here.used(here.study(plain).evaluate(here.start, gradients=False).g, plain)
        return replace(here, ratio={k: seen.used[k] / own[k] for k in self.limits})

    def step(self, made: Made, seen: PartValues, trust: Mapping[str, float], inner: int,
             tight: Mapping[str, float] | None = None) -> tuple[dict[str, float], dict[str, float], float]:
        """New values after at most ``inner`` steps on one mesh, how much of every limit they should use, and the mass
        that they should have. What this mesh and a p-norm say about ``made`` is compared with what was ``seen`` of it
        on a finer one, and the limits of these steps are set by the ratio; ``tight``: by how much a promise was
        wrong."""
        q = self._here(made, seen, trust)
        most = {k: 1.0 / (q.ratio[k] * float((tight or {}).get(k, 1.0))) for k in self.limits}
        last = q.study(most)
        if self.way == "gcmma":
            x = np.asarray(last.run(q.start, max_iter=inner, tol=1e-3, feasibility_tol=1e-3).x)
            e = last.evaluate(x, gradients=False)
            g, mass = e.g, e.f0
        else:
            x, g, mass = self._approximated(q, last, made, inner)
        end = q.used(g, most)
        return ({**made.values, **{k: made.values[k] + q.lower[k] + float(x[i]) * (q.upper[k] - q.lower[k])
                                   for i, k in enumerate(q.names)}},
                {k: end[k] * q.ratio[k] for k in self.limits}, float(mass))

    def _approximated(self, q: _OnOneMesh, study: Study, made: Made, inner: int
                      ) -> tuple[np.ndarray, np.ndarray, float]:
        """The best place of the approximations, made again there while the mesh can follow; what the limits and the
        mass become."""
        wide = np.array([q.upper[k] - q.lower[k] for k in q.names])
        zero = np.array([made.values[k] + q.lower[k] for k in q.names])
        x, e = q.start, study.evaluate(q.start)
        y, g = _lightest(e, x, zero + x * wide, wide)
        for _ in range(inner - 1):
            if float(np.abs(y - x).max(initial=0.0)) < 1e-2:
                break
            try:
                there = study.evaluate(y)
            except StepRejected:                                      # cells that are folded there
                break
            x, e = y, there
            y, g = _lightest(e, x, zero + x * wide, wide)
        return y, g, float(e.f0 + e.df0 @ (y - x))

    def promise(self, made: Made, seen: PartValues, reach: float = 0.05) -> float:
        """The part of its mass that a design could still lose, says the approximation around it, if every dimension
        moved by at most ``reach`` of its range (of its value, if it has none) and every limit was kept."""
        q = self._here(made, seen, {n: reach * r for n, r in self._ranges().items()})
        e = q.study({k: 1.0 / q.ratio[k] for k in self.limits}).evaluate(q.start)
        y, _ = _lightest(e, q.start, np.array([made.values[k] for k in q.names]),
                         np.array([q.upper[k] - q.lower[k] for k in q.names]))
        return max(0.0, -float(e.df0 @ (y - q.start)) / float(e.f0))

    def _ranges(self) -> dict[str, float]:
        return {p.name: (p.upper - p.lower) if np.isfinite(p.upper - p.lower) else abs(p.value) or 1.0
                for p in self.design.parameters if p.driven_by is None}

    def slopes(self, made: Made, seen: PartValues) -> tuple[dict[str, float], dict[str, dict[str, float]]]:
        """Derivatives by every free dimension, one adjoint for each: of the mass, and of how much of each limit is used
        (for several cases, of the one that uses most)."""
        span = {p.name: 1e-3 * max(abs(p.value), 1.0) for p in self.design.parameters if p.driven_by is None}
        q = self._here(made, seen, span)
        plain = dict.fromkeys(self.limits, 1.0)
        e = q.study(plain).evaluate(q.start)
        wide = np.array([q.upper[k] - q.lower[k] for k in q.names])
        out: dict[str, dict[str, float]] = {}
        for k in self.limits:
            i = max((i for i, (w, _) in enumerate(q.found) if w == k), key=lambda i: float(e.g[i]))
            out[k] = {n: float(v) * q.ratio[k] for n, v in zip(q.names, e.dg[i] / wide, strict=True)}
        return {n: float(v) for n, v in zip(q.names, e.df0 / wide, strict=True)}, out

    # ------------------------------------------------------------------------------------------ all rounds
    def run(self, start: Mapping[str, float] | None = None, rounds: int = 12, inner: int = 6, trust: float = 0.15,
            enough: float = 2e-3, slack: float = 1e-3, tell: Callable[[dict[str, Any]], None] | None = None
            ) -> PartResult:
        """``trust``: how far a value may move in the first round, as a part of its range (of its value if it has no
        bounds). Ends when two rounds in a row change the mass by less than ``enough`` and the derivatives do not
        promise more either (:meth:`promise`), when the trust is used up, or after ``rounds``. ``slack``: how much a
        limit may be exceeded."""
        t = time.perf_counter()
        made = self.design.make(start)
        if not made.ok:
            self.history.add(made)
            raise ValueError(f"the first design gives no part: {'; '.join(made.why)}")
        base, now = made, self.judge(made.part())
        self._keep(made, now, 0, True, tell)
        best, known = base, now                                       # the lightest that keeps every limit
        range_, left = self._ranges(), math.nan
        share, still, why, k = float(trust), 0, "all rounds are done", 0
        tight: dict[str, float] = {}
        price = 2.0
        while k < rounds or self.way != "gcmma" and now.worst > 1.0 + slack and k < rounds + 2:
            k += 1
            reason, said, mass = "", dict[str, float](), math.nan
            try:
                values, said, mass = self.step(base, now, {n: share * r for n, r in range_.items()}, inner, tight)
                if self.way != "gcmma" and now.worst <= 1.0 + slack and mass > now.mass * (1.0 - 0.25 * enough):
                    why = "the mass does not change any more" if share >= 0.25 * trust else "no step helps any more"
                    k -= 1                                                              # nothing was drawn
                    break
                trial = self.design.make(values)
                seen = self.judge(trial.part(), around=now.around) if trial.ok else None
                if not trial.ok:
                    reason = "; ".join(trial.why)
            except (TopologyChanged, MeshingError, RuntimeError, StepRejected) as e:
                trial, seen, reason = base, None, f"{type(e).__name__}: {e}"
            wrong = {} if seen is None else {q: seen.used[q] / v for q, v in said.items() if v > 0.0}
            if self.way == "gcmma":
                good = seen is not None and (seen.mass < now.mass * (1.0 - 1e-6) and seen.worst <= 1.0 + slack
                                             or now.worst > 1.0 + slack and seen.worst < now.worst)
                tight, grow = {q: float(np.clip(v, 0.7, 1.5)) for q, v in wrong.items()} or tight, 1.6
            else:
                good, grow, price = _worth(now, seen, max(said.values(), default=math.inf), mass, price, slack)
                # the error of a step goes with the square of its length, and the next one is half as long
                tight = {} if good else {q: 1.0 + 0.25 * float(np.clip(v - 1.0, 0.0, 0.5))
                                         for q, v in wrong.items()} or tight
            self._keep(trial, seen, k, good, tell, reason, share)
            if good and seen is not None:
                base, now, share = trial, seen, min(grow * share, 0.5)
                before = known.mass if known.worst <= 1.0 + slack else math.inf
                if seen.worst <= 1.0 + slack and seen.mass < before or seen.worst < known.worst and before == math.inf:
                    best, known = trial, seen
                if seen.worst <= 1.0 + slack:
                    still = still + 1 if abs(seen.mass / before - 1.0) < enough else 0
                if still == 2:
                    left = self._left(best, known)
                    if not left > enough:
                        why = "the mass does not change any more"
                        break
                    still, share, left = 0, max(share, trust), math.nan           # it creeps: go on with larger steps
            else:
                share *= 0.5
                if share < 2e-3:
                    why = "no step helps any more"
                    break
        left = self._left(best, known) if math.isnan(left) else left
        return PartResult(best.values, best.part(), known, self.history, k, why, time.perf_counter() - t, left)

    def _left(self, made: Made, seen: PartValues) -> float:
        try:
            return self.promise(made, seen)
        except (TopologyChanged, MeshingError, RuntimeError, StepRejected):
            return math.nan

    def _keep(self, made: Made, v: PartValues | None, k: int, taken: bool, tell: Callable[[dict[str, Any]],
                                                                                          None] | None,
              reason: str = "", share: float = 0.0) -> None:
        more = {} if v is None else {"mass": v.mass, **v.numbers, **{f"used {q}": u for q, u in v.used.items()}}
        row = self.history.add(made, round=k, taken=str(taken), trust=share, reason=reason, **more)
        if tell:
            tell(row)


