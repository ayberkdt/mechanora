"""Heat conduction in a part, for temperatures and for the loads they put on a stress analysis.

``HeatModel(mesh, k)`` takes held temperatures, convection h (T∞ − T), given heat flows and sources, by the names of
the faces like :class:`~toporlogy.fem.mesh.model.ElasticModel`. The temperature T satisfies −∇·(k ∇T) = s. What the
solution knows: the temperature at the nodes, the heat that enters through every boundary (they add up to zero), the
smooth heat flux and an estimate of the error by the same recovery as for stresses. A face without a condition is
insulated.

**Properties that depend on temperature.** A conductivity may be a law of the absolute temperature
(:class:`~toporlogy.core.properties.PropertyFunction`) in place of a number, for the whole part or region by region;
``zero`` is the absolute temperature at the zero of the scale of the model (273.15 for °C). The equation is then solved
by Newton's method (:class:`~toporlogy.fem.mesh.nonlinear_heat.NonlinearHeat`). One number for every axis,
``k=[170, 3]``, is for a material that conducts in some directions better than in others.

**Time.** :meth:`HeatModel.march` with a ``capacity``, heat per volume and temperature ρ c, number or law, follows
ρ c ∂T/∂t = ∇·(k ∇T) + s from a temperature at the start, by backward Euler in the enthalpy, so that the heat that
enters is the heat that is stored in every step. The boundaries act from the first moment on and do not change. The
error of the steps is of first order: a second run with half as many of them tells its size
(:attr:`HeatHistory.time_error`).

**Radiation** (:mod:`toporlogy.fem.mesh.radiation`). :meth:`HeatModel.radiation` to large surroundings,
:meth:`HeatModel.enclosure` between faces that see each other, with what stands between them. The equation is then
nonlinear, and ``zero`` has to be right. **Joints.** Across a :meth:`HeatModel.joint` between two parts, whose meshes
need not match, the heat h ΔT passes per area; the parts stay apart otherwise.

**Range of the laws.** Without heat that is given, no temperature can leave the range between the coldest and the
hottest of start, held temperatures and surroundings; heat that enters only raises it, heat that leaves only lowers it.
A temperature within these bounds, or beyond one that is open, must be in the range of every law of its region, else
the solution is refused. What lies outside the bounds is an overshoot of the method (cells too large for the steps after
a sudden change) and no temperature of the part: its size is recorded (:attr:`HeatSolution.overshoot`), the bound takes
its place among the peaks of a history, and there, and in the iteration, a law keeps the value at the end of its
range."""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.properties import Constant, PropertyFunction
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.history import StepRejected
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ModelError, OnMesh, Where
from toporlogy.fem.mesh.mortar import common_points
from toporlogy.fem.mesh.nonlinear_heat import CAPACITY_UNITS, CONDUCTIVITY_UNITS, NonlinearHeat
from toporlogy.fem.mesh.problem import Dirichlet, HeatProblem
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.mesh.radiation import STEFAN_BOLTZMANN, SurfaceExchange, Surroundings
from toporlogy.fem.mesh.recovery import ErrorEstimate, smooth_field
from toporlogy.fem.mesh.reference import get

__all__ = ["HeatHistory", "HeatModel", "HeatSolution"]

Law = float | PropertyFunction


class _Number(Constant):
    """A property that does not depend on temperature, whatever the zero of the scale is."""

    def _prep(self, T: Any) -> np.ndarray:
        return np.asarray(T, float)


class _Extended(PropertyFunction):
    """A law that keeps the values at the ends of its range beyond them (module notes)."""

    def __init__(self, law: PropertyFunction) -> None:
        super().__init__(law.units, law.source, (0.0, math.inf), "error", True, "K")
        self.law, self.lo, self.hi = law, max(law.domain[0], 1e-9), law.domain[1]

    def _prep(self, T: Any) -> np.ndarray:
        return np.asarray(T, float)

    def _value(self, T: np.ndarray) -> np.ndarray:
        return np.asarray(self.law.value(np.clip(T, self.lo, self.hi)))

    def _derivative(self, T: np.ndarray) -> np.ndarray:
        inside = (self.lo <= T) & (self.hi >= T)
        return np.where(inside, self.law.derivative(np.clip(T, self.lo, self.hi)), 0.0)

    def _integral(self, T0: np.ndarray, T1: np.ndarray) -> np.ndarray:
        out = np.asarray(self.law.integral(np.clip(T0, self.lo, self.hi), np.clip(T1, self.lo, self.hi)))
        for end, beyond in ((self.lo, np.minimum), (self.hi, np.maximum)):
            if math.isfinite(end):
                out = out + float(self.law.value(end)) * (beyond(T1, end) - beyond(T0, end))
        return out


class HeatModel(OnMesh):
    """``k``: conductivity, a number, a law or one number for every axis, or a mapping from region to them.
    ``thickness``: of a plane part; ``around``: the plane mesh is half of the section of a body of revolution about
    x = 0. ``capacity``, ``zero``: module notes. ``sigma``: the constant of Stefan and Boltzmann in the units of the
    model (default W/(m² K⁴))."""

    def __init__(self, mesh: Mesh, k: Law | Sequence[float] | Mapping[str, Law | Sequence[float]],
                 thickness: float = 1.0, around: bool = False, capacity: Law | Mapping[str, Law] | None = None,
                 zero: float = 0.0, sigma: float = STEFAN_BOLTZMANN) -> None:
        self.mesh, self.dim, self.thickness = mesh, mesh.dim, float(thickness)
        given, self.region = self._of_cells(k, "conductivity")
        axes = [np.asarray(v, float) if isinstance(v, Sequence | np.ndarray) else np.ones(self.dim) for v in given]
        if any(v.shape != (self.dim,) or not (np.isfinite(v) & (v > 0.0)).all() for v in axes):
            raise ModelError(f"a conductivity along the axes has {self.dim} positive numbers")
        self.along = np.stack(axes)[self.region]                                  # factors of the scalar conductivity
        self.laws: list[Law] = [1.0 if isinstance(v, Sequence | np.ndarray) else v for v in given]
        self.varies = any(isinstance(v, PropertyFunction) for v in self.laws)
        self.k = np.array([math.nan if isinstance(v, PropertyFunction) else v for v in self.laws])[self.region]
        self.capacity: tuple[list[Law], np.ndarray] | None = None if capacity is None else self._of_cells(
            capacity, "heat capacity")
        if self.capacity is not None and any(isinstance(v, Sequence | np.ndarray) for v in self.capacity[0]):
            raise ModelError("a heat capacity has no direction: one number or law")
        self.around, self.zero = bool(around), float(zero)
        self.problem = HeatProblem(mesh, self._tensor(np.nan_to_num(self.k, nan=1.0)), self.thickness, around=around)
        self.load, self.given = np.zeros(self.problem.ndof), np.zeros(self.problem.ndof)
        self._held: list[tuple[str, np.ndarray, np.ndarray]] = []
        self._films: list[tuple[str, np.ndarray, float, float]] = []
        self._given: list[tuple[str, float]] = []
        self._heats = self._cools = False                                         # is there given heat of this sign?
        self.sigma = float(sigma)
        self._shine: list[tuple[list[tuple[str, np.ndarray | None]], Any, float | None]] = []
        self._joints: list[tuple[str, sp.csr_matrix, float, float]] = []         # name, h (T_one − T_other) dA, h, area
        self._bond = sp.csr_matrix((mesh.n_nodes, mesh.n_nodes))

    def _of_cells(self, v: Any, what: str) -> tuple[list[Any], np.ndarray]:
        """The laws or numbers of a property, and which one each cell has."""
        mesh, of = self.mesh, np.zeros(self.mesh.n_cells, np.int64)
        if isinstance(v, Mapping):
            missing = [r for r in mesh.regions if r not in v]
            if missing or not mesh.regions:
                raise ModelError(f"the regions {', '.join(missing) or '(none)'} have no {what}")
            of[:] = -1
            for i, name in enumerate(mesh.regions):
                of[mesh.region(name)] = i
            if (of < 0).any():
                raise ModelError(f"{int((of < 0).sum())} cell(s) belong to no region")
            laws = [v[name] for name in mesh.regions]
        else:
            laws = [v]
        laws = [x if isinstance(x, PropertyFunction | Sequence | np.ndarray) else float(x) for x in laws]
        if any(isinstance(x, float) and not (math.isfinite(x) and x > 0.0) for x in laws):
            raise ModelError(f"a {what} must be a positive number")
        return laws, of

    def _tensor(self, k: np.ndarray) -> np.ndarray:
        """What :class:`HeatProblem` takes for a scalar conductivity of every cell and the factors along the axes."""
        return k if (self.along == 1.0).all() else k[:, None, None] * self.along[:, None] * np.eye(self.dim)

    def _label(self, name: str) -> str:
        used = {n for n, *_ in (*self._held, *self._films, *self._given, *(p for ps, *_ in self._shine for p in ps),
                                *self._joints)}
        return name if name not in used else next(f"{name} ({i})" for i in range(2, 10 ** 6)
                                                  if f"{name} ({i})" not in used)

    def held(self, where: Where, value: Any, name: str | None = None) -> HeatModel:
        """The temperature of a set of nodes: a number or a function of the points."""
        n = self.nodes(where)
        v = np.broadcast_to(np.asarray(value(self.mesh.points[n]) if callable(value) else value, float), (len(n),))
        new = ~np.isin(n, self.held_nodes())                                      # a common edge keeps its first value
        label = self._label(name or (where if isinstance(where, str) else "held temperature"))
        self._held.append((label, n[new], np.array(v)[new]))
        return self

    def held_nodes(self) -> np.ndarray:
        return np.unique(np.concatenate([n for _, n, _ in self._held])) if self._held else np.zeros(0, np.int64)

    def convection(self, where: Where, h: float, ambient: float, name: str | None = None) -> HeatModel:
        """Heat h (ambient − T) per area into the body."""
        f = self.facets(where)
        if not (np.isfinite(h) and h > 0.0 and np.isfinite(ambient)):
            raise ModelError(f"convection needs a positive film coefficient and a finite ambient temperature, got {h!r}"
                             f" and {ambient!r}")
        self.load += self.problem.robin(f, float(h), float(ambient))
        self._films.append((self._label(name or (where if isinstance(where, str) else "convection")), f, float(h),
                            float(ambient)))
        return self

    def radiation(self, where: Where, emissivity: float, surroundings: float, name: str | None = None) -> HeatModel:
        """Heat ε σ (T∞⁴ − T⁴) per area into the body from large surroundings at the temperature ``surroundings``."""
        f = self.facets(where)
        self._absolute(surroundings)
        label = self._label(name or (where if isinstance(where, str) else "radiation"))
        self._shine.append(([(label, None)], Surroundings(self.problem, f, float(emissivity), surroundings + self.zero,
                                                         self.sigma), float(surroundings)))
        return self

    def enclosure(self, faces: Mapping[str, float] | Sequence[tuple[Where, float]], surroundings: float | None = None,
                  name: str = "enclosure", shadows: bool | None = None, names: Sequence[str] = ()) -> HeatModel:
        """Faces that see each other, each with its emissivity: names, or pairs (where, emissivity). They close a room,
        or their openings show ``surroundings`` at this temperature. ``shadows``:
        :func:`~toporlogy.fem.mesh.radiation.view_factors`. ``names``: of the faces in the results."""
        pairs = list(faces.items()) if isinstance(faces, Mapping) else list(faces)
        if surroundings is not None:
            self._absolute(surroundings)
        given = [self.facets(w) for w, _ in pairs]
        every = np.vstack(given) if given else np.zeros((0, 2), np.int64)
        if len(every) < 2 or len(np.unique(every, axis=0)) < len(every):
            raise ModelError(f"{name}: at least two facets are needed, and no facet twice")
        e = np.concatenate([np.full(len(f), float(v)) for f, (_, v) in zip(given, pairs, strict=True)])
        x = SurfaceExchange(self.problem, every, e, None if surroundings is None else surroundings + self.zero,
                            self.sigma, shadows)
        parts: list[tuple[str, np.ndarray | None]] = []
        first = np.cumsum([0, *(len(f) for f in given)])
        for i, (w, _) in enumerate(pairs):
            label = self._label(f"{name}: {names[i] if names else w if isinstance(w, str) else f'face {i + 1}'}")
            parts.append((label, np.arange(first[i], first[i + 1])))
        self._shine.append((parts, x, surroundings))
        return self

    def rooms(self) -> dict[str, dict[str, Any]]:
        """Of each :meth:`enclosure`: its ``faces``, their ``view`` factors, the ``conductors`` between them and to the
        surroundings (:meth:`~toporlogy.fem.mesh.radiation.SurfaceExchange.network`), how far the ``rows`` of the view
        factors were off before the correction, and how many pairs of facets have something between them."""
        out = {}
        for parts, x, _ in self._shine:
            if isinstance(x, SurfaceExchange):
                view, G = x.network([f for _, f in parts if f is not None])
                labels = [label for label, _ in parts]
                out[labels[0].split(": ")[0]] = {
                    "faces": [v.split(": ", 1)[1] for v in labels], "view": view.tolist(), "conductors": G.tolist(),
                    "closed": x.closed, "rows": x.view.raw["row"] if x.closed else None, "hidden": x.view.hidden}
        return out

    def _absolute(self, value: float) -> None:
        if not (np.isfinite(value) and value + self.zero >= 0.0):
            raise ModelError(f"radiation needs absolute temperatures: {value!r} with the zero of the scale at "
                             f"{self.zero:g} lies below absolute zero")

    def joint(self, one: Where, other: Where, h: float, name: str | None = None, reach: float = 0.1) -> HeatModel:
        """Heat h (T_other − T_one) per area across the faces ``one`` and ``other`` of parts that touch, where they lie
        on each other; the meshes need not match. ``reach``: how far apart they may be, in sizes of a facet."""
        if not (np.isfinite(h) and h > 0.0):
            raise ModelError(f"joint: a conductance > 0 is required, got {h!r}")
        ref = self.mesh.ref.facet_element
        assert ref is not None
        fg, a = self.problem.facet_geometry(self.facets(one))
        mine, there = self.mesh.facet_nodes(a), self.mesh.facet_nodes(self.facets(other))
        X, nv = self.mesh.points, get(ref).n_vertices
        ends = np.concatenate([X[mine[:, :nv]], X[there[:, :nv]]])
        size = float(np.linalg.norm(ends - ends.mean(axis=1, keepdims=True), axis=2).max())
        P, w, N, M, i, j = common_points(ref, X, mine, X, there, reach * size)
        if not len(w):
            raise ModelError(f"joint: the two faces do not lie on each other; they may be {reach * size:.3g} apart")
        flat = np.linalg.norm(ends[:len(a), 1] - ends[:len(a), 0], axis=1) if nv == 2 else 0.5 * sum(
            np.linalg.norm(np.cross(ends[:len(a), k] - ends[:len(a), 0], ends[:len(a), k + 1] - ends[:len(a), 0]), axis=1)
            for k in range(1, nv - 1))
        true = self.problem.facet_geometry(a, flat=True)[0].dS.sum(axis=1)                     # of curved facets
        w = h * w * (true / flat)[i] * (2.0 * np.pi * P[:, 0] if self.around else self.thickness if self.dim == 2
                                        else 1.0)
        rows = np.repeat(np.arange(len(w)), 2 * N.shape[1])
        D = sp.csr_matrix((np.hstack([N, -M]).ravel(), (rows, np.hstack([mine[i], there[j]]).ravel())),
                          shape=(len(w), self.mesh.n_nodes))
        B = sp.csr_matrix(D.T @ sp.diags(w) @ D)
        self.problem.bond(B)
        self._joints.append((self._label(name or (f"{one} to {other}" if isinstance(one, str) and isinstance(other, str)
                                                  else "joint")), sp.csr_matrix(sp.diags(w) @ D), float(h),
                             float(w.sum() / h)))
        self._bond = sp.csr_matrix(self._bond + B)
        return self

    def _give(self, load: np.ndarray, name: str, values: np.ndarray) -> HeatModel:
        self.load += load
        self.given += load
        self._given.append((self._label(name), float(load.sum())))
        self._heats, self._cools = self._heats or bool((values > 0.0).any()), self._cools or bool((values < 0.0).any())
        return self

    def flux(self, where: Where, q: Any, name: str | None = None) -> HeatModel:
        """Heat per area into the body, a number or a function of the points."""
        f = self.facets(where)
        values = np.asarray(q(self.problem.facet_geometry(f)[0].x.reshape(-1, self.dim)) if callable(q) else q, float)
        return self._give(self.problem.flux(f, _column(q)), name or (where if isinstance(where, str) else "flux"),
                          values)

    def source(self, s: Any, region: str | None = None, name: str = "source") -> HeatModel:
        """Heat per volume: a number or a function of the points; ``region``: only there."""
        g = self.problem.geom
        v = s(g.x.reshape(-1, self.dim)).reshape(g.dV.shape) if callable(s) else np.full(g.dV.shape, float(s))
        if region is not None:
            v = np.where(np.isin(np.arange(self.mesh.n_cells), self.mesh.region(region))[:, None], v, 0.0)
        fe = np.einsum("qn,eq,eq->en", g.N, v, g.dV) * (self.thickness if self.dim == 2 else 1.0)
        return self._give(np.bincount(self.mesh.cells.ravel(), fe.ravel(), self.mesh.n_nodes), name, v)

    # ------------------------------------------------------------------ solutions
    def solve(self) -> HeatSolution:
        """The temperature that does not change any more. Without a held temperature and without convection there is
        none (MechanismError)."""
        held = Dirichlet([(n, v) for _, n, v in self._held if len(n)])
        if self._shine:
            return self._solve_with_radiation()
        if not self.varies:
            s = self.problem.solve(self.load, held)
            return self._state(s.u[:, 0], s.reactions[:, 0])
        lo, hi = self._drive(None)
        mean = 0.5 * (lo + hi) + self.zero if math.isfinite(lo) else self.zero                 # a start near the end
        k = np.array([float(_Extended(v).value(mean)) if isinstance(v, PropertyFunction) else v for v in self.laws])
        first = HeatProblem(self.mesh, self._tensor(k[self.region]), self.thickness, around=self.around)
        for _, f, h, ambient in self._films:
            first.robin(f, h, ambient)
        if self._joints:
            first.bond(self._bond)
        core = self._core(first.solve(self.load, held).u[:, 0], lo)
        try:
            r = core.steady()
        except (StepRejected, ValueError) as e:
            raise ModelError(f"no steady temperature found: {e}") from e
        assert r.supplied is not None
        return self._state(r.T - self._shift(lo), r.supplied, bounds=self._bounds(lo, hi))

    def _solve_with_radiation(self) -> HeatSolution:
        """From the hottest temperature that is given, and the one that loses the given heat to the surroundings: from
        above Newton's steps come down on T⁴ without overshoot."""
        lo, hi = self._drive(None)
        if not math.isfinite(lo):
            raise ModelError("no steady temperature: neither a held temperature nor convection nor surroundings that "
                             "the faces see")
        open_, given = sum(r.openness for _, r, _ in self._shine), float(np.maximum(self.given, 0.0).sum())
        start = ((hi + self.zero) ** 4 + (given / open_ if open_ > 0.0 else 0.0)) ** 0.25 - self.zero
        try:
            r = self._core(np.full(self.mesh.n_nodes, start), lo).steady(max_iter=60)
        except (StepRejected, ValueError) as e:
            raise ModelError(f"no steady temperature found: {e}") from e
        assert r.supplied is not None
        return self._state(r.T - self._shift(lo), r.supplied, bounds=self._bounds(lo, hi))

    def march(self, start: Any, step: float, report: Mapping[str, float], check: bool = True) -> HeatHistory:
        """From the temperature ``start`` (a number, a function of the points or one value per node) at the time 0
        through the times of ``report`` (name → time) in steps of at most ``step``; module notes. ``check``: a second
        run with half as many steps for the size of their error."""
        if self.capacity is None:
            raise ModelError("heat in time needs a heat capacity (density and specific heat) of every material")
        if not (math.isfinite(step) and step > 0.0) or not report or not min(report.values()) > 0.0:
            raise ModelError("heat in time needs a step > 0 and times to report > 0")
        T0 = np.array(np.broadcast_to(np.asarray(start(self.mesh.points) if callable(start) else start, float),
                                      (self.mesh.n_nodes,)))
        stops = np.unique(list(report.values()))
        n = np.maximum(np.ceil(np.diff(stops, prepend=0.0) / step - 1e-9), 1).astype(int)
        log, states, peaks = self._run(T0, stops, n, report)
        error: dict[str, float | None] = dict.fromkeys(report)
        out = HeatHistory(self, states, log, peaks, error)
        half = np.maximum(n // 2, 1)
        if check and half.sum() < n.sum():
            _, coarse, there = self._run(T0, stops, half, report)
            out.coarse = there, float(n.sum() / half.sum() - 1.0)          # first order: the error is this part of it
            for name, t in report.items():
                on = stops <= t
                more = n[on].sum() / half[on].sum() - 1.0
                if more > 0.0:
                    error[name] = float(np.abs(coarse[name].T - states[name].T).max() / more)
        return out

    def _run(self, T0: np.ndarray, stops: np.ndarray, n: np.ndarray, report: Mapping[str, float]
             ) -> tuple[list[dict[str, float]], dict[str, HeatSolution], np.ndarray]:
        lo, hi = self._drive(T0)
        core, shift, bounds = self._core(T0, lo), self._shift(lo), self._bounds(lo, hi)
        used, t = self.mesh.used_nodes(), 0.0
        self._inside(T0, bounds, 0.0)
        peaks = np.stack([T0, np.zeros_like(T0), T0, np.zeros_like(T0)])
        states: dict[str, HeatSolution] = {}
        log: list[dict[str, float]] = []
        for stop, m in zip(stops.tolist(), n.tolist(), strict=True):
            dt = (stop - t) / m
            for i in range(m):
                try:
                    r = core.step(dt)
                except (StepRejected, ValueError) as e:
                    raise ModelError(f"heat in time: {e}; a shorter step may help") from e
                T, t = r.T - shift, stop if i == m - 1 else t + dt
                over = self._inside(T, bounds, t)
                kept, now = np.clip(T, *bounds), np.full_like(T, t)
                peaks[:2] = np.where(peaks[0] < kept, [kept, now], peaks[:2])
                peaks[2:] = np.where(peaks[2] > kept, [kept, now], peaks[2:])
                log.append({"t": t, "iterations": r.iterations, "hottest": float(T[used].max()),
                            "coldest": float(T[used].min()), "stored": r.stored, "held": r.dirichlet_heat,
                            "convection": r.robin_heat, "given": r.source_heat + r.flux_heat,
                            "radiation": r.radiation_heat, "overshoot": over,
                            "balance": abs(r.energy_residual) / r.energy_scale if r.energy_scale > 0.0 else 0.0})
            assert r.supplied is not None
            states.update({name: self._state(T, r.supplied, t, r.stored / r.dt, bounds) for name, at in report.items()
                           if at == stop})
        return log, states, peaks

    def _drive(self, T0: np.ndarray | None) -> tuple[float, float]:
        """The coldest and the hottest of start, held temperatures and surroundings (NaN without any)."""
        given = [*(v for _, _, v in self._held if len(v)), *(np.array([a]) for *_, a in self._films),
                 *(np.array([a]) for *_, a in self._shine if a is not None),
                 *([] if T0 is None else [T0[self.mesh.used_nodes()]])]
        return (math.nan, math.nan) if not given else (min(float(v.min()) for v in given),
                                                       max(float(v.max()) for v in given))

    def _bounds(self, lo: float, hi: float) -> tuple[float, float]:
        """No temperature of the part is outside (module notes)."""
        return -math.inf if self._cools else lo, math.inf if self._heats else hi

    def _shift(self, lo: float) -> float:
        """What makes the temperatures of the model absolute ones; without any law only the sign matters."""
        laws = self.varies or (self.capacity is not None and any(isinstance(v, PropertyFunction)
                                                                 for v in self.capacity[0]))
        return self.zero if laws or self._shine or not lo + self.zero <= 0.0 else 1.0 - lo

    def _core(self, T: np.ndarray, lo: float) -> NonlinearHeat:
        """The equation in absolute temperatures, from ``T``."""
        shift = self._shift(lo)

        def full(v: Law, units: str) -> PropertyFunction:
            return _Extended(v) if isinstance(v, PropertyFunction) else _Number(v, units, "a number", positive=True)

        def fixed(v: np.ndarray) -> Callable[[float], np.ndarray]:
            return lambda t: v
        c, of = ([1.0], np.zeros_like(self.region)) if self.capacity is None else self.capacity
        pairs, number = np.unique(self.region * len(c) + of, return_inverse=True)            # of a k and a capacity
        try:
            core = NonlinearHeat(self.mesh, [full(self.laws[i // len(c)], CONDUCTIVITY_UNITS[0]) for i in pairs],
                                 [full(c[i % len(c)], CAPACITY_UNITS[0]) for i in pairs], T + shift,
                                 thickness=self.thickness, of=number.reshape(-1), around=self.around,
                                 along=self.along)
            for _, n, v in self._held:
                if len(n):
                    core.add_dirichlet(n, fixed(v + shift))
            for _, f, h, ambient in self._films:
                core.add_robin(f, h, ambient + shift)
            for _, r, _ in self._shine:
                core.add_radiation(r)
            if self._joints:
                core.add_bond(self._bond)
        except ValueError as e:
            raise ModelError(str(e)) from e
        if self.given.any():
            core.add_load(self.given)
        return core

    def _inside(self, T: np.ndarray, bounds: tuple[float, float], t: float | None = None) -> float:
        """Refuse temperatures of the part outside the range of a law; how far others are outside ``bounds``."""
        kept = np.clip(T, *bounds)
        for what, law, nodes in self._known:
            self._refuse(kept, what, law, nodes, T, t)
        return float(np.abs(T - kept)[self.mesh.used_nodes()].max())

    def _refuse(self, kept: np.ndarray, what: str, law: PropertyFunction, nodes: np.ndarray, T: np.ndarray,
                t: float | None) -> None:
        lo, hi = law.domain[0] - self.zero, law.domain[1] - self.zero
        beyond = np.maximum(lo - kept[nodes], kept[nodes] - hi)
        j = int(np.argmax(beyond))
        if beyond[j] > 1e-9 * max(1.0, abs(lo), 0.0 if math.isinf(hi) else abs(hi)):
            place = ", ".join(f"{v:.4g}" for v in self.mesh.points[nodes[j]])
            raise ModelError(f"the temperature is {T[nodes[j]]:.6g} at ({place})" + (
                "" if t is None else f" at the time {t:g}") + f", and the {what} is known from {lo:.6g} to "
                f"{hi:.6g} only ({law.source})")

    @cached_property
    def _known(self) -> list[tuple[str, PropertyFunction, np.ndarray]]:
        """The laws, and the nodes of the cells that have them."""
        both: list[tuple[str, tuple[list[Law], np.ndarray]]] = [("conductivity", (self.laws, self.region))]
        if self.capacity is not None:
            both.append(("heat capacity", self.capacity))
        return [(what, law, np.unique(self.mesh.cells[of == i])) for what, (laws, of) in both
                for i, law in enumerate(laws) if isinstance(law, PropertyFunction)]

    def _state(self, T: np.ndarray, supplied: np.ndarray, t: float | None = None, stored: float = 0.0,
               bounds: tuple[float, float] | None = None) -> HeatSolution:
        over = 0.0 if bounds is None else self._inside(T, bounds, t)
        power = {label: float(supplied[n].sum()) for label, n, _ in self._held}
        for label, f, h, ambient in self._films:
            fg, f = self.problem.facet_geometry(f)
            there = np.einsum("qn,fn->fq", fg.N, T[self.mesh.facet_nodes(f)])
            power[label] = float((h * (ambient - there) * fg.dS).sum()) * (self.thickness if self.dim == 2 else 1.0)
        power.update(self._given)
        for faces, r, _ in self._shine:
            power.update({label: r.into(T + self.zero, which) for label, which in faces})
        return HeatSolution(self, T, power, t, stored, over, bounds or (-math.inf, math.inf))

    def within(self, T: np.ndarray, law: PropertyFunction, cells: np.ndarray, what: str,
               bounds: tuple[float, float] = (-math.inf, math.inf), t: float | None = None) -> PropertyFunction:
        """A law that is asked at the temperatures ``T`` of the nodes of some cells: refused where a temperature of the
        part is outside its range (module notes), else the law with its end values beyond them."""
        self._refuse(np.clip(T, *bounds), what, law, np.unique(self.mesh.cells[cells]), T, t)
        return _Extended(law)


def _column(q: Any) -> Any:
    """A function with one value per point as the kernel wants it, (n, 1)."""
    if not callable(q):
        return float(q)
    f: Callable[[np.ndarray], np.ndarray] = q
    return lambda x: np.asarray(f(x), float).reshape(-1, 1)


@dataclass
class HeatSolution:
    """``T``: temperature at the nodes. ``power``: heat per time into the body through each boundary, by name. In a
    history also the time ``t`` and the heat per time that was ``stored`` in the last step. ``bounds``, ``overshoot``:
    module notes."""

    model: HeatModel
    T: np.ndarray
    power: dict[str, float]
    t: float | None = None
    stored: float = 0.0
    overshoot: float = 0.0
    bounds: tuple[float, float] = (-math.inf, math.inf)

    def joints(self) -> dict[str, dict[str, float]]:
        """Of each joint: the ``heat`` per time from the ``other`` face to the ``one``, its ``area``, the ``drop`` of
        the temperature (mean) and the ``resistance``, one by the other."""
        out = {}
        for name, D, h, area in self.model._joints:
            q = -float((D @ self.T).sum())
            out[name] = {"heat": q, "area": area, "drop": q / (h * area), "resistance": 1.0 / (h * area)}
        return out

    @property
    def balance(self) -> float:
        """What is left of all heat flows, in parts of their sum without signs."""
        size = sum(abs(v) for v in self.power.values()) + abs(self.stored)
        return abs(sum(self.power.values()) - self.stored) / max(size, 1e-300)

    def conductivity(self, q: QuadratureRule) -> np.ndarray:
        """(n_cells, points, dim) along the axes at the points of a rule, at the temperature there."""
        m = self.model
        k = np.repeat(m.k[:, None], len(q.weights), axis=1)
        for i, law in enumerate(m.laws):
            if isinstance(law, PropertyFunction):
                cells = np.flatnonzero(m.region == i)
                k[cells] = _Extended(law).value(self.T[m.mesh.cells[cells]] @ m.mesh.ref.shape(q.points).T + m.zero)
        return np.asarray(k[:, :, None] * m.along[:, None, :])

    def flux(self, degree: int | None = None) -> np.ndarray:
        """−k ∇T (n_cells, points, dim) at a rule (default: the one of the matrix)."""
        m = self.model
        ref = m.mesh.ref
        q = rule(ref.cell, m.problem.degree if degree is None else degree)
        g = kn.geometry(ref, m.mesh.cell_points(), q)
        return np.asarray(-self.conductivity(q) * kn.gradients(g, self.T[m.mesh.cells][..., None])[:, :, 0])

    def smooth_flux(self) -> np.ndarray:
        """(n_cells, nodes per cell, dim), one value per node within a region."""
        return smooth_field(self.model.mesh, self.flux, self.model.region)

    def estimate_error(self) -> ErrorEstimate:
        """Error in the norm √∫ ∇T·k ∇T, from the difference between the smooth flux and the one of the cells."""
        m = self.model
        deg = 2 * m.mesh.ref.degree
        r = rule(m.mesh.ref.cell, deg)
        g = m.problem.at(r)
        w = (g.dV * (m.thickness if m.dim == 2 else 1.0))[:, :, None] / self.conductivity(r)
        q = self.flux(deg)
        d = np.einsum("qn,enk->eqk", g.N, self.smooth_flux()) - q
        cells = np.einsum("eqk,eqk,eqk->e", d, d, w)
        energy = float(np.einsum("eqk,eqk,eqk->", q, q, w))
        return ErrorEstimate(np.sqrt(cells), float(np.sqrt(cells.sum())), float(np.sqrt(energy)))


@dataclass
class HeatHistory:
    """Temperatures in time: ``states`` at the times of the report by name; one entry of the ``log`` for every step
    (hottest and coldest place, heat that was stored and that entered); ``peaks`` (4, n_nodes), the highest temperature
    of every node since the start, its time, the lowest and its time; ``time_error``: about how far the steps are off
    at each time of the report, in the units of the temperature (None: not known). ``coarse``: the peaks of the run
    with half as many steps, and which part of a difference to it is an error."""

    model: HeatModel
    states: dict[str, HeatSolution]
    log: list[dict[str, float]] = field(repr=False)
    peaks: np.ndarray = field(repr=False)
    time_error: dict[str, float | None]
    coarse: tuple[np.ndarray, float] | None = field(default=None, repr=False)

    @property
    def last(self) -> HeatSolution:
        """The state at the last time."""
        return max(self.states.values(), key=lambda s: s.t or 0.0)

    def extreme(self, nodes: np.ndarray, highest: bool) -> tuple[float, float, int, float | None]:
        """The highest or lowest temperature of some nodes since the start: value, time, node, and about how far the
        steps are off in it (None: not known)."""
        row, best = (0, np.argmax) if highest else (2, np.argmin)
        i = int(nodes[best(self.peaks[row, nodes])])
        value = float(self.peaks[row, i])
        error = None
        if self.coarse is not None:
            there, more = self.coarse
            error = abs(float(there[row, nodes[best(there[row, nodes])]]) - value) / more
        return value, float(self.peaks[row + 1, i]), i, error
