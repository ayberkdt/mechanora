"""Histories on meshes that are fine enough for them.

**Error of a state.** Beyond yield the stress hardly feels the mesh while the strain does, so the error of the stress
alone says too little. Taken is the mean of both, each against its own size,

    η² = ½ ∫ Δσ : D⁻¹ : Δσ dV / S² + ½ ∫ Δε : D : Δε dV / E²,    Δσ = σ* − σ_h,  Δε = ε* − ε_h,

with σ* and ε* the smooth fields of :mod:`toporlogy.fem.mesh.recovery` and the elastic stiffness D. S² and E² are the
same integrals of σ_h and ε_h in the state where they were largest so far, so that a part from which the load is taken
away does not look worse and worse. Without plastic flow both halves are the error of the energy as there. In large
strains σ is the true stress, ε the logarithmic strain ½ ln(F Fᵀ) and dV the present volume. The product Δσ : Δε, which
looks more natural, is no measure: once the load is taken away it can be negative. An estimate, no bound; what it is
worth beyond yield was measured (``docs/foundations/prereg/FD_C06_goals_degrees_histories.md``).

**Two ways.** *From the start*: :func:`refine_history` runs the whole history, looks at every state that is asked for,
makes a mesh for the worst error in every place, and runs again. All states lie on one mesh and nothing is moved. *On
the way*: :func:`adapt_history` looks at the error after each part of the time; where it is too large the state at the
beginning of that part goes to a finer mesh (:mod:`toporlogy.fem.mesh.transfer`) and only that part is done again. Less
work where the fine cells are needed late; the states that were passed on coarser meshes are given on the last one,
moved there.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.part_history import Course, HistorySolution, PartHistory, PartState, to_points
from toporlogy.fem.mesh.planar import SizeField, TooManyCells
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.recovery import (Adapted, ErrorEstimate, RecoveredStress, adapt, cell_size, recover_stress,
                                         refined_sizes, smooth_field)
from toporlogy.fem.mesh.transfer import Transferred, transfer_state
from toporlogy.references import cite

__all__ = ["OnTheWay", "adapt_history", "history_error", "refine_history"]

_VOIGT = {2: ((0, 0), (1, 1), (0, 1)), 3: ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))}
_AROUND = ((0, 0), (1, 1), (2, 2), (0, 1))


def _strain(p: PartHistory, s: PartState, g: Any, cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Strains (cells, points, k) of a state in the components of the stress, shear as it stands in the tensor times
    two, and what the volume at the points has become. In a cell that is nearly inside out at one of the points
    (:meth:`~toporlogy.fem.mesh.part_history.PartHistory.calm`) from the values at its own points."""
    m, own = p.model, p.hp.geom
    if p.large and not np.array_equal(g.rule.points, own.rule.points):
        rough = np.flatnonzero(~p.calm(s, g, cells))
        if len(rough):
            fine = np.setdiff1d(np.arange(len(cells)), rough)
            e, J = _strain(p, s, kn.part_of(own, cells[rough]), cells[rough])
            to = to_points(m.mesh.ref, own.rule, g.rule.points)
            out = np.empty((len(cells), len(to), e.shape[2])), np.empty((len(cells), len(to)))
            out[0][rough], out[1][rough] = np.einsum("pq,eqk->epk", to, e), np.repeat(
                J.mean(axis=1)[:, None], len(to), axis=1)
            if len(fine):
                out[0][fine], out[1][fine] = _strain(p, s, kn.part_of(g, fine), cells[fine])
            return out
    H = p.gradients(s.u, g, cells, s.extra)
    J = np.ones(len(H))
    if p.large:
        F = np.eye(H.shape[1]) + H
        J = np.linalg.det(F)
        w, Q = np.linalg.eigh(F @ np.swapaxes(F, 1, 2))
        H = np.einsum("nik,nk,njk->nij", Q, 0.5 * np.log(w), Q)
    pairs = _AROUND if m.around else _VOIGT[m.dim]
    e = np.stack([H[:, i, j] * (1.0 if i == j else 2.0) for i, j in pairs], axis=1)
    return e.reshape(len(cells), -1, len(pairs)), J.reshape(len(cells), -1)


def _norms(m: ElasticModel, s: np.ndarray, e: np.ndarray, w: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """∫ s : D⁻¹ : s dV and ∫ e : D : e dV of every one of ``cells``, (2, cells)."""
    D = m.problem.D if m.problem.D.ndim == 3 else np.broadcast_to(m.problem.D, (m.mesh.n_cells, *m.problem.D.shape))
    D = D[cells]
    return np.stack([np.einsum("eqk,ekl,eql,eq->e", s, np.linalg.inv(D), s, w),
                     np.einsum("eqk,ekl,eql,eq->e", e, D, e, w)])


def sizes(p: PartHistory, s: PartState) -> np.ndarray:
    """S² and E² of the module notes of one state, at the own points of the cells."""
    c = np.arange(p.model.mesh.n_cells)
    e, J = _strain(p, s, p.hp.geom, c)
    v = s.stress[..., [0, 1, 3]] if p.model.dim == 2 and p.model.plane == "strain" else s.stress
    return np.asarray(_norms(p.model, v, e, p.hp.dV * J, c).sum(axis=1))


@cite("zienkiewicz_zhu_1992", note="smooth fields; the measure with the strains is written down here")
def history_error(solution: ModelSolution, case: str | None = None, recovered: RecoveredStress | None = None,
                  before: np.ndarray | None = None) -> ErrorEstimate:
    """Estimated error of a state (module notes) in the form of :func:`~toporlogy.fem.mesh.recovery.estimate_error`.
    ``before``: S² and E² of earlier states that the solution does not have."""
    if not isinstance(solution, HistorySolution):
        raise ModelError("history_error is for the states of a history")
    p, m = solution.part, solution.model
    r = recover_stress(solution, case) if recovered is None else recovered
    now, states = solution.state(case), list(solution.states.values())
    size = np.max([sizes(p, s) for s in states[:1 + next(i for i, s in enumerate(states) if s is now)]]
                  + ([] if before is None else [before]), axis=0)
    every = np.arange(m.mesh.n_cells)

    def strain_at(degree: int) -> np.ndarray:
        return np.concatenate([_strain(p, now, m.problem.at(rule(m.mesh.ref.cell, degree), c), c)[0]
                               for c in np.array_split(every, max(1, len(every) // 8192))])
    smooth = smooth_field(m.mesh, strain_at, m.material_of)
    parts = []
    for piece in m.problem.pieces():
        c = every if piece is None else every[piece]
        g = m.problem.at(rule(m.mesh.ref.cell, 2 * m.mesh.ref.degree), c)
        e, J = _strain(p, now, g, c)
        w = g.dV * J * (m.thickness if m.dim == 2 else 1.0)
        ds = g.N @ r.cells[c] - solution.stress(case, geometry=g, cells=c)
        parts.append(_norms(m, ds, g.N @ smooth[c] - e, w, c))
    if not size.min() > 0.0:
        return ErrorEstimate(np.zeros(m.mesh.n_cells), 0.0, 0.0)
    cells = 0.5 * (np.concatenate(parts, axis=1) / size[:, None]).sum(axis=0)
    energy = float(np.sqrt(np.sqrt(size[0] * size[1])))                            # S E: a work, whose root is a norm
    return ErrorEstimate(energy * np.sqrt(cells), energy * float(np.sqrt(cells.sum())), energy)


def refine_history(mesher: Callable[[Any], Mesh], setup: Callable[[Mesh], ElasticModel],
                   run: Callable[[ElasticModel], HistorySolution], size: float, error: float = 0.05, rounds: int = 8,
                   max_cells: int = 200_000, growth: float = 0.35) -> Adapted:
    """The whole history again on finer meshes until the error of every state is below ``error`` (module notes).
    ``mesher``, ``setup`` and the result are those of :func:`~toporlogy.fem.mesh.recovery.adapt`; ``run`` makes a
    history of a model: ``lambda m: PartHistory(m, laws).run(…)``."""
    return adapt(mesher, setup, size, error, rounds=rounds, max_cells=max_cells, growth=growth, solve=run,
                 estimate=history_error)


class _Kept:
    """The state of a history at one time, to come back to."""

    def __init__(self, p: PartHistory) -> None:
        self.of, self.arrays, self.log, self.courses = p, p.checkpoint(), list(p.log), list(p.courses)

    def back(self) -> PartHistory:
        self.of.restore(self.arrays)
        self.of.log, self.of.courses = list(self.log), list(self.courses)
        return self.of


@dataclass
class OnTheWay:
    """Result of :func:`adapt_history`: the ``solution`` with all states on the last mesh; ``steps``: (time, cells,
    estimated error) of every part of the time that was accepted; ``changes``: of the mesh; ``moved``: names of the
    states that were passed on an earlier mesh; ``done``: cells times steps over all runs, given up ones included."""

    solution: HistorySolution
    steps: list[tuple[float, int, float]]
    changes: list[Transferred | None] = field(default_factory=list)
    moved: list[str] = field(default_factory=list)
    done: int = 0
    notes: list[str] = field(default_factory=list)


def adapt_history(mesher: Callable[[Any], Mesh], make: Callable[[Mesh], PartHistory],
                  courses: Mapping[str, Course | float], step: float, report: Mapping[str, float], size: float,
                  error: float = 0.05, parts: int = 10, rounds: int = 6, max_cells: int = 200_000,
                  growth: float = 0.35) -> OnTheWay:
    """A history whose mesh is made finer on the way (module notes).

    ``make``: mesh → :class:`~toporlogy.fem.mesh.part_history.PartHistory`; ``courses``, ``step`` and ``report`` as for
    its ``run``. The error is looked at after each of ``parts`` equal parts of the time and at the times of ``report``;
    a part of the time is done at most ``rounds`` times. Cells never become larger again."""
    if not 0.0 < error < 1.0 or parts < 1 or rounds < 1:
        raise ValueError(f"error between 0 and 1, parts and rounds at least 1, got {error!r}, {parts!r}, {rounds!r}")
    end = max(report.values())
    times = np.unique(np.concatenate([np.linspace(0.0, end, parts + 1)[1:], list(report.values())]))
    times = times[np.concatenate([[True], np.diff(times) > 1e-9 * end])]
    now = make(mesher(float(size)))
    kept: _Kept | None = None                                                      # the state at the start of the part
    passed: dict[str, tuple[_Kept, PartState]] = {}
    out = OnTheWay(None, [])  # type: ignore[arg-type]
    most, wanted, last = np.zeros(2), 0.9, None
    for t in times.tolist():
        full = False
        for turn in range(rounds):
            before = len(now.log)
            last = now.run(courses, step, {"now": t})
            out.done += (len(now.log) - before) * now.model.mesh.n_cells
            if last.stopped:
                raise ModelError(f"the history stopped at t = {now.t:g}: {last.stopped}")
            e = history_error(last, before=most)
            if e.relative <= error or full or turn == rounds - 1:
                if e.relative > error:
                    out.notes.append(f"t = {t:g}: the estimated error is {100 * e.relative:.2g} %")
                break
            m = now.model.mesh
            h = cell_size(m)
            new = np.minimum(refined_sizes(m, e.cells / (error * max(float(np.hypot(e.energy, e.total)), 1e-300)),
                                           wanted), h)
            radius = h * {"tri": 0.371, "quad": 0.564, "tet": 0.304, "hex": 0.62}[m.ref.cell]
            try:
                mesh = mesher(SizeField(float(size), growth, m.cell_centroids(), new, radius))
                full = mesh.n_cells > max_cells
            except TooManyCells:
                full = True
            if full:                                                     # stays on this mesh, and the last run counts
                out.notes.append(f"t = {t:g}: stays at {m.n_cells} cells, the next mesh would have more than "
                                 f"{max_cells}")
                break
            fresh = make(mesh)
            out.changes.append(None if kept is None else transfer_state(kept.back(), fresh))
            now, kept = fresh, None if kept is None else _Kept(fresh)
            wanted *= 0.95
        assert last is not None
        most = np.maximum(most, sizes(now, last.state()))
        out.steps.append((t, now.model.mesh.n_cells, e.relative))
        kept = _Kept(now)
        for name, v in report.items():
            if abs(v - t) <= 1e-9 * end:
                passed[name] = kept, last.state()
    states: dict[str, PartState] = {}
    for name, (then, s) in passed.items():
        if then.of is not now:
            s = transfer_state(then.back(), make(now.model.mesh)).state
            out.moved.append(name)
        states[name] = s
    out.solution = HistorySolution(now, states, "")
    return out
