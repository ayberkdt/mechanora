"""Linear and quadratic cells in one mesh: the order of the displacements where it is needed.

A mesh of T6 or T10 cells carries both. In a cell that is called linear the node in the middle of an edge moves with the
mean of the two ends, and is no unknown any more. An edge that a quadratic cell shares keeps its own node, so that the
displacements stay continuous; the linear cell beside it gets this one shape of the higher order as well. Only cells
with straight edges can be linear, because on a curved one the mean of the ends is no linear field.

**Where the order is needed** (:func:`adapt_degrees`). All straight cells begin linear. The error is estimated as in
:mod:`toporlogy.fem.mesh.recovery`; of the linear cells those that hold ``part`` of the square of their error become
quadratic, the largest errors first (Dörfler's rule), until the error is small enough or every cell is quadratic. The
full quadratic problem is never solved on the way unless it is needed.

This is for meshes whose cells cannot be made smaller where the stress is: solids from a mesher that takes one size for
the whole body. Where the mesher follows a size field, cells of one order and the right sizes do the same with less
work. At a sharp corner the higher order does not help; there only smaller cells do, and the result says that the error
stopped falling.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from toporlogy.fem.mesh.adaptivity import dorfler_mark
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.recovery import ErrorEstimate, estimate_error

__all__ = ["DegreeStep", "Degrees", "adapt_degrees", "linear_cells"]

_LABEL = "linear cells"


def _edges(m: ElasticModel) -> np.ndarray:
    """(nodes in the middle, 2): the ends of the edge of every node behind the vertices of a cell."""
    W = m.mesh.ref.vertex_weights()[m.mesh.ref.n_vertices:]
    if m.mesh.element not in ("T6", "T10") or (np.count_nonzero(W > 1e-12, axis=1) != 2).any():
        raise ModelError(f"linear cells need a mesh of T6 or T10 cells, got {m.mesh.element}")
    return np.array([np.flatnonzero(w > 1e-12) for w in W])


def straight(m: ElasticModel) -> np.ndarray:
    """(n_cells,) True where all edges are straight and their nodes in the middle."""
    ends, X = _edges(m), m.mesh.cell_points()
    off = X[:, m.mesh.ref.n_vertices:] - 0.5 * (X[:, ends[:, 0]] + X[:, ends[:, 1]])
    size = np.ptp(X, axis=1).max(axis=1)
    return np.asarray(np.linalg.norm(off, axis=2).max(axis=1) < 1e-9 * size)


def linear_cells(m: ElasticModel, cells: np.ndarray) -> ElasticModel:
    """Make ``cells`` (n_cells,), a mask, linear and all others quadratic, in the model itself (module notes); cells
    with a curved edge stay quadratic. A second call replaces the first."""
    linear = np.asarray(cells, bool)
    if linear.shape != (m.mesh.n_cells,):
        raise ModelError(f"cells: a mask of {m.mesh.n_cells} cells, got the shape {linear.shape}")
    ends, nv = _edges(m), m.mesh.ref.n_vertices
    linear = linear & straight(m)
    m.rows = [r for r in m.rows if r.label != _LABEL]
    free = np.ones(m.mesh.n_nodes, bool)                                            # touched by linear cells only
    free[m.mesh.cells[~linear]] = False
    mids = m.mesh.cells[linear][:, nv:]
    a, b = m.mesh.cells[linear][:, ends[:, 0]], m.mesh.cells[linear][:, ends[:, 1]]
    node, first = np.unique(mids.ravel(), return_index=True)
    first, node = first[free[node]], node[free[node]]
    if not len(node):
        return m
    dofs = (node[:, None] * m.dim + np.arange(m.dim)).ravel()
    ea, eb = ((v.ravel()[first][:, None] * m.dim + np.arange(m.dim)).ravel() for v in (a, b))
    k = np.arange(len(dofs))
    m._equations(np.tile(k, 3), np.concatenate([dofs, ea, eb]), np.repeat([1.0, -0.5, -0.5], len(k)), len(k), {},
                 _LABEL, False)
    m.rows[-1].slaves = dofs
    return m


@dataclass(frozen=True)
class DegreeStep:
    """One round: linear and quadratic cells, unknowns, estimated relative error of the energy."""

    linear: int
    quadratic: int
    unknowns: int
    error: float


@dataclass(frozen=True)
class Degrees:
    """The last solution, which cells are ``linear`` in it, all rounds, and whether the wanted error was reached."""

    solution: ModelSolution
    linear: np.ndarray
    steps: list[DegreeStep]
    reached: bool

    def table(self) -> str:
        rows = [f"{s.linear:>9} {s.quadratic:>10} {s.unknowns:>9} {100 * s.error:>7.2f}%" for s in self.steps]
        return "\n".join([f"{'linear':>9} {'quadratic':>10} {'unknowns':>9} {'error':>8}", *rows])


def adapt_degrees(m: ElasticModel, error: float = 0.05, part: float = 0.6, rounds: int = 10, solver: str = "auto"
                  ) -> Degrees:
    """Linear cells become quadratic until the estimated relative error is below ``error`` in every load case (module
    notes)."""
    if not (0.0 < error < 1.0 and 0.0 < part <= 1.0):
        raise ValueError(f"error between 0 and 1 and part up to 1, got {error!r}, {part!r}")
    linear, steps = straight(m), []
    solution: ModelSolution | None = None
    for _ in range(rounds):
        solution = linear_cells(m, linear).solve(solver)
        found: list[ErrorEstimate] = [estimate_error(solution, name) for name in solution.names]
        worst = max(e.relative for e in found)
        steps.append(DegreeStep(int(linear.sum()), int((~linear).sum()), int(solution.info["unknowns"]), worst))
        if worst <= error or not linear.any():
            break
        eta = np.max([e.cells / max(float(np.hypot(e.energy, e.total)), 1e-300) for e in found], axis=0) ** 2
        left = np.flatnonzero(linear)
        linear = linear.copy()
        linear[left[dorfler_mark(eta[left], part)]] = False
    if solution is None:
        raise ValueError("at least one round is needed")
    return Degrees(solution, linear, steps, steps[-1].error <= error)
