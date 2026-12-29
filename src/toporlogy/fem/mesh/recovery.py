"""Smooth stresses, an estimate of the discretization error, and meshes that are refined until it is small enough.

**Recovery.** Finite element stresses jump from cell to cell and are poor at the nodes. Around every vertex a polynomial
of the order of the cells is fitted to the stresses at the points where they are best (superconvergent patch recovery,
Zienkiewicz and Zhu, 1992). The values at the nodes come from these polynomials. Patches end at the border between two
materials, where the stress may jump. A patch with too few points (at corners) takes the next ring of cells, and so does
every patch at a surface, with weights that fall with the distance.

**Error.** The energy of the difference between the recovered stress σ* and the computed one σ_h estimates the energy of
the error, cell by cell: η² = ∫ (σ* − σ_h) : D⁻¹ : (σ* − σ_h) dV. The relative error is η / √(‖u_h‖² + η²). It is an
estimate and no bound; how good it is was measured on problems with a known solution
(``docs/foundations/prereg/GA5_error_and_adaptivity.md``).

**New sizes.** Cells shall be as few as possible for the wanted error. With an error that falls like h^p this gives
h_new / h ∝ η_e^{−2 / (2p + d)}, scaled so that the sum of the squares is the wanted one.

**Goals.** The error of a single number (:mod:`toporlogy.fem.mesh.goals`: the mean displacement of a face, the force of
a support, …) is estimated with a second solution for a load that asks for it (:func:`goal_error`), and the mesh can be
refined for that number alone.

**Where stresses do not converge.** At a sharp inner corner, at a point load, or where a support ends the stress of the
linear theory is infinite. The largest stress then grows with every refinement; :class:`Adapted` says so, with the
place, instead of a number that means nothing.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.goals import Goal, GoalError
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ElasticModel, ModelError, ModelSolution
from toporlogy.fem.mesh.planar import SizeField, TooManyCells
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule
from toporlogy.fem.mesh.reference import get
from toporlogy.references import cite

__all__ = ["Adapted", "AdaptStep", "ErrorEstimate", "RecoveredStress", "adapt", "estimate_error", "goal_error",
           "cell_size", "local_spread", "recover_stress", "recover_stresses", "refined_sizes", "smooth_field",
           "von_mises_of"]

# degree of the rule whose points are the good ones for the stresses of an element
_SAMPLES = {"T3": 1, "T6": 2, "T7": 2, "Q4": 1, "Q9": 3, "T4": 1, "T10": 2, "T11": 2, "H8": 1}


_NOTHING = 1e-9                                      # a goal below this part of what it is made of is a zero
_PATCHES = 1 << 11
"""Patches that are fitted at once."""


def _powers(dim: int, degree: int) -> np.ndarray:
    from itertools import product
    every = [e for e in product(range(degree + 1), repeat=dim) if sum(e) <= degree]
    return np.array(sorted(every, key=lambda e: (sum(e), e)))


def _monomials(x: np.ndarray, e: np.ndarray) -> np.ndarray:
    out = np.ones((*x.shape[:-1], len(e)))
    for i in range(x.shape[-1]):
        for k in range(1, int(e.max()) + 1):
            out *= np.where(e[:, i] >= k, x[..., i, None], 1.0)
    return out


@dataclass(frozen=True)
class RecoveredStress:
    """``cells`` (n_cells, nodes per cell, k): the recovered Voigt stress at the nodes of every cell, one value per node
    within a material. ``plane``: plane stress or strain or axisymmetric; ``across`` (n_cells, nodes per cell): in
    plane strain the stress across the plane, without it ν (σ_xx + σ_yy)."""

    mesh: Mesh
    cells: np.ndarray
    plane: str
    nu: np.ndarray                                                                # per cell, for plane strain
    across: np.ndarray | None = None

    @property
    def full(self) -> np.ndarray:
        """``cells``, in plane strain with the stress across the plane: xx, yy, zz, xy."""
        s = self.cells
        if self.plane != "strain" or s.shape[-1] != 3:
            return s
        zz = self.nu[:, None] * (s[..., 0] + s[..., 1]) if self.across is None else self.across
        return np.stack([s[..., 0], s[..., 1], zz, s[..., 2]], axis=-1)

    def nodal(self) -> np.ndarray:
        """(n_nodes, k) mean over the cells around each node (across materials, too); NaN at unused nodes."""
        n, k = self.mesh.n_nodes, self.cells.shape[2]
        at = self.mesh.cells.ravel()
        count = np.bincount(at, minlength=n)
        total = np.stack([np.bincount(at, self.cells[..., i].ravel(), n) for i in range(k)], axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.asarray(total / count[:, None])

    def von_mises(self) -> np.ndarray:
        """(n_cells, nodes per cell)"""
        return von_mises_of(self.full, self.plane)

    def largest(self) -> tuple[float, np.ndarray]:
        """Largest von Mises stress and its place."""
        v = self.von_mises()
        c, a = np.unravel_index(int(np.argmax(v)), v.shape)
        return float(v[c, a]), self.mesh.points[self.mesh.cells[c, a]]


def von_mises_of(s: np.ndarray, plane: str = "stress", nu: Any = 0.3) -> np.ndarray:
    """Von Mises stress of Voigt stresses (…, 3, 4 or 6). Of three in plane strain σ_zz = ν (σ_xx + σ_yy), which holds
    for an elastic part that is not heated; give four otherwise (:meth:`ModelSolution.full_stress`)."""
    if s.shape[-1] > 3:
        a, b, c = s[..., 0], s[..., 1], s[..., 2]
        shear = (s[..., 3:] ** 2).sum(axis=-1)
    else:
        a, b, shear = s[..., 0], s[..., 1], s[..., 2] ** 2
        c = nu * (a + b) if plane == "strain" else np.zeros_like(a)
    return np.asarray(np.sqrt(np.maximum(((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) / 2.0 + 3.0 * shear, 0.0)))


@cite("zienkiewicz_zhu_1992", note="patch recovery; patches grow where they have too few points")
def recover_stress(solution: ModelSolution, case: str | None = None) -> RecoveredStress:
    """The smooth stress of one load case (module notes)."""
    m = solution.model
    v = _recover(m.mesh, solution.full_stress(case, _SAMPLES[m.mesh.element]), m.material_of) \
        if m.problem.thin is None else _beside_thin(solution, case)
    nu, across = np.array([a.nu for a in m.materials])[m.material_of], None
    if m.dim == 2 and m.plane == "strain":
        across, v = v[..., 2], v[..., [0, 1, 3]]
    return RecoveredStress(m.mesh, v, m.plane, nu, across)


def recover_stresses(solution: ModelSolution, cases: Sequence[str] | None = None) -> dict[str, RecoveredStress]:
    """The smooth stresses of several load cases, all of them if nothing is given. The polynomials of a patch are fitted
    for all cases at once, so that ten cases take little longer than one."""
    m = solution.model
    names = list(solution.names if cases is None else cases)
    if m.problem.thin is not None or m.dim == 2 or len(names) < 2:
        return {c: recover_stress(solution, c) for c in names}
    s = np.concatenate([solution.full_stress(c, _SAMPLES[m.mesh.element]) for c in names], axis=2)
    v, k = _recover(m.mesh, s, m.material_of), s.shape[2] // len(names)
    nu = np.array([a.nu for a in m.materials])[m.material_of]
    return {c: RecoveredStress(m.mesh, v[..., i * k:(i + 1) * k], m.plane, nu) for i, c in enumerate(names)}


def _beside_thin(solution: ModelSolution, case: str | None) -> np.ndarray:
    """The smooth stress of ordinary and of thin cells, each kind as a mesh of its own. A thin cell bends by itself: one
    point in its middle knows half of its stress, and the good points are two on the line through its middle and the
    wall."""
    m, thin = solution.model, solution.model.problem.thin
    assert thin is not None
    out = np.empty((m.mesh.n_cells, m.mesh.ref.n_nodes, m.problem.k))
    for kind in (thin < 0, thin >= 0):
        on = np.flatnonzero(kind)
        if not len(on):
            continue
        n = 1 if thin[on[0]] < 0 else 2
        s, X = np.empty((len(on), n, m.problem.k)), np.empty((len(on), n, 3))
        for axis in np.unique(thin[on]).tolist():
            of = np.flatnonzero(thin[on] == axis)
            x = np.zeros((n, 3))
            if n == 2:
                x[:, axis] = [-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)]
            g = m.problem.at(QuadratureRule("hex", x, np.full(n, 8.0 / n), 1, "good points"), on[of])
            s[of], X[of] = solution.full_stress(case, geometry=g, cells=on[of]), g.x
        out[on] = _recover(Mesh(m.mesh.points, m.mesh.cells[on], m.mesh.element), s, m.material_of[on], X)
    return out


def local_spread(solution: ModelSolution, recovered: RecoveredStress, case: str | None = None,
                 at: tuple[int, int] | None = None) -> float:
    """How far the von Mises stresses of the single cells are from the smooth one at a node: the largest difference over
    the smooth value. ``at``: a cell and the number of its node; default is the place of the largest smooth stress. The
    smooth value is usually several times closer to the truth than this; where the difference is large the mesh is too
    coarse to say much about that point."""
    return spread_of(solution, recovered.von_mises(), lambda g, cells: von_mises_of(
        solution.full_stress(case, geometry=g, cells=cells), solution.model.plane), at)


def spread_of(solution: ModelSolution, smooth: np.ndarray, own: Callable[[kn.Geometry, np.ndarray], np.ndarray],
              at: tuple[int, int] | None = None) -> float:
    """:func:`local_spread` of any field: its ``smooth`` values (n_cells, nodes per cell), and ``own(geometry, cells)``,
    those (cells, points) of the single cells."""
    m = solution.model
    ref = m.mesh.ref
    c, a = np.unravel_index(int(np.argmax(smooth)), smooth.shape) if at is None else at
    node = m.mesh.cells[c, a]
    cells = np.flatnonzero((m.mesh.cells == node).any(axis=1) & (m.material_of == m.material_of[c]))
    q = QuadratureRule(ref.cell, ref.nodes, np.ones(len(ref.nodes)), 0, "nodes")
    g = kn.geometry(ref, m.mesh.points[m.mesh.cells[cells]], q, check=False)
    raw = own(g, cells)[m.mesh.cells[cells] == node]
    top = float(smooth[c, a])
    return float(np.abs(raw - top).max() / top) if top > 0.0 else 0.0


def smooth_field(mesh: Mesh, field: Callable[[int], np.ndarray], region: np.ndarray) -> np.ndarray:
    """The recovery for any field: ``field(degree)`` gives (n_cells, points, k) at the rule of that degree, ``region``
    (n_cells,) says where it may jump. Result (n_cells, nodes per cell, k)."""
    return _recover(mesh, field(_SAMPLES[mesh.element]), region)


def _recover(mesh: Mesh, s: np.ndarray, region: np.ndarray, X: np.ndarray | None = None) -> np.ndarray:
    """(n_cells, nodes, k) from the values ``s`` (n_cells, points, k) at the sampling rule or at ``X`` (n_cells, points,
    dim)."""
    ref, dim, nv = mesh.ref, mesh.dim, mesh.ref.n_vertices
    if X is None:
        X = np.einsum("qn,cni->cqi", ref.shape(rule(ref.cell, _SAMPLES[mesh.element]).points), mesh.cell_points())
    # patches: a vertex and a material
    code = mesh.cells[:, :nv] * (int(region.max()) + 1) + region[:, None]
    uniq, back = np.unique(code, return_inverse=True)
    back = back.reshape(code.shape)
    n = len(uniq)
    centre = np.zeros((n, dim))
    centre[back] = mesh.points[mesh.cells[:, :nv]]
    S = sp.csr_matrix((np.ones(back.size), (back.ravel(), np.repeat(np.arange(mesh.n_cells), nv))),
                      shape=(n, mesh.n_cells))
    e = _powers(dim, ref.degree)
    coef = np.zeros((n, len(e), s.shape[2]))
    axes = np.tile(np.eye(dim), (n, 1, 1))                                        # of the polynomials of every patch
    edge = _edge_patches(mesh, back, n)
    near = 1.0 + ref.degree
    for todo, start in ((np.flatnonzero(~edge), 0), (np.flatnonzero(edge), 1)):
        P = _wider(sp.csr_matrix(S[todo]), S, start)
        # the full degree, if need be with one ring more; then one degree less; in the end the mean of a wide patch
        for terms, rings in ((e, (0, 1)), (_powers(dim, ref.degree - 1), (0, 1)), (e[:1], (4,))):
            for ring in rings:
                if not len(todo):
                    break
                P1 = _wider(P, S, ring)
                fits = [_fit(P1[i:i + _PATCHES], X, s, centre[todo[i:i + _PATCHES]], terms, start * near)
                        for i in range(0, len(todo), _PATCHES)]
                c, a, good = (np.concatenate(v) for v in zip(*fits, strict=True))
                coef[todo[good], :c.shape[1]], axes[todo[good]] = c[good], a[good]
                todo, P = todo[~good], P[~good]
    # every node of a cell: vertices from their own patch, the others from the vertices of their edge (or of the cell)
    W = ref.vertex_weights()
    W = np.where(W > 1e-12, 1.0, 0.0)
    W /= W.sum(axis=1, keepdims=True)
    N = mesh.cell_points()
    out = np.zeros((mesh.n_cells, ref.n_nodes, s.shape[2]))
    for v in range(nv):
        on = np.flatnonzero(W[:, v] > 0.0)
        p = back[:, v]
        x = np.einsum("cni,cij->cnj", N[:, on] - centre[p][:, None], axes[p])
        out[:, on] += W[on, v][None, :, None] * np.einsum("cne,cek->cnk", _monomials(x, e), coef[p])
    return out


def _wider(P: sp.csr_matrix, S: sp.csr_matrix, rings: int) -> sp.csr_matrix:
    """The patches with more rings of cells of the same material (``S``: vertex × cell)."""
    for _ in range(rings):
        P = sp.csr_matrix((P @ S.T) @ S)
        P.data[:] = 1.0
    return P


def _edge_patches(mesh: Mesh, back: np.ndarray, n: int) -> np.ndarray:
    """(n,) True for the vertices at the edge of their material (a facet of only one cell of it)."""
    ref = mesh.ref
    nv = get(ref.facet_element).n_vertices if ref.dim > 1 else 1
    F = back[:, np.array(ref.facets)[:, :nv]].reshape(-1, nv)
    _, inv, count = np.unique(np.sort(F, axis=1), axis=0, return_inverse=True, return_counts=True)
    out = np.zeros(n, bool)
    out[F[count[inv.ravel()] == 1]] = True
    return out


def _fit(P: sp.csr_matrix, X: np.ndarray, s: np.ndarray, centre: np.ndarray, e: np.ndarray, near: float
         ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Least squares polynomials of the patches ``P`` (patch × cell): coefficients, axes, and where the points suffice.
    ``near``: points count less with their distance, e^{−(near · r/R)²}. This is for one-sided patches at an edge: they
    need points from deeper inside to see the slope, which must not decide alone (2 for linear, 3 for quadratic cells:
    measured, GA5)."""
    n, nq = P.shape[0], X.shape[1]
    row = np.repeat(np.arange(n), np.diff(P.indptr))
    r = X[P.indices] - centre[row][:, None]                                           # (pairs, points, dim)
    d = np.linalg.norm(r, axis=2)
    h = np.maximum(np.maximum.reduceat(d.max(axis=1), P.indptr[:-1]), 1e-300)
    # axes in which the points spread equally in all directions: one layer of cells is a long, thin patch
    count = np.bincount(row, minlength=n) * nq
    first = P.indptr[:-1]                                                             # every patch has a cell at least
    C = np.add.reduceat(np.einsum("pqi,pqj->pij", r, r), first)
    lam, Q = np.linalg.eigh(C / np.maximum(count, 1)[:, None, None])
    lam = np.maximum(lam, 1e-8 * np.maximum(lam[:, -1:], 1e-300))
    T = Q / (2.0 * np.sqrt(lam))[:, None, :]
    M = _monomials(np.einsum("pqi,pij->pqj", r, T[row]), e)
    W = M * np.exp(-(near * d / h[row][:, None]) ** 2)[..., None]
    A = np.add.reduceat(np.einsum("pqa,pqb->pab", W, M), first)
    b = np.add.reduceat(np.einsum("pqa,pqk->pak", W, s[P.indices]), first)
    w = np.linalg.eigvalsh(A)
    good = (count >= len(e) + (len(e) > 1)) & (w[:, 0] > 1e-5 * w[:, -1])
    c = np.zeros_like(b)
    c[good] = np.linalg.solve(A[good], b[good])
    return c, T, good


# ------------------------------------------------------------------------------------------------ error
@dataclass(frozen=True)
class ErrorEstimate:
    """Energy error per cell ``cells`` (n_cells,), ``total`` = √Σ, ``energy`` = energy norm of the solution √(u·K u)."""

    cells: np.ndarray
    total: float
    energy: float

    @property
    def relative(self) -> float:
        """Estimated part of the energy norm that the mesh misses, 0 … 1."""
        size = np.hypot(self.energy, self.total)
        return float(self.total / size) if size > 0.0 else 0.0


@cite("zienkiewicz_zhu_1987", "zienkiewicz_zhu_1992", note="error energy from the recovered stress")
def estimate_error(solution: ModelSolution, case: str | None = None, recovered: RecoveredStress | None = None
                   ) -> ErrorEstimate:
    """See the module notes."""
    m = solution.model
    r = recover_stress(solution, case) if recovered is None else recovered
    parts, energy = [], 0.0
    for piece in m.problem.pieces():
        d, s, g, S = _difference(solution, case, r, piece)
        w = g.dV * (m.thickness if m.dim == 2 else 1.0)
        parts.append((((d @ S) * d).sum(axis=2) * w).sum(axis=1))
        energy += float((((s @ S) * s).sum(axis=2) * w).sum())
    cells = np.concatenate(parts)
    return ErrorEstimate(np.sqrt(np.maximum(cells, 0.0)), float(np.sqrt(max(cells.sum(), 0.0))),
                         float(np.sqrt(max(energy, 0.0))))


def _difference(solution: ModelSolution, case: str | None, r: RecoveredStress, cells: np.ndarray | None = None
                ) -> tuple[np.ndarray, np.ndarray, kn.Geometry, np.ndarray]:
    """σ* − σ_h and σ_h at a rule of twice the order in ``cells`` (default all), its geometry, and D⁻¹ (k, k), or per
    cell if there are several materials."""
    m = solution.model
    pick: Any = slice(None) if cells is None else cells
    g = m.problem.at(rule(m.mesh.ref.cell, 2 * m.mesh.ref.degree), cells)
    s = solution.stress(case, geometry=g, cells=cells)
    if m.axes is not None:
        return g.N @ r.cells[pick] - s, s, g, np.linalg.inv(m.problem.D[pick])
    first = np.unique(m.material_of, return_index=True)[1]
    each = np.zeros((len(m.materials), m.problem.k, m.problem.k))
    own = 1.0 if m.factor is None else m.factor[:, None, None]                             # of the matrix of a material
    each[m.material_of[first]] = np.linalg.inv(m.problem.D[None] if m.problem.D.ndim == 2 else m.problem.D[first]
                                               / (1.0 if m.factor is None else m.factor[first][:, None, None]))
    S = (each[m.material_of] / own)[pick] if m.problem.D.ndim == 3 else each[0]
    return g.N @ r.cells[pick] - s, s, g, S


def goal_error(solution: ModelSolution, goal: Goal | np.ndarray, case: str | None = None
               ) -> tuple[float, np.ndarray, float]:
    """Error of the number J: (estimate of J(u) − J(u_h), part of each cell, J(u_h)).

    ``goal``: a :class:`~toporlogy.fem.mesh.goals.Goal`, or weights (n_dof,) of the displacements of the mesh. The
    second solution has the goal as its load and the supports of the model with zero values. With the error e of the
    first and e* of the second solution, J(e) = a(e, e*), and both are estimated from recovered stresses."""
    m = solution.model
    j = goal if isinstance(goal, Goal) else Goal("weights", np.asarray(goal, float))
    dual, sign = j.second(solution)
    d1, _, g, S = _difference(solution, case, recover_stress(solution, case))
    d2, _, _, _ = _difference(dual, "goal", recover_stress(dual, "goal"))
    w = g.dV * (m.thickness if m.dim == 2 else 1.0)
    cells = sign * (((d1 @ S) * d2).sum(axis=2) * w).sum(axis=1)
    return float(cells.sum()), cells, j.value(solution, case)


# ------------------------------------------------------------------------------------------------ new meshes
def cell_size(mesh: Mesh) -> np.ndarray:
    """Edge of the regular cell with the same area or volume."""
    V = mesh.points[mesh.cells[:, :mesh.ref.n_vertices]]
    if mesh.ref.cell == "tri":
        a, b = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
        return np.asarray(np.sqrt(2.0 * np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / np.sqrt(3.0)))
    if mesh.ref.cell == "quad":
        a, b = V[:, 2] - V[:, 0], V[:, 3] - V[:, 1]
        return np.asarray(np.sqrt(np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) / 2.0))
    if mesh.ref.cell == "tet":
        return np.asarray((np.sqrt(2.0) * np.abs(np.linalg.det(V[:, 1:] - V[:, :1]))) ** (1.0 / 3.0))
    q = rule("hex", 3)
    return np.asarray(kn.geometry(mesh.ref, mesh.cell_points(), q).dV.sum(axis=1) ** (1.0 / 3.0))


@cite("li_bettess_1997", note="fewest cells for a given error; formula derived here")
def refined_sizes(mesh: Mesh, error: np.ndarray, wanted: float, shrink: float = 0.1, grow: float = 2.0) -> np.ndarray:
    """New edge length per cell (n_cells,) for the total error ``wanted``, from the errors ``error`` of the cells. One
    step changes a size by a factor between ``shrink`` and ``grow``."""
    p, d = mesh.ref.degree, mesh.dim
    h = cell_size(mesh)
    e2 = np.maximum(error ** 2, 1e-30 * max(float((error ** 2).sum()), 1e-300))
    # least Σ (h/h')^d under Σ e² (h'/h)^{2p} = wanted²: (h'/h)^{2p+d} = c / e²
    r = e2 ** (-1.0 / (2 * p + d))
    c = (wanted ** 2 / float((e2 * r ** (2 * p)).sum())) ** (1.0 / (2 * p))
    return np.asarray(h * np.clip(c * r, shrink, grow))


@dataclass(frozen=True)
class AdaptStep:
    """One round: cells, unknowns, estimated relative energy error, largest recovered von Mises stress and its place,
    the value and the estimated error of the goal (if there is one), largest stress at the watched places."""

    cells: int
    unknowns: int
    error: float
    stress: float
    place: tuple[float, ...]
    goal: float | None = None
    goal_error: float | None = None
    watched: float | None = None


@dataclass
class Adapted:
    """Result of :func:`adapt`: the last solution, all rounds, ``reached`` (the wanted error), ``notes``; ``growing``:
    the largest stress (at the watched places, if there are any) has no finite value on these meshes."""

    solution: ModelSolution
    steps: list[AdaptStep]
    reached: bool
    notes: list[str] = field(default_factory=list)
    growing: bool = False

    def table(self) -> str:
        watch = self.steps[-1].watched is not None
        head = f"{'cells':>9} {'unknowns':>9} {'error':>8} " + (f"{'watched stress':>15} " if watch else "") + \
            f"{'largest stress':>15}  at"
        rows = [f"{s.cells:>9} {s.unknowns:>9} {100 * s.error:>7.2f}% "
                + (f"{s.watched:>15.5g} " if s.watched is not None else "") + f"{s.stress:>15.5g}  "
                + ", ".join(f"{v:.4g}" for v in s.place)
                + ("" if s.goal is None else f"   goal {s.goal:.6g} ± {abs(s.goal_error or 0.0):.2g}")
                for s in self.steps]
        return "\n".join([head, *rows])


def adapt(mesher: Callable[[Any], Mesh], setup: Callable[[Mesh], ElasticModel], size: float, error: float = 0.02,
          goal: Callable[[ElasticModel], Goal | np.ndarray] | None = None, peak: float | None = None,
          watch: Callable[[ElasticModel], np.ndarray] | None = None, rounds: int = 12, max_cells: int = 200_000,
          growth: float = 0.35, solver: str = "auto", solve: Callable[[ElasticModel], ModelSolution] | None = None,
          estimate: Callable[..., ErrorEstimate] = estimate_error) -> Adapted:
    """Mesh, solve, estimate, mesh again, until the relative error is below ``error`` in every load case.

    Parameters
    ----------
    mesher : callable
        Mesh for a size: ``lambda h: mesh_outline(part, h, "T6")``. It gets the number ``size`` first and a
        :class:`~toporlogy.fem.mesh.planar.SizeField` afterwards. A mesher that takes numbers only (tetrahedra of one
        size) is recognised by its error and gets one smaller size for the whole body.
    setup : callable
        Mesh → :class:`~toporlogy.fem.mesh.model.ElasticModel` with supports and loads.
    goal : callable, optional
        Model → weights of the displacements (:func:`goal_error`); then ``error`` is the wanted error of that number,
        relative to its value, and the mesh is refined for it.
    peak : float, optional
        Wanted certainty of the largest von Mises stress. A small error of the energy says little about one point. The
        cells with more than 80 % of the largest stress are made smaller by the factor 0.6 in every further round, until
        the largest stress changes by less than this part of it. With cells of order p the error that is left is then
        about 0.6^p / (1 − 0.6^p) of the last change.
    watch : callable, optional
        Model → numbers of the nodes where the largest stress matters. ``peak`` then looks at these only, and not at the
        infinite stress in the corner of a support.
    solve, estimate : callable, optional
        Another way to a solution than ``model.solve(solver)``, and the estimate that belongs to it, with the arguments
        and the result of :func:`estimate_error`: a whole history on every mesh
        (:mod:`toporlogy.fem.mesh.adapt_history`). Its states count as load cases.

    No mesher makes exactly the cells it is asked for. The number of cells is compared with the number asked for after
    every round, and the next sizes are corrected if there were too few.
    """
    if not 0.0 < error < 1.0 or (peak is not None and not 0.0 < peak < 1.0):
        raise ValueError(f"error and peak between 0 and 1, got {error!r}, {peak!r}")
    steps: list[AdaptStep] = []
    notes: list[str] = []
    ask: Any = float(size)
    uniform, reached = False, False
    bias, hope, wanted = 1.0, 0.0, 0.9                              # hope: cells asked for; wanted: part of the error
    solution: ModelSolution | None = None
    cells, one = np.ones(1), float(size)
    for turn in range(rounds):
        try:
            try:
                mesh = mesher(ask)
            except TooManyCells:
                raise
            except (TypeError, ValueError):
                if turn != 1 or not isinstance(ask, SizeField):
                    raise
                uniform = True
                mesh = mesher(one)
        except TooManyCells as e:
            if solution is None:
                raise
            notes.append(f"stopped at {steps[-1].cells} cells: the next mesh {e}")
            break
        if mesh.n_cells > max_cells and solution is not None:
            notes.append(f"stopped at {steps[-1].cells} cells: the next mesh would have {mesh.n_cells}, more than "
                         f"{max_cells}")
            break
        if hope > 0.0 and not uniform:
            # quadrilaterals come out smaller than asked for; other surplus cells are due to the shape of the part
            bias = float(np.clip(bias * (mesh.n_cells / hope) ** (1.0 / mesh.dim), 0.4,
                                 1.3 if mesh.ref.cell == "quad" else 1.0))
        model = setup(mesh)
        solution = model.solve(solver) if solve is None else solve(model)
        good, cells, step, mises = _measure(solution, model, goal, error, None if watch is None else watch(model),
                                            estimate)
        steps.append(step)
        peaks = _peaks(steps)
        settled = peak is None or (len(steps) > 1 and abs(peaks[-1] / max(peaks[-2], 1e-300) - 1.0) <= peak)
        if good and settled:
            reached = True
            break
        if good and len(steps) > 4 and _grows(peaks) and _grows(peaks[:-1]):                         # no use to go on
            break
        if turn == rounds - 1:
            notes.append(f"the {'largest stress did not settle' if good else 'wanted error was not reached'} in "
                         f"{rounds} rounds")
            break
        if not good and len(steps) > 1 and step.error > 0.9 * steps[-2].error:       # little gain: ask for more
            wanted *= 0.85
        h = cell_size(mesh)
        now = float(np.sqrt((cells ** 2).sum()))
        one = float(np.median(h) * np.clip((wanted / now) ** (1.0 / mesh.ref.degree), 0.4, 0.95))
        if uniform:
            ask = one if not good else 0.6 * float(np.median(h))
            continue
        new = np.minimum(refined_sizes(mesh, cells, wanted), float(size))
        if peak is not None:
            top = mises > 0.8 * peaks[-1]
            new[top] = np.minimum(new[top], 0.6 * h[top])
        hope = float(((h / new) ** mesh.dim).sum())
        # the radius of a disc or ball as large as the regular cell
        ask = SizeField(float(size), growth, mesh.cell_centroids(), np.minimum(bias * new, float(size)),
                        h * {"tri": 0.371, "quad": 0.564, "tet": 0.304, "hex": 0.62}[mesh.ref.cell])
    if solution is None:
        raise ModelError("at least one round is needed")
    notes += _growing(steps)
    return Adapted(solution, steps, reached, notes, _grows(_peaks(steps)))


def _measure(solution: ModelSolution, model: ElasticModel,
             goal: Callable[[ElasticModel], Goal | np.ndarray] | None, error: float, watch: np.ndarray | None = None,
             estimate: Callable[..., ErrorEstimate] = estimate_error
             ) -> tuple[bool, np.ndarray, AdaptStep, np.ndarray]:
    """(good enough, error of each cell, step, largest von Mises stress of each cell at the nodes ``watch``). The errors
    are divided by the allowed total; of several load cases the largest counts in every cell, so that a mesh for one
    does not forget the others."""
    good, worst, both = True, 0.0, np.zeros(model.mesh.n_cells)
    mises = np.zeros(model.mesh.n_cells)
    top, place = -1.0, np.zeros(model.dim)
    value: float | None = None
    value_error: float | None = None
    j = None if goal is None else goal(model)
    only = j.case if isinstance(j, Goal) else None
    for name in solution.names if only is None else [only]:
        r = recover_stress(solution, name)
        s, x = r.largest()
        here = r.von_mises()
        if watch is not None:
            here = np.where(np.isin(model.mesh.cells, watch), here, 0.0)
        mises = np.maximum(mises, here.max(axis=1))
        if s > top:
            top, place = s, x
        if j is None:
            e = estimate(solution, name, r)
            size = float(np.hypot(e.energy, e.total))
            relative, mine = e.relative, e.cells / max(error * size, 1e-300)
            good &= relative <= error
        else:
            err, parts, now = goal_error(solution, j, name)
            if isinstance(j, Goal) and abs(now) <= _NOTHING * j.size(solution, name):
                raise GoalError(f"the {j.name} is zero in the case {name!r}; there is no relative error of nothing. A "
                                "goal can name one load case")
            allowed = max(error * abs(now), 1e-300)
            relative, mine = abs(err) / max(abs(now), 1e-300), np.sqrt(np.abs(parts) / allowed)
            good &= abs(err) <= allowed and float(np.abs(parts).sum()) <= 4.0 * allowed        # no luck with the signs
            if value is None or relative >= worst:
                value, value_error = now, err
        worst = max(worst, relative)
        both = np.maximum(both, mine)
    at = tuple(float(v) for v in place)
    seen = None if watch is None else float(mises.max(initial=0.0))
    return good, both, AdaptStep(model.mesh.n_cells, model.n, worst, top, at, value, value_error, seen), mises


def _peaks(steps: list[AdaptStep]) -> list[float]:
    return [s.stress if s.watched is None else s.watched for s in steps]


def _grows(v: list[float]) -> bool:
    """Do the last three values go on growing by much the same amount or more?"""
    if len(v) < 3:
        return False
    a, b, c = v[-3:]
    return c > 1.05 * b and (c - b) > 0.6 * (b - a) > 0.0


def _growing(steps: list[AdaptStep]) -> list[str]:
    """The largest stress of the last rounds: does it settle?"""
    if _grows([s.stress for s in steps]):
        a, b, c = (s.stress for s in steps[-3:])
        at = ", ".join(f"{v:.4g}" for v in steps[-1].place)
        return [f"the largest stress still grows ({a:.4g}, {b:.4g}, {c:.4g}) at ({at}): there is no finite value at a "
                "sharp inner corner, at a point load or at the end of a support. Use a fillet, spread the load, or "
                "read the stress at some distance"]
    return []
