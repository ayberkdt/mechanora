"""Isoparametric mapping, the detJ check, and element kernels (stiffness, mass, conduction, loads, facet terms).

Mapping: ``x(ξ) = Σ_n N_n(ξ) X_n``, ``J = ∂x/∂ξ`` (dim × dim), ``∂N/∂x = ∂N/∂ξ · J⁻¹``, ``dV = w · detJ``.
detJ is checked at every point of the rule in use and at the reference nodes (:func:`check_jacobian`); the sign is
kept, never its absolute value: an inverted cell raises :class:`InvertedElementError`, a collapsed one
:class:`DegenerateElementError`, both naming the cells.

Voigt order and strain convention of :mod:`toporlogy.core.tensor`: 3-D ``[εx, εy, εz, γyz, γxz, γxy]``, 2-D
``[εx, εy, γxy]`` (engineering shear). Element DOFs are node-major: (u, v[, w]) per node in local node order.
2-D integrals carry the thickness ``t`` (plane stress or plane strain is decided by the D the caller passes).

**Bodies of revolution.** A mesh in the plane is half of the section of the body: x is the distance from the axis x = 0
and y runs along it (:func:`check_beside_axis`). :func:`all_around` and :func:`facets_all_around` make volumes and areas
of the whole turn, dV = 2π x dA, so that every integral above is one over the whole body. There are four strains,
``[εx, εy, εz, γxy]`` with z around the axis and εz = u/x (:func:`ring_strain_matrix`).

**Cells that keep their volume.** A material that hardly changes its volume makes cells stiff that ask for this at more
points than their displacements can serve. :func:`mean_volume` replaces a change of volume in every cell by the nearest
constant or linear function, :func:`soft_strains` does so in strain matrices (B̄ of Hughes 1980), and
:func:`volume_degrees` knows what each kind of cell can bear (``docs/foundations/prereg/FD_M03_rubber.md``).
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from toporlogy.core.mass_properties import ElementMoments
from toporlogy.core.tensor import voigt_pairs
from toporlogy.fem.mesh.quadrature import QuadratureRule, rule, symmetric_rule
from toporlogy.fem.mesh.reference import ReferenceElement, get
from toporlogy.references import cite

__all__ = ["InvertedElementError", "DegenerateElementError", "DETJ_TOL", "Geometry", "geometry", "check_jacobian",
           "element_scale", "strain_matrix", "stiffness", "mass", "cell_moments", "lumped_mass_hrz", "conduction",
           "body_load", "FacetGeometry", "facet_geometry", "facet_load", "facet_mass", "facet_reference", "gradients",
           "stiffness_degree", "is_curved", "default_degree", "BLOCK_BYTES", "cell_blocks", "btcb", "bts", "part_of",
           "cell_rule", "check_beside_axis", "all_around", "facets_all_around", "ring_strain_matrix", "ring_degree",
           "prestress_stiffness", "NEARLY_CONSTANT_VOLUME", "volume_degrees", "mean_volume", "mean_volume_back",
           "soft_strains", "volume_basis", "volume_fit"]

DETJ_TOL = 1e-12
"""detJ < −DETJ_TOL · s_e is an inverted cell, |detJ| ≤ DETJ_TOL · s_e a degenerate one; s_e = (longest edge)^dim."""


class InvertedElementError(ValueError):
    """A cell with negative detJ somewhere (inverted or folded node order)."""

    code = "inverted_element"

    def __init__(self, msg: str, elements: np.ndarray) -> None:
        super().__init__(msg)
        self.elements = elements


class DegenerateElementError(ValueError):
    """A cell with detJ ≈ 0 somewhere (collapsed nodes, zero area/volume)."""

    code = "degenerate_element"

    def __init__(self, msg: str, elements: np.ndarray) -> None:
        super().__init__(msg)
        self.elements = elements


_CELL_EDGES = {"line": ((0, 1),), "quad": ((0, 1), (1, 2), (2, 3), (3, 0)),
               "hex": ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6),
                       (3, 7)),
               "tri": ((0, 1), (1, 2), (2, 0)), "tet": ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)),
               "wedge": ((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)),
               "pyramid": ((0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4))}


def element_scale(ref: ReferenceElement, X: np.ndarray) -> np.ndarray:
    """(ne,) s_e = (longest straight vertex-to-vertex edge)^dim of each cell (X: (ne, n_nodes, dim))."""
    e = np.array(_CELL_EDGES[ref.cell])
    L = np.linalg.norm(X[:, e[:, 0]] - X[:, e[:, 1]], axis=-1).max(axis=1)
    return L ** ref.dim


def check_jacobian(detJ: np.ndarray, scale: np.ndarray, cells: np.ndarray | None = None, what: str = "") -> None:
    """Raise if any detJ (ne, npts) is negative or ≈ 0 relative to the cell scale (ne,). ``cells``: global cell
    numbers for the message (default 0 … ne − 1)."""
    ids = np.arange(len(detJ)) if cells is None else np.asarray(cells)
    rel = detJ / scale[:, None]
    neg = (rel < -DETJ_TOL).any(axis=1)
    if neg.any():
        bad = ids[neg]
        raise InvertedElementError(f"{int(neg.sum())} inverted cell(s){what} (detJ < 0 at a quadrature point or "
                                   f"node), first: {bad[:10].tolist()}; min detJ/s_e = {rel.min():.3e}", bad)
    deg = (np.abs(rel) <= DETJ_TOL).any(axis=1)
    if deg.any():
        bad = ids[deg]
        raise DegenerateElementError(f"{int(deg.sum())} degenerate cell(s){what} (|detJ| ≤ {DETJ_TOL:g} s_e), "
                                     f"first: {bad[:10].tolist()}", bad)


@dataclass(frozen=True)
class Geometry:
    """Mapped quadrature data of a set of cells: points x (ne, nq, dim), J (ne, nq, dim, dim), detJ (ne, nq),
    physical gradients dNdx (ne, nq, n_nodes, dim), N (nq, n_nodes) and dV = w detJ (ne, nq)."""

    ref: ReferenceElement
    rule: QuadratureRule
    x: np.ndarray
    J: np.ndarray
    detJ: np.ndarray
    dNdx: np.ndarray
    N: np.ndarray
    dV: np.ndarray


def part_of(g: Geometry, cells: slice | np.ndarray) -> Geometry:
    """The data of some of the cells."""
    return replace(g, x=g.x[cells], J=g.J[cells], detJ=g.detJ[cells], dNdx=g.dNdx[cells], dV=g.dV[cells])


def check_beside_axis(X: np.ndarray) -> None:
    """Refuse cells with nodes ``X`` (ne, n_nodes, 2) of a body of revolution that reach over the axis x = 0."""
    over = (X[..., 0] < -1e-9 * float(np.ptp(X.reshape(-1, 2), axis=0).max())).any(axis=1)
    if over.any():
        bad = np.flatnonzero(over)
        raise InvertedElementError(f"{len(bad)} cell(s) of a body of revolution reach over the axis x = 0, first: "
                                   f"{bad[:10].tolist()}", bad)


def all_around(g: Geometry) -> Geometry:
    """``g`` for a body of revolution: dV is the volume of the ring that a point makes, 2π x dA."""
    return replace(g, dV=2.0 * np.pi * g.x[..., 0] * g.dV)


def _jacobian(X: np.ndarray, dN: np.ndarray) -> np.ndarray:
    """J[e, q, i, j] = Σ_n X[e, n, i] dN[q, n, j] (batched matrix products)."""
    return np.swapaxes(X, 1, 2)[:, None] @ dN[None]


def geometry(ref: ReferenceElement, X: np.ndarray, q: QuadratureRule, cells: np.ndarray | None = None,
             check: bool = True) -> Geometry:
    """Map rule ``q`` onto the cells with node coordinates X (ne, n_nodes, dim); detJ checked unless ``check`` is
    False (only for tests that need the raw values)."""
    X = np.asarray(X, float)
    if X.ndim != 3 or X.shape[1:] != (ref.n_nodes, ref.dim):
        raise ValueError(f"{ref.name}: node coordinates must be (ne, {ref.n_nodes}, {ref.dim}), got {X.shape}")
    N = ref.shape(q.points)
    dN = ref.grad(q.points)
    J = _jacobian(X, dN)
    detJ = np.linalg.det(J)
    if check:
        Jn = _jacobian(X, ref.grad(ref.nodes))
        check_jacobian(np.concatenate([detJ, np.linalg.det(Jn)], axis=1), element_scale(ref, X), cells)
    invJ = np.linalg.inv(J)
    dNdx = dN[None] @ invJ                                     # (ne, nq, n, dim)
    x = N[None] @ X                                            # (ne, nq, dim)
    return Geometry(ref, q, x, J, detJ, dNdx, N, q.weights[None, :] * detJ)


def stiffness_degree(ref: ReferenceElement) -> int:
    """Quadrature degree that integrates Bᵀ D B exactly on affine simplices / parallelograms. T11 would need 6 for the
    square of its bubble alone; 5 are enough for all products with the other functions and a linear stress."""
    if ref.bubble:
        return 4 if ref.dim == 2 else 5
    return 2 * ref.degree if ref.kind == "Q" else 2 * (ref.degree - 1)


def cell_rule(ref: ReferenceElement, X: np.ndarray, around: bool = False) -> QuadratureRule:
    """The points for the stiffness of cells ``X`` if none are asked for: :func:`rule` with :func:`default_degree`;
    around an axis and in T7 and T11 a rule that is the same from every corner."""
    if not (around or ref.bubble):
        return rule(ref.cell, default_degree(ref, X))
    return symmetric_rule(ref.cell, stiffness_degree(ref) if ref.bubble else ring_degree(ref))


def is_curved(ref: ReferenceElement, X: np.ndarray, rtol: float = 1e-12) -> bool:
    """Whether any cell's higher-order nodes lie off the straight-sided (vertex-interpolated) position by more than
    ``rtol`` of the longest edge of the cell. X: (ne, n_nodes, dim) cell node coordinates."""
    if ref.degree == 1:
        return False
    W = ref.vertex_weights()
    Xn = np.einsum("nv,evi->eni", W, X[:, :ref.n_vertices])
    dev = np.abs(X - Xn).max(axis=(1, 2))
    return bool(np.any(dev > rtol * element_scale(ref, X) ** (1.0 / ref.dim)))


def default_degree(ref: ReferenceElement, X: np.ndarray) -> int:
    """Default quadrature degree: :func:`stiffness_degree`, plus 1 for a curved quadratic tetrahedron (T10), whose
    affine patch integrand cof(J)·∇N has degree 3 (``docs/foundations/F4_RATES.md``, R05; ``prereg/
    F2fix_curved_t10_degree.md``). Affine T10 and every other element keep :func:`stiffness_degree`."""
    d = stiffness_degree(ref)
    if ref.name == "T10" and is_curved(ref, X):
        d += 1
    return d


def ring_degree(ref: ReferenceElement) -> int:
    """Quadrature degree of the stiffness of a body of revolution. The way around adds one to :func:`stiffness_degree`,
    which the points of quadrilaterals hold already. Triangles get two more: one point would leave a linear one a motion
    without energy, and quadratic ones with curved sides need it for a constant stress."""
    return stiffness_degree(ref) + (1 if ref.kind == "Q" else 2)


def ring_strain_matrix(g: Geometry) -> np.ndarray:
    """B (ne, nq, 4, 2 · n_nodes) of a body of revolution for the strains ∂u/∂x, ∂v/∂y, u/x, ∂u/∂y + ∂v/∂x. On the axis,
    where u = 0, u/x is its limit ∂u/∂x."""
    ne, nq, n, _ = g.dNdx.shape
    B = np.zeros((ne, nq, 4, 2 * n))
    B[..., [0, 1, 3], :] = strain_matrix(g.dNdx)
    x = g.x[..., 0]
    far = x > 1e-9 * np.abs(g.x[..., 0]).max(initial=0.0)
    around = np.divide(np.broadcast_to(g.N, (ne, nq, n)), np.where(far, x, 1.0)[..., None])
    B[..., 2, 0::2] = np.where(far[..., None], around, g.dNdx[..., 0])
    return B


NEARLY_CONSTANT_VOLUME = 0.45
"""Poisson's ratio from which on the cells of a part change their volume together (bulk over shear modulus 29/3)."""


def volume_degrees(ref: ReferenceElement, nu: np.ndarray) -> np.ndarray:
    """(cells,) what :func:`mean_volume` does with cells of Poisson's ratio ``nu``: −1 nothing, below
    :data:`NEARLY_CONSTANT_VOLUME`; otherwise 0, a constant change of volume, in Q4 and H8 and 1, a linear one, in Q9,
    T7 and T11. T3, T4, T6 and T10 have no such pair that is good: the first two are too stiff in any case, the others
    are with a linear one, and with a constant one their stresses lose an order (T7 and T11 are made for this)."""
    kept = ref.degree - 1 if ref.kind == "Q" or ref.bubble else -1
    return np.where(np.asarray(nu, float) >= NEARLY_CONSTANT_VOLUME - 1e-12, kept, -1)


def volume_basis(g: Geometry, own: Geometry, degree: Any) -> np.ndarray:
    """(cells, points of ``g``, n) the functions 1 and, for cells of ``degree`` 1, the coordinates."""
    d = np.asarray(degree)
    if not (d == 1).any():
        return np.ones((*g.x.shape[:2], 1))
    middle = np.einsum("eqi,eq->ei", own.x, own.dV) / own.dV.sum(axis=1)[:, None]
    size = np.ptp(own.x, axis=1).max(axis=1)
    P = np.concatenate([np.ones((*g.x.shape[:2], 1)), (g.x - middle[:, None]) / size[:, None, None]], axis=2)
    if d.ndim:
        P[d < 1, :, 1:] = 0.0
    return P


def volume_fit(own: Geometry, degree: Any) -> tuple[np.ndarray, np.ndarray]:
    """Weighted functions (cells, n, points) and their matrix (cells, n, n)."""
    P = volume_basis(own, own, degree)
    PW = np.swapaxes(P, 1, 2) * own.dV[:, None]
    A = PW @ P
    if np.ndim(degree) and A.shape[1] > 1:
        few, i = np.flatnonzero(np.asarray(degree) < 1), np.arange(1, A.shape[1])
        A[few[:, None], i, i] = 1.0                                                     # functions that are not there
    return PW, A


def mean_volume(v: np.ndarray, own: Geometry, degree: Any, g: Geometry | None = None,
                there: np.ndarray | None = None) -> np.ndarray:
    """``v`` (cells, points of ``own``, m) replaced by the nearest polynomials of ``degree`` (0 or 1; one number or one
    per cell), at the points of ``g`` (default ``own``). Cells of degree −1 keep ``v``, or ``there`` at the points of
    ``g``. Nearest: the smallest mean square over the volume of the cell."""
    PW, A = volume_fit(own, degree)
    out = volume_basis(own if g is None else g, own, degree) @ np.linalg.solve(A, PW @ v)
    if np.ndim(degree):
        kept = np.asarray(degree) < 0
        out[kept] = (v if there is None else there)[kept]
    return np.asarray(out)


def mean_volume_back(y: np.ndarray, own: Geometry, degree: Any) -> np.ndarray:
    """The transposed of :func:`mean_volume` at its own points: Σ_q y_q (mean v)_q = Σ_q (back y)_q v_q."""
    PW, A = volume_fit(own, degree)
    out = np.swapaxes(PW, 1, 2) @ np.linalg.solve(A, np.swapaxes(volume_basis(own, own, degree), 1, 2) @ y)
    if np.ndim(degree):
        kept = np.asarray(degree) < 0
        out[kept] = y[kept]
    return np.asarray(out)


@cite("hughes_1980")
def soft_strains(B: np.ndarray, own: Geometry, degree: Any, n: int, g: Geometry | None = None,
                 there: np.ndarray | None = None) -> np.ndarray:
    """Strain matrices ``B`` (cells, points of ``own``, k, …) whose change of volume, the sum of the first ``n`` rows,
    is that of :func:`mean_volume`; what it differs by is shared by these rows, so shears and differences of the normal
    strains stay. ``there``: the matrices at the points of ``g``, which are changed and returned instead."""
    out = B if g is None or there is None else there
    b = B[:, :, :n].sum(axis=2)
    old = b if out is B else out[:, :, :n].sum(axis=2)
    out[:, :, :n] += ((mean_volume(b, own, degree, None if out is B else g, old) - old) / float(n))[:, :, None]
    return out


def strain_matrix(dNdx: np.ndarray) -> np.ndarray:
    """B (..., k, n_nodes · dim) from physical gradients (..., n_nodes, dim); k = 3 (2-D) or 6 (3-D)."""
    *lead, n, dim = dNdx.shape
    gx = dNdx[..., 0]
    gy = dNdx[..., 1]
    if dim == 2:
        B = np.zeros((*lead, 3, 2 * n))
        B[..., 0, 0::2] = gx
        B[..., 1, 1::2] = gy
        B[..., 2, 0::2] = gy
        B[..., 2, 1::2] = gx
        return B
    gz = dNdx[..., 2]
    B = np.zeros((*lead, 6, 3 * n))
    B[..., 0, 0::3] = gx
    B[..., 1, 1::3] = gy
    B[..., 2, 2::3] = gz
    B[..., 3, 1::3] = gz
    B[..., 3, 2::3] = gy
    B[..., 4, 0::3] = gz
    B[..., 4, 2::3] = gx
    B[..., 5, 0::3] = gy
    B[..., 5, 1::3] = gx
    return B


BLOCK_BYTES = 1 << 21
"""Work space of :func:`btcb` per block of cells (2 MiB): the intermediate C B stays in the cache of one core."""


def cell_blocks(ne: int, bytes_per_cell: int) -> list[slice]:
    """Consecutive blocks of cells whose work arrays of ``bytes_per_cell`` fit into :data:`BLOCK_BYTES`."""
    m = max(1, BLOCK_BYTES // max(1, int(bytes_per_cell)))
    return [slice(i, min(i + m, ne)) for i in range(0, ne, m)]


def btcb(B: np.ndarray, C: np.ndarray, w: np.ndarray, left: np.ndarray | None = None) -> np.ndarray:
    """Element matrices ``K_e = Σ_q w_q A_qᵀ C_q B_q`` (ne, m, n) with A = ``left`` (default B).

    ``B`` (ne, nq, k, n), ``left`` (ne, nq, l, m), weights ``w`` (ne, nq); ``C`` is one matrix (l, k), one per cell
    (ne, l, k) or one per point (ne, nq, l, k). Two matrix products instead of one sum over four operands: C B per
    point, then AᵀCB per cell with the points stacked, O(l k n + l m n) per point instead of O(l k m n) (prereg
    ``docs/foundations/prereg/SE1_element_products.md``). The cells go through in blocks (:func:`cell_blocks`), so the
    work space does not grow with the mesh. ``C`` is used as given: a tangent that is not symmetric gives an element
    matrix that is not symmetric."""
    A = B if left is None else left
    ne, nq, k, n = B.shape
    lrow, m = A.shape[2], A.shape[3]
    if A.shape[:2] != (ne, nq) or w.shape != (ne, nq):
        raise ValueError(f"btcb: B {B.shape}, left {A.shape} and w {w.shape} do not belong together")
    if C.shape not in ((lrow, k), (ne, lrow, k), (ne, nq, lrow, k)):
        raise ValueError(f"btcb: C must be ({lrow}, {k}), one per cell or one per point, got {C.shape}")
    dtype = np.result_type(A, B, C, w)
    K = np.empty((ne, m, n), dtype)
    blocks = cell_blocks(ne, nq * lrow * n * dtype.itemsize)
    if not blocks:
        return K
    work = np.empty((blocks[0].stop, nq, lrow, n), dtype)
    for s in blocks:
        CB = work[:s.stop - s.start]
        np.matmul(C if C.ndim == 2 else C[s] if C.ndim == 4 else C[s][:, None], B[s], out=CB)
        CB *= w[s][:, :, None, None]
        np.matmul(A[s].reshape(-1, nq * lrow, m).transpose(0, 2, 1), CB.reshape(-1, nq * lrow, n), out=K[s])
    return K


def bts(B: np.ndarray, s: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Element vectors ``f_e = Σ_q w_q B_qᵀ s_q`` (ne, n); B (ne, nq, k, n), s (ne, nq, k), w (ne, nq)."""
    ne, nq, k, n = B.shape
    if s.shape != (ne, nq, k) or w.shape != (ne, nq):
        raise ValueError(f"bts: B {B.shape}, s {s.shape} and w {w.shape} do not belong together")
    return np.matmul((s * w[..., None]).reshape(ne, 1, nq * k), B.reshape(ne, nq * k, n))[:, 0]


def _per_cell(D: np.ndarray, ne: int, k: int) -> np.ndarray:
    D = np.asarray(D, float)
    if D.shape == (k, k):
        return np.broadcast_to(D, (ne, k, k))
    if D.shape == (ne, k, k):
        return D
    raise ValueError(f"D must be ({k}, {k}) or ({ne}, {k}, {k}), got {D.shape}")


def stiffness(g: Geometry, D: np.ndarray, thickness: float = 1.0, B: np.ndarray | None = None) -> np.ndarray:
    """Element stiffness (ne, nloc, nloc), ``Σ_q Bᵀ D B dV`` (· t in 2-D); D (k, k) or one per cell (ne, k, k); ``B``
    (ne, nq, k, nloc) other than :func:`strain_matrix`."""
    dim = g.ref.dim
    B = strain_matrix(g.dNdx) if B is None else B
    Dc = _per_cell(D, B.shape[0], B.shape[2])
    w = g.dV * (thickness if dim == 2 else 1.0)
    K = np.einsum("eqki,ekl,eqlj,eq->eij", B, Dc, B, w, optimize=True)
    return 0.5 * (K + np.swapaxes(K, 1, 2))


def prestress_stiffness(dNdx: np.ndarray, s: np.ndarray, w: np.ndarray) -> np.ndarray:
    """What the stresses ``s`` (ne, nq, Voigt) that are there already add to the stiffness, ``Σ_q ∂N_a/∂x_i s_ij
    ∂N_b/∂x_j w`` in every component (ne, nn · dim, nn · dim); ``dNdx`` (ne, nq, nn, dim), ``w`` the volumes."""
    ne, nq, nn, dim = dNdx.shape
    S = np.zeros((ne, nq, dim, dim))
    for v, (i, j) in enumerate(voigt_pairs(dim)):
        S[..., i, j] = S[..., j, i] = s[..., v]
    out = np.zeros((ne, nn, dim, nn, dim))
    for b in cell_blocks(ne, 8 * nq * len(voigt_pairs(dim)) * nn * dim):
        k = btcb(np.ascontiguousarray(dNdx[b].transpose(0, 1, 3, 2)), S[b], w[b])
        for c in range(dim):
            out[b, :, c, :, c] = k
    return out.reshape(ne, nn * dim, nn * dim)


def mass(g: Geometry, rho: float | np.ndarray = 1.0, ncomp: int | None = None, thickness: float = 1.0) -> np.ndarray:
    """Consistent mass (ne, nloc, nloc), ``ρ Σ_q N Nᵀ dV`` per component (node-major DOFs); ``ncomp`` defaults to
    the spatial dimension; ρ scalar or one per cell."""
    ncomp = g.ref.dim if ncomp is None else int(ncomp)
    r = np.broadcast_to(np.asarray(rho, float), (g.dV.shape[0],))
    w = g.dV * r[:, None] * (thickness if g.ref.dim == 2 else 1.0)
    m = np.einsum("qa,qb,eq->eab", g.N, g.N, w)
    return np.einsum("eab,ij->eaibj", m, np.eye(ncomp)).reshape(len(m), g.ref.n_nodes * ncomp, -1)


def cell_moments(ref: ReferenceElement, X: np.ndarray, thickness: float = 1.0) -> ElementMoments:
    """Volume, centre and central second moment of every cell with nodes ``X`` (ne, nn, dim), exact also for curved
    cells: x xᵀ det J is a polynomial. 2-D cells are plates of ``thickness`` about the plane z = 0."""
    p, dim = int(ref.degree), int(ref.dim)
    degree = (dim + 2) * p - 1 if ref.kind == "Q" else 2 * p + dim * (p - 1)
    g = geometry(ref, X, rule(ref.cell, degree))
    w = g.dV * (thickness if dim == 2 else 1.0)
    V = w.sum(axis=1)
    near = X.mean(axis=1)
    d = g.x - near[:, None, :]
    first = np.einsum("eq,eqi->ei", w, d) / V[:, None]
    d = d - first[:, None, :]
    S = np.zeros((len(X), 3, 3))
    S[:, :dim, :dim] = np.einsum("eq,eqi,eqj->eij", w, d, d, optimize=True) / V[:, None, None]
    if dim == 2:
        S[:, 2, 2] = thickness ** 2 / 12.0
    c = np.zeros((len(X), 3))
    c[:, :dim] = near + first
    return ElementMoments(V, c, S)


@cite("hinton_rock_zienkiewicz_1976")
def lumped_mass_hrz(M: np.ndarray) -> np.ndarray:
    """Hinton–Rock–Zienkiewicz (1976) lumping of consistent element masses (ne, n, n): the diagonal, scaled so that
    each element keeps its total mass (sum of all entries). Positive for every Lagrange element, unlike row sums of
    T6 / T10, whose vertex rows sum to zero or less. Returns (ne, n)."""
    d = np.diagonal(M, axis1=1, axis2=2)
    return d * (M.sum(axis=(1, 2)) / d.sum(axis=1))[:, None]


def conduction(g: Geometry, k: float | np.ndarray = 1.0, thickness: float = 1.0) -> np.ndarray:
    """Element conduction (ne, n, n), ``Σ_q ∇N κ ∇Nᵀ dV``; κ scalar, one per cell (ne,), or a tensor (dim, dim) /
    (ne, dim, dim)."""
    ne, dim = g.dV.shape[0], g.ref.dim
    kk = np.asarray(k, float)
    if kk.ndim == 0 or kk.shape == (ne,):
        kt = np.broadcast_to(kk, (ne,))[:, None, None] * np.eye(dim)
    else:
        kt = _per_cell(kk, ne, dim)
    w = g.dV * (thickness if dim == 2 else 1.0)
    return np.einsum("eqai,eij,eqbj,eq->eab", g.dNdx, kt, g.dNdx, w, optimize=True)


def _values(f: Any, x: np.ndarray, ncomp: int) -> np.ndarray:
    """Evaluate a constant (ncomp,) or a callable x (..., dim) → (..., ncomp) at points x (ne, nq, dim)."""
    if callable(f):
        return np.asarray(f(x.reshape(-1, x.shape[-1])), float).reshape(x.shape[0], x.shape[1], ncomp)
    return np.broadcast_to(np.asarray(f, float).reshape(ncomp), (*x.shape[:2], ncomp))


def body_load(g: Geometry, b: Any, ncomp: int | None = None, thickness: float = 1.0) -> np.ndarray:
    """Consistent element loads (ne, nloc) of a body force b (constant vector or callable of x)."""
    ncomp = g.ref.dim if ncomp is None else int(ncomp)
    v = _values(b, g.x, ncomp)
    w = g.dV * (thickness if g.ref.dim == 2 else 1.0)
    return np.einsum("qa,eqi,eq->eai", g.N, v, w).reshape(len(w), -1)


def gradients(g: Geometry, Ue: np.ndarray) -> np.ndarray:
    """∇u at the quadrature points (ne, nq, ncomp, dim) of element nodal values Ue (ne, n_nodes, ncomp)."""
    return np.einsum("eni,eqnj->eqij", Ue, g.dNdx)


# ---------------------------------------------------------------------------------------------- facets
@dataclass(frozen=True)
class FacetGeometry:
    """Mapped quadrature data on facets: points x (nf, nq, dim), outward unit normals n (nf, nq, dim), surface
    measure dS = w |J_s| (nf, nq), facet shape functions N (nq, nfn)."""

    ref: ReferenceElement
    x: np.ndarray
    normal: np.ndarray
    dS: np.ndarray
    N: np.ndarray


def facet_geometry(facet_ref: ReferenceElement, Xf: np.ndarray, cell_centroid: np.ndarray,
                   degree: int) -> FacetGeometry:
    """Facet points (nf, nfn, dim) of a dim-D mesh, facet element ``facet_ref`` (dimension dim − 1); the normal points
    out of the owning cell with ``cell_centroid`` (nf, dim), the mean of its vertices. The side is a property of the
    facet: it is read once from the flat facet through its vertices. Asked at every point of a facet that bends into
    its cell, as at a bore, "away from the centroid" can turn the normal over."""
    q = rule(facet_ref.cell, degree)
    N = facet_ref.shape(q.points)
    dN = facet_ref.grad(q.points)                              # (nq, nfn, dim - 1)
    T = np.einsum("fni,qnj->fqij", Xf, dN)                     # tangents (nf, nq, dim, dim - 1)
    dim = Xf.shape[2]
    if dim == 2:
        t = T[..., 0]
        nrm = np.stack([t[..., 1], -t[..., 0]], axis=-1)
    else:
        nrm = np.cross(T[..., 0], T[..., 1])
    js = np.linalg.norm(nrm, axis=-1)
    L = np.linalg.norm(Xf[:, :, None, :] - Xf[:, None, :, :], axis=-1).max(axis=(1, 2))
    if (js <= DETJ_TOL * (L ** (dim - 1))[:, None]).any():
        bad = np.flatnonzero((js <= DETJ_TOL * (L ** (dim - 1))[:, None]).any(axis=1))
        raise DegenerateElementError(f"{len(bad)} degenerate facet(s), first: {bad[:10].tolist()}", bad)
    n = nrm / js[..., None]
    x = np.einsum("qn,fni->fqi", N, Xf)
    V = Xf[:, :facet_ref.n_vertices]
    if dim == 2:
        t = V[:, 1] - V[:, 0]
        flat = np.stack([t[:, 1], -t[:, 0]], axis=-1)
    else:
        flat = np.cross(V[:, 1] - V[:, 0], V[:, -1] - V[:, 0])
    side = np.einsum("fi,fi->f", flat, V.mean(axis=1) - cell_centroid)
    n = np.where((side < 0)[:, None, None], -n, n)
    return FacetGeometry(facet_ref, x, n, q.weights[None, :] * js, N)


def facets_all_around(fg: FacetGeometry) -> FacetGeometry:
    """``fg`` for a body of revolution: dS is the area of the ring that a point makes, 2π x ds."""
    return replace(fg, dS=2.0 * np.pi * np.maximum(fg.x[..., 0], 0.0) * fg.dS)


def facet_load(fg: FacetGeometry, traction: Any = None, pressure: Any = None, ncomp: int | None = None,
               thickness: float = 1.0) -> np.ndarray:
    """Consistent facet loads (nf, nfn · ncomp) of a traction vector t or a pressure p (t = −p n, positive
    pressure pushes into the body); constants or callables of x. A scalar flux uses ``traction`` with ncomp = 1."""
    dim = fg.x.shape[2]
    ncomp = dim if ncomp is None else int(ncomp)
    if (traction is None) == (pressure is None):
        raise ValueError("give exactly one of traction, pressure")
    if pressure is not None:
        if ncomp != dim:
            raise ValueError("pressure acts on a vector field (ncomp = dim)")
        p = _values(pressure, fg.x, 1)[..., 0]
        v = -p[..., None] * fg.normal
    else:
        v = _values(traction, fg.x, ncomp)
    w = fg.dS * (thickness if dim == 2 else 1.0)
    return np.einsum("qa,fqi,fq->fai", fg.N, v, w).reshape(len(w), -1)


def facet_mass(fg: FacetGeometry, coef: float = 1.0, thickness: float = 1.0) -> np.ndarray:
    """Scalar facet matrix ``coef Σ_q N Nᵀ dS`` (nf, nfn, nfn) (Robin / convection term h ∫ T v)."""
    w = fg.dS * coef * (thickness if fg.x.shape[2] == 2 else 1.0)
    return np.einsum("qa,qb,fq->fab", fg.N, fg.N, w)


def facet_reference(ref: ReferenceElement) -> ReferenceElement:
    """Reference element of the facets of ``ref``."""
    if not ref.facet_element:
        raise ValueError(f"{ref.name} has no facet element")
    return get(ref.facet_element)

