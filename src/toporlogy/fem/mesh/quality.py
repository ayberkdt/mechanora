"""Cell quality (scale- and rotation-invariant) and a Jacobian positivity certificate.

Quality is *sampled*: at the reference nodes and a quadrature rule of degree 2k (k = element degree). With
``J = ∂x/∂ξ`` and ``A`` the Jacobian of the map from the reference cell to the ideal regular cell (identity for Q4, Q9,
H8; equilateral triangle / regular tetrahedron of unit edges for T3, T6 / T4, T10; prism and pyramid with all edges
equal), ``S = J A⁻¹`` and d the dimension:

* mean ratio ``q = d · sgn(det S) |det S|^{2/d} / ‖S‖_F²``: 1 for the ideal cell, → 0 for a sliver, negative if the
  cell is inverted at that sample;
* scaled Jacobian ``SJ = det S / Π_j ‖S e_j‖`` (columns): 1 for the ideal cell; it does NOT see a sliver tetrahedron
  whose columns stay orthogonal (use ``q`` or ``κ``);
* condition ``κ = σmax(S) / σmin(S)`` (inf if singular);
* ``edge_ratio`` longest / shortest straight vertex-to-vertex edge;
* ``detj_min_rel`` sampled min of detJ / s_e (s_e = (longest edge)^d, as in :mod:`~toporlogy.fem.mesh.kernels`).

q, SJ and κ are invariant under ``x → c R x + t``. No universal acceptance threshold exists: :func:`flag_cells` takes
the threshold from the caller.

The *certificate* is separate. detJ is a polynomial of degree m = d(k − 1) in the barycentric coordinates
(simplices) or n per variable (Q4: 1, Q9: 3, H8: 2, H20 and H27: 5), on prisms the product of both, on pyramids a
polynomial in the coordinates of the cube that is collapsed to the tip. Its Bernstein coefficients follow exactly from
its values at as many places and their minimum is a lower bound of detJ over the whole cell. Cells whose bound is not
positive are cut into parts, twice at most, which brings the bound closer (:func:`determinant_bound`). ``certified``
means that bound is positive (relative to s_e, above ``DETJ_TOL``): then detJ > 0 everywhere in the cell, not just at
the samples. A cell whose samples are positive but whose bound is not is *uncertain* (an inversion between sample points
is possible).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import cache, cached_property
from itertools import combinations, product
from math import comb, factorial, prod
from typing import Any

import numpy as np

from toporlogy.fem.mesh.kernels import _CELL_EDGES, DETJ_TOL, element_scale
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import ReferenceElement, get

__all__ = ["CellQuality", "cell_quality", "determinant_bound", "flag_cells", "ideal_jacobian", "quality_from_nodes",
           "sampled_detj"]

_S3 = np.sqrt(3.0)
_IDEAL = {
    "quad": np.eye(2), "hex": np.eye(3),
    "tri": np.array([[1.0, 0.5], [0.0, _S3 / 2]]),
    "tet": np.array([[1.0, 0.5, 0.5], [0.0, _S3 / 2, _S3 / 6], [0.0, 0.0, np.sqrt(2.0 / 3.0)]]),
    "wedge": np.array([[1.0, 0.5, 0.0], [0.0, _S3 / 2, 0.0], [0.0, 0.0, 0.5]]),
    "pyramid": np.diag([1.0, 1.0, np.sqrt(2.0)]),
}


def ideal_jacobian(ref: ReferenceElement) -> np.ndarray:
    """A: Jacobian of the map from the reference cell to the ideal (regular, unit-edge for simplices) cell."""
    if ref.cell not in _IDEAL:
        raise ValueError(f"no shape quality for {ref.name} (a {ref.cell}); needs a 2-D or 3-D cell")
    return _IDEAL[ref.cell]


def _samples(ref: ReferenceElement) -> np.ndarray:
    P = ref.nodes
    if ref.cell == "pyramid":                              # at the tip J depends on the way there: along the four edges
        near = 1e-9 * np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1]], float) + [0.0, 0.0, 1.0]
        P = np.vstack([np.delete(P, 4, axis=0), near])
    return np.vstack([P, rule(ref.cell, 2 * ref.degree).points])


def _jacobians(ref: ReferenceElement, X: np.ndarray, xi: np.ndarray) -> np.ndarray:
    X = np.asarray(X, float)
    if X.ndim != 3 or X.shape[1:] != (ref.n_nodes, ref.dim):
        raise ValueError(f"{ref.name}: node coordinates must be (ne, {ref.n_nodes}, {ref.dim}), got {X.shape}")
    return np.einsum("eni,qnj->eqij", X, ref.grad(xi))


def sampled_detj(mesh: Mesh) -> tuple[np.ndarray, np.ndarray]:
    """(detJ (ne, nq), s_e (ne,)) at the reference nodes and the degree-2k rule; signed, nothing is raised."""
    ref = mesh.ref
    X = mesh.cell_points()
    return np.linalg.det(_jacobians(ref, X, _samples(ref))), element_scale(ref, X)


@dataclass(frozen=True)
class CellQuality:
    """Per-cell quality (arrays of length n_cells); see the module docstring for the definitions."""

    element: str
    mean_ratio_min: np.ndarray
    scaled_jacobian_min: np.ndarray
    condition_max: np.ndarray
    edge_ratio: np.ndarray
    detj_min_rel: np.ndarray
    bound_rel: np.ndarray          # min Bernstein coefficient of detJ / s_e (lower bound over the whole cell)
    certified: np.ndarray          # bound_rel > DETJ_TOL

    @property
    def inverted(self) -> np.ndarray:
        """Cell ids with a negative sampled detJ (beyond ``DETJ_TOL``)."""
        return np.flatnonzero(self.detj_min_rel < -DETJ_TOL)

    @property
    def uncertain(self) -> np.ndarray:
        """Cell ids whose samples are positive but whose positivity is not certified."""
        return np.flatnonzero((self.detj_min_rel >= -DETJ_TOL) & ~self.certified)

    def histogram(self, field: str = "mean_ratio_min", bins: int = 10) -> tuple[np.ndarray, np.ndarray]:
        """(counts, edges) of a per-cell field; the worst id is ``worst(field)``."""
        return np.histogram(getattr(self, field), bins=bins)

    def worst(self, field: str = "mean_ratio_min") -> int:
        """Id of the worst cell (smallest value; for ``condition_max`` / ``edge_ratio`` the largest)."""
        v = getattr(self, field)
        return int(np.argmax(v) if field in ("condition_max", "edge_ratio") else np.argmin(v))


def _edge_ratio(ref: ReferenceElement, X: np.ndarray) -> np.ndarray:
    e = np.array(_CELL_EDGES[ref.cell])
    L = np.linalg.norm(X[:, e[:, 0]] - X[:, e[:, 1]], axis=-1)
    lo = L.min(axis=1)
    return np.where(lo > 0, L.max(axis=1) / np.where(lo > 0, lo, 1.0), np.inf)


# ---------------------------------------------------------------------------------------- Bernstein lower bound
def _multinomial(a: Any) -> float:
    return float(factorial(int(sum(a))) / prod(factorial(int(i)) for i in a))


@dataclass(frozen=True)
class _Bernstein:
    """Polynomials on a simplex (``simplex`` corners, degree m; 0 corners: none) times intervals [0, 1] (degrees n)."""

    simplex: int
    m: int
    n: tuple[int, ...]

    @cached_property
    def _exponents(self) -> np.ndarray:
        return np.array([a for a in product(range(self.m + 1), repeat=self.simplex) if sum(a) == self.m])

    @cached_property
    def places(self) -> np.ndarray:
        """As many places as functions, inside: (places, simplex + len(n))."""
        lam = (self._exponents + 1.0) / (self.m + self.simplex) if self.simplex else np.zeros((1, 0))
        ts = [(np.arange(n + 1) + 0.5) / (n + 1) for n in self.n]
        T = np.stack([g.ravel() for g in np.meshgrid(*ts, indexing="ij")], axis=1) if ts else np.zeros((1, 0))
        return np.concatenate([np.repeat(lam, len(T), axis=0), np.tile(T, (len(lam), 1))], axis=1)

    def at(self, P: np.ndarray) -> np.ndarray:
        """(places, functions)."""
        out = np.ones((len(P), 1))
        if self.simplex:
            L = P[:, :self.simplex]
            out = np.stack([_multinomial(a) * np.prod(L ** a, axis=1) for a in self._exponents], axis=1)
        for k, n in enumerate(self.n):
            t = P[:, self.simplex + k]
            line = np.stack([comb(n, i) * t ** i * (1 - t) ** (n - i) for i in range(n + 1)], axis=1)
            out = (out[:, :, None] * line[:, None, :]).reshape(len(P), -1)
        return out

    @cached_property
    def inverse(self) -> np.ndarray:
        return np.asarray(np.linalg.inv(self.at(self.places)))

    @cached_property
    def halves(self) -> np.ndarray:
        """(parts, functions, functions): the coefficients on the 2^d parts of the cell from those on the whole."""
        corners = np.eye(self.simplex)
        mid = {(a, b): 0.5 * (corners[a] + corners[b]) for a, b in combinations(range(self.simplex), 2)}
        if self.simplex == 0:
            parts = [np.zeros((0, 0))]
        elif self.simplex == 3:
            parts = [np.array(v) for v in ((corners[0], mid[0, 1], mid[0, 2]), (mid[0, 1], corners[1], mid[1, 2]),
                                           (mid[0, 2], mid[1, 2], corners[2]), (mid[0, 1], mid[1, 2], mid[0, 2]))]
        else:
            parts = [np.array(v) for v in (
                (corners[0], mid[0, 1], mid[0, 2], mid[0, 3]), (mid[0, 1], corners[1], mid[1, 2], mid[1, 3]),
                (mid[0, 2], mid[1, 2], corners[2], mid[2, 3]), (mid[0, 3], mid[1, 3], mid[2, 3], corners[3]),
                *((mid[0, 1], mid[2, 3], *pair) for pair in ((mid[0, 2], mid[1, 2]), (mid[1, 2], mid[1, 3]),
                                                             (mid[1, 3], mid[0, 3]), (mid[0, 3], mid[0, 2]))))]
        out, P = [], self.places
        for V in parts:
            for k in product((0.0, 0.5), repeat=len(self.n)):
                T = 0.5 * P[:, self.simplex:] + np.array(k)
                out.append(self.inverse @ self.at(np.concatenate([P[:, :self.simplex] @ V, T], axis=1)))
        return np.array(out)


@cache
def _det_space(cell: str, degree: int) -> _Bernstein:
    """The polynomials that hold detJ of an element."""
    r = degree
    if cell in ("tri", "tet"):
        d = 2 if cell == "tri" else 3
        return _Bernstein(d + 1, d * (r - 1), ())
    if cell == "wedge":
        return _Bernstein(3, 3 * r - 2, (3 * r - 1,))
    n: dict[str, tuple[tuple[int, ...], tuple[int, ...]]] = {
        "quad": ((1, 1), (3, 3)), "hex": ((2, 2, 2), (5, 5, 5)), "pyramid": ((2, 2, 0), (5, 5, 3))}
    return _Bernstein(0, 0, n[cell][r - 1])


def _det_coefficients(ref: ReferenceElement, X: np.ndarray) -> np.ndarray:
    """(cells, functions) Bernstein coefficients of detJ."""
    b = _det_space(ref.cell, ref.degree)
    P = b.places
    if ref.cell in ("tri", "tet"):
        xi = P[:, 1:]
    elif ref.cell == "wedge":
        xi = np.column_stack([P[:, 1:3], 2 * P[:, 3] - 1])
    elif ref.cell == "pyramid":
        xi = np.column_stack([(2 * P[:, 0] - 1) * (1 - P[:, 2]), (2 * P[:, 1] - 1) * (1 - P[:, 2]), P[:, 2]])
    else:
        xi = 2 * P - 1
    return np.asarray(np.linalg.det(_jacobians(ref, X, xi)) @ b.inverse.T)


def determinant_bound(ref: ReferenceElement, X: np.ndarray, levels: int = 0) -> np.ndarray:
    """(cells,) a lower bound of detJ over each cell: the smallest Bernstein coefficient. Where it is not positive the
    cell is cut into 2^d parts, whose coefficients lie closer to the values, up to ``levels`` times."""
    c = _det_coefficients(ref, np.asarray(X, float))
    low = c.min(axis=1)
    if levels and c.shape[1] > 1:
        H = _det_space(ref.cell, ref.degree).halves
        for i in np.flatnonzero(low <= 0.0).tolist():
            parts, sure = c[i][None], np.inf
            for _ in range(levels):
                parts = np.einsum("pab,cb->cpa", H, parts).reshape(-1, c.shape[1])
                least = parts.min(axis=1)
                done = least > 0.0
                sure = min(sure, float(least[done].min(initial=np.inf)))
                parts = parts[~done]
                if not len(parts):
                    break
            low[i] = min(sure, float(parts.min(initial=np.inf)))
    return np.asarray(low)


def quality_from_nodes(ref: ReferenceElement, X: np.ndarray) -> CellQuality:
    """:class:`CellQuality` of cells with node coordinates X (ne, n_nodes, dim) of element ``ref``."""
    A = ideal_jacobian(ref)
    d = ref.dim
    X = np.asarray(X, float)
    J = _jacobians(ref, X, _samples(ref))
    S = J @ np.linalg.inv(A)
    det = np.linalg.det(S)
    fro2 = (S ** 2).sum(axis=(-1, -2))
    q = d * np.sign(det) * np.abs(det) ** (2.0 / d) / np.where(fro2 > 0, fro2, 1.0)
    cn = np.linalg.norm(S, axis=-2).prod(axis=-1)
    sj = np.where(cn > 0, det / np.where(cn > 0, cn, 1.0), 0.0)
    sv = np.linalg.svd(S, compute_uv=False)
    with np.errstate(divide="ignore"):
        kappa = np.where(sv[..., -1] > 0, sv[..., 0] / np.where(sv[..., -1] > 0, sv[..., -1], 1.0), np.inf)
    scale = element_scale(ref, X)
    dj = np.linalg.det(J)
    bound = determinant_bound(ref, X, levels=2) / scale
    return CellQuality(ref.name, q.min(axis=1), sj.min(axis=1), kappa.max(axis=1), _edge_ratio(ref, X),
                       dj.min(axis=1) / scale, bound, bound > DETJ_TOL)


def cell_quality(mesh: Mesh) -> CellQuality:
    """Quality and Jacobian certificate of every cell of ``mesh`` (T3, T6, Q4, Q9, T4, T10, H8)."""
    return quality_from_nodes(get(mesh.element), mesh.cell_points())


def flag_cells(quality: CellQuality, mean_ratio: float) -> np.ndarray:
    """Cell ids with mean ratio below the caller's threshold, any non-finite value, or an inverted sample."""
    bad = (quality.mean_ratio_min < mean_ratio) | ~np.isfinite(quality.mean_ratio_min) | \
        (quality.detj_min_rel < -DETJ_TOL)
    return np.flatnonzero(bad)
