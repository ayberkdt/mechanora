"""Point location by inverse isoparametric map, and interpolation at located points.

For physical points p: candidate cells from a KD-tree on per-cell boxes, then ξ with x(ξ) = p in each of them.

**Boxes.** A simplex deviates from the flat one through its corners by no more than B = Λ max|δ|, where δ are the ways
from the flat to the real places of its other nodes and Λ the largest sum of their |N| (3/2 for ten nodes); its box is
that of the corners and B more. The box of a cell of the tensor kind is taken on a reference lattice and padded by
10 % of its size. Both get 1e-9 of the mesh diameter more.

**Simplices.** ξ₀ of the flat one is a product with a matrix. A straight cell is done with that. A curved one can hold
the point only if no coordinate of ξ₀ falls short by more than B times the length of its gradient; the others are
dropped, which leaves few for Newton.

**Newton's method** on ``r(ξ) = x(ξ) − p`` starts at the reference centroid with step halving. Let ``g(ξ) = min(ξ₁ …
ξ_d, 1 − Σξ)`` (simplices) or ``1 − max|ξ_i|`` (tensor cells); ``g > tol`` is interior, ``|g| ≤ tol`` on the boundary,
``g < −tol`` outside (``tol`` in reference coordinates, default 1e-10).

Result per point (deterministic): exactly one interior cell → ``INSIDE``; two or more interior cells (overlapping
cells, an invalid mesh) → ``AMBIGUOUS``, lowest cell id; only boundary hits (a facet, edge or vertex shared by
cells) → ``BOUNDARY``, lowest cell id; no hit → ``OUTSIDE``, cell −1, ξ = NaN. :func:`interpolate` returns NaN
outside: there is no nearest-neighbour extrapolation.
"""
from __future__ import annotations

import functools
from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.reference import ReferenceElement, get

__all__ = ["INSIDE", "BOUNDARY", "OUTSIDE", "AMBIGUOUS", "Location", "inverse_map", "locate", "interpolate"]

INSIDE, BOUNDARY, OUTSIDE, AMBIGUOUS = 0, 1, 2, 3


@dataclass(frozen=True)
class Location:
    """cell (n,) int (−1 outside), xi (n, dim) reference coordinates (NaN outside), status (n,) int8,
    n_hits (n,) number of cells that contain the point (interior or boundary)."""

    cell: np.ndarray
    xi: np.ndarray
    status: np.ndarray
    n_hits: np.ndarray


def _map(ref: ReferenceElement, X: np.ndarray, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """x (m, dim) and J (m, dim, dim) of m (cell, ξ) pairs: X (m, nn, dim), xi (m, dim)."""
    return np.einsum("mn,mni->mi", ref.shape(xi), X), np.einsum("mni,mnj->mij", X, ref.grad(xi))


def _inside_measure(ref: ReferenceElement, xi: np.ndarray) -> np.ndarray:
    if ref.kind == "Q":
        return 1.0 - np.abs(xi).max(axis=1)
    return np.minimum(xi.min(axis=1), 1.0 - xi.sum(axis=1))


def inverse_map(ref: ReferenceElement, X: np.ndarray, p: np.ndarray,
                max_iter: int = 60) -> tuple[np.ndarray, np.ndarray]:
    """ξ with x(ξ) = p for m (cell, point) pairs; X (m, n_nodes, dim), p (m, dim). Newton from the reference centroid
    with step halving (the residual norm must not grow). Returns (ξ (m, dim), converged (m,)); converged means the
    last step was below 1e-13 and the residual below 1e-9 of the cell size."""
    X = np.asarray(X, float)
    middle = X.mean(axis=1)                                     # so that small cells far from the origin lose no digits
    X, p = X - middle[:, None], np.asarray(p, float) - middle
    m = len(p)
    xi = np.tile(ref.nodes[:ref.n_vertices].mean(axis=0), (m, 1))
    h = np.linalg.norm(X.max(axis=1) - X.min(axis=1), axis=1)
    step = np.full(m, np.inf)
    k: np.ndarray = np.arange(m)                                                  # the pairs that still move
    for _ in range(max_iter):
        if not len(k):
            break
        Xk, pk, at = X[k], p[k], xi[k]
        x, J = _map(ref, Xk, at)
        r = x - pk
        ok = np.abs(np.linalg.det(J)) > 0
        delta = np.zeros_like(at)
        delta[ok] = np.linalg.solve(J[ok], r[ok][..., None])[..., 0]
        r0 = np.linalg.norm(r, axis=1)
        lam: np.ndarray = np.ones(len(k))
        new = at - delta
        try_: np.ndarray = np.flatnonzero(ok & (np.linalg.norm(delta, axis=1) > 1e-15))
        for _ in range(10):
            rn = np.linalg.norm(_map(ref, Xk[try_], new[try_])[0] - pk[try_], axis=1)
            try_ = try_[rn > r0[try_] * (1 + 1e-12)]
            if not len(try_):
                break
            lam[try_] *= 0.5
            new[try_] = at[try_] - lam[try_, None] * delta[try_]
        step[k] = np.where(ok, np.abs(new - at).max(axis=1), np.inf)
        xi[k] = new
        k = k[(step[k] > 1e-14) & ok]
    r = np.linalg.norm(_map(ref, X, xi)[0] - p, axis=1)
    return xi, (step <= 1e-13) & (r <= 1e-9 * np.maximum(h, 1e-300))


CHUNK = 40_000                                                                      # points that are looked for at once


@functools.cache
def _bulge_factor(element: str) -> float:
    """Λ: the largest sum of |N| over the nodes of a simplex that are no corners, found on a fine lattice."""
    ref = get(element)
    if ref.n_nodes == ref.n_vertices:
        return 0.0
    n = 24
    lat = np.array([c for c in product(range(n + 1), repeat=ref.dim) if sum(c) <= n], float) / n
    return 1.02 * float(np.abs(ref.shape(lat)[:, ref.n_vertices:]).sum(axis=1).max())


@dataclass(frozen=True)
class _Flat:
    """For every cell of a mesh of simplices: corner 0, the matrix from p − corner 0 to ξ₀, the bound B, by how much
    each of the d + 1 coordinates may fall short, and whether the cell is straight."""

    first: np.ndarray
    inverse: np.ndarray
    bulge: np.ndarray
    short: np.ndarray
    straight: np.ndarray


def _flat(ref: ReferenceElement, X: np.ndarray) -> _Flat:
    d = ref.dim
    C = X[:, :d + 1]
    E = np.swapaxes(C[:, 1:] - C[:, :1], 1, 2)                                        # columns: edges from corner 0
    size = np.abs(E).max(axis=(1, 2))
    det = np.linalg.det(E)
    thin = ~(np.abs(det) > 1e-14 * size ** d)                                      # no inverse: Newton says what it is
    inverse = np.zeros_like(E)
    inverse[~thin] = np.linalg.inv(E[~thin])
    if ref.n_nodes > d + 1:
        N = np.column_stack([1.0 - ref.nodes[d + 1:].sum(axis=1), ref.nodes[d + 1:]])
        off = np.linalg.norm(X[:, d + 1:] - np.einsum("na,eai->eni", N, C), axis=2).max(axis=1)
    else:
        off = np.zeros(len(X))
    bulge = _bulge_factor(ref.name) * off
    gradient = np.concatenate([-inverse.sum(axis=1, keepdims=True), inverse], axis=1)
    short = np.linalg.norm(gradient, axis=2) * bulge[:, None]
    short[thin] = np.inf
    return _Flat(C[:, 0], inverse, bulge, short, (bulge <= 1e-14 * size) & ~thin)


def _cell_boxes(mesh: Mesh, X: np.ndarray, flat: _Flat | None) -> tuple[np.ndarray, np.ndarray]:
    ref = mesh.ref
    more = 1e-9 * float(np.linalg.norm(mesh.points.max(0) - mesh.points.min(0)))
    if flat is not None:
        C = X[:, :ref.dim + 1]
        pad = flat.bulge[:, None] + more
        return C.min(axis=1) - pad, C.max(axis=1) + pad
    lat = np.array(list(product(np.linspace(-1.0, 1.0, 5), repeat=ref.dim)))
    x = np.einsum("qn,eni->eqi", ref.shape(lat), X)
    lo, hi = x.min(axis=1), x.max(axis=1)
    pad = 0.1 * (hi - lo) + more
    return lo - pad, hi + pad


def _candidates(P: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """(point, cell) pairs of the points in the boxes of the cells. The cells are asked in classes of similar size: in
    a mesh with cells of 0.1 and of 10 mm, a cube of the size of the largest would hold thousands of small ones."""
    r = 0.5 * (hi - lo).max(axis=1) * (1 + 1e-12)
    c, size = 0.5 * (lo + hi), np.floor(np.log2(np.maximum(r, 1e-300))).astype(int)
    tree = cKDTree(P)
    pairs = [np.empty((0, 2), np.int64)]
    for k in np.unique(size):
        ids = np.flatnonzero(size == k)
        near = tree.sparse_distance_matrix(cKDTree(c[ids]), float(r[ids].max()), p=np.inf, output_type="ndarray")
        i, e = near["i"].astype(np.int64), ids[near["j"]]
        ok = ((P[i] >= lo[e]) & (P[i] <= hi[e])).all(axis=1)
        pairs.append(np.stack([i[ok], e[ok]], axis=1))
    return np.concatenate(pairs)


def _in_cells(ref: ReferenceElement, X: np.ndarray, flat: _Flat | None, p: np.ndarray, e: np.ndarray
              ) -> tuple[np.ndarray, np.ndarray]:
    """ξ of the points ``p`` in the cells ``e``, and whether it was found; not found for those that cannot be inside."""
    if flat is None:
        return inverse_map(ref, X[e], p)
    xi = np.einsum("mij,mj->mi", flat.inverse[e], p - flat.first[e])
    done = flat.straight[e].copy()
    corner = np.column_stack([1.0 - xi.sum(axis=1), xi])
    rest = np.flatnonzero(~done & (corner >= -flat.short[e] - 1e-9).all(axis=1))
    if len(rest):
        xi[rest], done[rest] = inverse_map(ref, X[e[rest]], p[rest])
    return xi, done


def locate(mesh: Mesh, points: np.ndarray, tol: float = 1e-10) -> Location:
    """Cell and reference coordinates of physical ``points`` (n, dim); see the module docstring."""
    P = np.asarray(points, float)
    if P.ndim != 2 or P.shape[1] != mesh.dim:
        raise ValueError(f"points must be (n, {mesh.dim}), got {P.shape}")
    ref, X = mesh.ref, mesh.cell_points()
    flat = None if ref.kind == "Q" else _flat(ref, X)
    boxes = _cell_boxes(mesh, X, flat)
    n = len(P)
    cell = np.full(n, -1, np.int64)
    xi_out = np.full((n, mesh.dim), np.nan)
    status = np.full(n, OUTSIDE, np.int8)
    hits: np.ndarray = np.zeros(n, np.int64)
    for start in range(0, n, CHUNK):
        part = P[start:start + CHUNK]
        pp = _candidates(part, *boxes)
        if not len(pp):
            continue
        xi, conv = _in_cells(ref, X, flat, part[pp[:, 0]], pp[:, 1])
        g = _inside_measure(ref, xi)
        hit = conv & (g >= -tol)
        inside = (hit & (g > tol))[hit]
        i, e, x = pp[hit, 0], pp[hit, 1], xi[hit]
        # for each point an interior hit before one on a boundary, then the lowest cell
        order = np.lexsort((e, ~inside, i))
        who, first = np.unique(i[order], return_index=True)
        best = order[first]
        cell[start + who], xi_out[start + who] = e[best], x[best]
        count = np.bincount(i[inside], minlength=len(part))[who]
        hits[start + who] = np.bincount(i, minlength=len(part))[who]
        status[start + who] = np.where(count >= 2, AMBIGUOUS, np.where(count == 1, INSIDE, BOUNDARY))
    return Location(cell, xi_out, status, hits)


def interpolate(mesh: Mesh, nodal: np.ndarray, loc: Location) -> np.ndarray:
    """Nodal values (n_nodes, ...) interpolated at the located points; NaN where the point is outside."""
    F = np.asarray(nodal, float)
    if F.shape[0] != mesh.n_nodes:
        raise ValueError(f"nodal field must have {mesh.n_nodes} rows, got {F.shape[0]}")
    ref = get(mesh.element)
    out = np.full((len(loc.cell), *F.shape[1:]), np.nan)
    ins = loc.cell >= 0
    if ins.any():
        N = ref.shape(loc.xi[ins])                                        # (m, n_nodes_per_cell)
        out[ins] = np.einsum("mn,mn...->m...", N, F[mesh.cells[loc.cell[ins]]])
    return out
