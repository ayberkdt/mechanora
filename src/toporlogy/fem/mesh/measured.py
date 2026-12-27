"""Quantities that were measured at points: deviations of a surface from its drawing, stresses in a part as it was made.

**Between the points** (:class:`Measured`). At a place x the value is that of the function through the values of the
nearest points p_i around it (at most :data:`AROUND`),

    v(x) = Σ λ_i |x − p_i|³ + a + b · x,     Σ λ_i = 0,  Σ λ_i p_i = 0,

which bends as little as it can (Duchon 1977). It goes through the measured values, so their noise stays in it, and a
quantity that is linear in the place comes out exactly. Points on a line or in a plane are enough; the directions in
which they do not differ have no part in b.

**A surface.** A scan knows the surface of a wall and nothing of its inside. With ``surface`` the places x and p_i are
their feet on the plane that lies closest to the points around x, so that all of a wall moves with its surface.

**Beyond the points.** Nothing is known there. A place whose foot is farther from the nearest point than
:data:`REACH` times the distance of the points from each other has the value of that nearest point, and
:meth:`Measured.at` says which places these are.

**A scan** (:func:`beside`) gives places and no deviations: each point has a foot on the drawn face, and its distance
from there along the normal, outwards positive, is the deviation.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.reference import get
from toporlogy.references import cite

__all__ = ["AROUND", "REACH", "Measured", "beside"]

AROUND = 24
"""Measured points that make the value of one place."""
REACH = 2.0
"""Distances between points up to which a place still counts as measured."""
_FLAT = 1e-3                              # extent of the points around a place over the largest one that counts as none
_FACETS = 6                                                        # places near a point of a scan that are looked at
_PLANE = 8                                                                      # points that make the plane of a foot


@dataclass(frozen=True)
class Place:
    """Values (n, k) at n places and ``beyond``, which of them no measured point is near to."""

    values: np.ndarray
    beyond: np.ndarray


class Measured:
    """``values`` (n, k) at ``points`` (n, dim), see the module notes. Points at one place have their mean value."""

    def __init__(self, points: np.ndarray, values: np.ndarray, surface: bool = False) -> None:
        P = np.asarray(points, float)
        V = np.asarray(values, float).reshape(len(P), -1)
        if P.ndim != 2 or not len(P) or not (np.isfinite(P).all() and np.isfinite(V).all()):
            raise ValueError("measured points: finite places (n, dim) and values (n, k), at least one point")
        size = float(np.ptp(P, axis=0).max())
        key = np.round(P / (1e-9 * size)) if size > 0.0 else np.zeros_like(P)
        _, first, back, many = np.unique(key, axis=0, return_index=True, return_inverse=True, return_counts=True)
        self.points = P[first]
        self.values = np.stack([np.bincount(back.reshape(-1), c) for c in V.T], axis=1) / many[:, None]
        self.surface = bool(surface)
        self.tree = cKDTree(self.points)
        near = self.tree.query(self.points, k=min(5, len(self.points)))[0].reshape(len(self.points), -1)
        self.apart = near[:, 1:].mean(axis=1) if near.shape[1] > 1 else np.full(1, np.inf)   # of each point from others

    def _normal(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The plane (in the plane: the line) that lies closest to the points around ``x``: a place and its normal, zero
        where the points say nothing of a plane because they stand in a row."""
        k = min(_PLANE, len(self.points))
        while True:
            _, i = self.tree.query(x, k=k)
            around = self.points[i.reshape(len(x), k)]
            c = around.mean(axis=1)
            _, s, W = np.linalg.svd(around - c[:, None], full_matrices=True)
            row = s[:, x.shape[1] - 2] <= _FLAT * s[:, 0]
            if not row.any() or k == min(AROUND, len(self.points)):
                return c, W[:, -1] * ~row[:, None]                                            # where they differ least
            k = min(AROUND, len(self.points))

    @cite("duchon_1977", note="the function through scattered values that bends least; here through the points nearby")
    def at(self, x: np.ndarray) -> Place:
        """The values at the places ``x`` (m, dim)."""
        x = np.asarray(x, float).reshape(-1, self.points.shape[1])
        out, beyond = np.empty((len(x), self.values.shape[1])), np.empty(len(x), bool)
        for part in np.array_split(np.arange(len(x)), max(1, -(-len(x) // 4096))):
            y, n = x[part], None
            if self.surface and len(self.points) >= x.shape[1]:
                c, n = self._normal(y)
                y = y - np.einsum("mi,mi->m", y - c, n)[:, None] * n
            far, first = self.tree.query(y)
            beyond[part] = far > REACH * self.apart[first]
            out[part] = np.where(beyond[part][:, None], self.values[first], self._between(y, n))
        return Place(out, beyond)

    def _between(self, y: np.ndarray, normal: np.ndarray | None) -> np.ndarray:
        """The function through the points around ``y``; ``normal`` (m, dim): a direction that does not count."""
        k = min(AROUND, len(self.points))
        _, i = self.tree.query(y, k=k)
        i = i.reshape(len(y), k)
        P, V = self.points[i], self.values[i]
        if normal is not None:
            P = P - np.einsum("mki,mi->mk", P - y[:, None], normal)[:, :, None] * normal[:, None]
        c = P.mean(axis=1)
        Q = P - c[:, None]
        size = np.sqrt((Q ** 2).sum(axis=2).max(axis=1))
        size[size == 0.0] = 1.0
        Q, z = Q / size[:, None, None], (y - c) / size[:, None]
        _, s, W = np.linalg.svd(Q, full_matrices=False)                                       # where the points differ
        W = W * (s > _FLAT * np.maximum(s[:, :1], 1e-300))[:, :, None]
        L = np.concatenate([np.ones((*Q.shape[:2], 1)), np.einsum("mkj,mij->mki", Q, W)], axis=2)
        m = L.shape[2]
        A = np.zeros((len(y), k + m, k + m))
        A[:, :k, :k] = np.linalg.norm(Q[:, :, None] - Q[:, None], axis=3) ** 3
        A[:, :k, k:], A[:, k:, :k] = L, np.swapaxes(L, 1, 2)
        gone = np.einsum("mkj,mkj->mj", L, L) == 0.0
        A[:, range(k, k + m), range(k, k + m)] = gone
        if k <= m:                                                           # as many points as a linear function needs
            A[:, range(k), range(k)] += 1e-12
        b = np.concatenate([V, np.zeros((len(y), m, V.shape[2]))], axis=1)
        c_ = np.linalg.solve(A, b)
        near = np.linalg.norm(z[:, None] - Q, axis=2) ** 3
        here = np.concatenate([np.ones((len(y), 1)), np.einsum("mj,mij->mi", z, W)], axis=1)
        return np.asarray(np.einsum("mk,mkv->mv", near, c_[:, :k]) + np.einsum("mk,mkv->mv", here, c_[:, k:]))


def beside(mesh: Mesh, facets: np.ndarray, points: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The feet (n, dim) of ``points`` on the ``facets`` (nf, 2) of a mesh, the outward normals there and the distances
    along them, positive outside."""
    f = get(mesh.ref.facet_element)
    nodes = mesh.facet_nodes(facets)
    X = mesh.points[nodes]
    d = mesh.dim - 1
    many = 7
    t = (np.arange(many) + 0.5) / many
    line = f.cell in ("line", "quad")
    grid = np.stack(np.meshgrid(*[2.0 * t - 1.0 if line else t] * d, indexing="ij"), axis=-1).reshape(-1, d)
    if not line:
        grid = grid[grid.sum(axis=1) < 1.0]
    seeds = np.einsum("qa,fai->fqi", f.shape(grid), X)
    p = np.asarray(points, float)
    k = min(_FACETS, seeds.shape[0] * seeds.shape[1])
    _, i = cKDTree(seeds.reshape(-1, mesh.dim)).query(p, k=k)
    i, p = i.reshape(-1), np.repeat(p, k, axis=0)                              # the foot may lie on the facet beside it
    of, xi = X[i // len(grid)], grid[i % len(grid)].copy()

    def point(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        N = _each(f.shape, xi)
        dN = _each(f.grad, xi)
        return np.einsum("na,nai->ni", N, of), np.einsum("nai,naj->nij", of, dN)
    for _ in range(12):                                                             # the nearest place of the facet
        x, g = point(xi)
        step = np.einsum("nij,nj->ni", np.linalg.inv(np.einsum("nki,nkj->nij", g, g)),
                         np.einsum("nki,nk->ni", g, p - x))
        xi = xi + np.clip(step, -0.5, 0.5)
        if line:
            xi = np.clip(xi, -1.0, 1.0)
        else:
            xi = np.maximum(xi, 0.0)
            xi /= np.maximum(xi.sum(axis=1), 1.0)[:, None]
    x, g = point(xi)
    n = np.stack([g[:, 1, 0], -g[:, 0, 0]], axis=1) if mesh.dim == 2 else np.cross(g[:, :, 0], g[:, :, 1])
    inside = mesh.cell_centroids()[np.asarray(facets)[i // len(grid), 0]]
    n *= np.sign(np.einsum("ni,ni->n", n, of.mean(axis=1) - inside))[:, None]
    n /= np.linalg.norm(n, axis=1)[:, None]
    best = np.linalg.norm(p - x, axis=1).reshape(-1, k).argmin(axis=1) + k * np.arange(len(p) // k)
    return x[best], n[best], np.einsum("ni,ni->n", p - x, n)[best]


def _each(f: Callable[[np.ndarray], np.ndarray], xi: np.ndarray) -> np.ndarray:
    return np.asarray(f(xi))
