"""More shapes for :mod:`toporlogy.geometry`: placed, grown, hollow and blended ones, swept profiles, triangle surfaces.

Everything here is a :class:`~toporlogy.geometry.Shape`: ``sdf`` is negative inside, zero on the surface and changes
by at most the distance between two points, so that voxels (:func:`~toporlogy.geometry.voxelize`), the tetrahedral
mesher (:func:`~toporlogy.fem.mesh.stuffing.tetrahedra`) and ``|``, ``&``, ``-`` take them like the shapes there.

* :func:`moved`, :func:`turned`, :func:`scaled`, :func:`mirrored`, :func:`pattern` — copies in other places;
* :class:`Grown` (offset outward with round edges, inward with a negative radius), :class:`Hollow` (a wall);
* :class:`Blended` — union, difference or intersection with a smooth transition instead of an edge;
* :class:`Torus`, :class:`Cone`; :class:`Extruded` and :class:`Revolved` — a plane profile swept along a line or turned
  about an axis; the profile is an :class:`~toporlogy.core.drawing.Outline` or a :class:`~toporlogy.geometry.Polygon`;
* :class:`TriangleSurface` — a closed surface of triangles, for example an STL file, as a solid that can be cut and
  joined with the others.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.core.drawing import Outline, polygon, side_distance
from toporlogy.geometry import Polygon, Shape, Union, _inside_by_parity, read_stl
from toporlogy.references import cite

__all__ = ["Blended", "Cone", "Drawn", "Extruded", "Grown", "Hollow", "Placed", "Revolved", "Torus",
           "TriangleSurface", "mirrored", "moved", "pattern", "scaled", "turned"]


# ------------------------------------------------------------------------------------------------ copies
class Placed(Shape):
    """``shape`` under x → A x + t, where A is a rotation, a reflection or a scaling (or a product of them)."""

    def __init__(self, shape: Shape, A: Any, t: Any) -> None:
        self.shape, self.dim = shape, shape.dim
        self.A, self.t = np.asarray(A, float), np.asarray(t, float)
        if self.A.shape != (self.dim, self.dim) or self.t.shape != (self.dim,):
            raise ValueError(f"A must be ({self.dim}, {self.dim}) and t ({self.dim},)")
        self.scale = float(abs(np.linalg.det(self.A)) ** (1.0 / self.dim))
        if not self.scale > 0.0 or np.abs(self.A @ self.A.T - self.scale ** 2 * np.eye(self.dim)).max() \
                > 1e-9 * self.scale ** 2:
            raise ValueError("A must be a rotation, a reflection or a uniform scaling (distances would be lost)")

    def sdf(self, P: np.ndarray) -> np.ndarray:
        return self.scale * self.shape.sdf((np.asarray(P, float) - self.t) @ self.A / self.scale ** 2)

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = self.shape.bbox()
        with np.errstate(invalid="ignore"):
            a, b = self.A * lo, self.A * hi                                       # 0 · inf of a half space: that side
        low, high = np.fmin(a, b), np.fmax(a, b)
        zero = self.A == 0.0
        low, high = np.where(zero, 0.0, low), np.where(zero, 0.0, high)
        return low.sum(axis=1) + self.t, high.sum(axis=1) + self.t


def _rotation(axis: Any, degrees: float, dim: int) -> np.ndarray:
    w = np.radians(float(degrees))
    if dim == 2:
        return np.array([[np.cos(w), -np.sin(w)], [np.sin(w), np.cos(w)]])
    if isinstance(axis, str):
        axis = np.eye(3)["xyz".index(axis)] if axis in ("x", "y", "z") else np.zeros(3)
    a = np.asarray(axis, float)
    if a.shape != (3,) or not np.linalg.norm(a) > 0.0:
        raise ValueError("an axis is x, y, z or a vector that is not zero")
    a = a / np.linalg.norm(a)
    K = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
    return np.asarray(np.eye(3) + np.sin(w) * K + (1.0 - np.cos(w)) * K @ K)


def moved(shape: Shape, by: Any) -> Shape:
    """A copy shifted by the vector ``by``."""
    return Placed(shape, np.eye(shape.dim), by)


def turned(shape: Shape, degrees: float, axis: Any = "z", about: Any = None) -> Shape:
    """A copy turned about the line through ``about`` (default the origin) along ``axis`` (in the plane: about the
    point)."""
    R = _rotation(axis, degrees, shape.dim)
    c = np.zeros(shape.dim) if about is None else np.asarray(about, float)
    return Placed(shape, R, c - R @ c)


def scaled(shape: Shape, factor: float, about: Any = None) -> Shape:
    """A copy larger by ``factor`` about ``about`` (default the origin)."""
    if not factor > 0.0:
        raise ValueError(f"factor must be positive, got {factor!r}")
    c = np.zeros(shape.dim) if about is None else np.asarray(about, float)
    return Placed(shape, factor * np.eye(shape.dim), (1.0 - factor) * c)


def mirrored(shape: Shape, normal: Any, point: Any = None) -> Shape:
    """The mirror image in the plane through ``point`` (default the origin) with the ``normal``."""
    n = np.asarray(normal, float)
    if n.shape != (shape.dim,) or not np.linalg.norm(n) > 0.0:
        raise ValueError("normal must be a vector that is not zero")
    n = n / np.linalg.norm(n)
    c = np.zeros(shape.dim) if point is None else np.asarray(point, float)
    return Placed(shape, np.eye(shape.dim) - 2.0 * np.outer(n, n), 2.0 * (c @ n) * n)


def pattern(shape: Shape, count: int, step: Any = None, degrees: float | None = None, axis: Any = "z",
            about: Any = None) -> Shape:
    """``count`` copies, each shifted by ``step`` or turned by ``degrees`` from the one before, as one shape."""
    if count < 1 or (step is None) == (degrees is None):
        raise ValueError("at least one copy, and exactly one of step and degrees")
    if step is not None:
        return Union(*[moved(shape, k * np.asarray(step, float)) for k in range(count)])
    return Union(*[turned(shape, k * float(degrees or 0.0), axis, about) for k in range(count)])


# ------------------------------------------------------------------------------------------------ offsets and blends
class Grown(Shape):
    """All points within ``r`` of ``shape``: larger by r with round edges; with r < 0 smaller. Outside an exact distance
    this is the exact offset; after ``-`` or ``&`` the distance is a bound, and so is the offset."""

    def __init__(self, shape: Shape, r: float) -> None:
        self.shape, self.r, self.dim = shape, float(r), shape.dim

    def sdf(self, P: np.ndarray) -> np.ndarray:
        return self.shape.sdf(P) - self.r

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = self.shape.bbox()
        return lo - self.r, hi + self.r


class Hollow(Shape):
    """The wall of thickness ``t`` inside the surface of ``shape`` (``outside`` = part of it that lies outside)."""

    def __init__(self, shape: Shape, t: float, outside: float = 0.0) -> None:
        if not (t > 0.0 and 0.0 <= outside <= t):
            raise ValueError("a wall needs t > 0 and 0 <= outside <= t")
        self.shape, self.t, self.outside, self.dim = shape, float(t), float(outside), shape.dim

    def sdf(self, P: np.ndarray) -> np.ndarray:
        d = self.shape.sdf(P) - self.outside
        return np.maximum(d, -(d + self.t))

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = self.shape.bbox()
        return lo - self.outside, hi + self.outside


class Blended(Shape):
    """``union``, ``difference`` (a without b) or ``intersection`` of two shapes with the edge between them smoothed
    over the width ``r``: min(a, b) − max(r − |a − b|, 0)² / (4 r). The gradient is a mean of the two gradients, so
    that the distance bound stays. The transition is a parabola in the two distances, near to but not a fillet of
    radius r."""

    def __init__(self, a: Shape, b: Shape, r: float, kind: str = "union") -> None:
        if a.dim != b.dim:
            raise ValueError("Blended shapes of different dimension")
        if kind not in ("union", "difference", "intersection") or not r > 0.0:
            raise ValueError("kind union, difference or intersection, and r > 0")
        self.a, self.b, self.r, self.kind, self.dim = a, b, float(r), kind, a.dim

    def sdf(self, P: np.ndarray) -> np.ndarray:
        a, b = self.a.sdf(P), self.b.sdf(P)
        if self.kind == "difference":
            b = -b
        blend = np.maximum(self.r - np.abs(a - b), 0.0) ** 2 / (4.0 * self.r)
        return np.minimum(a, b) - blend if self.kind == "union" else np.maximum(a, b) + blend

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        if self.kind == "difference":
            return self.a.bbox()
        (la, ha), (lb, hb) = self.a.bbox(), self.b.bbox()
        if self.kind == "intersection":
            return np.maximum(la, lb), np.minimum(ha, hb)
        return np.minimum(la, lb) - self.r / 4.0, np.maximum(ha, hb) + self.r / 4.0


# ------------------------------------------------------------------------------------------------ bodies of revolution
class Torus(Shape):
    """The ring about ``center`` and ``axis`` with the mean radius ``R`` and the radius ``r`` of its section."""

    def __init__(self, center: Any, axis: Any, R: float, r: float) -> None:
        if not 0.0 < r < R:
            raise ValueError("a torus needs 0 < r < R")
        self.c, a = np.asarray(center, float), np.asarray(axis, float)
        self.a, self.R, self.r = a / np.linalg.norm(a), float(R), float(r)

    def sdf(self, P: np.ndarray) -> np.ndarray:
        q = np.asarray(P, float) - self.c
        z = q @ self.a
        rho = np.sqrt(np.maximum((q * q).sum(axis=1) - z * z, 0.0))
        return np.hypot(rho - self.R, z) - self.r

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        e = self.R * np.sqrt(np.maximum(1.0 - self.a ** 2, 0.0)) + self.r
        return self.c - e, self.c + e


class Cone(Shape):
    """The frustum from ``p0`` (radius ``r0``) to ``p1`` (radius ``r1``); one radius may be zero."""

    def __init__(self, p0: Any, p1: Any, r0: float, r1: float) -> None:
        self.p0, self.p1 = np.asarray(p0, float), np.asarray(p1, float)
        L = float(np.linalg.norm(self.p1 - self.p0))
        if not (L > 0.0 and r0 >= 0.0 and r1 >= 0.0 and max(r0, r1) > 0.0):
            raise ValueError("a cone needs a length and radii >= 0, not both zero")
        self.a, self.L, self.r0, self.r1 = (self.p1 - self.p0) / L, L, float(r0), float(r1)

    def sdf(self, P: np.ndarray) -> np.ndarray:
        q = np.asarray(P, float) - self.p0
        z = q @ self.a
        rho = np.sqrt(np.maximum((q * q).sum(axis=1) - z * z, 0.0))
        cap = np.where(z < self.L / 2, self.r0, self.r1)                     # nearest end face
        dc = np.stack([np.maximum(rho - cap, 0.0), np.abs(z - self.L / 2) - self.L / 2], axis=1)
        k = np.array([self.r1 - self.r0, self.L])
        w = np.stack([rho - self.r0, z], axis=1)                              # to the slanted side
        t = np.clip((w @ k) / (k @ k), 0.0, 1.0)
        ds = w - t[:, None] * k
        inside = (dc[:, 1] < 0.0) & (w[:, 0] * k[1] - w[:, 1] * k[0] < 0.0)
        end = np.hypot(dc[:, 0], dc[:, 1])
        return np.where(inside, -1.0, 1.0) * np.minimum(np.where(dc[:, 0] > 0.0, end, np.abs(dc[:, 1])),
                                                        np.linalg.norm(ds, axis=1))

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        e = np.sqrt(np.maximum(1.0 - self.a ** 2, 0.0))
        return (np.minimum(self.p0 - self.r0 * e, self.p1 - self.r1 * e),
                np.maximum(self.p0 + self.r0 * e, self.p1 + self.r1 * e))


def _outline(profile: Outline | Polygon) -> Outline:
    return Outline(polygon(profile.V.tolist())) if isinstance(profile, Polygon) else profile


class Drawn(Shape):
    """A drawing as a plane shape (2-D), to be joined, cut, moved and put on a grid like the others."""

    dim = 2

    def __init__(self, profile: Outline | Polygon) -> None:
        self.profile = _outline(profile)

    def sdf(self, P: np.ndarray) -> np.ndarray:
        return self.profile.signed_distance(np.asarray(P, float))

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        return self.profile.bbox()


class Extruded(Shape):
    """The plane ``profile`` in (x, y) from z = ``lo`` to ``hi``; place it with :func:`turned` and :func:`moved`."""

    def __init__(self, profile: Outline | Polygon, lo: float, hi: float) -> None:
        if not hi > lo:
            raise ValueError("hi must be above lo")
        self.profile, self.lo, self.hi = _outline(profile), float(lo), float(hi)

    def sdf(self, P: np.ndarray) -> np.ndarray:
        P = np.asarray(P, float)
        d = self.profile.signed_distance(P[:, :2])
        w = np.maximum(self.lo - P[:, 2], P[:, 2] - self.hi)
        return np.minimum(np.maximum(d, w), 0.0) + np.hypot(np.maximum(d, 0.0), np.maximum(w, 0.0))

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = self.profile.bbox()
        return np.append(lo, self.lo), np.append(hi, self.hi)


class Revolved(Shape):
    """The plane ``profile`` in (r, z), r ≥ 0, turned about the z axis. Sides of the profile on the axis are inside
    the body and do not count as its surface."""

    def __init__(self, profile: Outline | Polygon) -> None:
        o = _outline(profile)
        lo, hi = o.bbox()
        self.profile, size = o, float((hi - lo).max())
        if lo[0] < -1e-12 * size:
            raise ValueError("the profile crosses the axis r = 0")
        self.sides = [s for loop in o.loops if loop.kind != "region" for s in loop.sides
                      if s.curved or max(abs(s.a[0]), abs(s.b[0])) > 1e-12 * size]

    def sdf(self, P: np.ndarray) -> np.ndarray:
        P = np.asarray(P, float)
        q = np.stack([np.hypot(P[:, 0], P[:, 1]), P[:, 2]], axis=1)              # the nearest point has the same angle
        d = np.min([side_distance(s, q) for s in self.sides], axis=0)
        on_axis = q[:, 0] <= 0.0
        q[on_axis, 0] = 1e-12 * float(np.abs(self.profile.bbox()[1]).max() + 1e-300)
        return np.where(self.profile.contains(q), -d, d)

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        lo, hi = self.profile.bbox()
        return np.array([-hi[0], -hi[0], lo[1]]), np.array([hi[0], hi[0], hi[1]])


# ------------------------------------------------------------------------------------------------ triangle surfaces
def _closest(P: np.ndarray, A: np.ndarray, B: np.ndarray, C: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Nearest point of the triangle A[k] B[k] C[k] to P[k], and its barycentric coordinates (exact zeros on edges and
    at corners)."""
    e0, e1, w = B - A, C - A, P - A
    d00, d01, d11 = (e0 * e0).sum(1), (e0 * e1).sum(1), (e1 * e1).sum(1)
    d20, d21 = (w * e0).sum(1), (w * e1).sum(1)
    den = np.maximum(d00 * d11 - d01 * d01, 1e-300)
    v, u = (d11 * d20 - d01 * d21) / den, (d00 * d21 - d01 * d20) / den
    bary = np.stack([1.0 - v - u, v, u], axis=1)
    out = (bary < 0.0).any(axis=1)
    if out.any():
        best, dist = bary[out].copy(), np.full(int(out.sum()), np.inf)
        V = (A[out], B[out], C[out])
        for i, j in ((0, 1), (1, 2), (2, 0)):
            e = V[j] - V[i]
            t = np.clip(((P[out] - V[i]) * e).sum(1) / np.maximum((e * e).sum(1), 1e-300), 0.0, 1.0)
            d = ((V[i] + t[:, None] * e - P[out]) ** 2).sum(1)
            on = d < dist
            dist[on] = d[on]
            b = np.zeros((len(t), 3))
            b[:, i], b[:, j] = 1.0 - t, t
            best[on] = b[on]
        bary[out] = best
    return bary[:, :1] * A + bary[:, 1:2] * B + bary[:, 2:] * C, bary


class TriangleSurface(Shape):
    """A closed surface of triangles ``F`` (m, 3) on the points ``V`` (n, 3) as a solid.

    The distance is exact up to ``band`` (default a tenth of the longest side) and stays at ± ``band`` farther out, so
    that offsets and blends must be smaller than that. Its sign comes from the normals of the triangles at the nearest
    point, weighted with their angles there, which is right at edges and corners, too (Baerentzen and Aanaes, 2005);
    beyond the band it is that of the nearest point of a grid, found by counting crossings of rays. A surface that is
    turned inside out is turned back."""

    @cite("baerentzen_aanaes_2005", note="sign from angle-weighted normals")
    def __init__(self, V: Any, F: Any, band: float | None = None, cells: int = 64) -> None:
        self.V, self.F = np.asarray(V, float), np.asarray(F, np.int64)
        T = self.V[self.F]
        n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        flat = np.linalg.norm(n, axis=1) <= 1e-14 * np.ptp(self.V, axis=0).max() ** 2
        E = np.sort(np.concatenate([self.F[~flat][:, [i, j]] for i, j in ((0, 1), (1, 2), (2, 0))]), axis=1)
        _, count = np.unique(E, axis=0, return_counts=True)
        if (count % 2 != 0).any():
            raise ValueError(f"the surface is not closed: {int((count % 2 != 0).sum())} edge(s) belong to one triangle")
        volume = float(np.einsum("ti,ti->", T[:, 0], n) / 6.0)
        if abs(volume) <= 1e-12 * np.prod(np.maximum(np.ptp(self.V, axis=0), 1e-300)):
            raise ValueError("the surface encloses nothing")
        if volume < 0.0:
            self.F, T = self.F[:, ::-1], T[:, ::-1]
        self._pieces(T[~flat], cells)
        self.band = 0.1 * cells * self.g if band is None else float(band)
        if self.band < self.g:
            raise ValueError(f"band must be at least {self.g:g}, the cell of the grid")

    @classmethod
    def from_stl(cls, path: str | Path, scale: float = 1.0) -> TriangleSurface:
        """The surface of an STL file, coordinates times ``scale``."""
        V, F = read_stl(path)
        return cls(V * scale, F)

    def _pieces(self, T: np.ndarray, cells: int) -> None:
        """Triangles cut until none is longer than about 1.5 cells of the grid, their centres in a tree, signs of the
        grid."""
        lo, hi = self.V.min(axis=0), self.V.max(axis=0)
        self.g = float((hi - lo).max()) / cells
        for _ in range(40):
            L = np.linalg.norm(T - np.roll(T, -1, axis=1), axis=2)
            long = L.max(axis=1) > 1.5 * self.g
            if not long.any():
                break
            S, k = T[long], L[long].argmax(axis=1)
            r = np.arange(len(S))
            a, b, c = S[r, k], S[r, (k + 1) % 3], S[r, (k + 2) % 3]
            m = (a + b) / 2.0
            T = np.concatenate([T[~long], np.stack([a, m, c], axis=1), np.stack([m, b, c], axis=1)])
        self.T = T
        n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        self.n = n / np.linalg.norm(n, axis=1)[:, None]
        c = T.mean(axis=1)
        self.reach = float(np.linalg.norm(T - c[:, None], axis=2).max())
        self.tree = cKDTree(c)
        self.origin = lo - 2.0 * self.g
        shape = tuple((np.ceil((hi - lo) / self.g).astype(int) + 5).tolist())
        self.grid = _inside_by_parity(T, self.origin + 1e-4 * self.g * np.array([0.713, 0.419, 0.561]), self.g, shape)

    def sdf(self, P: np.ndarray) -> np.ndarray:
        P = np.asarray(P, float)
        d, _ = self.tree.query(P)
        near = d - self.reach < self.band
        k = np.clip(np.rint((P - self.origin) / self.g).astype(int), 0, np.array(self.grid.shape) - 1)
        out = np.where(self.grid[tuple(k.T)], -self.band, self.band)
        for i in range(0, int(near.sum()), 20000):
            rows = np.flatnonzero(near)[i:i + 20000]
            out[rows] = self._exact(P[rows], d[rows])
        return out

    def _exact(self, P: np.ndarray, d: np.ndarray) -> np.ndarray:
        hits = self.tree.query_ball_point(P, (d + self.reach) * (1.0 + 1e-9))
        n = np.fromiter((len(h) for h in hits), int, len(hits))
        t = np.fromiter((j for h in hits for j in h), int, int(n.sum()))
        p = np.repeat(np.arange(len(P)), n)
        T = self.T[t]
        q, bary = _closest(P[p], T[:, 0], T[:, 1], T[:, 2])
        dist = np.linalg.norm(P[p] - q, axis=1)
        first = np.concatenate([[0], np.cumsum(n)[:-1]])
        best = np.minimum.reduceat(dist, first)
        tie = dist <= best[p] + 1e-9 * self.g
        zeros = (bary <= 1e-12).sum(axis=1)
        corner = zeros == 2
        w = np.where(zeros == 0, 2.0 * np.pi, np.pi)              # the angle of the triangle at its nearest point
        if corner.any():
            i = bary[corner].argmax(axis=1)
            r = np.arange(len(i))
            S = T[corner]
            a, b = S[r, (i + 1) % 3] - S[r, i], S[r, (i + 2) % 3] - S[r, i]
            c = (a * b).sum(1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
            w[corner] = np.arccos(np.clip(c, -1.0, 1.0))
        side = np.where(tie, w * ((P[p] - q) * self.n[t]).sum(1), 0.0)
        best = np.minimum(best, self.band)
        return np.where(np.add.reduceat(side, first) < 0.0, -best, best)

    def bbox(self) -> tuple[np.ndarray, np.ndarray]:
        return self.V.min(axis=0), self.V.max(axis=0)
