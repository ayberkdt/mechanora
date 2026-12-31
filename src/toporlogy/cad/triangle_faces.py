"""Planes, cylinders, cones, balls and rings in a mesh of triangles
(``docs/foundations/prereg/GP_G10b_smooth_surfaces.md``).

    found = faces_in_triangles(V, F, tolerance=1e-3)
    for f in found.faces: f.form, f.triangles, f.worst

A mesh that was made from a drawing has its points on the faces of the drawing. Triangles in one plane are put
together first. From such a piece and its neighbours, the largest first, the forms of :mod:`toporlogy.cad.fitting`
are fitted; each takes all triangles that hang together with it, lie on it within ``tolerance`` and do not lean out of
it by more than ``lean``, is fitted again to all of them, and so on until nothing changes. The simple forms are looked
for everywhere before the others, but a strip of a cone that a cylinder fits is left to the cone, which takes more. A
curved form needs at least ``least`` pieces that are not in one plane: three strips beside each other, seen from the
end, have four corners, and four corners that lie like those of a trapezium are on a circle whatever the surface is.
Tangent faces, a plane that runs into a rounding, are parted by the distance and not by an edge. Pieces that no curved
form takes are planes if their border is sharp or if they are much wider than their neighbours; the rest is *free*.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.cad.fitting import ORDER, distance_to, fitted
from toporlogy.cad.model import SurfaceForm

_POINTS = {"sphere": 10, "cylinder": 10, "cone": 12, "torus": 21}                # to be more than the numbers of a form
__all__ = ["FacesInTriangles", "TriangleFace", "faces_in_triangles"]


@dataclass(frozen=True, eq=False)
class TriangleFace:
    """``form``; numbers of the ``triangles``; largest distance of their points from it."""

    form: SurfaceForm
    triangles: np.ndarray
    worst: float


@dataclass(frozen=True, eq=False)
class FacesInTriangles:
    """``faces``, the largest first; ``face_of`` (m,) number of the face of each triangle, −1 for free ones; ``share``
    of the area that lies on a form."""

    faces: tuple[TriangleFace, ...]
    face_of: np.ndarray
    share: float


def _normal_of(form: SurfaceForm, X: np.ndarray) -> np.ndarray:
    """Unit normals of a form at points on it, away from its axis, its centre or its tube."""
    a, d = np.asarray(form.axis or (0.0, 0.0, 1.0), float), X - np.asarray(form.origin, float)
    if form.kind == "plane":
        return np.broadcast_to(a, X.shape)
    if form.kind == "sphere":
        n = d
    else:
        along = (d @ a)[:, None] * a
        r = d - along
        r = r / np.maximum(np.linalg.norm(r, axis=1, keepdims=True), 1e-300)
        if form.kind == "cylinder":
            return r
        if form.kind == "cone":
            t = float(form.angle or 0.0)
            return np.asarray(np.cos(t) * r - np.sin(t) * a)
        n = d - float(form.radius or 0.0) * r
    return np.asarray(n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300))


def _neighbours(F: np.ndarray) -> sp.csr_matrix:
    """Triangles that share an edge."""
    m = len(F)
    E = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    order = np.lexsort(E.T[::-1])
    t = np.tile(np.arange(m), 3)[order]
    E = E[order]
    same = (E[1:] == E[:-1]).all(axis=1)
    a, b = t[:-1][same], t[1:][same]
    return sp.coo_matrix((np.ones(2 * len(a)), (np.append(a, b), np.append(b, a))), (m, m)).tocsr()


def _flat_pieces(V: np.ndarray, F: np.ndarray, N: np.ndarray, G: sp.csr_matrix, tolerance: float) -> np.ndarray:
    """(m,) number of the plane piece of every triangle: neighbours whose points lie in each other's planes."""
    m = len(F)
    e = sp.triu(G, 1).tocoo()
    P = V[F]
    a = np.abs(np.einsum("eij,ej->ei", P[e.col] - P[e.row][:, :1], N[e.row])).max(axis=1)
    b = np.abs(np.einsum("eij,ej->ei", P[e.row] - P[e.col][:, :1], N[e.col])).max(axis=1)
    on = (np.maximum(a, b) <= tolerance) & (np.einsum("ij,ij->i", N[e.row], N[e.col]) > 0.0)
    H = sp.coo_matrix((np.ones(int(on.sum())), (e.row[on], e.col[on])), (m, m))
    return np.asarray(connected_components(H, directed=False)[1])


def _bends_twice(N: np.ndarray, area: np.ndarray) -> bool:
    """Normals of a small piece of a cylinder or a cone change along one direction, those of other round surfaces along
    two. A look before the fit, which takes a thousand times as long."""
    if (N @ N[0]).min() < 0.5:
        return False
    d = N - np.average(N, axis=0, weights=area)
    w = np.linalg.eigvalsh((d * area[:, None]).T @ d)
    return bool(w[1] > 0.05 * w[2])


def faces_in_triangles(V: np.ndarray, F: np.ndarray, tolerance: float, lean: float = 8.0, least: int = 4,
                       kinds: tuple[str, ...] = ORDER, sharp: float = 40.0, tries: int = 100) -> FacesInTriangles:
    """The faces by formula in a mesh of triangles with common points. ``lean`` in degrees: between a triangle and the
    form at its middle. ``sharp`` in degrees: edges that bend more than this are borders between faces. ``tries``: how
    many fits of a kind in a row may give nothing before the rest is called free."""
    V, F = np.asarray(V, float), np.asarray(F, np.int64)
    if not tolerance > 0.0:
        raise ValueError("tolerance: a positive length")
    P = V[F]
    cross = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    size = np.linalg.norm(cross, axis=1)
    N, area, mid = cross / np.maximum(size, 1e-300)[:, None], 0.5 * size, P.mean(axis=1)
    G, m = _neighbours(F), len(F)
    flat = _flat_pieces(V, F, N, G, tolerance)
    n = int(flat.max(initial=-1)) + 1
    of_flat = np.bincount(flat, area, n)
    e = G.tocoo()
    soft = np.einsum("ij,ij->i", N[e.row], N[e.col]) >= np.cos(np.radians(sharp))
    beside = sp.coo_matrix((np.ones(int(soft.sum())), (flat[e.row[soft]], flat[e.col[soft]])), (n, n)).tocsr()
    members = np.split(np.argsort(flat, kind="stable"), np.cumsum(np.bincount(flat, minlength=n))[:-1])
    steep = float(np.cos(np.radians(lean)))
    of = np.full(m, -1)
    faces: list[TriangleFace] = []

    def piece(form: SurfaceForm, seed: int) -> np.ndarray:
        on = (of < 0) & (np.abs(distance_to(form, V))[F].max(axis=1) <= tolerance)
        on &= np.abs(np.einsum("ij,ij->i", _normal_of(form, mid), N)) >= steep
        if not on[seed]:
            return np.zeros(0, np.int64)
        idx = np.flatnonzero(on)
        label = connected_components(G[idx][:, idx], directed=False)[1]
        return np.asarray(idx[label == label[np.searchsorted(idx, seed)]])

    def fit(kind: str, T: np.ndarray) -> SurfaceForm | None:
        at = np.unique(F[T])
        if len(at) < 8:
            return None
        d = np.zeros((len(V), 3))
        np.add.at(d, F[T].ravel(), np.repeat(cross[T], 3, axis=0))
        try:
            if kind != "sphere" and fitted(kind, V[at], d[at], True).worst > max(
                    2.0 * tolerance, 1e-3 * float(np.ptp(V[at], axis=0).max())):
                return None
            f = fitted(kind, V[at], d[at])
        except ValueError:
            return None
        q, whole = f.form, float(np.ptp(V, axis=0).max())
        if q.kind == "cone" and not 0.01 < float(q.angle or 0.0) < 1.55 or (q.radius or 0.0) > 100.0 * whole:
            return None                                                                   # nearly a plane or a cylinder
        return q if f.worst <= tolerance else None

    def ends(form: SurfaceForm, T: np.ndarray) -> bool:
        """The region ends where the surface turns to something else, not where it drifts away from the form."""
        inside = np.zeros(m, bool)
        inside[T] = True
        out = G[T].tocoo()
        beyond = ~inside[out.col]
        t, u = T[out.row[beyond]], out.col[beyond]
        if not len(u):
            return True
        far = np.abs(distance_to(form, V[F[u]].reshape(-1, 3))).reshape(-1, 3).max(axis=1)
        real = (of[u] >= 0) | (far > 6.0 * tolerance) | (np.einsum("ij,ij->i", N[t], N[u]) < np.cos(np.radians(sharp)))
        off = far > tolerance                                     # the others lie on the form and are only crooked
        return bool(real[off].mean() >= 0.7) if off.any() else True

    def proven(form: SurfaceForm, T: np.ndarray) -> bool:
        """Every surface looks like a ball, a cylinder or a ring from near: the region has to turn far enough that
        another one would have left the tolerance."""
        c = N[T].T @ area[T]
        turn = float(np.arccos(np.clip((N[T] @ (c / max(np.linalg.norm(c), 1e-300))).min(), -1.0, 1.0)))
        r = min([v for v in (form.radius, form.minor) if v] or [float(np.ptp(V[np.unique(F[T])], axis=0).max())])
        return r * (2.0 * turn) ** 3 >= 200.0 * tolerance

    def flat_anyway(T: np.ndarray) -> SurfaceForm | None:
        at = np.unique(F[T])
        c = cross[T].sum(axis=0)
        form = fitted("plane", V[at], np.broadcast_to(c / max(np.linalg.norm(c), 1e-300), (len(at), 3))).form
        return form if float(np.abs(distance_to(form, V[at])).max()) <= tolerance else None

    def take(form: SurfaceForm, T: np.ndarray) -> None:
        of[T] = len(faces)
        faces.append(TriangleFace(form, T, float(np.abs(distance_to(form, V[np.unique(F[T])])).max())))
    bent = np.bincount(flat[e.row[soft & (flat[e.row] != flat[e.col])]], minlength=n)

    def planes(wide_only: bool) -> None:
        for g in np.argsort(-of_flat, kind="stable").tolist() if "plane" in kinds else []:
            T = members[g]
            if (of[T] >= 0).any():
                continue
            near = np.setdiff1d(beside[[g]].indices, [g])
            wide = of_flat[g] >= 3.0 * of_flat[near].max(initial=0.0) and len(T) >= 2
            if not (wide or bent[g] == 0 and not wide_only):
                continue
            c = cross[T].sum(axis=0)
            c = c / np.linalg.norm(c)
            at = V[np.unique(F[T])]
            o = at.mean(axis=0)
            if len(at) >= 6:
                form = fitted("plane", at, np.broadcast_to(c, at.shape)).form
            else:
                form = SurfaceForm("plane", (float(o[0]), float(o[1]), float(o[2])), (float(c[0]), float(c[1]),
                                                                                      float(c[2])))
            for _ in range(8):                                 # points that are moved a little break a plane to pieces
                new = piece(form, int(T[0]))
                better = flat_anyway(new) if len(new) > len(T) and len(np.unique(F[new])) >= 6 else None
                if better is None:
                    break
                form, T = better, new
            if float(np.abs(distance_to(form, V[np.unique(F[T])])).max()) <= tolerance:
                take(form, T)
    left = [tries]

    def grown(kind: str, starts: Sequence[np.ndarray], seed: int) -> tuple[SurfaceForm, np.ndarray] | None:
        """The form that is fitted to the first of some sets of triangles that it fits, and what it takes in the end."""
        form, T = None, np.zeros(0, np.int64)
        for T in starts:
            if kind != "torus" and _bends_twice(N[T], area[T]) != (kind == "sphere"):
                continue
            left[0] -= 1
            form = fit(kind, T)
            if form is not None:
                break
        for _ in range(12):
            if form is None:
                return None
            new = piece(form, seed)
            if len(new) == len(T) and np.array_equal(new, T):
                break
            T, form = new, fit(kind, new) if len(np.unique(flat[new])) >= least else None
        if form is None or len(np.unique(flat[T])) < least or len(np.unique(F[T])) < _POINTS[kind]:
            return None
        level = flat_anyway(T)
        return (level, T) if level is not None else (form, T) if proven(form, T) and ends(form, T) else None

    def around(g: int) -> list[np.ndarray]:
        """A flat piece with its free neighbours, and theirs, until there is enough to fit something to; and the same
        with two and four times as many rounds, since a narrow strip of a cone says little about it."""
        ring, enough, out = np.array([g]), 0, []
        for k in range(1, 25):
            near = np.unique(beside[ring].indices)
            wider = np.union1d(ring, near[[of[members[k][0]] < 0 for k in near.tolist()]])
            if not enough and len(wider) > least and len(np.unique(F[np.concatenate([members[k]
                                                                                     for k in wider.tolist()])])) >= 10:
                enough = k
            grew = len(wider) > len(ring)
            ring = wider
            if enough and k in (enough, 2 * enough, 4 * enough) or not grew:
                out.append(ring)
            if not grew or enough and k == 4 * enough:
                break
        return out[::-1]
    planes(True)
    curved = [k for k in kinds if k != "plane"]
    for i, kind in enumerate(curved):                                    # the simple ones everywhere before the others
        found, left[0], seen = True, tries, np.zeros(n, bool)
        while found and left[0] > 0:
            found = False
            for g in np.argsort(-of_flat, kind="stable").tolist():
                seed = int(members[g][0])
                if of[seed] >= 0 or left[0] <= 0 or seen[g]:                      # seen: the search failed here already
                    continue
                rings = around(g)
                ring = rings[-1]
                if len(ring) < least:
                    continue
                turn = np.array([float(N[seed] @ N[members[k][0]]) for k in ring.tolist()])
                got = grown(kind, [np.concatenate([members[k] for k in some.tolist()])
                                   for some in (*rings, ring[np.argsort(-turn)[:least]])], seed)
                own = float(area[got[1]].sum()) if got else 0.0
                more = [grown(k, [got[1]], seed) for k in curved[i + 1:]] if got and got[0].kind != "plane" else []
                if got and all(q is None or area[q[1]].sum() <= 1.25 * own for q in more):
                    take(*got)
                    found, seen[:], left[0] = True, False, tries
                else:                                                 # nothing, or a part of a form that comes later
                    seen[ring] = True
    planes(False)
    order = sorted(range(len(faces)), key=lambda i: -float(area[faces[i].triangles].sum()))
    face_of = np.full(m, -1)
    for new_, old in enumerate(order):
        face_of[faces[old].triangles] = new_
    return FacesInTriangles(tuple(faces[i] for i in order), face_of, float(area[face_of >= 0].sum() / area.sum()))
