"""Planes, cylinders, cones, balls and rings in a mesh of triangles
(``docs/foundations/prereg/GP_G10b_smooth_surfaces.md``).

    found = faces_in_triangles(V, F, tolerance=1e-3)
    for f in found.faces: f.form, f.triangles, f.worst

A mesh that was made from a drawing has its points on the faces of the drawing. Triangles in one plane are put
together first. From such a piece and its neighbours, the largest first, the forms of :mod:`toporlogy.cad.fitting`
are fitted, the simplest first; each takes all triangles that hang together with it, lie on it within ``tolerance``
and do not lean out of it by more than ``lean``, is fitted again to all of them, and so on until nothing changes. A
curved form needs at least ``least`` pieces that are not in one plane: three strips beside each other, seen from the
end, have four corners, and four corners that lie like those of a trapezium are on a circle whatever the surface is.
Tangent faces, a plane that runs into a rounding, are parted by the distance and not by an edge. Pieces that no curved
form takes are planes if their border is sharp or if they are much wider than their neighbours; the rest is *free*.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.cad.fitting import ORDER, distance_to, fitted
from toporlogy.cad.model import SurfaceForm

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
                       kinds: tuple[str, ...] = ORDER, sharp: float = 40.0, tries: int = 300) -> FacesInTriangles:
    """The faces by formula in a mesh of triangles with common points. ``lean`` in degrees: between a triangle and the
    form at its middle. ``sharp`` in degrees: edges that bend more than this are borders between faces. ``tries``: how
    many places are looked at before the rest is called free."""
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
            f = fitted(kind, V[at], d[at])
        except ValueError:
            return None
        q, whole = f.form, float(np.ptp(V, axis=0).max())
        if q.kind == "cone" and not 0.01 < float(q.angle or 0.0) < 1.55 or (q.radius or 0.0) > 100.0 * whole:
            return None                                                                   # nearly a plane or a cylinder
        return q if f.worst <= tolerance else None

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
            if float(np.abs(distance_to(form, at)).max()) <= tolerance:
                take(form, T)
    planes(True)
    for kind in [k for k in kinds
                 if k != "plane"]:                          # the simple ones everywhere before the others
        found, left = True, tries
        while found and left > 0:
            found, seen = False, np.zeros(n,
                                          bool)                            # places where the search has failed already
            for g in np.argsort(-of_flat, kind="stable").tolist():
                seed = int(members[g][0])
                if of[seed] >= 0 or left <= 0 or seen[g]:
                    continue
                ring = np.array([g])
                for _ in range(6):
                    near = np.unique(beside[ring].indices)
                    ring = np.union1d(ring, near[[of[members[k][0]] < 0 for k in near.tolist()]])
                    if len(ring) > least and len(np.unique(F[np.concatenate([members[k]
                                                                             for k in ring.tolist()])])) >= 10:
                        break
                if len(ring) < least:
                    continue
                left -= 1
                turn = np.array([float(N[seed] @ N[members[k][0]]) for k in ring.tolist()])
                form, T = None, np.zeros(0, np.int64)
                for some in (ring, ring[np.argsort(-turn)[:least]]):
                    T = np.concatenate([members[k] for k in some.tolist()])
                    if kind in ("cylinder", "cone") and _bends_twice(N[T], area[T]):
                        continue
                    form = fit(kind, T)
                    if form is not None:
                        break
                for _ in range(12):
                    if form is None:
                        break
                    new = piece(form, seed)
                    if len(new) == len(T) and np.array_equal(new, T):
                        break
                    T, form = new, fit(kind, new) if len(np.unique(flat[new])) >= least else None
                if form is not None and len(np.unique(flat[T])) >= least:
                    take(form, T)
                    found = True
                    seen[:] = False
                else:
                    seen[ring] = True
    planes(False)
    order = sorted(range(len(faces)), key=lambda i: -float(area[faces[i].triangles].sum()))
    face_of = np.full(m, -1)
    for new_, old in enumerate(order):
        face_of[faces[old].triangles] = new_
    return FacesInTriangles(tuple(faces[i] for i in order), face_of, float(area[face_of >= 0].sum() / area.sum()))
