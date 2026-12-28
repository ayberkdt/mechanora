"""Motions and forces across an interface between two models that know nothing of each other's unknowns.

    u_to = T u_from,     f_from = Tᵀ f_to,     f_to · u_to = f_from · u_from

An :class:`InterfaceMap` carries displacements, velocities and accelerations one way with T and forces the other way
with its transpose. So no work is made or lost at the interface, whatever T is. That a rigid motion arrives as the same
rigid motion is a property of T; it makes force and moment arrive as they left. Both are measured by
:meth:`InterfaceMap.check`.

:data:`MAPS` names the ways to make one (:func:`interface_map`):

* ``mortar``: a face to a face with another mesh, in the mean (:mod:`toporlogy.fem.mesh.mortar`). A constant traction on
  ``to`` arrives as a constant traction;
* ``nearest``: any points (sensors, the nodes of a fluid or of a load table) to a face, each at its nearest place;
* ``rigid``: a face that moves with a point which has displacements and rotations, such as the end of a beam;
* ``section``: any points that move with the cross-sections of a frame, each with that at the nearest place of a member
  (the skin of a wing on its spar);
* ``mean``: a point that follows a face in the mean, which stays free to deform; a force on the point is spread over it.

**A gap** between the faces has a bias. A motion that is handed over as it is does not turn the arm across the gap: a
body that turns as a whole is strained, and a shear force F across a gap g loses the moment F g. With ``arms`` (default)
the turn of the face carries the point over the gap,

    u(x) = u(y) + (d · tᵅ) ∂u/∂sᵅ − (d · n) (∂u/∂sᵅ · n) tᵅ,     d = x − y,

y the place on the face, n its normal, tᵅ the dual tangents: exact for every rigid motion.

**What it is not.** No physics is here. Contact decides where a face presses, a fluid gives pressures, and a sign
belongs to those: normals point out of the body that owns the face.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.mortar import arms_over, mortar_weights, nearest_on_facets
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.structure import Unknowns, motions_of_the_whole

__all__ = ["MAPS", "MeshFace", "InterfaceMap", "interface_map"]


@dataclass(frozen=True)
class MeshFace:
    """``facets`` (nf, 2) of a mesh, for example ``model.facets("top")``; the unknowns are the displacements of all
    nodes of the mesh."""

    mesh: Mesh
    facets: np.ndarray

    @property
    def nodes(self) -> np.ndarray:
        """(nf, k) nodes of the facets."""
        return self.mesh.facet_nodes(self.facets)

    @property
    def group(self) -> Unknowns:
        return Unknowns("displacement", tuple("xyz"[:self.mesh.dim]), "length", self.mesh.points)


@dataclass(frozen=True)
class InterfaceMap:
    """``T`` (unknowns of ``to``, unknowns of ``source``), see the module notes. ``given``: the unknowns of ``to`` that
    it gives, the other rows are empty; ``gap``: the largest distance that was bridged; ``kind``: a key of
    :data:`MAPS`."""

    kind: str
    T: sp.csr_matrix
    to: tuple[Unknowns, ...]
    source: tuple[Unknowns, ...]
    given: np.ndarray
    gap: float = 0.0

    def motion(self, u: np.ndarray) -> np.ndarray:
        """Displacements, velocities or accelerations (n, …) of ``source`` as those of ``to``."""
        return np.asarray(self.T @ u)

    def force(self, f: np.ndarray) -> np.ndarray:
        """Forces (n, …) on the unknowns of ``to`` as those on ``source`` that do the same work."""
        return np.asarray(self.T.T @ f)

    def check(self, seed: int = 0) -> dict[str, float]:
        """What has to be zero, measured: ``work`` that is lost for a random motion and force, over what there is;
        ``rigid``, the largest error of a rigid motion of size 1 (translations, and turns about the middle with the
        arm of the farthest place); ``force`` and ``moment``, the difference of the resultants of random forces, over
        the sum of the forces (times that arm)."""
        rng = np.random.default_rng(seed)
        places = np.vstack([g.places for g in self.to])
        middle = 0.5 * (places.min(axis=0) + places.max(axis=0))
        A, B = (motions_of_the_whole(g, middle) for g in (self.to, self.source))
        arm = float(np.linalg.norm(places - middle, axis=1).max()) or 1.0
        dim = places.shape[1]
        size = np.concatenate([np.ones(dim), np.full(A.shape[1] - dim, 1.0 / arm)])
        u, f = rng.standard_normal(self.T.shape[1]), np.zeros(self.T.shape[0])
        f[self.given] = rng.standard_normal(len(self.given))
        there, back = self.motion(u), self.force(f)
        total = float(np.abs(f).sum())
        left = A[self.given] - (self.T @ B)[self.given]
        off = np.abs(A.T @ f - B.T @ back)
        return {"work": abs(float(f @ there - back @ u)) / float(np.abs(f) @ np.abs(there)),
                "rigid": float(np.abs(left * size).max()), "force": float(off[:dim].max()) / total,
                "moment": float(off[dim:].max()) / (total * arm)}


def _spread(rows: np.ndarray, cols: np.ndarray, blocks: np.ndarray, n: int, m: int) -> sp.csr_matrix:
    """Sum of the ``blocks`` (k, d, d) at the nodes ``rows`` and ``cols``."""
    d = blocks.shape[1]
    r = d * rows[:, None, None] + np.arange(d)[None, :, None] + np.zeros((1, 1, d), int)
    c = d * cols[:, None, None] + np.arange(d)[None, None, :] + np.zeros((1, d, 1), int)
    out = sp.csr_matrix((blocks.ravel(), (r.ravel(), c.ravel())), shape=(d * n, d * m))
    out.sum_duplicates()
    out.eliminate_zeros()
    return out


def _mortar(to: MeshFace, source: MeshFace, tol: float | None = None, arms: bool = True) -> InterfaceMap:
    d, facet = to.mesh.dim, to.mesh.ref.facet_element
    if source.mesh.ref.facet_element != facet:
        raise ValueError(f"mortar: both faces need the same kind of facets, {facet} and "
                         f"{source.mesh.ref.facet_element} do not go together; `nearest` takes any")
    X, Y, cs, cm = to.mesh.points, source.mesh.points, to.nodes, source.nodes
    nodes, i, j, w, gap, _ = mortar_weights(facet, X, cs, Y, cm, _reach(X[cs], tol))
    T = _spread(nodes[i], j, w[:, None, None] * np.eye(d), len(X), len(Y))
    if arms:
        at = np.zeros((len(nodes), d))
        np.add.at(at, i, w[:, None] * Y[j])
        a, b, blocks = arms_over(facet, Y, cm, at, X[nodes] - at)
        T = sp.csr_matrix(T + _spread(nodes[a], b, blocks, len(X), len(Y)))
    return InterfaceMap("mortar", T, (to.group,), (source.group,), (d * nodes[:, None] + np.arange(d)).ravel(), gap)


def _nearest(to: np.ndarray | MeshFace, source: MeshFace, tol: float | None = None, arms: bool = True) -> InterfaceMap:
    """``to``: points (n, dim), or a face, of which the nodes count."""
    Y, cm, facet, d = source.mesh.points, source.nodes, source.mesh.ref.facet_element, source.mesh.dim
    if isinstance(to, MeshFace):
        group, nodes = to.group, np.unique(to.nodes)
    else:
        points = np.asarray(to, float).reshape(-1, d)
        group, nodes = Unknowns("displacement", tuple("xyz"[:d]), "length", points), np.arange(len(points))
    X = group.places
    which, N, far, _ = nearest_on_facets(facet, Y[cm], X[nodes])
    if tol is not None and (far > tol).any():
        raise ValueError(f"nearest: {int((far > tol).sum())} of {len(nodes)} points are farther than {tol:.4g} from "
                         f"the face, the farthest {far.max():.4g}")
    k = N.shape[1]
    T = _spread(np.repeat(nodes, k), cm[which].ravel(), N.reshape(-1, 1, 1) * np.eye(d), len(X), len(Y))
    if arms:
        at = np.einsum("nk,nki->ni", N, Y[cm[which]])
        a, b, blocks = arms_over(facet, Y, cm, at, X[nodes] - at)
        T = sp.csr_matrix(T + _spread(nodes[a], b, blocks, len(X), len(Y)))
    return InterfaceMap("nearest", T, (group,), (source.group,), (d * nodes[:, None] + np.arange(d)).ravel(),
                        float(far.max()))


def _point(at: Any, dim: int) -> tuple[Unknowns, Unknowns]:
    p = np.asarray(at, float).reshape(1, dim)
    return (Unknowns("displacement", tuple("xyz"[:dim]), "length", p, 0, 0, "point"),
            Unknowns("rotation", ("x", "y", "z") if dim == 3 else ("z",), "1", p, dim, 0, "point"))


def _rigid(to: MeshFace, source: Any) -> InterfaceMap:
    """``source``: the place of the point; its unknowns are its displacements and its rotations."""
    d, nodes = to.mesh.dim, np.unique(to.nodes)
    given = (d * nodes[:, None] + np.arange(d)).ravel()
    R = motions_of_the_whole((to.group,), source)
    T = sp.lil_matrix(R.shape)
    T[given] = R[given]
    return InterfaceMap("rigid", sp.csr_matrix(T), (to.group,), _point(source, d), given)


def _section(to: np.ndarray, source: Any, tol: float | None = None) -> InterfaceMap:
    """``to``: points (n, dim); ``source``: a :class:`~toporlogy.fem.frame.Frame`."""
    X = np.asarray(to, float).reshape(-1, source.dim)
    T, far = source.carries(X)
    if tol is not None and (far > tol).any():
        raise ValueError(f"section: {int((far > tol).sum())} of {len(X)} points are farther than {tol:.4g} from the "
                         f"members, the farthest {far.max():.4g}")
    group = Unknowns("displacement", tuple("xyz"[:source.dim]), "length", X)
    return InterfaceMap("section", T, (group,), source.unknowns(), np.arange(X.size), float(far.max()))


def _mean(to: Any, source: MeshFace) -> InterfaceMap:
    """``to``: the place of the point. The rigid motion that comes closest to that of the face, weighted by its area."""
    m, d = source.mesh, source.mesh.dim
    f = get(m.ref.facet_element)
    g = kn.facet_geometry(f, m.points[source.nodes], m.cell_centroids()[np.asarray(source.facets)[:, 0]],
                          2 * f.degree + 2)
    Me = np.einsum("qa,qb,fq->fab", g.N, g.N, g.dS)
    k = f.n_nodes
    rows, cols = np.repeat(source.nodes, k, axis=1).ravel(), np.tile(source.nodes, (1, k)).ravel()
    M = sp.csr_matrix((Me.ravel(), (rows, cols)), shape=(m.n_nodes, m.n_nodes))
    W = sp.kron(M, sp.eye(d), format="csr")
    R = motions_of_the_whole((source.group,), to)
    A = R.T @ (W @ R)
    size = np.sqrt(np.diag(A))
    if not (size > 0).all() or np.linalg.cond(A / np.outer(size, size)) > 1e10:
        raise ValueError("mean: the face is empty, a line or a point and does not know how it turns")
    T = np.linalg.solve(A, np.asarray(W @ R).T)
    return InterfaceMap("mean", sp.csr_matrix(T), _point(to, d), (source.group,), np.arange(R.shape[1]))


def _reach(V: np.ndarray, tol: float | None) -> float:
    return 0.1 * float(np.linalg.norm(V - V.mean(axis=1, keepdims=True), axis=2).max()) if tol is None else float(tol)


MAPS: dict[str, Callable[..., InterfaceMap]] = {"mortar": _mortar, "nearest": _nearest, "rigid": _rigid, "mean": _mean,
                                              "section": _section}
"""Name → what makes the map (module notes)."""


def interface_map(kind: str, to: Any, source: Any, **options: Any) -> InterfaceMap:
    """The map of a ``kind`` of :data:`MAPS` that gives the motions of ``to`` from those of ``source``. ``mortar`` and
    ``nearest`` take ``tol``, how far apart the faces may be, and ``arms``."""
    if kind not in MAPS:
        raise ValueError(f"interface map: {' | '.join(MAPS)}, got {kind!r}")
    return MAPS[kind](to, source, **options)
