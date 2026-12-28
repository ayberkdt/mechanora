"""Meshes with cells of half the size, made by dividing every cell: 3 or 4 of them tell an order of convergence.

:func:`halved` divides a triangle and a quadrilateral into 4 cells and a tetrahedron and a brick into 8, of the same
element. The new nodes lie where the shape functions of the old cell put them, so the shape of the body does not change;
regions, faces and named points go along. On a curved side of a drawing the new nodes are then moved onto the side
(``sides``), in an extruded solid at every height and in a solid of revolution at every angle, so that the meshes tend
to the part that was drawn and not to the coarsest mesh of it.

Why not mesh again with a smaller size? Two meshes that a generator makes for two sizes differ in more than the size,
and what they give is scattered by that; on the ellipse of NAFEMS LE1 the stress of three such meshes goes to and fro
(``docs/foundations/prereg/FD_V05_error_budget.md``). The cells of a divided mesh are those of the mesh before, at half
the size, and the error follows its order.

A tetrahedron is cut at its corners into four of its own shape; the octahedron that remains is cut along one fixed
diagonal, by the scheme of Bey, which gives cells of at most three shapes however often it is repeated.
"""
from __future__ import annotations

from collections.abc import Sequence
from functools import cache

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.core.drawing import Side
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.reference import get

__all__ = ["halved", "nearest_on_side"]

_SAME = 1e-9                                                                                 # of the size of the part


@cache
def _children(element: str) -> tuple[np.ndarray, tuple[tuple[tuple[int, int], ...], ...], np.ndarray]:
    """Places (children, nodes, dim) of the nodes of the children in the reference cell; for every facet of the cell the
    (child, facet) that lie on it; for every node of the cell (child, node) at the same place."""
    ref = get(element)
    X, V = ref.nodes, ref.nodes[:ref.n_vertices]
    if ref.kind == "Q":
        places = np.array([(X + V[k]) / 2.0 for k in range(len(V))])
    else:
        lam = np.column_stack([1.0 - (X - V[0]) @ np.linalg.inv(V[1:] - V[0]) @ np.ones(ref.dim),
                               (X - V[0]) @ np.linalg.inv(V[1:] - V[0])])
        m = {(i, j): (V[i] + V[j]) / 2.0 for i in range(len(V)) for j in range(i + 1, len(V))}
        if ref.dim == 2:
            inner = [[m[1, 2], m[0, 2], m[0, 1]]]
        else:                                                                    # Bey: along the diagonal 02 - 13
            inner = [[m[0, 1], m[0, 2], m[0, 3], m[1, 3]], [m[0, 1], m[0, 2], m[1, 2], m[1, 3]],
                     [m[0, 2], m[0, 3], m[1, 3], m[2, 3]], [m[0, 2], m[1, 2], m[1, 3], m[2, 3]]]
        whole = np.linalg.det(V[1:] - V[0])
        tets = []
        for c in [*(np.array([(v + V[k]) / 2.0 for v in V]) for k in range(len(V))), *map(np.array, inner)]:
            tets.append(c if np.linalg.det(c[1:] - c[0]) * whole > 0.0 else c[[1, 0, *range(2, len(c))]])
        places = np.array([lam @ c for c in tets])
    facets = []
    for own in ref.facets:
        F = X[list(own)]
        n = np.linalg.svd(F[1:] - F[0])[2][-1]
        on = np.abs((places - F[0]) @ n) < 1e-12
        facets.append(tuple((c, g) for c in range(len(places)) for g, q in enumerate(ref.facets)
                            if on[c, list(q)].all()))
    same = np.array([np.argwhere(np.abs(places - x).max(axis=2) < 1e-12)[0] for x in X])
    return places, tuple(facets), same


def _numbered(P: np.ndarray, tol: float) -> tuple[np.ndarray, int]:
    """One number for all points within ``tol``: those that fall into one box of one of two grids, half a box apart."""
    ids = [np.unique(np.round(P / tol + s).astype(np.int64), axis=0, return_inverse=True)[1].reshape(-1)
           for s in (0.0, 0.5)]
    n = int(ids[0].max()) + 1
    k, of = connected_components(sp.coo_matrix((np.ones(len(P)), (ids[0], n + ids[1])),
                                               shape=(n + int(ids[1].max()) + 1,) * 2), directed=False)
    out = of[ids[0]]
    first = np.full(k, len(P))
    np.minimum.at(first, out, np.arange(len(P)))
    order = np.empty(k, np.int64)
    order[np.argsort(first)] = np.arange(k)                                                     # as they come
    return order[out], k


def nearest_on_side(side: Side, X: np.ndarray) -> np.ndarray:
    """The points of ``side`` next to the points ``X`` (n, 2)."""
    a, b, c, turn = side._numbers                                                               # (pieces, 2), (pieces,)
    X = np.asarray(X, float)
    best, out = np.full(len(X), np.inf), np.empty_like(X)
    for i in range(len(turn)):
        if np.isnan(c[i, 0]):
            d = b[i] - a[i]
            Y = a[i] + np.clip((X - a[i]) @ d / (d @ d), 0.0, 1.0)[:, None] * d
        else:
            r, v = a[i] - c[i], X - c[i]
            w = np.arctan2(r[0] * v[:, 1] - r[1] * v[:, 0], v @ r) * np.sign(turn[i])
            w = np.clip(w, 0.0, abs(turn[i])) * np.sign(turn[i])
            Y = c[i] + np.column_stack([np.cos(w) * r[0] - np.sin(w) * r[1], np.sin(w) * r[0] + np.cos(w) * r[1]])
        off = np.linalg.norm(Y - X, axis=1)
        closer = off < best
        best[closer], out[closer] = off[closer], Y[closer]
    return out


def _flat(X: np.ndarray, how: str) -> np.ndarray:
    return X[..., :2] if how != "revolved" else np.stack([np.hypot(X[..., 0], X[..., 1]), X[..., 2]], axis=-1)


def _on_the_sides(X: np.ndarray, parents: np.ndarray, kids: list[np.ndarray], sides: Sequence[Side], how: str,
                  size: float) -> None:
    """Move the nodes ``kids`` of the divided facets whose old nodes ``parents`` (facets, nodes, dim) lie on a side."""
    P = _flat(parents, how)
    for s in sides:
        if how != "revolved" and not s.curved:
            continue
        on = np.linalg.norm(nearest_on_side(s, P.reshape(-1, 2)) - P.reshape(-1, 2), axis=1).reshape(P.shape[:2])
        found = np.flatnonzero((on < _SAME * size).all(axis=1))
        if not len(found):
            continue
        nodes = np.unique(np.concatenate([k[found].ravel() for k in kids]))
        old = _flat(X[nodes], how)
        new = nearest_on_side(s, old)
        if how == "revolved":
            r = np.where(old[:, 0] > 0.0, new[:, 0] / np.where(old[:, 0] > 0.0, old[:, 0], 1.0), 0.0)
            X[nodes, 0], X[nodes, 1], X[nodes, 2] = X[nodes, 0] * r, X[nodes, 1] * r, new[:, 1]
        else:
            X[nodes, :2] = new


def halved(mesh: Mesh, sides: Sequence[Side] = (), how: str = "plane") -> Mesh:
    """Module notes. ``sides`` of the drawing of the part; ``how`` it became the part: ``plane``, ``extruded`` (x, y of
    the drawing at every height) or ``revolved`` (radius and height). A mesh that was cut open is refused: its two sides
    would grow together."""
    if how not in ("plane", "extruded", "revolved"):
        raise ValueError(f"how: plane, extruded or revolved, got {how!r}")
    ref = mesh.ref
    if ref.bubble:
        raise ValueError(f"{mesh.element} is divided before its cells get their middle node")
    places, inside, same = _children(mesh.element)
    size = float(np.ptp(mesh.points, axis=0).max())
    used = mesh.used_nodes()
    if _numbered(mesh.points[used], _SAME * size)[1] < len(used):
        raise ValueError("the mesh has two nodes at one place; divide it before it is cut open")
    kids = len(places)
    N = ref.shape(places.reshape(-1, ref.dim))                                               # (children · nodes, nodes)
    P = np.einsum("qa,eai->eqi", N, mesh.points[mesh.cells]).reshape(-1, mesh.dim)
    number, n = _numbered(P, _SAME * size)
    X = np.empty((n, mesh.dim))
    X[number[::-1]] = P[::-1]                                                          # of equal ones the first counts
    cells = number.reshape(mesh.n_cells * kids, -1)

    def divided(f: np.ndarray) -> np.ndarray:
        f = np.asarray(f, np.int64).reshape(-1, 2)
        out = [np.column_stack([f[f[:, 1] == k, 0] * kids + c, np.full((f[:, 1] == k).sum(), g)])
               for k in range(len(inside)) for c, g in inside[k]]
        out_ = np.concatenate(out)
        return out_[np.lexsort((out_[:, 1], out_[:, 0]))]
    sets = {k: divided(v) for k, v in mesh.facet_sets.items()}
    new = Mesh(X, cells, mesh.element, cell_tags=np.repeat(mesh.cell_tags, kids), facet_sets=sets,
               regions=dict(mesh.regions))
    if len(sides):
        every = np.unique(np.concatenate([mesh.boundary_facets(), *(np.asarray(v).reshape(-1, 2)
                                                                    for v in mesh.facet_sets.values())]), axis=0)
        for k in range(len(inside)):
            f = every[every[:, 1] == k]
            if len(f):
                own = [new.cells[f[:, 0] * kids + c][:, list(ref.facets[g])] for c, g in inside[k]]
                _on_the_sides(X, mesh.points[mesh.facet_nodes(f)], own, sides, how, size)
    at = np.full(mesh.n_nodes, -1, np.int64)
    for a, (c, b) in enumerate(same.tolist()):
        at[mesh.cells[:, a]] = cells[np.arange(mesh.n_cells) * kids + c, b]
    for name, v in mesh.node_sets.items():
        f = mesh.facet_sets.get(name)
        whole = f is not None and np.array_equal(np.unique(mesh.facet_nodes(f)), np.unique(v))
        new.node_sets[name] = np.unique(new.facet_nodes(sets[name])) if whole else np.unique(at[np.asarray(v)])
    return new
