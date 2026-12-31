"""Cutting chosen edges of a mesh of triangles or tetrahedra in two.

    q = split_edges(mesh, edges)                         # (n, 2) corners of the edges; T3, T6, T4, T10

Every cell around such an edge becomes two, so no node is left hanging, and nothing else of the mesh changes: its other
nodes keep their numbers and places, regions and sets go with the pieces. Of two chosen edges in one cell the longer is
cut first; the other one is still there afterwards.

Cells of the second degree are cut in their own coordinates. The pieces of a curved cell together are the same curved
cell, so that volume, surface and every quadratic field stay what they were."""
from __future__ import annotations

from typing import Any

import numpy as np

from toporlogy.fem.mesh.cells import CELL_EDGES
from toporlogy.fem.mesh.mesh import Mesh

__all__ = ["split_edges"]


def split_edges(mesh: Mesh, edges: Any) -> Mesh:
    """The mesh with the given edges cut in the middle (notes of the module). An edge that is none of the mesh is an
    error."""
    ref = mesh.ref
    if mesh.element not in ("T3", "T6", "T4", "T10"):
        raise ValueError(f"triangles or tetrahedra are needed, got {mesh.element}")
    E = np.unique(np.sort(np.asarray(edges, np.int64).reshape(-1, 2), axis=1), axis=0)
    local, nv, second = CELL_EDGES[ref.cell], ref.n_vertices, ref.degree == 2
    cells, tags = mesh.cells.copy(), mesh.cell_tags.copy()
    X = [mesh.points]
    n = mesh.n_nodes
    facets = {k: v.copy() for k, v in mesh.facet_sets.items()}
    # the facet that does not hold a corner
    away = [next(i for i, f in enumerate(ref.facets) if k not in f[:nv - 1]) for k in range(nv)]
    border = mesh.boundary_facets()
    loose = {k: set(v.tolist()) for k, v in mesh.node_sets.items() if k not in facets}
    seen = False
    while len(E):
        P = np.concatenate(X)
        C = np.sort(np.stack([cells[:, list(e)] for e in local], axis=1), axis=2)                 # (cells, edges, 2)
        code = C[..., 0] * n + C[..., 1]
        want = E[:, 0] * n + E[:, 1]
        at = np.searchsorted(want, code)
        hit = (at < len(want)) & (want[np.minimum(at, len(want) - 1)] == code)
        there = np.zeros(len(want), bool)
        there[at[hit]] = True
        if not there.all() and not seen:
            a, b = E[np.flatnonzero(~there)[0]].tolist()
            raise ValueError(f"no edge between the nodes {a} and {b}")
        seen = True
        length = np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1)
        rank = np.empty(len(E), np.int64)
        rank[np.lexsort((want, -length))] = np.arange(len(E))
        mine = np.where(hit, rank[np.minimum(at, len(E) - 1)], len(E))
        first = mine.argmin(axis=1)
        best = mine[np.arange(len(cells)), first]
        # an edge is cut now if it comes first in all of its cells
        blocked = np.zeros(len(E) + 1, bool)
        blocked[mine[hit & (mine != best[:, None])]] = True
        go = np.flatnonzero((best < len(E)) & ~blocked[best])
        own = first[go]                                                                         # which edge of the cell
        i, j = np.array(local)[own].T
        a, b = cells[go, i], cells[go, j]
        key, inv = np.unique(np.sort(np.stack([a, b], axis=1), axis=1), axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        if second:
            mid = np.empty(len(key), np.int64)
            mid[inv] = cells[go, nv + own]
        else:
            mid = n + np.arange(len(key))
            X.append(0.5 * (P[key[:, 0]] + P[key[:, 1]]))
            n += len(key)
        m = mid[inv]
        for s in loose.values():                             # a midpoint on the border belongs to the sets of both ends
            for k in _on_border(cells, border, key, mesh):
                if {int(key[k, 0]), int(key[k, 1])} <= s:
                    s.add(int(mid[k]))
        one, two = cells[go].copy(), cells[go].copy()
        rows = np.arange(len(go))
        one[rows, i], two[rows, j] = m, m                           # the corner i (j) goes to the middle
        if second:
            got, more, n = _middles(ref, cells[go], P, i, j, m, n)
            X.append(more)
            for k, (p, q) in enumerate(local):
                for piece, out in ((one, i), (two, j)):
                    touched = np.flatnonzero((out == p) | (out == q))
                    other = np.where(out[touched] == p, q, p)
                    piece[touched, nv + k] = got[touched, out[touched], other]
        new = len(cells) + rows
        born = np.full(len(cells), -1)
        born[go] = new
        gone_one, gone_two = np.array(away)[j], np.array(away)[i]
        lost = np.full((len(cells) + len(go),), -1)
        lost[go], lost[new] = gone_one, gone_two

        def follow(f: np.ndarray, born: np.ndarray = born, lost: np.ndarray = lost) -> np.ndarray:
            f = np.concatenate([f, np.column_stack([born[f[:, 0]], f[:, 1]])[born[f[:, 0]] >= 0]])
            return np.asarray(f[lost[f[:, 0]] != f[:, 1]])
        facets, border = {k: follow(f) for k, f in facets.items()}, follow(border)
        cells[go] = one
        cells, tags = np.concatenate([cells, two]), np.concatenate([tags, tags[go]])
        done = key[:, 0] * n + key[:, 1]
        E = E[~np.isin(E[:, 0] * n + E[:, 1], done)]
    out = Mesh(np.concatenate(X), cells, mesh.element, tags, facets, {}, dict(mesh.regions))
    out.node_sets = {k: np.array(sorted(loose[k]), np.int64) if k in loose else np.unique(out.facet_nodes(facets[k]))
                     for k in mesh.node_sets}
    return out


def _on_border(cells: np.ndarray, border: np.ndarray, key: np.ndarray, mesh: Mesh) -> list[int]:
    """Which of the edges ``key`` lie on a facet of the border."""
    k = mesh.ref.n_vertices - 1
    F = np.array([f[:k] for f in mesh.ref.facets])[border[:, 1]]
    V = np.sort(np.take_along_axis(cells[border[:, 0]], F, axis=1), axis=1)
    pairs = {(int(r[p]), int(r[q])) for r in V.tolist() for p in range(k) for q in range(p + 1, k)}
    return [i for i, (a, b) in enumerate(key.tolist()) if (a, b) in pairs]


def _middles(ref: Any, C: np.ndarray, P: np.ndarray, i: np.ndarray, j: np.ndarray, m: np.ndarray, n: int
             ) -> tuple[np.ndarray, np.ndarray, int]:
    """New nodes in the middles of the halves of the cut edges and of the lines from their middles to the other corners:
    (cells, moved corner, other corner) → number; their places; the count of nodes."""
    nv = ref.n_vertices
    V = ref.nodes[:nv]
    rows = np.arange(len(C))
    keys, places, where = [], [], []
    got = np.full((len(C), nv, nv), -1, np.int64)
    for other in range(nv):
        # from the middle to the corner ``other``: a quarter of the way for the ends of the edge themselves
        xi = 0.5 * (0.5 * (V[i] + V[j]) + V[other])
        for t in np.unique(np.stack([i, j], axis=1), axis=0):
            on = np.flatnonzero((i == t[0]) & (j == t[1]))
            N = ref.shape(xi[on[:1]])[0]
            keys.append(np.stack([m[on], C[on, other]], axis=1))
            places.append(np.einsum("k,ckd->cd", N, P[C[on]]))
            where.append(np.stack([on, np.full(len(on), other)], axis=1))
    K, first, inv = np.unique(np.concatenate(keys), axis=0, return_index=True, return_inverse=True)
    W, inv = np.concatenate(where), inv.reshape(-1)
    number = np.empty((len(C), nv), np.int64)
    number[W[:, 0], W[:, 1]] = n + inv
    for q in range(nv):
        got[rows, i, q] = number[:, q]
        got[rows, j, q] = number[:, q]
    # the piece in which i moved to the middle keeps j, and its half edge is the one towards j
    return got, np.concatenate(places)[first], n + len(K)
