"""Surfaces of quadrilaterals from a signed field, with sharp edges
(``docs/foundations/prereg/GP_G10a_dual_surface.md``).

    s = dual_surface(result.implicit, lo, hi, size=2.0)        # V (n, 3), Q (m, 4)
    s = evened(s, result.implicit, rounds=10)                  # the same surface with more even quadrilaterals

A grid lies over the field φ (negative inside). Where an edge of the grid crosses the surface stands a quadrilateral
between the four cells around that edge, and every cell that the surface crosses holds one point for each piece of
surface in it (the pieces are those of marching cubes, the undecided faces are decided by the saddle of the bilinear
field, Nielson and Hamann 1991, so that both cells beside a face decide alike). The point is the one nearest to the
tangent planes at the crossings, in the sense of least squares (Ju, Losasso, Schaefer and Warren 2002, dual
contouring): on an edge or in a corner of the shape it lies on that edge or corner, which triangles between crossings
cut off. ``rank`` says what a point is: 1 on a smooth piece, 2 on an edge, 3 in a corner.

The crossings are found on φ itself and not between grid values, so the points are good to second order in the size of
the cells even where φ is no distance. Where the surface would touch itself in an edge, the face between the two cells
is decided the other way (Wenger 2013), and ``report["faces turned"]`` counts them. What is thinner than a cell can be
lost: :class:`DualSurface` has the topology that came out, and the caller compares it with what should be there.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["DualSurface", "dual_surface", "evened", "surface_topology"]

Field = Callable[[np.ndarray], np.ndarray]
_CORNERS = np.array([(i, j, k) for k in (0, 1) for j in (0, 1) for i in (0, 1)])                      # x runs fastest
_EDGES = [(a, a + (1 << d)) for d in range(3) for a in range(8)
          if not a >> d & 1]                 # 4 along x, y, z each
_EDGE_AT = {frozenset(e): i for i, e in enumerate(_EDGES)}
_FACES = [(0, 2, 6, 4), (1, 3, 7, 5), (0, 1, 5, 4), (2, 3, 7, 6), (0, 1, 3, 2), (4, 5, 7,
                                                                                 6)]          # corners in a ring


@dataclass(frozen=True, eq=False)
class DualSurface:
    """``V`` (n, 3), ``Q`` (m, 4) seen from outside against the clock, ``rank`` (n,), ``size`` of the cells, ``report``:
    pieces, handles, edges that do not have two quadrilaterals."""

    V: np.ndarray
    Q: np.ndarray
    rank: np.ndarray
    size: float
    report: dict[str, Any] = field(default_factory=dict)

    @property
    def closed(self) -> bool:
        return not self.report["open edges"] and not self.report["crowded edges"]

    def triangles(self) -> np.ndarray:
        """Every quadrilateral cut along its shorter diagonal."""
        P, Q = self.V[self.Q], self.Q
        first = np.linalg.norm(P[:, 0] - P[:, 2], axis=1) <= np.linalg.norm(P[:, 1] - P[:, 3], axis=1)
        a = np.where(first[:, None], Q[:, [0, 1, 2]], Q[:, [0, 1, 3]])
        b = np.where(first[:, None], Q[:, [0, 2, 3]], Q[:, [1, 2, 3]])
        return np.concatenate([a, b])


def surface_topology(Q: np.ndarray, n: int) -> dict[str, Any]:
    """Pieces, Euler number, handles, open edges (one face), crowded edges (more than two) and pinched points (faces
    around a point in several fans) of faces with any fixed number of corners."""
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    k = Q.shape[1]
    E = np.sort(np.concatenate([Q[:, [i, (i + 1) % k]] for i in range(k)]), axis=1)
    U, count = np.unique(E, axis=0, return_counts=True)
    used = np.unique(Q)
    G = sp.coo_matrix((np.ones(len(U)), (U[:, 0], U[:, 1])), (n, n))
    label = connected_components(G, directed=False)[1]
    pieces = len(np.unique(label[used]))
    fans = 0
    if len(Q):                                  # corners of faces around a point, joined where they share an edge there
        corner = np.arange(Q.size).reshape(Q.shape)
        ends = []
        for i in range(k):
            j = (i + 1) % k
            ends.append(np.column_stack([np.sort(Q[:, [i, j]], axis=1), Q[:, i], corner[:, i]]))
            ends.append(np.column_stack([np.sort(Q[:, [i, j]], axis=1), Q[:, j], corner[:, j]]))
        A = np.concatenate(ends)
        A = A[np.lexsort(A.T[::-1])]
        same = (A[1:, :3] == A[:-1, :3]).all(axis=1)
        H = sp.coo_matrix((np.ones(int(same.sum())), (A[:-1][same, 3], A[1:][same, 3])), (Q.size, Q.size))
        fans = connected_components(H, directed=False)[0]
    euler = len(used) - len(U) + len(Q)
    return {"pieces": pieces, "euler": euler, "handles": pieces - euler // 2 if euler % 2 == 0 else None,
            "open edges": int((count == 1).sum()), "crowded edges": int((count > 2).sum()),
            "pinched points": int(fans - len(used))}


def _pieces(signs: int, faces: int) -> list[int]:
    """For each of the 12 edges of a cell the number of its piece of surface, −1 without a crossing. ``signs``: bit c
    for a corner inside; ``faces``: bit f where the inside of an undecided face is one piece."""
    inside = [bool(signs >> c & 1) for c in range(8)]
    parent = list(range(12))

    def root(i: int) -> int:
        while parent[i] != i:
            i = parent[i]
        return i
    for f, ring in enumerate(_FACES):
        cut = [_EDGE_AT[frozenset((ring[i], ring[(i + 1) % 4]))] for i in range(4)
               if inside[ring[i]] != inside[ring[(i + 1) % 4]]]
        if len(cut) == 2:
            parent[root(cut[0])] = root(cut[1])
        elif len(cut) == 4:                                    # the curve goes around the corners that are cut off
            joined = bool(faces >> f & 1)
            for i in range(4):
                if inside[ring[i]] != joined:
                    a = _EDGE_AT[frozenset((ring[i], ring[(i + 1) % 4]))]
                    b = _EDGE_AT[frozenset((ring[i], ring[(i + 3) % 4]))]
                    parent[root(a)] = root(b)
    out, seen = [-1] * 12, {}                                                                 # type: ignore[var-annotated]
    for i, (a, b) in enumerate(_EDGES):
        if inside[a] != inside[b]:
            out[i] = seen.setdefault(root(i), len(seen))
    return out


def _crossings(phi: Field, A: np.ndarray, B: np.ndarray, fa: np.ndarray, fb: np.ndarray, rounds: int) -> np.ndarray:
    """Points of φ = 0 on the segments AB, by the method of Illinois."""
    ta, tb = np.zeros(len(A)), np.ones(len(A))
    ga, gb = fa.copy(), fb.copy()
    t = ta
    for _ in range(rounds):
        t = np.clip(tb - gb * (tb - ta) / np.where(gb == ga, 1.0, gb - ga), np.minimum(ta, tb), np.maximum(ta, tb))
        g = phi(A + t[:, None] * (B - A))
        keep = g * gb < 0                                                         # the root is between t and tb
        ta, ga = np.where(keep, tb, ta), np.where(keep, gb, 0.5 * ga)
        tb, gb = t, g
        if np.abs(gb).max(initial=0.0) == 0.0:
            break
    return np.asarray(A + t[:, None] * (B - A))


def _normals(phi: Field, P: np.ndarray, step: float) -> np.ndarray:
    G = np.stack([phi(P + step * e) - phi(P - step * e) for e in np.eye(3)], axis=1)
    return np.asarray(G / np.maximum(np.linalg.norm(G, axis=1, keepdims=True), 1e-300))


@cite("ju_2002", note="points by least squares of tangent planes; from memory")
@cite("nielson_hamann_1991", note="the saddle of the bilinear field decides an undecided face; from memory")
def dual_surface(phi: Field, lo: Sequence[float] | np.ndarray, hi: Sequence[float] | np.ndarray, size: float,
                 sharp: float = 0.1, rounds: int = 12, chunk: int = 200_000) -> DualSurface:
    """The surface φ = 0 in a box. ``size``: of the cells, made a little smaller so that they fill the box. ``sharp``:
    directions whose share in the tangent planes is below this part of the largest one are left to the mean of the
    crossings; 0 follows every bend, 1 gives rounded edges (surface nets). The surface has to stay inside the box."""
    a, b = np.asarray(lo, float), np.asarray(hi, float)
    if not size > 0.0 or not (b > a).all():
        raise ValueError("size > 0 and a box with lo < hi are needed")
    n = np.maximum(np.ceil((b - a) / size - 1e-9).astype(int), 1)
    h = (b - a) / n
    g = [np.linspace(a[d], b[d], n[d] + 1) for d in range(3)]
    S = np.empty(tuple(n + 1))
    flat = S.reshape(-1)
    N = S.size
    for s in range(0, N, chunk):
        i, j, k = np.unravel_index(np.arange(s, min(s + chunk, N)), S.shape)
        flat[s:s + chunk] = phi(np.column_stack([g[0][i], g[1][j], g[2][k]]))
    flat[flat == 0.0] = 1e-300                                                                # a grid point on φ = 0
    if not np.isfinite(S).all():
        raise ValueError("the field is not finite everywhere in the box")
    inside = S < 0.0
    rim = np.zeros(S.shape, bool)
    rim[[0, -1]] = rim[:, [0, -1]] = rim[:, :, [0, -1]] = True
    if (inside & rim).any():
        raise ValueError("the shape reaches the box: make the box larger")
    ids, points, axis_of, start = [], [], [], []
    for d in range(3):
        lo_, hi_ = [slice(None)] * 3, [slice(None)] * 3
        lo_[d], hi_[d] = slice(0, -1), slice(1, None)
        cross = np.argwhere(inside[tuple(lo_)] != inside[tuple(hi_)])
        A = np.column_stack([g[c][cross[:, c]] for c in range(3)])
        B = A + h[d] * np.eye(3)[d]
        up = cross + np.eye(3, dtype=int)[d]
        fa, fb = S[tuple(cross.T)], S[tuple(up.T)]
        points.append(_crossings(phi, A, B, fa, fb, rounds) if len(cross) else np.zeros((0, 3)))
        start.append(cross)
        axis_of.append(np.full(len(cross), d))
        ids.append(fa < 0.0)
    P, C, axis, goes_out = (np.concatenate(v) for v in (points, start, axis_of, ids))
    if not len(P):
        raise ValueError("there is no surface in the box")
    normal = _normals(phi, P, 1e-4 * float(h.min()))
    # the four cells around every crossed edge, against the clock seen along the axis, and the edge in each of them
    turn = np.array([[-1, -1], [0, -1], [0, 0], [-1, 0]])
    cell = np.repeat(C[:, None], 4, axis=1)
    local = np.empty((len(C), 4), int)
    for d in range(3):
        on = axis == d
        u, v = (d + 1) % 3, (d + 2) % 3
        for q, (i, j) in enumerate(turn.tolist()):
            cell[on, q, u] += i
            cell[on, q, v] += j
            corner = ((-i) << u) | ((-j) << v)
            local[on, q] = _EDGE_AT[frozenset((corner, corner | 1 << d))]
    number = np.ravel_multi_index(tuple(cell.reshape(-1, 3).T), tuple(n)).reshape(-1, 4)
    cells, at = np.unique(number, return_inverse=True)
    at = at.reshape(number.shape)
    c3 = np.column_stack(np.unravel_index(cells, tuple(n)))
    table, turned = _pieces_of_cells(np.stack([S[tuple((c3 + o).T)] for o in _CORNERS], axis=1), cells, c3, n)
    first = np.concatenate([[0], np.cumsum(table.max(axis=1) + 1)])
    vertex = first[at] + np.take_along_axis(table[at.ravel()], local.reshape(-1, 1), axis=1).reshape(at.shape)
    V, rank = _least_squares(P, normal, vertex, int(first[-1]), sharp)
    home = np.repeat(np.arange(len(cells)), np.diff(first))
    low = a + c3[home] * h
    V = np.clip(V, low, low + h)
    Q = np.where(goes_out[:, None], vertex, vertex[:, ::-1])
    return DualSurface(V, Q, rank, float(h.max()), {**surface_topology(Q, len(V)), "faces turned": turned})


@cite("wenger_2013", note="an undecided face is decided the other way where the surface would touch itself; "
                          "from memory")
def _pieces_of_cells(value: np.ndarray, cells: np.ndarray, at: np.ndarray, n: np.ndarray, rounds: int = 8
                     ) -> tuple[np.ndarray, int]:
    """(m, 12) piece of surface at every edge of every cell, and the number of faces decided against the saddle.

    ``value`` (m, 8) at the corners, ``cells`` (sorted) with their places ``at`` in a grid of ``n`` cells. Two pieces
    of curve on an undecided face can belong to one piece of surface in both cells: four quadrilaterals would then meet
    in one edge. The face is decided the other way there."""
    signs = ((value < 0.0) * (1 << np.arange(8))).sum(axis=1)
    decide, undecided = np.zeros(len(cells), int), np.zeros((len(cells), 6), bool)
    for f, (p, q, r, s) in enumerate(_FACES):
        w = value[:, [p, q, r, s]]
        i = w < 0.0
        two = (i[:, 0] == i[:, 2]) & (i[:, 1] == i[:, 3]) & (i[:, 0] != i[:, 1])
        below = w[:, 0] + w[:, 2] - w[:, 1] - w[:, 3]
        saddle = (w[:, 0] * w[:, 2] - w[:, 1] * w[:, 3]) / np.where(below == 0.0, 1.0, below)
        decide |= (two & (saddle < 0.0)).astype(int) << f
        undecided[:, f] = two
    edges = np.array([[_EDGE_AT[frozenset((ring[i], ring[(i + 1) % 4]))] for i in range(4)] for ring in _FACES])
    done = np.zeros_like(undecided)
    for _ in range(rounds):
        key, back = np.unique(signs * 64 + decide, return_inverse=True)
        table = np.array([_pieces(int(v) // 64, int(v) % 64) for v in key])[back.ravel()]
        one = undecided & (table[:, edges].min(axis=2) == table[:, edges].max(axis=2))
        turned = 0
        for d in range(3):                                                    # a cell and the next one along the axis
            here = np.flatnonzero(one[:, 2 * d + 1] & (at[:, d] + 1 < n[d]))
            after = at[here] + np.eye(3, dtype=int)[d]
            there = np.searchsorted(cells, np.ravel_multi_index(tuple(after.T), tuple(n)))
            both = one[there, 2 * d] & ~done[here, 2 * d + 1]
            here, there = here[both], there[both]
            decide[here] ^= 1 << (2 * d + 1)
            decide[there] ^= 1 << (2 * d)
            done[here, 2 * d + 1] = done[there, 2 * d] = True
            turned += len(here)
        if not turned:
            break
    return table, int(done.sum()) // 2


def _least_squares(P: np.ndarray, N: np.ndarray, vertex: np.ndarray, n: int, sharp: float
                   ) -> tuple[np.ndarray, np.ndarray]:
    """Points nearest to the planes of their crossings, from the mean of these, and how many directions they fix."""
    where, e = vertex.ravel(), np.repeat(np.arange(len(P)), 4)
    count = np.bincount(where, minlength=n)[:, None]
    mean = np.stack([np.bincount(where, P[e, d], n) for d in range(3)], axis=1) / count
    off = np.einsum("ij,ij->i", N[e], P[e] - mean[where])
    A = np.zeros((n, 3, 3))
    r = np.zeros((n, 3))
    for i in range(3):
        r[:, i] = np.bincount(where, N[e, i] * off, n)
        for j in range(3):
            A[:, i, j] = np.bincount(where, N[e, i] * N[e, j], n)
    w, U = np.linalg.eigh(A / count[:, None])
    big = w > np.maximum(sharp * w[:, -1:], 1e-12)
    big[:, -1] = True
    back = np.where(big, 1.0 / np.where(big, w, 1.0), 0.0)
    x = np.einsum("nij,nj,nkj,nk->ni", U, back, U, r / count)
    return mean + x, big.sum(axis=1)


def evened(s: DualSurface, phi: Field, rounds: int = 10, share: float = 0.5) -> DualSurface:
    """The points moved along the surface towards the mean of their neighbours and put back on φ = 0; points on edges
    and in corners stay."""
    import scipy.sparse as sp
    V, n = s.V.copy(), len(s.V)
    E = np.concatenate([s.Q[:, [i, (i + 1) % 4]] for i in range(4)])
    W = sp.coo_matrix((np.ones(2 * len(E)), (np.append(E[:, 0], E[:, 1]), np.append(E[:, 1], E[:, 0]))), (n, n)).tocsr()
    W.data[:] = 1.0
    W = sp.diags(1.0 / np.asarray(W.sum(axis=1)).ravel()) @ W
    free = s.rank == 1
    step = 1e-4 * s.size
    for _ in range(rounds):
        N = _normals(phi, V, step)
        d = W @ V - V
        d -= np.einsum("ij,ij->i", d, N)[:, None] * N
        V[free] += share * d[free]
        V[free] = _onto(phi, V[free], step, s.size)
    return replace(s, V=V)


def _onto(phi: Field, X: np.ndarray, step: float, most: float, rounds: int = 3) -> np.ndarray:
    """Newton steps along the gradient to φ = 0, each at most ``most`` long."""
    for _ in range(rounds):
        G = np.stack([phi(X + step * e) - phi(X - step * e) for e in np.eye(3)], axis=1) / (2.0 * step)
        d = phi(X) / np.maximum((G * G).sum(axis=1), 1e-12)
        move = d[:, None] * G
        size = np.linalg.norm(move, axis=1, keepdims=True)
        X = X - move * np.minimum(1.0, most / np.maximum(size, 1e-300))
    return np.asarray(X)
