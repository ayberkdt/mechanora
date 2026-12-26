"""Sharp edges and corners for the tetrahedra of :mod:`toporlogy.fem.mesh.stuffing`.

Isosurface stuffing puts every node of the boundary on the surface but cuts edges off: there are element edges whose
ends lie on two different faces of the shape. Here nodes are moved until there are none (after an idea of Doran, Chang
and Bridson, 2013: move boundary nodes to the features, then optimize; the choice of the nodes is my own):

1. The shape tells the normal at every node of the boundary. An element edge whose ends have normals more than
   ``angle`` apart runs across an edge of the shape. For each end there is a place where the two faces meet: the nearest
   point on both tangent planes, repeated on points nearer and nearer to the edge, so that curved faces are met, too.
2. Where three faces meet the nearest node goes to the corner. Then, the shortest way first, one end of every crossing
   element edge goes to the edge of the shape. If all three nodes of a facet come to lie on one edge, its cell has no
   volume any more: it is taken out, and the other cells at the long side of the facet are cut at the middle node.
3. The move is made in a few parts. After each one the nodes around are shifted so that the worst tetrahedron at each
   becomes better; nodes of a face stay on the face.
4. Where a cell would remain worse than ``worst`` the nodes go back. A crossing element edge that is left then is closed
   by drawing one of its ends into a neighbour that is on the edge already, if the cells around allow it.

An edge is found if the lattice sees both faces beside it. Edges closer to each other than about two cells can stay cut
off; the number of crossing element edges that are left is returned.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.references import cite

__all__ = ["cell_shape", "crease_points", "facet_normals", "sharpen"]


def cell_shape(X: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Shape number of the tetrahedra ``T`` (m, 4) on ``X``: 6√2 V / (mean square edge)^{3/2}; 1 for the regular one,
    0 for a flat one, negative when turned over."""
    V = X[T]
    a, b, c = V[..., 1, :] - V[..., 0, :], V[..., 2, :] - V[..., 0, :], V[..., 3, :] - V[..., 0, :]
    vol = np.einsum("...i,...i->...", np.cross(a, b), c)
    e2 = sum((d * d).sum(-1) for d in (a, b, c, b - a, c - b, a - c)) / 6.0
    return np.asarray(np.sqrt(2.0) * vol / np.maximum(e2, 1e-300) ** 1.5)


def _gradient(f: Callable[[np.ndarray], np.ndarray], P: np.ndarray, e: float) -> np.ndarray:
    return _normals(f, P, e)[0]


def _onto(f: Callable[[np.ndarray], np.ndarray], P: np.ndarray, e: float, steps: int = 3
          ) -> tuple[np.ndarray, np.ndarray]:
    """Nearest points of the surface (as far as the gradient tells) and the normals there. With an exact distance one
    step is enough."""
    P = P.copy()
    n, d, on = _gradient(f, P, e), np.asarray(f(P)), np.arange(len(P))
    for k in range(steps):
        P[on] -= d[on, None] * n[on]
        n[on] = _gradient(f, P[on], e)
        if k + 1 < steps:
            d[on] = np.asarray(f(P[on]))
            on = on[np.abs(d[on]) > 1e-3 * e]
            if not len(on):
                break
    return P, n


def crease_points(f: Callable[[np.ndarray], np.ndarray], start: np.ndarray, own: np.ndarray, N: np.ndarray,
                  C: np.ndarray, h: float, angle: float) -> tuple[np.ndarray, np.ndarray]:
    """For every point of ``start`` (n, 3) the nearest point where its faces meet. Face k belongs to the point
    ``own[k]``, has about the normal ``N[k]`` and passes near ``C[k]``. Second result: False where the way is longer
    than ``h`` or ends off the surface."""
    x, nk = start.copy(), N.copy()
    for delta in (0.3, 0.1, 0.03, 0.01, 0.003, 0.0003):
        t = C - x[own]                                                   # into the face, along it
        t -= (t * nk).sum(axis=1)[:, None] * nk
        t /= np.maximum(np.linalg.norm(t, axis=1), 1e-12 * h)[:, None]
        q, n = _onto(f, x[own] + delta * h * t, 1e-3 * delta * h)
        good = (n * nk).sum(axis=1) > np.cos(np.radians(0.6 * angle))
        nk = np.where(good[:, None], n, nk)
        q = np.where(good[:, None], q, C)
        A, b = np.zeros((len(start), 3, 3)), np.zeros((len(start), 3))
        np.add.at(A, own, nk[:, :, None] * nk[:, None, :])
        np.add.at(b, own, nk * (nk * (q - x[own])).sum(axis=1)[:, None])
        w, V = np.linalg.eigh(A)
        inv = np.where(w > 0.03 * w[:, -1:], 1.0 / np.maximum(w, 1e-300), 0.0)     # along the edge: stay
        x = x + np.einsum("nij,nj,nkj,nk->ni", V, inv, V, b)
    lost = np.zeros(len(start), bool)                                      # a face that was not met in the end
    lost[own[~good | (np.abs((nk * (q - x[own])).sum(axis=1)) > 1e-4 * h)]] = True
    ok = ~lost & (np.linalg.norm(x - start, axis=1) < h) & (np.abs(np.asarray(f(x))) < 1e-4 * h)
    return np.where(ok[:, None], x, start), ok


@cite("doran_2013", note="snapping of boundary nodes to edges, then optimization; own choice of the nodes")
def sharpen(f: Callable[[np.ndarray], np.ndarray], mesh: Mesh, h: float, angle: float = 40.0, worst: float = 0.12
            ) -> tuple[Mesh, dict[str, Any]]:
    """The ``T4`` mesh with boundary nodes on the edges and corners of {f < 0} (module notes); ``h`` is the size of the
    cells. Returns the mesh and ``{"edge nodes", "corners", "left", "worst shape"}``: nodes on edges and at corners,
    crossing element edges that are left, smallest shape number."""
    cos = float(np.cos(np.radians(angle)))
    tri = mesh.facet_nodes(mesh.boundary_facets())
    now = _Body(mesh.points.copy(), mesh.cells, mesh.cell_tags.copy(), tri, np.zeros(mesh.n_nodes, bool),
                np.zeros(mesh.n_nodes, bool))
    now.look(f, h, cos)
    banned = np.zeros(mesh.n_nodes, bool)                                # nodes that went back
    for turn in range(6):
        if not len(now.cross):
            break
        if turn % 2 == 0:                                                 # the cells around may allow it now
            banned[:] = False
        least = min(worst, float(cell_shape(now.X, now.T).min()))
        for flat in (True, False):                                        # with cells taken out; if that fails, without
            new = _pass(f, now, banned, h, angle, cos, worst, flat)
            if new is None or cell_shape(new.X, new.T).min() >= 0.999 * least:
                break
            new = None
        if new is None:
            break
        new.look(f, h, cos)
        now = new
    drawn = _drawn_in(now, worst)
    drawn.look(f, h, cos)
    B = np.unique(drawn.tri)
    size = _normals(f, drawn.X[B], 1e-5 * h)[1]
    info = {"edge nodes": int((size < 0.95).sum()), "corners": int(drawn.corner[B].sum()), "left": len(drawn.cross),
            "worst shape": float(cell_shape(drawn.X, drawn.T).min())}
    used = np.unique(drawn.T)
    new_number = np.full(len(drawn.X), -1, np.int64)
    new_number[used] = np.arange(len(used))
    return Mesh(drawn.X[used], new_number[drawn.T], "T4", cell_tags=drawn.tags, regions=dict(mesh.regions)), info


@dataclass
class _Body:
    """Nodes, cells, tags, free facets, nodes that were moved to an edge, those of them at a corner; and what the shape
    says about them: normals, nodes between two faces, crossing element edges."""

    X: np.ndarray
    T: np.ndarray
    tags: np.ndarray
    tri: np.ndarray
    held: np.ndarray
    corner: np.ndarray
    N: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    between: np.ndarray = field(default_factory=lambda: np.zeros(0, bool))
    cross: np.ndarray = field(default_factory=lambda: np.zeros((0, 2), np.int64))

    def look(self, f: Callable[[np.ndarray], np.ndarray], h: float, cos: float) -> None:
        B = np.unique(self.tri)
        self.N, self.between = np.zeros((len(self.X), 3)), self.held.copy()
        self.N[B], size = _normals(f, self.X[B], 1e-5 * h)
        self.between[B] |= size < 0.95                                    # on two faces already: a mean of normals
        t = self.tri
        E = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
        E = E[~self.between[E].any(axis=1)]
        self.cross = E[(self.N[E[:, 0]] * self.N[E[:, 1]]).sum(axis=1) < cos]


def _pass(f: Callable[[np.ndarray], np.ndarray], old: _Body, banned: np.ndarray, h: float, angle: float, cos: float,
          worst: float, flat: bool) -> _Body | None:
    """Choose nodes, move them, take out flat cells, give back what did not work. None when nothing can be moved."""
    X, T, tags, tri, between = old.X.copy(), old.T, old.tags, old.tri, old.between
    corners = _corners(f, X, old.N, tri, between | banned, h, angle, cos)
    goal = dict(corners)
    _edges(f, X, old.N, tri, old.cross, goal, banned, h, angle, cos)
    if not goal:
        return None
    nodes = np.array(sorted(goal), np.int64)
    begin, aim = X[nodes].copy(), np.array([goal[k] for k in nodes.tolist()])
    way = np.linalg.norm(aim - begin, axis=1)
    way[np.isin(nodes, list(corners))] *= 0.5                               # corners are worth more
    fixed = between.copy()
    fixed[nodes] = True
    B = np.unique(tri)
    locked = np.zeros(len(X), bool)
    if flat:
        final = X.copy()
        final[nodes] = aim
        lines = _flat_facets(final, tri[fixed[tri].all(axis=1)])
        rest = np.ones(len(T), bool)
        for m, a, b in lines:
            rest &= ~(np.isin(T, (m, a, b)).sum(axis=1) == 3)
        X = _pull(f, X, T[rest], nodes, aim, B, between, h)
        for m, a, b in lines:
            T, tags, done = _take_out(X, T, tags, m, a, b, worst)
            if done:
                locked[[m, a, b]] = True
        if locked.any():
            tri = _free_facets(T)
    else:
        X = _pull(f, X, T, nodes, aim, B, between, h)
    kept = np.ones(len(nodes), bool)
    can = ~locked[nodes]
    for _ in range(40):                                                 # give back what did not work, longest way first
        q = cell_shape(X, T)
        bad = T[q < worst]
        at = np.minimum(np.searchsorted(nodes, bad), len(nodes) - 1)
        w = np.where((nodes[at] == bad) & kept[at] & can[at], way[at], -1.0)
        lose = np.unique(at[np.arange(len(bad)), w.argmax(axis=1)][w.max(axis=1, initial=-1.0) >= 0.0])
        if not len(lose):
            break
        kept[lose] = False
        X[nodes[lose]] = begin[lose]
        fixed = between.copy()
        fixed[nodes[kept]] = True
        X = _relax(f, X, T, np.setdiff1d(np.unique(T[np.isin(T, bad).any(axis=1)]), np.flatnonzero(fixed)), B, h, 3)
    held, corner = old.held.copy(), old.corner.copy()
    held[nodes[kept]] = True
    corner[nodes[kept & np.isin(nodes, list(corners))]] = True
    banned[nodes[~kept]] = True
    return _Body(X, T, tags, tri, held, corner)


def _faces_of(C: np.ndarray) -> np.ndarray:
    return np.sort(np.concatenate([C[:, [1, 2, 3]], C[:, [0, 2, 3]], C[:, [0, 1, 3]], C[:, [0, 1, 2]]]), axis=1)


def _outside(C: np.ndarray) -> set[tuple[int, ...]] | None:
    """Faces with one of the cells; None when a face has more than two."""
    F, count = np.unique(_faces_of(C), axis=0, return_counts=True)
    return None if count.max(initial=0) > 2 else {tuple(r) for r in F[count == 1].tolist()}


def _free_facets(T: np.ndarray) -> np.ndarray:
    F = np.concatenate([T[:, [1, 2, 3]], T[:, [0, 3, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 1]]])
    _, first, count = np.unique(np.sort(F, axis=1), axis=0, return_index=True, return_counts=True)
    return np.asarray(F[first[count == 1]])


def _flat_facets(X: np.ndarray, tri: np.ndarray) -> list[tuple[int, int, int]]:
    """Facets whose nodes lie on one line at the positions ``X``: (node between, end, end)."""
    if not len(tri):
        return []
    V = X[tri]
    L = np.linalg.norm(V[:, [2, 0, 1]] - V[:, [1, 2, 0]], axis=2)                       # opposite to node 0, 1, 2
    area = np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1)
    on = np.flatnonzero((area < 0.05 * L.max(axis=1) ** 2) & (L.min(axis=1) > 0.15 * L.max(axis=1)))
    k = L[on].argmax(axis=1)
    return [(int(tri[i, j]), int(tri[i, (j + 1) % 3]), int(tri[i, (j + 2) % 3])) for i, j in zip(on, k, strict=True)]


def _take_out(X: np.ndarray, T: np.ndarray, tags: np.ndarray, m: int, a: int, b: int, worst: float
              ) -> tuple[np.ndarray, np.ndarray, bool]:
    """The cell at the free facet m a b with m between a and b goes, the other cells at the edge a – b are cut at m.
    Done only if the new cells are good and the faces around stay the same."""
    at = np.flatnonzero(np.any(a == T, axis=1) & np.any(b == T, axis=1))
    C = T[at]
    flat = np.any(m == C, axis=1)
    if flat.sum() != 1:
        return T, tags, False
    rest = C[~flat]
    new = np.vstack([np.where(rest == b, m, rest), np.where(rest == a, m, rest)])
    if cell_shape(X, new).min(initial=1.0) < worst:
        return T, tags, False
    before, after = _outside(C), _outside(new)
    if before is None or after is None:
        return T, tags, False
    want = set()
    for face in before:
        if a in face and b in face:
            if m not in face:
                want |= {tuple(sorted(m if k == end else k for k in face)) for end in (a, b)}
        else:
            want.add(face)
    if after != want:
        return T, tags, False
    keep = np.ones(len(T), bool)
    keep[at] = False
    t = tags[at[~flat]]
    return np.vstack([T[keep], new]), np.concatenate([tags[keep], t, t]), True


def facet_normals(f: Callable[[np.ndarray], np.ndarray], X: np.ndarray, tri: np.ndarray, h: float) -> np.ndarray:
    """Normal of the face of {f < 0} next to the centre of each facet ``tri`` (m, 3). The centre is moved a little:
    half-way between two faces the gradient would be the mean of both."""
    return _onto(f, X[tri].mean(axis=1) + h * np.array([0.0127, 0.0071, 0.0093]), 1e-5 * h, 1)[1]


def _drawn_in(old: _Body, worst: float) -> _Body:
    """Close crossing element edges: one end is drawn into a neighbour on the edge of the shape. The cells between the
    two vanish; the others must keep a shape number above ``worst``, and the faces around stay the same."""
    X, T, tags, tri = old.X, old.T, old.tags, old.tri
    for i, j in old.cross.tolist():
        best: tuple[float, int, int] = (worst, -1, -1)
        for v in (i, j):
            ring = np.unique(tri[np.any(tri == v, axis=1)])
            for n in ring[old.between[ring]].tolist():
                C = T[np.any(v == T, axis=1) | np.any(n == T, axis=1)]
                stay = ~(np.any(v == C, axis=1) & np.any(n == C, axis=1))
                new = np.where(C[stay] == v, n, C[stay])
                q = float(cell_shape(X, new).min(initial=1.0))
                if q <= best[0]:
                    continue
                before, after = _outside(C), _outside(new)
                if before is None or after is None:
                    continue
                want = {tuple(sorted(n if k == v else k for k in face)) for face in before
                        if not (v in face and n in face)}
                if after == want:
                    best = (q, v, n)
        if best[1] < 0:
            continue
        _, v, n = best
        gone = np.any(v == T, axis=1) & np.any(n == T, axis=1)
        T, tags = np.where(v == T, n, T)[~gone], tags[~gone]
        tri = _free_facets(T)
    return _Body(X, T, tags, tri, old.held, old.corner)


def _normals(f: Callable[[np.ndarray], np.ndarray], P: np.ndarray, e: float) -> tuple[np.ndarray, np.ndarray]:
    """Unit gradient and its size before that."""
    around = P[None] + e * np.concatenate([np.eye(3), -np.eye(3)])[:, None]
    v = np.asarray(f(around.reshape(-1, 3))).reshape(6, len(P))
    g = ((v[:3] - v[3:]) / (2.0 * e)).T
    size = np.linalg.norm(g, axis=1)
    return g / np.maximum(size, 1e-12)[:, None], size


def _corners(f: Callable[[np.ndarray], np.ndarray], X: np.ndarray, N: np.ndarray, tri: np.ndarray, on_edge: np.ndarray,
             h: float, angle: float, cos: float) -> dict[int, np.ndarray]:
    """Nodes for the corners: three faces within one facet or around one node; each corner takes its nearest node."""
    at = np.argsort(tri.ravel(), kind="stable")
    key = tri.ravel()[at]
    start: list[int] = []
    own: list[int] = []
    normal: list[np.ndarray] = []
    centre: list[np.ndarray] = []
    for v in np.unique(tri[~on_edge[tri].any(axis=1)]).tolist():
        i, j = np.searchsorted(key, v), np.searchsorted(key, v, side="right")
        ring = np.unique(tri[at[i:j] // 3])
        ring = ring[~on_edge[ring]]
        n = N[ring]
        if (n @ N[v]).min() > cos:
            continue
        kept: list[int] = [v]
        for k in ring.tolist():
            if all(N[k] @ N[m] < cos for m in kept):
                kept.append(k)
        if len(kept) >= 3:
            own += [len(start)] * len(kept)
            start.append(v)
            normal += [N[k] for k in kept]
            centre += [X[k] for k in kept]
    if not start:
        return {}
    v = np.array(start)
    P, ok = crease_points(f, X[v], np.array(own), np.array(normal), np.array(centre), h, angle)
    out: dict[int, np.ndarray] = {}
    order = np.argsort(np.linalg.norm(P - X[v], axis=1), kind="stable")
    for i in order[ok[order]].tolist():
        if all(np.linalg.norm(P[i] - q) > 0.2 * h for q in out.values()):
            out[int(v[i])] = P[i]
    return out


def _edges(f: Callable[[np.ndarray], np.ndarray], X: np.ndarray, N: np.ndarray, tri: np.ndarray, cross: np.ndarray,
           goal: dict[int, np.ndarray], banned: np.ndarray, h: float, angle: float, cos: float) -> None:
    """For every crossing element edge one end that goes to the edge of the shape, shortest ways first."""
    pair = np.concatenate([cross, cross[:, ::-1]])                                  # (node that moves, other end)
    v, w = pair.T
    own = np.repeat(np.arange(len(pair)), 2)
    P, ok = crease_points(f, X[v], own, N[pair].reshape(-1, 3), X[pair].reshape(-1, 3), h, angle)
    way = np.where(ok & ~banned[v], np.linalg.norm(P - X[v], axis=1), np.inf)
    ring: dict[int, list[int]] = {}
    for t, row in enumerate(tri.tolist()):
        for k in row:
            ring.setdefault(k, []).append(t)
    faces: dict[int, tuple[np.ndarray, np.ndarray]] = {}                            # moved node → its two normals

    def settled(a: int, b: int) -> bool:
        """The ends lie on one face, or one of them lies on both faces."""
        for p, q in ((a, b), (b, a)):
            if p in faces:
                if any(n @ N[q] > cos for n in faces[p]) and (q not in faces):
                    return True
                if q in faces and any(n @ m > cos for n in faces[p] for m in faces[q]):
                    return True
            elif p in goal:                                                          # a corner has all faces around it
                return True
        return False

    def flat(node: int, normal: np.ndarray) -> bool:
        """A facet would have all three nodes on this one edge."""
        for t in ring[node]:
            rest = [int(k) for k in tri[t] if k != node]
            if all(k in faces and any(n @ normal > cos for n in faces[k]) and any(n @ N[node] > cos for n in faces[k])
                   for k in rest):
                area = np.linalg.norm(np.cross(goal[rest[0]] - here, goal[rest[1]] - here))
                if area < 0.15 * h * h:
                    return True
        return False
    for last in (False, True):                                                # flat facets only if nothing else is left
        for i in np.argsort(way, kind="stable").tolist():
            if not np.isfinite(way[i]):
                break
            a, b = int(v[i]), int(w[i])
            if a in goal or settled(a, b):
                continue
            here = P[i]
            if not last and flat(a, N[b]):
                continue
            goal[a] = here
            faces[a] = (N[a], N[b])


def _pull(f: Callable[[np.ndarray], np.ndarray], X: np.ndarray, T: np.ndarray, nodes: np.ndarray, goal: np.ndarray,
          boundary: np.ndarray, fixed: np.ndarray, h: float, parts: int = 4) -> np.ndarray:
    ring = np.unique(T[np.isin(T, nodes).any(axis=1)])
    ring = np.unique(T[np.isin(T, ring).any(axis=1)])
    free = np.setdiff1d(ring, np.union1d(nodes, np.flatnonzero(fixed)))
    begin = X[nodes].copy()
    for k in range(1, parts + 1):
        X[nodes] = begin + k / parts * (goal - begin)
        X = _relax(f, X, T, free, boundary, h, 2 if k < parts else 6)
    return X


def _colours(T: np.ndarray, free: np.ndarray, n: int) -> list[np.ndarray]:
    """The free nodes in groups without neighbours in one group."""
    is_free = np.zeros(n, bool)
    is_free[free] = True
    P = np.concatenate([T[:, [i, j]] for i in range(4) for j in range(4) if i != j])
    P = np.unique(P[is_free[P].all(axis=1)], axis=0)
    start = np.searchsorted(P[:, 0], free)
    stop = np.searchsorted(P[:, 0], free, side="right")
    colour = np.full(n, -1)
    for v, i, j in zip(free.tolist(), start.tolist(), stop.tolist(), strict=True):
        used = set(colour[P[i:j, 1]].tolist())
        c = 0
        while c in used:
            c += 1
        colour[v] = c
    return [np.flatnonzero(colour == c) for c in range(int(colour.max(initial=-1)) + 1)]


_DIRECTIONS = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)


def _relax(f: Callable[[np.ndarray], np.ndarray], X: np.ndarray, T: np.ndarray, free: np.ndarray,
           boundary: np.ndarray, h: float, sweeps: int) -> np.ndarray:
    """Shift the free nodes, one colour after the other, to the best of some places near by: best is the place where the
    worst tetrahedron around the node has the largest shape number. Nodes of the boundary stay on the surface."""
    if not len(free):
        return X
    X = X.copy()
    groups = _colours(T, free, len(X))
    corner = np.argsort(T.ravel(), kind="stable")
    key = T.ravel()[corner]
    is_boundary = np.zeros(len(X), bool)
    is_boundary[boundary] = True
    for sweep in range(sweeps):
        step = h * (0.12 if sweep % 2 == 0 else 0.04)
        for g in groups:
            i, j = np.searchsorted(key, g), np.searchsorted(key, g, side="right")
            n = j - i
            at = corner[np.repeat(i, n) + np.arange(int(n.sum())) - np.repeat(np.cumsum(n) - n, n)]
            cells, place, own = at // 4, at % 4, np.repeat(np.arange(len(g)), n)
            first = np.cumsum(n) - n
            q = cell_shape(X, T[cells])
            least = np.minimum.reduceat(q, first)
            # towards the middle of the neighbours, away from the worst cell's opposite face, and along the axes
            centre = np.add.reduceat(X[T[cells]].sum(axis=1) - X[g[own]], first) / (3.0 * n)[:, None]
            weakest = np.lexsort((q, own))[first]
            c, p = cells[weakest], place[weakest]
            others = np.stack([T[c, (p + s) % 4] for s in (1, 2, 3)], axis=1)
            normal = np.cross(X[others[:, 1]] - X[others[:, 0]], X[others[:, 2]] - X[others[:, 0]])
            grow = X[g] - X[others[:, 0]]
            side = np.where(np.einsum("ni,ni->n", normal, grow) * np.sign(q[weakest]) < 0.0, -1.0, 1.0)
            normal *= (side / np.maximum(np.linalg.norm(normal, axis=1), 1e-300))[:, None]
            trial = [X[g] + s * (centre - X[g]) for s in (0.3, 0.7)] + [X[g] + s * step * normal for s in (1.0, 3.0)]
            trial += [X[g] + step * d for d in _DIRECTIONS]
            P = np.stack(trial)                                                         # (places, nodes, 3)
            b, off = is_boundary[g], np.zeros(P.shape[:2], bool)
            if b.any():                                                                 # on the surface, on its face
                m = int(b.sum())
                Q, n_there = _onto(f, P[:, b].reshape(-1, 3), 1e-5 * h, 2)
                n_here = _gradient(f, X[g[b]], 1e-5 * h)
                P[:, b] = Q.reshape(len(trial), m, 3)
                off[:, b] = (np.abs(np.asarray(f(Q))) > 1e-7 * h).reshape(len(trial), m) | (
                    np.einsum("kni,ni->kn", n_there.reshape(len(trial), m, 3), n_here) < 0.7)
            V = np.broadcast_to(X[T[cells]], (len(trial), len(cells), 4, 3)).copy()
            V[:, np.arange(len(cells)), place] = P[:, own]
            score = np.minimum.reduceat(cell_shape(V.reshape(-1, 3), np.arange(V.size // 3).reshape(-1, 4)).reshape(
                len(trial), -1), first, axis=1)
            score[off] = -np.inf
            best = score.argmax(axis=0)
            better = score[best, np.arange(len(g))] > least + 1e-9
            X[g[better]] = P[best, np.arange(len(g))][better]
    return X
