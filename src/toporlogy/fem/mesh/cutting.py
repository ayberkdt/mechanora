"""A part cut out of a mesh along a surface: what a design by densities gives back as a real shape.

A field with a value at every vertex of a mesh of triangles or tetrahedra says where material is (values above zero).
:func:`cut_mesh` keeps the cells inside, cuts those that the surface crosses, and returns a mesh whose boundary is the
surface: every new node lies on it, every other face of the boundary is one of the old mesh and keeps its name, so
supports and loads are found again.

**How.** Where the surface leaves an edge close to one of its ends, that vertex moves onto the surface, if it may: a
vertex on the outside of the part only moves within the faces it belongs to. Otherwise the surface is taken through
the vertex. So no cell is cut into a sliver. Every crossed cell is then filled by one of the few ways in which a plane
cuts a triangle or a tetrahedron. Quadrilaterals between two tetrahedra get the diagonal through their node with the
lowest number, from both sides the same one; a prism can always be filled with tetrahedra that way (Dompierre and
others, 1999). Vertices inside move to better places at the end.

**Pieces.** Two pieces that only touch in a point (in space also along an edge) are not joined: :func:`joined_cells`
counts through common faces, other than :meth:`~toporlogy.fem.mesh.Mesh.components`. Loose pieces are dropped and
their share is told, or the call is refused.

**Smooth faces.** With ``field``, a function of the place, the nodes on the surface are put exactly on it, and
quadratic cells (T6, T10) get curved faces.

:func:`simplices` turns quadrilaterals and hexahedra into triangles and tetrahedra first.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.planar import MeshingError, _folded, quadratic
from toporlogy.references import cite

__all__ = ["CutPart", "cut_mesh", "joined_cells", "simplex_shape", "simplices"]


def simplex_shape(X: np.ndarray, T: np.ndarray) -> np.ndarray:
    """Shape number of triangles (m, 3) or tetrahedra (m, 4): 1 for the regular one, 0 for a flat one, negative when
    turned over."""
    V = X[T]
    d = V[..., 1:, :] - V[..., :1, :]
    det = np.linalg.det(d)
    k = T.shape[1]
    e2 = sum(((V[..., i, :] - V[..., j, :]) ** 2).sum(-1) for i in range(k) for j in range(i))
    if k == 3:
        return np.asarray(2.0 * np.sqrt(3.0) * det / np.maximum(e2, 1e-300))
    return np.asarray(np.sqrt(2.0) * det / np.maximum(e2 / 6.0, 1e-300) ** 1.5)


# ------------------------------------------------------------------------------------------------ cells of one kind
def _with_sets(mesh: Mesh, out: Mesh) -> Mesh:
    """The named faces of ``mesh`` on ``out``, whose faces have the same vertices or some of them."""
    b = out.boundary_facets()
    nv = out.dim
    mine = np.sort(out.facet_nodes(b)[:, :nv], axis=1)
    per: dict[tuple[int, ...], int] = {tuple(k): i for i, k in enumerate(mine.tolist())}
    from itertools import combinations

    from toporlogy.fem.mesh.reference import get
    verts = get(mesh.ref.facet_element).n_vertices if mesh.dim > 1 else 1
    for name, f in mesh.facet_sets.items():
        rows = mesh.facet_nodes(f)[:, :verts].tolist()
        hit = [per[t] for row in rows for t in combinations(sorted(row), nv) if t in per]
        out.facet_sets[name] = b[np.unique(np.array(hit, np.int64))]
    for name, v in mesh.node_sets.items():
        g = out.facet_sets.get(name)
        out.node_sets[name] = np.unique(out.facet_nodes(g)) if g is not None and len(g) else np.intersect1d(
            v, out.used_nodes())
    return out


def simplices(mesh: Mesh) -> tuple[Mesh, np.ndarray]:
    """The part in triangles (T3) or tetrahedra (T4) on its vertices, and the old cell of every new one. A quadrilateral
    is cut along its shorter diagonal, a hexahedron from its middle into twelve tetrahedra."""
    ref = mesh.ref
    C = mesh.cells[:, :ref.n_vertices]
    own = np.arange(mesh.n_cells)
    if ref.cell in ("tri", "tet"):
        out = Mesh(mesh.points, C, "T3" if mesh.dim == 2 else "T4", cell_tags=mesh.cell_tags.copy(),
                   regions=dict(mesh.regions))
        return _with_sets(mesh, out), own
    if mesh.dim == 2:
        P = mesh.points[C]
        first = np.linalg.norm(P[:, 2] - P[:, 0], axis=1) <= np.linalg.norm(P[:, 3] - P[:, 1], axis=1)
        T = np.where(first[:, None, None], C[:, [[0, 1, 2], [0, 2, 3]]], C[:, [[0, 1, 3], [1, 2, 3]]]).reshape(-1, 3)
        own = np.repeat(own, 2)
        out = Mesh(mesh.points, T, "T3", cell_tags=mesh.cell_tags[own], regions=dict(mesh.regions))
        return _with_sets(mesh, out), own
    if ref.cell != "hex":
        raise ValueError(f"simplices: cells {mesh.element} are not supported")
    n = mesh.n_nodes
    X = np.vstack([mesh.points, mesh.points[C].mean(axis=1)])
    parts = []
    for f in ref.facets:
        q = C[:, list(f)[:4]]
        low = np.argmin(q, axis=1)
        a, b, c, d = (np.take_along_axis(q, ((low + k) % 4)[:, None], axis=1)[:, 0] for k in range(4))
        parts += [np.stack([a, b, c, n + own], axis=1), np.stack([a, c, d, n + own], axis=1)]
    T = np.concatenate(parts)
    back = simplex_shape(X, T) < 0.0
    T[back] = T[back][:, [1, 0, 2, 3]]
    own = np.tile(own, len(parts))
    out = Mesh(X, T, "T4", cell_tags=mesh.cell_tags[own], regions=dict(mesh.regions))
    return _with_sets(mesh, out), own


# ------------------------------------------------------------------------------------------------ pieces
def joined_cells(mesh: Mesh) -> tuple[int, np.ndarray]:
    """(number of pieces, piece of every cell); only a common face joins two cells, not a common point."""
    cf, keys = mesh._all_facets()
    _, back = np.unique(keys, axis=0, return_inverse=True)
    A = sp.csr_matrix((np.ones(len(cf)), (cf[:, 0], back.ravel())), shape=(mesh.n_cells, int(back.max()) + 1))
    n, lab = connected_components(A @ A.T, directed=False)
    return int(n), lab


@dataclass(frozen=True, eq=False)
class CutPart:
    """``mesh``: the part, boundary faces on the surface in the set ``name`` of the call. ``parent``: old cell of every
    cell. ``measure``: area or volume of the part, ``dropped`` that of the loose pieces that were left out, with their
    number ``pieces_dropped``. ``on_surface``: numbers of the nodes on the surface (vertices)."""

    mesh: Mesh
    parent: np.ndarray
    measure: float
    dropped: float
    pieces_dropped: int
    on_surface: np.ndarray


# ------------------------------------------------------------------------------------------------ the cut
_EDGES = {2: ((0, 1), (0, 2), (1, 2)), 3: ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))}
_PRISM = np.array([[0, 1, 2, 3, 4, 5], [1, 2, 0, 4, 5, 3], [2, 0, 1, 5, 3, 4],
                   [3, 5, 4, 0, 2, 1], [4, 3, 5, 1, 0, 2], [5, 4, 3, 2, 1, 0]])


def _boundary_normals(mesh: Mesh) -> tuple[np.ndarray, np.ndarray]:
    """(nodes, normals) of all pairs of a boundary face and one of its vertices."""
    f = mesh.facet_nodes(mesh.boundary_facets())[:, :mesh.dim]
    P = mesh.points[f]
    if mesh.dim == 2:
        t = P[:, 1] - P[:, 0]
        n = np.stack([t[:, 1], -t[:, 0]], axis=1)
    else:
        n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    n = n / np.linalg.norm(n, axis=1)[:, None]
    return f.ravel(), np.repeat(n, mesh.dim, axis=0)


def _snapped(X: np.ndarray, T: np.ndarray, v: np.ndarray, forced: np.ndarray, snap: float, nodes: np.ndarray,
             normals: np.ndarray, root: Callable[..., np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Points and values after the vertices near the surface were put on it; and which ones lie on it for sure."""
    X, v = X.copy(), v.copy()
    on = np.zeros(len(X), bool)
    k = T.shape[1]
    E = np.unique(np.sort(np.concatenate([T[:, [i, j]] for i in range(k) for j in range(i)]), axis=1), axis=0)
    E = E[v[E[:, 0]] * v[E[:, 1]] < 0.0]
    if not len(E):
        return X, v, on
    t = root(E[:, 0], E[:, 1], X, v)
    P = X[E[:, 0]] + t[:, None] * (X[E[:, 1]] - X[E[:, 0]])
    near = np.where(t < 0.5, t, 1.0 - t)
    who = np.where(t < 0.5, E[:, 0], E[:, 1])
    close = near < snap
    if not close.any():
        return X, v, on
    who, P, far = who[close], P[close], np.linalg.norm(P[close] - X[who[close]], axis=1)
    # a vertex of the outside moves within all the faces that it belongs to
    d = (P - X[who]) / np.maximum(far, 1e-300)[:, None]
    order = np.argsort(nodes, kind="stable")
    i, j = np.searchsorted(nodes[order], who), np.searchsorted(nodes[order], who, side="right")
    n = j - i
    rows = np.repeat(np.arange(len(who)), n)
    at = order[np.repeat(i, n) + np.arange(int(n.sum())) - np.repeat(np.cumsum(n) - n, n)]
    leaves = np.zeros(len(who), bool)
    np.logical_or.at(leaves, rows, np.abs((d[rows] * normals[at]).sum(axis=1)) > 1e-6)
    leaves |= forced[who]
    best = np.lexsort((far, leaves, who))
    w = who[best]
    first = best[np.r_[True, w[1:] != w[:-1]]]
    moves = first[~leaves[first]]
    size0, old, given = np.abs(simplex_shape(X, T)), X.copy(), v.copy()
    v[who[first]] = 0.0
    X[who[moves]] = P[moves]
    on[who[moves]] = True
    part = np.zeros(len(X))
    part[who[moves]] = near[close][moves]
    for _ in range(20):                       # a cell became much flatter: the vertex of it that moved most goes back
        bad = np.flatnonzero(simplex_shape(X, T) < 0.15 * size0)
        moved = np.where(on[T[bad]], part[T[bad]], -1.0)
        bad, moved = bad[moved.max(axis=1) >= 0.0], moved[moved.max(axis=1) >= 0.0]
        if not len(bad):
            break
        back = np.unique(T[bad, moved.argmax(axis=1)])
        X[back], on[back] = old[back], False
        far_off = back[part[back] > 0.1]                         # the surface passes it by; nearer ones it goes through
        v[far_off] = given[far_off]
    return X, v, on


def _tets_of_prisms(p: np.ndarray) -> np.ndarray:
    """(n, 3, 4): tetrahedra of the prisms (n, 6), each square cut by the diagonal through its lowest number."""
    q = np.take_along_axis(p, _PRISM[np.argmin(p, axis=1)], axis=1)
    one = np.minimum(q[:, 1], q[:, 5]) < np.minimum(q[:, 2], q[:, 4])
    a = q[:, [[0, 1, 2, 5], [0, 1, 5, 4], [0, 4, 5, 3]]]
    b = q[:, [[0, 1, 2, 4], [0, 4, 2, 5], [0, 4, 5, 3]]]
    return np.where(one[:, None, None], a, b)


def _filled(T: np.ndarray, s: np.ndarray, node_on: Callable[[np.ndarray, np.ndarray], np.ndarray]
            ) -> tuple[np.ndarray, np.ndarray]:
    """Cells inside of the crossed cells ``T`` (signs ``s`` of their vertices) and the numbers of these. ``node_on``:
    number of the new node of an edge."""
    d = T.shape[1] - 1
    order = np.argsort(-s, axis=1, kind="stable")                                          # above, on, below
    V, z = np.take_along_axis(T, order, axis=1), np.take_along_axis(s, order, axis=1)
    up, lo = (z > 0).sum(axis=1), (z < 0).sum(axis=1)
    cells, own = [], []

    def add(rows: np.ndarray, new: np.ndarray) -> None:
        cells.append(new.reshape(-1, d + 1))
        own.append(np.repeat(rows, len(new.reshape(-1, d + 1)) // max(len(rows), 1)))
    for u in range(1, d + 1):
        for w in range(1, d + 2 - u):
            rows = np.flatnonzero((up == u) & (lo == w))
            if not len(rows):
                continue
            Q, m = V[rows], d + 1 - u - w                                               # m vertices on the surface
            above, on, below = Q[:, :u], Q[:, u:u + m], Q[:, u + m:]
            cut = np.stack([np.stack([node_on(above[:, i], below[:, j]) for j in range(w)], axis=1)
                            for i in range(u)], axis=1)                                             # (rows, u, w)
            if u == 1:
                add(rows, np.concatenate([above, on, cut[:, 0]], axis=1)[:, None])
            elif d == 2:                                                     # two above, one below: a quadrilateral
                a, b, p, q = above[:, 0], above[:, 1], cut[:, 0, 0], cut[:, 1, 0]
                low = a < b
                add(rows, np.stack([np.stack([a, b, np.where(low, q, p)], axis=1),
                                    np.stack([np.where(low, a, b), q, p], axis=1)], axis=1))
            elif m == 1:                                                  # two above, one on, one below: a pyramid
                a, b, p, q, c = above[:, 0], above[:, 1], cut[:, 0, 0], cut[:, 1, 0], on[:, 0]
                low = a < b
                add(rows, np.stack([np.stack([a, b, np.where(low, q, p), c], axis=1),
                                    np.stack([np.where(low, a, b), q, p, c], axis=1)], axis=1))
            elif u == 2:
                add(rows, _tets_of_prisms(np.stack([above[:, 0], cut[:, 0, 0], cut[:, 0, 1], above[:, 1],
                                                    cut[:, 1, 0], cut[:, 1, 1]], axis=1)))
            else:
                add(rows, _tets_of_prisms(np.concatenate([above, cut[:, :, 0]], axis=1)))
    if not cells:
        return np.zeros((0, d + 1), np.int64), np.zeros(0, np.int64)
    return np.concatenate(cells), np.concatenate(own)


def _better_places(X: np.ndarray, T: np.ndarray, free: np.ndarray, sweeps: int) -> np.ndarray:
    """Free vertices move towards the middle of the cells around them where that helps the worst one of these."""
    if not len(free) or sweeps < 1:
        return X
    X, n, k = X.copy(), len(X), T.shape[1]
    is_free = np.zeros(n, bool)
    is_free[free] = True
    P = np.concatenate([T[:, [i, j]] for i in range(k) for j in range(k) if i != j])
    P = np.unique(P[is_free[P].all(axis=1)], axis=0)
    start, stop = np.searchsorted(P[:, 0], free), np.searchsorted(P[:, 0], free, side="right")
    colour = np.full(n, -1)
    for v, i, j in zip(free.tolist(), start.tolist(), stop.tolist(), strict=True):
        used = set(colour[P[i:j, 1]].tolist())
        c = 0
        while c in used:
            c += 1
        colour[v] = c
    corner = np.argsort(T.ravel(), kind="stable")
    key = T.ravel()[corner]
    for _ in range(sweeps):
        for c in range(int(colour.max()) + 1):
            g = np.flatnonzero(colour == c)
            i, j = np.searchsorted(key, g), np.searchsorted(key, g, side="right")
            m = j - i
            first = np.cumsum(m) - m
            at = corner[np.repeat(i, m) + np.arange(int(m.sum())) - np.repeat(first, m)]
            cells, own = at // k, np.repeat(np.arange(len(g)), m)
            size = np.abs(np.linalg.det(X[T[cells]][:, 1:] - X[T[cells]][:, :1]))
            middle = np.add.reduceat(size[:, None] * X[T[cells]].mean(axis=1), first) / np.add.reduceat(
                size, first)[:, None]
            worst = np.minimum.reduceat(simplex_shape(X, T[cells]), first)
            here = X[g].copy()
            for part in (1.0, 0.5, 0.2):
                X[g] = here + part * (middle - here)
                now = np.minimum.reduceat(simplex_shape(X, T[cells]), first)
                ok = now > worst + 1e-9
                here[ok], worst[ok] = X[g][ok], now[ok]
                X[g] = here
            del own
    return X


@cite("labelle_shewchuk_2007", note="the idea of moving vertices near the surface onto it")
@cite("dompierre_1999", note="tetrahedra of a prism from the numbers of its nodes")
def cut_mesh(mesh: Mesh, values: np.ndarray, field: Callable[[np.ndarray], np.ndarray] | None = None,
             element: str | None = None, snap: float = 0.25, keep: np.ndarray | None = None,
             empty: np.ndarray | None = None, name: str = "surface", pieces: str = "largest", sweeps: int = 4
             ) -> CutPart:
    """The part of ``mesh`` (T3 or T4, :func:`simplices`) where ``values`` (one for every node) are above zero.

    Parameters
    ----------
    field : callable, optional
        The same field at any points (n, dim); the nodes on the surface go where it is zero.
    element : str, optional
        T3 or T6, T4 or T10; the quadratic ones have curved faces with ``field``. Default that of ``mesh``.
    snap : float
        A vertex nearer to the surface than this part of an edge is put onto it, 0 to 0.4.
    keep, empty : (n_cells,) bool, optional
        Cells that belong to the part, or do not, whatever the values say.
    pieces : "largest" | "all" | "one"
        Loose pieces are dropped, kept, or refused.
    """
    d = mesh.dim
    if mesh.element not in ("T3", "T4"):
        raise ValueError(f"cut_mesh takes triangles or tetrahedra of first degree, not {mesh.element}; see simplices")
    kinds = ("T3", "T6") if d == 2 else ("T4", "T10")
    element = element or mesh.element
    if element not in kinds:
        raise ValueError(f"element {' or '.join(kinds)}, got {element!r}")
    if not 0.0 <= snap <= 0.4 or pieces not in ("largest", "all", "one"):
        raise ValueError("0 <= snap <= 0.4 and pieces largest, all or one are required")
    v = np.array(values, float).ravel()
    if v.shape != (mesh.n_nodes,) or not np.isfinite(v[mesh.used_nodes()]).all():
        raise ValueError(f"values: a finite number for each of the {mesh.n_nodes} nodes")
    T, was = mesh.cells, v.copy()
    always = np.zeros(len(T), bool) if keep is None else np.asarray(keep, bool)
    never = np.zeros(len(T), bool) if empty is None else np.asarray(empty, bool)
    if always.shape != (len(T),) or never.shape != (len(T),) or (always & never).any():
        raise ValueError("keep and empty: one flag for every cell, and no cell in both")
    forced = np.zeros(len(v), bool)                       # the surface follows the faces of these cells
    for flag, better in ((always, np.maximum), (never, np.minimum)):
        n = np.unique(T[flag])
        moved = better(v[n], 0.0)
        forced[n] |= True
        v[n] = moved

    def root(a: np.ndarray, b: np.ndarray, X: np.ndarray, at: np.ndarray) -> np.ndarray:
        """Where the surface crosses the edges a–b, from a; with ``field`` by false position on its true values."""
        fa, fb = at[a], at[b]
        t = fa / (fa - fb)
        if field is None or not len(a):
            return np.asarray(t)
        lo, hi, flo, fhi = np.zeros(len(a)), np.ones(len(a)), fa.copy(), fb.copy()
        for _ in range(8):
            f = np.asarray(field(X[a] + t[:, None] * (X[b] - X[a])), float)
            left = f * flo > 0.0
            lo, flo = np.where(left, t, lo), np.where(left, f, flo)
            hi, fhi = np.where(left, hi, t), np.where(left, fhi, f)
            t = np.clip(lo + (hi - lo) * flo / np.where(flo == fhi, 1.0, flo - fhi), lo, hi)
        return np.asarray(t)
    nodes, normals = _boundary_normals(mesh)
    X, v, on = _snapped(mesh.points, T, v, forced, snap, nodes, normals, root)
    s = np.sign(v[T]).astype(int)
    flat = np.flatnonzero((s == 0).all(axis=1))                            # all vertices on it: is its middle inside?
    middle = np.ones(len(T), bool)
    middle[flat] = (was[T[flat]].mean(axis=1) if field is None else np.asarray(field(X[T[flat]].mean(axis=1)))) > 0.0
    whole = always | ((s >= 0).all(axis=1) & ~never & middle)
    crossed = (s > 0).any(axis=1) & (s < 0).any(axis=1) & ~whole & ~never
    if not (whole.any() or crossed.any()):
        raise MeshingError("nothing is left of the part: no value is above zero")
    # new nodes on the crossed edges
    C, sc = T[crossed], s[crossed]
    E = np.concatenate([np.sort(C[:, list(e)], axis=1)[(sc[:, e[0]] * sc[:, e[1]]) < 0] for e in _EDGES[d]]) if len(
        C) else np.zeros((0, 2), np.int64)
    N = len(X)
    code = np.unique(E[:, 0] * N + E[:, 1])
    a, b = code // N, code % N
    P = X[a] + root(a, b, X, v)[:, None] * (X[b] - X[a])

    def node_on(p: np.ndarray, q: np.ndarray) -> np.ndarray:
        return np.asarray(N + np.searchsorted(code, np.minimum(p, q) * N + np.maximum(p, q)))
    new, own = _filled(C, sc, node_on)
    X = np.vstack([X, P])
    cells = np.concatenate([T[whole], new])
    parent = np.concatenate([np.flatnonzero(whole), np.flatnonzero(crossed)[own]])
    det = np.linalg.det(X[cells][:, 1:] - X[cells][:, :1])
    cells[det < 0.0] = cells[det < 0.0][:, [1, 0, *range(2, d + 1)]]
    solid = np.abs(det) > 1e-14 * np.abs(det).max()
    cells, parent = cells[solid], parent[solid]
    # bits of the old vertices that every node depends on, to find the old face of a new one
    bits = np.zeros((len(cells), d + 1), np.int64)
    ends = np.column_stack([np.r_[np.arange(N), a], np.r_[np.arange(N), b]])
    for i in range(d + 1):
        o = T[parent][:, i, None]
        bits |= ((ends[cells, 0] == o) | (ends[cells, 1] == o)).astype(np.int64) << i
    m = Mesh(X, cells, mesh.element, cell_tags=mesh.cell_tags[parent], regions=dict(mesh.regions))
    surface = np.concatenate([np.flatnonzero(on), np.arange(N, len(X))])
    count, lab = joined_cells(m)
    size = np.abs(np.linalg.det(X[cells][:, 1:] - X[cells][:, :1])) / (2.0 if d == 2 else 6.0)
    share = np.bincount(lab, size)
    dropped = 0.0
    if count > 1 and pieces == "one":
        raise MeshingError(f"the part falls into {count} pieces; the smaller ones have "
                           f"{1.0 - share.max() / share.sum():.2%} of its size")
    stay = lab == share.argmax() if pieces == "largest" else np.ones(len(lab), bool)
    if not stay.all():
        dropped = float(size[~stay].sum())
        m = Mesh(X, cells[stay], mesh.element, cell_tags=m.cell_tags[stay], regions=dict(mesh.regions))
        parent, bits, size = parent[stay], bits[stay], size[stay]
    m = _named(mesh, m, parent, bits, name)
    m, new_number = _packed(m)
    surface = new_number[surface]
    surface = surface[surface >= 0]
    inside = np.setdiff1d(m.used_nodes(), m.boundary_nodes())
    m.points = _better_places(m.points, m.cells, inside, sweeps)
    if element != m.element:
        m = _second_degree(m, field, surface, name)
    return CutPart(m, parent, float(size.sum()), dropped, count - 1 if dropped else 0, surface)


def _named(old: Mesh, m: Mesh, parent: np.ndarray, bits: np.ndarray, name: str) -> Mesh:
    """The names of the old faces for the faces of the cut mesh that lie on them, and ``name`` for the others."""
    d = old.dim
    if name in old.facet_sets:
        raise ValueError(f"the mesh has faces {name!r} already; give another name")
    facets = [list(f)[:d] for f in old.ref.facets]
    opposite = np.array([next(v for v in range(d + 1) if v not in f) for f in facets])
    face_of = np.empty(d + 1, np.int64)
    face_of[opposite] = np.arange(d + 1)
    b = m.boundary_facets()
    seen = np.bitwise_or.reduce(np.stack([bits[b[:, 0], np.array(facets)[b[:, 1], k]] for k in range(d)], axis=1),
                                axis=1)
    lies = np.full(len(b), -1, np.int64)                                               # local face of the old cell
    for v in range(d + 1):
        lies[(seen >> v) & 1 == 0] = face_of[v]
    code = parent[b[:, 0]] * 8 + lies
    outside = old.boundary_facets()
    on_old = (lies >= 0) & np.isin(code, outside[:, 0] * 8 + outside[:, 1])
    m.facet_sets[name] = b[~on_old]
    for key, f in old.facet_sets.items():
        m.facet_sets[key] = b[on_old & np.isin(code, f[:, 0] * 8 + f[:, 1])]
    used = m.used_nodes()
    for key, n in old.node_sets.items():
        g = m.facet_sets.get(key)
        m.node_sets[key] = np.unique(m.facet_nodes(g)) if g is not None and len(g) else np.intersect1d(n, used)
    m.node_sets[name] = np.unique(m.facet_nodes(m.facet_sets[name]))
    return m


def _packed(m: Mesh) -> tuple[Mesh, np.ndarray]:
    used = m.used_nodes()
    new = np.full(m.n_nodes, -1, np.int64)
    new[used] = np.arange(len(used))
    return Mesh(m.points[used], new[m.cells], m.element, cell_tags=m.cell_tags, facet_sets=dict(m.facet_sets),
                node_sets={k: new[v][new[v] >= 0] for k, v in m.node_sets.items()}, regions=dict(m.regions)), new


def _second_degree(m: Mesh, field: Any, surface: np.ndarray, name: str) -> Mesh:
    """Nodes in the middle of the edges; those between two nodes on the surface lie on it, too, where the cells allow
    it. An edge that belongs to a face of the old outside as well stays straight."""
    q = quadratic(m)
    if field is None or not len(surface):
        return q
    d = m.dim
    on = np.zeros(q.n_nodes, bool)
    on[surface] = True
    b = q.boundary_facets()
    mine = np.isin(b[:, 0] * 8 + b[:, 1], q.facet_sets[name] @ np.array([8, 1]))
    f = q.facet_nodes(b[mine])
    sides = [(0, 1, 2)] if d == 2 else [(0, 1, 3), (1, 2, 4), (2, 0, 5)]
    E = np.concatenate([f[:, list(k)] for k in sides])
    E = E[on[E[:, :2]].all(axis=1) & ~np.isin(E[:, 2], q.facet_nodes(b[~mine]))]
    node, first = np.unique(E[:, 2], return_index=True)
    if not len(node):
        return q
    ends, straight = E[first, :2], q.points[node].copy()
    h = np.linalg.norm(q.points[ends[:, 1]] - q.points[ends[:, 0]], axis=1)
    X, e = straight.copy(), 1e-4 * h[:, None]
    for _ in range(6):
        g = np.stack([(np.asarray(field(X + e * u)) - np.asarray(field(X - e * u))) / (2.0 * e[:, 0])
                      for u in np.eye(d)], axis=1)
        X = X - (np.asarray(field(X)) / np.maximum((g * g).sum(axis=1), 1e-300))[:, None] * g
    far = ~np.isfinite(X).all(axis=1) | (np.linalg.norm(X - straight, axis=1) > 0.15 * h)
    X[far] = straight[far]
    q.points[node] = X
    for _ in range(20):
        bad = _folded(q)
        if not len(bad):
            return q
        back = np.isin(node, q.cells[bad])
        if not back.any():
            break
        q.points[node[back]] = straight[back]
    raise MeshingError("a cell of the cut mesh has no volume")
