"""Tetrahedra inside a shape: isosurface stuffing (Labelle and Shewchuk, 2007).

The body-centred cubic lattice fills space with one kind of tetrahedron (dihedral angles 60° and 90°). The shape says
at every lattice point whether it is inside (``shape.sdf < 0``). Where a lattice edge leaves the shape the surface
cuts it. A lattice point that lies too near to a cut is moved onto it; then every tetrahedron is filled by one of a
few stencils. Every node of the boundary lies on the surface of the shape.

**Quality.** With the thresholds used here (0.24999 of a long edge, 0.41189 of a short one) the authors prove dihedral
angles between 9.32° and 161.64° for the uniform lattice, whatever the shape is. ``fit`` stretches the lattice a
little so that the faces of the bounding box are lattice planes.

**Sharp edges** are cut off by the stencils, by about one cell. With ``sharp`` they are found and restored afterwards
(:mod:`toporlogy.fem.mesh.creases`); the theorem does not hold for the cells there, but none is made worse than a shape
number of 0.12.

Walls thinner than about one cell get holes. :func:`tetrahedra` compares the volume of the mesh with the shape's,
measured on a finer grid, and refuses a mesh that has lost more than ``max_loss`` of it.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import Any, Protocol

import numpy as np

from toporlogy.fem.mesh.creases import crease_points, facet_normals, sharpen
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.planar import MeshingError, _folded, quadratic
from toporlogy.references import cite

__all__ = ["SolidShape", "dihedral_angles", "tetrahedra"]

_LONG, _SHORT = 0.24999, 0.41189                  # the pair of the paper that is safe on coarse lattices


class SolidShape(Protocol):
    """What the mesher asks of a shape: a signed distance, negative inside, and a box. Every
    :class:`~toporlogy.geometry.Shape` in space is one."""

    def sdf(self, P: np.ndarray) -> np.ndarray: ...

    def bbox(self) -> tuple[np.ndarray, np.ndarray]: ...


@cite("labelle_shewchuk_2007", note="lattice, thresholds, parity rule; stencils derived here")
def tetrahedra(shape: SolidShape, size: float, element: str = "T10", named: Mapping[str, Any] | None = None,
               sharp: float | None = 40.0, fit: bool = True, bounds: Any = None, pieces: str = "largest",
               max_loss: float = 0.1) -> Mesh:
    """Mesh of ``shape`` (:class:`~toporlogy.geometry.Shape`) with cells of about ``size`` (the lattice constant; the
    edges are 0.87 to 1 times it).

    Parameters
    ----------
    element : "T10" | "T4"
        T10: the midside nodes of the boundary are put onto the surface where the cells allow it.
    named : mapping, optional
        ``{name: part}``: boundary facets whose nodes lie on the surface of ``part`` (a shape, for example the
        cylinder that was cut out), or for which ``part(points)`` is true at every node.
    sharp : float, optional
        Edges of the shape whose faces have normals more than this apart (degrees) are kept; ``None`` leaves all edges
        cut off (and the angles proven). fit : bool Stretch the lattice per axis so that the bounding box is a whole
        number of cells. bounds : (lo, hi), optional Box to fill (default the box of the shape). pieces : "largest" |
        "all" Loose pieces are dropped or kept. max_loss : float Largest part of the volume that the mesh may miss
        (straight cells on a curved surface miss some, too).
    """
    if element not in ("T4", "T10"):
        raise ValueError(f"element T4 or T10, got {element!r}")
    if pieces not in ("largest", "all"):
        raise ValueError(f"pieces largest or all, got {pieces!r}")
    lo, hi = (np.asarray(v, float) for v in (shape.bbox() if bounds is None else bounds))
    if lo.shape != (3,) or not (np.isfinite(lo).all() and np.isfinite(hi).all() and (hi > lo).all()):
        raise MeshingError("the shape needs a finite box in space; give bounds")
    if not (np.isfinite(size) and size > 0.0):
        raise ValueError(f"size must be positive, got {size!r}")
    n = np.maximum(np.round((hi - lo) / size), 1).astype(int) if fit else np.ceil((hi - lo) / size - 1e-9).astype(int)
    if n.prod() > 40_000_000:
        raise MeshingError(f"the size {size:g} asks for {n.tolist()} cells of the lattice")
    h = (hi - lo) / n if fit else np.full(3, float(size))
    if not fit:
        lo = (lo + hi) / 2.0 - n * h / 2.0
    X, C, cut_from = _stuff(lambda P: -np.asarray(shape.sdf(P), float), lo, h, n)
    if not len(C):
        raise MeshingError("nothing of the shape is inside the lattice; a smaller size is needed")
    m = Mesh(X, C, "T4")
    if pieces == "largest":
        count, lab = m.components()
        if count > 1:
            keep = lab == np.bincount(lab).argmax()
            used = np.unique(C[keep])
            new = np.full(len(X), -1, np.int64)
            new[used] = np.arange(len(used))
            m = Mesh(X[used], new[C[keep]], "T4")
    _check_volume(shape, m, lo, h, n, max_loss)
    d = float(h.max())
    if sharp is not None:
        m, _ = sharpen(shape.sdf, m, d, sharp)
    if element == "T10":
        m = _curved(shape, m, d, sharp)
    facets = m.boundary_facets()
    nodes = m.facet_nodes(facets)
    P = m.points[nodes[:, :3]]
    for name, part in (named or {}).items():
        on = np.abs(part.sdf(P.reshape(-1, 3))) <= 1e-5 * d if hasattr(part, "sdf") else \
            np.asarray(part(P.reshape(-1, 3)), bool)
        on = on.reshape(-1, 3).all(axis=1)
        if not on.any():
            raise MeshingError(f"no facet of the mesh lies on {name!r}")
        m.facet_sets[name] = facets[on]
        m.node_sets[name] = np.unique(nodes[on])
    del cut_from
    return m


def dihedral_angles(mesh: Mesh) -> np.ndarray:
    """(n_cells, 6) dihedral angles in degrees of the straight tetrahedra on the vertices."""
    V = mesh.points[mesh.cells[:, :4]]
    n = []
    for i in range(4):                                                      # outward normal opposite to vertex i
        a, b, c = (V[:, j] for j in range(4) if j != i)
        k = np.cross(b - a, c - a)
        k *= np.sign(np.einsum("ei,ei->e", k, a - V[:, i]))[:, None]
        n.append(k / np.linalg.norm(k, axis=1)[:, None])
    out = [np.degrees(np.arccos(np.clip(-np.einsum("ei,ei->e", n[i], n[j]), -1.0, 1.0)))
           for i in range(4) for j in range(i + 1, 4)]
    return np.stack(out, axis=1)


# ------------------------------------------------------------------------------------------------ the lattice
def _stuff(f: Callable[[np.ndarray], np.ndarray], lo: np.ndarray, h: np.ndarray, n: np.ndarray
           ) -> tuple[np.ndarray, np.ndarray, int]:
    """Nodes and tetrahedra of {f > 0}. Lattice points in half steps: the even ones (corners of the cubes 0 … n) and
    the odd ones (centres, −1 … n)."""
    shape_a, shape_b = n + 1, n + 2
    A = np.stack(np.meshgrid(*[2 * np.arange(k) for k in shape_a], indexing="ij"), axis=-1).reshape(-1, 3)
    B = np.stack(np.meshgrid(*[2 * np.arange(k) - 1 for k in shape_b], indexing="ij"), axis=-1).reshape(-1, 3)
    I = np.vstack([A, B])                                                    # half steps, int
    na = len(A)
    X = lo + I * (h / 2.0)
    val = np.concatenate([f(X[i:i + 500_000]) for i in range(0, len(X), 500_000)])
    if not np.isfinite(val).all():
        raise MeshingError("the shape gives a distance that is not finite")
    eps = 1e-9 * float(h.min())
    s = np.where(val > eps, 1, np.where(val < -eps, -1, 0)).astype(np.int8)
    T = _lattice_cells(s, shape_a, shape_b, na)

    # edges that the surface cuts, from the inside end a to the outside end b
    pair = np.sort(np.concatenate([T[:, [i, j]] for i in range(4) for j in range(i + 1, 4)]), axis=1)
    on = s[pair[:, 0]] * s[pair[:, 1]] < 0
    N = len(X)
    code = np.unique(pair[on, 0] * N + pair[on, 1])
    a, b = code // N, code % N
    swap = s[a] < 0
    a, b = np.where(swap, b, a), np.where(swap, a, b)
    t = _roots(f, X[a], X[b], val[a], val[b], eps)
    black = (a < na) == (b < na)
    X, s, alive = _warp(X, s, I, na, a, b, t, np.where(black, _LONG, _SHORT))
    Y = np.vstack([X, _between(lo + I[a] * (h / 2.0), lo + I[b] * (h / 2.0), t)])
    cells = _stencils(f, Y, s, I, na, T, code, alive, N)
    used = np.unique(cells)
    new = np.full(len(Y), -1, np.int64)
    new[used] = np.arange(len(used))
    return Y[used], new[cells], int(alive.sum())


def _between(a: np.ndarray, b: np.ndarray, t: np.ndarray) -> np.ndarray:
    return np.asarray(a + t[:, None] * (b - a))


def _lattice_cells(s: np.ndarray, shape_a: np.ndarray, shape_b: np.ndarray, na: int) -> np.ndarray:
    """(m, 4) lattice tetrahedra (two centres, two corners) with at least one point inside, or with all points on the
    surface. Every face of a cube, its two neighbouring centres and each of its four edges make one."""
    out = []

    def corner(ijk: np.ndarray) -> np.ndarray:
        return np.ravel_multi_index(tuple(ijk.T), tuple(shape_a))

    def centre(ijk: np.ndarray) -> np.ndarray:
        return na + np.ravel_multi_index(tuple((ijk + 1).T), tuple(shape_b))
    for k in range(3):
        u, v = (k + 1) % 3, (k + 2) % 3
        m = shape_a.copy()
        m[[u, v]] -= 1
        F = np.stack(np.meshgrid(*[np.arange(q) for q in m], indexing="ij"), axis=-1).reshape(-1, 3)
        eu, ev, ek = np.eye(3, dtype=int)[[u, v, k]]
        ring = [corner(F), corner(F + eu), corner(F + eu + ev), corner(F + ev)]
        below, above = centre(F - ek), centre(F)
        for i in range(4):
            T = np.stack([below, above, ring[i], ring[(i + 1) % 4]], axis=1)
            S = s[T]
            out.append(T[(S > 0).any(axis=1) | (S == 0).all(axis=1)])
    return np.concatenate(out)


def _roots(f: Callable[[np.ndarray], np.ndarray], A: np.ndarray, B: np.ndarray, fa: np.ndarray, fb: np.ndarray,
           eps: float) -> np.ndarray:
    """Where f changes its sign between A (f > 0) and B (f < 0): the Illinois form of the false position."""
    lo, hi = np.zeros(len(A)), np.ones(len(A))
    fa, fb = fa.copy(), fb.copy()
    t, last = fa / (fa - fb), np.zeros(len(A), np.int8)
    todo = np.arange(len(A))
    for _ in range(60):
        if not len(todo):
            break
        t[todo] = lo[todo] + (hi[todo] - lo[todo]) * fa[todo] / (fa[todo] - fb[todo])
        v = f(_between(A[todo], B[todo], t[todo]))
        done = (np.abs(v) <= eps) | (hi[todo] - lo[todo] < 1e-12)
        up = v > 0.0
        i, j = todo[up], todo[~up]
        lo[i], fa[i] = t[i], v[up]
        fb[i[last[i] == 1]] /= 2.0
        last[i] = 1
        hi[j], fb[j] = t[j], np.minimum(v[~up], -1e-300)
        fa[j[last[j] == -1]] /= 2.0
        last[j] = -1
        todo = todo[~done]
    return t


def _warp(X: np.ndarray, s: np.ndarray, I: np.ndarray, na: int, a: np.ndarray, b: np.ndarray, t: np.ndarray,
          limit: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Move lattice points onto a cut that is nearer than ``limit`` parts of its edge; the other cuts at such a point
    vanish. Points of one colour are not neighbours, so that a colour is done at once: four rounds."""
    X0, X, s = X, X.copy(), s.copy()
    alive = np.ones(len(a), bool)
    half = I // 2                                                             # corners (even) and centres (odd)
    colour = half.sum(axis=1) % 2 + 2 * (np.arange(len(X)) >= na)
    length = np.linalg.norm(X0[a] - X0[b], axis=1)
    for c in range(4):
        end = np.concatenate([np.flatnonzero(alive & (colour[a] == c)), np.flatnonzero(alive & (colour[b] == c))])
        at_a = np.arange(len(end)) < int((alive & (colour[a] == c)).sum())
        q = np.where(at_a, a[end], b[end])
        part = np.where(at_a, t[end], 1.0 - t[end])
        hit = part < limit[end]
        if not hit.any():
            continue
        e, q, d = end[hit], q[hit], (part * length[end])[hit]
        order = np.lexsort((e, d, q))
        first = order[np.concatenate([[True], np.diff(q[order]) > 0])]                 # the nearest cut of each point
        e, q = e[first], q[first]
        X[q] = _between(X0[a[e]], X0[b[e]], t[e])
        s[q] = 0
        moved = np.zeros(len(X), bool)
        moved[q] = True
        alive &= ~(moved[a] | moved[b])
    return X, s, alive


# ------------------------------------------------------------------------------------------------ the stencils
def _stencils(f: Callable[[np.ndarray], np.ndarray], Y: np.ndarray, s: np.ndarray, I: np.ndarray, na: int,
              T: np.ndarray, code: np.ndarray, alive: np.ndarray, N: int) -> np.ndarray:
    """What of every lattice tetrahedron lies inside, as tetrahedra."""
    S = s[T]
    order = np.argsort(-S, axis=1, kind="stable")                              # inside, on the surface, outside
    T = np.take_along_axis(T, order, axis=1)
    S = np.take_along_axis(S, order, axis=1)
    plus, minus = (S > 0).sum(axis=1), (S < 0).sum(axis=1)

    def cut(p: np.ndarray, q: np.ndarray) -> np.ndarray:
        """Number of the cut on the edge p–q."""
        i = np.searchsorted(code, np.minimum(p, q) * N + np.maximum(p, q))
        if not alive[i].all():
            raise MeshingError("the lattice and the cuts disagree (a shape whose inside changes from call to call?)")
        return np.asarray(N + i)

    def from_first(p: np.ndarray, q: np.ndarray, m: np.ndarray) -> np.ndarray:
        """Which diagonal of p, q, cut(q m), cut(p m): True for p – cut(q m), False for q – cut(p m)."""
        long_p, long_q = (p < na) == (m < na), (q < na) == (m < na)              # the edge to m is a long one
        d = I[p] - np.where(I[p] != I[q], I[q], I[m])                             # to the cut on q m, along each axis
        odd = (d > 0).sum(axis=1) % 2 == 1
        return np.where(long_p, False, np.where(long_q, True, np.where(p < na, odd, ~odd)))
    out = []
    whole = (minus == 0) & (plus > 0)
    out.append(T[whole])
    zero = (minus == 0) & (plus == 0)                                          # all four on the surface
    if zero.any():
        Z = T[zero]
        inside = f(Y[Z].mean(axis=1)) > 0.0
        Z = Z[inside]
        if len(Z):
            A = dihedral_angles(Mesh(Y, Z, "T4"))
            out.append(Z[(A.min(axis=1) > 9.3) & (A.max(axis=1) < 161.7)])

    def pick(p: int, z: int) -> np.ndarray:
        return T[(plus == p) & (minus == 4 - p - z) & (minus > 0)]
    Q = pick(1, 2)
    out.append(np.stack([Q[:, 0], Q[:, 1], Q[:, 2], cut(Q[:, 0], Q[:, 3])], axis=1))
    Q = pick(1, 1)
    out.append(np.stack([Q[:, 0], Q[:, 1], cut(Q[:, 0], Q[:, 2]), cut(Q[:, 0], Q[:, 3])], axis=1))
    Q = pick(1, 0)
    out.append(np.stack([Q[:, 0], *(cut(Q[:, 0], Q[:, i]) for i in (1, 2, 3))], axis=1))
    Q = pick(2, 1)                                                              # a pyramid on p, q with the tip z
    p, q, z, m = Q.T
    cp, cq = cut(p, m), cut(q, m)
    g = from_first(p, q, m)
    out.append(np.stack([p, q, np.where(g, cq, cp), z], axis=1))
    out.append(np.stack([np.where(g, p, q), cq, cp, z], axis=1))
    Q = pick(2, 0)                                                              # a wedge along p – q
    p, q, m1, m2 = Q.T
    b1, b2, t1, t2 = cut(p, m1), cut(p, m2), cut(q, m1), cut(q, m2)
    g1, g2 = from_first(p, q, m1), from_first(p, q, m2)
    if len(Q):                                                                 # free quadrilateral: shorter diagonal
        short = np.linalg.norm(Y[b1] - Y[t2], axis=1) < np.linalg.norm(Y[b2] - Y[t1], axis=1)
        free = np.where(g1 == g2, short, g2)
        out.append(_prism(np.stack([p, b1, b2], axis=1), np.stack([q, t1, t2], axis=1),
                          np.stack([g1, g2, free], axis=1)))
    Q = pick(3, 0)
    p, q, r, m = Q.T
    if len(Q):
        out.append(_prism(np.stack([p, q, r], axis=1), np.stack([cut(p, m), cut(q, m), cut(r, m)], axis=1),
                          np.stack([from_first(p, q, m), from_first(p, r, m), from_first(q, r, m)], axis=1)))
    C = np.concatenate(out)
    V = Y[C]
    d = np.linalg.det(V[:, 1:] - V[:, :1])
    C[d < 0.0] = C[d < 0.0][:, [0, 2, 1, 3]]
    return C[np.abs(d) > 0.0]


def _prism(below: np.ndarray, above: np.ndarray, up: np.ndarray) -> np.ndarray:
    """Three tetrahedra per prism. ``up`` (n, 3): for the columns 01, 02, 12 whether the diagonal goes from the first
    column below to the second above. The three diagonals never form a ring (then one column would have no place)."""
    rank = np.stack([(~up[:, 0]).astype(int) + (~up[:, 1]), up[:, 0].astype(int) + (~up[:, 2]),
                     up[:, 1].astype(int) + up[:, 2]], axis=1)
    if (np.sort(rank, axis=1) != [0, 1, 2]).any():
        raise MeshingError("diagonals of a prism form a ring")
    order = np.argsort(rank, axis=1)
    a, b = np.take_along_axis(below, order, axis=1), np.take_along_axis(above, order, axis=1)
    return np.concatenate([np.stack([a[:, 0], a[:, 1], a[:, 2], b[:, 2]], axis=1),
                           np.stack([a[:, 0], a[:, 1], b[:, 1], b[:, 2]], axis=1),
                           np.stack([a[:, 0], b[:, 0], b[:, 1], b[:, 2]], axis=1)])


# ------------------------------------------------------------------------------------------------ after the lattice
def _check_volume(shape: SolidShape, m: Mesh, lo: np.ndarray, h: np.ndarray, n: np.ndarray, max_loss: float) -> None:
    V = m.points[m.cells]
    got = float(np.abs(np.linalg.det(V[:, 1:] - V[:, :1])).sum() / 6.0)
    k = int(np.clip(np.ceil((400_000 / n.prod()) ** (1 / 3)), 1, 6))
    axes = [lo[i] + h[i] * (np.arange(k * n[i]) + 0.5) / k for i in range(3)]
    want = 0.0
    for x in axes[0]:
        P = np.stack(np.meshgrid([x], axes[1], axes[2], indexing="ij"), axis=-1).reshape(-1, 3)
        want += float((shape.sdf(P) < 0.0).sum())
    want *= float(np.prod(h / k))
    if got < (1.0 - max_loss) * want:
        raise MeshingError(f"the mesh has {got:.4g} of a volume of about {want:.4g}: walls or ribs are thinner than a "
                           "cell, or a curved surface has too few cells; use a smaller size")


def _curved(shape: SolidShape, m: Mesh, h: float, sharp: float | None) -> Mesh:
    """T10 with the midside nodes of the boundary on the surface, those of a sharp edge on that edge; cells that fold
    over keep straight edges."""
    q = quadratic(m)
    f = q.facet_nodes(q.boundary_facets())
    nodes, first = np.unique(f[:, 3:].T.ravel(), return_index=True)              # sides 01, 12, 20 of all facets
    X, straight = q.points[nodes].copy(), q.points[nodes].copy()
    for _ in range(4):
        d = np.asarray(shape.sdf(X), float)
        e = 1e-4 * h
        g = np.stack([(np.asarray(shape.sdf(X + e * u)) - np.asarray(shape.sdf(X - e * u))) / (2 * e)
                      for u in np.eye(3)], axis=1)
        X -= (d / np.maximum((g * g).sum(axis=1), 0.25))[:, None] * g
    if sharp is not None:
        last = len(f) * 3 - 1 - np.unique(f[:, 3:].T.ravel()[::-1], return_index=True)[1]
        pair = np.stack([first % len(f), last % len(f)], axis=1)                  # the two facets at each side
        C = q.points[f[:, :3]].mean(axis=1)
        N = facet_normals(shape.sdf, q.points, f[:, :3], h)
        on = np.flatnonzero((N[pair[:, 0]] * N[pair[:, 1]]).sum(axis=1) < np.cos(np.radians(sharp)))
        if len(on):
            P, ok = crease_points(shape.sdf, straight[on], np.repeat(np.arange(len(on)), 2), N[pair[on]].reshape(-1, 3),
                                  C[pair[on]].reshape(-1, 3), h, sharp)
            X[on[ok]] = P[ok]
    far = (np.linalg.norm(X - straight, axis=1) > 0.2 * h) | (np.abs(shape.sdf(X)) > 1e-3 * h)
    X[far] = straight[far]                                                            # at an edge that was cut off
    q.points[nodes] = X
    for _ in range(20):
        bad = _folded(q)
        if not len(bad):
            return q
        back = np.isin(nodes, q.cells[bad])
        if not back.any():
            break
        q.points[nodes[back]] = straight[back]
    raise MeshingError("a cell of the lattice has no volume")
