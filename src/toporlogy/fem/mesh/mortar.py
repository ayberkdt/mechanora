"""Mortar equations that glue two faces with different meshes.

The displacement of the slave face equals that of the master face in the mean: ∫ ψ_i (u_s − u_m) dS = 0 for one
multiplier function ψ_i per slave node. With dual functions (∫ ψ_i N_j = δ_ij ∫ N_i, element by element; Wohlmuth,
2000) every equation holds one slave node alone,

    u_s,i = Σ_j w_ij u_m,j,

which can be eliminated on the spot. The ψ_i sum to one, so that a constant traction passes from one mesh to the other
without any disturbance (the patch test).

**Integration.** The integrals are taken over the pieces that the facets of the two meshes cut out of each other: every
pair of facets near each other is laid into the plane of the slave facet and clipped, and each piece is integrated
with a rule that is exact for the products of shape functions. Flat faces are integrated exactly, curved ones with an
error of the order h².

**Quadratic triangles.** The shape functions of the corners have the integral zero, and no dual function would belong to
them. As usual the basis is changed first (Popp and others, 2012): N_c + α (N_m1 + N_m2) for the corners and (1 − 2 α)
N_m for the middles, α = 1/5; the equations are written for the nodes themselves in the end. The quadratic line of a
body of revolution that starts at the axis has the same trouble (∫ N₁ r dr = 0 there) and gets the same change.

**Parts that do not face each other** are left out of both integrals, and slave nodes that lie on nothing are not bound.
Where the master ends inside a facet of the slave, the equations in the mean continue the motion of the covered part to
the whole facet. That is sound as long as ∫|ψ_i| / ∫ψ_i stays near its value for a whole facet. Where only a strip is
covered it does not; nodes that belong to such facets alone are held one by one, u_s = u_m at the nearest point of the
master, and are free beside it. In both cases the edge of the bond is known to within one facet; a mesh line there makes
it exact.
"""
from __future__ import annotations

from functools import cache
from typing import Any

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import ReferenceElement, get
from toporlogy.references import cite

__all__ = ["arms_over", "clip_convex", "common_points", "mortar_pairs", "mortar_weights", "nearest_on_facets"]

_ALPHA = 0.2
_SOUND = 2.5                                        # largest ∫|ψ| / ∫ψ of a facet against a wholly covered one


@cite("wohlmuth_2000", "popp_2012", note="dual multiplier functions; change of basis for quadratic triangles")
def mortar_weights(facet: str, Xs: np.ndarray, slave: np.ndarray, Xm: np.ndarray, master: np.ndarray, tol: float,
                   around: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Weights ``u[node] = Σ w u[master node]``: (slave nodes, index into them, master node, weight, largest gap, part
    of the common area whose slave facets lie on the master as a whole).

    ``facet``: element of the facets (``L2 L3 T3 T6 Q4``); ``slave`` (ns, k) and ``master`` (nm, k): their nodes, with
    the coordinates ``Xs[slave]`` and ``Xm[master]``. Pairs farther apart than ``tol`` do not count. ``around``: the
    lines are faces of a body of revolution about x = 0, and the integrals go over these faces."""
    nodes, i, j, w, gap, share, _, (whole, single), _ = _weights(facet, Xs, slave, Xm, master, tol, around)
    ref = get(facet)
    if _changed(ref, around) and len(whole):
        i, j, w = _back_to_nodes(ref, nodes, whole, i, j, w, int(master.max()) + 1, single)
    on = np.abs(w) > 1e-14
    return nodes, i[on], j[on], w[on], gap, share


def mortar_pairs(facet: str, Xs: np.ndarray, slave: np.ndarray, Xm: np.ndarray, master: np.ndarray, tol: float,
                 around: bool = False
                 ) -> tuple[np.ndarray, sp.csr_matrix, sp.csr_matrix, np.ndarray, sp.csr_matrix]:
    """What a condition at every slave node takes that has to know a sign, such as a gap that may not be negative:
    (nodes (n,), A (n, len(Xs)), B (n, len(Xm)), areas (n,), means (n, n)). The difference A u_s − B u_m is the relative
    motion in the mean of the multiplier of the node, and its force has the size pressure times area. On quadratic
    triangles this is a condition for the changed basis (module notes): the shape functions of the corners have no area,
    and a condition for each node of its own could not carry a uniform pressure. ``means`` takes values force over
    area, which the multipliers of quadratic facets let swing from node to node, to their mean over the facets around
    each node."""
    nodes, i, j, w, _, _, area, (whole, single), D = _weights(facet, Xs, slave, Xm, master, tol, around)
    n, ref = len(nodes), get(facet)
    B = sp.csr_matrix((w, (i, j)), shape=(n, len(Xm)))
    at = np.full(len(Xs), -1)
    at[nodes] = np.arange(n)
    r, c, v = [np.arange(n)], [nodes], [np.ones(n)]
    if _changed(ref, around) and len(whole):
        edges = np.concatenate([whole[:, [m, a, b]] for m, a, b in _middles(ref)])
        edges = edges[np.unique(edges[:, 0], return_index=True)[1]]
        middle = at[edges[:, 0]]
        edges, middle = edges[~single[middle]], middle[~single[middle]]
        v[0][middle] = 1.0 / (1.0 - 2.0 * _ALPHA)
        for k in (1, 2):
            r.append(middle)
            c.append(edges[:, k])
            v.append(np.full(len(middle), -_ALPHA / (1.0 - 2.0 * _ALPHA)))
    A = sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(n, len(Xs)))
    f, a = np.nonzero((D > 0.0) & (at[slave] >= 0))
    to = sp.csr_matrix((D[f, a], (f, at[slave[f, a]])), shape=(len(slave), n))                  # node → facet, by area
    each = np.maximum(np.asarray(to.sum(axis=1)).ravel(), 1e-300)
    around_node = sp.csr_matrix((each[f], (at[slave[f, a]], f)), shape=(n, len(slave)))
    total = np.maximum(np.asarray(around_node.sum(axis=1)).ravel(), 1e-300)
    return nodes, A, B, area, sp.csr_matrix(sp.diags(1.0 / total) @ around_node @ sp.diags(1.0 / each) @ to)


def common_points(facet: str, Xs: np.ndarray, slave: np.ndarray, Xm: np.ndarray, master: np.ndarray, tol: float
                  ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Points and weights of an integral over what two faces have in common (module notes): (points, weights, shape
    functions of the slave facet and of the master facet at each point, numbers of these facets). Empty where the faces
    are farther apart than ``tol``."""
    ref = get(facet)
    A, B = Xs[slave], Xm[master]
    s, m = _near(ref, A, B, tol)
    if not len(s):
        z = np.zeros((0, ref.n_nodes))
        return np.zeros((0, A.shape[2])), np.zeros(0), z, z, np.zeros(0, int), np.zeros(0, int)
    P, W, own, xi, eta, _ = (_pieces_line if ref.cell == "line" else _pieces_face)(ref, A, B, s, m, tol)
    return P, W, ref.shape(xi), ref.shape(eta), s[own], m[own]


def _weights(facet: str, Xs: np.ndarray, slave: np.ndarray, Xm: np.ndarray, master: np.ndarray, tol: float, around: bool
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, np.ndarray,
                        tuple[np.ndarray, np.ndarray], np.ndarray]:
    """Weights in the (changed) basis, the areas of its functions, which facets count as a whole and which nodes are
    held one by one, and the areas facet by facet."""
    ref = get(facet)
    A, B = Xs[slave], Xm[master]
    s, m = _near(ref, A, B, tol)
    line = ref.cell == "line"
    P, W, own, xi, eta, gap = (_pieces_line if line else _pieces_face)(ref, A, B, s, m, tol)
    if not len(W):
        raise ValueError("the two faces do not lie on each other")
    whole = _measure(ref, A)
    if around:
        W, whole = W * P[:, 0], whole * A[:, :ref.n_vertices, 0].mean(axis=1)
    k = ref.n_nodes
    N, Nm = ref.shape(xi), ref.shape(eta)
    Nt = _positive(ref, N) if _changed(ref, around) else N
    f = s[own]                                                                    # slave facet of each point
    ns = len(slave)
    D = np.zeros((ns, k))
    Q = np.zeros((ns, k, k))
    np.add.at(D, f, W[:, None] * Nt)
    np.add.at(Q, f, W[:, None, None] * Nt[:, :, None] * Nt[:, None, :])
    covered = D.sum(axis=1)
    use = covered > 0.1 * whole                                                   # less cannot be sound, see below
    # dual functions ψ = diag(D) Q⁻¹ Ñ on what is covered
    C = np.zeros_like(Q)
    C[use] = np.linalg.solve(Q[use], np.eye(k) * D[use][:, None, :]).transpose(0, 2, 1)
    psi = np.einsum("pab,pb->pa", C[f], Nt)
    size = np.zeros((ns, k))
    np.add.at(size, f, W[:, None] * np.abs(psi))
    with np.errstate(divide="ignore", invalid="ignore"):                  # over a part of a facet D can be negative
        use &= (D > 0.0).all(axis=1) & ((size / D).max(axis=1) <= _SOUND * _largest_dual(facet, _changed(ref, around)))
    share = float(covered[use].sum() / covered.sum())
    each = np.bincount(slave.ravel(), (covered[:, None] * _shares(facet, _changed(ref, around))).ravel(),
                       int(slave.max()) + 1)                                              # areas of what is covered
    nodes = np.unique(slave[covered > 1e-6 * whole])
    mean = np.isin(nodes, slave[use])
    which, at_m, dist, _ = nearest_on_facets(facet, B, Xs[nodes])
    single = ~mean & (dist <= tol)                                                # held one by one; the others are free
    gap = max(gap, float(dist[single].max(initial=0.0)))
    pair = np.einsum("p,pa,pb->pab", W, psi, Nm)                                    # ∫ ψ_a N_b of each point
    row = np.repeat(slave[f], k, axis=1).ravel()
    col = np.tile(master[m[own]], (1, k)).ravel()
    stay = mean | single
    single, one_facet, one_shape, nodes = single[stay], which[stay], at_m[stay], nodes[stay]
    if not len(nodes):
        raise ValueError("the master ends inside every facet of the slave, and no node of the slave lies on it: make "
                         "the slave mesh finer, or take the other face as slave")
    at = np.full(int(slave.max()) + 1, -1)
    at[nodes] = np.arange(len(nodes))
    total = np.bincount(at[slave[use]].ravel(), D[use].ravel(), len(nodes))
    n_col = int(master.max()) + 1
    keep = use[np.repeat(f, k * k)]
    row = at[row]
    code = np.concatenate([row[keep] * n_col + col[keep],
                           (np.flatnonzero(single)[:, None] * n_col + master[one_facet[single]]).ravel()])
    value = np.concatenate([pair.ravel()[keep] / total[row[keep]], one_shape[single].ravel()])
    uniq, back = np.unique(code, return_inverse=True)
    w = np.bincount(back.ravel(), value, len(uniq))
    area = np.where(single, each[nodes], total)
    return nodes, uniq // n_col, uniq % n_col, w, gap, share, area, (slave[use], single), D


@cache
def _shares(facet: str, changed: bool) -> np.ndarray:
    """(k,) Which part of the area of a whole facet belongs to each of its functions."""
    ref = get(facet)
    q = rule(ref.cell, 12)
    N = _positive(ref, ref.shape(q.points)) if changed else ref.shape(q.points)
    return np.asarray(q.weights @ N / q.weights.sum())


@cache
def _largest_dual(facet: str, changed: bool) -> float:
    """∫|ψ_i| / ∫ψ_i of the worst dual function of a wholly covered facet with straight sides."""
    ref = get(facet)
    q = rule(ref.cell, 12)
    N = _positive(ref, ref.shape(q.points)) if changed else ref.shape(q.points)
    D = q.weights @ N
    psi = np.linalg.solve(np.einsum("q,qa,qb->ab", q.weights, N, N), np.diag(D)).T @ N.T
    return float((np.abs(psi) @ q.weights / D).max())


def _measure(ref: ReferenceElement, A: np.ndarray) -> np.ndarray:
    V = A[:, :ref.n_vertices]
    if ref.cell == "line":
        return np.asarray(np.linalg.norm(V[:, 1] - V[:, 0], axis=1))
    e, d = V[:, 1] - V[:, 0], V[:, -1] - V[:, 0]
    if ref.cell == "tri":
        return np.asarray(np.linalg.norm(np.cross(e, d), axis=1) / 2.0)
    return np.asarray(np.linalg.norm(np.cross(V[:, 2] - V[:, 0], V[:, 3] - V[:, 1]), axis=1) / 2.0)


def _changed(ref: ReferenceElement, around: bool) -> bool:
    """Whether the basis is changed (module notes)."""
    return ref.degree == 2 and (ref.cell == "tri" or (around and ref.cell == "line"))


def _middles(ref: ReferenceElement) -> tuple[tuple[int, int, int], ...]:
    """Middle node and the two corners of each side of a quadratic facet."""
    return ((3, 0, 1), (4, 1, 2), (5, 2, 0)) if ref.cell == "tri" else ((2, 0, 1),)


def _positive(ref: ReferenceElement, N: np.ndarray) -> np.ndarray:
    """The changed basis, whose functions all have a positive integral."""
    out = N.copy()
    for m, a, b in _middles(ref):
        out[:, a] += _ALPHA * N[:, m]
        out[:, b] += _ALPHA * N[:, m]
        out[:, m] *= 1.0 - 2.0 * _ALPHA
    return out


def _back_to_nodes(ref: ReferenceElement, nodes: np.ndarray, slave: np.ndarray, i: np.ndarray, j: np.ndarray,
                   w: np.ndarray, n_col: int, single: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """From the coefficients of the changed basis to nodal values: u_m = (1 − 2α) w_m + α (u_c1 + u_c2). The rows of
    ``single`` nodes hold nodal values already."""
    from scipy.sparse import csr_matrix
    n = len(nodes)
    c = np.arange(n)
    at = np.searchsorted(nodes, slave)
    corner = single.copy()
    corner[at[:, :ref.n_vertices]] = True
    edges = np.concatenate([at[:, [m, a, b]] for m, a, b in _middles(ref)])
    edges = edges[np.unique(edges[:, 0], return_index=True)[1]]
    k = len(edges)
    v = np.concatenate([np.ones(int(corner.sum())), np.full(k, 1.0 - 2.0 * _ALPHA), np.full(2 * k, _ALPHA)])
    T = csr_matrix((v,
                    (np.concatenate([c[corner], edges[:, 0], edges[:, 0], edges[:, 0]]),
                     np.concatenate([c[corner], edges[:, 0], edges[:, 1], edges[:, 2]]))), shape=(n, n))
    R = (T @ csr_matrix((w, (i, j)), shape=(n, n_col))).tocoo()
    return R.row.astype(np.int64), R.col.astype(np.int64), R.data


def _near(ref: ReferenceElement, A: np.ndarray, B: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
    """Pairs of facets whose circles about the centres meet (grown by ``tol``)."""
    nv = ref.n_vertices
    ca, cb = A[:, :nv].mean(axis=1), B[:, :nv].mean(axis=1)
    ra = np.linalg.norm(A[:, :nv] - ca[:, None], axis=2).max(axis=1)
    rb = np.linalg.norm(B[:, :nv] - cb[:, None], axis=2).max(axis=1)
    hits = cKDTree(cb).query_ball_point(ca, ra + rb.max() + tol)
    n = np.fromiter((len(h) for h in hits), int, len(hits))
    s = np.repeat(np.arange(len(A)), n)
    m = np.fromiter((j for h in hits for j in h), int, int(n.sum()))
    on = np.linalg.norm(ca[s] - cb[m], axis=1) <= ra[s] + rb[m] + tol
    return s[on], m[on]


def _pieces_line(ref: ReferenceElement, A: np.ndarray, B: np.ndarray, s: np.ndarray, m: np.ndarray, tol: float
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    a, b = A[s, 0], A[s, 1]
    L = np.linalg.norm(b - a, axis=1)
    t = (b - a) / L[:, None]
    p, q = ((B[m, i] - a) * t for i in (0, 1))
    p, q = p.sum(axis=1), q.sum(axis=1)
    lo, hi = np.maximum(np.minimum(p, q), 0.0), np.minimum(np.maximum(p, q), L)
    n = np.stack([-t[:, 1], t[:, 0]], axis=1)
    off = np.maximum(np.abs(((B[m, 0] - a) * n).sum(axis=1)), np.abs(((B[m, 1] - a) * n).sum(axis=1)))
    along = np.abs(p - q) > 0.5 * np.linalg.norm(B[m, 1] - B[m, 0], axis=1)              # not more than 60° apart
    on = np.flatnonzero((hi - lo > 1e-9 * L) & (off <= tol + 0.3 * np.maximum(hi - lo, 0.0)) & along)
    g = rule("line", 2 * ref.degree + 2)
    x = (lo[on, None] + (hi - lo)[on, None] * (g.points[:, 0] + 1.0) / 2.0)
    W = (hi - lo)[on, None] * g.weights / 2.0
    xi = 2.0 * x / L[on, None] - 1.0
    eta = 2.0 * (x - p[on, None]) / (q - p)[on, None] - 1.0
    own = np.repeat(on, len(g.weights))
    Y = np.einsum("pn,pni->pi", ref.shape(eta.reshape(-1, 1)), B[m[own]])
    X = np.einsum("pn,pni->pi", ref.shape(xi.reshape(-1, 1)), A[s[own]])
    d = np.linalg.norm(X - Y, axis=1)
    keep = d <= tol
    return X[keep], W.ravel()[keep], own[keep], xi.reshape(-1, 1)[keep], eta.reshape(-1, 1)[keep], float(d[keep].max(
        initial=0.0))


def _pieces_face(ref: ReferenceElement, A: np.ndarray, B: np.ndarray, s: np.ndarray, m: np.ndarray, tol: float
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    nv = ref.n_vertices
    V, U = A[s][:, :nv], B[m][:, :nv]
    o = V.mean(axis=1)
    n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]) if nv == 3 else np.cross(V[:, 2] - V[:, 0], V[:, 3] - V[:, 1])
    n /= np.linalg.norm(n, axis=1)[:, None]
    nm = np.cross(U[:, 1] - U[:, 0], U[:, 2] - U[:, 0]) if nv == 3 else np.cross(U[:, 2] - U[:, 0], U[:, 3] - U[:, 1])
    nm /= np.linalg.norm(nm, axis=1)[:, None]
    e = V[:, 1] - V[:, 0]
    e -= (e * n).sum(axis=1)[:, None] * n
    e /= np.linalg.norm(e, axis=1)[:, None]
    g = np.cross(n, e)
    flat = np.abs((n * nm).sum(axis=1)) > 0.5                                        # not more than 60° apart
    s, m, V, U, o, n, e, g = (v[flat] for v in (s, m, V, U, o, n, e, g))
    index = np.flatnonzero(flat)

    def plane(X: np.ndarray) -> np.ndarray:
        r = X - o[:, None]
        return np.stack([np.einsum("fvi,fi->fv", r, e), np.einsum("fvi,fi->fv", r, g)], axis=2)
    a, b = plane(V), plane(U)
    area = _signed(b)
    b = np.where((area < 0.0)[:, None, None], b[:, ::-1], b)                          # both counter-clockwise
    poly, count = clip_convex(b, a)
    size = _signed(a)
    piece = _signed(poly, count)
    on = np.flatnonzero((count >= 3) & (piece > 1e-9 * size))
    q = rule("tri", 4 if ref.cell == "quad" else 2 * ref.degree)                      # Q4 holds the product x y
    bary = np.column_stack([1.0 - q.points.sum(axis=1), q.points])
    x, W, own = [], [], []
    for i in range(1, poly.shape[1] - 1):                                             # a fan of triangles
        k = on[count[on] > i + 1]
        if not len(k):
            break
        tri = np.stack([poly[k, 0], poly[k, i], poly[k, i + 1]], axis=1)
        x.append(np.einsum("qv,fvi->fqi", bary, tri).reshape(-1, 2))
        W.append((_signed(tri)[:, None] * q.weights / q.weights.sum()).ravel())
        own.append(np.repeat(k, len(q.weights)))
    if not x:
        z = np.zeros((0, 2))
        return np.zeros((0, 3)), np.zeros(0), np.zeros(0, int), z, z, 0.0
    X2, w, f = np.concatenate(x), np.concatenate(W), np.concatenate(own)
    xi, eta = _local(ref, plane(V)[f], X2), _local(ref, plane(U)[f], X2)
    X = np.einsum("pn,pni->pi", ref.shape(xi), A[s[f]])
    Y = np.einsum("pn,pni->pi", ref.shape(eta), B[m[f]])
    d = np.linalg.norm(X - Y, axis=1)
    keep = d <= tol
    return X[keep], w[keep], index[f[keep]], xi[keep], eta[keep], float(d[keep].max(initial=0.0))


def _signed(P: np.ndarray, count: np.ndarray | None = None) -> np.ndarray:
    """Area of the polygons (n, corners, 2), counter-clockwise positive; corners behind ``count`` do not count."""
    x, y = P[..., 0] - P[:, :1, 0], P[..., 1] - P[:, :1, 1]
    c = x[:, :-1] * y[:, 1:] - x[:, 1:] * y[:, :-1]
    if count is not None:
        c = np.where(np.arange(1, P.shape[1])[None] < count[:, None], c, 0.0)
    return np.asarray(c.sum(axis=1) / 2.0)


def _local(ref: ReferenceElement, V: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Reference coordinates of plane points in the facets with plane corners ``V`` (n, corners, 2)."""
    if ref.cell == "tri":
        J = np.stack([V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]], axis=2)
        return np.asarray(np.linalg.solve(J, (x - V[:, 0])[..., None])[..., 0])
    q4 = get("Q4")
    xi = np.zeros((len(x), 2))
    for _ in range(20):
        r = np.einsum("pn,pni->pi", q4.shape(xi), V) - x
        J = np.einsum("pni,pnj->pij", V, q4.grad(xi))
        step = np.linalg.solve(J, r[..., None])[..., 0]
        xi -= step
        if np.abs(step).max(initial=0.0) < 1e-14:
            break
    return xi


@cite("sutherland_hodgman_1974")
def clip_convex(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Common part of the convex polygons ``P`` (n, p, 2) and ``Q`` (n, q, 2), pair by pair, both counter-clockwise:
    corners (n, p + q, 2) and their number (n,) (Sutherland and Hodgman)."""
    n, p, q = len(P), P.shape[1], Q.shape[1]
    size = p + q
    out = np.zeros((n, size, 2))
    out[:, :p] = P
    count = np.full(n, p)
    rows = np.arange(n)
    for i in range(q):
        a, b = Q[:, i], Q[:, (i + 1) % q]
        e = b - a
        valid = np.arange(size)[None] < count[:, None]
        nxt = np.where(np.arange(size)[None] + 1 < count[:, None], np.arange(size)[None] + 1, 0)
        side = e[:, None, 0] * (out[..., 1] - a[:, None, 1]) - e[:, None, 1] * (out[..., 0] - a[:, None, 0])
        inside = side >= 0.0
        B, sb = out[rows[:, None], nxt], side[rows[:, None], nxt]
        cross = valid & (inside != (sb >= 0.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(cross, side / (side - sb), 0.0)
        cut = out + t[..., None] * (B - out)
        both = np.stack([out, cut], axis=2).reshape(n, 2 * size, 2)                      # corner, then cut of its side
        keep = np.stack([valid & inside, cross], axis=2).reshape(n, 2 * size)
        order = np.argsort(~keep, axis=1, kind="stable")[:, :size]
        out = both[rows[:, None], order]
        count = np.minimum(keep.sum(axis=1), size)
    return out, count


def nearest_on_facets(facet: str, V: np.ndarray, P: np.ndarray, near: int = 12
                      ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Nearest point of a set of facets (nf, nodes, dim) for every point: facet, shape functions, distance, size of the
    facet. Newton on the squared distance from the best of a few starts, clamped to the facet. For a point beside the
    facets the shape functions are continued to the foot of the perpendicular: u_s = Σ N u_m then allows every rigid
    motion, while a tie to the nearest point would hold the two bodies against rotation."""
    ref = get(facet)
    centre = V[:, :ref.n_vertices].mean(axis=1)
    size = np.linalg.norm(V[:, :ref.n_vertices] - centre[:, None], axis=2).max(axis=1)
    k = min(near, len(V))
    _, cand = cKDTree(centre).query(P, k=k)
    cand = np.asarray(cand).reshape(len(P), k)
    p, f = np.repeat(P, k, axis=0), cand.ravel()
    Xf = V[f]
    start = np.vstack([ref.nodes[:ref.n_vertices].mean(axis=0), ref.nodes])
    X0 = np.einsum("sn,fni->fsi", ref.shape(start), Xf)
    xi = start[np.linalg.norm(X0 - p[:, None], axis=2).argmin(axis=1)].copy()
    for _ in range(25):
        N, dN = _shape_at(ref, xi)
        r = np.einsum("fn,fni->fi", N, Xf) - p
        T = np.einsum("fni,fnj->fij", Xf, dN)
        g = np.einsum("fij,fi->fj", T, r)
        H = np.einsum("fij,fik->fjk", T, T) + 1e-14 * np.eye(ref.dim) * size[f][:, None, None] ** 2
        step = np.linalg.solve(H, g[..., None])[..., 0]
        new = _clamp(ref.cell, xi - step)
        done = np.abs(new - xi).max(initial=0.0) < 1e-14
        xi = new
        if done:
            break
    N, _ = _shape_at(ref, xi)
    d = np.linalg.norm(np.einsum("fn,fni->fi", N, Xf) - p, axis=1).reshape(len(P), k)
    best = d.argmin(axis=1)
    row = np.arange(len(P))
    which = cand[row, best]
    at = xi.reshape(len(P), k, -1)[row, best]
    for _ in range(8):                                                                  # the foot of the perpendicular
        N, dN = _shape_at(ref, at)
        r, T = np.einsum("fn,fni->fi", N, V[which]) - P, np.einsum("fni,fnj->fij", V[which], dN)
        H = np.einsum("fij,fik->fjk", T, T) + 1e-14 * np.eye(ref.dim) * size[which][:, None, None] ** 2
        step = np.linalg.solve(H, np.einsum("fij,fi->fj", T, r)[..., None])[..., 0]
        at = at - step
        if np.abs(step).max(initial=0.0) < 1e-14:
            break
    N, _ = _shape_at(ref, at)
    return which, np.where(np.abs(N) < 1e-13, 0.0, N), d[row, best], size[which]


def arms_over(facet: str, X: np.ndarray, faces: np.ndarray, at: np.ndarray, d: np.ndarray
              ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """What a point has to move further than the place ``at`` (n, dim) of the ``faces`` (nf, k) with the nodes ``X``
    because it stands ``d`` (n, dim) beside it and turns with the face there: rows (point, node, block (dim, dim)) of

        (d · tᵅ) ∂u/∂sᵅ − (d · n) (∂u/∂sᵅ · n) tᵅ,

    tᵅ the dual tangents and n the normal of the face. With it every rigid motion of the face takes the point along."""
    dim = X.shape[1]
    size = float(np.linalg.norm(np.ptp(X[np.unique(faces)], axis=0)))
    on = np.flatnonzero(np.linalg.norm(d, axis=1) > 1e-13 * size)
    if not len(on):
        return np.zeros(0, int), np.zeros(0, int), np.zeros((0, dim, dim))
    ref = get(facet)
    which, N, _, _ = nearest_on_facets(facet, X[faces], at[on])
    xi = _where(ref, N)
    V = X[faces[which]]
    dN = _shape_at(ref, xi)[1]                                                                       # (n, k, dim − 1)
    t = np.einsum("nki,nka->nai", V, dN)
    n = np.stack([t[:, 0, 1], -t[:, 0, 0]], axis=1) if dim == 2 else np.cross(t[:, 0], t[:, 1])
    n /= np.linalg.norm(n, axis=1)[:, None]
    dual = np.einsum("nab,nbi->nai", np.linalg.inv(np.einsum("nai,nbi->nab", t, t)), t)
    side, off = np.einsum("nai,ni->na", dual, d[on]), np.einsum("ni,ni->n", n, d[on])
    B = np.einsum("na,nka->nk", side, dN)[:, :, None, None] * np.eye(dim) - np.einsum(
        "n,nka,nai,nj->nkij", off, dN, dual, n)
    k = dN.shape[1]
    return np.repeat(on, k), faces[which].ravel(), B.reshape(-1, dim, dim)


def _where(ref: ReferenceElement, N: np.ndarray) -> np.ndarray:
    """Reference coordinates (n, dim) of shape functions (n, k): they reproduce the coordinates of the nodes."""
    return np.asarray(N @ ref.nodes)


def _shape_at(ref: Any, xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions (n, nodes) and derivatives (n, nodes, dim), point i for row i."""
    return ref.shape(xi), ref.grad(xi)


def _clamp(cell: str, xi: np.ndarray) -> np.ndarray:
    if cell in ("line", "quad"):
        return np.clip(xi, -1.0, 1.0)
    x = np.maximum(xi, 0.0)                                                             # triangle x, y >= 0, x + y <= 1
    over = x.sum(axis=1) > 1.0
    t = np.clip((x[over, 1] - x[over, 0] + 1.0) / 2.0, 0.0, 1.0)
    x[over] = np.stack([1.0 - t, t], axis=1)
    return np.asarray(x)
