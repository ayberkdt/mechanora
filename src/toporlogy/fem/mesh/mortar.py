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
N_m for the middles, α = 1/5; the equations are written for the nodes themselves in the end.

**Parts that do not face each other** are left out of both integrals. A slave node without any piece is not bound.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.reference import ReferenceElement, get
from toporlogy.references import cite

__all__ = ["clip_convex", "mortar_weights"]

_ALPHA = 0.2


@cite("wohlmuth_2000", "popp_2012", note="dual multiplier functions; change of basis for quadratic triangles")
def mortar_weights(facet: str, Xs: np.ndarray, slave: np.ndarray, Xm: np.ndarray, master: np.ndarray, tol: float
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Weights ``u[node] = Σ w u[master node]``: (slave nodes, index into them, master node, weight, largest gap).

    ``facet``: element of the facets (``L2 L3 T3 T6 Q4``); ``slave`` (ns, k) and ``master`` (nm, k): their nodes, with
    the coordinates ``Xs[slave]`` and ``Xm[master]``. Pairs farther apart than ``tol`` do not count."""
    ref = get(facet)
    A, B = Xs[slave], Xm[master]
    s, m = _near(ref, A, B, tol)
    line = ref.cell == "line"
    P, W, own, xi, eta, gap = (_pieces_line if line else _pieces_face)(ref, A, B, s, m, tol)
    if not len(W):
        raise ValueError("the two faces do not lie on each other")
    k = ref.n_nodes
    N, Nm = ref.shape(xi), ref.shape(eta)
    Nt = _positive(ref, N)
    f = s[own]                                                                    # slave facet of each point
    ns = len(slave)
    D = np.zeros((ns, k))
    Q = np.zeros((ns, k, k))
    np.add.at(D, f, W[:, None] * Nt)
    np.add.at(Q, f, W[:, None, None] * Nt[:, :, None] * Nt[:, None, :])
    covered = D.sum(axis=1)
    whole = _measure(ref, A)
    use = covered > 1e-6 * whole
    # dual functions ψ = diag(D) Q⁻¹ Ñ on what is covered; a facet that is hardly covered keeps a trace of its matrix
    small = covered < 0.05 * whole
    if small.any():
        q = rule(ref.cell, 2 * ref.degree)
        Nq = _positive(ref, ref.shape(q.points))
        full = np.einsum("q,qa,qb->ab", q.weights / q.weights.sum(), Nq, Nq)
        Q[small] += 1e-3 * covered[small][:, None, None] * full
    C = np.zeros_like(Q)
    C[use] = np.linalg.solve(Q[use], np.eye(k) * D[use][:, None, :]).transpose(0, 2, 1)
    psi = np.einsum("pab,pb->pa", C[f], Nt)
    pair = np.einsum("p,pa,pb->pab", W, psi, Nm)                                    # ∫ ψ_a N_b of each point
    row = np.repeat(slave[f], k, axis=1).ravel()
    col = np.tile(master[m[own]], (1, k)).ravel()
    nodes, r = np.unique(slave[use], return_inverse=True)
    at = np.full(int(slave.max()) + 1, -1)
    at[nodes] = np.arange(len(nodes))
    keep = at[row] >= 0
    total = np.zeros(len(nodes))
    np.add.at(total, r.ravel(), D[use].ravel())
    n_col = int(master.max()) + 1
    code = at[row[keep]] * n_col + col[keep]
    uniq, back = np.unique(code, return_inverse=True)
    w = np.bincount(back.ravel(), pair.ravel()[keep], len(uniq)) / total[uniq // n_col]
    i, j = uniq // n_col, uniq % n_col
    if ref.cell == "tri" and ref.degree == 2:
        i, j, w = _back_to_nodes(nodes, slave[use], i, j, w, n_col)
    on = np.abs(w) > 1e-14
    return nodes, i[on], j[on], w[on], gap


def _measure(ref: ReferenceElement, A: np.ndarray) -> np.ndarray:
    V = A[:, :ref.n_vertices]
    if ref.cell == "line":
        return np.asarray(np.linalg.norm(V[:, 1] - V[:, 0], axis=1))
    e, d = V[:, 1] - V[:, 0], V[:, -1] - V[:, 0]
    if ref.cell == "tri":
        return np.asarray(np.linalg.norm(np.cross(e, d), axis=1) / 2.0)
    return np.asarray(np.linalg.norm(np.cross(V[:, 2] - V[:, 0], V[:, 3] - V[:, 1]), axis=1) / 2.0)


def _positive(ref: ReferenceElement, N: np.ndarray) -> np.ndarray:
    """The changed basis of quadratic triangles, whose functions all have a positive integral."""
    if not (ref.cell == "tri" and ref.degree == 2):
        return N
    out = N.copy()
    for m, (a, b) in enumerate(((0, 1), (1, 2), (2, 0))):
        out[:, a] += _ALPHA * N[:, 3 + m]
        out[:, b] += _ALPHA * N[:, 3 + m]
    out[:, 3:] *= 1.0 - 2.0 * _ALPHA
    return out


def _back_to_nodes(nodes: np.ndarray, slave: np.ndarray, i: np.ndarray, j: np.ndarray, w: np.ndarray, n_col: int
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """From the coefficients of the changed basis to nodal values: u_m = (1 − 2α) w_m + α (u_c1 + u_c2)."""
    from scipy.sparse import csr_matrix
    n = len(nodes)
    c = np.arange(n)
    corner = np.zeros(n, bool)
    at = np.searchsorted(nodes, slave)
    corner[at[:, :3]] = True
    edges = np.concatenate([at[:, [3 + m, a, b]] for m, (a, b) in enumerate(((0, 1), (1, 2), (2, 0)))])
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
    q = rule("tri", 2 * ref.degree)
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
