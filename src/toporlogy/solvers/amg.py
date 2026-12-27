"""Conjugate gradients with algebraic multigrid (smoothed aggregation) for large elastic problems on any mesh.

A direct solver needs memory that grows like n^{4/3} in space; above some 200 000 unknowns this is more than the
matrix by a factor of fifty and more. The method here needs about twice the memory of the matrix and a number of
iterations that hardly depends on the size.

**Levels.** Nodes are gathered into aggregates of neighbours (a maximal independent set of distance two, found by many
nodes at once after Bell, Dalton and Olson). On every aggregate the coarse functions are the rigid motions; one step
of a damped Jacobi method makes them smooth (Vaněk, Mandel and Brezina). The coarse matrix is Pᵀ A P. For quadratic
elements the first coarse level is the same mesh with linear elements, which is given from outside (``first``).

**Smoother.** A Chebyshev polynomial in D⁻¹A, D the diagonal blocks of the nodes. It needs products with A only.

**Accuracy.** The iteration ends when the energy norm of the error, estimated by √(r·M⁻¹r), is below ``rtol`` times that
of the solution. The true residual is computed at the end and given back. If the wanted accuracy is not reached the
solver says so with an exception; it never gives a half-solved system back.

Rows without connections (held or eliminated unknowns, padded so that every node has the same number) stay in the matrix
with a one on the diagonal and take no part in the coarse levels.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp

from scipy.sparse.csgraph import connected_components

from toporlogy.references import cite
from toporlogy.solvers.direct import DirectSolver

__all__ = ["IterationError", "IterationReport", "SmoothedAggregation", "columns", "conjugate_gradients", "padded"]


class IterationError(RuntimeError):
    """The iteration did not reach the wanted accuracy."""

    code = "iteration"


@dataclass
class IterationReport:
    """What the iteration did: ``iterations`` (the most of all right-hand sides), ``residual`` = max ‖b − A x‖ / ‖b‖ of
    the solution, ``history`` of the estimated relative energy error (of the worst right-hand side), sizes of the
    levels, ``complexity`` = stored entries of all levels over those of the matrix, seconds for setup and iteration."""

    iterations: int
    residual: float
    history: list[float]
    levels: list[int] = field(default_factory=list)
    complexity: float = 1.0
    setup_s: float = 0.0
    solve_s: float = 0.0


@dataclass
class _Level:
    A: Any
    Dinv: Any
    top: float                                                               # upper end of the spectrum of D⁻¹A
    P: Any = None
    R: Any = None


class SmoothedAggregation:
    """Preconditioner: one symmetric V-cycle per call. ``A`` (n, n) symmetric positive definite, n a multiple of the
    ``block`` size; ``modes`` (n, m): the motions with (nearly) no energy, for elasticity the rigid motions, zero in the
    rows that are held. Unknowns that no mode moves keep a coarse function of their own.

    Parameters
    ----------
    A : sparse, or a finest level without a matrix
        The second needs ``shape``, products ``A @ x``, the blocks of the smoother ``local`` with the ``labels`` of the
        nodes, the first coarse matrix ``coarse`` and a size ``nnz``
        (:class:`toporlogy.fem.mesh.matrix_free.CellLevel`).
    first : sparse (n, n₁), optional
        Prolongation from a coarse level that is known, for example linear elements in quadratic ones.
    points : (n / block, dim), optional
        Places of the nodes. Where cells are flat or long, nodes are then gathered along the short side first.
    strength, stretch : float
        Two nodes are neighbours if |A_ij|² > strength² |A_ii| |A_jj| (norms of the blocks), and if their distance is
        at most ``stretch`` times that to the nearest neighbour.
    degree : int
        Products with A before and after the coarse correction.
    """

    @cite("vanek_1996", note="smoothed aggregation with rigid motions")
    @cite("bell_2012", note="aggregates from an independent set of distance two, found in parallel")
    @cite("adams_2003", note="polynomial smoothers for multigrid")
    def __init__(self, A: Any, modes: np.ndarray, block: int = 3, first: Any = None, points: np.ndarray | None = None,
                 strength: float = 0.02, stretch: float = 3.0, flat: float = 4.0, degree: int = 2, coarse: int = 4000,
                 max_levels: int = 12) -> None:
        t0 = time.perf_counter()
        n = A.shape[0]
        if n % block or A.shape[1] != n or len(modes) != n:
            raise ValueError(f"a square matrix with {block} unknowns per node and as many rows of modes are needed, "
                             f"got {A.shape}, {np.shape(modes)}")
        self.degree, self.levels = int(degree), []
        B, X = np.asarray(modes, float), points
        start = 0
        if hasattr(A, "coarse"):
            if first is None:
                raise ValueError("a finest level without a matrix needs the prolongation from the next one")
            level = _Level(A, _inverse_blocks(A.local, A.labels), 0.0)
            level.top = 1.05 * _largest(A, level.Dinv)
            P = first.tobsr(blocksize=(block, block))
            level.P, level.R = P, P.T.tobsr(blocksize=(block, block))
            B = _inject(P, B)
            X = None if X is None else _inject(P, np.repeat(X, block, axis=0))[::block]
            _to_rows(level)
            self.levels.append(level)
            M, first, start = _with_unit_rows(A.coarse), None, 1
        else:
            M = A.tobsr(blocksize=(block, block))
        M.sort_indices()
        for k in range(start, max_levels):
            level = _Level(M, _inverse_blocks(M, _columns(M, X, flat)), 0.0)
            level.top = 1.05 * _largest(level.A, level.Dinv)
            self.levels.append(level)
            if M.shape[0] <= coarse or k == max_levels - 1:
                break
            if k == 0 and first is not None:
                P = first.tobsr(blocksize=(block, block))
                B = _inject(P, B)
                X = None if X is None else _inject(P, np.repeat(X, block, axis=0))[::block]
            else:
                G = _node_graph(M, strength, X, stretch)
                T, Bc, lab = _tentative(M, B, G)
                if T.shape[1] >= 0.8 * M.shape[0]:                                      # nothing left to gather
                    break
                P = _smoothed(level, T, G, B, Bc)
                B = Bc
                if X is not None:
                    X = _centres(X, lab, len(B) // T.blocksize[1])
            level.P, level.R = P, P.T.tobsr(blocksize=P.blocksize[::-1])
            M = _with_unit_rows(level.R @ (M @ P))
            M.sort_indices()
            _to_rows(level)
        _to_rows(self.levels[-1])
        self.solver = DirectSolver()
        self.solver.factor(sp.triu(self.levels[-1].A, format="csr"))
        self.sizes = [lv.A.shape[0] for lv in self.levels]
        self.complexity = sum(lv.A.nnz for lv in self.levels) / max(1, self.levels[0].A.nnz)
        self.setup_s = time.perf_counter() - t0

    def __call__(self, r: np.ndarray) -> np.ndarray:
        """One cycle for r (n,) or (n, k)."""
        return self._cycle(0, r)

    def _cycle(self, i: int, b: np.ndarray) -> np.ndarray:
        lv = self.levels[i]
        if lv.P is None:
            x = np.asarray(self.solver.solve(b))
            return x.reshape(b.shape)
        x, r = self._smooth(lv, None, b)
        x = x + lv.P @ self._cycle(i + 1, lv.R @ r)
        return self._smooth(lv, x, b)[0]

    def _smooth(self, lv: _Level, x: np.ndarray | None, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Chebyshev polynomial for the part [top/12, top] of the spectrum of D⁻¹A. (x, residual); the residual is
        up to date for the start from zero only (it is needed there)."""
        hi, lo = lv.top, lv.top / 12.0
        theta, delta = (hi + lo) / 2.0, (hi - lo) / 2.0
        sigma = theta / delta
        rho = 1.0 / sigma
        zero = x is None
        r = b.copy() if x is None else b - lv.A @ x
        d = (lv.Dinv @ r) / theta
        x = d.copy() if x is None else x + d
        for _ in range(self.degree - 1):
            r -= lv.A @ d
            new = 1.0 / (2.0 * sigma - rho)
            d = new * rho * d + (2.0 * new / delta) * (lv.Dinv @ r)
            rho = new
            x += d
        if zero:
            r -= lv.A @ d
        return x, r


def padded(A: sp.csr_matrix, rows: np.ndarray, n: int, block: int) -> Any:
    """The matrix A of the unknowns ``rows`` (ascending) as part of a matrix of n unknowns with ones on the diagonal of
    the others, in square blocks (n is rounded up)."""
    n = -(-n // block) * block
    count = np.ones(n, np.int64)
    count[rows] = np.diff(A.indptr)
    ptr = np.concatenate([[0], np.cumsum(count)])
    other = np.ones(n, bool)
    other[rows] = False
    mine = np.ones(ptr[-1], bool)
    mine[ptr[:-1][other]] = False
    ind, val = np.empty(ptr[-1], np.int32 if n < 2 ** 31 else np.int64), np.empty(ptr[-1])
    ind[mine], val[mine] = rows[A.indices], A.data
    ind[~mine], val[~mine] = np.flatnonzero(other), 1.0
    return sp.csr_matrix((val, ind, ptr), shape=(n, n)).tobsr(blocksize=(block, block))


def _centres(X: np.ndarray, lab: np.ndarray, n: int) -> np.ndarray:
    """(n, dim) middle of the nodes of every aggregate."""
    on = lab >= 0
    count = np.maximum(np.bincount(lab[on], minlength=n), 1)
    return np.stack([np.bincount(lab[on], x[on], n) for x in X.T], axis=1) / count[:, None]


def _to_rows(lv: _Level) -> None:
    """Blocks are fast to multiply by each other, plain rows are fast (by 1.7) to multiply by a vector."""
    for name in ("A", "Dinv", "P", "R"):
        M = getattr(lv, name)
        if sp.issparse(M):
            M = M.tocsr()
            M.eliminate_zeros()
            setattr(lv, name, M)


def _columns(A: Any, X: np.ndarray | None, flat: float, most: int = 24) -> np.ndarray:
    """(n,) number of the smoothing block of every node. Nodes of flat cells, whose farthest neighbour is more than
    ``flat`` times as far as the nearest, are taken together with the near ones, which gives columns through the
    thickness, of at most ``most`` nodes. All other nodes are blocks of their own."""
    n = A.shape[0] // A.blocksize[0]
    if X is None:
        return np.arange(n)
    row = np.repeat(np.arange(n), np.diff(A.indptr))
    d = np.linalg.norm(X[row] - X[A.indices], axis=1)
    on = (row != A.indices) & (d > 0.0) & (np.einsum("kij,kij->k", A.data, A.data) > 0.0)
    row, col, d = row[on], A.indices[on], d[on]
    return columns(n, X, lambda: [(row, col, d)], flat, most)


def columns(n: int, X: np.ndarray, pairs: Any, flat: float, most: int = 24) -> np.ndarray:
    """:func:`_columns` for ``n`` nodes at ``X`` whose neighbours are not taken from a matrix: ``pairs()`` gives them,
    as often as it is called, in pieces (i, j, distance), each pair in one order or in both."""
    near, far = np.full(n, np.inf), np.zeros(n)
    for i, j, d in pairs():
        for a in (i, j):
            np.minimum.at(near, a, d)
            np.maximum.at(far, a, d)
    thin = far > flat * near
    if not thin.any():
        return np.arange(n)
    found = []
    for i, j, d in pairs():
        edge = thin[i] & thin[j] & (d <= 1.5 * np.minimum(near[i], near[j]))
        found.append(np.unique(i[edge].astype(np.int64) * n + j[edge]))
    code = np.unique(np.concatenate(found))
    if not len(code):
        return np.arange(n)
    _, lab = connected_components(sp.csr_matrix((np.ones(len(code)), (code // n, code % n)), shape=(n, n)),
                                  directed=False)
    size = np.bincount(lab)
    if size.max() > most:                                                      # cut long ones along their direction
        order = np.lexsort((*X.T, lab))
        first = np.concatenate([[0], np.cumsum(size)])[:-1]
        place = np.empty(n, np.int64)
        place[order] = np.arange(n) - first[lab[order]]
        lab = np.unique(lab * n + place // most, return_inverse=True)[1].ravel()
    return np.asarray(lab)


def _inverse_blocks(A: Any, lab: np.ndarray) -> Any:
    """Inverse of the blocks of A given by the node labels ``lab``, as a sparse matrix."""
    b = A.blocksize[0]
    n = A.shape[0] // b
    row = np.repeat(np.arange(n), np.diff(A.indptr))
    size = np.bincount(lab)
    order = np.argsort(lab, kind="stable")
    first = np.concatenate([[0], np.cumsum(size)])[:-1]
    place = np.empty(n, np.int64)
    place[order] = np.arange(n) - first[lab[order]]
    on = lab[row] == lab[A.indices]
    r, c, v = row[on], A.indices[on], A.data[on]
    rows, cols, vals = [], [], []
    for k in np.unique(size[size > 0]):
        blocks = np.flatnonzero(size == k)
        number = np.full(len(size), -1)
        number[blocks] = np.arange(len(blocks))
        mine = number[lab[r]] >= 0
        i, x, y = number[lab[r[mine]]], place[r[mine]], place[c[mine]]
        D = np.zeros((len(blocks), k, k, b, b))
        D[i, x, y] = v[mine]
        D = D.transpose(0, 1, 3, 2, 4).reshape(len(blocks), k * b, k * b)
        j, q = np.nonzero(np.einsum("nii->ni", D) == 0.0)
        D[j, q, q] = 1.0
        nodes = order[first[blocks][:, None] + np.arange(k)]
        dof = (b * nodes[:, :, None] + np.arange(b)).reshape(len(blocks), k * b)
        rows.append(np.repeat(dof, k * b, axis=1).ravel())
        cols.append(np.tile(dof, (1, k * b)).ravel())
        vals.append(np.linalg.inv(D).ravel())
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=A.shape)


def _largest(A: Any, Dinv: Any, steps: int = 15) -> float:
    """Largest eigenvalue of D⁻¹A by the Lanczos method in the scalar product of D (that is, from conjugate
    gradients)."""
    x = np.random.default_rng(3).normal(size=A.shape[0])
    r = A @ x                                                                 # in the range of A
    z = Dinv @ r
    rz = float(r @ z)
    p = z.copy()
    alpha, beta = [], []
    for _ in range(steps):
        if rz <= 0.0:
            break
        q = A @ p
        a = rz / float(p @ q)
        r -= a * q
        z = Dinv @ r
        new = float(r @ z)
        alpha.append(a)
        beta.append(new / rz)
        p = z + (new / rz) * p
        rz = new
    if not alpha:
        return 1.0
    m = len(alpha)
    d = np.array([1.0 / alpha[i] + (beta[i - 1] / alpha[i - 1] if i else 0.0) for i in range(m)])
    e = np.array([np.sqrt(max(beta[i], 0.0)) / alpha[i] for i in range(m - 1)])
    return float(np.linalg.eigvalsh(np.diag(d) + np.diag(e, 1) + np.diag(e, -1))[-1])


def _with_unit_rows(A: Any) -> Any:
    """A one on the diagonal of the rows that are empty (missing coarse functions)."""
    b = A.blocksize[0]
    n = A.shape[0] // b
    A.sort_indices()
    row = np.repeat(np.arange(n), np.diff(A.indptr))
    on = np.flatnonzero(row == A.indices)
    if len(on) == n:
        D = np.einsum("nii->ni", A.data[on])
        k, i = np.nonzero(D <= 0.0)
        A.data[on[k], i, i] = 1.0
        return A
    d = A.diagonal()
    return (A + sp.diags(np.where(d > 0.0, 0.0, 1.0), format="csr").tobsr(blocksize=(b, b))).tobsr(blocksize=(b, b))


def _inject(P: Any, B: np.ndarray) -> np.ndarray:
    """Values of B at the coarse unknowns: the rows of P that hold a single one."""
    C = P.tocsr()
    C.eliminate_zeros()
    single = np.flatnonzero(np.diff(C.indptr) == 1)
    col = C.indices[C.indptr[single]]
    one = np.abs(C.data[C.indptr[single]] - 1.0) < 1e-12
    out = np.zeros((P.shape[1], B.shape[1]))
    out[col[one]] = B[single[one]]
    return out


def _node_graph(A: Any, strength: float, X: np.ndarray | None, stretch: float) -> sp.csr_matrix:
    """Neighbours of every node with the square of the norm of the block, without the diagonal and weak ones. A
    neighbour is weak if its block is small, or if it is more than ``stretch`` times as far as the nearest neighbour is
    from either of the two."""
    n = A.shape[0] // A.blocksize[0]
    w = np.einsum("kij,kij->k", A.data, A.data)
    row = np.repeat(np.arange(n), np.diff(A.indptr))
    diag = np.zeros(n)
    on = row == A.indices
    diag[row[on]] = np.sqrt(w[on])
    keep = ~on & (w > max(strength, 1e-12) ** 2 * diag[row] * diag[A.indices])
    if X is not None:
        d = np.linalg.norm(X[row] - X[A.indices], axis=1)
        near = np.full(n, np.inf)
        ok = keep & (d > 0.0)
        np.minimum.at(near, row[ok], d[ok])
        keep &= d <= stretch * np.maximum(near[row], near[A.indices])
    ptr = np.concatenate([[0], np.cumsum(np.bincount(row[keep], minlength=n))])
    return sp.csr_matrix((w[keep], A.indices[keep], ptr), shape=(n, n))


def _aggregates(G: sp.csr_matrix, active: np.ndarray) -> tuple[np.ndarray, int]:
    """(n,) number of the aggregate of every node, −1 for nodes that take no part."""
    n = G.shape[0]
    starts = np.flatnonzero(np.diff(G.indptr))
    ptr, ind = G.indptr[starts], G.indices

    def up(v: np.ndarray) -> np.ndarray:                                       # largest value among the neighbours
        out = v.copy()
        if len(starts):
            out[starts] = np.maximum(v[starts], np.maximum.reduceat(v[ind], ptr))
        return out
    big = n + 1
    v = np.where(active, np.random.default_rng(5).permutation(n) + 1, 0)
    open_ = active.copy()
    while open_.any():
        root = open_ & (up(up(v)) == v)
        v[root] += big
        out = (up(up(v)) >= big) & (v < big)
        v[out] = 0
        open_ &= ~(root | out)
    root = v >= big
    lab = np.zeros(n, np.int64)
    lab[root] = np.arange(1, root.sum() + 1)
    first = up(lab)                                                            # a node has at most one root beside it
    left = np.flatnonzero(active & (first == 0))
    if len(left):                                                              # to the aggregate with the strongest tie
        row = np.repeat(np.arange(n), np.diff(G.indptr))
        w = np.where(first[ind] > 0, G.data, 0.0)
        best = np.zeros(n)
        best[starts] = np.maximum.reduceat(w, ptr)
        hit = (w > 0.0) & (w == best[row]) & (first[row] == 0)
        first[row[hit]] = first[ind[hit]]
    return first - 1, int(root.sum())


def _tentative(A: Any, B: np.ndarray, G: sp.csr_matrix) -> tuple[Any, np.ndarray, np.ndarray]:
    """Orthonormal coarse functions, one set for every aggregate of the graph ``G``, that hold the modes ``B`` exactly;
    the modes in the coarse unknowns; the aggregate of every node. Aggregates with fewer independent functions than
    modes get empty columns."""
    b, m = A.blocksize[0], B.shape[1]
    n = A.shape[0] // b
    Bn = B.reshape(n, b, m)
    active = np.abs(Bn).max(axis=(1, 2)) > 0.0
    lab, count = _aggregates(G, active)
    nodes = np.flatnonzero(lab >= 0)
    g = lab[nodes]
    N = np.zeros((count, m, m))
    np.add.at(N, g, np.einsum("nia,nib->nab", Bn[nodes], Bn[nodes]))
    size = np.sqrt(np.maximum(np.einsum("naa->na", N), 1e-300))
    lam, V = np.linalg.eigh(N / (size[:, :, None] * size[:, None, :]))
    good = lam > 1e-11 * m
    inv = np.where(good, 1.0 / np.sqrt(np.where(good, lam, 1.0)), 0.0)
    S = (V / size[:, :, None]) * inv[:, None, :]                               # Q = B S
    Q = np.einsum("nia,nab->nib", Bn[nodes], S[g])
    again = np.zeros((count, m, m))                                            # the squares above cost half the digits
    np.add.at(again, g, np.einsum("nia,nib->nab", Q, Q))
    Q = np.einsum("nia,nab->nib", Q, 1.5 * np.eye(m) - 0.5 * again[g])
    R = np.zeros((count, m, m))
    np.add.at(R, g, np.einsum("nia,nib->nab", Q, Bn[nodes]))
    # unknowns that no motion moves (the shortening of a bolt) stay as they are
    alone = np.flatnonzero(~active & (np.diff(A.indptr) > 1))
    Q = np.concatenate([Q, np.broadcast_to(np.eye(b, m), (len(alone), b, m))])
    g = np.concatenate([g, count + np.arange(len(alone))])
    order = np.argsort(np.concatenate([nodes, alone]))
    ptr = np.zeros(n + 1, np.int64)
    ptr[nodes + 1] = ptr[alone + 1] = 1
    k = count + len(alone)
    T = sp.bsr_matrix((Q[order], g[order], np.cumsum(ptr)), shape=(n * b, k * m), blocksize=(b, m))
    lab[alone] = count + np.arange(len(alone))
    return T, np.concatenate([R.reshape(count * m, m), np.zeros((len(alone) * m, m))]), lab


def _smoothed(lv: _Level, T: Any, G: sp.csr_matrix, B: np.ndarray, Bc: np.ndarray) -> Any:
    """P = (1 − ω D⁻¹A) T with ω = 4 / (3 λ_max), T with the coarse modes ``Bc``, so that P Bc = B.

    Where neighbours were left out of the graph ``G`` (flat cells), A without them is used, or the coarse matrix would
    fill up. The motions are then not held exactly any more; every row gets the smallest change that repairs this."""
    A, b, m = lv.A, T.blocksize[0], T.blocksize[1]
    n = A.shape[0] // b
    row = np.repeat(np.arange(n), np.diff(A.indptr))
    keep = np.zeros(len(row), bool)
    code = G.indptr.astype(np.int64)
    mine = np.repeat(np.arange(n), np.diff(code)) * n + G.indices
    keep = np.isin(row.astype(np.int64) * n + A.indices, mine) | (row == A.indices)
    some = bool((~keep).any())
    if some:
        ptr = np.concatenate([[0], np.cumsum(np.bincount(row[keep], minlength=n))])
        A = sp.bsr_matrix((A.data[keep], A.indices[keep], ptr), shape=A.shape)
    X = (lv.Dinv @ (A @ T).tocsr()).tobsr(blocksize=(b, m))
    P = (T - (4.0 / (3.0 * lv.top)) * X).tobsr(blocksize=(b, m))
    if not some:
        return P
    P.sort_indices()
    r = np.repeat(np.arange(n), np.diff(P.indptr))
    C = Bc.reshape(-1, m, m)
    miss = B.reshape(n, b, m) - np.asarray(P @ Bc).reshape(n, b, m)
    N = np.zeros((n, m, m))
    np.add.at(N, r, np.einsum("kai,kaj->kij", C[P.indices], C[P.indices]))
    size = np.sqrt(np.maximum(np.einsum("nii->ni", N), 1e-300))
    lam, V = np.linalg.eigh(N / (size[:, :, None] * size[:, None, :]))
    inv = np.where(lam > 1e-10, 1.0 / np.where(lam > 1e-10, lam, 1.0), 0.0)
    N = np.einsum("nij,nj,nkj->nik", V, inv, V) / (size[:, :, None] * size[:, None, :])
    P.data = P.data + np.einsum("kai,kij,klj->kal", miss[r], N[r], C[P.indices])
    return P


def conjugate_gradients(A: Any, b: np.ndarray, M: Any, rtol: float = 1e-10, max_iterations: int = 400
                        ) -> tuple[np.ndarray, IterationReport]:
    """Solve A x = b for b (n,) or (n, k) with the preconditioner ``M`` (a call r → M⁻¹ r). Every column has its own
    coefficients; the iteration ends when all of them are exact enough (module notes)."""
    t0 = time.perf_counter()
    F = np.asarray(b, float)
    F = F[:, None] if F.ndim == 1 else F
    x = np.zeros_like(F)
    size = np.linalg.norm(F, axis=0)
    on = np.flatnonzero(size > 0.0)
    history = [1.0]
    if len(on):
        r = F[:, on].copy()
        z = M(r)
        p = z.copy()
        rz = np.einsum("ij,ij->j", r, z)
        first = rz.copy()
        if not (first > 0.0).all():
            raise IterationError("the preconditioner is not positive definite: is the matrix?")
        y = np.zeros_like(r)
        for _ in range(max_iterations):
            q = A @ p
            curve = np.einsum("ij,ij->j", p, q)
            live = rz > 0.0
            if (curve[live] <= 0.0).any():
                raise IterationError("the matrix is not positive definite")
            a = np.where(live, rz / np.where(live, curve, 1.0), 0.0)
            y += a * p
            r -= a * q
            z = M(r)
            new = np.maximum(np.einsum("ij,ij->j", r, z), 0.0)
            history.append(float(np.sqrt((new / first).max())))
            if not np.isfinite(history[-1]):
                raise IterationError("the iteration broke down (numbers too large)")
            if history[-1] <= rtol:
                break
            p = z + np.where(live, new / np.where(live, rz, 1.0), 0.0) * p
            rz = new
        else:
            raise IterationError(f"{max_iterations} iterations reduced the error to {history[-1]:.1e} of the solution, "
                                 f"wanted was {rtol:.0e}: thin walls, long thin cells or a nearly incompressible "
                                 "material make this method slow; use method='direct'")
        x[:, on] = y
    res = np.linalg.norm(F - A @ x, axis=0)
    report = IterationReport(len(history) - 1, float((res[on] / size[on]).max()) if len(on) else 0.0, history,
                             list(getattr(M, "sizes", [])), float(getattr(M, "complexity", 1.0)),
                             float(getattr(M, "setup_s", 0.0)), time.perf_counter() - t0)
    return x.reshape(np.shape(b)), report
