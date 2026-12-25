"""Quadratic eigenproblems (λ²M + λC + K) x = 0: damping of any form, gyroscopic and circulatory terms, singular
matrices.

M, C, K are square, real or complex, and need no symmetry. The motion x e^{λt} has the natural frequency |λ|, the
damping ratio −Re λ/|λ| and grows when Re λ > 0.

**All eigenvalues of a dense problem** (:func:`quadratic_modes`), after quadeig (Hammarling, Munro & Tisseur 2013):

1. *Scaling.* λ = γμ and multiplication by δ. While τ = ‖C‖/√(‖M‖‖K‖) ≤ 1, γ = √(‖K‖/‖M‖) and δ = 2/(‖K‖ + γ‖C‖) (Fan,
   Lin & Van Dooren): the solution of the linearised problem is then as good for the quadratic one. With strong damping
   the eigenvalues fall into two groups near γ₊ = ‖C‖/‖M‖ and γ₋ = ‖K‖/‖C‖; each is computed with its own scaling.
2. *Linearisation.* The second companion form, unknowns (x, w) with w = (λM + C) x:

       [ C  −I ] [x]       [ M  0 ] [x]
       [ K   0 ] [w]  + λ  [ 0  I ] [w]  = 0 .

3. *Deflation.* With Q₂ᴴM and Q₀ᴴK upper trapezoidal of the ranks r₂ and r₀ (QR with column pivoting), n − r₀ zero
   eigenvalues split off from the second row. The lower n − r₂ equations of the first row then hold no λ: they are
   constraints, and on their null space a pencil of the order r₀ + r₂ remains, n − r₂ infinite eigenvalues less. What
   the QZ algorithm would return for these eigenvalues are numbers that look finite.
4. *Vectors* from the QZ algorithm, of the two candidates for x the one with the smaller residual.

**Some eigenvalues of a sparse problem** (:func:`quadratic_modes_near`): Arnoldi with shift σ on the vectors (x, λx).
Only Q(σ) = σ²M + σC + K is factorised, once. As in :mod:`toporlogy.solvers.eigen_count`, one run can miss copies of
repeated eigenvalues; a second one in the complement of the found subspace takes them in.

**How good is it.** Every pair has its backward error η = ‖Q(λ)x‖ / ((|λ|²‖M‖ + |λ|‖C‖ + ‖K‖)‖x‖), the relative change
of the three matrices that makes it exact, and, with left vectors, the condition number κ = (|λ|²‖M‖ + |λ|‖C‖ +
‖K‖)‖y‖‖x‖ / (|λ| |yᴴ(2λM + C)x|) (Tisseur 2000): the relative error of λ is about κη. κ grows without bound where two
eigenvalues meet in one vector (critical damping, the onset of flutter).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.references import cite
from toporlogy.solvers.eigen import ShiftError

__all__ = ["QuadraticModes", "polynomial_residual", "quadratic_modes", "quadratic_modes_near"]


@dataclass(frozen=True)
class QuadraticModes:
    """Eigenvalues ``lam`` (k,) complex, infinite ones as ``inf``, by growing modulus; right vectors ``X`` (n, k) and
    left vectors ``Y`` (yᴴQ(λ) = 0, or None) of unit length; ``backward`` error and ``condition`` (nan without left
    vectors) of every pair; ``zero`` and ``infinite``: how many were split off by the ranks of K and M; ``missed``: how
    many a first iteration had not found."""

    lam: np.ndarray
    X: np.ndarray
    Y: np.ndarray | None
    backward: np.ndarray
    condition: np.ndarray
    zero: int = 0
    infinite: int = 0
    missed: int = 0

    @property
    def natural(self) -> np.ndarray:
        """Undamped natural frequency |λ| (rad per unit of time)."""
        return np.asarray(np.abs(self.lam))

    @property
    def damped(self) -> np.ndarray:
        """Frequency Im λ of the motion."""
        return np.asarray(np.where(np.isfinite(self.lam), self.lam.imag, np.inf))

    @property
    def damping(self) -> np.ndarray:
        """Damping ratio −Re λ/|λ|, negative for a motion that grows; nan for λ = 0 and ∞."""
        with np.errstate(divide="ignore", invalid="ignore"):
            r = -self.lam.real / np.abs(self.lam)
        return np.where(np.isfinite(self.lam) & (self.lam != 0.0), r, np.nan)

    @property
    def stable(self) -> bool:
        """No eigenvalue in the right half plane beyond rounding, κη|λ|."""
        k = np.where(np.isfinite(self.condition), self.condition, 1.0)
        on = np.isfinite(self.lam)
        return bool((self.lam.real[on] <= 10.0 * (k * self.backward * np.abs(self.lam))[on]).all())


def _norm(A: Any) -> float:
    """2-norm of a dense matrix; √(‖A‖₁‖A‖∞) of a sparse one, which is at most √n above it."""
    if sp.issparse(A):
        a = abs(A)
        return math.sqrt(float(a.sum(axis=0).max()) * float(a.sum(axis=1).max())) if A.nnz else 0.0
    return float(np.linalg.norm(A, 2)) if A.size else 0.0


def _three(M: Any, C: Any, K: Any) -> tuple[Any, Any, Any]:
    out = []
    for A, name in ((M, "M"), (C, "C"), (K, "K")):
        B = sp.csr_matrix(A) if sp.issparse(A) else np.asarray(A)
        if B.ndim != 2 or B.shape[0] != B.shape[1] or not np.isfinite(B.data if sp.issparse(B) else B).all():
            raise ValueError(f"{name} must be a square matrix of finite numbers, got shape {B.shape}")
        out.append(B)
    if len({B.shape for B in out}) > 1:
        raise ValueError(f"M, C and K must be of one size, got {[B.shape for B in out]}")
    return out[0], out[1], out[2]


def polynomial_residual(M: Any, C: Any, K: Any, lam: np.ndarray, X: np.ndarray, left: bool = False,
                        norms: tuple[float, float, float] | None = None) -> np.ndarray:
    """Backward errors (k,) of the pairs (λ, x), or of (λ, y) with yᴴQ(λ) = 0 for ``left`` (module notes). For λ = ∞
    the pair belongs to M x = 0. ``norms``: those of M, C and K where they are known."""
    M, C, K = (A.conj().T if left else A for A in _three(M, C, K))
    lam = np.asarray(np.conj(lam) if left else lam, complex)
    m, c, k = (_norm(M), _norm(C), _norm(K)) if norms is None else norms
    fin = np.isfinite(lam)
    s, a = np.where(fin, lam, 0.0), np.abs(np.where(fin, lam, 0.0))
    big = a > 1.0                                                        # reversed polynomial: no overflow
    t = np.where(big, 1.0 / np.where(big, s, 1.0), s)
    MX, CX, KX = M @ X, C @ X, K @ X
    R = np.where(big, MX + t * CX + t * t * KX, t * t * MX + t * CX + KX)
    at = np.abs(t)
    size = np.where(big, m + at * c + at * at * k, at * at * m + at * c + k)
    R = np.where(fin, R, MX)
    size = np.where(fin, size, m)
    return np.asarray(np.linalg.norm(R, axis=0) / np.maximum(size * np.linalg.norm(X, axis=0), 1e-300))


def _condition(M: Any, C: Any, K: Any, lam: np.ndarray, X: np.ndarray, Y: np.ndarray,
               norms: tuple[float, float, float]) -> np.ndarray:
    m, c, k = norms
    a = np.abs(lam)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        d = np.einsum("ij,ij->j", Y.conj(), 2.0 * lam * (M @ X) + C @ X)
        out = (a * a * m + a * c + k) * np.linalg.norm(X, axis=0) * np.linalg.norm(Y, axis=0) / (a * np.abs(d))
    return np.where(np.isfinite(lam) & (a > 0.0), out, np.nan)


def _unit(X: np.ndarray) -> np.ndarray:
    return np.asarray(X / np.maximum(np.linalg.norm(X, axis=0), 1e-300))


def _rank_qr(A: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray, int]:
    """(Q, QᴴA, rank) by QR with column pivoting."""
    Q, R, p = sla.qr(A, pivoting=True)
    d = np.abs(np.diag(R))
    r = int((d > tol).sum())
    T = np.zeros_like(R)
    T[:, p] = R
    T[r:] = 0.0
    return Q, T, r


def _scaled_pencil(M: np.ndarray, C: np.ndarray, K: np.ndarray, rtol: float | None
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, int]:
    """(A, B, N, zeros, infinities): the deflated pencil A v + μ B v = 0 and the unknowns (x, w) = N v; w in the basis
    Q₀ (module notes)."""
    n = M.shape[0]
    u = n * np.finfo(float).eps if rtol is None else rtol
    Q2, T2, r2 = _rank_qr(M, u * _norm(M))
    Q0, T0, r0 = _rank_qr(K, u * _norm(K))
    C2, S = Q2.conj().T @ C, Q2.conj().T @ Q0
    A = np.block([[C2[:r2], -S[:r2, :r0]], [T0[:r0], np.zeros((r0, r0))]])
    B = np.block([[T2[:r2], np.zeros((r2, r0))], [np.zeros((r0, n)), np.eye(r0)]])
    if r2 < n:
        G = np.hstack([C2[r2:], -S[r2:, :r0]])                                      # the constraints G (x, w) = 0
        _, s, Vh = np.linalg.svd(G)
        if s[-1] <= u * max(s[0], 1e-300):
            raise np.linalg.LinAlgError("dependent constraints")
        N = Vh[n - r2:].conj().T
        return A @ N, B @ N, N, n - r0, n - r2
    return A, B, np.eye(n + r0), n - r0, 0


def _solve_scaled(M: np.ndarray, C: np.ndarray, K: np.ndarray, gamma: float, rtol: float | None
                  ) -> tuple[np.ndarray, np.ndarray, int, int]:
    """Eigenvalues and vectors with λ = γμ, the deflated ones last, and the numbers of zero and infinite ones."""
    n = M.shape[0]
    d = 2.0 / max(_norm(K) + gamma * _norm(C), gamma * gamma * _norm(M), 1e-300)
    Ms, Cs, Ks = d * gamma * gamma * M, d * gamma * C, d * K
    try:
        A, B, N, zeros, infs = _scaled_pencil(Ms, Cs, Ks, rtol)
    except np.linalg.LinAlgError:                                       # leave everything to the QZ algorithm
        I, O = np.eye(n), np.zeros((n, n))
        A, B, N, zeros, infs = np.block([[Cs, -I], [Ks, O]]), np.block([[Ms, O], [O, I]]), np.eye(2 * n), 0, 0
    (a, b), V = sla.eig(A, -B, homogeneous_eigvals=True)
    size = np.finfo(float).eps * len(a)
    inf = np.abs(b) <= size * np.maximum(np.abs(a), np.linalg.norm(B, 2))
    with np.errstate(divide="ignore", invalid="ignore"):
        mu = np.where(inf, np.inf, a / np.where(inf, 1.0, b))
    Z = N @ V
    x1, w = Z[:n], Z[n:]
    lam = np.where(inf, np.inf, gamma * np.where(inf, 0.0, mu))
    X = _unit(x1)
    small = np.linalg.norm(x1, axis=0) < 1e-3 * np.linalg.norm(w, axis=0)
    if small.any() and zeros == 0 and w.shape[0] == n:                    # x from K x = −μ w (large μ)
        Q0, _, _ = _rank_qr(Ks, n * np.finfo(float).eps * _norm(Ks))
        try:
            x2 = _unit(np.linalg.solve(Ks, Q0 @ w[:, small]))
            e1 = polynomial_residual(M, C, K, lam[small], X[:, small])
            e2 = polynomial_residual(M, C, K, lam[small], x2)
            X[:, small] = np.where(e2 < e1, x2, X[:, small])
        except np.linalg.LinAlgError:
            pass
    if zeros:                                                            # K x = 0 and M x = 0 give their vectors
        X = np.hstack([X, np.linalg.svd(K)[2][n - zeros:].conj().T])
    if infs:
        X = np.hstack([X, np.linalg.svd(M)[2][n - infs:].conj().T])
    return np.concatenate([lam, np.zeros(zeros), np.full(infs, np.inf)]), X, zeros, infs


@cite("hammarling_munro_tisseur_2013", "tisseur_meerbergen_2001",
      note="scaling, second companion form and deflation read in MIMS EPrint 2011.86; the constraints on their null "
           "space are our own form of the deflation")
@cite("tisseur_2000", note="backward error and condition number of a quadratic eigenvalue; from memory, tested")
def quadratic_modes(M: Any, C: Any, K: Any, left: bool = True, refine: bool = True, rtol: float | None = None
                    ) -> QuadraticModes:
    """All 2n eigenvalues of (λ²M + λC + K) x = 0 by dense algebra (module notes). ``refine``: one step of Newton's
    method on every finite pair that is not at rounding; ``rtol``: ranks of M and K are decided at rtol·‖·‖ (default
    n·eps). ``left``: also the left vectors, which are the right ones of the problem with the matrices Mᴴ, Cᴴ, Kᴴ."""
    M, C, K = (A.toarray() if sp.issparse(A) else A for A in _three(M, C, K))
    if not (M.any() or C.any()):
        raise ValueError("M and C are both zero: there is no eigenvalue")
    size = (_norm(M), _norm(C), _norm(K))
    lam, X, zeros, infs = _all_pairs(M, C, K, size, refine, rtol)
    Y, cond = None, np.full(lam.size, np.nan)
    if left:
        other, W, _, _ = _all_pairs(M.conj().T, C.conj().T, K.conj().T, size, refine, rtol)
        Y = _left_vectors(M, C, K, size, lam, X, np.conj(other), W)
        cond = _condition(M, C, K, lam, X, Y, size)
    return QuadraticModes(lam, X, Y, polynomial_residual(M, C, K, lam, X, norms=size), cond, zeros, infs)


def _all_pairs(M: np.ndarray, C: np.ndarray, K: np.ndarray, size: tuple[float, float, float], refine: bool,
               rtol: float | None) -> tuple[np.ndarray, np.ndarray, int, int]:
    """(λ, X, zeros, infinities) by growing modulus; ``size``: the norms of the three matrices."""
    (m, c, k), n = size, M.shape[0]
    ratio = c / math.sqrt(m * k) if m > 0.0 and k > 0.0 else math.inf
    if ratio <= 10.0 or m == 0.0 or k == 0.0:
        gamma = math.sqrt(k / m) if m > 0.0 and k > 0.0 else (k / c if k > 0.0 else c / m) if c > 0.0 else 1.0
        lam, X, zeros, infs = _solve_scaled(M, C, K, gamma if gamma > 0.0 else 1.0, rtol)
    else:                                                                # strong damping: two groups, each its scaling
        cut = math.sqrt(k / m)
        big, low = _solve_scaled(M, C, K, c / m, rtol), _solve_scaled(M, C, K, k / c, rtol)
        zeros, infs = low[2], big[3]
        ob = np.argsort(-np.abs(big[0]), kind="stable")[:n]
        ol = np.argsort(np.abs(low[0]), kind="stable")[:n]
        if np.abs(big[0][ob]).min() > cut > np.abs(low[0][ol]).max():
            lam, X = np.concatenate([low[0][ol], big[0][ob]]), np.hstack([low[1][:, ol], big[1][:, ob]])
        else:                                                            # the groups are not n and n: no split
            lam, X, zeros, infs = _solve_scaled(M, C, K, cut, rtol)
    lam, X = np.asarray(lam, complex), np.asarray(X, complex)
    if refine:
        lam, X = _newton(M, C, K, size, lam, X)
    order = np.lexsort((np.where(np.isfinite(lam), lam.imag, 0.0), np.abs(lam)))
    return lam[order], X[:, order], zeros, infs


def _newton(M: np.ndarray, C: np.ndarray, K: np.ndarray, size: tuple[float, float, float], lam: np.ndarray,
            X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """One Newton step on [Q(λ)x, xᴴx − 1] for the pairs that are not at rounding; kept where it helps."""
    n = M.shape[0]
    eta = polynomial_residual(M, C, K, lam, X, norms=size)
    lam, X = lam.copy(), X.copy()
    for i in np.flatnonzero(np.isfinite(lam) & (lam != 0.0) & (eta > 4.0 * np.finfo(float).eps)):
        s, x = lam[i], X[:, i]
        J = np.zeros((n + 1, n + 1), complex)
        J[:n, :n] = s * s * M + s * C + K
        J[:n, n], J[n, :n] = (2.0 * s * M + C) @ x, x.conj()
        scale = max(float(np.abs(J[:n, :n]).max()), 1e-300)
        J[:n] /= scale
        try:
            d = np.linalg.solve(J, np.append(-(J[:n, :n] @ x), 0.0))
        except np.linalg.LinAlgError:
            continue
        s1, x1 = s + d[n], x + d[:n]
        if not (np.isfinite(d).all() and np.linalg.norm(x1) > 0.0):
            continue
        x1 = x1 / np.linalg.norm(x1)
        if polynomial_residual(M, C, K, np.array([s1]), x1[:, None], norms=size)[0] < eta[i]:
            lam[i], X[:, i] = s1, x1
    return lam, X


def _groups(lam: np.ndarray) -> list[np.ndarray]:
    """Equal eigenvalues together; the infinite ones are one group."""
    fin = np.isfinite(lam)
    scale = float(np.abs(lam[fin]).max(initial=1.0))
    out, done = [], np.zeros(lam.size, bool)
    for i in range(lam.size):
        if not done[i]:
            same = fin & (np.abs(np.where(fin, lam, 0.0) - (lam[i] if fin[i] else 0.0)) <= 1e-8 * max(
                abs(lam[i]) if fin[i] else 0.0, 1e-8 * scale))
            g = np.flatnonzero((same if fin[i] else ~fin) & ~done)
            out.append(g)
            done[g] = True
    return out


def _biorthogonal(U: np.ndarray, D: np.ndarray) -> np.ndarray:
    """U D⁻ᴴ, so that UᴴSX = D becomes the identity; U where D is singular (one vector for two eigenvalues)."""
    return np.asarray(U @ np.linalg.inv(D).conj().T) if np.linalg.cond(D) < 1e8 else U


def _left_vectors(M: np.ndarray, C: np.ndarray, K: np.ndarray, norms: tuple[float, float, float], lam: np.ndarray,
                  X: np.ndarray, other: np.ndarray, W: np.ndarray) -> np.ndarray:
    """yᴴQ(λ) = 0 for every pair, from the pairs (``other``, ``W``) of the adjoint problem. In a group of equal
    eigenvalues the left vectors belong to the group; they are chosen biorthogonal to X with respect to 2λM + C where
    that is possible. A vector that does not fit its eigenvalue is taken from the singular vectors of Q(λ) instead."""
    n, k = X.shape
    a, b = np.isfinite(lam), np.isfinite(other)
    size = float(np.abs(lam[a]).max(initial=1.0))
    cost = np.abs(np.where(a, lam, 0.0)[:, None] - np.where(b, other, 0.0)[None, :]) / size
    cost[a[:, None] != b[None, :]] = 10.0
    _, pick = sopt.linear_sum_assignment(cost)
    Y = np.asarray(W[:, pick], complex)
    unfit = polynomial_residual(M, C, K, lam, Y, True, norms) > 1e-13
    for g in _groups(lam):
        finite = bool(a[g[0]])
        s = complex(lam[g].mean()) if finite else 0.0
        if unfit[g].any():
            Q = s * s * M + s * C + K if finite else M
            U = np.linalg.svd(Q / max(abs(s), 1.0) ** 2)[0][:, max(n - len(g), 0):]      # smallest singular values
            Y[:, g] = U if U.shape[1] == len(g) else U[:, -1:]
        if len(g) > 1:
            Y[:, g] = _biorthogonal(Y[:, g], Y[:, g].conj().T @ (
                (2.0 * s * M + C) @ X[:, g] if finite else X[:, g]))
    return _unit(Y)


# ---------------------------------------------------------------------------------------------------- sparse
def quadratic_modes_near(M: Any, C: Any, K: Any, sigma: complex, k: int = 6, left: bool = False, tol: float = 0.0
                         ) -> QuadraticModes:
    """The ``k`` eigenvalues nearest to ``sigma`` of a sparse problem (module notes). With real matrices and a real
    shift the arithmetic is real and a conjugate pair is not cut, so that k + 1 values can come back."""
    M, C, K = (sp.csc_matrix(A) for A in _three(M, C, K))
    n = M.shape[0]
    if not 1 <= k <= 2 * n - 4:
        raise ValueError(f"k must lie in [1, {2 * n - 4}], got {k}")
    real = all(np.isrealobj(A.data) for A in (M, C, K)) and complex(sigma).imag == 0.0
    s: Any = complex(sigma).real if real else complex(sigma)
    kind: Any = float if real else complex
    try:
        lu = spla.splu(sp.csc_matrix(s * s * M + s * C + K, dtype=kind))
    except RuntimeError as e:
        raise ShiftError(f"Q(σ) is singular at σ = {sigma}: the shift is an eigenvalue") from e
    size = (_norm(M), _norm(C), _norm(K))
    g = math.sqrt(size[2] / size[0]) if size[0] > 0.0 and size[2] > 0.0 else 1.0           # the vectors are (x, λx/γ)
    D, MH = sp.csr_matrix(C + s * M), sp.csr_matrix(M.conj().T)
    DH = sp.csr_matrix(D.conj().T)

    def right(z: np.ndarray) -> np.ndarray:
        """S = (A − σB)⁻¹B on (u, v): u' = −Q(σ)⁻¹(γMv + (C + σM)u), v' = (u + σu')/γ; its eigenvalues are
        1/(λ − σ)."""
        u, v = z[:n], z[n:]
        a = -lu.solve(np.asarray(g * (M @ v) + D @ u, kind))
        return np.concatenate([a, (u + s * a) / g])

    def left_of(w: np.ndarray) -> np.ndarray:
        """The left vector of Q from an eigenvector of Sᴴ, and the solution that Sᴴ needs."""
        return np.asarray(-lu.solve(np.asarray(w[:n] + np.conj(s) / g * w[n:], kind), "T" if real else "H"))

    def adjoint(z: np.ndarray) -> np.ndarray:
        q = left_of(z)
        return np.concatenate([DH @ q + z[n:] / g, g * (MH @ q)])
    lam, Z, missed = _outer(right, 2 * n, k, tol, kind)
    lam = s + 1.0 / lam
    order = np.lexsort((lam.imag, np.abs(lam)))
    lam, X = lam[order], _unit(Z[:n, order])
    Y, cond = None, np.full(lam.size, np.nan)
    if left:
        th, W, _ = _outer(adjoint, 2 * n, k, tol, kind)
        other = s + 1.0 / np.conj(th)
        L = np.column_stack([left_of(W[:, j].real) + 1j * left_of(W[:, j].imag) if real else left_of(W[:, j])
                             for j in range(W.shape[1])])
        Y = np.empty_like(X)
        for q in _groups(lam):
            on = np.argsort(np.abs(other - lam[q[0]]), kind="stable")[:len(q)]
            if len(on) < len(q) or np.abs(other[on] - lam[q[0]]).max() > 1e-6 * max(abs(lam[q[0]]), abs(s)):
                raise RuntimeError("left and right eigenvalues do not agree: ask for more, or move the shift")
            U = L[:, on]
            Y[:, q] = _biorthogonal(U, U.conj().T @ (2.0 * lam[q[0]] * (M @ X[:, q]) + C @ X[:, q]))
        Y = _unit(Y)
        cond = _condition(M, C, K, lam, X, Y, size)
    return QuadraticModes(lam, X, Y, polynomial_residual(M, C, K, lam, X, norms=size), cond, missed=missed)


def _outer(op: Any, n: int, k: int, tol: float, kind: Any) -> tuple[np.ndarray, np.ndarray, int]:
    """(θ, Z, missed): the k eigenvalues of largest modulus of an operator without symmetry, repeated ones included; a
    conjugate pair at the end is kept whole. An orthonormal basis V of the found invariant subspace is extended by what
    an iteration finds in its complement; the eigenvectors are those of VᴴSV."""
    rng = np.random.default_rng(0)

    def eigs(f: Any, m: int, eps: float) -> tuple[np.ndarray, np.ndarray]:
        L = spla.LinearOperator((n, n), matvec=f, dtype=kind)
        ncv = min(n, max(2 * m + 2, m + 20))
        while True:
            try:
                th, Z = spla.eigs(L, k=m, which="LM", v0=rng.standard_normal(n).astype(kind), tol=eps, ncv=ncv)
                return np.asarray(th), np.asarray(Z)
            except spla.ArpackNoConvergence:                       # repeated values in a complement: a larger space
                if ncv >= min(n, 200):
                    raise
                ncv = min(n, 2 * ncv)

    def basis(Z: np.ndarray, V: np.ndarray | None = None) -> np.ndarray:
        W = np.hstack([Z.real, Z.imag]) if kind is float else Z
        W = _unit(W[:, np.linalg.norm(W, axis=0) > 1e-14])
        for _ in range(2):
            W = W if V is None else W - V @ (V.conj().T @ W)
        U, size, _ = np.linalg.svd(W, full_matrices=False)
        U = U[:, size > 1e-10 * max(float(size[0]), 1e-300)]
        return np.asarray(U if V is None else np.hstack([V, U]))

    def ritz(V: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        th, W = np.linalg.eig(V.conj().T @ np.column_stack([op(v) for v in V.T]))
        big = np.argsort(-np.abs(th), kind="stable")
        m = k
        while m < len(big) and kind is float and abs(th[big[m]] - np.conj(th[big[m - 1]])) <= 1e-10 * abs(
                th[big[m]]) and abs(th[big[m]].imag) > 1e-10 * abs(th[big[m]]) and (
                np.sum(np.abs(th[big[:m]] - np.conj(th[big[m - 1]])) <= 1e-10 * abs(th[big[m]])) == 0):
            m += 1
        return th[big[:m]], V @ W[:, big[:m]]
    V = basis(eigs(op, k, tol)[1])
    th, Z = ritz(V)
    for missed in range(50):
        if V.shape[1] >= n - 2:
            return th, Z, missed

        def outside(z: np.ndarray, V: np.ndarray = V) -> np.ndarray:
            y = op(z - V @ (V.conj().T @ z))
            return np.asarray(y - V @ (V.conj().T @ y))
        t, z = eigs(outside, 1, 1e-6)
        if np.abs(t).max() <= np.abs(th).min() * (1.0 + 1e-6):
            return th, Z, missed
        V = basis(eigs(outside, 1, tol)[1], V)
        th, Z = ritz(V)
    raise RuntimeError("the iteration keeps missing eigenvalues")
