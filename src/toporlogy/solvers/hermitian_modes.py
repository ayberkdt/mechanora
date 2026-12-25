"""The lowest eigenvalues of K x = λ M x with complex Hermitian sparse K and M (M positive definite), counted and with
bounds: the problem of a wave in a periodic structure, solved very many times.

**Iteration.** Block Lanczos on (K − σM)⁻¹M with a shift σ below the spectrum and full orthogonalisation. A block finds
as many copies of a repeated eigenvalue as it has columns; one vector finds one. Vectors of a problem near by are a good
start.

**Count.** K − sM = L D Lᴴ, s in the gap above the last value asked for, has as many negative pivots as there are
eigenvalues below s (Sylvester). It decides whether something was missed; if so, the block is doubled. The count is
taken only if the error of the factorisation, measured on the vectors next to s, could not carry them across.

**Bounds.** With M-orthonormal Ritz vectors X, values θ and the residual R = KX − MXθ, the m eigenvalues below s lie
within ρ = ‖M^(−1/2)R‖ of the θ and, when s keeps a distance g > 2ρ from them, within ρ²/(g − ρ); the Ritz values
themselves are upper bounds. M^(−1/2) is replaced by a diagonal d with M ⪰ diag(d), which the elements provide.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.solvers.eigen import ShiftError

__all__ = ["HermitianModes", "hermitian_negative", "lowest_hermitian"]

SAFETY = 1e3             #: distance of the nearest eigenvalue over the shift that the factorisation error causes
DENSE = 120              #: up to this order all eigenvalues are computed at once
APART = 1e-5             #: relative distance that ends a group


@dataclass(frozen=True)
class HermitianModes:
    """Exactly ``lam.size`` eigenvalues lie below ``below``: ``lam`` ascending with the bounds ``lower`` and ``upper``;
    ``X`` (n, k) M-orthonormal; ``residual`` ρ ≥ ‖M^(−1/2)(KX − MXλ)‖; ``size``: dimension of the space that gave them;
    ``factorisations``."""

    lam: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    X: np.ndarray
    below: float
    residual: float
    size: int
    factorisations: int


def _ldl(A: sp.csc_matrix) -> Any:
    try:
        f = spla.splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    except RuntimeError as e:
        raise ShiftError(f"the matrix is singular: the shift is an eigenvalue ({e})") from e
    if not np.array_equal(f.perm_r, f.perm_c):
        raise ShiftError("a pivot of the diagonal is zero: the shift is an eigenvalue of a leading block")
    return f


def _solve(f: Any, B: np.ndarray) -> np.ndarray:
    return np.asarray(f.solve(np.asarray(B)))


def hermitian_negative(A: Any, near: np.ndarray | None = None, size: float | None = None) -> tuple[int, bool]:
    """(number of negative eigenvalues of the Hermitian ``A``, is that certain). ``near`` (n, q): vectors of the
    eigenvalues next to zero, ``size``: distance of these from zero, both of A x = μ M x with xᴴMx = 1; without them the
    count is given without a judgement."""
    A = sp.csc_matrix(A)
    f = _ldl(A)
    n = int(np.count_nonzero(f.U.diagonal().real < 0.0))
    if near is None or size is None or not near.size:
        return n, False
    y = np.asarray(A @ near)
    off = np.abs(np.einsum("ij,ij->j", y.conj(), near - _solve(f, y))).max()
    entries = np.einsum("ij,ij->j", np.abs(near), np.asarray(abs(A) @ np.abs(near))).max()
    return n, bool(size > SAFETY * max(float(off), float(np.finfo(float).eps * entries)))


def _orthonormal(W: np.ndarray, Q: list[np.ndarray], MQ: list[np.ndarray], M: Any, s: np.ndarray
                 ) -> tuple[np.ndarray, np.ndarray]:
    """What the columns of W bring that the M-orthonormal blocks Q do not have, M-orthonormal, and M times it; ``s``:
    roots of the diagonal of M. Directions are kept as long as they are above rounding: the corrections of vectors that
    are good to six digits are six digits smaller than these and nearly parallel, and nothing else improves them."""
    before = np.linalg.norm(s[:, None] * W, axis=0)
    for _ in range(2):
        for q, mq in zip(Q, MQ, strict=True):
            W = W - q @ (mq.conj().T @ W)
        size = np.linalg.norm(s[:, None] * W, axis=0)
        on = size > 1e-13 * before
        if not on.any():
            return W[:, :0], W[:, :0]
        Y, R, _ = sla.qr(s[:, None] * W[:, on] / size[on], mode="economic", pivoting=True)
        d = np.abs(np.diagonal(R))
        W = Y[:, :len(d)][:, d > 1e-13 * d[0]] / s[:, None]                       # M-orthogonal up to a small condition
        G = W.conj().T @ np.asarray(M @ W)
        W = sla.solve_triangular(np.linalg.cholesky(0.5 * (G + G.conj().T)).conj(), W.T, lower=True).T
        before = np.linalg.norm(s[:, None] * W, axis=0)
    return W, np.asarray(M @ W)


def _bounded(K: Any, M: Any, d: np.ndarray, theta: np.ndarray, X: np.ndarray, s: float
             ) -> tuple[np.ndarray, np.ndarray, float]:
    KX, MX = np.asarray(K @ X), np.asarray(M @ X)
    R = KX - MX * theta
    rho = math.sqrt(float((np.abs(R) ** 2 / d[:, None]).sum()))
    a = np.abs(X)
    rounding = 4.0 * np.finfo(float).eps * (np.einsum("ij,ij->j", a, np.asarray(abs(K) @ a)) + np.abs(theta))
    g = s - float(theta[-1])
    err = rho ** 2 / (g - rho) if g > 2.0 * rho else rho
    return theta - err - rounding, theta + rounding, rho


def lowest_hermitian(K: Any, M: Any, n: int, mass_below: np.ndarray, start: np.ndarray | None = None, block: int = 4,
                     rtol: float = 1e-8, most: int = 400) -> HermitianModes:
    """The ``n`` lowest eigenpairs and those that belong to the group of the last one (module notes). ``mass_below``
    (order,): a diagonal d > 0 with M ⪰ diag(d); K positive semidefinite."""
    K, M = sp.csr_matrix(K), sp.csr_matrix(M)
    N, d = K.shape[0], np.asarray(mass_below, float)
    if not 1 <= n <= N or d.shape != (N,) or not (d > 0.0).all():
        raise ValueError(f"1 <= n <= {N} and a positive mass on every unknown are required")
    if max(DENSE, 3 * n) >= N:
        lam, X = sla.eigh(K.toarray(), M.toarray())
        m = _group_end(lam, n)
        s = 0.5 * float(lam[m - 1] + lam[m]) if m < N else math.inf
        lo, hi, rho = _bounded(K, M, d, lam[:m], X[:, :m], s)
        return HermitianModes(lam[:m], lo, hi, X[:, :m], s, rho, N, 0)
    ratio = np.real(K.diagonal()) / np.real(M.diagonal())
    sigma = -1e-4 * float(np.median(ratio))
    f, used, root = _ldl(sp.csc_matrix(K - sigma * M)), 1, np.sqrt(np.real(M.diagonal()))
    rng = np.random.default_rng(0)
    while True:
        V = rng.standard_normal((N, block)) + 1j * rng.standard_normal((N, block))
        if start is not None:
            V = np.hstack([np.asarray(start), V[:, :max(block - start.shape[1], 1)]])
        W, MW = _orthonormal(V, [], [], M, root)
        Q, MQ, AQ = [W], [MW], [_solve(f, MW)]
        while True:
            W, MW = _orthonormal(AQ[-1], Q, MQ, M, root)
            if not W.shape[1]:
                break
            Q, MQ, AQ = [*Q, W], [*MQ, MW], [*AQ, _solve(f, MW)]
            size = sum(q.shape[1] for q in Q)
            if size < 2 * n + block:
                continue
            B = np.hstack(Q)
            T = np.hstack(MQ).conj().T @ np.hstack(AQ)
            nu, S = np.linalg.eigh(-0.5 * (T + T.conj().T))
            theta = sigma - 1.0 / np.minimum(nu, -1e-300)
            m = _group_end(theta, n)
            if m + 1 >= theta.size:
                continue
            X = B @ S[:, :m + 1]
            R = np.asarray(K @ X) - np.asarray(M @ X) * theta[:m + 1]
            r = np.sqrt((np.abs(R) ** 2 / d[:, None]).sum(axis=0))
            if (r[:m] <= rtol * theta[m]).all() and r[m] <= 0.02 * (theta[m] - theta[m - 1]):
                break
            if size > most:
                raise RuntimeError(f"the iteration did not settle within {most} vectors")
        X, last = X[:, :m], X[:, m:m + 1]
        H = X.conj().T @ np.asarray(K @ X)
        G = X.conj().T @ np.asarray(M @ X)
        lam, S = sla.eigh(0.5 * (H + H.conj().T), 0.5 * (G + G.conj().T))
        X = X @ S
        for share in (0.5, 0.35, 0.65, 0.2, 0.8):
            s = float(lam[-1] + share * (theta[m] - lam[-1]))
            try:
                found, certain = hermitian_negative(K - s * M, np.hstack([X[:, -1:], last]),
                                                    min(share, 1.0 - share) * float(theta[m] - lam[-1]))
            except ShiftError:
                continue
            used += 1
            if certain or found > m:
                break
        else:
            raise ShiftError(f"no certain count between {lam[-1]:.6g} and {theta[m]:.6g}")
        if found == m:
            lo, hi, rho = _bounded(K, M, d, lam, X, s)
            return HermitianModes(lam, lo, hi, X, s, rho, size, used)
        if found < m or block > 64:
            raise RuntimeError(f"{m} eigenvalues were computed below {s:.6g} and {found} are there")
        block, start = 2 * block, X


def _group_end(lam: np.ndarray, n: int) -> int:
    """Number of values up to the first gap at or after the ``n``-th."""
    wide = np.flatnonzero(APART * np.maximum(np.abs(lam[n:]), 1e-300) < np.diff(lam[n - 1:]))
    return n + int(wide[0]) if wide.size else lam.size
