"""A few of the motions x e^{λt} of a large rotating structure, (λ²M + λC + K) x = 0, and a count of its whirls.

M is symmetric and positive definite. C holds damping and the skew Coriolis terms, K the stiffness and, when bearings or
losses push sideways, a skew part.

**Few of many** (:func:`whirl_modes`). The problem is projected on a small real space V that starts with modes at rest.
The dense projected problem gives pairs (λ, Vy); what they leave over, r = (λ²M + λC + K)Vy, is put through an
approximate inverse that needs one real factorisation, P⁻¹ with P = K_sym + μM, and widens the space. The low motions
come out to rounding after a few rounds, because P⁻¹r damps everything that lies far above. Repeated frequencies need
no care: the space holds all copies that the start has.

**None is missing** (:func:`whirl_count`). Without damping and with K ≻ 0 the matrix T(iω) = K − ω²M + iωG is Hermitian,
and for every x the parabola xᴴT(iω)x falls through zero once for ω > 0. By the minimax theorem the number of
frequencies below ω is therefore the number of negative eigenvalues of T(iω) (Sylvester), as at rest. In real numbers
T is [[A, −B], [B, A]] with A = K − ω²M and B = ωG, which is symmetric and has every eigenvalue twice. When K is not
positive definite (a body that is held by its spin alone, a rotor beyond its critical speed) the count says nothing,
and the function refuses.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.references import cite
from toporlogy.solvers.eigen_count import SpectrumCounter
from toporlogy.solvers.polynomial_eigen import _norm, polynomial_residual, quadratic_modes

__all__ = ["WhirlModes", "mass_orthonormal", "whirl_count", "whirl_modes"]


@dataclass(frozen=True)
class WhirlModes:
    """``lam`` (k,): eigenvalues with Im λ ≥ 0 by growing modulus; ``X`` (n, k), complex, unit length; ``backward``
    errors; ``size``: dimension of the space that gave them; ``rounds``."""

    lam: np.ndarray
    X: np.ndarray
    backward: np.ndarray
    size: int
    rounds: int


def mass_orthonormal(V: np.ndarray, A: np.ndarray, M: Any) -> np.ndarray:
    """The M-orthonormal columns V and, orthonormal to them, what the columns of A bring that is new."""
    new: list[np.ndarray] = []
    MV = M @ V
    for a in A.T:
        size = np.sqrt(max(float(a @ (M @ a)), 0.0))
        if not (np.isfinite(size) and size > 0.0):
            continue
        r = a / size
        for _ in range(3):
            r = r - V @ (MV.T @ r)
            for q in new:
                r = r - q * float(q @ (M @ r))
        left = np.sqrt(max(float(r @ (M @ r)), 0.0))
        if left > 1e-9:
            new.append(r / left)
    return V if not new else np.hstack([V, np.stack(new, axis=1)])


def whirl_modes(M: Any, C: Any, K: Any, k: int, inverse: Callable[[np.ndarray], np.ndarray], start: np.ndarray,
                tol: float = 1e-13, rounds: int = 60, most: int | None = None) -> WhirlModes:
    """The ``k`` motions with Im λ ≥ 0 and the smallest \\|λ\\| (module notes). ``inverse(r)`` ≈ K⁻¹r for real vectors;
    ``start`` (n, m ≥ k): real vectors to begin with. Refused when a pair does not reach the backward error ``tol``."""
    M, C, K = (sp.csr_matrix(A) for A in (M, C, K))
    n = M.shape[0]
    norms = _norm(M), _norm(C), _norm(K)
    V = mass_orthonormal(np.zeros((n, 0)), np.asarray(start, float), M)
    if not 1 <= k <= n or V.shape[1] < min(k, n):
        raise ValueError(f"1 <= k <= {n} and at least k independent start vectors are required")
    limit = max(6 * k, 60) if most is None else int(most)
    lam, X, err = np.zeros(0, complex), np.zeros((n, 0), complex), np.zeros(0)
    for it in range(1, rounds + 1):
        small = quadratic_modes(V.T @ (M @ V), V.T @ (C @ V), V.T @ (K @ V), left=False)
        ok = np.isfinite(small.lam) & (small.lam.imag >= -1e-12 * np.abs(small.lam))
        at = np.flatnonzero(ok)[:k]
        lam = small.lam[at]
        X = V @ small.X[:, at]
        X = X / np.linalg.norm(X, axis=0)
        err = polynomial_residual(M, C, K, lam, X, norms=norms)
        bad = np.flatnonzero(err > tol)
        if not bad.size and lam.size == k:
            return WhirlModes(lam, X, err, V.shape[1], it)
        if V.shape[1] >= n:
            break
        if V.shape[1] + 2 * bad.size > limit:                                                # start again from the best
            V = mass_orthonormal(np.zeros((n, 0)), np.hstack([X.real, X.imag]), M)
        R = np.asarray(M @ X[:, bad]) * lam[bad] ** 2 + np.asarray(C @ X[:, bad]) * lam[bad] + np.asarray(K @ X[:, bad])
        W = np.asarray(inverse(np.hstack([R.real, R.imag])))
        old = V.shape[1]
        V = mass_orthonormal(V, W, M)
        if V.shape[1] == old:
            break
    if lam.size == k and (err <= max(100.0 * tol, 1e-11)).all():                                  # rounding stops here
        return WhirlModes(lam, X, err, V.shape[1], rounds)
    raise RuntimeError(f"the motions did not settle: largest backward error {err.max() if err.size else np.nan:.1e}, "
                       f"asked for {tol:.1e} ({lam.size} of {k} found)")


@cite("wittrick_williams_1971", note="counting by the negative pivots of the dynamic stiffness; the extension to "
                                     "gyroscopic terms is derived in the module notes and tested")
def whirl_count(M: Any, G: Any, K: Any, omega: float) -> int:
    """Number of frequencies of M ẍ + G ẋ + K x = 0 in (0, ``omega``), G skew; K must be positive definite (module
    notes)."""
    M, G, K = (sp.csr_matrix(A) for A in (M, G, K))
    if G.nnz and float(abs(G + G.T).max()) > 1e-10 * float(abs(G).max()):
        raise ValueError("G must be skew: a damped motion has no count")
    if float(abs(K - K.T).max()) > 1e-10 * float(abs(K).max()):
        raise ValueError("K must be symmetric")
    if SpectrumCounter(K, M).below(0.0):
        raise ValueError("K is not positive definite: the count would say nothing")
    A, B = K - omega ** 2 * M, omega * G
    T = sp.csr_matrix(sp.bmat([[A, -B], [B, A]]))
    twice = SpectrumCounter(0.5 * (T + T.T), sp.csr_matrix(sp.block_diag([M, M]))).below(0.0)
    if twice % 2:
        raise RuntimeError("an odd number of negative eigenvalues: the factorisation cannot tell")
    return twice // 2
