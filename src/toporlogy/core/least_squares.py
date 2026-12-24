"""Non-negative least squares that ends in every supported version of SciPy.

``scipy.optimize.nnls`` of SciPy 1.14.1 can go round for ever when columns are nearly dependent: it reports the end of
its iterations whatever their number. The relaxation times of a Prony series that lie far beyond the time of the test
give such columns. SciPy 1.12.0 and 1.18.1 end with the same data (24 Dec 2026,
``docs/foundations/prereg/SE9_pardiso.md``). When ``nnls`` gives up, :func:`active_set` takes over: the same method of
Lawson and Hanson with one rule more, which keeps it from going round.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import nnls

__all__ = ["active_set", "nonnegative_least_squares"]


def nonnegative_least_squares(A: np.ndarray, b: np.ndarray, maxiter: int | None = None) -> np.ndarray:
    """x ≥ 0 with the least ‖A x − b‖₂. ``maxiter``: of ``nnls`` (default 100 per column)."""
    A, b = np.asarray(A, float), np.asarray(b, float).reshape(-1)
    n = 100 * A.shape[1] if maxiter is None else int(maxiter)
    try:
        return np.asarray(nnls(A, b, maxiter=n)[0])
    except RuntimeError:
        return active_set(A, b, n)


def active_set(A: np.ndarray, b: np.ndarray, maxiter: int) -> np.ndarray:
    """Free the column with the steepest descent, solve for the free columns, and give back those that would turn
    negative. A column that would itself come in with a value ≤ 0, which only rounding can cause, is barred until the
    solution has changed; so every accepted change lowers the residual, and no set of free columns comes back."""
    size = np.linalg.norm(A, axis=0)
    size[size == 0.0] = 1.0
    A = A / size
    x, free, barred = np.zeros(A.shape[1]), np.zeros(A.shape[1], bool), np.zeros(A.shape[1], bool)
    small = 10.0 * np.finfo(float).eps * max(A.shape) * float(np.linalg.norm(b))
    for _ in range(maxiter):
        w = np.where(free | barred, -np.inf, A.T @ (b - A @ x))
        j = int(np.argmax(w))
        if not w[j] > small:
            return x / size
        free[j] = True
        z = _solve(A, b, free)
        if z[j] <= 0.0:
            free[j], barred[j] = False, True
            continue
        while (z[free] <= 0.0).any():
            back = free & (z <= 0.0)
            share = np.full(len(x), np.inf)
            share[back] = x[back] / (x[back] - z[back])
            free &= share > share.min()                                    # the first one to reach zero, at least
            x = np.where(free, np.maximum(x + share.min() * (z - x), 0.0), 0.0)
            z = _solve(A, b, free)
        x, barred[:] = z, False
    raise RuntimeError("non-negative least squares: maximum number of iterations reached")


def _solve(A: np.ndarray, b: np.ndarray, free: np.ndarray) -> np.ndarray:
    z = np.zeros(A.shape[1])
    if free.any():
        z[free] = np.linalg.lstsq(A[:, free], b, rcond=None)[0]
    return z
