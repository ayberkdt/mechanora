"""MMA building blocks (Svanberg 1987): asymptote update and the m-constraint subproblem solved through its dual.

Taken from the repository's validated 2-D drivers so the library has no dependency on them; the 2-D MMA oracle test
(tests/toporlogy/test_mma.py) reproduces the original driver to 2e-9. Added since: :func:`sharpened`, which takes over
where L-BFGS-B leaves the dual unfinished.
"""
from __future__ import annotations

from collections.abc import Callable

import numpy as np
import scipy.optimize as so

from toporlogy.references import cite

__all__ = ["finished", "mma_asymptote", "mma_multi", "sharpened"]

_ENOUGH = 1e-7                         # residual of the dual, in units of 1 + max |g|, that needs no Newton steps


@cite("svanberg_1987", note="§3; coefficients as in the mmapy port of Svanberg's 2007 MATLAB code")
def mma_asymptote(k: int, x: np.ndarray, xold1: np.ndarray, xold2: np.ndarray, low: np.ndarray | None,
                  upp: np.ndarray | None, xmin: np.ndarray, xmax: np.ndarray, asyinit: float = 0.5,
                  asydecr: float = 0.7, asyincr: float = 1.2, asymin: np.ndarray | float = 0.01,
                  asymax: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """Moving asymptotes of MMA.

    Parameters
    ----------
    k : int
        Iteration number (1-based).
    x, xold1, xold2 : numpy.ndarray
        Current design and the two previous designs.
    low, upp : numpy.ndarray or None
        Previous asymptotes (ignored for k ≤ 2).
    xmin, xmax : numpy.ndarray
        Variable bounds.
    asyinit, asydecr, asyincr, asymin, asymax : float
        Asymptote coefficients; ``asymin`` may be one per variable.

    Returns
    -------
    low, upp : numpy.ndarray
        New lower and upper asymptotes.

    Notes
    -----
    k ≤ 2: l = x − asyinit (xmax − xmin), u = x + asyinit (xmax − xmin).
    k > 2: γ = asyincr if (x − x₁)(x₁ − x₂) > 0, asydecr if < 0, 1 if = 0;
    l = x − γ (x₁ − l), u = x + γ (u − x₁), clipped to [asymin, asymax]·(xmax − xmin) from x.
    The coefficients were read from A. Deetman's Python port (GCMMA-MMA-Python, ``mmapy/mma.py``)
    of Svanberg's 2007 MATLAB code; Svanberg's 2007 notes could not be read.
    """
    dx = xmax - xmin
    if k <= 2:
        return x - asyinit * dx, x + asyinit * dx
    if low is None or upp is None:
        raise ValueError("mma_asymptote: previous asymptotes low/upp are required for k > 2")
    z = (x - xold1) * (xold1 - xold2)
    g = np.ones_like(x)
    g[z > 0] = asyincr
    g[z < 0] = asydecr
    low = x - g * (xold1 - low)
    upp = x + g * (upp - xold1)
    low = np.minimum(np.maximum(low, x - asymax * dx), x - asymin * dx)
    upp = np.maximum(np.minimum(upp, x + asymax * dx), x + asymin * dx)
    return low, upp


def _projected(lam: np.ndarray, up: np.ndarray) -> float:
    """Largest entry of the gradient ``up`` of the dual, without what would lead below λ = 0."""
    return float(np.max(np.abs(np.where(lam > 0.0, up, np.maximum(up, 0.0))))) if lam.size else 0.0


def sharpened(lam: np.ndarray, dual: Callable[[np.ndarray], tuple[float, np.ndarray]],
              bend: Callable[[np.ndarray], np.ndarray], top: float, enough: float, most: int = 60) -> np.ndarray:
    """Newton's method for the dual of a separable convex subproblem: max W(λ), λ ≥ 0, from ``lam``.

    ``dual``: −W and its gradient; ``bend``: −∂²W/∂λ², where the inner minimum moves with λ. Multipliers that are zero
    and would become negative stay, none passes ``top``, and where W has no curvature a step goes as far as that. A step
    is halved until W does not fall; the best multipliers are returned. L-BFGS-B stops short of the optimum when the
    constraints differ by orders of magnitude (one of twenty random subproblems of that kind), and the step that follows
    breaks them."""
    lam = np.clip(np.asarray(lam, float), 0.0, top)
    W, down = dual(lam)
    best, left = lam, _projected(lam, -down)
    for _ in range(most):
        if left <= enough:
            break
        on = (lam > 0.0) | (down < 0.0)
        H = bend(lam)[np.ix_(on, on)] + np.diag(np.maximum(np.abs(down[on]), 1e-300) / top)
        size = np.sqrt(np.diag(H))
        step = np.zeros_like(lam)
        step[on] = np.linalg.lstsq(H / size[:, None] / size, -down[on] / size, rcond=None)[0] / size
        share = 1.0
        while True:
            new = np.clip(lam + share * step, 0.0, top)
            Wn, dn = dual(new)
            if Wn <= W + 1e-15 * abs(W) or share < 1e-9:
                break
            share *= 0.5
        lam, W, down = new, Wn, dn
        r = _projected(lam, -down)
        if r < left:
            best, left = lam, r
    return best


def finished(lam: np.ndarray, dual: Callable[[np.ndarray], tuple[float, np.ndarray]],
             x_of: Callable[[np.ndarray], np.ndarray], P: np.ndarray, Q: np.ndarray, box: tuple[np.ndarray, ...],
             shift: np.ndarray, c: float, d: float, size: float) -> tuple[np.ndarray, float]:
    """The multipliers ``lam`` and the residual that they leave; by :func:`sharpened` if it is above 1e-7 ``size``.
    ``P``, ``Q`` (1 + m, n): the fractions of the objective and of the constraints, whose approximations are
    Σ P/(u − x) + Q/(x − l) + ``shift``; ``box``: l, u and the bounds of the step; ``c``, ``d``: price of the artificial
    variables."""
    low, upp, alpha, beta = box
    left = _projected(lam, -dual(lam)[1])
    if left <= _ENOUGH * size:
        return lam, left

    def bend(q: np.ndarray) -> np.ndarray:
        x, w = x_of(q), np.r_[1.0, q]
        free = (x > alpha) & (x < beta)
        up, dn = upp[free] - x[free], x[free] - low[free]
        J = P[1:, free] / up ** 2 - Q[1:, free] / dn ** 2
        h = 2.0 * (w @ P[:, free] / up ** 3 + w @ Q[:, free] / dn ** 3)
        return np.asarray((J / h) @ J.T + np.diag((q > c) / d))
    most = np.maximum(*(P[1:] / (upp - e) + Q[1:] / (e - low) for e in (alpha, beta))).sum(axis=1) + shift
    lam = sharpened(lam, dual, bend, c + d * max(1.0, float(most.max())), 1e-12 * size)
    return lam, _projected(lam, -dual(lam)[1])


@cite("svanberg_1987", note="MMA approximations as in topology.mma_subproblem; dual solved with L-BFGS-B")
def mma_multi(x: np.ndarray, xmin: np.ndarray, xmax: np.ndarray, low: np.ndarray, upp: np.ndarray,
              df0: np.ndarray, g: np.ndarray, dg: np.ndarray, move: float = 0.1, albefa: float = 0.1,
              raa0: float = 1e-5, c: float = 1000.0, d: float = 1.0,
              info: dict | None = None, curvature: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """MMA subproblem with m constraints g_i ≤ 0 (rows of ``dg``); returns the new design and the multipliers.

    ``info`` (optional dict) receives the dual solve's outcome: ``success``, ``message``, ``nit`` (L-BFGS-B) and
    ``residual`` = max |projected gradient| of the dual at the returned multipliers (the KKT residual of the box-
    constrained dual; 0 at the exact dual optimum). L-BFGS-B's ``success`` alone is not a convergence test here:
    measured on the two MBB runs of test_mma (249 solves, 17 Nov 2026), the 2 ``ABNORMAL_TERMINATION_IN_LNSRCH``
    stops had residual ≤ 1.14e-8, the 247 successful solves up to 4.06e-8.

    ``curvature`` (1 + m, n): least second derivatives that the approximations of the objective and of the constraints
    have at ``x``, by equal additions to both of their fractions; without it they follow from the gradient alone."""
    dx = np.maximum(xmax - xmin, 1e-5)
    alpha = np.maximum(np.maximum(low + albefa * (x - low), x - move * (xmax - xmin)), xmin)
    beta = np.minimum(np.minimum(upp - albefa * (upp - x), x + move * (xmax - xmin)), xmax)
    ux, xl = upp - x, x - low

    def pq(df: np.ndarray, least: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
        p_, q_ = np.maximum(df, 0.0), np.maximum(-df, 0.0)
        e = 0.001 * (p_ + q_) + raa0 / dx
        if least is not None:                                  # f'' = 2 (p + e)/(u − x) + 2 (q + e)/(x − l)
            e = np.maximum(e, (0.5 * least - p_ / ux - q_ / xl) / (1.0 / ux + 1.0 / xl))
        return (p_ + e) * ux ** 2, (q_ + e) * xl ** 2

    p0, q0 = pq(df0, None if curvature is None else curvature[0])
    pi, qi = pq(np.atleast_2d(dg), None if curvature is None else curvature[1:])
    b = np.sum(pi / ux + qi / xl, axis=1) - np.atleast_1d(g)

    def x_of(lam: np.ndarray) -> np.ndarray:
        P, Q = p0 + lam @ pi, q0 + lam @ qi
        sP, sQ = np.sqrt(P), np.sqrt(Q)
        return np.clip((low * sP + upp * sQ) / (sP + sQ), alpha, beta)

    def neg_dual(lam: np.ndarray) -> tuple[float, np.ndarray]:
        xx = x_of(lam)
        gi = np.sum(pi / (upp - xx) + qi / (xx - low), axis=1) - b
        y = np.maximum(0.0, (lam - c) / d)
        W = float(np.sum(p0 / (upp - xx) + q0 / (xx - low)) + lam @ (gi - y) + np.sum(c * y + 0.5 * d * y * y))
        return -W, -(gi - y)

    m = pi.shape[0]
    res = so.minimize(neg_dual, np.zeros(m), jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * m,
                      options={"maxiter": 500, "ftol": 1e-15, "gtol": 1e-12})
    lam, left = finished(np.asarray(res.x, float), neg_dual, x_of, np.vstack([p0, pi]), np.vstack([q0, qi]),
                         (low, upp, alpha, beta), -b, c, d, 1.0 + float(np.max(np.abs(g))))
    if info is not None:
        info.update(success=bool(res.success), message=str(res.message), nit=int(getattr(res, "nit", -1)),
                    residual=left)
    return x_of(lam), lam
