"""The largest value that an integral can have when a few other integrals of the same measure are known.

A measure ν ≥ 0 lives on given intervals ("parts") of a variable t ≥ 0, and G_k = ∫dν/(1 − x_kt) is known to lie
between ``low`` and ``high`` for a few points x_k ≥ 0 whose poles 1/x_k are not on a part. Whatever ν is, coefficients c
that dominate g there give a bound ::

    Σ_k c_k/(1 − x_kt) ≥ g(t) on all parts      ⇒      ∫g dν ≤ Σ_k max(c_k·low_k, c_k·high_k),

and the best ones solve a linear programme (:func:`largest_integral`). This is how the response of a structure at one
frequency bounds those at others: with the eigenvalues λ_j and the work f_j of a load on its modes, ν has the weights
f_j²/λ_j at t_j = 1/λ_j, the undamped response at s = ω² is ∫dν/(1 − st), and a damped one is another integral.

**The certificate.** The programme is solved on a grid of t. Between two points of the grid the difference D of the two
sides lies above its chord by no more than width²/8 times the largest D″ below it; cells for which that is not enough
are halved, and what is still missing at the end is added to the coefficient of x = 0, whose function is one. The
solver of the programme therefore needs no trust. Rounding is not covered beyond the margins of the caller.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

import numpy as np
import scipy.optimize as sopt

__all__ = ["largest_integral"]

_Goal = Callable[[int, np.ndarray], np.ndarray]
_Bend = Callable[[int, np.ndarray, np.ndarray], np.ndarray]


def largest_integral(x: Any, low: Any, high: Any, parts: Sequence[tuple[float, float]], goal: _Goal, bend: _Bend,
                     nodes: int = 96, rounds: int = 12) -> tuple[float, np.ndarray]:
    """(upper bound of ∫g dν, coefficients c). ``x`` (K,) with x₀ = 0; ``goal(i, t)``: g on part i; ``bend(i, a, b)``: a
    number that −g″ does not exceed on the cells [a, b] of part i."""
    x, low, high = (np.asarray(v, float) for v in (x, low, high))
    if x[0] != 0.0 or (x < 0.0).any() or not (low <= high).all():
        raise ValueError("x: the first point is 0, the others are not negative; low <= high")
    for a, b in parts:
        if not 0.0 <= a <= b or ((1.0 - x * a) * (1.0 - x * b) <= 0.0).any():
            raise ValueError("a part contains the pole of a point")
    grid = [np.unique(a + (b - a) * 0.5 * (1.0 - np.cos(np.pi * np.linspace(0, 1, nodes if b - a > 0.05 * b else 9))))
            for a, b in parts]
    A = np.vstack([1.0 / (1.0 - np.outer(t, x)) for t in grid])
    g = np.concatenate([np.asarray(goal(i, t), float) for i, t in enumerate(grid)])
    size = np.abs(A).max(axis=0)
    row = np.maximum(np.abs(g), 1e-3 * max(float(np.abs(g).max()), 1e-300))[:, None]
    B = A / size / row
    unit = max(float(np.abs(high[0])), 1e-300)
    res = sopt.linprog(np.r_[high / size, -low / size] / unit, A_ub=-np.hstack([B, -B]), b_ub=-(g / row[:, 0]),
                       bounds=(0.0, None), method="highs")
    c = np.r_[max(float(g.max()), 0.0), np.zeros(len(x) - 1)]                             # good enough without a solver
    if res.status == 0:
        c = (res.x[:len(x)] - res.x[len(x):]) / size
    c[0] += max(-_least(c, x, grid, goal, bend, 1e-5 * max(float(np.abs(g).max()), 1e-300), rounds), 0.0)
    return float(np.maximum(c * low, c * high).sum()), c


def _least(c: np.ndarray, x: np.ndarray, grid: Sequence[np.ndarray], goal: _Goal, bend: _Bend, tol: float,
           rounds: int) -> float:
    """Lower bound of Σ_k c_k/(1 − x_kt) − g(t) over all parts."""
    worst = np.inf
    for i, t in enumerate(grid):
        a, b = (t[:-1], t[1:]) if len(t) > 1 else (t, t)
        for k in range(rounds + 1):
            pa, pb = 1.0 / (1.0 - np.outer(a, x)), 1.0 / (1.0 - np.outer(b, x))
            chord = np.minimum(pa @ c - goal(i, a), pb @ c - goal(i, b))
            q = 2.0 * c * x * x
            up = np.maximum(q * pa ** 3, q * pb ** 3).sum(axis=1) + bend(i, a, b)
            least = chord - 0.125 * (b - a) ** 2 * np.maximum(up, 0.0)
            open_ = (least < -tol) & (least < chord - 0.25 * np.abs(chord))
            if k == rounds or not open_.any():
                worst = min(worst, float(least.min()))
                break
            worst = min(worst, float(least[~open_].min())) if (~open_).any() else worst
            m = 0.5 * (a[open_] + b[open_])
            a, b = np.r_[a[open_], m], np.r_[m, b[open_]]
    return worst
