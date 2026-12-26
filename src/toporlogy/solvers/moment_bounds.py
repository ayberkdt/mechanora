"""The largest value that an integral can have when a few other integrals of the same measure are known.

A measure ν ≥ 0 lives on given intervals ("parts") of a variable t ≥ 0, and G_k = ∫dν/(1 − x_kt) is known to lie
between ``low`` and ``high`` for a few points x_k ≥ 0 whose poles 1/x_k are not on a part. Whatever ν is, coefficients c
that dominate g there give a bound ::

    Σ_k c_k/(1 − x_kt) ≥ g(t) on all parts      ⇒      ∫g dν ≤ Σ_k max(c_k·low_k, c_k·high_k),

and the best ones solve a linear programme with infinitely many conditions (:class:`MomentBounds`). This is how the
response of a structure at one frequency bounds those at others: with the eigenvalues λ_j and the work f_j of a load on
its modes, ν has the weights f_j²/λ_j at t_j = 1/λ_j, the undamped response at s = ω² is ∫dν/(1 − st), and a damped one
is another integral.

**The programme** starts with a few conditions and takes in those that its solution violates most, on a grid whose
cells are 1/200 of the distance to the next pole.

**The certificate.** Between two points of the grid the difference D of the two sides lies above its chord by no less
than −width²/8 times the largest D″; cells for which that is not enough are halved, and what is still missing at the end
is added to the coefficient of x = 0, whose function is one. The solver of the programme therefore needs no trust.
Rounding is not covered beyond the margins of the caller.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import Any

import numpy as np
import scipy.optimize as sopt

__all__ = ["MomentBounds"]

FINE = 0.005                                         #: cells of the grid over the distance to the next pole
LATER = 40                                           #: conditions remembered from one programme for the next ones

_Goal = Callable[[int, np.ndarray], np.ndarray]
_Bend = Callable[[int, np.ndarray, np.ndarray], np.ndarray]


class MomentBounds:
    """``x`` (K,) with x₀ = 0, ascending; ``parts``: intervals (a, b) of t."""

    def __init__(self, x: Any, parts: Sequence[tuple[float, float]]) -> None:
        self.x, self.solves = np.asarray(x, float), 0
        if self.x[0] != 0.0 or not (np.diff(self.x) > 0.0).all():
            raise ValueError("x: the first point is 0, the others follow in ascending order")
        poles = 1.0 / self.x[1:]
        self.grid = []
        for a, b in parts:
            if not 0.0 <= a <= b or ((1.0 - self.x * a) * (1.0 - self.x * b) <= 0.0).any():
                raise ValueError("a part contains the pole of a point")
            t = [a]
            while t[-1] < b:
                away = float(np.abs(poles - t[-1]).min()) if len(poles) else b
                t.append(t[-1] + min(FINE * away, 0.25 * (b - a)))
            t[-1] = b
            self.grid.append(np.array(t))
        self._A = 1.0 / (1.0 - np.outer(np.concatenate(self.grid), self.x))
        self._size = np.abs(self._A).max(axis=0)
        self._B = self._A / self._size
        self._later: list[int] = []                                          # conditions that earlier programmes needed
        ends = np.cumsum([len(t) for t in self.grid])
        self._first = sorted({int(i) for e, t in zip(ends, self.grid, strict=True)
                              for i in np.linspace(e - len(t), e - 1, min(len(t), 12))})

    def largest(self, low: Any, high: Any, goal: _Goal, bend: _Bend, rtol: float = 1e-6) -> tuple[float, np.ndarray]:
        """(upper bound of ∫g dν, coefficients c). ``goal(i, t)``: g on part i; ``bend(i, a, b)``: a number that −g″
        does not exceed on the cells [a, b] of part i; the conditions are met to ``rtol`` of the largest |g| before the
        certificate."""
        low, high = np.asarray(low, float), np.asarray(high, float)
        if not (low <= high).all():
            raise ValueError("low <= high is required")
        g = np.concatenate([np.asarray(goal(i, t), float) for i, t in enumerate(self.grid)])
        top, unit = max(float(np.abs(g).max()), 1e-300), max(float(np.abs(high[0])), 1e-300)
        cost = np.r_[high / self._size, -low / self._size] / unit
        c, on = np.r_[max(float(g.max()), 0.0), np.zeros(len(self.x) - 1)], sorted({*self._first, *self._later})
        for _ in range(25):
            both = self._solved(cost, self._B[on], g[on] / top)
            if both is None:
                break
            v = both[:len(self.x)] - both[len(self.x):]
            c, D = v * top / self._size, self._B @ v - g / top
            pad = np.r_[np.inf, D, np.inf]
            new = set(np.flatnonzero((-rtol > D) & (pad[:-2] >= D) & (pad[2:] >= D)).tolist()) - set(on)
            if not new:
                break
            on += sorted(new)
            self._later = [*self._later, *sorted(new)][-LATER:]
        c[0] += max(-self._least(c, goal, bend, 0.1 * rtol * top), 0.0)
        return float(np.maximum(c * low, c * high).sum()), c

    def _solved(self, cost: np.ndarray, B: np.ndarray, g: np.ndarray) -> np.ndarray | None:
        """(2K,): the least cost·z with (B, −B)z ≥ g, z ≥ 0. HiGHS gives up on some of these programmes with one set of
        tolerances and not with another."""
        for method, tol in (("highs", 1e-9), ("highs", 1e-7), ("highs-ds", 1e-7), ("highs-ipm", 1e-8)):
            res = sopt.linprog(cost, A_ub=-np.hstack([B, -B]), b_ub=-g, bounds=(0.0, 1e6), method=method,
                               options={"primal_feasibility_tolerance": tol, "dual_feasibility_tolerance": tol})
            self.solves += 1
            if res.status == 0 and res.x is not None:
                return np.asarray(res.x)
        return None

    def _least(self, c: np.ndarray, goal: _Goal, bend: _Bend, tol: float, rounds: int = 12) -> float:
        """Lower bound of Σ_k c_k/(1 − x_kt) − g(t) over all parts."""
        worst, q = np.inf, 2.0 * c * self.x ** 2
        for i, t in enumerate(self.grid):
            a, b = (t[:-1], t[1:]) if len(t) > 1 else (t, t)
            for k in range(rounds + 1):
                pa, pb = 1.0 / (1.0 - np.outer(a, self.x)), 1.0 / (1.0 - np.outer(b, self.x))
                chord = np.minimum(pa @ c - goal(i, a), pb @ c - goal(i, b))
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
