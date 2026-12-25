"""The largest value of a function over an interval, with a proof: no peak between the samples can be missed.

:class:`Arc` holds a complex function on many intervals at once, f(m + δ) = f₀ + f₁δ + r with |δ| ≤ h and |r| ≤ R. Sums,
products and reciprocals of arcs are arcs again (first order Taylor models), so that every formula made of them encloses
its values without a bound by hand:

    fg:   f₀g₀ + (f₀g₁ + f₁g₀)δ,  R = |f₁g₁|h² + |f₀|R_g + |g₀|R_f + h(|f₁|R_g + |g₁|R_f) + R_fR_g
    1/f:  1/f₀ − f₁δ/f₀²,  R = (R_f/|f₀| + U²/(1 − U))/|f₀|,  U = (|f₁|h + R_f)/|f₀| < 1, and ∞ otherwise.

:func:`largest_over` splits the intervals (branch and bound). The norm of a matrix f₀ + f₁δ is convex in δ, so that
its largest value lies at an end; with R it bounds the function on the whole interval. Intervals whose bound is below
the best value found are dropped, the others are halved until all bounds are within ``rtol`` of that value. The width
that is needed shrinks with the square root of the distance from the top, so that a peak costs a number of evaluations
that grows with the logarithm of 1/rtol, however sharp it is. Rounding is covered by a margin of 1e-13 of the terms, not
by directed rounding.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = ["Arc", "BandMaximum", "largest_over", "product", "spectral_norm"]

_EPS = 1e-13


@dataclass(frozen=True)
class Arc:
    """f₀ ``value``, f₁ ``slope``, R ``rest`` and the half width ``h``; arrays of one shape (…, intervals)."""

    value: Any
    slope: Any
    rest: Any
    h: Any

    @classmethod
    def variable(cls, lo: np.ndarray, hi: np.ndarray) -> Arc:
        """The variable itself on the intervals [lo, hi]."""
        m, h = 0.5 * (lo + hi), 0.5 * (hi - lo)
        return cls(m + 0.0j, np.ones(m.shape, complex), np.zeros(m.shape), h * (1.0 + 1e-15))

    @classmethod
    def constant(cls, c: Any, like: Arc) -> Arc:
        z = np.zeros(np.broadcast_shapes(np.shape(c), np.shape(like.h)))
        return cls(z + np.asarray(c, complex), z + 0.0j, z, like.h)

    @property
    def largest(self) -> np.ndarray:
        """|f| does not exceed it on the interval."""
        return np.asarray(np.abs(self.value) + np.abs(self.slope) * self.h + self.rest)

    def _lift(self, other: Any) -> Arc:
        return other if isinstance(other, Arc) else Arc.constant(other, self)

    def __add__(self, other: Any) -> Arc:
        o = self._lift(other)
        return Arc(self.value + o.value, self.slope + o.slope,
                   self.rest + o.rest + _EPS * (np.abs(self.value) + np.abs(o.value)), self.h)

    __radd__ = __add__

    def __neg__(self) -> Arc:
        return Arc(-self.value, -self.slope, self.rest, self.h)

    def __sub__(self, other: Any) -> Arc:
        return self + (-self._lift(other))

    def __rsub__(self, other: Any) -> Arc:
        return self._lift(other) + (-self)

    def __mul__(self, other: Any) -> Arc:
        if not isinstance(other, Arc):
            c = np.asarray(other)
            return Arc(c * self.value, c * self.slope, np.abs(c) * self.rest, self.h)
        f, g, h = self, other, self.h
        a, b, p, q = np.abs(f.value), np.abs(g.value), np.abs(f.slope), np.abs(g.slope)
        with np.errstate(invalid="ignore", over="ignore"):
            rest = p * q * h * h + a * g.rest + b * f.rest + h * (p * g.rest + q * f.rest) + f.rest * g.rest
        return Arc(f.value * g.value, f.value * g.slope + f.slope * g.value,
                   np.where(np.isnan(rest), np.inf, rest) + _EPS * a * b, h)

    __rmul__ = __mul__

    @property
    def inverse(self) -> Arc:
        """1/f; the rest is infinite where f may vanish."""
        a = np.abs(self.value)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            U = np.where(a > 0.0, (np.abs(self.slope) * self.h + self.rest) / a, np.inf)
            safe = np.where(a > 0.0, self.value, 1.0)
            rest = np.where(U < 1.0, (self.rest / a + U * U / np.where(U < 1.0, 1.0 - U, 1.0)) / a, np.inf)
            return Arc(1.0 / safe, -self.slope / safe ** 2, rest + _EPS / np.where(a > 0.0, a, 1.0), self.h)

    def power(self, n: int) -> Arc:
        out = Arc.constant(1.0, self)
        for _ in range(int(n)):
            out = out * self
        return out


def product(weights: np.ndarray, arcs: Arc) -> Arc:
    """Σ_i weights[..., i] f_i for arcs of shape (i, intervals) → shape (..., intervals)."""
    w = np.asarray(weights)
    return Arc(w @ arcs.value, w @ arcs.slope, np.abs(w) @ arcs.rest + _EPS * (np.abs(w) @ np.abs(arcs.value)), arcs.h)


def spectral_norm(A: np.ndarray) -> np.ndarray:
    """Largest singular value of (p, m, …) along the last axis."""
    if A.shape[0] == 1 or A.shape[1] == 1:
        return np.asarray(np.sqrt((np.abs(A) ** 2).sum(axis=(0, 1))))
    return np.asarray(np.linalg.svd(np.moveaxis(A, -1, 0), compute_uv=False)[:, 0])


@dataclass(frozen=True)
class BandMaximum:
    """The largest value lies between ``lower`` and ``upper``: ``value`` was found at ``at``, and ``lower`` is less by
    what the function leaves out there. ``evaluations`` of the function, and the interval ``between`` which holds every
    place where it can be reached."""

    value: float
    at: float
    lower: float
    upper: float
    evaluations: int
    between: tuple[float, float]


def largest_over(matrix: Callable[[np.ndarray, np.ndarray], tuple[Arc, np.ndarray]], lo: float, hi: float,
                 rtol: float = 1e-4, start: Any = (), max_intervals: int = 2_000_000) -> BandMaximum:
    """The largest spectral norm of a matrix function over [lo, hi].

    ``matrix(a, b)`` gives it on the intervals [a, b] as an :class:`Arc` of shape (p, m, intervals), and a bound
    (intervals,) of the norm of what the arc leaves out, or zero. ``start``: places near which peaks are expected; they
    save work and prove nothing. ``upper`` ≤ (1 + ``rtol``)·``value`` plus what is left out."""
    if not (math.isfinite(lo) and math.isfinite(hi) and lo < hi):
        raise ValueError("a finite interval lo < hi is required")
    x = np.asarray(start, float).reshape(-1)
    grid = np.unique(np.concatenate([np.linspace(lo, hi, 33), x[(x > lo) & (x < hi)]]))
    a, b = grid[:-1], grid[1:]
    best, place, less, spent = 0.0, lo, 0.0, 0
    kept_a, kept_b = np.zeros(0), np.zeros(0)
    top = np.zeros(0)
    while a.size:
        f, out = matrix(a, b)
        spent += a.size
        if spent > max_intervals:
            raise RuntimeError(f"no bound within {rtol:g} after {spent} evaluations: an undamped resonance?")
        n = spectral_norm(f.value)
        j = int(np.argmax(n))
        if n[j] > best:
            best, place, less = float(n[j]), float(0.5 * (a[j] + b[j])), float(np.broadcast_to(out, n.shape)[j])
        with np.errstate(invalid="ignore", over="ignore"):
            ends = np.maximum(spectral_norm(f.value - f.slope * f.h), spectral_norm(f.value + f.slope * f.h))
            rest = np.sqrt((np.asarray(f.rest) ** 2).sum(axis=(0, 1)))
            inner = np.where(np.isfinite(rest), ends + rest, np.inf)
        good, up = inner <= best * (1.0 + rtol), inner + out
        kept_a, kept_b = np.concatenate([kept_a, a[good]]), np.concatenate([kept_b, b[good]])
        top = np.concatenate([top, up[good]])
        a, b = a[~good], b[~good]
        m = 0.5 * (a + b)
        if ((m <= a) | (m >= b)).any():
            raise RuntimeError("the function has a pole in the band, to rounding: an undamped resonance?")
        a, b = np.concatenate([a, m]), np.concatenate([m, b])
    done = max(float(top.max()), best)
    where = top >= best
    between = (float(kept_a[where].min()), float(kept_b[where].max())) if where.any() else (place, place)
    return BandMaximum(best, place, max(best - less, 0.0), done, spent, between)
