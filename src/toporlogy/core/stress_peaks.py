"""How often the von Mises stress of a random vibration passes a level, and its largest value in a test.

The components σ of a stationary Gaussian stress have a von Mises stress that is not Gaussian: it is positive, and how
its high values are distributed depends on how many components take part independently. "Three times the RMS value" is
passed 0.27 % of the time when all components follow one mode, 0.0006 % when three independent ones of the same size
take part, and in both cases many times in a test of two minutes. Two exact numbers replace the rule.

With z = Wσ, WᵀW the von Mises form, the stress is |z|, z = Σ^½ w with independent normal w in r dimensions, r the rank
of the covariance. In polar coordinates w = ρd the radius is chi distributed and independent of the direction::

    P(σ_v > s) = mean over directions d of Q(r/2, s²/(2 dᵀΣd)),       Q: regularised upper incomplete gamma function.

A path leaves the ball |z| < s at the rate (Rice, Belyaev)::

    ν(s) = ∫_{|d|=1} (2π)^{−r/2} e^{−ρ²/2} ρ^{r−1} (dᵀΣd)^{−½} E[(n·ż)⁺ | z = sn] dS(d),   ρ = s/√(dᵀΣd),  n = z/|z|,

where ż for a given z is normal with a mean, because stress components that belong to modes with a phase between them
have E[z żᵀ] ≠ 0: their point runs around. Both integrals have smooth integrands and are done by a Gauss rule on the
sphere (:func:`sphere_rule`).

The largest value in the time T then stays below s with the probability F e^{−νT/F}, F = P(σ_v ≤ s): the start and
crossings that are independent. High levels fulfil that; a narrow band has clumps of crossings and a smaller largest
value, so that the estimate is on the safe side. Mean stresses are zero here.
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Any

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincc, ndtr, roots_jacobi

from toporlogy.core.random_vibration import von_mises_form
from toporlogy.references import cite

__all__ = ["StressProcess", "quadratic_exceedance", "sphere_rule"]


@lru_cache(maxsize=16)
def sphere_rule(r: int, n: int) -> tuple[np.ndarray, np.ndarray]:
    """(directions (N, r), weights (N,)) on the unit sphere of r dimensions: ``n`` equal angles around, Gauss–Jacobi
    rules of n/2 points for the other angles. The weights add up to the area. Exact for polynomials below degree n."""
    if r < 1 or n < 4 or n % 2:
        raise ValueError("a dimension r >= 1 and an even n >= 4 are required")
    if r == 1:
        return np.array([[1.0], [-1.0]]), np.ones(2)
    a = 2.0 * math.pi * (np.arange(n) + 0.5) / n
    d, w = np.column_stack([np.cos(a), np.sin(a)]), np.full(n, 2.0 * math.pi / n)
    for m in range(3, r + 1):
        t, q = roots_jacobi(n // 2, 0.5 * (m - 3), 0.5 * (m - 3))
        d = np.hstack([np.repeat(t, w.size)[:, None], np.kron(np.sqrt(1.0 - t * t)[:, None], d)])
        w = np.kron(q, w)
    d.setflags(write=False)
    w.setflags(write=False)
    return d, w


def _points(r: int) -> int:
    return {1: 4, 2: 256, 3: 64, 4: 40}.get(r, 24)


def quadratic_exceedance(values: Any, level: Any, n: int | None = None) -> np.ndarray:
    """P(√(Σ v_i ξ_i²) > ``level``) for independent standard normal ξ and the ``values`` v_i > 0 (module notes)."""
    v, s = np.asarray(values, float).reshape(-1), np.asarray(level, float)
    if not (v > 0.0).all():
        raise ValueError("positive values are required")
    d, w = sphere_rule(v.size, max(_points(v.size), 40) if n is None else n)
    size = (d * d) @ v
    x = np.maximum(s, 0.0)[..., None] ** 2 / (2.0 * size)
    return np.asarray(gammaincc(0.5 * v.size, x) @ w / w.sum())


class StressProcess:
    """A stationary Gaussian stress at a point, in Voigt components: ``covariance`` E[σσᵀ], ``rate`` E[σ̇σ̇ᵀ] and
    ``cross`` E[σσ̇ᵀ], which is antisymmetric (None: zero). ``form``: another quadratic measure than von Mises.
    ``values``: the eigenvalues v_i of its parts that are independent, σ_v² = Σ v_i ξ_i²."""

    def __init__(self, covariance: Any, rate: Any, cross: Any = None, form: Any = None) -> None:
        c = np.asarray(covariance, float)
        A = von_mises_form(len(c)) if form is None else np.asarray(form, float)
        X = np.zeros_like(c) if cross is None else np.asarray(cross, float)
        a, U = np.linalg.eigh(A)
        W = (U[:, a > 1e-12 * a[-1]] * np.sqrt(a[a > 1e-12 * a[-1]])).T
        mu, V = np.linalg.eigh(W @ c @ W.T)
        if not mu[-1] > 0.0:
            raise ValueError("a stress that does not vibrate has no peaks")
        on = mu > 1e-10 * mu[-1]
        mu, V = mu[on], V[:, on]
        back = (W.T @ V) / np.sqrt(mu)                                                               # σ → w = backᵀσ
        G = V.T @ W @ X.T @ back                                                                     # E[ż|w] = V G w
        R = V.T @ W @ np.asarray(rate, float) @ W.T @ V - G @ G.T
        d, q = sphere_rule(mu.size, _points(mu.size))
        size = (d * d) @ mu
        n = d * np.sqrt(mu) / np.sqrt(size)[:, None]
        self.values, self._size, self._weight = mu, size, q
        self._drift = np.einsum("ni,ij,nj->n", n, G, d)                                    # n·E[ż] for the radius one
        self._spread = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", n, 0.5 * (R + R.T), n), 0.0))

    @property
    def rms(self) -> float:
        """Root mean square of the von Mises stress."""
        return math.sqrt(float(self.values.sum()))

    @cite("segalman_2000", note="distribution of the von Mises stress; the formula over directions is derived here")
    def exceedance(self, level: Any) -> np.ndarray:
        """Share of the time above ``level``."""
        return quadratic_exceedance(self.values, level)

    @cite("rice_1944", note="mean number of crossings; from memory")
    @cite("belyaev_1968", note="crossings of a surface by a vector process; from memory, compared with simulations")
    def crossing_rate(self, level: Any) -> np.ndarray:
        """Mean number of crossings of ``level`` upwards in a unit of time."""
        s = np.asarray(level, float)
        rho = np.maximum(s, 0.0)[..., None] / np.sqrt(self._size)
        r, v = self.values.size, self._spread
        m = self._drift * rho
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.where(v > 0.0, m / np.where(v > 0.0, v, 1.0), 0.0)
        out = np.where(v > 0.0, v * np.exp(-0.5 * t * t) / math.sqrt(2.0 * math.pi) + m * ndtr(t), np.maximum(m, 0.0))
        p = np.exp(-0.5 * rho * rho) * rho ** (r - 1) / np.sqrt(self._size) * (2.0 * math.pi) ** (-0.5 * r)
        return np.asarray((p * out) @ self._weight)

    def largest(self, duration: float, probability: float = 0.5) -> float:
        """The level that the stress does not pass in ``duration`` ≥ 0 with ``probability`` (module notes); 0.5: the
        median of the largest value."""
        if not (duration >= 0.0 and 0.0 < probability < 1.0):
            raise ValueError("duration >= 0 and 0 < probability < 1 are required")
        want, unit, r = math.log(probability), self.rms, self.values.size

        def off(x: float) -> float:
            F = float(gammainc(0.5 * r, (x * unit) ** 2 / (2.0 * self._size)) @ self._weight / self._weight.sum())
            return math.log(F) - float(self.crossing_rate(x * unit)) * duration / F - want
        lo, hi = 1e-3, 3.0
        while off(hi) < 0.0:
            hi *= 1.5
        while off(lo) > 0.0:
            lo *= 0.1
        return unit * float(brentq(off, lo, hi, xtol=1e-12))
