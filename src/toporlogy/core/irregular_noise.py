"""Noise that is not stationary, and noise that is not Gaussian: what it does to oscillators.

**A level that rises and falls.** White noise with the one-sided density matrix S₀ (constant over the frequencies),
times I(t) ≥ 0, a line between given points, acts on oscillators q̈_i + 2ζ_iω_i q̇_i + ω_i²q_i = Σ_j P_ij w_j. With the
poles s_i = −ζ_iω_i + iω_i√(1−ζ_i²) and ξ̇_i = s_iξ_i + (Pw)_i one has q_i = Im ξ_i/ω_di, q̇_i = Im(s_iξ_i)/ω_di, and ::

    E[ξ_i ξ̄_j](t) = ½(P S₀ Pᵀ)_ij ∫₀ᵗ e^{(s_i + s̄_j)(t−τ)} I(τ) dτ,

the same with s_j for E[ξ_iξ_j]. The integrals over straight lines are done exactly: no time step, and the answer to a
burst is known at every time (:func:`modulated_covariance`). A lightly damped oscillator needs 1/(2ζω) to gather its
level; a burst that is shorter gives less than the stationary formula says. For a spectrum that is smooth over the
width of the resonances put its values at the natural frequencies.

**Blows.** Impulses at random times, n in a unit of time, with random sizes Y are white noise with S₀ = 2nE[Y²], but not
Gaussian. Campbell's theorem gives all cumulants of the answer h * blows: κ_m = n E[Y^m] ∫h^m dt. Its excess kurtosis is

    κ₄/κ₂² = (E[Y⁴]/E[Y²]²) ∫h⁴dt / (n (∫h²dt)²),

for one oscillator close to 1.5 ζω E[Y⁴]/(E[Y²]² n): with many blows in the time 1/(ζω) the answer is Gaussian whatever
the blows are, and with few it is not, however long the test takes (:func:`blow_kurtosis`).
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["blow_kurtosis", "modulated_covariance"]


def _phi(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """((e^z − 1)/z, (e^z − 1 − z)/z²), also for small z."""
    small = np.abs(z) < 0.1
    y = np.where(small, 1.0, z)
    one, two = np.zeros_like(z), np.zeros_like(z)
    term = np.ones_like(z)
    for j in range(1, 14):                                                      # Σ z^{j−1}/j!, Σ z^{j−1}/(j+1)!
        one, two = one + term / math.factorial(j), two + term / math.factorial(j + 1)
        term = term * np.where(small, z, 0.0)
    e = np.expm1(y)
    return np.where(small, one, e / y), np.where(small, two, (e - y) / (y * y))


def modulated_covariance(omega: Any, zeta: Any, participation: Any, density: Any, envelope: Any, times: Any
                         ) -> np.ndarray:
    """(times, 2k, 2k): covariance of (q, q̇) of k oscillators (module notes), at rest before the first point of
    ``envelope``. ``participation`` P (k, m); ``density`` S₀ (m, m), one-sided, or its values (k, k, m, m) for pairs of
    modes; ``envelope`` rows (time, factor of the density)."""
    w = np.asarray(omega, float).reshape(-1)
    z = np.broadcast_to(np.asarray(zeta, float), w.shape)
    P = np.asarray(participation, float).reshape(w.size, -1)
    S, table, t = np.asarray(density, float), np.asarray(envelope, float), np.asarray(times, float).reshape(-1)
    if not ((w > 0.0).all() and (z > 0.0).all() and (z < 1.0).all()):
        raise ValueError("frequencies > 0 and damping ratios between 0 and 1 are required")
    if table.ndim != 2 or table.shape[1] != 2 or len(table) < 2 or (np.diff(table[:, 0]) <= 0.0).any() or (
            table[:, 1] < 0.0).any():
        raise ValueError("envelope: rows (time, factor >= 0) with growing times")
    if (np.diff(t) < 0.0).any() or t[0] < table[0, 0]:
        raise ValueError("times must grow and not lie before the envelope")
    D = 0.5 * (np.einsum("im,ijmn,jn->ij", P, S, P) if S.ndim == 4 else P @ S @ P.T)
    wd = w * np.sqrt(1.0 - z * z)
    s = -z * w + 1j * wd
    rate = np.stack([s[:, None] + s.conj()[None, :], s[:, None] + s[None, :]])                   # (2, k, k)
    knots = np.unique(np.concatenate([table[:, 0], t]))
    level = np.interp(knots, table[:, 0], table[:, 1], right=0.0)
    after = np.where(knots >= table[-1, 0], 0.0, level)                                 # a jump to zero at the end
    J, out, k = np.zeros_like(rate), np.zeros((t.size, 2 * w.size, 2 * w.size)), w.size
    want = np.searchsorted(knots, t)
    turn = np.stack([np.ones(k), s])                                                        # q: ξ, q̇: sξ
    for n, at in enumerate(knots):
        if n:
            h = at - knots[n - 1]
            one, two = _phi(rate * h)
            a, b = after[n - 1], level[n]
            J = np.exp(rate * h) * J + h * (a * one + (b - a) * two)
        for i in np.flatnonzero(want == n):
            for p in range(2):
                for q in range(2):
                    E = turn[p][:, None] * (turn[q].conj()[None, :] * J[0])
                    F = turn[p][:, None] * (turn[q][None, :] * J[1])
                    out[i, p * k:(p + 1) * k, q * k:(q + 1) * k] = 0.5 * (E - F).real * D / np.outer(wd, wd)
    return out


@cite("campbell_1909", note="cumulants of a sum of random blows; from memory, compared with simulations")
def blow_kurtosis(omega: Any, zeta: Any, amplitude: Any, rate: float, size_kurtosis: float = 1.0) -> float:
    """Excess kurtosis of Σ_i a_i q_i when all oscillators are hit by the same blows (module notes); ``amplitude`` a_i;
    ``rate`` n; ``size_kurtosis`` E[Y⁴]/E[Y²]²: 1 for blows of one size, 3 for Gaussian sizes."""
    w = np.asarray(omega, float).reshape(-1)
    z, a = (np.broadcast_to(np.asarray(v, float), w.shape) for v in (zeta, amplitude))
    if not ((w > 0.0).all() and (z > 0.0).all() and (z < 1.0).all() and rate > 0.0 and size_kurtosis >= 1.0):
        raise ValueError("omega > 0, 0 < zeta < 1, rate > 0 and size_kurtosis >= 1 are required")
    wd = w * np.sqrt(1.0 - z * z)
    s = -z * w + 1j * wd
    c = a / (2j * wd)                                                                    # h = Σ c e^{st} + conjugate
    b, r = np.concatenate([c, c.conj()]), np.concatenate([s, s.conj()])
    two, r2 = np.multiply.outer(b, b).ravel(), np.add.outer(r, r).ravel()
    second = float(-(two / r2).sum().real)
    fourth = 0.0
    for x, y in zip(two, r2, strict=True):
        fourth -= float((x * two / (y + r2)).sum().real)
    return float(size_kurtosis * fourth / (rate * second * second))
