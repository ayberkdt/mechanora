"""Shock response spectrum: the largest answer of oscillators of all frequencies to one acceleration history of their
base, and the usual rules to combine the answers of several modes.

An oscillator with the natural frequency f, ω = 2πf and the damping ratio ζ = 1/(2Q) on a base with the acceleration
a(t) moves by z against it,

    z″ + 2ζω z′ + ω² z = −a ,      absolute acceleration y = a + z″ = −(ω² z + 2ζω z′) .

With p = −ζω + iω_d, ω_d = ω √(1 − ζ²), and q(t) = ∫ e^{p(t−s)} a(s) ds this is z = −Im q/ω_d, z′ = −Im(p q)/ω_d.
Between two samples a(t) is a straight line, for which the step from q_n to q_{n+1} is exact. The samples are refined
until every period has ``per_cycle`` steps, so that the largest value found is within (π/per_cycle)²/2 of the largest
one, 0.05 % for the default. The base is at rest before the first and after the last sample; the free vibration that is
left is searched over one period.

**Several modes** (:func:`combine_modes`). The spectrum gives the largest answer of each mode but not its time. The sum
of the magnitudes is an upper bound for the modes that are taken. The root of the squares is an estimate for frequencies
that lie apart. The rule of the Naval Research Laboratory adds the largest to the root of the squares of the others.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.signal import lfilter

__all__ = ["shock_spectrum", "half_sine", "combine_modes", "oscillator_history", "largest_displacement"]

PARTS = ("largest", "positive", "negative", "primary", "residual")
RULES = ("abs", "srss", "nrl")


def half_sine(amplitude: float, duration: float, dt: float) -> np.ndarray:
    """Samples of a half-sine pulse, the last one at its end (``duration`` a multiple of ``dt``)."""
    n = round(duration / dt)
    if n < 2 or abs(n * dt / duration - 1.0) > 1e-9:
        raise ValueError("the duration must be a multiple of dt, at least two steps")
    a = np.asarray(amplitude * np.sin(np.pi * np.arange(n + 1) / n))
    a[-1] = 0.0
    return a


def _weights(p: complex, T: float) -> tuple[complex, complex, complex]:
    """(e^{pT}, g₀, g₁): q_{n+1} = e^{pT} q_n + g₀ a_n + g₁ a_{n+1} for a straight line between the samples."""
    x = p * T
    if abs(x) < 0.1:                                                          # the closed forms lose digits here
        i0 = T * sum(x ** k / math.factorial(k + 1) for k in range(12))
        i1 = T * sum(x ** k / math.factorial(k + 2) for k in range(12))
    else:
        i0 = (np.exp(x) - 1.0) / p
        i1 = (i0 / T - 1.0) / p
    return complex(np.exp(x)), i0 - i1, i1


def _state(a: np.ndarray, T: float, w: float, z: float) -> tuple[np.ndarray, complex]:
    """(q at the samples, p) from rest."""
    p = complex(-z * w, w * math.sqrt(1.0 - z * z))
    e, g0, g1 = _weights(p, T)
    q, _ = lfilter([g1, g0], [1.0, -e], a.astype(complex), zi=np.array([-g1 * a[0]]))
    return np.asarray(q), p


def _absolute(q: np.ndarray, p: complex, w: float, z: float) -> np.ndarray:
    return np.asarray((w * w * q.imag + 2.0 * z * w * (p * q).imag) / p.imag)


def _check(a: Any, dt: float) -> np.ndarray:
    x = np.asarray(a, float)
    if x.ndim != 1 or x.size < 2 or not np.isfinite(x).all() or not dt > 0.0:
        raise ValueError("at least two finite samples and dt > 0 are required")
    return x


def oscillator_history(a: Any, dt: float, f: float, Q: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """(relative displacement z, absolute acceleration y) at the samples, exact for straight lines between them."""
    x, w = _check(a, dt), 2.0 * np.pi * float(f)
    if not f > 0.0 or not Q > 0.5:
        raise ValueError("f > 0 and Q > 0.5 are required")
    z = 0.0 if math.isinf(Q) else 0.5 / Q
    q, p = _state(x, dt, w, z)
    return -q.imag / p.imag, _absolute(q, p, w, z)


def shock_spectrum(a: Any, dt: float, f: Any, Q: float = 10.0, part: str = "largest",
                   per_cycle: int = 100) -> np.ndarray:
    """Largest absolute acceleration (nf,) of oscillators with the natural frequencies ``f`` and the quality ``Q`` (inf:
    no damping) for the samples ``a`` with the step ``dt``. ``part``: ``"largest"`` magnitude at any time, largest
    ``"positive"`` or ``"negative"`` value (as magnitudes), largest magnitude during the history (``"primary"``) or
    after it (``"residual"``)."""
    x, freq = _check(a, dt), np.atleast_1d(np.asarray(f, float))
    if not (freq > 0.0).all() or not Q > 0.5 or per_cycle < 10 or part not in PARTS:
        raise ValueError(f"f > 0, Q > 0.5, per_cycle >= 10 and part out of {PARTS} are required")
    z, out, t = 0.0 if math.isinf(Q) else 0.5 / Q, np.zeros(freq.size), np.arange(x.size, dtype=float)
    for i, fn in enumerate(freq):
        r, w = max(1, math.ceil(per_cycle * fn * dt)), 2.0 * np.pi * fn
        fine = x if r == 1 else np.interp(np.arange(r * (x.size - 1) + 1) / r, t, x)
        q, p = _state(fine, dt / r, w, z)
        during = _absolute(q, p, w, z)
        after = _absolute(q[-1] * np.exp(p * np.arange(per_cycle + 1) / (per_cycle * fn)), p, w, z)
        both = np.concatenate([during, after])
        out[i] = {"largest": np.abs(both), "positive": both, "negative": -both, "primary": np.abs(during),
                  "residual": np.abs(after)}[part].max()
    return np.maximum(out, 0.0)


def largest_displacement(a: Any, dt: float, f: Any, Q: float = 10.0, per_cycle: int = 100) -> np.ndarray:
    """Largest magnitude (nf,) of the relative displacement z of the oscillators of :func:`shock_spectrum`."""
    x, freq = _check(a, dt), np.atleast_1d(np.asarray(f, float))
    if not (freq > 0.0).all() or not Q > 0.5 or per_cycle < 10:
        raise ValueError("f > 0, Q > 0.5 and per_cycle >= 10 are required")
    z, out, t = 0.0 if math.isinf(Q) else 0.5 / Q, np.zeros(freq.size), np.arange(x.size, dtype=float)
    for i, fn in enumerate(freq):
        r = max(1, math.ceil(per_cycle * fn * dt))
        q, p = _state(np.interp(np.arange(r * (x.size - 1) + 1) / r, t, x), dt / r, 2.0 * np.pi * fn, z)
        after = q[-1] * np.exp(p * np.arange(per_cycle + 1) / (per_cycle * fn))
        out[i] = max(np.abs(q.imag).max(), np.abs(after.imag).max()) / p.imag
    return out


def combine_modes(peaks: Any, rule: str = "srss") -> np.ndarray:
    """Largest answer (...) from the largest answers ``peaks`` (k, ...) of k modes; ``rule``: ``"abs"``, ``"srss"`` or
    ``"nrl"`` (module notes)."""
    x = np.abs(np.asarray(peaks, float))
    if rule not in RULES or x.ndim < 1:
        raise ValueError(f"rule out of {RULES} and peaks (k, ...) are required")
    if rule == "abs":
        return np.asarray(x.sum(axis=0))
    squares = (x * x).sum(axis=0)
    if rule == "srss":
        return np.asarray(np.sqrt(squares))
    top = x.max(axis=0)
    return np.asarray(top + np.sqrt(np.maximum(squares - top * top, 0.0)))
