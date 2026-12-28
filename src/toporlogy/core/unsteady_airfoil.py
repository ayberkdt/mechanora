"""Air on a thin airfoil that moves or meets a gust: how the lift lags behind.

**What lags.** The lift of an airfoil depends on the vortices that it has shed. For a flat plate of the chord 2b in a
stream U that cannot be compressed, with small angles and flow that follows the plate, the whole past is in one
function. In a harmonic motion it is Theodorsen's C, a factor on the part of the lift that comes from circulation; with
the reduced Laplace variable s = p b/U (s = ik at the reduced frequency k = ωb/U)

    C(s) = K₁(s) / (K₀(s) + K₁(s)) ,        C(0) = 1 ,   C(∞) = ½ ,

K_n: modified Bessel functions. This is the function H₁⁽²⁾/(H₁⁽²⁾ + iH₀⁽²⁾) of k for motions e^{+iωt}, and it holds
for growing and falling motions as well, with a cut along the negative real axis. After a sudden change of the angle the
lift follows Wagner's function φ(τ), L{φ} = C(s)/s, τ = Ut/b counted in half chords. An airfoil that enters a gust
with a sharp edge has the lift of Küssner's function ψ, and in a gust that varies as a sine Sears' function S,

    S(s) = 1 / (s (K₀(s) + K₁(s)))   (gust referred to the middle of the chord),   L{ψ} = e^{−s} S(s)/s

(τ = 0 when the front reaches the leading edge; the Wronskian I₀K₁ + I₁K₀ = 1/s turns the usual form with Bessel
functions into this one).

**As a sum of decays.** Closing the path of the inverse transform around the cut gives

    φ(τ) = 1 − ∫₀^∞ w(x) e^{−xτ} dx ,   w = 1 / (x² [(K₀ − K₁)² + π²(I₀ + I₁)²]) > 0 ,   ∫w = ½ ,
    ψ(τ) = 1 − ∫₀^∞ w_K(x) e^{−xτ} dx ,   w_K = eˣ (I₀ + I₁) w > 0 ,   ∫w_K = 1 .

Both weights are positive. So sums of a few decays with positive weights (:func:`wagner_lags`, :func:`kussner_lags`)
come as close as one wants, and each is stable, causal and rises steadily, whatever the number of terms:

    C(s) ≈ 1 − Σ_j w_j s/(s + x_j) .

The decay rates are spread evenly in ln x between two ends that make the largest error small; the weights are the
positive ones that fit C(ik) best over 10⁻⁵ ≤ k ≤ 10³. ``error`` is the largest one there: 1.3 % with 2 terms, 0.03 %
with 8 for the motion, 6 % and 0.5 % for the gust, whose lift begins with a vertical tangent.

**Gusts.** :func:`one_minus_cosine` is a single gust; :func:`dryden` and :func:`von_karman` are the two usual spectra of
the vertical speed in turbulence, one-sided over ω with ∫₀^∞ Φ dω = σ². They describe steady, even turbulence that the
aircraft crosses before it changes.

Checks: ``docs/foundations/prereg/FD_E01_section.md``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import cache
from typing import Any

import numpy as np
from scipy.optimize import nnls
from scipy.special import ive, kve

from toporlogy.references import cite

__all__ = ["LagTerms", "dryden", "kussner", "kussner_lags", "one_minus_cosine", "sears", "theodorsen", "von_karman",
           "wagner", "wagner_lags"]

# ends of the decay rates by the number of terms, found by making the largest error small
_ENDS = {"wagner": {2: (0.04978, 0.3168), 4: (0.01021, 0.5148), 6: (0.00215, 0.7043), 8: (0.001361, 1.674),
                    10: (4.881e-4, 1.38), 12: (2.221e-4, 1.378), 16: (4.095e-5, 1.731)},
         "kussner": {2: (0.1728, 3.375), 4: (0.0828, 26.65), 6: (0.04006, 368.2), 8: (0.01085, 508.5),
                     10: (0.003886, 1029.0), 12: (0.005535, 1535.0), 16: (0.001443, 5651.0)}}


def _plane(s: Any) -> np.ndarray:
    z = np.asarray(s, complex)
    if ((z.imag == 0.0) & (z.real < 0.0)).any():
        raise ValueError("s lies on the negative real axis, where the function has a cut")
    return z


@cite("theodorsen_1935", note="the function; here with K0 and K1, checked against Hankel functions")
def theodorsen(s: Any) -> np.ndarray:
    """C(s) for the reduced Laplace variable ``s`` = p b/U, 1j · k in a harmonic motion (module notes)."""
    z = _plane(s)
    with np.errstate(divide="ignore", invalid="ignore"):
        k0, k1 = kve(0, z), kve(1, z)
        out = k1 / (k0 + k1)
    return np.asarray(np.where(z == 0.0, 1.0, out))


@cite("sears_1941", note="lift in a gust that varies as a sine; the short form is derived in the module notes")
def sears(s: Any) -> np.ndarray:
    """S(s) of a gust referred to the middle of the chord (module notes)."""
    z = _plane(s)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        out = np.exp(z) / (z * (kve(0, z) + kve(1, z)))
    return np.asarray(np.where(z == 0.0, 1.0, out))


@cache
def _weights() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """x on an even grid in ln x, and w(x) dx, w_K(x) dx there; the trapezoidal rule is exact to rounding for them."""
    h = 0.02
    x = np.exp(np.arange(-46.0, 46.0, h))
    z = np.minimum(x, 1e6)                                          # behind it the first term, 2/sqrt(2 pi x), is exact
    i, k = (ive(0, z) + ive(1, z)) * np.sqrt(z / x), kve(0, z) - kve(1, z)
    with np.errstate(under="ignore"):
        q = x * h / (x * x * (np.exp(-4.0 * x) * k * k + np.pi ** 2 * i * i))
        return x, np.exp(-2.0 * x) * q, i * q


def _left(tau: Any, which: int) -> np.ndarray:
    t = np.asarray(tau, float)
    x, *w = _weights()
    with np.errstate(under="ignore"):
        out = np.exp(-np.multiply.outer(np.maximum(t, 0.0), x)) @ w[which]
    return np.asarray(out)


def wagner(tau: Any) -> np.ndarray:
    """φ(τ), the lift after a sudden change of the angle over the final one; 0 before."""
    return np.asarray(np.where(np.asarray(tau) < 0.0, 0.0, 1.0 - _left(tau, 0)))


def kussner(tau: Any) -> np.ndarray:
    """ψ(τ), the lift after the leading edge has met a gust with a sharp edge over the final one; 0 before."""
    return np.asarray(np.where(np.asarray(tau) <= 0.0, 0.0, 1.0 - _left(tau, 1)))


@dataclass(frozen=True, eq=False)
class LagTerms:
    """f(s) ≈ 1 − Σ ``weights`` s/(s + ``rates``), both positive; ``error``: the largest one for s = ik over
    10⁻⁵ ≤ k ≤ 10³. In time 1 − Σ ``weights`` e^{−``rates`` τ}."""

    rates: np.ndarray
    weights: np.ndarray
    error: float

    def __call__(self, s: Any) -> np.ndarray:
        z = np.asarray(s, complex)[..., None]
        return np.asarray(1.0 - (self.weights * z / (z + self.rates)).sum(axis=-1))

    def after(self, tau: Any) -> np.ndarray:
        """The function of time."""
        t = np.asarray(tau, float)
        return np.asarray(np.where(t < 0.0, 0.0, 1.0 - np.exp(-np.multiply.outer(np.maximum(t, 0.0), self.rates))
                                   @ self.weights))


@cache
def _lags(kind: str, n: int) -> LagTerms:
    if n not in _ENDS[kind]:
        raise ValueError(f"terms: {', '.join(map(str, _ENDS[kind]))}, got {n}")
    s = 1j * np.logspace(-5, 3, 600)
    F = theodorsen(s) if kind == "wagner" else np.exp(-s) * sears(s)
    total = 0.5 if kind == "wagner" else 1.0
    lo, hi = _ENDS[kind][n]
    x = np.exp(np.linspace(np.log(lo), np.log(hi), n))
    A = s[:, None] / (s[:, None] + x)
    rows = np.vstack([A.real, A.imag, np.full((1, n), 1e3)])                        # the sum decides how it begins
    w, _ = nnls(rows, np.concatenate([(1.0 - F).real, (1.0 - F).imag, [1e3 * total]]))
    x, w = x[w > 0.0], w[w > 0.0]
    w *= total / w.sum()
    return LagTerms(x, w, float(np.abs(1.0 - (w * s[:, None] / (s[:, None] + x)).sum(axis=1) - F).max()))


@cite("wagner_1925", note="the lift after a sudden start; the integral with a positive weight is derived in the notes")
def wagner_lags(terms: int = 8) -> LagTerms:
    """C(s) as a sum of ``terms`` decays (2, 4, 6, 8, 10, 12 or 16)."""
    return _lags("wagner", int(terms))


@cite("kussner_1936", note="the lift in a gust with a sharp edge; the integral is derived in the notes")
def kussner_lags(terms: int = 12) -> LagTerms:
    """e^{−s} S(s), the lift in a gust that meets the leading edge, as a sum of ``terms`` decays."""
    return _lags("kussner", int(terms))


def one_minus_cosine(speed: float, length: float, U: float) -> Any:
    """w(t) = ½ ``speed`` (1 − cos 2πUt/``length``) while the gust of this ``length`` passes, else 0."""
    if not (length > 0.0 and U > 0.0):
        raise ValueError("one_minus_cosine: length and U must be > 0")

    def w(t: Any) -> np.ndarray:
        x = np.asarray(t, float) * U / length
        return np.asarray(np.where((x > 0.0) & (x < 1.0), 0.5 * speed * (1.0 - np.cos(2.0 * np.pi * x)), 0.0))
    return w


def dryden(omega: Any, sigma: float, length: float, U: float) -> np.ndarray:
    """Dryden's spectrum of the vertical speed [speed² per rad/time], ``length``: scale of the turbulence."""
    q = (np.asarray(omega, float) * length / U) ** 2
    return np.asarray(sigma ** 2 * length / (np.pi * U) * (1.0 + 3.0 * q) / (1.0 + q) ** 2)


def von_karman(omega: Any, sigma: float, length: float, U: float) -> np.ndarray:
    """Von Kármán's spectrum of the vertical speed [speed² per rad/time]."""
    a = math.gamma(1.0 / 3.0) / (math.sqrt(math.pi) * math.gamma(5.0 / 6.0))
    q = (a * np.asarray(omega, float) * length / U) ** 2
    return np.asarray(sigma ** 2 * length / (np.pi * U) * (1.0 + 8.0 / 3.0 * q) / (1.0 + q) ** (11.0 / 6.0))
