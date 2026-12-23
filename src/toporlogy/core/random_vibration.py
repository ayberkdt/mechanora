"""Random vibration: power spectral densities, one-degree-of-freedom response, RMS von Mises stress and fatigue damage
of a Gaussian stress history.

Conventions: frequencies f in Hz, one-sided spectral densities S(f) per Hz, so that the mean square is ∫ S df. A
specification in g²/Hz gives accelerations in g; multiply by g² for m²/s⁴.

**Oscillator** (natural frequency f_n, damping ratio ζ, Q = 1/(2ζ), base acceleration of density S)::

    absolute acceleration   |H|² = (1 + (2ζr)²) / ((1 − r²)² + (2ζr)²),   r = f/f_n
    white noise             ⟨a²⟩ = (π/2) f_n Q S (1 + 4ζ²)           Miles' equation drops the 4ζ²

**RMS von Mises stress** (Segalman, Fulcher, Reese & Field 2000; record only, derived here): σ_v² = σᵀ A σ is a
quadratic form, so its mean is Σ_ij Γ_ij σ_iᵀ A σ_j with the modal stresses σ_i and Γ_ij = ∫ Re(q_i q_j*) S df. It is
exact for the mean square; the peak of σ_v is not 3 times its RMS in general, because σ_v is not Gaussian.

**Fatigue** of a stationary Gaussian stress with spectral moments m_k = ∫ f^k S df and an S-N line N = C Δσ^−k (Δσ the
stress *range*): narrow-band (Rayleigh ranges, conservative for a wide band) and Dirlik's (1985) empirical range
density. Dirlik's formula is written from memory; the test compares it with rainflow counts of simulated histories.
No mean stress, no knee in the S-N line, no crack growth.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["PSD", "miles_rms", "sdof_transmissibility", "resonance_grid", "sdof_rms", "von_mises_form",
           "rms_von_mises", "spectral_moments", "narrow_band_damage_rate", "dirlik_range_density",
           "dirlik_damage_rate", "gaussian_history"]


@dataclass(frozen=True)
class PSD:
    """Spectral density by break points: straight lines in log-log (constant dB per octave), zero outside."""

    frequency: tuple[float, ...]
    level: tuple[float, ...]

    def __post_init__(self) -> None:
        f, s = np.asarray(self.frequency, float), np.asarray(self.level, float)
        if f.ndim != 1 or f.size < 2 or f.shape != s.shape:
            raise ValueError("a PSD needs at least two break points (frequency, level)")
        if not (np.isfinite(f).all() and np.isfinite(s).all() and f[0] > 0 and np.all(np.diff(f) > 0)
                and np.all(s > 0)):
            raise ValueError("PSD: frequencies > 0 must increase, levels must be positive")
        object.__setattr__(self, "frequency", tuple(float(v) for v in f))
        object.__setattr__(self, "level", tuple(float(v) for v in s))

    @classmethod
    def from_table(cls, rows: Sequence[Sequence[float]]) -> PSD:
        """``[[f, level], ...]``."""
        a = np.asarray(rows, float)
        if a.ndim != 2 or a.shape[1] != 2:
            raise ValueError("PSD table: rows [frequency, level]")
        return cls(tuple(a[:, 0]), tuple(a[:, 1]))

    @property
    def exponents(self) -> np.ndarray:
        """Slope m of every segment, S ∝ f^m (dB per octave = 10 log10(2) m)."""
        return np.asarray(np.diff(np.log(self.level)) / np.diff(np.log(self.frequency)))

    def __call__(self, f: Any) -> np.ndarray:
        q = np.asarray(f, float)
        a, b = self.frequency[0], self.frequency[-1]
        inside = (q >= a) & (q <= b)
        s = np.exp(np.interp(np.log(np.where(inside, q, a)), np.log(self.frequency), np.log(self.level)))
        return np.where(inside, s, 0.0)

    def mean_square(self) -> float:
        """∫ S df, exact for every segment."""
        total = 0.0
        for f0, f1, s0, m in zip(self.frequency[:-1], self.frequency[1:], self.level[:-1], self.exponents, strict=True):
            L, p = math.log(f1 / f0), m + 1.0
            total += s0 * f0 * (L if abs(p * L) < 1e-12 else math.expm1(p * L) / p)
        return total

    def rms(self) -> float:
        return math.sqrt(self.mean_square())


@cite("miles_1954", note="G_rms = sqrt(pi/2 f_n Q S); from memory")
def miles_rms(f_n: Any, Q: Any, level: Any) -> np.ndarray:
    """Miles' equation: RMS acceleration of a lightly damped oscillator under white noise of density ``level``."""
    f, q, s = np.asarray(f_n, float), np.asarray(Q, float), np.asarray(level, float)
    if np.any(f <= 0) or np.any(q <= 0) or np.any(s < 0):
        raise ValueError("f_n > 0, Q > 0 and level >= 0 are required")
    return np.asarray(np.sqrt(0.5 * math.pi * f * q * s))


def sdof_transmissibility(f: Any, f_n: float, zeta: float) -> np.ndarray:
    """|absolute acceleration / base acceleration|² of an oscillator."""
    r = np.asarray(f, float) / f_n
    c = (2.0 * zeta * r) ** 2
    return np.asarray((1.0 + c) / ((1.0 - r * r) ** 2 + c))


def resonance_grid(f0: float, f1: float, peaks: Sequence[tuple[float, float]], n: int = 400) -> np.ndarray:
    """Frequencies for an integral over [f0, f1] with resonances (f_n, ζ): a logarithmic grid, refined about every peak
    by the substitution that makes a Lorentzian flat."""
    grids = [np.geomspace(f0, f1, n)]
    for fn, z in peaks:
        a, b = math.atan((f0 - fn) / (z * fn)), math.atan((f1 - fn) / (z * fn))
        grids.append(np.clip(fn + z * fn * np.tan(np.linspace(a, b, n)[1:-1]), f0, f1))
    return np.unique(np.concatenate(grids))


def _trapezoid(y: np.ndarray, x: np.ndarray) -> float:
    """np.trapezoid, which NumPy 1.26 (the oldest supported version) does not have."""
    return 0.5 * float(((y[1:] + y[:-1]) * np.diff(x)).sum())


def sdof_rms(psd: PSD, f_n: float, zeta: float, n: int = 2000) -> float:
    """RMS absolute acceleration of an oscillator under the base spectrum ``psd`` (numerical integral)."""
    if not (f_n > 0 and 0 < zeta < 1):
        raise ValueError("f_n > 0 and 0 < zeta < 1 are required")
    f = np.unique(np.concatenate([resonance_grid(psd.frequency[0], psd.frequency[-1], [(f_n, zeta)], n),
                                  psd.frequency]))
    return math.sqrt(_trapezoid(psd(f) * sdof_transmissibility(f, f_n, zeta), f))


# ------------------------------------------------------------------------------------------- von Mises
def von_mises_form(n: int) -> np.ndarray:
    """A with σ_v² = σᵀ A σ for Voigt stress: 3 components (plane stress xx, yy, xy) or 6 (xx, yy, zz, three shears)."""
    if n == 3:
        return np.array([[1.0, -0.5, 0.0], [-0.5, 1.0, 0.0], [0.0, 0.0, 3.0]])
    if n == 6:
        A = np.diag([1.0, 1.0, 1.0, 3.0, 3.0, 3.0])
        A[:3, :3] = 1.5 * np.eye(3) - 0.5
        return A
    raise ValueError("stress with 3 (plane stress) or 6 components")


@cite("segalman_2000", note="RMS von Mises from modal stresses and the covariance of the modal coordinates; "
                            "record only, derived in the module notes")
def rms_von_mises(modal_stress: np.ndarray, covariance: np.ndarray) -> np.ndarray:
    """RMS von Mises stress of every point. ``modal_stress`` (points, components, modes); ``covariance`` (modes, modes)
    of the modal coordinates."""
    s, G = np.asarray(modal_stress, float), np.asarray(covariance, float)
    if s.ndim != 3 or G.shape != (s.shape[2], s.shape[2]):
        raise ValueError(f"modal_stress (points, components, modes) and covariance (modes, modes), got {s.shape}, "
                         f"{G.shape}")
    v = np.einsum("pai,ab,pbj,ij->p", s, von_mises_form(s.shape[1]), s, G, optimize=True)
    return np.sqrt(np.maximum(v, 0.0))


# ------------------------------------------------------------------------------------------- fatigue
def spectral_moments(f: Any, S: Any, orders: Sequence[float] = (0, 1, 2, 4)) -> np.ndarray:
    """m_k = ∫ f^k S df by the trapezoidal rule on the given frequencies."""
    q, s = np.asarray(f, float), np.asarray(S, float)
    if q.ndim != 1 or q.shape != s.shape or np.any(np.diff(q) <= 0) or np.any(s < 0):
        raise ValueError("frequencies must increase and S >= 0 must have the same length")
    return np.array([_trapezoid(q ** k * s, q) for k in orders])


def _sn(C: float, k: float) -> tuple[float, float]:
    if not (C > 0 and k > 0):
        raise ValueError("S-N line N = C range^-k needs C > 0 and k > 0")
    return float(C), float(k)


def narrow_band_damage_rate(m: Sequence[float] | np.ndarray, C: float, k: float) -> float:
    """Miner damage per second with Rayleigh-distributed amplitudes: ν₀ (2√(2 m₀))^k Γ(1 + k/2) / C, ν₀ = √(m₂/m₀)."""
    C, k = _sn(C, k)
    m0, _, m2, _ = (float(v) for v in m)
    return math.sqrt(m2 / m0) * (2.0 * math.sqrt(2.0 * m0)) ** k * math.gamma(1.0 + 0.5 * k) / C


def _dirlik(m: Sequence[float] | np.ndarray) -> tuple[float, float, float, float, float, float]:
    m0, m1, m2, m4 = (float(v) for v in m)
    if min(m0, m1, m2, m4) <= 0 or m2 * m2 > m0 * m4 * (1 + 1e-12):
        raise ValueError("spectral moments m0, m1, m2, m4 must be positive with m2² <= m0 m4")
    g = m2 / math.sqrt(m0 * m4)
    x = m1 / m0 * math.sqrt(m2 / m4)
    D1 = 2.0 * (x - g * g) / (1.0 + g * g)
    R = (g - x - D1 * D1) / (1.0 - g - D1 + D1 * D1)
    D2 = (1.0 - g - D1 + D1 * D1) / (1.0 - R)
    D3 = 1.0 - D1 - D2
    Q = 1.25 * (g - D3 - D2 * R) / D1
    return D1, D2, D3, Q, R, 2.0 * math.sqrt(m0)


@cite("dirlik_1985", note="empirical density of rainflow ranges; from memory, checked against simulated histories")
def dirlik_range_density(ranges: Any, m: Sequence[float] | np.ndarray) -> np.ndarray:
    """Probability density of the rainflow stress ranges."""
    D1, D2, D3, Q, R, s = _dirlik(m)
    z = np.asarray(ranges, float) / s
    return np.asarray((D1 / Q * np.exp(-z / Q) + D2 * z / R ** 2 * np.exp(-0.5 * (z / R) ** 2)
                       + D3 * z * np.exp(-0.5 * z * z)) / s)


@cite("dirlik_1985", note="damage integral of the density in closed form")
def dirlik_damage_rate(m: Sequence[float] | np.ndarray, C: float, k: float) -> float:
    """Miner damage per second with Dirlik's ranges: ν_p E[Δσ^k] / C, ν_p = √(m₄/m₂) peaks per second."""
    C, k = _sn(C, k)
    D1, D2, D3, Q, R, s = _dirlik(m)
    e = D1 * Q ** k * math.gamma(1.0 + k) + 2.0 ** (0.5 * k) * math.gamma(1.0 + 0.5 * k) * (D2 * abs(R) ** k + D3)
    return math.sqrt(float(m[3]) / float(m[2])) * s ** k * e / C


def gaussian_history(psd: Any, duration: float, dt: float, seed: int = 0, f_max: float | None = None
                     ) -> tuple[np.ndarray, np.ndarray]:
    """(t, x): a stationary Gaussian history with one-sided density ``psd(f)`` (random complex amplitudes on the FFT
    lines, so the variance is random too, as for a real record)."""
    n = int(round(duration / dt))
    f = np.fft.rfftfreq(n, dt)
    s = np.zeros_like(f)
    on = f > 0 if f_max is None else (f > 0) & (f <= f_max)
    s[on] = np.asarray(psd(f[on]), float)
    rng = np.random.default_rng(seed)
    a = np.sqrt(s * (f[1] - f[0])) * (rng.standard_normal(f.size) + 1j * rng.standard_normal(f.size))
    return np.arange(n) * dt, np.fft.irfft(0.5 * n * a, n)
