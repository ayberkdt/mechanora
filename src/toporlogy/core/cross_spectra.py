"""Random inputs that belong together: a matrix of spectra that is physical at every frequency, histories drawn from it,
and what follows for peaks and for the combination of modes.

**The matrix.** m inputs have the one-sided densities S_jj(f) and the cross spectra S_jk(f) = S̄_kj(f). No combination
of them can have a negative density, so S(f) must be positive semidefinite at every f. A table of auto and cross
spectra that is interpolated entry by entry can lose that between two good rows, and nobody notices. Here

    S(f) = D(f)^½ C(f) D(f)^½,     D: the auto spectra, straight lines in log-log,     C: the complex coherence,

and C is a straight line in log f between its given values: a mean of two positive semidefinite matrices with ones on
the diagonal is another one. Checked at the given frequencies, S is physical everywhere. A table that is not is refused
with the frequency and the smallest eigenvalue; :func:`nearest_coherence` gives the closest matrix that is, for a
person to accept (alternating projections after Higham).

|C_jk|² is the ordinary coherence of two inputs, the angle of C_jk the phase by which j is ahead of k: a wave that
reaches j first and k a time τ later has C_jk = e^{2πifτ}. C = 1: independent inputs. |C_jk| = 1: one is a filtered copy
of the other.

**Peaks.** A Gaussian process with the moments m₀, m₂ crosses the levels ±a outwards 2ν e^{−a²/2m₀} times a second,
ν = √(m₂/m₀). If these crossings are independent and the start counts as well, no value above a is seen in the time T
with the probability F e^{−2νT e^{−a²/2m₀}/F}, F = erf(a/√(2m₀)) (:func:`largest_of`). For many crossings the median is
close to √m₀ √(2 ln(2νT/ln 2)). A narrow band has its crossings in clumps, and the estimate is on the safe side then.
"Three sigma" is exceeded for certain within seconds.

**Modes.** For white noise at the base two oscillators have the correlation :func:`cqc_correlation`; the complete
quadratic combination √Σ_ij ρ_ij x_i x_j keeps the signs of the modal answers, which the root of the sum of squares
loses for frequencies that lie close together.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy.optimize import brentq

from toporlogy.core.random_vibration import PSD
from toporlogy.references import cite

__all__ = ["CrossSpectra", "autocorrelation", "combine_correlated", "cqc_correlation", "largest_of",
           "nearest_coherence", "pseudo_velocity"]


def _smallest(C: np.ndarray) -> np.ndarray:
    return np.asarray(np.linalg.eigvalsh(C)[..., 0])


class CrossSpectra:
    """Cross spectral density of m inputs (module notes). ``psd``: the auto spectra; ``coherence``: None for
    independent inputs, one Hermitian matrix (m, m) with ones on the diagonal, or pairs (frequency, matrix) with
    straight lines in log f between them and the end values beyond."""

    def __init__(self, psd: Sequence[PSD], coherence: Any = None) -> None:
        self.psd = tuple(psd)
        m = len(self.psd)
        if not m:
            raise ValueError("at least one input is required")
        if coherence is None:
            rows: list[tuple[float, Any]] = [(self.psd[0].frequency[0], np.eye(m))]
        elif all(isinstance(v, tuple | list) and len(v) == 2 and np.ndim(v[0]) == 0 and np.shape(v[1]) == (m, m)
                 for v in coherence) and len(coherence):
            rows = [(float(f), C) for f, C in coherence]
        else:
            rows = [(self.psd[0].frequency[0], coherence)]
        self.frequency = np.array([f for f, _ in rows])
        if not (self.frequency > 0.0).all() or (np.diff(self.frequency) <= 0.0).any():
            raise ValueError("the frequencies of the coherence must be positive and grow")
        self.coherence = np.stack([self._checked(f, np.asarray(C, complex), m) for f, C in rows])
        self.turn = np.eye(m)

    @staticmethod
    def _checked(f: float, C: np.ndarray, m: int) -> np.ndarray:
        if C.shape != (m, m) or not np.isfinite(C).all():
            raise ValueError(f"a coherence matrix must be ({m}, {m}) and finite, got {C.shape} at {f:g} Hz")
        if np.abs(C - C.conj().T).max() > 1e-12 or np.abs(np.diag(C) - 1.0).max() > 1e-12:
            raise ValueError(f"the coherence at {f:g} Hz must be Hermitian with ones on the diagonal: the cross "
                             "spectrum of k and j is the conjugate of that of j and k")
        low = float(_smallest(C))
        if low < -1e-10 * m:
            raise ValueError(f"no process has these cross spectra: at {f:g} Hz the smallest eigenvalue of the "
                             f"coherence is {low:.3g} (nearest_coherence gives the closest matrix that is possible)")
        return 0.5 * (C + C.conj().T)

    @classmethod
    def from_table(cls, frequency: Any, S: Any) -> CrossSpectra:
        """From matrices ``S`` (nf, m, m) at the frequencies: their diagonals as log-log lines, their coherences checked
        at every one of them."""
        f, A = np.asarray(frequency, float).reshape(-1), np.asarray(S, complex)
        if A.ndim != 3 or A.shape[0] != f.size or A.shape[1] != A.shape[2] or f.size < 2:
            raise ValueError("S (nf, m, m) and as many frequencies, at least two, are required")
        d = np.einsum("fjj->fj", A)
        if np.abs(d.imag).max() > 0.0 or not (d.real > 0.0).all():
            raise ValueError("the auto spectra must be real and positive")
        r = np.sqrt(d.real)
        return cls([PSD(tuple(f), tuple(d.real[:, j])) for j in range(A.shape[1])],
                   list(zip(f, A / (r[:, :, None] * r[:, None, :]), strict=True)))

    @property
    def size(self) -> int:
        return int(self.turn.shape[0])

    @property
    def band(self) -> tuple[float, float]:
        return min(p.frequency[0] for p in self.psd), max(p.frequency[-1] for p in self.psd)

    @property
    def corners(self) -> np.ndarray:
        """Frequencies at which a slope changes."""
        lo, hi = self.band
        x = np.unique(np.concatenate([np.array(p.frequency) for p in self.psd] + [self.frequency]))
        return np.asarray(x[(x >= lo) & (x <= hi)])

    def turned(self, T: Any) -> CrossSpectra:
        """The spectra of the combinations T x, T (n, m) real: other axes, or a rigid interface seen from another
        point."""
        out = CrossSpectra.__new__(CrossSpectra)
        out.psd, out.frequency, out.coherence = self.psd, self.frequency, self.coherence
        out.turn = np.asarray(T, float) @ self.turn
        return out

    def _inner(self, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(roots of the auto spectra (m, nf), C (nf, m, m))."""
        r = np.sqrt(np.stack([p(f) for p in self.psd]))
        x = np.log(np.maximum(f, 1e-300))
        g = np.log(self.frequency)
        if g.size == 1:
            return r, np.broadcast_to(self.coherence[0], (f.size, *self.coherence[0].shape))
        j = np.clip(np.searchsorted(g, x, side="right") - 1, 0, g.size - 2)
        s = np.clip((x - g[j]) / (g[j + 1] - g[j]), 0.0, 1.0)[:, None, None]
        return r, (1.0 - s) * self.coherence[j] + s * self.coherence[j + 1]

    def __call__(self, f: Any) -> np.ndarray:
        """S (nf, n, n) at the frequencies (Hz)."""
        q = np.atleast_1d(np.asarray(f, float))
        r, C = self._inner(q)
        B = self.turn[None, :, :] * r.T[:, None, :]
        return np.asarray(B @ C @ np.swapaxes(B, 1, 2))

    def factor(self, f: Any) -> np.ndarray:
        """L (nf, n, m) with S = L Lᴴ."""
        q = np.atleast_1d(np.asarray(f, float))
        r, C = self._inner(q)
        w, V = np.linalg.eigh(C)
        return np.asarray((self.turn[None] * r.T[:, None, :]) @ (V * np.sqrt(np.maximum(w, 0.0))[:, None, :]))

    def mean_square(self, n: int = 4000) -> np.ndarray:
        """∫ Re S df (n, n): the covariance of the inputs."""
        x, w = _panels(np.unique(np.concatenate([np.geomspace(*self.band, n), self.corners])))
        return np.einsum("f,fjk->jk", w, self(x).real)

    def histories(self, duration: float, dt: float, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
        """(t, x (n, nt)): Gaussian histories that belong together."""
        n = round(duration / dt)
        if n < 4 or not dt > 0.0:
            raise ValueError("a duration of at least four steps is required")
        f = np.fft.rfftfreq(n, dt)
        lo, hi = self.band
        on = (f >= lo) & (f <= hi)
        if hi > 0.5 / dt:
            raise ValueError(f"dt = {dt:g} carries frequencies up to {0.5 / dt:g} Hz, the spectra go to {hi:g} Hz")
        rng, m = np.random.default_rng(seed), len(self.psd)
        z = rng.standard_normal((f.size, m)) + 1j * rng.standard_normal((f.size, m))
        a = np.zeros((f.size, self.size), complex)
        a[on] = math.sqrt(f[1] - f[0]) * np.einsum("fjk,fk->fj", self.factor(f[on]), z[on])
        return dt * np.arange(n), np.fft.irfft(0.5 * n * a, n, axis=0).T


_GAUSS = np.polynomial.legendre.leggauss(4)


def _panels(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Gauss points and weights on the intervals between ``x``."""
    m, h = 0.5 * (x[1:] + x[:-1]), 0.5 * np.diff(x)
    return (m[:, None] + h[:, None] * _GAUSS[0]).ravel(), (h[:, None] * _GAUSS[1]).ravel()


@cite("higham_2002", note="alternating projections with Dykstra's correction; written from memory, tested")
def nearest_coherence(C: Any, steps: int = 2000) -> tuple[np.ndarray, float]:
    """(matrix, distance): the Hermitian positive semidefinite matrix with ones on the diagonal that is closest to
    ``C`` in the sum of squares, and how far that is. To be looked at, not to be used without a word."""
    A = np.asarray(C, complex)
    A = 0.5 * (A + A.conj().T)
    X, D = A.copy(), np.zeros_like(A)
    for _ in range(steps):
        R = X - D
        w, V = np.linalg.eigh(R)
        Y = (V * np.maximum(w, 0.0)) @ V.conj().T
        D = Y - R
        new = Y.copy()
        np.fill_diagonal(new, 1.0)
        if np.abs(new - X).max() <= 1e-15 * len(A):
            X = new
            break
        X = new
    w, V = np.linalg.eigh(X)                                                             # inside, to rounding
    X = (V * np.maximum(w, 0.0)) @ V.conj().T
    r = np.sqrt(np.diag(X).real)
    X = X / np.outer(r, r)
    np.fill_diagonal(X, 1.0)
    return X, float(np.linalg.norm(X - A))


# ---------------------------------------------------------------------------------------------- correlation, peaks
def autocorrelation(f: Any, S: Any, lag: Any) -> np.ndarray:
    """R(τ) = ∫ S(f) cos 2πfτ df for a density that is a straight line between the frequencies ``f``, exactly."""
    q, s, t = np.asarray(f, float), np.asarray(S, float), np.atleast_1d(np.asarray(lag, float))
    if q.ndim != 1 or q.shape != s.shape or (np.diff(q) <= 0.0).any():
        raise ValueError("frequencies must increase and S must have the same length")
    a = 0.5 * (q[1:] + q[:-1])
    h = 0.5 * np.diff(q)
    x = 2.0 * math.pi * t[:, None] * h
    small = np.abs(x) < 1e-3
    y = np.where(small, 1.0, x)
    sinc = np.where(small, 1.0 - x * x / 6.0, np.sin(y) / y)
    first = np.where(small, x / 3.0 - x ** 3 / 30.0, (np.sin(y) - y * np.cos(y)) / (y * y))
    p = 2.0 * math.pi * t[:, None] * a
    mean, half = 0.5 * (s[1:] + s[:-1]), 0.5 * np.diff(s)
    return np.asarray((2.0 * h * (mean * sinc * np.cos(p) - half * first * np.sin(p))).sum(axis=1))


@cite("davenport_1964", note="largest value of a Gaussian process with independent crossings; from memory, simulated")
def largest_of(m0: float, m2: float, duration: float, probability: float = 0.5) -> float:
    """The value that the largest |x| of a Gaussian process in ``duration`` ≥ 0 does not exceed with ``probability``,
    from its moments m₀ = ∫S df and m₂ = ∫f²S df (module notes)."""
    if not (m0 > 0.0 and m2 >= 0.0 and duration >= 0.0 and 0.0 < probability < 1.0):
        raise ValueError("m0 > 0, m2 >= 0, duration >= 0 and 0 < probability < 1 are required")
    n, want = 2.0 * math.sqrt(m2 / m0) * duration, math.log(probability)

    def off(x: float) -> float:                                                    # log of the probability, in sigmas
        F = math.erf(x / math.sqrt(2.0))
        return math.log(F) - n * math.exp(-0.5 * x * x) / F - want
    lo, hi = 1e-9, math.sqrt(2.0 * math.log(2.0 + n)) + 3.0
    while off(hi) < 0.0:
        hi += 1.0
    return math.sqrt(m0) * float(brentq(off, lo, hi, xtol=1e-13))


@cite("der_kiureghian_1981", note="correlation of two oscillators under white noise; from memory, against integrals")
def cqc_correlation(omega: Any, zeta: Any) -> np.ndarray:
    """(k, k) correlation of the relative displacements of oscillators on one base that is shaken by white noise."""
    w = np.asarray(omega, float).reshape(-1)
    z = np.broadcast_to(np.asarray(zeta, float), w.shape)
    if not (w > 0.0).all() or not (z > 0.0).all():
        raise ValueError("frequencies and damping ratios > 0 are required")
    a, b = w[:, None], w[None, :]
    p, q = z[:, None], z[None, :]
    return np.asarray(8.0 * np.sqrt(p * q * a * b) * (p * a + q * b) * a * b / (
        (a * a - b * b) ** 2 + 4.0 * p * q * a * b * (a * a + b * b) + 4.0 * (p * p + q * q) * a * a * b * b))


def combine_correlated(peaks: Any, correlation: np.ndarray) -> np.ndarray:
    """√Σ_ij ρ_ij x_i x_j of the modal answers ``peaks`` (k, ...) **with their signs** (complete quadratic
    combination)."""
    x, r = np.asarray(peaks, float), np.asarray(correlation, float)
    if x.shape[0] != r.shape[0] or r.shape[0] != r.shape[1]:
        raise ValueError("one row and column of the correlation for each mode")
    return np.asarray(np.sqrt(np.maximum(np.einsum("i...,ij,j...->...", x, r, x), 0.0)))


def pseudo_velocity(f: Any, displacement: Any) -> np.ndarray:
    """2πf z of the largest relative displacements z of oscillators
    (:func:`~toporlogy.core.shock.largest_displacement`). The largest stress of a rod that vibrates lengthwise in one
    mode is ρc times its largest velocity, that of a beam with a rectangular section √3 ρc times that, whatever its
    length: the velocity tells how severe a shock is, the acceleration does not [hunt_1960]."""
    return np.asarray(2.0 * math.pi * np.asarray(f, float) * np.asarray(displacement, float))
