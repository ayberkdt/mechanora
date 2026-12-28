"""Modes from a vibration test: from records to frequency responses, from those to modes with error bars.

>>> r = frequency_responses(rate, force, motion, length=4096)                  # records (samples, m) and (samples, k)
>>> t = fit_modes(r, band=(20.0, 900.0), order=2)                              # the motions are accelerations
>>> t.frequency, t.frequency_error, t.damping, t.damping_error, t.shapes

**From records to responses** (:func:`frequency_responses`). The records are cut into segments, every segment is
transformed, and the averages S_xx = ⟨X Xᴴ⟩, S_yx = ⟨Y Xᴴ⟩ give

* ``H1`` = S_yx S_xx⁻¹, right when the noise is in the motions, for one force or several at once;
* ``H2`` = S_yy / S_xy, for one force, right when the noise is in the force. |H1| = γ² |H2|: the truth is between them.

The coherence γ² is the share of a motion that the forces explain. 1 − γ² is noise, or motion that comes from
elsewhere or from outside of the segment, or a part that is not linear; it gives the variance of every number of H1,
S_yy (1 − γ²) [S_xx⁻¹]_jj/(n − m). n is the number of segments; of overlapping ones that of independent segments with
the same variance (Welch).

*Steady noise.* A segment cuts the motion in the middle, and what was there before its first sample is no answer to the
force in it. A window (``hann``) makes this smaller and does not take it away: H1 is the transform of h(τ) ρ(τ), the
answer h to a blow times the autocorrelation ρ of the window (:func:`_smeared`), so a resonance that is narrower than a
few lines comes out too wide, as if it had more damping. :func:`fit_modes` knows ρ and fits what was measured. That is
exact on average for a force that is flat over a few lines, and it is for H1; H2 has another error.

*Taps* (``starts``) whose motion has died down at the end of the segment need no window and have no such error. If it
has not died down, ``decay`` multiplies force and motion by e^(−t/decay). That is no approximation: what comes out is
the response at iω + 1/decay instead of iω, exactly, and :func:`fit_modes` takes it for that.

**From responses to modes** (:func:`fit_modes`). In a band the response is ::

    H(ω) = Σ_r (A_r/(iω − p_r) + Ā_r/(iω − p̄_r)) − L/ω² + U,        p = 2π f (−ζ ± i √(1 − ζ²)),

with the residues A_r (motions × forces), complex, and the rest from modes below (L) and above (U) the band. All
responses are fitted at once, every number by its variance; where nothing tells the variance (one blow at every place),
by two shares that are found in what the modes leave (:func:`_scatter_of`). For given poles the residues are a linear
problem, so only the poles are sought (Gauss and Newton with the residues eliminated, after Golub and Pereyra). The
error bars of f and ζ are those of least squares: the scatter of the numbers, larger by the root of the misfit if the
responses lie farther from the sum above than their scatter says. They know nothing of an error that is the same in all
segments.

*How many modes.* One after the other is put where the largest thing is that the modes so far leave unexplained, with
the damping that explains most of it; then all are fitted again. A mode stays if it lowers the sum of squares by more
than its numbers would in pure noise (Schwarz's criterion). The flank of a resonance a little outside of the band is
not a rest of two numbers: poles up to half beyond its ends are fitted with the others and kept apart (``outer``), for
they are known by their flanks only. Two modes at the same place of the band need two forces or a
trained eye: with one force there is only one pole to see, and ``single`` says for several forces how far the residues
are from those of one mode.

**What the data can say about damping.** ``lines`` is the width of a resonance between its half-power points, 2 ζ f,
over the distance of the lines. Below one, a resonance is known from one line or two and from its flanks; the error bar
says how well, as long as the window is the one that was named.

**Shapes.** For a structure whose damping does not couple its modes A = φ φᵀ/(2 i ω_d). ``shapes`` are turned and scaled
so that their largest number is 1; ``collinear`` is 1 where all points move in phase or against it. With a motion at the
place and in the direction of a force the scale is known: :meth:`ModalTest.unit_mass`.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from toporlogy.references import cite
from toporlogy.solvers.eigen import mac

__all__ = ["ModalTest", "Responses", "find_taps", "fit_modes", "frequency_responses", "paired", "through_the_window"]

@dataclass(frozen=True)
class Responses:
    """Frequency responses ``H`` (lines, motions, forces) at the frequencies ``f``, the ``variance`` of each (the mean
    of |error|²; nan if it is not known), the ``coherence`` (lines, motions), the number ``n`` of independent segments,
    the number of neighbouring lines that scatter ``together``, the decay ``added`` by a window (1/time). ``window``:
    "hann" or "none" for segments of the length ``time`` that were cut out of steady noise, "" for responses without
    such an error."""

    f: np.ndarray
    H: np.ndarray
    variance: np.ndarray
    coherence: np.ndarray
    n: float = math.nan
    together: float = 1.0
    added: float = 0.0
    window: str = ""
    time: float = math.inf

    @property
    def spacing(self) -> float:
        return float(np.diff(self.f).min())


def _independent(w: np.ndarray, starts: np.ndarray) -> float:
    """Segments without overlap whose average scatters as much as that of the segments at ``starts`` (Welch 1967)."""
    n, power = len(starts), float(w @ w)
    total = 0.0
    for lag in np.unique(np.abs(starts[:, None] - starts[None, :])):
        if 0 < lag < len(w):
            total += np.count_nonzero(np.abs(starts[:, None] - starts[None, :]) == lag) * (
                float(w[lag:] @ w[:-lag]) / power) ** 2
    return n / (1.0 + total / n)


@cite("bendat_piersol_2010", note="H1, H2, coherence and the variance of H1")
@cite("welch_1967", note="the scatter of averages over overlapping segments")
def frequency_responses(rate: float, force: Any, motion: Any, length: int, window: str = "hann", overlap: float = 0.5,
                        starts: Sequence[int] | np.ndarray | None = None, decay: float | None = None,
                        estimator: str = "H1") -> Responses:
    """Responses from records of ``force`` (samples, m) and ``motion`` (samples, k) at ``rate`` samples per time, cut
    into segments of ``length`` samples. Steady noise: they ``overlap`` by a share of their length and have a
    ``window``, "hann" or "none". Taps: they begin at the samples ``starts``; ``decay``: the time in which a window
    falls to 1/e (module notes)."""
    x, y = (np.asarray(v, float) for v in (force, motion))
    x, y = (v[:, None] if v.ndim == 1 else v for v in (x, y))
    length = int(length)
    if x.ndim != 2 or y.ndim != 2 or len(x) != len(y) or not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("force and motion are tables of finite numbers with one line for every sample")
    if window not in ("hann", "none") or estimator not in ("H1", "H2"):
        raise ValueError("window: hann or none; estimator: H1 or H2")
    if not (8 <= length <= len(x) and rate > 0.0 and 0.0 <= overlap < 1.0 and (decay is None or decay > 0.0)):
        raise ValueError("a segment has at least 8 samples and at most all of them, the overlap is a share below 1")
    if starts is None and decay is not None:
        raise ValueError("a window that decays is for taps: starts says where they begin")
    window = "none" if starts is not None else window
    m, k = x.shape[1], y.shape[1]
    if estimator == "H2" and m > 1:
        raise ValueError("H2 is for one force")
    at = np.arange(0, len(x) - length + 1, max(1, int(round(length * (1.0 - overlap))))) if starts is None \
        else np.unique(np.asarray(starts, int))
    if len(at) < m or at[0] < 0 or at[-1] + length > len(x):
        raise ValueError(f"{m} force(s) need at least {m} segment(s) inside the records")
    t = np.arange(length)
    w = 0.5 - 0.5 * np.cos(2.0 * math.pi * t / length) if window == "hann" else np.ones(length)
    if decay is not None:
        w = w * np.exp(-t / (decay * rate))
    Sxx, Syx, Syy = np.zeros((length // 2 + 1, m, m), complex), np.zeros((length // 2 + 1, k, m), complex), np.zeros(
        (length // 2 + 1, k))
    for s in at:                                                                      # a mean is no answer to a force
        X, Y = (np.fft.rfft(w[:, None] * (c - (c.mean(axis=0) if window == "hann" else 0.0)), axis=0) for c in (
            x[s:s + length], y[s:s + length]))
        Sxx += X[:, :, None] * X[:, None, :].conj()
        Syx += Y[:, :, None] * X[:, None, :].conj()
        Syy += np.abs(Y) ** 2
    f, line = np.fft.rfftfreq(length, 1.0 / rate), slice(1, (length - 1) // 2 + 1)     # not zero, not half the rate
    f, Sxx, Syx, Syy = f[line], Sxx[line], Syx[line], Syy[line]
    size = np.einsum("fii->f", Sxx).real
    if float(size.min()) <= 0.0 or (m > 1 and float(np.linalg.cond(Sxx).max()) > 1e12):
        raise ValueError("there are frequencies without force, or the forces are not independent of each other")
    inv = np.linalg.inv(Sxx)
    H = Syx @ inv
    explained = np.einsum("fkm,fkm->fk", H, Syx.conj()).real
    share = np.clip(explained / np.maximum(Syy, 1e-300), 0.0, 1.0)
    n = _independent(w, at)
    noise = np.maximum(Syy - explained, 0.0)[:, :, None] * np.einsum("fii->fi", inv).real[:, None, :]
    variance = noise / (n - m) if n > m + 1e-9 else np.full(H.shape, np.nan)
    if estimator == "H2":
        variance = variance / np.maximum(share, 1e-12)[:, :, None] ** 2
        H = H / np.maximum(share, 1e-12)[:, :, None]
    together = length * float((w ** 4).sum()) / float(w @ w) ** 2                      # sum of |correlation|² of lines
    return Responses(f, H, variance, share, n, together, 0.0 if decay is None else 1.0 / decay,
                     "" if starts is not None else window, length / rate)


def find_taps(force: Any, length: int, level: float = 0.2) -> np.ndarray:
    """First samples of the segments that begin a little before each blow: where a ``force`` (samples, m) rises over the
    share ``level`` of its largest value for the first time since the last segment ended. Blows without a whole segment
    behind them are left out, and segments in which the hammer comes down again."""
    x = np.abs(np.asarray(force, float))
    x = x[:, None] if x.ndim == 1 else x
    x = (x / np.maximum(x.max(axis=0), 1e-300)).max(axis=1)
    before, out, i = max(4, length // 200), [], 0
    up = np.flatnonzero(x >= level)
    while True:
        k = int(np.searchsorted(up, i))
        if k >= len(up):
            break
        start = max(int(up[k]) - before, i, 0)
        if start + length > len(x):
            break
        if float(x[int(up[k]) + max(length // 10, 2 * before):start + length].max(initial=0.0)) < 0.5 * level:
            out.append(start)
        i = start + length
    return np.array(out, int)


@dataclass(frozen=True)
class ModalTest:
    """The modes of a test by growing ``frequency`` (undamped), with standard errors. ``residues`` (modes, motions,
    forces) of the displacement responses, ``poles``, ``low`` and ``high`` the rest, ``misfit``: mean square of the
    differences over their variance, ``lines`` and ``single`` as in the module notes, ``band``, ``order`` of the
    derivative that was measured, ``outer``: poles and residues beyond the ends of the band."""

    frequency: np.ndarray
    frequency_error: np.ndarray
    damping: np.ndarray
    damping_error: np.ndarray
    residues: np.ndarray
    poles: np.ndarray
    low: np.ndarray
    high: np.ndarray
    misfit: float
    lines: np.ndarray
    band: tuple[float, float]
    order: int
    outer: tuple[np.ndarray, np.ndarray]

    def __len__(self) -> int:
        return len(self.frequency)

    @property
    def scaled(self) -> np.ndarray:
        """(modes, motions, forces) 2 i ω_d A, which is φ φᵀ of a structure with uncoupled damping."""
        return np.asarray(2j * self.poles.imag[:, None, None] * self.residues)

    @property
    def single(self) -> np.ndarray:
        """Second over first singular value of the residues: 0 for one mode; nan with one force or one motion."""
        s = np.linalg.svd(self.residues, compute_uv=False) if len(self) else np.zeros((0, 1))
        return s[:, 1] / s[:, 0] if s.shape[1] > 1 else np.full(len(self), np.nan)

    @property
    def shapes(self) -> np.ndarray:
        """(motions, modes), turned to be as real as possible, the largest number 1."""
        out = []
        for A in self.scaled:
            u = np.linalg.svd(A)[0][:, 0] if A.shape[1] > 1 else A[:, 0]
            u = u * np.exp(-0.5j * np.angle((u ** 2).sum()))
            out.append(u / u[np.argmax(np.abs(u.real))].real)
        return np.array(out).T.reshape(self.residues.shape[1], len(self))

    @property
    def collinear(self) -> np.ndarray:
        """Share of a shape that moves in phase: 1 − (small over large axis of its ellipse)² (1: a real mode)."""
        s = self.shapes
        a, b, c = (s.real ** 2).sum(axis=0), (s.imag ** 2).sum(axis=0), (s.real * s.imag).sum(axis=0)
        root = np.sqrt((a - b) ** 2 + 4.0 * c ** 2)
        return np.asarray(1.0 - (a + b - root) / np.maximum(a + b + root, 1e-300))

    def unit_mass(self, motion: int, force: int) -> np.ndarray:
        """(motions, modes) real shapes with the modal mass 1, from the ``motion`` that was measured where the ``force``
        acts and along it. A mode that does not move there has no scale: nan."""
        v = self.scaled[:, :, force]
        own = v[:, motion].real
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.asarray(np.where(own > 0.0, v.real.T / np.sqrt(np.abs(own)), np.nan))

    def __call__(self, f: Any) -> np.ndarray:
        """(frequencies, motions, forces) of the quantity that was measured, without the error of a window."""
        return self.seen(np.atleast_1d(np.asarray(f, float)), 0.0, "", math.inf)

    def seen(self, f: np.ndarray, added: float, window: str, time: float) -> np.ndarray:
        """The same as the segments of a test show it (:func:`through_the_window`)."""
        p, A = (np.concatenate(v) for v in ((self.poles, self.outer[0]), (self.residues, self.outer[1])))
        s = 2j * math.pi * f + added
        return np.asarray(through_the_window(s, p, A, self.order, window, time) + (
            self.low / (s ** 2)[:, None, None] + self.high) * (s ** self.order)[:, None, None])


def _smeared(a: np.ndarray, window: str, T: float) -> tuple[np.ndarray, np.ndarray]:
    """∫ e^(aτ) ρ(τ) dτ over τ > 0 for a = p − s, and its derivative by a: what H1 makes of 1/(s − p). ρ is 1 without a
    window; for a segment of length T of steady noise 1 − τ/T, and with Hann's window on it
    (1 − τ/T) (2 + cos(2πτ/T))/3 + sin(2πτ/T)/(2π)."""
    if not window:
        return -1.0 / a, 1.0 / a ** 2

    def plain(b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:                                            # of e^(bτ)
        e = np.exp(b * T)
        v = (e - 1.0) / b
        return v, (T * e - v) / b

    def ramp(b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:                                    # of (1 − τ/T) e^(bτ)
        v = (np.exp(b * T) - 1.0 - b * T) / (b * b * T)
        return v, (plain(b)[0] - 2.0 * v) / b
    if window == "none":
        return ramp(a)
    turn = 2j * math.pi / T
    up, down, mid = a + turn, a - turn, ramp(a)
    v, dv = (2.0 / 3.0 * mid[i] + (ramp(up)[i] + ramp(down)[i]) / 6.0 + (plain(up)[i] - plain(down)[i]) / (4j * math.pi)
             for i in (0, 1))
    return v, dv


def through_the_window(s: np.ndarray, poles: np.ndarray, residues: np.ndarray, order: int, window: str = "",
                       time: float = math.inf) -> np.ndarray:
    """(lines, motions, forces) of modes at s = 2πi f + added as segments of the length ``time`` with a ``window`` show
    them (:class:`Responses`), for the derivative ``order`` of the displacements."""
    a, b = (_smeared(q - s[:, None], window, time)[0] for q in (poles, poles.conj()))
    return np.asarray((np.einsum("fr,rkm->fkm", a, residues) + np.einsum("fr,rkm->fkm", b, residues.conj())) * (
        s ** order)[:, None, None])


class _Fit:
    """Poles for responses ``Y`` (lines, q) with the weights ``w`` (lines, q), one over the scatter of each part."""

    def __init__(self, s: np.ndarray, Y: np.ndarray, w: np.ndarray, window: str = "", time: float = math.inf) -> None:
        self.s, self.Y, self.w, self.window, self.time = s, Y, w, window, time
        self.rest = float(np.abs(s).max()) ** 2
        r = (w * Y).T
        self.y = np.concatenate([r.real, r.imag], axis=1)                                             # (q, 2 lines)

    def columns(self, p: np.ndarray) -> np.ndarray:
        """(lines, 2 poles + 2): what the real numbers Re A, Im A of each pole, L and U are multiplied by."""
        a, b = (_smeared(q - self.s[:, None], self.window, self.time)[0] for q in (p, p.conj()))
        return np.concatenate([np.stack([a + b, 1j * (a - b)], axis=2).reshape(len(self.s), -1),
                               (self.rest / self.s ** 2)[:, None], np.ones((len(self.s), 1), complex)], axis=1)

    def linear(self, p: np.ndarray, slopes: bool = False) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Residues of the poles ``p`` as (q, columns), what is left (q, 2 lines), and its derivative by ln ω, ln ζ."""
        P, W = self.columns(p), self.w.T[:, :, None]
        A = W * P[None]
        A = np.concatenate([A.real, A.imag], axis=1)
        size = np.linalg.norm(A, axis=1)
        size[size == 0.0] = 1.0
        Q, R = np.linalg.qr(A / size[:, None, :])
        c = np.linalg.solve(R + 1e-14 * np.eye(R.shape[1]), (np.swapaxes(Q, 1, 2) @ self.y[:, :, None]))[:, :, 0]
        left = self.y - np.einsum("qij,qj->qi", A / size[:, None, :], c)
        c = c / size
        if not slopes:
            return c, left, np.zeros(0)
        res = c[:, 0:2 * len(p):2] + 1j * c[:, 1:2 * len(p):2]                                            # (q, modes)
        w, z = np.abs(p), -p.real / np.abs(p)
        da, db = (_smeared(q - self.s[:, None], self.window, self.time)[1] for q in (p, p.conj()))
        J = []
        for dp in (p, w * (-z - 1j * z ** 2 / np.sqrt(1.0 - z ** 2))):
            d = W * (np.einsum("fr,qr->qfr", da * dp, res) + np.einsum("fr,qr->qfr", db * dp.conj(), res.conj()))
            d = np.concatenate([d.real, d.imag], axis=1)
            J.append(-(d - Q @ (np.swapaxes(Q, 1, 2) @ d)))
        return c, left, np.stack(J, axis=3).reshape(*left.shape, -1)                         # ω₁, ζ₁, ω₂, ζ₂, …

    def away(self, p: np.ndarray) -> np.ndarray:
        """(lines, q) absolute values of what the poles ``p`` leave, without the weights."""
        left = self.linear(p)[1]
        n = len(self.s)
        return np.asarray(np.hypot(left[:, :n], left[:, n:]).T / self.w)

    def gain(self, p: np.ndarray, new: complex) -> float:
        """By how much one pole more lowers the sum of squares if the others stay."""
        A, B = (np.concatenate([v.real, v.imag], axis=1) for v in (
            self.w.T[:, :, None] * self.columns(q)[None] for q in (p, np.array([new]))))
        Q = np.linalg.qr(A / np.maximum(np.linalg.norm(A, axis=1), 1e-300)[:, None, :])[0]
        B = B[:, :, :2]
        B = np.linalg.qr(B - Q @ (np.swapaxes(Q, 1, 2) @ B))[0]
        return float(((np.swapaxes(B, 1, 2) @ self.y[:, :, None]) ** 2).sum())

    def improve(self, p: np.ndarray, tight: float = 1e-6, most: int = 60) -> tuple[np.ndarray, float]:
        """The poles near ``p`` with the least sum of squares (Levenberg and Marquardt), until ln ω and ln ζ move by
        less than ``tight``."""
        _, left, J = self.linear(p, slopes=True)
        cost, damp = float((left ** 2).sum()), 1e-3
        for _ in range(most):
            g = np.einsum("qij,qi->j", J, left)
            N = np.einsum("qij,qik->jk", J, J)
            step = np.linalg.solve(N + damp * np.diag(np.maximum(np.diag(N), 1e-300)), -g)
            size = float(np.abs(step * np.tile([1.0, 0.1], len(p))).max())
            step = step * min(1.0, 0.1 / max(size, 1e-300))
            w = np.abs(p) * np.exp(step[0::2])
            z = np.clip(-p.real / np.abs(p) * np.exp(step[1::2]), 1e-7, 0.7)
            trial = w * (-z + 1j * np.sqrt(1.0 - z ** 2))
            _, left1, J1 = self.linear(trial, slopes=True)
            cost1 = float((left1 ** 2).sum())
            if cost1 <= cost:
                p, left, J, cost, damp = trial, left1, J1, cost1, max(0.1 * damp, 1e-12)
                if float(np.abs(step).max()) < tight:
                    break
            else:
                damp *= 8.0
                if damp > 1e12:
                    break
        return p, cost


def _scatter_of(away: np.ndarray, size: np.ndarray, top: np.ndarray) -> np.ndarray:
    """Variances (lines, q) of responses that were measured once, from what a sum of modes leaves, ``away`` (absolute
    values): one share of the largest value of each (``top``: its square), which is noise of the sensor, and one of the
    mean square ``size`` over the forces of the same sensor, which is noise of the forces; the same shares for all. A
    variance of its own for every line would take a mode that is still missing for noise."""
    E, X = away ** 2 / top, size / top
    best = (math.inf, 0.0, 0.0)
    for ratio in (0.0, *np.geomspace(1.0, 1e8, 17)):
        a = max(float((E / (1.0 + ratio * X)).mean()), 1e-30)
        best = min(best, (float(np.log(a * (1.0 + ratio * X)).mean()), a, float(ratio)))
    return np.asarray(best[1] * (1.0 + best[2] * X) * top)


def _one_by_one(fit: _Fit, p: np.ndarray, f: np.ndarray, band: tuple[float, float], df: float, most: int, each: float
                ) -> np.ndarray:
    """More modes for as long as the next one is worth its ``each`` numbers."""
    n, data = len(f), fit.y.size
    p, cost = fit.improve(p) if len(p) else (p, float((fit.linear(p)[1] ** 2).sum()))
    closed = np.zeros(n, bool)
    shut = 0
    while len(p) < most and data - (len(p) + 1) * each - 2 * len(fit.y) > 0 and shut < 4 and not closed.all():
        left = fit.linear(p)[1]
        rest = (left[:, :n] ** 2 + left[:, n:] ** 2).sum(axis=0)
        rest = np.convolve(np.pad(rest, 1, mode="edge"), [0.25, 0.5, 0.25], mode="valid")
        at = float(f[int(np.argmax(np.where(closed, -1.0, rest)))])
        z = np.repeat(np.geomspace(max(0.05 * df / at, 1e-5), 0.1, 9), 3)
        w0 = 2.0 * math.pi * (at + np.tile([-0.5, 0.0, 0.5], 9) * df)
        trial = w0 * (-z + 1j * np.sqrt(1.0 - z * z))
        new, cost1 = fit.improve(np.append(p, trial[int(np.argmax([fit.gain(p, v) for v in trial]))]))
        over = cost1 / max(data - len(new) * each - 2 * len(fit.y), 1)
        worth = cost - cost1 > max(over, 1.0) * each * math.log(data)
        w = np.abs(new) / (2.0 * math.pi)
        inside = bool(np.all((w >= band[0] / 1.5) & (w <= 1.5 * band[1]) & (-new.real / np.abs(new) < 0.5)))
        apart = len(new) < 2 or float(np.diff(np.sort(new.imag)).min()) > 1e-6 * float(new.imag.max())
        if worth and inside and apart:
            p, cost = new, cost1
        else:
            closed |= np.abs(f - at) <= max(2.0 * df, 0.02 * at)
            shut += 1
    return p


@cite("golub_pereyra_1973", note="residues eliminated from the search for the poles")
@cite("schwarz_1978", note="whether a mode is worth its numbers")
def fit_modes(r: Responses, band: tuple[float, float], order: int = 2, most: int = 20) -> ModalTest:
    """The modes in a ``band`` of frequencies (module notes). ``order``: 0 if the motions are displacements, 1 for
    velocities, 2 for accelerations. ``most``: modes that are looked for."""
    if order not in (0, 1, 2):
        raise ValueError("order: 0, 1 or 2 derivatives of a displacement")
    here = (r.f >= band[0]) & (r.f <= band[1])
    n, (_, k, m) = int(here.sum()), r.H.shape
    if n < 12:
        raise ValueError(f"the band from {band[0]:g} to {band[1]:g} holds {n} lines; a dozen is needed")
    f, s = r.f[here], 2j * math.pi * r.f[here] + r.added
    to = s[:, None, None] ** -order
    Y = (r.H[here] * to).reshape(n, -1)
    var = r.variance[here].reshape(n, -1)
    known = bool(np.isfinite(var).all() and var.max(initial=0.0) > 0.0)
    if known:                                               # the variance of a variance is large: a mean over 7 lines
        pad = np.pad(var, ((3, 3), (0, 0)), mode="edge")
        var = np.array([pad[i:i + 7].mean(axis=0) for i in range(n)])
        var = np.maximum(var, 1e-20 * np.abs(r.H[here].reshape(n, -1)).max(axis=0) ** 2 + 1e-300)
    scale = np.abs(to.reshape(n, 1))
    data, each, df = 2 * n * k * m, 2 + 2 * k * m, r.spacing
    size = np.abs(r.H[here]) ** 2
    top = np.maximum(size.max(axis=0), 1e-300).reshape(-1)
    size = np.broadcast_to(size.mean(axis=2, keepdims=True), size.shape).reshape(n, -1)
    fit = _Fit(s, Y, np.ones(Y.shape), r.window, r.time)
    p = np.zeros(0, complex)
    floors = [v for v in (3e-2, 3e-3, 3e-4, 3e-5) if not known or v ** 2 > 0.1 * float((var / top).mean())]
    for floor in (*floors, 0.0):                               # the largest things first: small ones look like scatter
        if not known:
            var = np.zeros(size.shape) if not len(p) else _scatter_of(fit.away(p) / scale, size, top)
        fit = _Fit(s, Y, np.sqrt(2.0 / (var + floor ** 2 * top + 1e-24 * top)) / scale, r.window, r.time)
        p = _one_by_one(fit, p, f, band, df, most, each * r.together)
    own = (np.abs(p) >= 2.0 * math.pi * band[0]) & (np.abs(p) <= 2.0 * math.pi * band[1])
    if not own.any():
        raise ValueError("no mode is seen in this band")
    p = fit.improve(p, 1e-10)[0]
    p = p[np.argsort(np.abs(p))]
    c, left, J = fit.linear(p, slopes=True)
    cost = float((left ** 2).sum())
    over = cost / max(data - len(p) * each - 2 * k * m, 1)
    cov = np.linalg.pinv(np.einsum("qij,qik->jk", J, J)) * max(over, 1.0) * r.together
    w, z = np.abs(p), -p.real / np.abs(p)
    ef, ez = np.zeros(len(p)), np.zeros(len(p))
    for i in range(len(p)):                                                                           # of ln ω and ln ζ
        ef[i] = w[i] * math.sqrt(max(cov[2 * i, 2 * i], 0.0)) / (2.0 * math.pi)
        ez[i] = z[i] * math.sqrt(max(cov[2 * i + 1, 2 * i + 1], 0.0))
    res = (c[:, 0:2 * len(p):2] + 1j * c[:, 1:2 * len(p):2]).T.reshape(len(p), k, m)
    low, high = c[:, -2].reshape(k, m) * fit.rest, c[:, -1].reshape(k, m)
    own = (w >= 2.0 * math.pi * band[0]) & (w <= 2.0 * math.pi * band[1])
    return ModalTest(w[own] / (2.0 * math.pi), ef[own], z[own], ez[own], res[own], p[own], low, high, over if known else
                     math.nan, (r.added - p[own].real) / math.pi / df, (float(band[0]), float(band[1])), order, (
                         p[~own], res[~own]))


def paired(f: Any, shapes: Any, f_test: Any, shapes_test: Any) -> list[tuple[int, int, float]]:
    """Which calculated mode is which measured one: (number of the measured mode, of the calculated one, MAC) for every
    measured mode, so that the sum of the MACs is largest; frequencies decide between modes that look alike at the
    points of the test (0.1 for a factor of two)."""
    A, B = np.asarray(shapes), np.asarray(shapes_test)
    C = np.array([[float(mac(B[:, [i]], A[:, [j]].astype(B.dtype))[0, 0]) if np.any(A[:, j]) else 0.0
                   for j in range(A.shape[1])] for i in range(B.shape[1])])
    far = np.abs(np.log2(np.asarray(f_test, float)[:, None] / np.maximum(np.asarray(f, float), 1e-300)[None, :]))
    i, j = linear_sum_assignment(C - 0.1 * far, maximize=True)
    return [(int(a), int(b), float(C[a, b])) for a, b in zip(i, j, strict=True)]
