"""What resonates, where the response is largest, and how sure that is.

Three frequencies belong to one resonance and are not the same: the natural frequency √λ of the undamped structure, the
frequency Im s of its free, decaying vibration, and the frequency at which a response is largest. For an oscillator with
the ratio ζ they are ω, ω√(1 − ζ²), and ω√(1 − 2ζ²) for the displacement, ω for the velocity, ω/√(1 − 2ζ²) for the
acceleration. A structure whose resonances overlap has fewer peaks than poles.

**The largest response of a band** (:func:`band_peak`) comes with a proof. The modal expansion of
:class:`~toporlogy.fem.frequency_response.ModalExpansion` is enclosed on intervals together with the bound of the modes
left out, and the intervals are split until the largest value is known to ``rtol``
(:mod:`toporlogy.solvers.enclosure`). A sweep of any density cannot do that: with a loss factor of 1e-3 a peak is as
wide as one thousandth of its frequency, and a sampled maximum between two samples may be any fraction of the true one.

**With a modulus that scatters** (:func:`scattered_peak`). If the modulus of the whole structure is s times the nominal
one, s₋ ≤ s ≤ s₊, and the loss factor or the damping ratios do not depend on the frequency, then ::

    H(ω; s) = C [s(1 + iη)K − ω²M]⁻¹B = H(ω/√s; 1)/s,

and a scatter of the modulus is a wider band of the nominal structure. With ω′ = ω/√s the response ωⁿ|H| is
s^{n/2−1}·ω′ⁿ|H(ω′)|, n = 0, 1, 2 for displacement, velocity, acceleration, and for a given ω′ it is largest for the
smallest s that keeps ω = ω′√s in the band: s₋, or (ω₋/ω′)² below ω₋/√s₋. So the largest value over all s is the larger
one of two proven maxima of the nominal structure ::

    s₋^{n/2−1} · max of ω′ⁿ|H| over [ω₋, ω₊]/√s₋        and        ω₋^{n−2} · max of ω′²|H| over [ω₋/√s₊, ω₋/√s₋].

For the acceleration both have the factor one. A scatter of ±10 % widens a band by about 5 % at each end; if this lets a
resonance in, the worst case is its peak, however rare it may be.

**Half power.** The width between the two frequencies at which the response is 1/√2 of its peak gives the damping:
with y = (ω₂² − ω₁²)/(ω₂² + ω₁²), structural damping has η = y exactly, viscous damping ζ = sin(½ atan y)
(:func:`damping_from_width`); the usual (ω₂ − ω₁)/ω is the limit of both for light damping. Close resonances spoil the
rule; ``overlap`` says so.

**Antiresonances** are zeros of the transfer function (:func:`~toporlogy.solvers.nonlinear_eigen.zeros_near`). At the
place where the force acts there is one between any two resonances that this place takes part in.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any, TypeVar

import numpy as np
import scipy.optimize as sopt

from toporlogy.core.damping import StructuralLoss
from toporlogy.fem.frequency_response import FrequencyResponse, ModalExpansion
from toporlogy.references import cite
from toporlogy.solvers.enclosure import Arc, BandMaximum, largest_over
from toporlogy.solvers.nonlinear_eigen import DampedPoles, damped_poles, zeros_near

__all__ = ["ORDERS", "ResonanceReport", "ScatteredPeak", "band_peak", "damping_from_width", "half_power",
           "over_scatter", "resonances", "scattered_peak", "separation"]

ORDERS = {"displacement": 0, "velocity": 1, "acceleration": 2}
_P = TypeVar("_P")


def _enough(fr: FrequencyResponse, hi: float, reach: float, k: int | None) -> int:
    """A number of modes that contains all below ``reach`` · ``hi``."""
    if k is not None:
        return int(k)
    most, k = fr.structure.free.size - 2, 12
    while True:
        k = min(k, most)
        m = fr.modes(k)
        if m.below >= (reach * hi) ** 2 or k == most:
            return int(np.searchsorted(m.lam, (reach * hi) ** 2)) + 1 if k < most else k
        k *= 2


def _check_damped(fr: FrequencyResponse, lo: float, hi: float) -> None:
    lam = fr.modes(1).lam
    inside = lam[(lam > lo ** 2) & (lam < hi ** 2)]
    lossless = fr.ratios.min() == 0.0 if fr.ratios is not None else (
        fr.alpha == 0.0 and complex(fr.modulus(0.5j * (lo + hi))).imag == 0.0)
    if lossless and inside.size:
        raise ValueError(f"without damping the response has no largest value: a natural frequency lies in the band "
                         f"(ω = {math.sqrt(inside[0]):.6g})")


@cite("boyd_balakrishnan_1990", note="their method is the independent reference of the tests; this one encloses")
def band_peak(fr: FrequencyResponse, forces: Any, places: Any, lo: float, hi: float, kind: str = "displacement",
              k: int | None = None, corrections: int = 2, rtol: float = 1e-4, base: Any = None) -> BandMaximum:
    """The largest response between the circular frequencies ``lo`` and ``hi`` with a proof (module notes): of one
    place to one force, or for several the root of the sum of squares over the places for the worst force pattern with
    the sum of squares one. ``kind``: displacement | velocity | acceleration. ``k``: number of modes (None: all below
    twice ``hi``). With materials that have a damping of their own, or single dampers, the small model of
    :meth:`~toporlogy.fem.frequency_response.FrequencyResponse.reduced` takes the place of the modes: its maximum is
    enclosed, and its distance to the structure is bounded at the frequencies of a fine grid. That needs some damping in
    every part. ``base``: direction of a unit acceleration of the supports instead of ``forces``; the acceleration is
    absolute then (the transmissibility), displacement and velocity are relative to the supports."""
    if kind not in ORDERS:
        raise ValueError(f"kind: one of {sorted(ORDERS)}")
    if not 0.0 < lo < hi:
        raise ValueError("0 < lo < hi is required")
    forces, rigid = _loaded(fr, forces, places, base)
    return _largest(fr, forces, places, lo, hi, ORDERS[kind], rigid if kind == "acceleration" else 0.0 * rigid, k,
                    corrections, rtol)


def _loaded(fr: FrequencyResponse, forces: Any, places: Any, base: Any) -> tuple[Any, np.ndarray]:
    """(forces, acceleration of the places with the supports): a moving base as a load."""
    if base is None:
        return forces, np.zeros((1, 1))
    if forces is not None:
        raise ValueError("give forces or a moving base")
    return fr.moving_base(base, places)


def _largest(fr: FrequencyResponse, forces: Any, places: Any, lo: float, hi: float, order: int, rigid: np.ndarray,
             k: int | None, corrections: int, rtol: float) -> BandMaximum:
    """Largest ω^order |H(ω)| + ``rigid`` between ``lo`` and ``hi``, enclosed."""
    if fr.coupled:
        small = fr.reduced(forces, places, lo, hi, 0.1 * rtol, k)
        if not small.proven:
            raise ValueError("a part has no damping at all: the largest response has no bound; give it a small loss "
                             "factor")
        return small.largest(order, rtol, rigid)
    n = _enough(fr, hi, 2.0, k)
    e = fr.expansion(forces, places, n, min(corrections, 1) if fr.ratios is not None else corrections)
    _check_damped(fr, lo, hi)

    def on(a: np.ndarray, b: np.ndarray) -> tuple[Arc, np.ndarray]:
        f, out = e.arc(a, b, order)
        return f + rigid[:, :, None], out
    return largest_over(on, lo, hi, rtol, _guesses(fr, e))


@dataclass(frozen=True)
class ScatteredPeak:
    """The largest response of a band, for any modulus between two multiples of the nominal one, lies between ``lower``
    and ``upper``: ``value`` was found at the circular frequency ``at`` with ``scale`` times the modulus; ``nominal``:
    the enclosure (lower, upper) for the nominal modulus."""

    value: float
    at: float
    scale: float
    lower: float
    upper: float
    nominal: tuple[float, float]


def scattered_peak(fr: FrequencyResponse, forces: Any, places: Any, lo: float, hi: float, scatter: tuple[float, float],
                   kind: str = "displacement", k: int | None = None, corrections: int = 2, rtol: float = 1e-4,
                   base: Any = None) -> ScatteredPeak:
    """:func:`band_peak` for the worst modulus between ``scatter[0]`` and ``scatter[1]`` times the nominal one, the same
    factor for the whole structure (module notes). The damping has to be loss factors or damping ratios of the modes
    that do not depend on the frequency."""
    a, b = (float(v) for v in scatter)
    if not 0.0 < a <= 1.0 <= b:
        raise ValueError("scatter: two multiples of the modulus around 1, the smaller one first")
    if fr.ratios is None and (fr.alpha or fr.viscous is not None or not all(
            g is None or isinstance(g, StructuralLoss) for _, g in fr.parts)):
        raise ValueError("with this damping another modulus is not another frequency: loss factors (StructuralLoss) or "
                         "damping ratios are required")
    nominal = band_peak(fr, forces, places, lo, hi, kind, k, corrections, rtol, base)
    load, rigid = _loaded(fr, forces, places, base)
    rest = rigid if kind == "acceleration" else 0.0 * rigid
    found = over_scatter(lambda c, d, n: _largest(fr, load, places, c, d, n, rest, k, corrections, rtol), lo, hi,
                         (a, b), ORDERS[kind])
    c, p, s = max(found, key=lambda f: f[0] * f[1].value)
    s = min(max(s if math.isfinite(s) else (lo / p.at) ** 2, a), b)
    return ScatteredPeak(c * p.value, p.at * math.sqrt(s), s, max(f[0] * f[1].lower for f in found),
                         max(f[0] * f[1].upper for f in found), (nominal.lower, nominal.upper))


def over_scatter(peak: Callable[[float, float, int], _P], lo: float, hi: float, scatter: tuple[float, float],
                 order: int) -> list[tuple[float, _P, float]]:
    """Law of the module notes: the largest ω^order |H| for all moduli in ``scatter`` is the largest (factor)·(peak)
    in the list of (factor, peak, multiple of the modulus); ``peak(lo, hi, order)`` belongs to the nominal modulus.
    The multiple is nan where it depends on the place ω′ of the peak: (lo/ω′)², within the scatter."""
    a, b = scatter
    if order == 2:                                                                       # the scale drops out: one band
        return [(1.0, peak(lo / math.sqrt(b), hi / math.sqrt(a), 2), math.nan if b > a else a)]
    out = [(a ** (0.5 * order - 1.0), peak(lo / math.sqrt(a), hi / math.sqrt(a), order), a)]
    if b > a:
        out.append((lo ** (order - 2.0), peak(lo / math.sqrt(b), lo / math.sqrt(a), 2), math.nan))
    return out


def _guesses(fr: FrequencyResponse, e: ModalExpansion) -> np.ndarray:
    """Places near the peaks of single modes, and next to them."""
    w = np.sqrt(np.maximum(e.lam, 0.0))
    w = w[w > 0.0]
    if e.ratios is not None:
        loss = 2.0 * np.broadcast_to(e.ratios, e.lam.shape)[-w.size:]
        stiff = np.ones(w.size)
    else:
        g = np.asarray(e.modulus(1j * w), complex)
        loss, stiff = (g.imag + e.alpha / w) / g.real, g.real
    top = w * np.sqrt(stiff)
    return np.concatenate([top * (1.0 + a * loss) for a in (-2.0, -0.5, 0.0, 0.5, 2.0)])


# --------------------------------------------------------------------------------------------------- half power
def half_power(magnitude: Callable[[float], float], peak: float, reach: tuple[float, float]
               ) -> tuple[float, float] | None:
    """The two frequencies next to ``peak`` at which the ``magnitude`` is 1/√2 of its value there; None when it does not
    fall so far inside ``reach``."""
    level = magnitude(peak) / math.sqrt(2.0)
    out = []
    for end in reach:
        step, a = (end - peak) * 1e-6, peak
        while True:
            b = peak + step
            if (b - end) * (end - peak) >= 0.0:
                b = end
            if magnitude(b) <= level:
                out.append(float(sopt.brentq(lambda x: magnitude(x) - level, a, b, xtol=1e-15 * peak, rtol=1e-14)))
                break
            if b == end:
                return None
            a, step = b, 1.3 * step
    return out[0], out[1]


def damping_from_width(lower: float, upper: float, kind: str = "structural") -> float:
    """Loss factor η (``structural``) or damping ratio ζ (``viscous``) from the half-power frequencies of the
    displacement of one resonance (module notes)."""
    if not 0.0 < lower < upper:
        raise ValueError("0 < lower < upper is required")
    y = (upper ** 2 - lower ** 2) / (upper ** 2 + lower ** 2)
    if kind == "structural":
        return y
    if kind == "viscous":
        return math.sin(0.5 * math.atan(y))
    raise ValueError("kind: structural | viscous")


# -------------------------------------------------------------------------------------------------------- report
@dataclass(frozen=True)
class ResonanceReport:
    """The resonances of one transfer function whose poles have ``lo`` ≤ Im s ≤ ``hi``: ``number`` of the undamped mode,
    ``undamped`` frequency √λ, ``poles`` and ``residues``; ``peak`` frequency and ``value`` of |H| next to each pole
    (nan where it has no peak of its own), the half-power frequencies ``width`` (k, 2); ``overlap``: sum of the half
    widths of a pole and its neighbour over their distance, above 1 they are one peak. ``zeros`` of the function in the
    band, and its largest value ``maximum`` with the proof. Circular frequencies."""

    kind: str
    number: np.ndarray
    undamped: np.ndarray
    poles: DampedPoles
    residues: np.ndarray
    peak: np.ndarray
    value: np.ndarray
    width: np.ndarray
    overlap: np.ndarray
    zeros: np.ndarray
    maximum: BandMaximum

    @property
    def quality(self) -> np.ndarray:
        """Peak frequency over half-power width, nan where the response does not fall to half its power."""
        return np.asarray(self.peak / (self.width[:, 1] - self.width[:, 0]))

    def table(self) -> list[dict[str, Any]]:
        """One record for each resonance, frequencies in Hz."""
        t = 2.0 * math.pi
        rows = []
        for i in range(self.number.size):
            q = self.quality[i]
            rows.append({"mode": int(self.number[i]), "undamped_hz": float(self.undamped[i] / t),
                         "damped_hz": float(self.poles.damped[i] / t), "damping_ratio": float(self.poles.ratio[i]),
                         "peak_hz": _or_none(self.peak[i] / t), "peak_value": _or_none(self.value[i]),
                         "half_power_hz": [_or_none(x / t) for x in self.width[i]], "quality": _or_none(q),
                         "overlap": float(self.overlap[i]),
                         "residue": [float(self.residues[i].real), float(self.residues[i].imag)]})
        return rows


def _or_none(x: float) -> float | None:
    return float(x) if math.isfinite(x) else None


def resonances(fr: FrequencyResponse, force: Any, place: Any, lo: float, hi: float, kind: str = "displacement",
               k: int | None = None, corrections: int = 2, rtol: float = 1e-4) -> ResonanceReport:
    """Everything about the resonances of the transfer function from one ``force`` to one ``place`` in the band
    (module notes)."""
    top = band_peak(fr, force, place, lo, hi, kind, k, corrections, rtol)
    n = _enough(fr, hi, 2.0, k)
    b, c = fr.pattern(force), fr.pattern(place)
    if b.shape[1] != 1 or c.shape[1] != 1:
        raise ValueError("one force and one place are required")
    if fr.ratios is not None:
        raise ValueError("poles need a damping of the structure, not ratios of its modes")
    e, m, order = fr.expansion(force, place, n, corrections), fr.modes(n), ORDERS[kind]
    p = damped_poles(fr.operator, m.lam, m.Phi)
    first, every = m.lam.size - p.s.size, p.s
    use = np.flatnonzero((p.damped >= lo) & (p.damped <= hi))
    p = DampedPoles(p.s[use], p.X[:, use], p.backward[use], p.n_factor)
    R = p.residues(b, c)[0, 0]

    def size(w: float) -> float:
        return float(abs(e.contributions(w).sum()) * w ** order)
    s = p.s
    gaps = np.abs(np.diff(s.imag))
    pair = (np.abs(s.real[:-1]) + np.abs(s.real[1:])) / np.maximum(gaps, 1e-300)
    overlap = np.maximum(np.append(pair, 0.0), np.insert(pair, 0, 0.0)) if s.size else np.zeros(0)
    peak, value, width = np.full(s.size, np.nan), np.full(s.size, np.nan), np.full((s.size, 2), np.nan)
    if s.size:                                       # local maxima on a grid that is dense next to every pole
        half = np.maximum(np.abs(s.real), 1e-12 * np.abs(s))
        near = s.imag[:, None] + half[:, None] * np.sinh(np.linspace(-4, 4, 97))
        x = np.unique(np.clip(np.concatenate([near.ravel(), np.linspace(lo, hi, 401)]), lo, hi))
        v = np.abs(e.contributions(x).sum(axis=2)[0, 0]) * x ** order
        for j in np.flatnonzero((v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:])) + 1:
            best = sopt.minimize_scalar(lambda q: -size(q), bounds=(x[j - 1], x[j + 1]), method="bounded",
                                        options={"xatol": 1e-10 * float(x[j])})
            at, high = float(best.x), -float(best.fun)
            i = int(np.argmin(np.abs(at - s.imag) / np.maximum(np.abs(s.real), 1e-300)))
            if not value[i] > high:                  # the largest peak of a pole is its own
                peak[i], value[i] = at, high
                h = half_power(size, at, (lo, hi))
                width[i] = (np.nan, np.nan) if h is None else h
    # a mode that this place does not take part in makes a pole and a zero at one place: no antiresonance
    space = np.hstack([m.Phi, *(_static(fr, x) for x in (b, c))])
    z = zeros_near(fr.operator, b[:, 0], c[:, 0], space, lo, hi)
    z = np.array([x for x in z if not (np.abs(every - x) <= 1e-7 * abs(x)).any()], complex)
    return ResonanceReport(kind, use + first + 1, np.sqrt(m.lam[first:][use]), p, R, peak, value, width, overlap, z,
                           top)


def _static(fr: FrequencyResponse, b: np.ndarray) -> np.ndarray:
    """T(iω)⁻¹b well below the first elastic mode, where a free structure has an answer too."""
    lam = fr.modes(1).lam
    return np.asarray(fr.operator.solve(0.1j * math.sqrt(float(lam[lam > 1e-9 * lam[-1]][0])), b).real)


def separation(frequencies: Any, excitations: Any) -> list[tuple[int, float]]:
    """For every excitation frequency the nearest of ``frequencies`` (its index) and the margin (f − f_e)/f_e, positive
    when the structure lies above the excitation."""
    f, x = np.asarray(frequencies, float).reshape(-1), np.asarray(excitations, float).reshape(-1)
    if not f.size or not (x > 0.0).all():
        raise ValueError("natural frequencies, and excitation frequencies > 0, are required")
    j = np.abs(f[:, None] - x[None, :]).argmin(axis=0)
    return [(int(i), float(f[i] / q - 1.0)) for i, q in zip(j, x, strict=True)]
