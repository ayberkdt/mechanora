"""Random vibration of a structure under several inputs at once that belong together: forces, a base that shakes along
several axes and turns, or supports that shake each in its own way.

The inputs x(t) have a matrix of spectra S(f) that is physical at every frequency
(:class:`~toporlogy.core.cross_spectra.CrossSpectra`). The answer is a sum of shapes, real vectors over the whole
structure, times coordinates that depend on the frequency only::

    u = Σ_i φ_i Σ_j p_ij x_j/(g λ_i − z)  +  Σ_j W_j x_j/g  +  Σ_j R_j X_j,        Ẍ_j = x_j

with the modes, the static answer W_j of those left out, and the motion R_j that the supports give the structure when it
follows without delay (none for forces). Everything stationary about the answer is in three small matrices, the
covariances of the coordinates with themselves and with their rates: the RMS value of any linear result at any point,
RMS and largest von Mises stresses, momenta, forces. They are integrals over the frequency, with Gauss points between
the points of a grid that is dense at every resonance.

**What is left out.** For chosen places the bound of :class:`~toporlogy.fem.frequency_response.ModalExpansion` holds at
every frequency, and by Minkowski the RMS value is wrong by no more than the root of ∫(Σ_j |E_j| √S_jj)² df.

**Axes.** The motions of a base that is rigid are columns of :func:`~toporlogy.fem.body_motion.rigid_motions`:
translations along any axes and rotations about any point, all at once. Three tests one axis at a time add up to a test
with all three axes only when the axes are independent; the coherences say what is different otherwise.

**Supports that move apart** (:func:`separate_supports`) strain the structure even when it follows slowly. That part has
the displacements of the supports as coordinates, −x/ω², so that it lives at the low end of the band: a spectrum of
accelerations that begins at 20 Hz knows nothing of what happens below.

**Limits.** Linear behaviour, one damping function for the whole structure or a ratio for each mode, stationary Gaussian
inputs for all statements about peaks. Displacements and velocities are relative to the supports (to the motion R when
they move apart), accelerations are absolute. For materials with a damping of their own use
:meth:`~toporlogy.fem.frequency_response.FrequencyResponse.reduced` and :func:`random_answer`.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.cross_spectra import CrossSpectra, autocorrelation, largest_of
from toporlogy.core.irregular_noise import modulated_covariance
from toporlogy.core.random_vibration import rms_von_mises
from toporlogy.core.spectral_fatigue import PlaneDamage, plane_damage
from toporlogy.core.stress_peaks import StressProcess
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal_analysis import StructuralModel
from toporlogy.solvers.eigen_count import SpectrumCounter

__all__ = ["MultiAxisRandom", "RandomAnswer", "RandomStress", "frequency_panels", "random_answer",
           "separate_supports"]

_ORDER = {"displacement": 0, "velocity": 1, "acceleration": 2}
_GAUSS = np.polynomial.legendre.leggauss(4)


def frequency_panels(lo: float, hi: float, resonances: Any, corners: Any = (), n: int = 141, base: int = 200
                     ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(edges, points, weights) for integrals over the frequencies [lo, hi]: Gauss points between ``base`` frequencies
    in geometric steps, the ``corners`` and ``n`` points about each of the ``resonances`` (rows of frequency and
    damping ratio), dense where the answer changes."""
    if not 0.0 < lo < hi:
        raise ValueError("0 < lo < hi is required")
    parts = [np.geomspace(lo, hi, base), np.asarray(corners, float).reshape(-1)]
    for f, z in np.asarray(resonances, float).reshape(-1, 2):
        parts.append(f + max(z, 1e-9) * f * np.sinh(np.linspace(-7.0, 7.0, n)))
    e = np.concatenate(parts)
    e = np.unique(np.concatenate([[lo, hi], e[(e > lo) & (e < hi)]]))
    m, h = 0.5 * (e[1:] + e[:-1]), 0.5 * np.diff(e)
    return e, (m[:, None] + h[:, None] * _GAUSS[0]).ravel(), (h[:, None] * _GAUSS[1]).ravel()


# ------------------------------------------------------------------------------------------------- at chosen places
@dataclass(frozen=True)
class RandomAnswer:
    """The answer y of p places to the inputs ``spectra``: transfer functions ``value`` (p, inputs, points) at the
    ``frequency`` points (Hz) with their ``weight`` for integrals, and a bound of their ``error`` or None."""

    spectra: CrossSpectra
    frequency: np.ndarray
    weight: np.ndarray
    value: np.ndarray
    error: np.ndarray | None = None

    def _times_root(self) -> np.ndarray:
        """(points, p, sources): X with S_y = X Xᴴ."""
        return np.asarray(np.moveaxis(self.value, 2, 0) @ self.spectra.factor(self.frequency))

    @property
    def spectrum(self) -> np.ndarray:
        """(points, p, p): spectra and cross spectra of the answers at ``frequency``."""
        X = self._times_root()
        return np.asarray(X @ X.conj().swapaxes(1, 2))

    def covariance(self, order: int = 0) -> np.ndarray:
        """(p, p) covariance of the ``order``-th time derivative."""
        X = self._times_root()
        q = self.weight * (2.0 * math.pi * self.frequency) ** (2 * order)
        return np.einsum("f,fai,fbi->ab", q, X, X.conj(), optimize=True).real

    @property
    def rms(self) -> np.ndarray:
        return np.asarray(np.sqrt(np.diag(self.covariance())))

    @property
    def bound(self) -> np.ndarray:
        """(p,): the RMS values are wrong by no more (infinite when no error is known)."""
        if self.error is None:
            return np.full(self.value.shape[0], np.inf)
        s = np.sqrt(np.maximum(np.einsum("fjj->fj", self.spectra(self.frequency)).real, 0.0))
        return np.asarray(np.sqrt((np.einsum("pjf,fj->pf", self.error, s) ** 2) @ self.weight))

    def largest(self, duration: float, probability: float = 0.5) -> np.ndarray:
        """(p,): the levels that |y| does not pass in ``duration`` with ``probability``
        (:func:`~toporlogy.core.cross_spectra.largest_of`)."""
        m0, m2 = np.diag(self.covariance()), np.diag(self.covariance(1)) / (4.0 * math.pi ** 2)
        return np.array([largest_of(float(a), float(b), duration, probability) for a, b in zip(m0, m2, strict=True)])

    def coherence(self) -> np.ndarray:
        """(points, p, inputs): share |S_yx|²/(S_yy S_xx) of the answer that a linear function of this input alone could
        give. Coherent inputs share it, so that these numbers need not add up to one."""
        S = self.spectra(self.frequency)
        H = np.moveaxis(self.value, 2, 0)
        cross = H @ S
        yy, xx = np.einsum("fpp->fp", cross @ H.conj().swapaxes(1, 2)).real, np.einsum("fjj->fj", S).real
        return np.asarray(np.abs(cross) ** 2 / np.maximum(yy[:, :, None] * xx[:, None, :], 1e-300))

    def autocorrelation(self, place: int, lag: Any) -> np.ndarray:
        """E[y(t) y(t + lag)] of one place."""
        return autocorrelation(self.frequency, self.spectrum[:, place, place].real, lag)


def random_answer(transfer: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray | None]], spectra: CrossSpectra,
                  resonances: Any) -> RandomAnswer:
    """:class:`RandomAnswer` from any transfer functions: ``transfer(omega)`` returns the values (places, inputs,
    frequencies) and a bound of their error or None; ``resonances``: rows (frequency in Hz, damping ratio)."""
    _, f, w = frequency_panels(*spectra.band, resonances, spectra.corners)
    H, E = transfer(2.0 * math.pi * f)
    return RandomAnswer(spectra, f, w, np.asarray(H), E)


# ----------------------------------------------------------------------------------------------------- the structure
@dataclass(frozen=True)
class RandomStress:
    """RMS von Mises stresses ``rms`` (elements,) and what is needed for their peaks and for fatigue: stresses of the
    ``shapes`` (elements, components, coordinates), covariances of the coordinates and of their rates, and the spectral
    ``moments`` (6, coordinates, coordinates) ∫f^j Re S df, j out of
    :data:`~toporlogy.core.spectral_fatigue.ORDERS`."""

    rms: np.ndarray
    shapes: np.ndarray
    covariance: np.ndarray
    rate: np.ndarray
    cross: np.ndarray
    moments: np.ndarray

    def damage(self, C: float, k: float, kind: str = "normal", method: str = "alpha_075",
               elements: Any = None) -> PlaneDamage:
        """Damage in a unit of time on the worst plane of every element (or of ``elements``) for the S–N line
        N = C Δs^−k: ``kind`` normal | shear (:mod:`toporlogy.core.spectral_fatigue`)."""
        s = self.shapes if elements is None else self.shapes[np.asarray(elements, np.int64)]
        return plane_damage(np.einsum("ear,jrs,ebs->ejab", s, self.moments, s, optimize=True), C, k, kind, method)

    def process(self, element: int) -> StressProcess:
        """The stress of one element as a random process, for its share above a level and its largest value."""
        s = self.shapes[int(element)]
        return StressProcess(s @ self.covariance @ s.T, s @ self.rate @ s.T, s @ self.cross @ s.T)


class MultiAxisRandom:
    """See the module notes. ``response``: the structure with its damping; ``forces``: places or columns of forces, one
    for each input of ``spectra`` (force²/Hz); or ``motion`` (ndof, inputs): motion of the whole structure for a unit
    of each support acceleration (acceleration²/Hz). ``strained``: this motion deforms the structure (supports that
    move apart). ``k`` modes; None: all up to 1.5 times the highest frequency of the spectra."""

    def __init__(self, response: FrequencyResponse, spectra: CrossSpectra, forces: Any = None, motion: Any = None,
                 strained: bool = False, k: int | None = None) -> None:
        s = response.structure
        if (forces is None) == (motion is None):
            raise ValueError("give forces, or the motion of the supports")
        self.response, self.spectra, self.strained = response, spectra, bool(strained)
        if motion is None:
            self.load, self.motion = np.asarray(response.pattern(forces)), None
        else:
            R = np.asarray(motion, float).reshape(s.ndof, -1)
            self.motion = R
            self.load = s.on_free(-np.column_stack([np.asarray(s.whole @ r).reshape(-1) for r in R.T]))
        if self.load.shape[1] != spectra.size:
            raise ValueError(f"{spectra.size} inputs have spectra, {self.load.shape[1]} act")
        g = None if response.ratios is not None else response.modulus
        lo, hi = spectra.band
        most, n = s.free.size - 2, min(10, s.free.size - 2) if k is None else int(k)
        m = response.modes(n)
        while k is None and m.below < (3.0 * math.pi * hi) ** 2 and m.lam.size < most:
            n = min(2 * n, most)
            m = response.modes(n)
        lam, Phi = m.lam, m.Phi
        if motion is not None and not lam[0] > 0.0:
            raise ValueError("a structure that is not held has no motion relative to its supports")
        self.k, self._g = lam.size, g
        self._lam, self._part = lam, Phi.T @ self.load
        full = s.on_all(np.hstack([Phi, response.beyond(self.k)[1](self.load)]))
        self.shapes = full if self.motion is None else np.hstack([full, self.motion])
        w = np.sqrt(np.maximum(lam, 0.0))
        self._w = w
        self._ratio = np.zeros(0)
        if response.ratios is not None:
            z = np.broadcast_to(response.ratios, lam.shape) if response.ratios.size == 1 else response.ratios[:self.k]
            self._ratio, at = np.asarray(z), w
        else:
            at = w
            for _ in range(20):                                                       # where ω² = λ Re g(iω)
                gi = np.asarray((g or _one)(1j * at), complex)
                at = np.sqrt(np.maximum(lam * gi.real, 0.0))
            z = 0.5 * np.asarray((g or _one)(1j * at), complex).imag * lam / np.maximum(at, 1e-300) ** 2 \
                + 0.5 * response.alpha / np.maximum(at, 1e-300)
        on = w > 1e-3 * w[-1]
        self.resonances = np.column_stack([at, z])[on] / np.array([2.0 * math.pi, 1.0])
        self.edges, self.frequency, self.weight = frequency_panels(lo, hi, self.resonances, spectra.corners)
        self._cache: dict[tuple[int, int, bool], np.ndarray] = {}

    # --------------------------------------------------------------------------------------------- the coordinates
    def coordinates(self, f: Any, order: int = 0) -> np.ndarray:
        """(shapes, inputs, frequencies): coordinates of ``shapes`` for unit inputs, times (iω)^``order``."""
        w = 2.0 * math.pi * np.atleast_1d(np.asarray(f, float))
        m = self.spectra.size
        if self._ratio.size:
            d = self._lam[:, None] - w ** 2 + 2j * (self._ratio * self._w)[:, None] * w
            rest = np.ones(w.size, complex)
        else:
            g = np.asarray((self._g or _one)(1j * w), complex)
            d, rest = g * self._lam[:, None] - w ** 2 + 1j * self.response.alpha * w, 1.0 / g
        q = [self._part[:, :, None] / d[:, None, :], np.eye(m)[:, :, None] * rest]
        if self.motion is not None:
            q.append(np.eye(m)[:, :, None] * (-1.0 / w ** 2 + 0j))
        return np.asarray(np.concatenate(q) * (1j * w) ** order)

    def _covariance(self, a: int, b: int, motion: bool) -> np.ndarray:
        """Re ∫ (iω)^a Q S Qᴴ (−iω)^b df over the coordinates, those of the motion of the supports only on demand."""
        key = (a, b, motion)
        if key not in self._cache:
            X = np.einsum("rjf,fjs->rsf", self.coordinates(self.frequency), self.spectra.factor(self.frequency))
            if self.motion is not None and not motion:
                X[-self.spectra.size:] = 0.0
            w = 2.0 * math.pi * self.frequency
            t = self.weight * ((1j * w) ** a * (-1j * w) ** b)
            Y = X.reshape(len(X), -1)
            self._cache[key] = np.real((Y * np.tile(t, X.shape[1])) @ Y.conj().T)
        return self._cache[key]

    # ------------------------------------------------------------------------------------------------- whole fields
    def covariance(self, of: str = "acceleration", rate: int = 0) -> np.ndarray:
        """Covariance of the coordinates of ``shapes`` for ``of`` (displacement | velocity | acceleration), or of its
        ``rate``-th time derivative: C with RMS² = diag(R shapes C shapesᵀ Rᵀ) for every linear result R."""
        n = _kind(of) + rate
        return self._covariance(n, n, n >= 2 or self.strained)

    def rms(self, of: str = "acceleration") -> np.ndarray:
        """(ndof,) RMS values of all degrees of freedom."""
        C = self.covariance(of)
        return np.asarray(np.sqrt(np.maximum(np.einsum("nr,rs,ns->n", self.shapes, C, self.shapes, optimize=True),
                                             0.0)))

    def stress(self, field: Callable[[np.ndarray], np.ndarray]) -> RandomStress:
        """Stresses from ``field(u)`` (elements, components in Voigt order) for displacements u (ndof,)."""
        S = np.stack([np.asarray(field(v), float) for v in self.shapes.T], axis=2)
        if self.motion is not None and not self.strained:
            S[:, :, -self.spectra.size:] = 0.0                                                         # a rigid motion
        C = self._covariance(0, 0, self.strained)
        rate = self._covariance(1, 1, self.strained)
        X = np.einsum("rjf,fjs->rsf", self.coordinates(self.frequency), self.spectra.factor(self.frequency))
        if self.motion is not None and not self.strained:
            X[-self.spectra.size:] = 0.0
        Y = X.reshape(len(X), -1)
        one, less, more = (np.real((Y * np.tile(self.weight * self.frequency ** j, X.shape[1])) @ Y.conj().T)
                           for j in (1.0, 0.75, 1.5))
        q = 4.0 * math.pi ** 2
        four = self._covariance(2, 2, self.strained) / q ** 2
        return RandomStress(rms_von_mises(S, C), S, C, rate, self._covariance(0, 1, self.strained),
                            np.stack([C, one, rate / q, four, less, more]))

    # ------------------------------------------------------------------------------------------------ chosen places
    def at(self, places: Any, of: str = "acceleration") -> RandomAnswer:
        """The answer of ``places`` with the bound of what the modes left out change."""
        n, a = _kind(of), np.asarray(places)
        w = 2.0 * math.pi * self.frequency
        S = self.shapes[np.atleast_1d(a)] if a.dtype.kind in "iu" and a.ndim <= 1 else a.reshape(
            len(self.shapes), -1).T @ self.shapes
        if self.motion is not None and n < 2 and not self.strained:
            S = S[:, :-self.spectra.size]
        full = np.zeros((self.response.structure.ndof, self.load.shape[1]))
        full[self.response.structure.free] = self.load
        E = self.response.expansion(full, places, self.k, 1).bound(w) * w ** n
        return RandomAnswer(self.spectra, self.frequency, self.weight,
                            np.einsum("pr,rjf->pjf", S, self.coordinates(self.frequency, n)[:S.shape[1]]), E)

    # ------------------------------------------------------------------------------------------ a level that changes
    def modulated(self, envelope: Any, times: Any, of: str = "displacement") -> np.ndarray:
        """(times, ndof) RMS values while the level of all spectra follows ``envelope`` (rows: time, factor), from rest:
        ``of`` displacement | velocity, relative to the supports. The spectra are taken as constant over the width of
        each resonance; modes outside the band and the static answer of those left out are not included."""
        n = _kind(of)
        if n > 1 or self.strained:
            raise ValueError("displacement or velocity relative to supports that move together")
        f, z = self.resonances.T
        if f.size != self.k:
            raise ValueError("a structure that is held is required")
        mean = np.sqrt(np.multiply.outer(f, f))
        lo, hi = self.spectra.band
        S = self.spectra(np.clip(mean, lo, hi).ravel()).real.reshape(self.k, self.k, *(self.spectra.size,) * 2)
        S = S * ((mean >= lo) & (mean <= hi))[:, :, None, None]
        C = modulated_covariance(2.0 * math.pi * f, z, self._part, S, envelope, times)
        a = slice(n * self.k, (n + 1) * self.k)
        P = self.shapes[:, :self.k]
        return np.asarray(np.sqrt(np.maximum(np.einsum("nr,trs,ns->tn", P, C[:, a, a], P, optimize=True), 0.0)))


def _one(s: np.ndarray) -> np.ndarray:
    return np.ones(np.shape(s), complex)


def _kind(of: str) -> int:
    if of not in _ORDER:
        raise ValueError(f"of: displacement | velocity | acceleration, got {of!r}")
    return _ORDER[of]


# ------------------------------------------------------------------------------------------------ separate supports
def separate_supports(structure: StructuralModel, dofs: Any, motions: Any) -> tuple[StructuralModel, np.ndarray]:
    """(structure held at ``dofs``, shapes (ndof, m)): the shapes are what the structure does, without delay, when its
    supports move by the columns of ``motions`` (len(dofs), m). In ``structure`` these degrees of freedom are free; held
    alone they must leave it no motion. Give the shapes to :class:`MultiAxisRandom` as ``motion``, ``strained``."""
    s = structure
    place = np.full(s.ndof, -1, np.int64)
    place[s.free] = np.arange(s.free.size)
    d = place[np.atleast_1d(np.asarray(dofs, np.int64))]
    if (d < 0).any() or np.unique(d).size != d.size:
        raise ValueError("the supports must be free, and given once, in the structure")
    G = np.asarray(motions, float).reshape(d.size, -1)
    f = np.setdiff1d(np.arange(s.free.size), d)
    K, M = sp.csr_matrix(s.K), sp.csr_matrix(s.M)
    held = replace(s, K=sp.csr_matrix(K[f][:, f]), M=sp.csr_matrix(M[f][:, f]), free=s.free[f], order=None, blocks=None,
                   follow=None if s.follow is None else sp.csr_matrix(s.follow[:, f]))
    z = np.zeros((s.free.size, G.shape[1]))
    z[d] = G
    z[f] = -np.asarray(SpectrumCounter(held.K, held.M).at(0.0).refined(np.asarray(K[f][:, d] @ G)))
    return held, s.on_all(z)
