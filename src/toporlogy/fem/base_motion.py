"""A structure on supports that move together: harmonic, random and transient motion and shock spectra from its modes,
with the static answer of the modes that were left out.

With M-orthonormal modes φ_i, ω_i² = λ_i, the participation Γ_i = φ_iᵀ M r for a rigid motion r of the supports, and
h_i = 1/(λ_i − ω² + 2iζ_i ω_i ω), a unit base acceleration gives the relative displacement u and the absolute
acceleration a::

    u = −Σ_i φ_i Γ_i h_i − [K⁻¹ M r − Σ_i φ_i Γ_i/λ_i],     a = Σ_i φ_i Γ_i (1 + ω² h_i) + [r − Σ_i φ_i Γ_i]

Here 1 + ω² h_i = (λ_i + 2iζ_i ω_i ω) h_i is the transmissibility of the oscillator i. The brackets do not depend on ω:
they are one more shape, the *rest*, that follows the base without delay. With it the answer to a slow motion is exact
for any number of modes. The effective masses Γ_i² of all modes add up to (Mr)ᵀ M⁻¹ (Mr) on the free degrees of freedom:
the whole mass rᵀMr less the part that the supports carry directly, which a finer mesh makes smaller.

The shapes are full vectors, so every linear result R u (a strain, a force in a bolt, a stress at a point) has the
shapes R·``displacement`` and the same coordinates. Linear behaviour, one direction, all supports move alike.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.cross_spectra import combine_correlated, cqc_correlation
from toporlogy.core.random_vibration import PSD, resonance_grid
from toporlogy.core.shock import combine_modes, largest_displacement, oscillator_history, shock_spectrum

__all__ = ["BaseMotion", "base_motion"]


@dataclass(frozen=True)
class BaseMotion:
    """``eigenvalue`` λ (k,), damping ratios ``zeta`` (k,), ``effective_mass`` (k,), ``total_mass`` rᵀMr,
    ``displacement`` and ``acceleration`` (n, k + 1): shapes of the k modes and of the rest for a unit base
    acceleration, in the full vector of the degrees of freedom."""

    eigenvalue: np.ndarray
    zeta: np.ndarray
    effective_mass: np.ndarray
    total_mass: float
    displacement: np.ndarray
    acceleration: np.ndarray

    @property
    def omega(self) -> np.ndarray:
        return np.asarray(np.sqrt(np.maximum(self.eigenvalue, 0.0)))

    @property
    def frequency(self) -> np.ndarray:
        """Natural frequencies in Hz."""
        return self.omega / (2.0 * np.pi)

    def coordinates(self, f: Any) -> tuple[np.ndarray, np.ndarray]:
        """Complex coordinates (k + 1, nf) of ``displacement`` and of ``acceleration`` at the frequencies ``f`` (Hz)."""
        w = 2.0 * np.pi * np.atleast_1d(np.asarray(f, float))
        h = 1.0 / (self.eigenvalue[:, None] - w ** 2 + 2j * self.zeta[:, None] * self.omega[:, None] * w)
        one = np.ones((1, w.size), complex)
        return np.vstack([h, one]), np.vstack([1.0 + w ** 2 * h, one])

    def covariance(self, psd: PSD, n: int = 400, factor: float = 1.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(frequencies, covariances of the coordinates of ``displacement`` and of ``acceleration``) for the base
        spectrum ``factor``·``psd``, on a grid that is refined at every resonance."""
        lo, hi = psd.frequency[0], psd.frequency[-1]
        peaks = [(float(v), float(z)) for v, z in zip(self.frequency, self.zeta, strict=True) if v < 4 * hi]
        f = np.unique(np.concatenate([resonance_grid(lo, hi, peaks, n), psd.frequency]))
        dw = np.zeros(f.size)
        dw[1:] += 0.5 * np.diff(f)
        dw[:-1] += 0.5 * np.diff(f)
        s = psd(f) * factor * dw
        qu, qa = self.coordinates(f)
        return f, np.asarray(np.real((qu * s) @ qu.conj().T)), np.asarray(np.real((qa * s) @ qa.conj().T))

    def rms(self, psd: PSD, n: int = 400) -> tuple[np.ndarray, np.ndarray]:
        """Root mean square of the relative displacement and of the absolute acceleration (n,), in the units of the
        spectrum: with g²/Hz the accelerations are in g, the displacements have to be multiplied by g."""
        _, cu, ca = self.covariance(psd, n)
        u, a = (np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", s, c, s, optimize=True), 0.0))
                for s, c in ((self.displacement, cu), (self.acceleration, ca)))
        return u, a

    @property
    def quality(self) -> np.ndarray:
        """Q = 1/(2ζ) of every mode, inf without damping."""
        with np.errstate(divide="ignore"):
            return np.where(self.zeta > 0.0, 0.5 / self.zeta, np.inf)

    def history(self, a: Any, dt: float, rows: Any, of: str = "acceleration") -> np.ndarray:
        """(len(rows), nt): history of the absolute ``"acceleration"`` or the relative ``"displacement"`` of the
        degrees of freedom ``rows`` for the base acceleration ``a`` with the step ``dt``."""
        if of not in ("acceleration", "displacement"):
            raise ValueError(f"of: acceleration | displacement, got {of!r}")
        shapes = (self.acceleration if of == "acceleration" else self.displacement)[np.asarray(rows)]
        q = [oscillator_history(a, dt, f, Q) for f, Q in zip(self.frequency, self.quality, strict=True)]
        # the shape of a mode is −φΓ and its coordinate the answer of an oscillator to +a, which is −z
        rows_of = [y if of == "acceleration" else -z for z, y in q]
        return np.asarray(shapes @ np.vstack([*rows_of, np.asarray(a, float)]))

    def shock(self, a: Any, dt: float, rule: str = "srss") -> tuple[np.ndarray, np.ndarray]:
        """Estimates (n,) of the largest relative displacement and absolute acceleration from the shock spectra of the
        base acceleration ``a`` at the natural frequencies; the rest takes part as one more mode with the largest base
        acceleration. ``rule``: :func:`~toporlogy.core.shock.combine_modes`, where ``"abs"`` is an upper bound, or
        ``"cqc"``, which keeps the signs of modes with frequencies that lie close together
        (:func:`~toporlogy.core.cross_spectra.cqc_correlation`)."""
        base = float(np.abs(np.asarray(a, float)).max())
        each = list(zip(self.frequency, self.quality, strict=True))
        y, z = (np.array([*(float(fn(a, dt, f, Q)[0]) for f, Q in each), base])
                for fn in (shock_spectrum, largest_displacement))
        if rule == "cqc":
            rho = np.eye(len(z))
            rho[:-1, :-1] = cqc_correlation(self.omega, self.zeta)
            return combine_correlated(self.displacement.T * z[:, None], rho), \
                combine_correlated(self.acceleration.T * y[:, None], rho)
        return combine_modes(np.abs(self.displacement.T) * z[:, None], rule), \
            combine_modes(np.abs(self.acceleration.T) * y[:, None], rule)


def base_motion(solve: Callable[[np.ndarray], np.ndarray], M: Any, r: np.ndarray, free: np.ndarray, lam: np.ndarray,
                Phi: np.ndarray, zeta: Any = 0.02, follow: Any = None) -> BaseMotion:
    """:class:`BaseMotion` of a structure with the mass matrix ``M`` (n, n) over all degrees of freedom, those of the
    supports included, the rigid motion ``r`` (n,) of the supports, the free degrees of freedom ``free``, eigenvalues
    ``lam`` (k,) and mass-normalised modes ``Phi`` (free, k); ``solve(b)`` = K⁻¹ b on the free ones; ``zeta``: one
    damping ratio or one for every mode. ``follow`` (n, free): all degrees of freedom from the free ones, where rigid
    faces, ties or points tie them to each other (that of :class:`~toporlogy.fem.modal_analysis.StructuralModel`)."""
    r = np.asarray(r, float)
    if M.shape != (r.size, r.size):
        raise ValueError(f"the mass matrix must cover all {r.size} degrees of freedom, got {M.shape}: the elements "
                         "next to the supports are part of the load")
    z = np.broadcast_to(np.asarray(zeta, float), lam.shape).copy()
    if not ((z >= 0.0) & (z < 1.0)).all():
        raise ValueError("damping ratios 0 <= zeta < 1 are required")
    if not (np.asarray(lam) > 0.0).all():
        raise ValueError("a structure that is not held has no motion relative to its supports")
    carried = np.asarray(M @ r).reshape(-1)
    Mr, total = carried[free] if follow is None else np.asarray(follow.T @ carried).reshape(-1), float(r @ carried)
    gam = Phi.T @ Mr
    us = np.asarray(solve(Mr)).reshape(-1)

    def whole(V: np.ndarray) -> np.ndarray:
        if follow is not None:
            return np.asarray(follow @ V)
        out = np.zeros((r.size, V.shape[1]))
        out[free] = V
        return out
    moved = Phi * gam
    acc = whole(np.column_stack([moved, -Phi @ gam]))
    acc[:, -1] += r
    return BaseMotion(np.asarray(lam, float), z, gam ** 2, total, -whole(np.column_stack([moved, us - Phi @ (
        gam / lam)])), acc)
