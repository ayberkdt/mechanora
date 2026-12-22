"""Random vibration of a structure on a shaken base: RMS acceleration and RMS von Mises stress from a base acceleration
spectrum, by modal superposition with the static answer of the modes left out.

With M-orthonormal modes φ_i, participation Γ_i = φ_iᵀ M r and h_i = 1/(λ_i − ω² + 2iζ_i ω_i ω), a unit base
acceleration along r gives (relative displacement u, absolute acceleration a)::

    u = −Σ_i φ_i Γ_i h_i − [K⁻¹ M r − Σ_i φ_i Γ_i/λ_i],     a = Σ_i φ_i Γ_i (1 + ω² h_i) + [r − Σ_i φ_i Γ_i]

The brackets do not depend on ω: they enter as one more "mode" with coordinate 1. The covariance of the coordinates is
integrated on a frequency grid refined about every resonance (:func:`toporlogy.core.random_vibration.resonance_grid`).
Stresses are element-centroid values of the solid material. Linear behaviour, one axis at a time, all base points move
together, Gaussian input.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.random_vibration import PSD, resonance_grid, rms_von_mises, von_mises_matrix
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.elements import D_iso, D_plane_stress, b_centroid_h8, b_centroid_q4
from toporlogy.fem.modal import Modal
from toporlogy.references import cite

__all__ = ["RandomResponse", "random_response"]


@dataclass(frozen=True)
class RandomResponse:
    """``frequencies`` (Hz), ``effective_mass`` (share of the mass along the axis per mode), ``acceleration_rms``
    (ndof, absolute, units of the base acceleration of the PSD), ``von_mises_rms`` (active elements), and
    ``grid`` / ``von_mises_psd`` (equivalent von Mises spectrum σ_v² density of element ``hottest``)."""

    frequencies: np.ndarray
    effective_mass: np.ndarray
    acceleration_rms: np.ndarray
    von_mises_rms: np.ndarray
    hottest: int
    grid: np.ndarray
    von_mises_psd: np.ndarray


@cite("segalman_2000", note="RMS von Mises from the covariance of the modal coordinates; record only")
@cite("preumont_1994", note="equivalent von Mises stress spectrum for fatigue; from memory")
def random_response(model: Modal, E_active: np.ndarray, rho_active: np.ndarray, psd: PSD, direction: Any, *,
                    zeta: float = 0.02, n_modes: int = 12, gravity: float = 1.0, E_solid: float = 1.0,
                    elements: np.ndarray | None = None, n_grid: int = 400) -> RandomResponse:
    """Response to the base spectrum ``psd`` (times ``gravity``²: 1 for a spectrum in the model's units, g for g²/Hz)
    along ``direction``. ``E_solid``: modulus of the solid for the stresses. ``elements``: active-element numbers among
    which the hottest is looked for (None = all)."""
    if not 0 < zeta < 1 or not gravity > 0:
        raise ValueError("0 < zeta < 1 and gravity > 0 are required")
    d, fr = model.domain, model.free
    r = np.tile(np.asarray(direction, float) / np.linalg.norm(direction), d.nn)
    k = min(int(n_modes), len(fr) - 1)
    lam, Phi = model.solve_numpy(E_active, rho_active, k)
    M = model.mass_matrix(rho_active)
    Mr = M @ r[fr]
    gam, total = Phi.T @ Mr, float(r[fr] @ Mr)
    omega = np.sqrt(np.maximum(lam, 0.0))
    static = Elasticity(d, model.fixed, elasticity=model.elastic.D)
    f0 = np.zeros(d.ndof)
    f0[fr] = Mr
    us = static.solve_numpy(E_active, f0)[fr, 0]
    disp = -np.column_stack([Phi * gam, us - Phi @ (gam / lam)])              # (free, modes + 1): coordinates h_i, 1
    acc = np.column_stack([Phi * gam, r[fr] - Phi @ gam])                     # coordinates 1 + ω² h_i, 1
    fn = omega / (2 * np.pi)
    lo, hi = psd.frequency[0], psd.frequency[-1]
    peaks = [(float(v), zeta) for v in fn if v < 4 * hi]
    f = np.unique(np.concatenate([resonance_grid(lo, hi, peaks, n_grid), psd.frequency]))
    w, S = 2 * np.pi * f, psd(f) * gravity ** 2
    h = 1.0 / (lam[:, None] - w ** 2 + 2j * zeta * omega[:, None] * w)
    one = np.ones((1, f.size), complex)
    qu, qa = np.vstack([h, one]), np.vstack([1.0 + w ** 2 * h, one])
    dw = np.zeros(f.size)
    dw[1:] += 0.5 * np.diff(f)
    dw[:-1] += 0.5 * np.diff(f)

    def covariance(q: np.ndarray) -> np.ndarray:
        return np.asarray(np.real((q * (S * dw)) @ q.conj().T))
    a = np.zeros(d.ndof)
    a[fr] = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", acc, covariance(qa), acc, optimize=True), 0.0))
    base = float(np.sqrt(psd.mean_square())) * gravity
    a[model.fixed] = base * np.abs(r[model.fixed])
    D = D_plane_stress(float(model.nu or 0.0)) if d.dim == 2 else D_iso(float(model.nu or 0.0))
    B = (b_centroid_q4() if d.dim == 2 else b_centroid_h8()) / d.h
    full = np.zeros((d.ndof, disp.shape[1]))
    full[fr] = disp
    s = E_solid * np.einsum("ab,ebi->eai", D @ B, full[model.edof], optimize=True)
    vm = rms_von_mises(s, covariance(qu))
    pool = np.arange(len(vm)) if elements is None else np.asarray(elements, int)
    hot = int(pool[np.argmax(vm[pool])])
    comp = s[hot] @ qu
    G = np.real(np.einsum("af,ab,bf->f", comp.conj(), von_mises_matrix(len(comp)), comp)) * S
    return RandomResponse(fn, gam ** 2 / total, a, vm, hot, f, np.maximum(G, 0.0))
