"""Random vibration of a structure on a shaken base: RMS acceleration and RMS von Mises stress from a base acceleration
spectrum, by modal superposition with the static answer of the modes left out (:mod:`toporlogy.fem.base_motion`). The
covariance of the coordinates is integrated on a frequency grid refined about every resonance
(:func:`toporlogy.core.random_vibration.resonance_grid`). Stresses are element-centroid values of the solid material.
Linear behaviour, one axis at a time, all base points move together, Gaussian input.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.random_vibration import PSD, rms_von_mises, von_mises_form
from toporlogy.fem.base_motion import base_motion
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
    static = Elasticity(d, model.fixed, elasticity=model.elastic.D)

    def solve(b: np.ndarray) -> np.ndarray:
        full = np.zeros(d.ndof)
        full[fr] = b
        return np.asarray(static.solve_numpy(E_active, full)[fr, 0])
    m = base_motion(solve, model.mass_matrix(rho_active), r, fr, lam, Phi, zeta)
    f, cu, ca = m.covariance(psd, n_grid, gravity ** 2)
    acc = m.acceleration[fr]
    a = np.zeros(d.ndof)
    a[fr] = np.sqrt(np.maximum(np.einsum("ni,ij,nj->n", acc, ca, acc, optimize=True), 0.0))
    base = float(np.sqrt(psd.mean_square())) * gravity
    a[model.fixed] = base * np.abs(r[model.fixed])
    D = D_plane_stress(float(model.nu or 0.0)) if d.dim == 2 else D_iso(float(model.nu or 0.0))
    B = (b_centroid_q4() if d.dim == 2 else b_centroid_h8()) / d.h
    s = E_solid * np.einsum("ab,ebi->eai", D @ B, m.displacement[model.edof], optimize=True)
    vm = rms_von_mises(s, cu)
    pool = np.arange(len(vm)) if elements is None else np.asarray(elements, int)
    hot = int(pool[np.argmax(vm[pool])])
    comp = s[hot] @ m.coordinates(f)[0]
    G = np.real(np.einsum("af,ab,bf->f", comp.conj(), von_mises_form(len(comp)), comp)) * (psd(f) * gravity ** 2)
    return RandomResponse(m.frequency, m.effective_mass / m.moving_mass, a, vm, hot, f, np.maximum(G, 0.0))
