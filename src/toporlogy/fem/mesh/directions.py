"""Materials with directions of their own: fibres, grain, rolled and printed layers.

A frame (3, 3) has the unit directions 1, 2, 3 of the material in its rows, given in x, y, z. With R the frame, the
strain in the axes of the material is ε′ = R ε Rᵀ; as Voigt vectors (xx, yy, zz, yz, xz, xy; engineering shear)
ε′ = T ε, and because the energy is the same in all axes

    D = Tᵀ D′ T,     σ′ = R σ Rᵀ,     α = Rᵀ α′ R.

**In a wall** (:func:`wall_frames`) direction 3 leads through it, from ``right`` to ``left`` of its line, and 1 lies in
its middle surface, turned by an angle from the z axis towards the direction of the line. In a flat layer that is pushed
up in z (:func:`fixed_frame`) 3 is z and the angle counts from x towards y.
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from toporlogy.core.drawing import Side, side_distance
from toporlogy.core.linear_elastic import orthotropic_compliance
from toporlogy.core.tensor import voigt_pairs

__all__ = ["fixed_frame", "own_stress", "stiffness_of_fibres", "turned_stiffness", "turned_strain", "wall_frames"]

_PAIRS = voigt_pairs(3)


def _turn(R: np.ndarray) -> np.ndarray:
    """T (…, 6, 6) with ε′ = T ε for frames ``R`` (…, 3, 3)."""
    T = np.empty((*R.shape[:-2], 6, 6))
    for a, (i, j) in enumerate(_PAIRS):
        for b, (k, m) in enumerate(_PAIRS):
            v = R[..., i, k] * R[..., j, m]
            if k != m:
                v = 0.5 * (v + R[..., i, m] * R[..., j, k])
            T[..., a, b] = v if i == j else 2.0 * v
    return T


def turned_stiffness(D: np.ndarray, R: np.ndarray) -> np.ndarray:
    """D (…, 6, 6) in x, y, z of materials with the matrices ``D`` in their own axes, the rows of ``R`` (…, 3, 3)."""
    T = _turn(np.asarray(R, float))
    out = np.swapaxes(T, -1, -2) @ np.asarray(D, float) @ T
    return np.asarray(0.5 * (out + np.swapaxes(out, -1, -2)))


def turned_strain(e: np.ndarray, R: np.ndarray) -> np.ndarray:
    """A strain (…, 6) in x, y, z that is ``e`` (…, 6) in the axes of the material."""
    return np.asarray(np.einsum("...ij,...j->...i", _turn(np.swapaxes(np.asarray(R, float), -1, -2)), e))


def own_stress(s: np.ndarray, R: np.ndarray) -> np.ndarray:
    """Stresses (…, 6) in the axes of the material, of ``s`` (…, 6) in x, y, z; ``R`` (…, 3, 3)."""
    S = np.empty((*s.shape[:-1], 3, 3))
    for k, (i, j) in enumerate(_PAIRS):
        S[..., i, j] = S[..., j, i] = s[..., k]
    S = R @ S @ np.swapaxes(R, -1, -2)
    return np.stack([S[..., i, j] for i, j in _PAIRS], axis=-1)


def stiffness_of_fibres(E: Sequence[float], nu: Sequence[float], G: Sequence[float]) -> np.ndarray:
    """D (6, 6) of a material with three planes of symmetry in its own axes: ``E`` (E₁, E₂, E₃), ``nu`` (ν₁₂, ν₁₃,
    ν₂₃) with ε₂ = −ν₁₂ ε₁ when it is pulled along 1, ``G`` (G₁₂, G₁₃, G₂₃). A ``ValueError`` if it could give away
    energy."""
    S = orthotropic_compliance(E[0], E[1], E[2], G[0], G[1], G[2], nu[0], nu[1], nu[2])
    if np.linalg.eigvalsh(S[:3, :3]).min() <= 1e-9 * S[:3, :3].max():
        raise ValueError("these moduli and Poisson's ratios belong to no material: it would give away energy when it "
                         "is pressed; the ratios are nu12 = -e2/e1 when pulled along 1, nu13 and nu23 alike")
    return np.asarray(np.linalg.inv(S))


def fixed_frame(axis: Any, normal: Any, angle: float = 0.0) -> np.ndarray:
    """The frame (3, 3) whose direction 3 is ``normal`` and whose 1 is the part of ``axis`` at a right angle to it,
    turned by ``angle`` degrees about 3."""
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    a = np.asarray(axis, float) - (np.asarray(axis, float) @ n) * n
    if np.linalg.norm(a) < 1e-6 * np.linalg.norm(axis):
        raise ValueError("the axis of the material and the normal of its layer are the same direction")
    a = a / np.linalg.norm(a)
    w = np.radians(angle)
    one = np.cos(w) * a + np.sin(w) * np.cross(n, a)
    return np.stack([one, np.cross(n, one), n])


def wall_frames(line: Sequence[Side], X: np.ndarray, angle: float = 0.0) -> np.ndarray:
    """(n, 3, 3) frames (module notes) at the places ``X`` (n, 2 or 3) of a wall whose middle is ``line``."""
    pieces = [p for s in line for p in s.pieces]
    P = np.asarray(X, float)[:, :2]
    near = np.argmin([side_distance(p, P) for p in pieces], axis=0)
    t = np.empty((len(P), 2))
    for k, p in enumerate(pieces):
        on = near == k
        if p.centre is None:
            t[on] = np.subtract(p.b, p.a)
        else:
            r = P[on] - np.asarray(p.centre)
            t[on] = np.sign(p.turn) * np.column_stack([-r[:, 1], r[:, 0]])
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    w = np.radians(angle)
    zero = np.zeros(len(P))
    up, along = np.column_stack([zero, zero, zero + 1.0]), np.column_stack([t, zero])
    return np.stack([np.cos(w) * up + np.sin(w) * along, np.cos(w) * along - np.sin(w) * up,
                     np.column_stack([-t[:, 1], t[:, 0], zero])], axis=1)
