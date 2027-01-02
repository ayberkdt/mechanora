"""Fatigue of a random stress with several components, from its spectra: moments of any plane and direction, and the
plane that suffers most.

A stress component seen on a plane is a linear function s = aᵀσ of the six components, so that its spectral moments
λ_j = ∫f^j S_s df = aᵀΛ_j a follow from six matrices Λ_j = ∫f^j Re S_σ df, j out of :data:`ORDERS`. A thousand planes
cost a thousand small products; no spectrum is computed again.

* ``normal``: s = nᵀσn, for materials and joints whose cracks open (S–N line from tension);
* ``shear``: on each plane the direction in which the resolved shear stress has the largest variance (the variance
  matrix of the shear vector has two eigenvalues), for materials that shear (S–N line from torsion).

Damage of the scalar process with the S–N line N = C Δs^−k, D_NB that of a narrow band with the same λ₀ and λ₂:

* ``alpha_075`` (default): α₀.₇₅² D_NB, α_j = λ_j/√(λ₀λ_2j);
* ``tovo_benasciutti``: D_NB and the range-mean damage α₂^{k−1}D_NB, weighed with a factor b(α₁, α₂);
* ``dirlik``: a fitted density of the ranges;
* ``narrow_band``: D_NB, never below the counted damage here.

The first three are fits to simulations. Over rainflow counts of 16 histories of 400 s with nine spectra (one, two and
three peaks, flat, 1/f²) they gave, for k = 3 and 5 | 8 and 10 (scatter of the count up to 4 % | 11 %):

=================  =============  =============
α₀.₇₅              0.86 to 1.07   0.86 to 1.25
Tovo–Benasciutti   0.83 to 1.00   0.67 to 1.13
Dirlik             0.82 to 1.04   0.78 to 1.27
narrow band        1.03 to 1.80   1.11 to 1.85
=================  =============  =============

Tovo and Benasciutti's and Dirlik's give **too little** for wide bands and for two peaks with k ≥ 5, which is why they
are no longer the default. The other components of the stress on the plane do not count here; a von Mises stress
that is equivalent in its spectrum counts all of them but forgets the direction, so that it adds up tensions that never
meet in one plane.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.critical_plane import _axes, directions
from toporlogy.references import cite

__all__ = ["ORDERS", "PlaneDamage", "damage_rate", "plane_damage", "resolved_normal", "resolved_shear",
           "spectral_moment_matrices", "tovo_benasciutti_damage_rate"]

METHODS = ("alpha_075", "narrow_band", "tovo_benasciutti", "dirlik")
ORDERS = (0, 1, 2, 4, 0.75, 1.5)
"""Orders of the moments, in the order that the functions here expect; the last two serve ``alpha_075`` only."""


def _embedding(c: int) -> np.ndarray:
    """(6, c): six components from c = 6, or from plane stress xx, yy, xy."""
    if c == 6:
        return np.eye(6)
    if c == 3:
        E = np.zeros((6, 3))
        E[0, 0] = E[1, 1] = E[5, 2] = 1.0
        return E
    raise ValueError(f"stresses have 6 components, or 3 in plane stress; got {c}")


def spectral_moment_matrices(f: Any, S: Any, orders: tuple[float, ...] = ORDERS, weight: Any = None) -> np.ndarray:
    """(orders, c, c): ∫ f^j Re S df for the matrices ``S`` (nf, c, c) at the frequencies ``f``, by the trapezoidal rule
    or with the ``weight`` of each frequency."""
    q, A = np.asarray(f, float), np.asarray(S)
    if weight is None:
        w = np.zeros(q.size)
        w[1:] += 0.5 * np.diff(q)
        w[:-1] += 0.5 * np.diff(q)
    else:
        w = np.asarray(weight, float)
    return np.stack([np.einsum("f,fab->ab", w * q ** j, A.real) for j in orders])


def resolved_normal(n: Any) -> np.ndarray:
    """(…, 6): a with aᵀσ = nᵀσn."""
    v = np.asarray(n, float)
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([x * x, y * y, z * z, 2 * y * z, 2 * x * z, 2 * x * y], axis=-1)


def resolved_shear(n: Any, s: Any) -> np.ndarray:
    """(…, 6): a with aᵀσ = sᵀσn, s in the plane."""
    v, u = np.asarray(n, float), np.asarray(s, float)
    c = [v[..., i] * u[..., i] for i in range(3)]
    m = [v[..., i] * u[..., j] + v[..., j] * u[..., i] for i, j in ((1, 2), (0, 2), (0, 1))]
    return np.stack([*c, *m], axis=-1)


def _bandwidth(m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    with np.errstate(divide="ignore", invalid="ignore"):
        a1, a2 = m[1] / np.sqrt(m[0] * m[2]), m[2] / np.sqrt(m[0] * m[3])
    return np.clip(np.nan_to_num(a1, nan=1.0), 1e-12, 1.0), np.clip(np.nan_to_num(a2, nan=1.0), 1e-12, 1.0)


@cite("benasciutti_tovo_2005", note="weight of narrow-band and range-mean damage; from memory, against rainflow counts")
def tovo_benasciutti_damage_rate(m: Any, C: float, k: float) -> np.ndarray:
    """Miner damage in a unit of time for the moments ``m`` (4, …) = λ₀, λ₁, λ₂, λ₄."""
    x = np.asarray(m, float)
    a1, a2 = _bandwidth(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = (a1 - a2) * (1.112 * (1.0 + a1 * a2 - (a1 + a2)) * np.exp(2.11 * a2) + (a1 - a2)) / (a2 - 1.0) ** 2
    b = np.where(1.0 - a2 < 1e-9, 1.0, np.clip(np.nan_to_num(b, nan=1.0), 0.0, 1.0))
    return np.asarray((b + (1.0 - b) * a2 ** (k - 1.0)) * _narrow(x, C, k))


def _narrow(m: np.ndarray, C: float, k: float) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        rate = np.sqrt(np.nan_to_num(m[2] / m[0]))
    return np.asarray(rate * (2.0 * np.sqrt(2.0 * np.maximum(m[0], 0.0))) ** k * math.gamma(1.0 + 0.5 * k) / C)


@cite("benasciutti_tovo_2006", note="alpha_075: narrow-band damage times the square of the bandwidth parameter")
def damage_rate(m: Any, C: float, k: float, method: str = "alpha_075") -> np.ndarray:
    """Damage in a unit of time for the moments (6, …) of :data:`ORDERS`, or (4, …) without the last two, and the S–N
    line N = C Δs^−k."""
    if not (C > 0.0 and k > 0.0) or method not in METHODS:
        raise ValueError(f"C > 0, k > 0 and a method out of {METHODS} are required")
    x = np.asarray(m, float)
    if method == "narrow_band":
        return _narrow(x, C, k)
    if method == "alpha_075":
        if len(x) != len(ORDERS):
            raise ValueError(f"alpha_075 needs the moments of the orders {ORDERS}, got {len(x)} of them")
        with np.errstate(divide="ignore", invalid="ignore"):
            a = np.nan_to_num(x[4] ** 2 / (x[0] * x[5]))
        return np.asarray(np.minimum(a, 1.0) * _narrow(x, C, k))
    return tovo_benasciutti_damage_rate(x, C, k) if method == "tovo_benasciutti" else _dirlik_many(x, C, k)


@cite("dirlik_1985", note="as in core.random_vibration, for many processes at once")
def _dirlik_many(m: np.ndarray, C: float, k: float) -> np.ndarray:
    on = (m[0] > 0.0) & (m[1] > 0.0) & (m[2] > 0.0) & (m[3] > 0.0)
    a, b, c, d = (np.where(on, v, 1.0) for v in m[:4])
    g = np.minimum(c / np.sqrt(a * d), 1.0 - 1e-9)
    x = np.minimum(b / a * np.sqrt(c / d), g)
    D1 = 2.0 * (x - g * g) / (1.0 + g * g)
    R = (g - x - D1 * D1) / (1.0 - g - D1 + D1 * D1)
    D2 = (1.0 - g - D1 + D1 * D1) / (1.0 - R)
    D3 = 1.0 - D1 - D2
    Q = 1.25 * (g - D3 - D2 * R) / D1
    e = D1 * np.abs(Q) ** k * math.gamma(1.0 + k) + 2.0 ** (0.5 * k) * math.gamma(1.0 + 0.5 * k) * (
        D2 * np.abs(R) ** k + D3)
    return np.asarray(np.where(on, np.sqrt(d / c) * (2.0 * np.sqrt(a)) ** k * e / C, 0.0))


@dataclass(frozen=True)
class PlaneDamage:
    """``rate`` (points,) of damage on the worst plane, its ``normal`` (points, 3), the ``row`` a (points, 6) of the
    stress that was counted, s = aᵀσ, and the ``moments`` (as many as were given, points) of s."""

    rate: np.ndarray
    normal: np.ndarray
    row: np.ndarray
    moments: np.ndarray


def plane_damage(moments: Any, C: float, k: float, kind: str = "normal", method: str = "alpha_075",
                 level: int = 12, refine: int = 12) -> PlaneDamage:
    """The worst plane of every point for ``moments`` (points, 6, c, c) (:func:`spectral_moment_matrices`), c = 6 or 3:
    search over :func:`~toporlogy.core.critical_plane.directions`, then ``refine`` steps of half the size each."""
    L = np.asarray(moments, float)
    if L.ndim == 3:
        L = L[None]
    if kind not in ("normal", "shear") or L.ndim != 4 or L.shape[1] not in (4, len(ORDERS)):
        raise ValueError(f"moments (points, {len(ORDERS)}, c, c) and kind normal | shear are required")
    E = _embedding(L.shape[3])
    L = np.einsum("ia,pjab,kb->pjik", E, L, E)

    def rows(p: np.ndarray, n: np.ndarray) -> np.ndarray:
        """(points, planes, 6) for normals (points, planes, 3) of the points ``p``."""
        if kind == "normal":
            return resolved_normal(n)
        flat = n.reshape(-1, 3)
        ab = np.array([_axes(v) for v in flat]).reshape(*n.shape[:2], 2, 3)
        r = np.stack([resolved_shear(n, ab[:, :, 0]), resolved_shear(n, ab[:, :, 1])], axis=2)      # (p, planes, 2, 6)
        V = np.einsum("pnia,pab,pnjb->pnij", r, L[p, 0], r, optimize=True)
        t = 0.5 * np.arctan2(2.0 * V[..., 0, 1], V[..., 0, 0] - V[..., 1, 1])                        # largest variance
        return np.asarray(np.cos(t)[..., None] * r[:, :, 0] + np.sin(t)[..., None] * r[:, :, 1])

    def worst(p: np.ndarray, n: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        a = rows(p, n)
        m = np.einsum("pna,pjab,pnb->jpn", a, L[p], a, optimize=True)
        d = damage_rate(np.maximum(m, 0.0), C, k, method)
        i = np.argmax(d, axis=1)
        q = np.arange(len(p))
        return d[q, i], n[q, i], a[q, i]
    N = directions(level)
    out = [worst(b, np.broadcast_to(N, (len(b), *N.shape))) for b in np.array_split(np.arange(len(L)), max(
        1, len(L) * len(N) // 200_000))]
    rate, normal, row = (np.concatenate([o[i] for o in out]) for i in range(3))
    step, turn = 1.0 / level, np.arange(8) * math.pi / 4.0
    every = np.arange(len(L))
    for _ in range(refine):
        ab = np.array([_axes(v) for v in normal])
        n = normal[:, None] + step * (np.cos(turn)[None, :, None] * ab[:, None, 0]
                                      + np.sin(turn)[None, :, None] * ab[:, None, 1])
        n = np.concatenate([normal[:, None], n / np.linalg.norm(n, axis=2)[:, :, None]], axis=1)
        r, v, a = worst(every, n)
        moved = r > rate
        rate = np.where(moved, r, rate)
        normal, row = np.where(moved[:, None], v, normal), np.where(moved[:, None], a, row)
        step *= 0.6
    m = np.einsum("pa,pjab,pb->jp", row, L, row)
    return PlaneDamage(rate, normal, row, m)
