"""Local failure of a sandwich: wrinkling of the faces, buckling of a face into the cells of the core, shear crimping.
All three are bifurcations of a perfect sandwich; how much a real one carries has to come from tests (``knockdown``).

The laminate has one core layer; the plies below and above it are the two faces. Face i carries the membrane
resultants Nⁱ (3 numbers per width) and has the bending stiffness Dⁱ = D − B A⁻¹ B of its plies about its own neutral
plane. Along the direction θ (c = cos θ, s = sin θ) the compression is nⁱ(θ) = −(N_x c² + N_y s² + 2N_xy cs) and the
bending stiffness Dⁱ(θ) = vᵀ Dⁱ v, v = [c², s², 2cs]. Results are indices: 1 means bifurcation at the present load,
index = 1/load factor.

**Wrinkling.** The deflections w_b, w_t of the two faces in waves cos k(cx + sy) are held by the core,

    [r_b D_b k⁴ + P_b, R; R, r_t D_t k⁴ + P_t] w = λ k² diag(n_b, n_t) w ,   r = 1/(1 + D k²/S) ,

and the index is the largest 1/λ over all k and θ; S(θ) is the transverse shear stiffness of the face, which matters for
fibre plies (E₁/G₁₃ ~ 30). P and R are the forces per area and deflection on a face and on the opposite one. The core is
an orthotropic layer in three dimensions (state equations of :mod:`~toporlogy.core.laminate_elasticity`); its surface
follows the face, which does not stretch but turns by r ∂w/∂x′ about its neutral plane at the distance o from the core,
so the surface moves by w along the normal and by o r ∂w/∂x′ in the plane. With K(ξ, θ)/t_c, ξ = k t_c, the stiffness of
the core between its surfaces, and η = k o r,

    P = a + 2ηb + η²d ,   R = a′ + (η_b + η_t) b′ − η_b η_t d′ ,

a, b, d (a′, b′, d′): the entries of K normal–normal, normal–along the wave, along–along on one surface (between the
two surfaces).
For o → 0 two limits are the formulas of the handbooks for two equal faces:

* a core without stiffness in its plane (honeycomb), P − R = 2E_c/t_c:  σ = 0.816 √(E_f E_c t_f/t_c);
* a thick isotropic core, P = 2E_c k (1 − ν)/((1 + ν)(3 − 4ν)):  σ = 0.794 (E_f E_c G_c)^{1/3} for ν = 0.

One compressed face, two directions of load and shear need no rules of their own. For long waves P + R → ½G k² d²/t_c,
d the distance of the neutral planes: this is shear crimping. A wavelength far above the thickness of the core therefore
means crimping, not wrinkling. ``docs/foundations/prereg/SD5_sandwich.md`` compares with three dimensions.

**Buckling into the cells** (dimpling). A face over open cells, s the diameter of the largest circle in a cell:
σ = 2E_f/(1 − ν²)·(t_f/s)² for an isotropic face, that is n = 24 D/s² (Norris, an approximation from tests, as quoted
in NASA CR-1457). For a laminated face D(θ) takes the place of D, an extension that is not in the source. The indices
of two directions at right angles add up, as in the source; the direction with the largest sum counts.

**Shear crimping.** The short-wave limit of overall buckling: the largest n(θ)/A_s(θ) with the resultants and the
transverse shear stiffness A_s of the whole section. For pure shear the load is √(A₁₃A₂₃), the formula of NASA CR-1457.

``knockdown`` ≤ 1 divides the indices. The tests collected in NASA/CR-1999-208994 give 0.33 to 0.6 instead of 0.82 for
honeycomb and 0.5 to 0.63 instead of 0.79 for solid cores; crimping needs none. The default is 1: the theory.
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, NamedTuple

import numpy as np
from scipy.interpolate import RectBivariateSpline

from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_elasticity import _law, _turned, layer_stiffness
from toporlogy.core.laminate_section import ply_transverse_shear, rotated_shear, section_matrix
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.references import cite

__all__ = ["CoreData", "CoreSupport", "core_support", "Face", "face_section", "SandwichSection", "WrinklingMode",
           "neutral_offset", "compression", "bending_along", "worst_direction", "wrinkling_value", "wrinkling_index",
           "dimpling_index", "crimping_index"]

_SEPARATE = 18.0                                   # e⁻¹⁸ is left of one face at the other: they no longer interact
_CHUNK = 2_000_000


def _xp(a: Any) -> Any:
    if type(a).__module__.startswith("torch"):
        import torch
        return torch
    return np


@dataclass(frozen=True)
class CoreData:
    """What a core needs besides its stiffness: the shear strengths ``S13`` (ribbon direction, axis 1) and ``S23``, and
    for an open-celled core ``cell``, the diameter of the largest circle that fits into a cell."""

    S13: float | None = None
    S23: float | None = None
    cell: float | None = None

    def __post_init__(self) -> None:
        if (self.S13 is None) != (self.S23 is None):
            raise ValueError("a core needs both S13 and S23, or none")
        for k in ("S13", "S23", "cell"):
            v = getattr(self, k)
            if v is not None and not float(v) > 0:
                raise ValueError(f"core.{k} > 0 is required")


def compression(N: Any, theta: Any) -> Any:
    """n(θ) = −N along the direction ``theta`` (radians) for resultants ``N`` (..., 3); the leading axes broadcast."""
    xp = _xp(N)
    th = theta if xp is np else xp.as_tensor(theta, dtype=N.dtype)
    c, s = xp.cos(th), xp.sin(th)
    return -(N[..., 0] * c * c + N[..., 1] * s * s + 2.0 * N[..., 2] * c * s)


def bending_along(D: Any, theta: Any) -> Any:
    """D(θ) = vᵀ D v (module notes) for ``D`` (..., 3, 3)."""
    xp = _xp(D)
    th = theta if xp is np else xp.as_tensor(theta, dtype=D.dtype)
    c, s = xp.cos(th), xp.sin(th)
    v = (c * c, s * s, 2.0 * c * s)
    return sum(v[i] * v[j] * D[..., i, j] for i in range(3) for j in range(3))


def worst_direction(f: Callable[[np.ndarray, np.ndarray], np.ndarray], N: Any, period: float,
                    directions: int = 36) -> tuple[np.ndarray, np.ndarray]:
    """(largest value, θ [radians]) of ``f(N, θ)`` over the directions of one ``period``, for resultants ``N`` (..., 3).
    ``f`` gets N (n, 1, 3) and θ (n, m) and returns (n, m). The best of equally spaced ``directions`` is refined."""
    n = np.asarray(N, float)
    shape, n = n.shape[:-1], n.reshape(-1, 3)
    t = np.tile(period * np.arange(directions) / directions, (len(n), 1))
    m, d = np.arange(len(n)), period / directions
    v = f(n[:, None], t)
    j = v.argmax(axis=1)
    best, at = v[m, j], t[m, j]
    for _ in range(12):
        t = at[:, None] + d * np.linspace(-1.0, 1.0, 5)
        v = f(n[:, None], t)
        j = v.argmax(axis=1)
        best, at, d = v[m, j], t[m, j], 0.5 * d
    return best.reshape(shape), np.mod(at, period).reshape(shape)


class Face(NamedTuple):
    """A face of a sandwich: ``bending`` D − B A⁻¹ B (3, 3) about its own neutral plane, ``shift`` A⁻¹ B (3, 3) of this
    plane from the middle of the face, transverse ``shear`` stiffness (2, 2) and ``thickness``. NumPy or Torch."""

    bending: Any
    shift: Any
    shear: Any
    thickness: Any

    def along(self, theta: Any, upper: bool) -> tuple[Any, Any, Any]:
        """(D, S, o) of the module notes along ``theta`` (radians)."""
        xp = _xp(self.shear)
        th = theta if xp is np else xp.as_tensor(theta, dtype=self.shear.dtype)
        c, s = xp.cos(th), xp.sin(th)
        G = self.shear
        return (bending_along(self.bending, theta), G[0, 0] * c * c + 2.0 * G[0, 1] * c * s + G[1, 1] * s * s,
                neutral_offset(self.shift, self.thickness, theta, upper))


def face_section(Qbar: Any, Gbar: Any, thicknesses: Any) -> Face:
    """The :class:`Face` made of plies with the stiffnesses Q̄ (n, 3, 3), Ḡ (n, 2, 2) and ``thicknesses`` (n,)."""
    K = section_matrix(Qbar, Gbar, thicknesses)
    A, B, D = K[:3, :3], K[:3, 3:6], K[3:6, 3:6]
    S = _xp(K).linalg.inv(A) @ B
    return Face(D - B @ S, S, K[6:, 6:], thicknesses.sum())


def neutral_offset(shift: Any, thickness: Any, theta: Any, upper: bool) -> Any:
    """Distance o(θ) from the core to the neutral plane of a face with the ``shift`` A⁻¹B (3, 3) and the total
    ``thickness``, for bending along ``theta`` (radians)."""
    xp = _xp(shift)
    th = theta if xp is np else xp.as_tensor(theta, dtype=shift.dtype)
    c, s = xp.cos(th), xp.sin(th)
    u, v = (c * c, s * s, c * s), (c * c, s * s, 2.0 * c * s)
    move = sum(u[i] * v[j] * shift[..., i, j] for i in range(3) for j in range(3))
    return 0.5 * thickness + (move if upper else -move)


class CoreSupport:
    """The stiffness K(ξ, θ) of a core layer of unit thickness between its two surfaces (module notes), as tables of
    [a, a′, b, b′, d, d′]; θ is measured from axis 1 of the core. The tables run from ξ = ``low`` to the ξ where the
    faces no longer feel each other; above it a, b, d ∝ ξ and a′, b′, d′ = 0. Smaller ξ are refused."""

    def __init__(self, core: ElasticTensor, directions: int = 24, points: int = 72, low: float = 0.1) -> None:
        self.core = core
        C = _turned(Laminate((Ply(core, 0.0, 1.0),)))[0]
        self.E = float(np.abs(C).max())
        th = np.pi * np.arange(directions) / directions
        slow = min(float(np.abs(np.linalg.eigvals(_law(C / self.E, math.cos(a), math.sin(a))[0]).real).min())
                   for a in th)
        self.low, self.high = low, min(max(_SEPARATE / max(slow, 1e-30), 100 * low), 1e4)
        xi = np.geomspace(self.low, self.high, points)
        f = np.zeros((6, points, directions))
        for i, x in enumerate(xi):
            for j, g in enumerate(th):
                K = self.E * layer_stiffness(_law(C / self.E, x * math.cos(g), x * math.sin(g))[0], 1.0)[0]
                e = np.array([math.cos(g), math.sin(g)])
                f[:, i, j] = (K[5, 5], K[2, 5], K[5, 3:5] @ e, K[2, 3:5] @ e, e @ K[3:5, 3:5] @ e, e @ K[:2, 3:5] @ e)
        pad = 6                                                                      # periodic in θ with the period π
        t = np.concatenate([th[-pad:] - np.pi, th, th[:pad] + np.pi])

        def table(v: np.ndarray) -> RectBivariateSpline:
            return RectBivariateSpline(np.log(xi), t, np.concatenate([v[:, -pad:], v, v[:, :pad]], 1), s=0)
        # a ∓ a′ > 0 (faces against each other, together): nearly straight lines in their logarithms
        self._log = [table(np.log(f[0] - f[1])), table(np.log(f[0] + f[1]))]
        self._raw = [table(v) for v in f[2:]]

    def _place(self, xi: Any, theta: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        x, t = np.broadcast_arrays(np.asarray(xi, float), np.mod(np.asarray(theta, float), np.pi))
        if x.size and x.min() < self.low * (1 - 1e-12):
            raise ValueError(f"the support of the core is tabulated for k t_c >= {self.low:g}, got {x.min():.3g}")
        return x, np.log(np.clip(x, self.low, self.high)), t

    def terms(self, xi: Any, theta: Any) -> np.ndarray:
        """(6, ...): [a, a′, b, b′, d, d′]."""
        x, at, t = self._place(xi, theta)
        s, m = (np.exp(q.ev(at, t)) for q in self._log)
        out = np.stack([0.5 * (s + m), 0.5 * (m - s), *(q.ev(at, t) for q in self._raw)])
        far = x > self.high
        if far.any():
            out[[0, 2, 4]] *= np.where(far, x / self.high, 1.0)
            out[[1, 3, 5]] *= np.where(far, 0.0, 1.0)
        return np.asarray(out)

    def slopes(self, xi: Any, theta: Any) -> tuple[np.ndarray, np.ndarray]:
        """Derivatives of :meth:`terms` along ξ and along θ, (6, ...) each."""
        x, at, t = self._place(xi, theta)
        far, f = x > self.high, self.terms(x, t)
        (s, m), (sx, mx), (st, mt) = ([np.exp(q.ev(at, t)) for q in self._log],
                                      [q.ev(at, t, dx=1) for q in self._log], [q.ev(at, t, dy=1) for q in self._log])
        dx = np.stack([0.5 * (s * sx + m * mx), 0.5 * (m * mx - s * sx), *(q.ev(at, t, dx=1) for q in self._raw)])
        dt = np.stack([0.5 * (s * st + m * mt), 0.5 * (m * mt - s * st), *(q.ev(at, t, dy=1) for q in self._raw)])
        if far.any():
            dx = np.where(far, f, dx)                                                # ∝ ξ, or zero
            dt[[0, 2, 4]] *= np.where(far, x / self.high, 1.0)
            dt[[1, 3, 5]] *= np.where(far, 0.0, 1.0)
        return dx / x, dt


@lru_cache(maxsize=64)
def _support(core: tuple[float, ...]) -> CoreSupport:
    return CoreSupport(ElasticTensor(np.array(core).reshape(6, 6)))


def core_support(core: ElasticTensor) -> CoreSupport:
    """The table of a core, kept for further calls."""
    return _support(tuple(np.asarray(core.stiffness(), float).ravel()))


def _largest(a1: Any, a2: Any, b: Any, n1: Any, n2: Any) -> Any:
    """Largest eigenvalue μ of diag(n₁, n₂) w = μ [a₁, b; b, a₂] w, not below 0."""
    xp = _xp(a1)
    det = a1 * a2 - b * b
    d = a2 * n1 - a1 * n2
    root = xp.sqrt(d * d + 4.0 * b * b * n1 * n2 + 1e-300)
    mu = 0.5 * (a2 * n1 + a1 * n2 + root) / det
    return mu.clamp_min(0.0) if xp is not np else np.maximum(mu, 0.0)


def wrinkling_value(k: Any, theta: Any, faces: Sequence[Face], n: Any, terms: Any, tc: Any) -> Any:
    """The largest 1/λ of the module notes for the wave ``k`` along ``theta``: the lower and the upper one of ``faces``
    with their compressions ``n`` along the wave; ``terms`` of :class:`CoreSupport` at k t_c. NumPy or Torch."""
    a, a1, b, b1, d, d1 = terms
    k2, bend, e = k * k, [], []
    for i, f in enumerate(faces):
        D, S, o = f.along(theta, i == 1)
        r = 1.0 / (1.0 + D * k2 / S)
        bend.append(D * k2 * r)
        e.append(k * o * r)
    low, up = (v + (a + 2.0 * x * b + x * x * d) / (tc * k2) for v, x in zip(bend, e, strict=True))
    return _largest(low, up, (a1 + (e[0] + e[1]) * b1 - e[0] * e[1] * d1) / (tc * k2), n[0], n[1])


@dataclass(frozen=True)
class WrinklingMode:
    """``index`` (1 = bifurcation) with its direction ``theta`` [radians, axes of the laminate] and ``wavelength``."""

    index: np.ndarray
    theta: np.ndarray
    wavelength: np.ndarray


@cite("ley_lin_1999", note="the two classical limits and the collected coefficients; the support is derived here")
def wrinkling_index(faces: Sequence[Face], N: Any, core: ElasticTensor, tc: float, angle: float = 0.0,
                    knockdown: float = 1.0, directions: int = 24, waves: int = 72, rounds: int = 16) -> WrinklingMode:
    """Index of wrinkling (module notes). ``faces``: the lower and the upper :class:`Face`; ``N`` (..., 2, 3): their
    membrane resultants, all in the axes of the laminate; ``angle``: of axis 1 of the core, in degrees. The largest
    value is looked for on a grid of ``directions`` × ``waves`` and then in ``rounds`` smaller grids around it; the
    longest wave is 21 times the thickness of the core."""
    n = np.asarray(N, float)
    shape, n, sup, phi = n.shape[:-2], n.reshape(-1, 2, 3), core_support(core), math.radians(angle)
    # a free wave of a face on its support has D k⁴ ~ P: the shortest one for all cores and directions
    stiff = min(float(bending_along(np.asarray(f.bending), np.linspace(0, np.pi, 13)).min()) for f in faces)
    top = 4.0 * (2.0 * float(sup.terms(sup.high, 0.0)[0]) / tc / stiff) ** 0.25
    kmin = 3.0 * sup.low / tc
    k, th = np.geomspace(kmin, max(top, 20.0 / tc), waves), np.pi * np.arange(directions) / directions

    def index(kk: np.ndarray, tt: np.ndarray, load: np.ndarray) -> np.ndarray:
        return np.asarray(wrinkling_value(kk, tt, faces, [compression(load[..., i, :], tt) for i in (0, 1)],
                                          sup.terms(kk * tc, tt - phi), tc))

    K, T = (v.ravel() for v in np.meshgrid(k, th, indexing="ij"))
    best, bk, bt = np.zeros(len(n)), np.zeros(len(n)), np.zeros(len(n))
    step = max(1, _CHUNK // K.size)
    for i in range(0, len(n), step):
        v = index(K, T, n[i:i + step, None])
        j = v.argmax(axis=1)
        best[i:i + step], bk[i:i + step], bt[i:i + step] = v[np.arange(len(j)), j], K[j], T[j]
    dk, dt = math.log(k[1] / k[0]), np.pi / directions
    q = np.linspace(-1.0, 1.0, 5)
    u, w = (v.ravel() for v in np.meshgrid(q, q, indexing="ij"))
    for _ in range(rounds):
        kk, tt = np.maximum(bk[:, None] * np.exp(u * dk), kmin), bt[:, None] + w * dt
        v = index(kk, tt, n[:, None])
        j, m = v.argmax(axis=1), np.arange(len(n))
        best, bk, bt, dk, dt = v[m, j], kk[m, j], tt[m, j], 0.5 * dk, 0.5 * dt
    return WrinklingMode((best / knockdown).reshape(shape), np.mod(bt, np.pi).reshape(shape),
                         (2 * np.pi / bk).reshape(shape))


@cite("sullins_1969", note="NASA CR-1457, section 2.1: coefficient 2.0 (Norris) and the sum of the ratios; read by an "
                           "automatic reader from a scan")
def dimpling_index(face: Any, N: Any, cell: float, knockdown: float = 1.0,
                   directions: int = 36) -> tuple[np.ndarray, np.ndarray]:
    """(index, θ [radians]) of buckling of a face with the bending stiffness ``face`` (3, 3) into cells whose largest
    inner circle has the diameter ``cell``, for its resultants ``N`` (..., 3)."""
    D = np.asarray(face, float)

    def total(n: np.ndarray, tt: np.ndarray) -> np.ndarray:
        return np.asarray(sum(np.maximum(compression(n, a), 0.0) * cell ** 2 / (24.0 * bending_along(D, a))
                              for a in (tt, tt + 0.5 * np.pi)))
    best, at = worst_direction(total, N, 0.5 * np.pi, directions)
    return best / knockdown, at


def crimping_index(shear_stiffness: Any, N: Any, knockdown: float = 1.0) -> Any:
    """Index of shear crimping for the resultants ``N`` (..., 3) of the whole section and its transverse shear
    stiffness (2, 2) [xz, yz]: the largest eigenvalue of −N e = μ A_s e. NumPy or Torch."""
    xp = _xp(N)
    As = shear_stiffness if xp is np else xp.as_tensor(shear_stiffness, dtype=N.dtype)
    a, b, c = As[..., 0, 0], As[..., 0, 1], As[..., 1, 1]
    x, y, z = -N[..., 0], -N[..., 1], -N[..., 2]
    det = a * c - b * b
    tr = (c * x - 2.0 * b * z + a * y) / det
    dif = tr * tr - 4.0 * (x * y - z * z) / det
    dif = np.maximum(dif, 0.0) if xp is np else dif.clamp_min(0.0)
    mu = 0.5 * (tr + xp.sqrt(dif + (0.0 if xp is np else 1e-300)))
    return (np.maximum(mu, 0.0) if xp is np else mu.clamp_min(0.0)) / knockdown


@dataclass(frozen=True)
class SandwichSection:
    """A laminate with one core layer, number ``core`` from the bottom."""

    laminate: Laminate
    core: int

    def __post_init__(self) -> None:
        n = len(self.laminate.plies)
        if not 0 < self.core < n - 1:
            raise ValueError(f"the core must have a face below and above it: layer {self.core} of {n}")

    @property
    def faces(self) -> list[Face]:
        """The lower and the upper face."""
        lam, c = self.laminate, self.core
        G = rotated_shear(np.array([ply_transverse_shear(p.material) for p in lam.plies]), lam.angles)
        return [face_section(lam.Qbar[i], G[i], lam.thicknesses[i]) for i in (slice(0, c), slice(c + 1, None))]

    @property
    def core_thickness(self) -> float:
        return float(self.laminate.thicknesses[self.core])

    def face_resultants(self, strains: Any, dT0: float = 0.0, dT1: float = 0.0) -> np.ndarray:
        """(..., 2, 3) membrane resultants of the faces for generalised strains (..., 6 or 8) of the section and the
        temperature change ΔT₀ + z ΔT₁."""
        lam, e = self.laminate, np.asarray(strains, float)
        zm = 0.5 * (lam.z[:-1] + lam.z[1:])
        eps = e[..., None, :3] + zm[:, None] * e[..., None, 3:6]
        if dT0 or dT1:
            if lam.alpha_bar is None:
                raise ValueError("a temperature change needs the thermal expansion of every ply")
            eps = eps - (dT0 + zm * dT1)[:, None] * lam.alpha_bar
        n = np.einsum("kij,...kj->...ki", lam.Qbar, eps) * lam.thicknesses[:, None]
        return np.stack([n[..., :self.core, :].sum(-2), n[..., self.core + 1:, :].sum(-2)], -2)

    def wrinkling(self, N: Any, knockdown: float = 1.0, **options: Any) -> WrinklingMode:
        """:func:`wrinkling_index` for the resultants (..., 2, 3) of the faces."""
        p = self.laminate.plies[self.core]
        return wrinkling_index(self.faces, N, p.material, p.thickness, p.angle, knockdown, **options)

    def dimpling(self, N: Any, cell: float, knockdown: float = 1.0) -> np.ndarray:
        """(..., 2): :func:`dimpling_index` of the two faces."""
        n = np.asarray(N, float)
        return np.stack([dimpling_index(f.bending, n[..., i, :], cell, knockdown)[0]
                         for i, f in enumerate(self.faces)], -1)
