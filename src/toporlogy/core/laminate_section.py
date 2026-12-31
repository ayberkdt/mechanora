"""Section of a laminate for shear-deformable plates and shells: stiffness, mass, thermal resultants and the recovery of
the stresses in the plies.

Generalised strains e = [ε_x, ε_y, γ_xy, κ_x, κ_y, κ_xy, γ_xz, γ_yz] with u(z) = u⁰ + z φ and ε(z) = ε⁰ + z κ, and the
resultants r = [N, M, Q] per unit width that do work on them:

    r = C e − r_T ,    C = [[A, B, 0], [B, D, 0], [0, 0, A_s]] ,    r_T = [N_T, M_T, 0] .

A, B, D and the thermal part are those of :mod:`toporlogy.core.laminate` (same axes, same order of the plies from the
bottom to the top).

**Transverse shear.** The first-order theory gives every ply the same shear strain. Two stiffnesses A_s are offered:

* ``"constant"``: k Σ t_k G_k with one factor (5/6 for a homogeneous plate);
* ``"energy"`` (default): the shear stress follows from the equilibrium of the plies and A_s gives the same energy. With
  τ_xz,z = −(σ_x,x + τ_xy,y), τ_yz,z = −(τ_xy,x + σ_y,y) and moments that vary like those of two cylindrical bendings,
  M_x,x = Q_x and M_y,y = Q_y (all other gradients of N and M are left out), the stress is

      τ(z) = F(z) Q ,   F(z) = −∫_{−h/2}^{z} [[P₁₁, P₃₂], [P₃₁, P₂₂]] dζ ,   P(ζ) = Q̄(ζ) (b + ζ d) ,

  where b and d are the blocks of [[A, B], [B, D]]⁻¹ that turn moments into strains and curvatures. F vanishes at both
  faces and ∫F dz = 1. Then A_s⁻¹ = ∫ Fᵀ G(z)⁻¹ F dz. A homogeneous plate gives 5/6 G h; a sandwich gives close to
  G_c d²/t_c. The derivation is that of ``docs/foundations/prereg/SD1_laminated_shell.md``; the two cylindrical bendings
  are taken along the axes of the laminate, so the result belongs to these axes.

**Shear stress in the plies.** Two ways:

* from the resultants, τ = F(z) Q (:meth:`LaminateSection.shear_stresses`). The real gradients of the moments are not
  those of two cylindrical bendings: with plies at an angle the error against three-dimensional elasticity stays between
  10 % and 30 % however thin the plate is. For estimates only;
* from the gradients of the generalised strains (:func:`equilibrium_shear`),

      τ_xz(z) = −∫_{−h/2}^{z} (σ_x,x + τ_xy,y) dζ ,   τ_yz(z) = −∫_{−h/2}^{z} (τ_xy,x + σ_y,y) dζ ,

  whose error falls with (h/L)² (1 to 3 % at L/h = 10). Shells use this one.

Everything that depends on angles and thicknesses takes NumPy arrays or Torch tensors with leading axes, so that every
element of a shell can have its own laminate and gradients pass through.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from toporlogy.core.laminate import (Laminate, _is_torch, abd_matrix, in_plane_rotation, ply_interfaces,
                                     ply_reduced_stiffness, transformed_reduced_stiffness)
from toporlogy.core.linear_elastic import ElasticTensor

__all__ = ["SHEAR_MODELS", "SHEAR_CORRECTION", "ply_transverse_shear", "rotated_shear", "ShearFlow", "shear_flow",
           "equilibrium_shear", "section_matrix", "section_inertia", "thermal_matrix", "ply_stress_matrix",
           "in_plane_transformed", "in_plane_expansion", "LaminateSection"]

SHEAR_MODELS = ("energy", "constant")
SHEAR_CORRECTION = 5.0 / 6.0
_G3 = (-math.sqrt(0.6), 0.0, math.sqrt(0.6))
_W3 = (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)


def _ns(*a: Any) -> Any:
    """NumPy, or Torch as soon as one argument is a tensor."""
    if any(_is_torch(v) for v in a):
        import torch
        return torch
    return np


def _like(xp: Any, a: Any, ref: Any) -> Any:
    return np.asarray(a, float) if xp is np else xp.as_tensor(a, dtype=ref.dtype, device=ref.device)


def _inverse(a: Any) -> Any:
    out = _ns(a).linalg.inv(a)
    return 0.5 * (out + out.swapaxes(-1, -2))


def ply_transverse_shear(material: ElasticTensor) -> np.ndarray:
    """(2, 2) transverse shear stiffness of a ply in its own axes, order [13, 23]. The ply must have its thickness
    direction as an axis of symmetry, as every orthotropic ply has."""
    C = np.asarray(material.stiffness(), float)
    if np.abs(C[np.ix_([3, 4], [0, 1, 2, 5])]).max() > 1e-9 * np.abs(C).max():
        raise ValueError("the transverse shear of this ply is coupled to its other strains; a section needs plies that "
                         "are symmetric about their own plane")
    return np.asarray(C[np.ix_([4, 3], [4, 3])])


def rotated_shear(G: Any, angles_deg: Any) -> Any:
    """(..., 2, 2) transverse shear stiffness in global axes [xz, yz] for ply stiffnesses G in [13, 23]; ``angles_deg``
    (...) or one stiffness for all."""
    xp = _ns(G, angles_deg)
    ang = angles_deg if _is_torch(angles_deg) else np.asarray(angles_deg, float)
    shape = tuple(ang.shape)
    R = in_plane_rotation(ang.reshape(-1))
    Gm = _like(xp, G, R)
    if Gm.ndim > 2:
        Gm = Gm.reshape(-1, 2, 2)
    return (R @ Gm @ R.swapaxes(-1, -2)).reshape(*shape, 2, 2)


@dataclass(frozen=True)
class ShearFlow:
    """F(z) of the module notes, a quadratic in every ply: F = f0 + f1 (z − z_k) + f2 (z² − z_k²), arrays
    (..., n, 2, 2); ``z`` (..., n + 1): the interfaces."""

    z: Any
    f0: Any
    f1: Any
    f2: Any

    def at(self, xi: float) -> Any:
        """(..., n, 2, 2) at the relative height ξ ∈ [−1, 1] of every ply (−1: its bottom, 1: its top)."""
        z0, z1 = self.z[..., :-1], self.z[..., 1:]
        zz = 0.5 * (z0 + z1) + 0.5 * xi * (z1 - z0)
        return self.f0 + self.f1 * (zz - z0)[..., None, None] + self.f2 * (zz ** 2 - z0 ** 2)[..., None, None]


def _picked(P: Any) -> Any:
    """[[P₁₁, P₃₂], [P₃₁, P₂₂]] of (..., 3, 3)."""
    xp = _ns(P)
    return xp.stack([xp.stack([P[..., 0, 0], P[..., 2, 1]], -1), xp.stack([P[..., 2, 0], P[..., 1, 1]], -1)], -2)


def shear_flow(Qbar: Any, thicknesses: Any, abd: Any = None) -> ShearFlow:
    """The distribution of the transverse shear stress of laminates Q̄ (..., n, 3, 3), t (..., n)."""
    xp = _ns(Qbar, thicknesses)
    K = abd_matrix(Qbar, thicknesses) if abd is None else abd
    S = _inverse(K)
    Qb, t = _like(xp, Qbar, K), _like(xp, thicknesses, K)
    b, d = S[..., None, :3, 3:], S[..., None, 3:, 3:]
    f1, f2 = -_picked(Qb @ b), -0.5 * _picked(Qb @ d)
    z = ply_interfaces(t)
    z0, z1 = z[..., :-1, None, None], z[..., 1:, None, None]
    step = f1 * (z1 - z0) + f2 * (z1 ** 2 - z0 ** 2)
    total = xp.cumsum(step, -3)
    f0 = total - step
    return ShearFlow(z, f0, f1, f2)


def equilibrium_shear(Qbar: Any, thicknesses: Any, e_x: Any, e_y: Any,
                      places: Sequence[float] = (-1.0, 0.0, 1.0)) -> Any:
    """[τ_xz, τ_yz] (..., n, len(places), 2) at the relative heights ``places`` of every ply of laminates
    Q̄ (..., n, 3, 3), t (..., n), from the derivatives ``e_x``, ``e_y`` (..., 6) of [ε⁰, κ] along x and y (module
    notes). The value at the top face, −(N_x,x + N_xy,y) and −(N_xy,x + N_y,y), is zero when the membrane forces are in
    equilibrium; what is left there measures the error of the gradients."""
    xp = _ns(Qbar, thicknesses, e_x, e_y)
    ref = next((a for a in (e_x, e_y, Qbar, thicknesses) if _is_torch(a)), None)
    Qb, t, ex, ey = (_like(xp, a, ref) for a in (Qbar, thicknesses, e_x, e_y))
    z = ply_interfaces(t)
    z0, z1 = z[..., :-1, None], z[..., 1:, None]

    def slope(e: Any) -> Any:                                                     # −(σ_x,x + τ_xy,y), −(τ_xy,x + σ_y,y)
        sx, sy = xp.einsum("...kij,...j->...ki", Qb, e[0]), xp.einsum("...kij,...j->...ki", Qb, e[1])
        return -xp.stack([sx[..., 0] + sy[..., 2], sx[..., 2] + sy[..., 1]], -1)

    a, b = slope((ex[..., :3], ey[..., :3])), slope((ex[..., 3:6], ey[..., 3:6]))
    step = a * (z1 - z0) + 0.5 * b * (z1 ** 2 - z0 ** 2)
    low = xp.cumsum(step, -2) - step
    out = []
    for x in places:
        zz = 0.5 * (z0 + z1) + 0.5 * x * (z1 - z0)
        out.append(low + a * (zz - z0) + 0.5 * b * (zz ** 2 - z0 ** 2))
    return xp.stack(out, -2)


def section_matrix(Qbar: Any, Gbar: Any, thicknesses: Any, shear: str = "energy", k: float = SHEAR_CORRECTION) -> Any:
    """C (..., 8, 8) of laminates with in-plane stiffnesses Q̄ (..., n, 3, 3), transverse shear stiffnesses Ḡ
    (..., n, 2, 2) (global axes, [xz, yz]) and thicknesses (..., n)."""
    if shear not in SHEAR_MODELS:
        raise ValueError(f"shear: {' | '.join(SHEAR_MODELS)}, got {shear!r}")
    xp = _ns(Qbar, Gbar, thicknesses)
    ref = next((a for a in (Qbar, Gbar, thicknesses) if _is_torch(a)), None)
    Qb, Gb, t = (_like(xp, a, ref) for a in (Qbar, Gbar, thicknesses))
    K = abd_matrix(Qb, t)
    if shear == "constant":
        As = k * (Gb * t[..., None, None]).sum(-3)
    else:
        F = shear_flow(Qb, t, K)
        Gi = _inverse(Gb)
        flex = sum(0.5 * w * (Fx.swapaxes(-1, -2) @ Gi @ Fx * t[..., None, None]).sum(-3)
                   for w, Fx in ((w, F.at(x)) for x, w in zip(_G3, _W3, strict=True)))
        As = _inverse(flex)
    zero = xp.zeros_like(K[..., :2])
    top = xp.concatenate([K, zero], -1)
    low = xp.concatenate([zero.swapaxes(-1, -2), As], -1)
    return xp.concatenate([top, low], -2)


def section_inertia(rho: Any, thicknesses: Any) -> Any:
    """[∫ρ dz, ∫ρz dz, ∫ρz² dz] (..., 3) of laminates with ply densities ρ and thicknesses (..., n)."""
    xp = _ns(rho, thicknesses)
    ref = next((a for a in (rho, thicknesses) if _is_torch(a)), None)
    r, z = _like(xp, rho, ref), ply_interfaces(_like(xp, thicknesses, ref))
    return xp.stack([(r * (z[..., 1:] ** p - z[..., :-1] ** p) / p).sum(-1) for p in (1, 2, 3)], -1)


def thermal_matrix(Qbar: Any, alpha_bar: Any, thicknesses: Any) -> Any:
    """(..., 6, 2): [N_T, M_T] per unit of [ΔT₀, ΔT₁] in ΔT = ΔT₀ + z ΔT₁, for Q̄ (..., n, 3, 3) and expansions
    ᾱ (..., n, 3) in the axes of the laminate."""
    xp = _ns(Qbar, alpha_bar, thicknesses)
    ref = next((a for a in (Qbar, alpha_bar, thicknesses) if _is_torch(a)), None)
    Qb, al, t = (_like(xp, a, ref) for a in (Qbar, alpha_bar, thicknesses))
    q, z = xp.einsum("...kij,...kj->...ki", Qb, al), ply_interfaces(t)
    m0, m1, m2 = (((z[..., 1:] ** p - z[..., :-1] ** p) / p)[..., None] for p in (1, 2, 3))
    N0, N1, M1 = ((q * m).sum(-2) for m in (m0, m1, m2))
    return xp.stack([xp.concatenate([N0, N1], -1), xp.concatenate([N1, M1], -1)], -1)


def ply_stress_matrix(Q: Any, angles_deg: Any, thicknesses: Any, places: Sequence[float] = (-1.0, 1.0)) -> Any:
    """(..., n, len(places), 3, 6): the stresses [σ₁₁, σ₂₂, τ₁₂] in ply axes at the relative heights ``places`` of
    every ply per unit [ε⁰, κ]. Q (3, 3) or one per ply (n, 3, 3), in ply axes."""
    xp = _ns(Q, angles_deg, thicknesses)
    ang = angles_deg if _is_torch(angles_deg) else np.asarray(angles_deg, float)
    n, shape = ang.shape[-1], tuple(ang.shape)
    R = in_plane_rotation(ang.reshape(-1))
    Qp = _like(xp, Q, R)
    Qp = xp.broadcast_to(Qp, (*shape, 3, 3)).reshape(-1, 3, 3)
    c, s = R[:, 0, 0], R[:, 1, 0]
    # strains in ply axes from global ones, engineering shear: ε₁₁ = c² ε_x + s² ε_y + c s γ_xy, ...
    Te = xp.stack([xp.stack([c * c, s * s, c * s], -1), xp.stack([s * s, c * c, -c * s], -1),
                   xp.stack([-2 * c * s, 2 * c * s, c * c - s * s], -1)], -2)
    QT = (Qp @ Te).reshape(*shape, 3, 3)
    t = _like(xp, thicknesses, R)
    t = xp.broadcast_to(t, shape)
    z = ply_interfaces(t)
    z0, z1 = z[..., :-1], z[..., 1:]
    out = []
    for x in places:
        zz = (0.5 * (z0 + z1) + 0.5 * x * (z1 - z0))[..., None, None]
        out.append(xp.concatenate([QT, zz * QT], -1))
    assert n == z.shape[-1] - 1
    return xp.stack(out, -3)


@dataclass(frozen=True)
class LaminateSection:
    """The section of one :class:`~toporlogy.core.laminate.Laminate`: ``matrix`` C (8, 8), ``mass`` [∫ρ dz, ∫ρz dz,
    ∫ρz² dz] (None when a ply has no density) and the recovery of ply stresses. ``shear``: :data:`SHEAR_MODELS`.
    ``offset``: how far the middle of the laminate lies above the surface that strains and resultants belong to; for a
    curved surface it has to be small against the radius. ``rigid``: the share of an element that does not bend, because
    it lies inside of another wall; the rest of it bends the more, 1/(1 − rigid) times the mean curvature. ``less``:
    (share, angle) of strips of an element, the angle in degrees from the first axis, whose material belongs to another
    wall: their mass and the force along them are taken out. A share below zero adds a strip."""

    laminate: Laminate
    shear: str = "energy"
    k: float = SHEAR_CORRECTION
    offset: float = 0.0
    rigid: float = 0.0
    less: tuple[tuple[float, float], ...] = ()
    matrix: np.ndarray = field(init=False)
    flow: ShearFlow = field(init=False, repr=False)
    _stress: np.ndarray = field(init=False, repr=False)

    def __post_init__(self) -> None:
        lam = self.laminate
        Qb, t = lam.Qbar, lam.thicknesses
        Gb = rotated_shear(np.array([ply_transverse_shear(p.material) for p in lam.plies]), lam.angles)
        T, C = self._shift, np.asarray(section_matrix(Qb, Gb, t, self.shear, self.k))
        if self.rigid or self.less:
            if not 0.0 <= self.rigid < 1.0 or sum(max(s, 0.0) for s, _ in self.less) >= 1.0 or np.abs(
                    C[:3, 3:6]).max() > 1e-9 * t.sum() * np.abs(C[:3, :3]).max():
                raise ValueError("rigid, less: shares below 1, for a laminate whose stretching and bending are not "
                                 "coupled")
            C = C.copy()
            C[3:, 3:] /= 1.0 - self.rigid
            S = np.linalg.inv(C[:3, :3])
            for share, angle in self.less:                              # N and ε of a strip that only pulls and pushes
                c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
                v = np.array([c * c, s * s, c * s])
                C[:3, :3] -= share / float(v @ S @ v) * np.outer(v, v)
        object.__setattr__(self, "matrix", T.T @ C @ T)
        object.__setattr__(self, "flow", shear_flow(Qb, t))
        object.__setattr__(self, "_stress", np.asarray(ply_stress_matrix(lam.Q_plies, lam.angles, t)))

    @property
    def _shift(self) -> np.ndarray:
        """From strains of the surface to those of the middle of the laminate, ε + offset · κ."""
        T = np.eye(8)
        T[:3, 3:6] = self.offset * np.eye(3)
        return T

    @classmethod
    def isotropic(cls, E: float, nu: float, thickness: float, alpha: float | None = None,
                  rho: float | None = None, offset: float = 0.0, rigid: float = 0.0,
                  less: tuple[tuple[float, float], ...] = ()) -> LaminateSection:
        """One homogeneous isotropic layer (the shear factor of both models is 5/6)."""
        a = None if alpha is None else (alpha, alpha)
        return cls(Laminate.from_angles(ElasticTensor.isotropic(E, nu), [0.0], thickness, a, rho=rho), offset=offset,
                   rigid=rigid, less=less)

    @property
    def thickness(self) -> float:
        return self.laminate.thickness

    @property
    def A(self) -> np.ndarray:
        return self.matrix[:3, :3]

    @property
    def B(self) -> np.ndarray:
        return self.matrix[:3, 3:6]

    @property
    def D(self) -> np.ndarray:
        return self.matrix[3:6, 3:6]

    @property
    def shear_stiffness(self) -> np.ndarray:
        return self.matrix[6:, 6:]

    @property
    def mass(self) -> np.ndarray | None:
        rho = [p.rho for p in self.laminate.plies]
        if any(r is None for r in rho):
            return None
        z, r = self.laminate.z + self.offset, np.array(rho, float)
        here = 1.0 - sum(s for s, _ in self.less)
        return here * np.array([(r * (z[1:] ** p - z[:-1] ** p) / p).sum() for p in (1, 2, 3)])

    def thermal(self, dT0: float, dT1: float = 0.0) -> np.ndarray:
        """r_T (8,) for the temperature change ΔT0 + z ΔT1, z from the middle of the laminate. The share of an element
        that does not bend does not bend by heat either: the moment that holds it is the same."""
        return np.asarray(self._shift.T @ np.concatenate([*self.laminate.thermal_resultants(dT0, dT1), np.zeros(2)]))

    def strains(self, r: Any, dT0: float = 0.0, dT1: float = 0.0) -> np.ndarray:
        """Generalised strains (..., 8) for resultants (..., 8)."""
        full = np.asarray(r, float) + self.thermal(dT0, dT1)
        return np.asarray(np.linalg.solve(self.matrix, full[..., None])[..., 0])

    def ply_stresses(self, e: Any, dT0: Any = 0.0, dT1: Any = 0.0) -> Any:
        """[σ₁₁, σ₂₂, τ₁₂] in ply axes at the bottom and the top of every ply, (..., n, 2, 3), for generalised strains
        ``e`` (..., 8) (or the first six of them) and the temperature change ΔT0 + z ΔT1 (numbers or arrays (...)).
        Torch in, Torch out."""
        xp = _ns(e)
        ee = e if xp is not np else np.asarray(e, float)
        T = self._shift[:6, :6].copy()
        T[3:, 3:] /= 1.0 - self.rigid
        out = xp.einsum("ksij,...j->...ksi", _like(xp, self._stress @ T, ee), ee[..., :6])
        if np.any(np.asarray(dT0) != 0.0) or np.any(np.asarray(dT1) != 0.0):
            lam, z = self.laminate, self.laminate.z
            a = np.array([p.alpha for p in lam.plies], float) if lam.alpha_bar is not None else np.zeros((0, 2))
            q = np.einsum("kij,kj->ki", lam.Q_plies, np.concatenate([a, np.zeros((len(a), 1))], axis=1))    # (n, 3)
            zs = np.stack([z[:-1], z[1:]], axis=1)                                                         # (n, 2)
            T0, T1 = np.asarray(dT0, float)[..., None, None], np.asarray(dT1, float)[..., None, None]
            out = out - _like(xp, (T0 + zs * T1)[..., None] * q[:, None, :], ee)
        return out

    def shear_stresses(self, Q: Any, places: Sequence[float] = (-1.0, 0.0, 1.0)) -> Any:
        """[τ_xz, τ_yz] in the axes of the laminate, (..., n, len(places), 2), for shear resultants Q (..., 2): F(z) Q
        of the module notes, an estimate when plies lie at an angle."""
        xp = _ns(Q)
        q = Q if xp is not np else np.asarray(Q, float)
        F = np.stack([np.asarray(self.flow.at(x)) for x in places], axis=1)                          # (n, p, 2, 2)
        return xp.einsum("kpij,...j->...kpi", _like(xp, F, q), q)


    def shear_from_gradients(self, e_x: Any, e_y: Any, places: Sequence[float] = (-1.0, 0.0, 1.0),
                             Q: Any = None) -> Any:
        """:func:`equilibrium_shear` of this laminate. With the shear resultants ``Q`` (..., 2) the difference between
        them and those of the gradients, [M_x,x + M_xy,y, M_xy,x + M_y,y], is added with the distribution F(z); it
        vanishes when the gradients are exact."""
        xp = _ns(e_x, e_y, Q)
        ref = next((a for a in (e_x, e_y, Q) if _is_torch(a)), None)
        if self.offset:
            n = e_x.shape[-1]
            T = _like(xp, self._shift[:n, :n], ref)
            e_x, e_y = (xp.einsum("ij,...j->...i", T, _like(xp, e, ref)) for e in (e_x, e_y))
        tau = equilibrium_shear(self.laminate.Qbar, self.laminate.thicknesses, e_x, e_y, places)
        if Q is None:
            return tau
        own = self._shift.copy()                                      # of the middle itself: C = T⁻ᵀ matrix T⁻¹
        own[:3, 3:6] *= -1.0
        K = _like(xp, (own.T @ self.matrix @ own)[3:6, :6], ref)
        mx, my = (xp.einsum("ij,...j->...i", K, _like(xp, e, ref)) for e in (e_x, e_y))
        left = _like(xp, Q, ref) - xp.stack([mx[..., 0] + my[..., 2], mx[..., 2] + my[..., 1]], -1)
        return tau + self.shear_stresses(left, places)


def in_plane_transformed(material: ElasticTensor, angles_deg: Any) -> tuple[Any, Any]:
    """(Q̄ (..., 3, 3), Ḡ (..., 2, 2)) of one ply material at the angles (...)."""
    ang = angles_deg if _is_torch(angles_deg) else np.asarray(angles_deg, float)
    Qb = transformed_reduced_stiffness(ply_reduced_stiffness(material), ang.reshape(-1))
    return Qb.reshape(*ang.shape, 3, 3), rotated_shear(ply_transverse_shear(material), ang)


def in_plane_expansion(alpha: Any, angles_deg: Any) -> Any:
    """ᾱ (..., 3) = [α_x, α_y, α_xy (engineering)] of plies with the expansions (α₁, α₂) at the angles (...); NumPy or
    Torch."""
    xp = _ns(angles_deg)
    ang = angles_deg if _is_torch(angles_deg) else np.asarray(angles_deg, float)
    c, s = xp.cos(ang * (math.pi / 180.0)), xp.sin(ang * (math.pi / 180.0))
    a1, a2 = float(alpha[0]), float(alpha[1])
    return xp.stack([c * c * a1 + s * s * a2, s * s * a1 + c * c * a2, 2.0 * c * s * (a1 - a2)], -1)
