"""Exact answer of an endless laminate to a periodic load: three-dimensional elasticity, and the first-order theory of
the shells of this library. Their difference says how far the shell theory can be trusted for a lay-up and a wavelength.

The laminate −h/2 ≤ z ≤ h/2 carries the load q₀ cos θ, θ = k_x x + k_y y, along +z on its top face. The plies may lie at
any angle. The answer has the same period,

    u = −U(z) sin θ ,  v = −V(z) sin θ ,  w = W(z) cos θ ,  τ_xz = −X(z) sin θ ,  τ_yz = −Y(z) sin θ ,
    σ_x, σ_y, τ_xy, σ_z = (their amplitude)(z) cos θ .

**Three dimensions** (:func:`elasticity_bending`). In a ply with the stiffness C (order xx, yy, zz, yz, xz, xy;
symmetric about its own plane) the shear strains are [Γ_y, Γ_x] = [[C₄₄, C₄₅], [C₄₅, C₅₅]]⁻¹ [Y, X], the strains in the
plane ε_x = −k_x U, ε_y = −k_y V, γ_xy = −(k_y U + k_x V), and y = [U, V, W, X, Y, S = σ_z] obeys y′ = M y with

    U′ = Γ_x − k_x W ,   V′ = Γ_y − k_y W ,   W′ = (S − C₁₃ε_x − C₂₃ε_y − C₃₆γ_xy)/C₃₃ ,
    X′ = −k_x σ_x − k_y τ_xy ,   Y′ = −k_x τ_xy − k_y σ_y ,   S′ = k_x X + k_y Y .

y is continuous between the plies, so the state at the top is Π exp(M_k t_k) times that at the bottom; the bottom is
free and the load acts at the top. The solution satisfies every equation of linear elasticity and is therefore the only
one with this period.

**Bifurcation** (:func:`bifurcation_factor`). A laminate whose plies carry the stresses λσ⁰ in their plane (σ⁰: x, y,
xy, constant in every ply) has a neighbouring equilibrium of the same period when the equations of the increments,

    X′ = −k_x σ_x − k_y τ_xy + sU ,   Y′ = −k_x τ_xy − k_y σ_y + sV ,   S′ = k_x X + k_y Y + sW ,
    s = λ(σ⁰_x k_x² + σ⁰_y k_y² + 2τ⁰_xy k_x k_y) ,

have a solution with both faces free. The smallest λ > 0 contains every way in which the endless plate can buckle with
this period: as a whole, by shear crimping, and by wrinkling of the faces of a sandwich.

**First order** (:func:`first_order_bending`): the same amplitudes in the theory of
:mod:`toporlogy.core.laminate_section`, five equations.

**Simply supported cross-ply plates.** A plate 0 ≤ x ≤ a, 0 ≤ y ≤ b under q₀ sin αx sin βy with free sliding of its
edges in their own normal direction is the difference of the waves (α, −β) and (α, β) over two. For plies along x and y
its amplitudes are those of (α, β) here (with the sign of τ_xy turned): u = U cos αx sin βy, v = V sin αx cos βy,
w = W sin αx sin βy, σ_x and σ_y with sin αx sin βy. This is the problem that Pagano solved in 1970 by another way.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.linalg import expm

from toporlogy.core.laminate import Laminate
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.references import cite

__all__ = ["BendingProfile", "elasticity_bending", "layer_stiffness", "bifurcation_factor", "first_order_bending"]


@dataclass(frozen=True)
class BendingProfile:
    """Amplitudes (module notes) at the heights ``z`` (n_plies, n_points), every ply from its bottom to its top."""

    z: np.ndarray
    u: np.ndarray
    v: np.ndarray
    w: np.ndarray
    sxx: np.ndarray
    syy: np.ndarray
    sxy: np.ndarray
    sxz: np.ndarray
    syz: np.ndarray
    szz: np.ndarray

    def deflection(self, z: float = 0.0) -> float:
        """W at the height ``z`` (linear between the points)."""
        order = np.argsort(self.z.ravel(), kind="stable")
        return float(np.interp(z, self.z.ravel()[order], self.w.ravel()[order]))


def _turned(laminate: Laminate) -> list[np.ndarray]:
    """Stiffness (6, 6) of every ply in the axes of the laminate."""
    out = []
    for p in laminate.plies:
        C = np.asarray(p.material.stiffness(), float)
        if max(np.abs(C[:3, 3:5]).max(), np.abs(C[3:5, 5]).max()) > 1e-12 * np.abs(C).max():
            raise ValueError("this solution needs plies that are symmetric about their own plane")
        c, s = np.cos(np.deg2rad(p.angle)), np.sin(np.deg2rad(p.angle))
        if abs(round(p.angle / 90.0) * 90.0 - p.angle) < 1e-12:
            c, s = float(round(c)), float(round(s))
        T = np.zeros((6, 6))                                          # ply strains (engineering) from laminate strains
        T[0, [0, 1, 5]], T[1, [0, 1, 5]] = (c * c, s * s, c * s), (s * s, c * c, -c * s)
        T[5, [0, 1, 5]] = -2 * c * s, 2 * c * s, c * c - s * s
        T[2, 2], T[3, 3], T[3, 4], T[4, 3], T[4, 4] = 1.0, c, -s, s, c
        out.append(T.T @ C @ T)
    return out


def _law(C: np.ndarray, kx: float, ky: float) -> tuple[np.ndarray, np.ndarray]:
    """M (6, 6) of the module notes and the rows (3, 6) that give σ_x, σ_y, τ_xy."""
    G = np.linalg.inv(C[3:5, 3:5])                                                    # [Γ_y, Γ_x] = G [Y, X]
    M, e = np.zeros((6, 6)), np.zeros((3, 6))
    e[0, 0], e[1, 1], e[2, 0], e[2, 1] = -kx, -ky, -ky, -kx
    M[0, 2], M[0, 3], M[0, 4] = -kx, G[1, 1], G[1, 0]
    M[1, 2], M[1, 3], M[1, 4] = -ky, G[0, 1], G[0, 0]
    M[2] = -(C[2, [0, 1, 5]] @ e) / C[2, 2]
    M[2, 5] = 1.0 / C[2, 2]
    i = [0, 1, 5]
    s = C[np.ix_(i, i)] @ e + np.outer(C[i, 2], M[2])
    M[3], M[4] = -kx * s[0] - ky * s[2], -kx * s[2] - ky * s[1]
    M[5, 3], M[5, 4] = kx, ky
    return M, s


@cite("pagano_1970", note="the problem of the simply supported plate; solved here with matrix exponentials for plies "
                          "at any angle, the paper was not read")
def elasticity_bending(laminate: Laminate, kx: float, ky: float, q0: float = 1.0, points: int = 9) -> BendingProfile:
    """The three-dimensional solution (module notes) at ``points`` heights of every ply."""
    if not kx ** 2 + ky ** 2 > 0.0:
        raise ValueError("the load needs a finite period: kx or ky must differ from zero")
    Cs, t = _turned(laminate), laminate.thicknesses
    h, E = float(t.sum()), max(float(np.abs(C).max()) for C in Cs)                  # lengths over h, stresses over E
    laws = [(*_law(C / E, kx * h, ky * h), float(tk)) for C, tk in zip(Cs, t / h, strict=True)]
    T = np.eye(6)
    for M, _, tk in laws:
        T = expm(M * tk) @ T
    y = np.zeros(6)
    y[:3] = np.linalg.solve(T[3:, :3], [0.0, 0.0, q0 / E])
    z, rows = -0.5, []
    for M, s, tk in laws:
        at = np.linspace(0.0, tk, points)
        Y = np.array([expm(M * v) @ y for v in at])
        sig = Y @ s.T * E
        rows.append([(z + at) * h, *(Y[:, :3].T * h), *sig.T, *(Y[:, 3:].T * E)])
        y, z = Y[-1], z + tk
    return BendingProfile(*(np.array(v) for v in zip(*rows, strict=True)))


def layer_stiffness(M: np.ndarray, thickness: float) -> tuple[np.ndarray, int]:
    """(K, count) of a layer whose amplitudes obey y′ = M y: the symmetric stiffness (6, 6) between the displacements
    [U, V, W] of its bottom and its top and the forces per area on these two faces, and the number of its own
    bifurcation loads with both faces held that have been passed (0 without initial stress). A thin sublayer comes from
    the matrix exponential, thicker ones from joining two equal halves, so nothing grows with the thickness."""
    grow = float(np.abs(np.linalg.eigvals(M)).max()) * thickness
    n = max(0, int(np.ceil(np.log2(max(grow, 1e-300)))) + 1)
    T = expm(M * (thickness / 2 ** n))
    c = np.linalg.solve(T[:3, 3:], np.hstack([-T[:3, :3], np.eye(3)]))                # stresses at the bottom
    K = np.vstack([-c, T[3:, 3:] @ c + np.hstack([T[3:, :3], np.zeros((3, 3))])])
    K, count = 0.5 * (K + K.T), 0
    for _ in range(n):
        a, b, d = K[:3, :3], K[:3, 3:], K[3:, 3:]
        mid = a + d
        count = 2 * count + int((np.linalg.eigvalsh(mid) < 0.0).sum())
        x = np.linalg.solve(mid, np.hstack([b.T, b]))
        K = np.vstack([np.hstack([a, np.zeros((3, 3))]) - b @ x, np.hstack([np.zeros((3, 3)), d]) - b.T @ x])
        K = 0.5 * (K + K.T)
    return K, count


def bifurcation_factor(laminate: Laminate, stress: Any, kx: float, ky: float, highest: float = 1e6,
                       tol: float = 1e-9) -> float:
    """The smallest λ > 0 at which the laminate with the ply stresses λ ``stress`` (n_plies, 3) [σ_x, σ_y, τ_xy] in the
    axes of the laminate has a neighbouring equilibrium with the wave numbers kx, ky (module notes); inf when there is
    none up to ``highest``. The number of bifurcation loads below a given λ is counted (Wittrick and Williams), so none
    can be missed. Exact for this problem, but only as linear as the material: a stress above the strength of a ply is
    no answer."""
    if not kx ** 2 + ky ** 2 > 0.0:
        raise ValueError("the mode needs a finite period: kx or ky must differ from zero")
    Cs, t = _turned(laminate), laminate.thicknesses
    s0 = np.asarray(stress, float).reshape(len(Cs), 3)
    g = s0 @ np.array([kx ** 2, ky ** 2, 2.0 * kx * ky])
    if not (g < 0.0).any():
        return float("inf")                                              # no ply is compressed along the wave
    h, E, n = float(t.sum()), max(float(np.abs(C).max()) for C in Cs), len(Cs)
    laws = [(_law(C / E, kx * h, ky * h)[0], float(tk), float(v) * h ** 2 / E) for C, tk, v in
            zip(Cs, t / h, g, strict=True)]

    def passed(lam: float) -> int:
        K, count = np.zeros((3 * n + 3, 3 * n + 3)), 0
        for i, (M, tk, s) in enumerate(laws):
            A = M.copy()
            A[[3, 4, 5], [0, 1, 2]] += lam * s
            k, c = layer_stiffness(A, tk)
            K[3 * i:3 * i + 6, 3 * i:3 * i + 6] += k
            count += c
        return count + int((np.linalg.eigvalsh(K) < 0.0).sum())

    low, up = 0.0, 1e-9 * highest
    while passed(up) == 0:
        low, up = up, 4.0 * up
        if low >= highest:
            return float("inf")
    while up - low > tol * up:
        mid = 0.5 * (low + up) if low > 0.25 * up else max(math.sqrt(low * up), 0.25 * up)
        low, up = (mid, up) if passed(mid) == 0 else (low, mid)
    return 0.5 * (low + up)


def first_order_bending(section: LaminateSection, kx: float, ky: float, q0: float = 1.0,
                        places: Sequence[float] = (-1.0, 0.0, 1.0), recovery: str = "gradients") -> BendingProfile:
    """The solution of the first-order theory with ``section`` at the relative heights ``places`` of every ply. The
    in-plane stresses are those of the plies; ``recovery`` of the transverse shear stresses: ``"gradients"`` of the
    strains or ``"resultants"`` (:mod:`~toporlogy.core.laminate_section`); szz is not part of the theory (nan)."""
    if recovery not in ("gradients", "resultants"):
        raise ValueError(f"recovery: gradients | resultants, got {recovery!r}")
    H = np.zeros((8, 5))                                              # of [U, V, W, Φ_x, Φ_y], φ = −Φ sin θ
    H[0, 0], H[1, 1], H[2, 0], H[2, 1] = -kx, -ky, -ky, -kx
    H[3, 3], H[4, 4], H[5, 3], H[5, 4] = -kx, -ky, -ky, -kx
    H[6, 2], H[6, 3], H[7, 2], H[7, 4] = kx, 1.0, ky, 1.0             # γ = −(…) sin θ
    C = section.matrix
    q = np.linalg.solve(H.T @ C @ H, [0.0, 0.0, q0, 0.0, 0.0])
    e = H @ q
    lam = section.laminate
    z0, z1, xi = lam.z[:-1], lam.z[1:], np.asarray(places, float)
    z = 0.5 * (z0 + z1)[:, None] + 0.5 * xi * (z1 - z0)[:, None]
    s = np.einsum("kij,kpj->kpi", lam.Qbar, e[:3] + z[..., None] * e[3:6])
    if recovery == "gradients":                                        # d/dx cos θ = −k_x sin θ, and τ = −(…) sin θ
        tau = np.asarray(section.shear_from_gradients(kx * e[:6], ky * e[:6], list(xi)))
    else:
        tau = np.asarray(section.shear_stresses((C @ e)[6:], list(xi)))
    return BendingProfile(z, q[0] + z * q[3], q[1] + z * q[4], np.full(z.shape, q[2]), s[..., 0], s[..., 1], s[..., 2],
                          tau[..., 0], tau[..., 1], np.full(z.shape, np.nan))
