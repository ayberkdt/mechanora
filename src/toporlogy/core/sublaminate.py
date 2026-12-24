"""A delamination under the outer plies of a laminate in compression: from which size it opens, and whether it can grow.

A delamination separates the outermost plies, the *sublaminate*, from the rest. While these plies stay flat, a membrane
force runs past the crack and nothing happens at its front. Compressed enough for its size, the sublaminate buckles
away, opens the crack and releases energy. The rest of the laminate is taken as rigid: it gives the sublaminate its
strains, and the sublaminate is clamped to it along the front.

**Size** (:meth:`Sublaminate.opening`). The sublaminate is a thin plate with an elliptic edge under the membrane forces
N that it has inside the laminate. The smallest size that bifurcates satisfies

    ∫ κᵀ D* κ dA + ∫ ∇wᵀ N ∇w dA = 0 ,    D* = D − B A⁻¹ B .

With D* the membrane strains relax freely at every point, which a real plate cannot do: the size is on the safe side for
unsymmetric sublaminates and exact for symmetric ones. w = (1 − r²)² times polynomials up to a ``degree``; an isotropic
circle of the radius a gives N a²/D = 14.682.

**Energy** (:func:`released_energy`). The slopes of the buckled plies add the strain ½ ∇w ∇wᵀ to that in their plane;
its mean E over the opened area is positive semidefinite. The largest energy per area that this can release is

    R = max over E ⪰ 0 of ( −N : E − ½ E : A : E ) .

If the strains A⁻¹N are contractions in all directions, the maximum is the whole membrane energy ½ N A⁻¹ N; otherwise
the best E acts in one direction n and R = max ⟨−N_nn⟩²/(2 A_nn). R is a bound for every shape and size of the opened
area Ω: the energy is a convex function of the strains and curvatures, and the mean curvature of a clamped plate is that
of the base, so by Jensen's inequality it cannot fall by more than R|Ω|. With R below the critical energy release rate
G_c the bonded state has therefore the smallest sum of elastic and fracture energy of all states.

**Growth of a flaw that exists** (:func:`strip_release`, :func:`growth_energy`). The bound above is one for the mean
over the whole growth; at one size G can be larger. A straight blister of the width w keeps the compression
n_c = 4π² D*/w² of its buckling load, and with n across the strip before buckling and a = A_nn the energy release rate
at its fronts is

    G = (n − n_c)(n + 3 n_c)/(2a) ≤ (4/3) n²/(2a) ,

the largest value at n = 3 n_c. So no straight delamination of any width grows while (4/3) R < G_c. For a circle under
equal compression G stays below R at all loads (DG5 of ``docs/foundations/prereg/SD7b_composite_panel.md``, computed up
to 1000 times the buckling load); for other shapes (4/3) R is an estimate. The front opens and slides, and sliding gains
with the size; the critical value of pure opening, the smallest one, is the safe comparison.

**Limits.** Linear elastic plies, moderate rotations, one loading, no contact, a base that does not give way (thick
compared with the sublaminate). Growth in shear under plies that stay flat, growth under repeated loads and the start of
a delamination are other questions; for the last see
:class:`~toporlogy.optimization.laminate_responses.InterlaminarIndex`.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import numpy as np

from toporlogy.core.laminate import Laminate
from toporlogy.core.sandwich import bending_along, compression, worst_direction

__all__ = ["Sublaminate", "opening_size", "released_energy", "growth_energy", "strip_release"]


@lru_cache(maxsize=16)
def _shapes(degree: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Second derivatives (3, m, q) and slopes (2, m, q) of (1 − ξ² − η²)² ξⁱ ηʲ, i + j ≤ degree, and the weights (q,)
    of a rule on the unit circle that integrates their products exactly."""
    n = degree + 5
    x, wx = np.polynomial.legendre.leggauss(n)
    r, wr = 0.5 * (x + 1.0), 0.5 * wx
    th = 2.0 * np.pi * np.arange(4 * n) / (4 * n)
    X, Y = (r[:, None] * np.cos(th)).ravel(), (r[:, None] * np.sin(th)).ravel()
    W = np.repeat(wr * r * 2.0 * np.pi / (4 * n), 4 * n)
    P = 1.0 - X * X - Y * Y

    def mono(k: int, v: np.ndarray, d: int) -> np.ndarray:
        """d-th derivative of vᵏ."""
        return np.zeros_like(v) if k < d else math.perm(k, d) * v ** (k - d)
    second, slope = [], []
    for i in range(degree + 1):
        for j in range(degree + 1 - i):
            f, fx, fy = mono(i, X, 0) * mono(j, Y, 0), mono(i, X, 1) * mono(j, Y, 0), mono(i, X, 0) * mono(j, Y, 1)
            fxx, fyy, fxy = mono(i, X, 2) * mono(j, Y, 0), mono(i, X, 0) * mono(j, Y, 2), mono(i, X, 1) * mono(j, Y, 1)
            slope.append((P * (P * fx - 4.0 * X * f), P * (P * fy - 4.0 * Y * f)))
            second.append(((8.0 * X * X - 4.0 * P) * f - 8.0 * P * X * fx + P * P * fxx,
                           (8.0 * Y * Y - 4.0 * P) * f - 8.0 * P * Y * fy + P * P * fyy,
                           2.0 * (8.0 * X * Y * f - 4.0 * P * (X * fy + Y * fx) + P * P * fxy)))
    return np.swapaxes(np.array(second), 0, 1), np.swapaxes(np.array(slope), 0, 1), W


def opening_size(D: Any, N: Any, ratio: float = 1.0, angle: float = 0.0, degree: int = 8) -> np.ndarray:
    """(...) length of the first axis of the smallest elliptic delamination that opens under the membrane forces ``N``
    (..., 3) of a sublaminate with the bending stiffness ``D`` (3, 3); inf where nothing is compressed. ``ratio``: the
    second axis over the first; ``angle`` [degrees] of the first axis from x."""
    if not ratio > 0.0:
        raise ValueError("ratio > 0 is required")
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    R = np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])
    DD, n = R @ np.asarray(D, float) @ R.T, np.asarray(N, float) @ R.T
    second, slope, W = _shapes(int(degree))
    k = second / np.array([1.0, ratio ** 2, ratio])[:, None, None]
    g = slope / np.array([1.0, ratio])[:, None, None]
    K = np.einsum("iaq,ij,jbq,q->ab", k, DD, k, W, optimize=True)
    G = np.stack([np.einsum("aq,bq,q->ab", g[0], g[0], W), np.einsum("aq,bq,q->ab", g[1], g[1], W),
                  np.einsum("aq,bq,q->ab", g[0], g[1], W) + np.einsum("aq,bq,q->ab", g[1], g[0], W)])
    L = np.linalg.inv(np.linalg.cholesky(K))
    S = L @ G @ L.T
    top = np.linalg.eigvalsh(-np.einsum("...i,iab->...ab", n, S))[..., -1]
    least = 1e-12 * np.abs(n).max(axis=-1) * np.abs(S).max()
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(top > least, 2.0 / np.sqrt(np.maximum(top, 0.0)), np.inf)


def _contracts(e: np.ndarray) -> np.ndarray:
    """Strains (..., 3) that shorten every direction."""
    return np.asarray((e[..., 0] + e[..., 1] <= 0.0) & (4.0 * e[..., 0] * e[..., 1] >= e[..., 2] ** 2))


def released_energy(A: Any, N: Any) -> tuple[np.ndarray, np.ndarray]:
    """(R, θ [radians]) of the module notes for the membrane stiffness ``A`` (3, 3) and forces ``N`` (..., 3). θ is the
    direction in which the plies shorten, nan where they shorten in all."""
    AA, n = np.asarray(A, float), np.asarray(N, float)
    e = np.linalg.solve(AA, n[..., None])[..., 0]
    whole = 0.5 * (n * e).sum(axis=-1)
    one, th = worst_direction(lambda f, t: np.asarray(np.maximum(compression(f, t), 0.0) ** 2 /
                                                      (2.0 * bending_along(AA, t))), n, np.pi)
    every = _contracts(e)
    return np.where(every, whole, one), np.where(every, np.nan, th)


def growth_energy(A: Any, N: Any) -> np.ndarray:
    """(4/3) R: the largest energy release rate of a straight delamination of any width (module notes)."""
    return np.asarray(4.0 / 3.0 * released_energy(A, N)[0])


def strip_release(n: Any, width: Any, membrane: float, bending: float) -> np.ndarray:
    """Energy release rate at the fronts of a straight blister of the ``width`` for the compression ``n`` > 0 across it,
    with the ``membrane`` stiffness and the (reduced) ``bending`` stiffness in this direction (module notes); 0 while it
    is flat."""
    f, crit = np.asarray(n, float), 4.0 * np.pi ** 2 * bending / np.asarray(width, float) ** 2
    return np.where(f > crit, (f - crit) * (f + 3.0 * crit) / (2.0 * membrane), 0.0)


@dataclass(frozen=True)
class Sublaminate:
    """The ``plies`` outermost plies of ``laminate`` on its upper (``top``) or lower side."""

    laminate: Laminate
    plies: int
    top: bool = True

    def __post_init__(self) -> None:
        if not 0 < self.plies < len(self.laminate.plies):
            raise ValueError(f"plies: 1 to {len(self.laminate.plies) - 1}, got {self.plies}")

    @property
    def on(self) -> slice:
        n = len(self.laminate.plies)
        return slice(n - self.plies, n) if self.top else slice(0, self.plies)

    @property
    def own(self) -> Laminate:
        """The sublaminate about its own middle plane."""
        return Laminate(tuple(self.laminate.plies[self.on]))

    @property
    def bending(self) -> np.ndarray:
        """D − B A⁻¹ B."""
        own = self.own
        return np.asarray(own.D - own.B @ np.linalg.solve(own.A, own.B))

    def forces(self, strains: Any, dT0: float = 0.0, dT1: float = 0.0) -> np.ndarray:
        """(..., 3) membrane forces inside the laminate for its generalised strains (..., 6 or 8) and the temperature
        change ΔT₀ + z ΔT₁."""
        lam, e = self.laminate, np.asarray(strains, float)
        zm = 0.5 * (lam.z[:-1] + lam.z[1:])[self.on]
        eps = e[..., None, :3] + zm[:, None] * e[..., None, 3:6]
        if dT0 or dT1:
            if lam.alpha_bar is None:
                raise ValueError("a temperature change needs the thermal expansion of every ply")
            eps = eps - (dT0 + zm * dT1)[:, None] * lam.alpha_bar[self.on]
        return np.asarray(np.einsum("kij,...kj,k->...i", lam.Qbar[self.on], eps, lam.thicknesses[self.on]))

    def opening(self, N: Any, ratio: float = 1.0, angle: float = 0.0, degree: int = 8) -> np.ndarray:
        """:func:`opening_size` for the membrane forces ``N`` (..., 3)."""
        return opening_size(self.bending, N, ratio, angle, degree)

    def growth(self, N: Any) -> np.ndarray:
        """:func:`growth_energy` for the membrane forces ``N`` (..., 3)."""
        return growth_energy(self.own.A, N)
