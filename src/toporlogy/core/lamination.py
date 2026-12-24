"""Lamination parameters: what the angles and the order of the plies do to the stiffness of a laminate, in 12 numbers.

For plies of one material the in-plane, coupling and bending stiffnesses of classical laminate theory are linear in

    ξᴬ = ∫ c(θ(z)) dz/h ,   ξᴮ = 4 ∫ c(θ(z)) z dz/h² ,   ξᴰ = 12 ∫ c(θ(z)) z² dz/h³ ,
    c(θ) = [cos 2θ, cos 4θ, sin 2θ, sin 4θ] ,   −h/2 ≤ z ≤ h/2 ,

    A = h Γ(ξᴬ) ,   B = h²/4 Γ′(ξᴮ) ,   D = h³/12 Γ(ξᴰ) ,   Γ(ξ) = Γ₀ + Σ Γ_i ξ_i ,   Γ′ the same without Γ₀ ,

with five constants U₁…U₅ of the ply (Tsai and Pagano). Every lay-up is a point of a convex set, whatever its number of
plies, so a design in ξ has no local optima of its own and its best value is a bound for every stacking sequence.

**The set.** A symmetric laminate has θ(u), u = 2|z|/h from the middle to the face, and ξᴮ = 0. For any weights a, d

    max over all lay-ups of a·ξᴬ + d·ξᴰ = ∫₀¹ max over θ of (a + 3u² d)·c(θ) du      (:func:`support`),

because every height can take its own best angle. A point is feasible when it satisfies this for all a, d. With a set of
allowed angles the largest is taken over that set. For single components this gives the known bounds
¼(ξᴬ + 1)³ − 1 ≤ ξᴰ ≤ ¼(ξᴬ − 1)³ + 1.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core.laminate import ply_interfaces, ply_reduced_stiffness
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.references import cite

__all__ = ["LaminationParameters", "angle_functions", "ply_invariants", "invariant_matrices", "lamination_parameters",
           "laminate_stiffness", "support", "leaves_the_set"]


def angle_functions(angles_deg: Any) -> np.ndarray:
    """c(θ) (..., 4) of the module notes."""
    t = np.deg2rad(np.asarray(angles_deg, float))
    return np.stack([np.cos(2 * t), np.cos(4 * t), np.sin(2 * t), np.sin(4 * t)], -1)


@dataclass(frozen=True)
class LaminationParameters:
    """ξᴬ, ξᴮ, ξᴰ, four numbers each."""

    A: np.ndarray
    B: np.ndarray
    D: np.ndarray


def ply_invariants(material: ElasticTensor) -> np.ndarray:
    """[U₁, …, U₅] of the reduced stiffness of a ply."""
    Q = ply_reduced_stiffness(material)
    a, b, c, d = Q[0, 0], Q[1, 1], Q[0, 1], Q[2, 2]
    return np.array([3 * a + 3 * b + 2 * c + 4 * d, 4 * (a - b), a + b - 2 * c - 4 * d, a + b + 6 * c - 4 * d,
                     a + b - 2 * c + 4 * d]) / 8.0


def invariant_matrices(material: ElasticTensor) -> np.ndarray:
    """Γ₀, …, Γ₄ (5, 3, 3)."""
    U1, U2, U3, U4, U5 = ply_invariants(material)
    return np.array([[[U1, U4, 0], [U4, U1, 0], [0, 0, U5]], [[U2, 0, 0], [0, -U2, 0], [0, 0, 0]],
                     [[U3, -U3, 0], [-U3, U3, 0], [0, 0, -U3]], [[0, 0, U2 / 2], [0, 0, U2 / 2], [U2 / 2, U2 / 2, 0]],
                     [[0, 0, U3], [0, 0, -U3], [U3, -U3, 0]]])


@cite("tsai_pagano_1968", note="invariants and lamination parameters; memory, checked against laminate theory")
def lamination_parameters(angles_deg: Any, thicknesses: Any = 1.0) -> LaminationParameters:
    """Of the plies ``angles_deg`` from the bottom to the top with one thickness or one for each."""
    a = np.asarray(angles_deg, float).reshape(-1)
    t = np.broadcast_to(np.asarray(thicknesses, float), a.shape)
    z, h, c = ply_interfaces(t), float(t.sum()), angle_functions(a)
    return LaminationParameters(*(f / h ** p * ((z[1:] ** p - z[:-1] ** p) / p @ c) for f, p in
                                  ((1.0, 1), (4.0, 2), (12.0, 3))))


def laminate_stiffness(xi: LaminationParameters, material: ElasticTensor, thickness: float) -> np.ndarray:
    """[[A, B], [B, D]] (6, 6) of a laminate of one material."""
    G, h = invariant_matrices(material), float(thickness)
    A, B, D = (np.tensordot(np.asarray(v, float), G[1:], 1) for v in (xi.A, xi.B, xi.D))
    A, B, D = h * (G[0] + A), 0.25 * h ** 2 * B, h ** 3 / 12.0 * (G[0] + D)
    return np.block([[A, B], [B, D]])


def support(a: Any, d: Any, angles_deg: Any = None, points: int = 400) -> float:
    """The largest a·ξᴬ + d·ξᴰ of all symmetric laminates, with any angles or with those of ``angles_deg`` (module
    notes); Gauss quadrature over the thickness with ``points`` points."""
    th = np.arange(0.0, 180.0, 0.25) if angles_deg is None else np.asarray(angles_deg, float)
    x, w = np.polynomial.legendre.leggauss(points)
    u = 0.5 * (x + 1.0)
    g = (np.asarray(a, float) + 3.0 * u[:, None] ** 2 * np.asarray(d, float)) @ angle_functions(th).T
    best = g.max(axis=1)
    if angles_deg is None:                                              # between the angles of the grid: a parabola
        j, n = g.argmax(axis=1), len(th)
        lo, hi = g[np.arange(points), (j - 1) % n], g[np.arange(points), (j + 1) % n]
        curve = 2.0 * best - lo - hi
        best = best + np.where(curve > 0.0, (hi - lo) ** 2 / (8.0 * np.where(curve > 0.0, curve, 1.0)), 0.0)
    return float(0.5 * w @ best)


def leaves_the_set(xi: LaminationParameters, angles_deg: Any = None, directions: int = 2000, seed: int = 0) -> float:
    """Largest amount by which ξ leaves the set of the symmetric laminates over random ``directions`` (≤ 0: none found).
    A test of necessary conditions."""
    rng, p = np.random.default_rng(seed), np.concatenate([xi.A, xi.D])
    worst = -math.inf
    for v in rng.normal(size=(directions, 8)):
        v = v / np.linalg.norm(v)
        worst = max(worst, float(v @ p) - support(v[:4], v[4:], angles_deg, 60))
    return worst
