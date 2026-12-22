"""Slip in cubic crystals and what a texture does to the yield strength: Schmid and Taylor factors, polycrystal yield
stress, r-values, and Hill48 coefficients for the anisotropic models of the repository.

A crystal deforms by slip γ_s on systems (plane normal n, direction b) with P_s = sym(b ⊗ n). For a prescribed plastic
strain increment D the slips are not unique; Taylor (1938) takes the least total slip, Bishop & Hill (1951) the largest
plastic work over the stress states that no system exceeds. The two are dual linear programs::

    M(D) = min { Σ|γ_s| : Σ γ_s P_s = D } / ε_eq  =  max { σ:D : |σ:P_s| <= 1 for all s } / ε_eq

The set {σ : |σ:P_s| <= 1} is a polytope in the five-dimensional space of deviators. Its vertices are found once per
slip family (:class:`scipy.spatial.HalfspaceIntersection`), after which M for any number of orientations is one matrix
product. With all systems equally strong (critical shear stress τ), the polycrystal yields at σ_y = ⟨M⟩ τ: an upper
bound, since every grain takes the strain of the whole (no hardening differences, no grain interaction, no twinning).

Orientations are rotation matrices g with v_crystal = g v_sample. Only the classical results of the cited papers were
used, from memory; the tests compare with their published numbers and with the linear program.
"""
from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from functools import cache
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["SLIP_FAMILIES", "slip_systems", "schmid_tensors", "max_schmid_factor", "yield_vertices", "taylor_factor",
           "random_orientations", "texture", "TEXTURE_COMPONENTS", "polycrystal_yield", "r_value",
           "hill48_coefficients"]

SLIP_FAMILIES = {"fcc": (((1, 1, 1), (1, 1, 0)),), "bcc12": (((1, 1, 0), (1, 1, 1)),),
                 "bcc24": (((1, 1, 0), (1, 1, 1)), ((1, 1, 2), (1, 1, 1))),
                 "bcc48": (((1, 1, 0), (1, 1, 1)), ((1, 1, 2), (1, 1, 1)), ((1, 2, 3), (1, 1, 1)))}
"""Slip planes and directions, {hkl}<uvw>."""


def _variants(v: Sequence[int]) -> list[tuple[int, ...]]:
    """All permutations and signs, one of every ± pair."""
    out: list[tuple[int, ...]] = []
    for p in itertools.permutations(v):
        for s in itertools.product((1, -1), repeat=3):
            w = tuple(a * b for a, b in zip(p, s, strict=True))
            if w not in out and tuple(-a for a in w) not in out:
                out.append(w)
    return out


def slip_systems(family: str) -> tuple[np.ndarray, np.ndarray]:
    """(normals, directions), unit vectors (n, 3)."""
    if family not in SLIP_FAMILIES:
        raise ValueError(f"slip family: one of {', '.join(SLIP_FAMILIES)}")
    n, b = [], []
    for plane, direction in SLIP_FAMILIES[family]:
        for p in _variants(plane):
            for d in _variants(direction):
                if sum(x * y for x, y in zip(p, d, strict=True)) == 0:
                    n.append(np.array(p, float) / math.sqrt(sum(x * x for x in p)))
                    b.append(np.array(d, float) / math.sqrt(sum(x * x for x in d)))
    return np.array(n), np.array(b)


def schmid_tensors(family: str) -> np.ndarray:
    """P = sym(b ⊗ n), (n, 3, 3)."""
    n, b = slip_systems(family)
    T = np.einsum("si,sj->sij", b, n)
    return np.asarray(0.5 * (T + T.transpose(0, 2, 1)))


def max_schmid_factor(family: str, orientations: Any, axis: Sequence[float] = (0, 0, 1)) -> np.ndarray:
    """Largest |cos φ cos λ| of every orientation for tension along ``axis`` (sample frame); 1/⟨1/m⟩ is Sachs' lower
    estimate of the polycrystal."""
    n, b = slip_systems(family)
    a = np.asarray(axis, float) / np.linalg.norm(axis)
    c = np.atleast_3d(np.asarray(orientations, float)).reshape(-1, 3, 3) @ a
    return np.asarray(np.abs((c @ n.T) * (c @ b.T)).max(axis=1))


# five orthonormal deviatoric basis tensors: σ:D = s · d
_B = np.array([np.diag([1.0, -1.0, 0.0]) / math.sqrt(2), np.diag([-1.0, -1.0, 2.0]) / math.sqrt(6),
               np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / math.sqrt(2),
               np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / math.sqrt(2),
               np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / math.sqrt(2)])


@cache
@cite("bishop_hill_1951", note="stress states that activate five or more systems; computed here as polytope vertices")
def yield_vertices(family: str) -> np.ndarray:
    """Vertices (n, 3, 3) of the single-crystal yield polytope for unit critical shear stress."""
    from scipy.spatial import HalfspaceIntersection
    A = np.einsum("sij,kij->sk", schmid_tensors(family), _B)
    half = np.c_[np.r_[A, -A], -np.ones(2 * len(A))]
    v = HalfspaceIntersection(half, np.zeros(5)).intersections
    v = v[np.lexsort(np.round(v, 9).T)]
    keep = np.r_[True, np.abs(np.diff(v, axis=0)).max(axis=1) > 1e-8]
    u = v[keep]
    u = u[np.unique(np.round(u, 8), axis=0, return_index=True)[1]]
    return np.asarray(np.einsum("nk,kij->nij", u, _B))


def _equivalent(D: np.ndarray) -> np.ndarray:
    return np.asarray(np.sqrt(2.0 / 3.0 * (D ** 2).sum(axis=(-2, -1))))


@cite("taylor_1938", "bishop_hill_1951", note="least slip / largest work; from memory, dual pair checked in the tests")
def taylor_factor(family: str, orientations: Any, strain: Any) -> np.ndarray:
    """M of every orientation for the traceless symmetric strain increment ``strain`` (3, 3), sample frame, divided by
    its von Mises equivalent (tension: the axial strain)."""
    g, D = np.asarray(orientations, float).reshape(-1, 3, 3), np.asarray(strain, float)
    tol = 1e-12 * float(np.abs(D).max()) if D.size else 0.0
    if D.shape != (3, 3) or not tol > 0 or abs(np.trace(D)) > tol or np.abs(D - D.T).max() > tol:
        raise ValueError("strain: a symmetric, traceless, nonzero 3 x 3 matrix")
    V = yield_vertices(family).reshape(-1, 9)
    out = np.empty(len(g))
    for a in range(0, len(g), 4096):
        c = np.einsum("nij,jk,nlk->nil", g[a:a + 4096], D, g[a:a + 4096], optimize=True)
        out[a:a + 4096] = (c.reshape(-1, 9) @ V.T).max(axis=1)
    return out / float(_equivalent(D))


# ------------------------------------------------------------------------------------------- textures
def random_orientations(n: int, seed: int = 0) -> np.ndarray:
    """Uniformly distributed rotations (n, 3, 3)."""
    q = np.random.default_rng(seed).standard_normal((n, 4))
    w, x, y, z = (q / np.linalg.norm(q, axis=1, keepdims=True)).T
    return np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], 1),
                     np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], 1),
                     np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], 1)], 1)


TEXTURE_COMPONENTS = {"cube": ((0, 0, 1), (1, 0, 0)), "goss": ((0, 1, 1), (1, 0, 0)), "brass": ((0, 1, 1), (2, 1, -1)),
                      "copper": ((1, 1, 2), (1, 1, -1)), "s": ((1, 2, 3), (6, 3, -4))}
"""Rolling-texture components {hkl}<uvw>: sheet normal, rolling direction."""


def texture(component: str | tuple[Sequence[int], Sequence[int]], n: int, spread: float = 10.0, seed: int = 0
            ) -> np.ndarray:
    """``n`` orientations about a component (a name of :data:`TEXTURE_COMPONENTS` or ((hkl), (uvw))) with a Gaussian
    misorientation of ``spread`` degrees, with the orthorhombic symmetry of a rolled sheet. Sample axes: x rolling,
    y transverse, z normal."""
    pair: Any = TEXTURE_COMPONENTS.get(component) if isinstance(component, str) else component
    if pair is None or len(pair) != 2 or len(pair[0]) != 3 or len(pair[1]) != 3:
        raise ValueError(f"texture: one of {', '.join(TEXTURE_COMPONENTS)}, or ((h, k, l), (u, v, w))")
    z, x = np.array(pair[0], float), np.array(pair[1], float)
    if abs(z @ x) > 1e-12:
        raise ValueError("the rolling direction must lie in the sheet plane")
    z, x = z / np.linalg.norm(z), x / np.linalg.norm(x)
    g0 = np.stack([x, np.cross(z, x), z], axis=1)                        # columns: sample axes in crystal coordinates
    rng = np.random.default_rng(seed)
    w = rng.standard_normal((n, 3)) * math.radians(spread) / math.sqrt(3.0)
    a = np.linalg.norm(w, axis=1)
    k = w / np.where(a > 0, a, 1.0)[:, None]
    K = np.zeros((n, 3, 3))
    K[:, 0, 1], K[:, 0, 2], K[:, 1, 2] = -k[:, 2], k[:, 1], -k[:, 0]
    K -= K.transpose(0, 2, 1)
    R = np.eye(3) + np.sin(a)[:, None, None] * K + (1 - np.cos(a))[:, None, None] * (K @ K)
    S = np.array([np.diag(d) for d in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))], float)
    return np.asarray(R @ g0 @ S[np.arange(n) % 4])


def _tension(angle: float, q: float) -> np.ndarray:
    """Strain of a tension test at ``angle`` degrees from x in the sheet plane, width strain −q, thickness −(1 − q)."""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    R = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return np.asarray(R @ np.diag([1.0, -q, -(1.0 - q)]) @ R.T)


def polycrystal_yield(family: str, orientations: Any, angle: float = 0.0) -> tuple[float, float]:
    """(σ_y/τ, q): tensile yield stress of a sheet at ``angle`` degrees from the rolling direction and the width share q
    of the strain, by the least average work over q (the lateral stresses vanish there)."""
    from scipy.optimize import minimize_scalar
    g = np.asarray(orientations, float).reshape(-1, 3, 3)

    def work(q: float) -> float:
        D = _tension(angle, q)
        return float(taylor_factor(family, g, D).mean() * _equivalent(D))
    r = minimize_scalar(work, bounds=(-0.2, 1.2), method="bounded", options={"xatol": 1e-7})
    return float(r.fun), float(r.x)


def r_value(family: str, orientations: Any, angle: float = 0.0) -> float:
    """Lankford coefficient (width over thickness strain) at ``angle`` degrees from the rolling direction."""
    q = polycrystal_yield(family, orientations, angle)[1]
    return q / (1.0 - q) if q < 1.0 else math.inf


@cite("hill_1948", note="coefficients from three r-values; from memory, checked by going back")
def hill48_coefficients(r0: float, r45: float, r90: float) -> dict[str, float]:
    """F, G, H, N of Hill's 1948 criterion from the r-values, scaled so that the yield stress along the rolling
    direction is one (G + H = 1); L = M = N of the isotropic criterion (3/2), which a sheet test does not give."""
    if min(r0, r45, r90) <= 0:
        raise ValueError("r-values must be positive")
    G = 1.0 / (1.0 + r0)
    H, F = r0 * G, r0 / (r90 * (1.0 + r0))
    return {"F": F, "G": G, "H": H, "L": 1.5, "M": 1.5, "N": (F + G) * (0.5 + r45)}
