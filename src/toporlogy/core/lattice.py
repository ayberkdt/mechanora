"""Periodic lattices for lightweight infill: triply periodic minimal surfaces (sheet and network) and strut lattices.

Every lattice is one periodic scalar field f on the unit cell; the solid is {f <= t}, and the level t is found from the
relative density ρ (the ρ-quantile of f over the cell), so all lattices take "relative density" as their only parameter.

    gyroid      G = sin X cos Y + sin Y cos Z + sin Z cos X                                 (X = 2πx/a, …)
    diamond     D = sin X sin Y sin Z + sin X cos Y cos Z + cos X sin Y cos Z + cos X cos Y sin Z
    primitive   P = cos X + cos Y + cos Z
    iwp         W = 2 (cos X cos Y + cos Y cos Z + cos Z cos X) − (cos 2X + cos 2Y + cos 2Z)
    *_sheet: f = |·| (a wall that separates two labyrinths);   *_network: f = · (one labyrinth filled)
    simple_cubic, bcc, octet: f = distance to the struts

The trigonometric forms are the usual level-set approximations of the minimal surfaces (Schoen 1970), not the surfaces
of zero mean curvature themselves.

:data:`LATTICE_TABLE` holds the homogenised stiffness of every lattice for Poisson's ratio 0.3, computed in this
repository (:func:`toporlogy.fem.lattice.lattice_table`, 48³ voxels): cubic constants C₁₁, C₁₂, C₄₄ over the modulus of
the solid. Densities at which a lattice falls apart (E/E_s < ρ²/10) are left out. :class:`LatticeLaw` is a fit of the
isotropic (Hill) average, ln(E/E_s) = a L + b L² + c L³ with L = ln ρ.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["LATTICES", "lattice_field", "lattice_level", "lattice_cell", "LatticeLaw", "LATTICE_TABLE", "cubic_moduli"]

_TPMS = ("gyroid", "diamond", "primitive", "iwp")
_STRUTS = ("simple_cubic", "bcc", "octet")
LATTICES = (*(f"{n}_sheet" for n in _TPMS), *(f"{n}_network" for n in _TPMS), *_STRUTS)


@cite("schoen_1970", note="gyroid, I-WP; level-set approximations from memory")
def _surface(name: str, X: np.ndarray, Y: np.ndarray, Z: np.ndarray) -> np.ndarray:
    s, c = np.sin, np.cos
    if name == "gyroid":
        return np.asarray(s(X) * c(Y) + s(Y) * c(Z) + s(Z) * c(X))
    if name == "diamond":
        return np.asarray(s(X) * s(Y) * s(Z) + s(X) * c(Y) * c(Z) + c(X) * s(Y) * c(Z) + c(X) * c(Y) * s(Z))
    if name == "primitive":
        return np.asarray(c(X) + c(Y) + c(Z))
    return np.asarray(2 * (c(X) * c(Y) + c(Y) * c(Z) + c(Z) * c(X)) - (c(2 * X) + c(2 * Y) + c(2 * Z)))


def _struts(name: str) -> np.ndarray:
    """Segments (n, 2, 3) of the struts that touch the unit cell, periodic images included."""
    if name == "simple_cubic":
        base: list[Any] = [((0, 0, 0), e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    elif name == "bcc":
        base = [((0.5, 0.5, 0.5), c) for c in itertools.product((0, 1), repeat=3)]
    else:                                                   # octet: every nearest-neighbour bond of the fcc lattice
        sites = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
        bonds = [b for b in itertools.product((-0.5, 0, 0.5), repeat=3) if sorted(map(abs, b)) == [0, 0.5, 0.5]
                 and b > (0, 0, 0)]
        base = [(p, tuple(a + d for a, d in zip(p, b, strict=True))) for p in sites for b in bonds]
    seg = np.array(base, float)
    out = np.concatenate([seg + np.array(k, float) for k in itertools.product((-1, 0, 1), repeat=3)])
    lo, hi = out.min(axis=1), out.max(axis=1)
    return np.asarray(out[np.all((lo <= 1.3) & (hi >= -0.3), axis=1)])


def lattice_field(name: str, x: Any, y: Any, z: Any) -> np.ndarray:
    """f at the points (x, y, z), in units of the cell edge; periodic with period 1."""
    if name not in LATTICES:
        raise ValueError(f"lattice {name!r}: one of {', '.join(LATTICES)}")
    p = np.broadcast_arrays(*(np.asarray(v, float) for v in (x, y, z)))
    if name in _STRUTS:
        q = np.stack([v - np.floor(v) for v in p], axis=-1).reshape(-1, 3)
        best = np.full(len(q), np.inf)
        for a, b in _struts(name):
            u = b - a
            t = np.clip((q - a) @ u / float(u @ u), 0.0, 1.0)
            best = np.minimum(best, ((q - a - t[:, None] * u) ** 2).sum(axis=1))
        return np.sqrt(best).reshape(p[0].shape)
    kind, _, form = name.rpartition("_")
    g = _surface(kind, *(2 * math.pi * v for v in p))
    return np.abs(g) if form == "sheet" else g


def _samples(name: str, m: int) -> np.ndarray:
    t = (np.arange(m) + 0.5) / m
    return lattice_field(name, t[:, None, None], t[None, :, None], t[None, None, :])


def lattice_level(name: str, density: Any, samples: int = 96) -> np.ndarray:
    """Level t of f for relative densities in [0, 1]; from ``samples``³ points of the cell."""
    r = np.asarray(density, float)
    if np.any(r < 0) or np.any(r > 1):
        raise ValueError("relative density must lie in [0, 1]")
    f = np.sort(_samples(name, samples), axis=None)
    q = (np.arange(f.size) + 0.5) / f.size
    t = np.interp(r, q, f)
    span = f[-1] - f[0]
    return np.asarray(np.where(r >= 1, f[-1] + 0.01 * span, np.where(r <= 0, f[0] - 0.01 * span, t)))


def lattice_cell(name: str, density: float, n: int = 32, subsamples: int = 2) -> np.ndarray:
    """Solid fraction of the n³ voxels of one cell (``subsamples``³ points per voxel); its mean is ``density``."""
    if n < 4 or subsamples < 1:
        raise ValueError("n >= 4 and subsamples >= 1 are required")
    f, m = _samples(name, n * subsamples), n * subsamples
    k = int(round(float(density) * f.size))
    solid = np.zeros(f.size)
    if k:
        solid[np.argpartition(f.ravel(), k - 1)[:k]] = 1.0
    s = solid.reshape(n, subsamples, n, subsamples, n, subsamples) if m else solid
    return np.asarray(s.mean(axis=(1, 3, 5)))


def cubic_moduli(C11: Any, C12: Any, C44: Any) -> dict[str, np.ndarray]:
    """Of a cubic material: ``K``, Zener ratio ``A``, modulus along the cube axes ``E100``, and the isotropic (Hill)
    averages ``G``, ``E``, ``nu``."""
    a, b, c = (np.asarray(v, float) for v in (C11, C12, C44))
    K, s = (a + 2 * b) / 3, a - b
    G = 0.5 * ((s + 3 * c) / 5 + 5 * c * s / (4 * c + 3 * s))
    return {"K": K, "A": 2 * c / s, "E100": s * (a + 2 * b) / (a + b), "G": G, "E": 9 * K * G / (3 * K + G),
            "nu": (3 * K - 2 * G) / (6 * K + 2 * G)}


# relative density -> (C11, C12, C44) / E_s for nu = 0.3; fem.lattice.lattice_table(n=48, subsamples=2)
LATTICE_TABLE: dict[str, dict[float, tuple[float, float, float]]] = {}
# @TABLE


@dataclass(frozen=True)
class LatticeLaw:
    """E/E_s of a lattice over its relative density (module notes), fitted to :data:`LATTICE_TABLE`; ``error``: the
    largest relative error of the fit at the table densities, ``zener``: (smallest, largest) Zener ratio there."""

    name: str
    a: float
    b: float
    c: float
    error: float
    zener: tuple[float, float]

    @classmethod
    @cite("gibson_ashby_1997", note="power law of the relative density, extended by two terms of the logarithm")
    def fit(cls, name: str) -> LatticeLaw:
        if name not in LATTICE_TABLE:
            raise ValueError(f"lattice {name!r}: one of {', '.join(LATTICES)}")
        rows = LATTICE_TABLE[name]
        r = np.array(sorted(rows))
        m = cubic_moduli(*np.array([rows[v] for v in r]).T)
        L, y = np.log(r), np.log(m["E"])
        w = np.linalg.lstsq(np.stack([L, L ** 2, L ** 3], 1), y, rcond=None)[0]
        e = np.exp(np.stack([L, L ** 2, L ** 3], 1) @ w) / m["E"] - 1
        return cls(name, float(w[0]), float(w[1]), float(w[2]), float(np.abs(e).max()),
                   (float(m["A"].min()), float(m["A"].max())))

    def __call__(self, density: Any) -> Any:
        """E/E_s; NumPy arrays or torch tensors with values in (0, 1]."""
        L = density.log() if hasattr(density, "log") else np.log(np.asarray(density, float))
        p = L * (self.a + L * (self.b + L * self.c))
        return p.exp() if hasattr(p, "exp") else np.exp(p)
