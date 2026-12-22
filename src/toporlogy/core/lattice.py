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
the solid. Densities at which a lattice falls apart (E/E_s < ρ²/4) are left out. :class:`LatticeLaw` is a fit of the
isotropic (Hill) average, ln(E/E_s) = a L + b L² + c L³ with L = ln ρ.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["LATTICES", "lattice_field", "lattice_level", "lattice_cell", "LatticeLaw", "LATTICE_TABLE", "cubic_moduli",
           "SURFACE_AREA", "wall_thickness"]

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


SURFACE_AREA = {"gyroid": 3.0915, "diamond": 3.8378, "primitive": 2.3451, "iwp": 3.4646}
"""Area of the minimal surface in one cell over a² (from memory, compared with the triangulated level set)."""


def wall_thickness(name: str, density: float) -> float:
    """Mean thickness of the walls (sheets) or a lower estimate of the strut width, over the cell edge."""
    kind, _, form = name.rpartition("_")
    if form == "sheet":
        return density / SURFACE_AREA[kind]
    return 0.5 * math.sqrt(density) if name in LATTICES else math.nan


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
LATTICE_TABLE: dict[str, dict[float, tuple[float, float, float]]] = {
    "gyroid_sheet": {
        0.1: (0.047944258, 0.023094174, 0.013276758), 0.15: (0.073894993, 0.035130314, 0.021264354),
        0.2: (0.10144083, 0.047115932, 0.030204733), 0.3: (0.16310078, 0.071947362, 0.051737431),
        0.4: (0.23634198, 0.09922225, 0.078437932), 0.5: (0.32650183, 0.13078325, 0.11115183),
        0.65: (0.50395929, 0.19410808, 0.1713165), 0.8: (0.76497269, 0.29570762, 0.24777707),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "diamond_sheet": {
        0.1: (0.053328481, 0.020562093, 0.011181155), 0.15: (0.081707323, 0.031154261, 0.018077875),
        0.2: (0.11217117, 0.04209169, 0.026188191), 0.3: (0.17629127, 0.065615485, 0.047075093),
        0.4: (0.25271847, 0.092781244, 0.074764666), 0.5: (0.34483903, 0.1253612, 0.1086354),
        0.65: (0.52728159, 0.19378825, 0.17235435), 0.8: (0.80895163, 0.31187247, 0.25538503),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "primitive_sheet": {
        0.1: (0.039020485, 0.026921226, 0.01858956), 0.15: (0.061158787, 0.040614009, 0.029017249),
        0.2: (0.086333286, 0.054152097, 0.040165976), 0.3: (0.14709242, 0.081563616, 0.065244375),
        0.4: (0.22699293, 0.11137723, 0.094536407), 0.5: (0.3344514, 0.14845734, 0.12942746),
        0.65: (0.5666059, 0.22934858, 0.19345422), 0.8: (0.83689666, 0.33476105, 0.26437436),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "iwp_sheet": {
        0.1: (0.035706163, 0.011194554, 0.011418821), 0.15: (0.059967447, 0.018635908, 0.018140665),
        0.2: (0.089041036, 0.027299547, 0.025422543), 0.3: (0.15992882, 0.047584305, 0.042861706),
        0.4: (0.24561512, 0.071536256, 0.065051732), 0.5: (0.34835527, 0.10244213, 0.093778485),
        0.65: (0.54399669, 0.17052289, 0.15211374), 0.8: (0.81162242, 0.2878896, 0.23574419),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "gyroid_network": {
        0.1: (0.019228342, 0.014427998, 0.0054871212), 0.15: (0.034481832, 0.022895944, 0.012130289),
        0.2: (0.053417979, 0.031835206, 0.020802618), 0.3: (0.10434226, 0.051486641, 0.043338413),
        0.4: (0.17456963, 0.074573122, 0.071253521), 0.5: (0.26659298, 0.10379709, 0.10429622),
        0.65: (0.45856816, 0.16835846, 0.16499943), 0.8: (0.73832718, 0.27825994, 0.24299449),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "diamond_network": {
        0.1: (0.011662798, 0.0069921935, 0.0053638273), 0.15: (0.030345934, 0.017597135, 0.014843039),
        0.2: (0.050309604, 0.027432334, 0.025673207), 0.3: (0.10051301, 0.050016093, 0.052085941),
        0.4: (0.16588929, 0.077319325, 0.083081796), 0.5: (0.2516898, 0.11128646, 0.11822286),
        0.65: (0.43728856, 0.18175129, 0.1793931), 0.8: (0.7305564, 0.2936483, 0.25378565),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "primitive_network": {
        0.3: (0.12385557, 0.012148993, 0.020245936), 0.4: (0.22142258, 0.034812337, 0.044036332),
        0.5: (0.32835176, 0.068162704, 0.075610507), 0.65: (0.53188137, 0.14916342, 0.14244426),
        0.8: (0.84737584, 0.30646773, 0.2444492), 1: (1.3461538, 0.57692308, 0.38461538),
    },
    "iwp_network": {
        0.15: (0.051967768, 0.0029551892, 0.0015084284), 0.2: (0.083998699, 0.0069949596, 0.004223363),
        0.3: (0.1506754, 0.018846607, 0.014096636), 0.4: (0.2262412, 0.0368882, 0.031880911),
        0.5: (0.3154289, 0.064208388, 0.060204562), 0.65: (0.49395376, 0.1324953, 0.12640389),
        0.8: (0.75666594, 0.25550782, 0.22149083), 1: (1.3461538, 0.57692308, 0.38461538),
    },
    "simple_cubic": {
        0.1: (0.041694569, 0.0025229109, 0.0010613236), 0.15: (0.066477465, 0.005194444, 0.0027959205),
        0.2: (0.093448812, 0.0088068601, 0.0055999492), 0.3: (0.15570482, 0.019640971, 0.015605598),
        0.4: (0.23077014, 0.036554883, 0.033244625), 0.5: (0.32225375, 0.062307024, 0.060467171),
        0.65: (0.50671183, 0.13020367, 0.12467203), 0.8: (0.77944608, 0.26070351, 0.22186471),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "bcc": {
        0.1: (0.016478815, 0.01507018, 0.013838078), 0.15: (0.027852948, 0.024143025, 0.02201027),
        0.2: (0.041754157, 0.034089404, 0.031040648), 0.3: (0.079232358, 0.056280697, 0.05177721),
        0.4: (0.13470427, 0.08136002, 0.076445671), 0.5: (0.21373931, 0.1094946, 0.10555544),
        0.65: (0.4000218, 0.16448331, 0.16047287), 0.8: (0.70134422, 0.26352103, 0.23541726),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "octet": {
        0.1: (0.023948768, 0.011900067, 0.011124906), 0.15: (0.039760253, 0.019601017, 0.018352324),
        0.2: (0.057826752, 0.027840355, 0.026088358), 0.3: (0.10447118, 0.04775351, 0.045747157),
        0.4: (0.16594444, 0.072292885, 0.071099969), 0.5: (0.24961835, 0.10305714, 0.10319958),
        0.65: (0.43662649, 0.17036069, 0.16745424), 0.8: (0.7576893, 0.29815039, 0.2542938),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
}


@dataclass(frozen=True)
class LatticeLaw:
    """E/E_s of a lattice over its relative density (module notes), fitted to :data:`LATTICE_TABLE`; ``error``: the
    largest relative error of the fit at the table densities, ``zener``: (smallest, largest) Zener ratio there,
    ``smallest``: the lowest density of the table, below which the law is an extrapolation."""

    name: str
    a: float
    b: float
    c: float
    error: float
    zener: tuple[float, float]
    smallest: float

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
                   (float(m["A"].min()), float(m["A"].max())), float(r[0]))

    def __call__(self, density: Any) -> Any:
        """E/E_s; NumPy arrays or torch tensors with values in (0, 1]."""
        L = density.log() if hasattr(density, "log") else np.log(np.asarray(density, float))
        p = L * (self.a + L * (self.b + L * self.c))
        return p.exp() if hasattr(p, "exp") else np.exp(p)
