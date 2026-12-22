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
    """Solid fraction of the n³ voxels of one cell (``subsamples``³ points per voxel); its mean is ``density``.

    Symmetry gives many points the same f. Those on the surface level share what is left of the volume equally, so the
    cell keeps the symmetry of the lattice and does not depend on how a sort orders equal numbers."""
    if n < 4 or subsamples < 1 or not 0 <= density <= 1:
        raise ValueError("n >= 4, subsamples >= 1 and 0 <= density <= 1 are required")
    f = np.round(_samples(name, n * subsamples).ravel(), 9)
    k = float(density) * f.size                                             # volume to fill, in points
    last = max(math.ceil(k) - 1, 0)
    level = np.partition(f, last)[last]
    below, on = f < level, f == level
    solid = below + on * min((k - below.sum()) / on.sum(), 1.0)
    return np.asarray(solid.reshape(n, subsamples, n, subsamples, n, subsamples).mean(axis=(1, 3, 5)))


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
        0.1: (0.047946866, 0.023095185, 0.013277412), 0.15: (0.073895451, 0.035130648, 0.02126452),
        0.2: (0.10144281, 0.047117001, 0.030205555), 0.3: (0.16310171, 0.071948026, 0.051737567),
        0.4: (0.23634317, 0.099222538, 0.078438611), 0.5: (0.32650329, 0.13078407, 0.11115311),
        0.65: (0.50395501, 0.19410875, 0.17131471), 0.8: (0.76500009, 0.29571644, 0.24778725),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "diamond_sheet": {
        0.1: (0.05333405, 0.020567004, 0.011181622), 0.15: (0.08170894, 0.031154572, 0.01807808),
        0.2: (0.11217295, 0.042092416, 0.026188272), 0.3: (0.17629475, 0.065620559, 0.047074372),
        0.4: (0.25271979, 0.092783236, 0.074765142), 0.5: (0.34489033, 0.12537753, 0.10864796),
        0.65: (0.5273047, 0.19380339, 0.17235984), 0.8: (0.80896448, 0.31187728, 0.25538695),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "primitive_sheet": {
        0.1: (0.039020694, 0.02692138, 0.018589601), 0.15: (0.061159976, 0.040614534, 0.029017303),
        0.2: (0.086337354, 0.054153234, 0.040169538), 0.3: (0.14709975, 0.081564319, 0.065247881),
        0.4: (0.22699232, 0.11137854, 0.094536559), 0.5: (0.33445393, 0.1484593, 0.12942807),
        0.65: (0.56661264, 0.2293531, 0.19345969), 0.8: (0.83690286, 0.33476309, 0.26437525),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "iwp_sheet": {
        0.1: (0.035708362, 0.011194736, 0.01141906), 0.15: (0.05997507, 0.018638284, 0.018142384),
        0.2: (0.089046017, 0.027302619, 0.025423628), 0.3: (0.15993222, 0.047584684, 0.042862169),
        0.4: (0.24562943, 0.071553365, 0.065057874), 0.5: (0.34835527, 0.10244213, 0.093778485),
        0.65: (0.54399706, 0.17052347, 0.15211405), 0.8: (0.81162486, 0.28788998, 0.23574525),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "gyroid_network": {
        0.1: (0.019228197, 0.014427854, 0.0054871639), 0.15: (0.034482074, 0.022896148, 0.012130581),
        0.2: (0.053418187, 0.031835279, 0.020802719), 0.3: (0.10434444, 0.051487183, 0.043338454),
        0.4: (0.17457239, 0.074573539, 0.071253837), 0.5: (0.26659298, 0.10379709, 0.10429622),
        0.65: (0.45856927, 0.1683592, 0.16500005), 0.8: (0.73832721, 0.27825997, 0.2429945),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "diamond_network": {
        0.1: (0.011664496, 0.0069927463, 0.0053641615), 0.15: (0.03034578, 0.017597472, 0.014843835),
        0.2: (0.050311958, 0.02743136, 0.025677887), 0.3: (0.10052978, 0.050029085, 0.052091164),
        0.4: (0.16589218, 0.077322254, 0.083081543), 0.5: (0.2516898, 0.11128646, 0.11822286),
        0.65: (0.43729469, 0.18175848, 0.17939438), 0.8: (0.73055949, 0.29364686, 0.25378769),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "primitive_network": {
        0.3: (0.12385416, 0.01214895, 0.020246159), 0.4: (0.22140702, 0.034807549, 0.044036322),
        0.5: (0.32838221, 0.068178101, 0.075616225), 0.65: (0.53190219, 0.14917237, 0.14244756),
        0.8: (0.84736949, 0.30646931, 0.24445117), 1: (1.3461538, 0.57692308, 0.38461538),
    },
    "iwp_network": {
        0.15: (0.051970554, 0.0029552599, 0.0015084771), 0.2: (0.083999076, 0.0069950385, 0.0042233637),
        0.3: (0.15067566, 0.01884683, 0.0140968), 0.4: (0.22624169, 0.036888325, 0.031881436),
        0.5: (0.3154289, 0.064208388, 0.060204562), 0.65: (0.49397548, 0.13250115, 0.12640661),
        0.8: (0.75666785, 0.25550746, 0.22149173), 1: (1.3461538, 0.57692308, 0.38461538),
    },
    "simple_cubic": {
        0.1: (0.041715489, 0.0025225357, 0.0010716012), 0.15: (0.066516002, 0.0051970714, 0.0028062735),
        0.2: (0.093530923, 0.0088332871, 0.0055983736), 0.3: (0.15573327, 0.019647621, 0.015607923),
        0.4: (0.23070782, 0.036537095, 0.033226874), 0.5: (0.32224206, 0.062307334, 0.060469381),
        0.65: (0.50660219, 0.13017841, 0.12469208), 0.8: (0.7797238, 0.26088479, 0.22198391),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "bcc": {
        0.1: (0.016481257, 0.015071086, 0.0138372), 0.15: (0.027877934, 0.024162383, 0.022030648),
        0.2: (0.041745784, 0.034088765, 0.031038985), 0.3: (0.079257049, 0.056284084, 0.051777457),
        0.4: (0.13455059, 0.08134785, 0.076471543), 0.5: (0.2135693, 0.10951281, 0.10554135),
        0.65: (0.39991034, 0.16446968, 0.16047163), 0.8: (0.70160665, 0.26359502, 0.23544874),
        1: (1.3461538, 0.57692308, 0.38461538),
    },
    "octet": {
        0.1: (0.024073522, 0.011990055, 0.011177213), 0.15: (0.039898091, 0.019662576, 0.018389252),
        0.2: (0.057960778, 0.027952198, 0.02620759), 0.3: (0.10449057, 0.047759995, 0.045752741),
        0.4: (0.16597463, 0.072329821, 0.071131344), 0.5: (0.25036194, 0.10324179, 0.10339017),
        0.65: (0.43679358, 0.17039879, 0.16748392), 0.8: (0.75824195, 0.29846201, 0.25436778),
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
