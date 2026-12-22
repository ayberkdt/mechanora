"""Homogenised stiffness of the lattices of :mod:`toporlogy.core.lattice`."""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from toporlogy.core.lattice import LATTICES, cubic_moduli, lattice_cell
from toporlogy.fem.homogenization_fft import homogenize_fft

__all__ = ["lattice_stiffness", "lattice_table"]


def lattice_stiffness(name: str, density: float, n: int = 48, nu: float = 0.3, void: float = 1e-6,
                      subsamples: int = 2, full: bool = False) -> np.ndarray:
    """(C₁₁, C₁₂, C₄₄) over the modulus of the solid, or with ``full`` the 6 × 6 matrix. Voxels cut by the surface get
    the modulus of their solid fraction; the void keeps ``void`` times the modulus."""
    f = lattice_cell(name, density, n, subsamples)
    r = homogenize_fft(void + (1.0 - void) * f, nu, cases=None if full else (0, 1, 3))
    return r.C if full else np.array([r.C[0, 0], r.C[0, 1], r.C[3, 3]])


def lattice_table(names: Sequence[str] = LATTICES, densities: Sequence[float] = (0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.65,
                                                                                 0.8, 1.0), n: int = 48
                  ) -> dict[str, dict[float, tuple[float, float, float]]]:
    """The numbers of :data:`toporlogy.core.lattice.LATTICE_TABLE`."""
    out: dict[str, dict[float, tuple[float, float, float]]] = {}
    for name in names:
        out[name] = {}
        for r in densities:
            c = lattice_stiffness(name, r, n)
            if float(cubic_moduli(*c)["E"]) >= 0.25 * r * r:                  # else the lattice falls apart
                out[name][float(r)] = (float(c[0]), float(c[1]), float(c[2]))
    return out
