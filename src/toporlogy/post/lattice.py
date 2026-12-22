"""Graded lattice infill from an optimised density field: the design of the interpolation ``lattice`` as a printable
part.

At every point the lattice level is set for the local relative density, so walls and struts grow where the optimiser
asked for more material and close to a solid where it asked for (nearly) full density::

    solid = { f(x/a) <= t(ρ(x)) } ∩ { ρ(x) >= void_below } ∩ part        ( ∪ skin of a given thickness )

Only the scale separation is assumed, as in every homogenised design: the density must change little over one cell. The
stiffness of the exported part is that of the design only as far as that holds; :func:`graded_lattice` reports the
density it reached per cell-sized block against the density it was asked for.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import ndimage

from toporlogy.core.lattice import lattice_field, lattice_level, wall_thickness

__all__ = ["GradedLattice", "graded_lattice"]


@dataclass
class GradedLattice:
    """Surface (``V``, ``F``) and a report: ``fraction`` (solid volume over the volume of the part), ``design`` (mean of
    the design density as it was used), ``block_error`` (largest and mean difference per block of one cell),
    ``removed`` (share of the solid in loose pieces that was dropped), ``h`` (sampling distance), ``wall_samples``
    (sampling points across the thinnest walls: below about 1.5 they tear)."""

    V: np.ndarray
    F: np.ndarray
    fraction: float
    design: float
    block_error: tuple[float, float]
    removed: float
    h: float
    wall_samples: float


def _block_mean(a: np.ndarray, m: int) -> np.ndarray:
    n = [s // m for s in a.shape]
    b = a[: n[0] * m, : n[1] * m, : n[2] * m]
    return np.asarray(b.reshape(n[0], m, n[1], m, n[2], m).mean(axis=(1, 3, 5)))


def graded_lattice(domain: Any, density: np.ndarray, lattice: str, cell_size: float, rho_min: float = 0.1,
                   solid_above: float = 0.9, void_below: float | None = None, skin: float = 0.0,
                   points_per_cell: int | None = None) -> GradedLattice:
    """Surface of the graded lattice (module notes). ``cell_size`` and ``skin`` in the length unit of the domain;
    ``void_below``: design densities under it are empty (None = half of ``rho_min``), between it and ``rho_min`` the
    lattice has ``rho_min``. ``points_per_cell``: None = two points across the thinnest wall, at least 16, at most
    64."""
    from toporlogy.post.mesh import extract
    from toporlogy.post.sdf import grid_for_domain, redistance, upsample
    if domain.dim != 3:
        raise ValueError("a lattice needs a 3-D domain")
    cut = 0.5 * rho_min if void_below is None else float(void_below)
    if points_per_cell is None:
        points_per_cell = int(np.clip(math.ceil(2.0 / wall_thickness(lattice, rho_min)), 16, 64))
    if not (0 < rho_min < solid_above <= 1 and 0 <= cut <= rho_min and cell_size > 0 and skin >= 0
            and points_per_cell >= 8):
        raise ValueError("0 < rho_min < solid_above <= 1, 0 <= void_below <= rho_min, cell_size > 0, skin >= 0 and "
                         "points_per_cell >= 8 are required")
    up = max(1, math.ceil(domain.h * points_per_cell / cell_size - 1e-9))
    grid = grid_for_domain(domain, up)
    rho = np.clip(upsample(domain, density, grid), 0.0, 1.0).reshape(grid.shape)
    c = ((grid.points() - np.asarray(domain.origin, float)) / domain.h - 0.5).T
    part = ndimage.map_coordinates(np.pad(domain.active.astype(float), 2), c + 2, order=1,
                                   mode="constant").reshape(grid.shape)
    want = np.where(rho >= solid_above, 1.0, np.maximum(rho, rho_min))
    x, y, z = ((a - o) / cell_size for a, o in zip(grid.axes(), np.asarray(domain.origin, float), strict=True))
    r = np.linspace(0.0, 1.0, 513)
    level = np.interp(want, r, lattice_level(lattice, r))
    inner = (lattice_field(lattice, x[:, None, None], y[None, :, None], z[None, None, :]) - level) * (
        1.0 if lattice in ("simple_cubic", "bcc", "octet") else 1.0 / (2 * math.pi)) * cell_size
    outer = np.maximum(0.5 - part, cut - rho) * domain.h
    if skin > 0:
        outer = redistance(outer, grid.h)
        inner = np.minimum(inner, -(outer + skin))
    phi = np.maximum(outer, inner)
    lab, n = ndimage.label(phi <= 0)
    removed = 0.0
    if n > 1:
        size = np.bincount(lab.ravel())[1:]
        keep = 1 + int(np.argmax(size))
        removed = float(1 - size[keep - 1] / size.sum())
        phi = np.where((phi <= 0) & (lab != keep), 0.5 * grid.h, phi)
    if n == 0:
        raise ValueError("the design is empty: every density lies below void_below")
    V, F = extract(phi, grid)
    inside = part > 0.5
    solid = np.clip(0.5 - phi / grid.h, 0.0, 1.0)
    target = np.where(rho < cut, 0.0, want) * inside
    m = max(1, round(cell_size / grid.h))
    pad = 2
    trim = tuple(slice(pad, s - pad) for s in grid.shape)
    full = _block_mean(inside[trim].astype(float), m) > 0.999
    err = np.abs(_block_mean(solid[trim], m) - _block_mean(target[trim], m))[full]
    total = float(inside.sum())
    return GradedLattice(V, F, float(solid[inside].sum() / total), float(target[inside].sum() / total),
                         (float(err.max(initial=0.0)), float(err.mean()) if err.size else 0.0), removed, grid.h,
                         wall_thickness(lattice, rho_min) * cell_size / grid.h)
