"""Laminates whose fibres run along curves: the angle as a field over a flat panel, and what a laying machine can do.

**Field.** θ(x, y) is bilinear between the values p_i at the nodes of a coarse grid over the rectangle of the panel. A
layer takes +θ or −θ of one of the fields, a constant angle, or a field plus a constant. Every element has its own
section, computed for all of them at once. :class:`SteeredModel` fits into
:func:`~toporlogy.optimization.laminate_design.laminate_study` like a
:class:`~toporlogy.optimization.laminate_design.LaminateModel`; mass, frequency, buckling and displacement responses
work with it, those that go ply by ply do not and say so.

**What a tow can follow.** Along the fibre direction t = (cos θ, sin θ) the angle changes by

    κ = t·∇θ = cos θ θ,x + sin θ θ,y ,

the curvature of the path; a tow laid on its flat side wrinkles when κ > 1/R_min. For a layer with −θ the curvature is
that of its own path, cos θ θ,x − sin θ θ,y in size, so both signs count. Across the fibres

    κ⊥ = −sin θ θ,x + cos θ θ,y

is the rate at which neighbouring paths come together or move apart: over the width w of a course the gap or overlap
grows by κ⊥ w per length. :class:`TurningIndex` is R_min |κ| at points of every cell of the grid, its corners included,
where a bilinear field has its steepest places; :meth:`SteeredModel.divergence` reports κ⊥. Overlaps change the
thickness, which this model leaves out: a large κ⊥ means that its laminate is not the one that will be laid.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import torch

from toporlogy.core.laminate import Laminate, Ply, ply_reduced_stiffness, transformed_reduced_stiffness
from toporlogy.core.laminate_section import (LaminateSection, ply_transverse_shear, rotated_shear, section_inertia,
                                             section_matrix)
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh
from toporlogy.optimization.design_space import DesignSpace, DesignVariable
from toporlogy.optimization.laminate_design import LaminateState, PlyMaterial
from toporlogy.optimization.local import LocalField
from toporlogy.optimization.responses import EvalContext

__all__ = ["AngleGrid", "SteeredLayer", "SteeredModel", "TurningIndex", "trace_path"]


@dataclass(frozen=True)
class AngleGrid:
    """A bilinear angle field on nx × ny cells over the rectangle ``low`` … ``high``; its values belong to the
    (nx + 1)(ny + 1) nodes, x running fastest."""

    low: tuple[float, float]
    high: tuple[float, float]
    nx: int
    ny: int

    def __post_init__(self) -> None:
        if self.nx < 1 or self.ny < 1 or not (self.high[0] > self.low[0] and self.high[1] > self.low[1]):
            raise ValueError("a grid needs a rectangle and at least one cell in each direction")

    @property
    def size(self) -> int:
        return (self.nx + 1) * (self.ny + 1)

    def basis(self, points: Any, cell: Any = None) -> tuple[np.ndarray, np.ndarray]:
        """(n, size) values and (n, 2, size) derivatives of the shape functions at ``points`` (n, 2); ``cell``: number
        of the cell (n,) whose side of an edge is meant."""
        x = np.asarray(points, float).reshape(-1, 2)
        h = [(self.high[i] - self.low[i]) / k for i, k in enumerate((self.nx, self.ny))]
        r = np.stack([(x[:, i] - self.low[i]) / h[i] for i in (0, 1)], 1)
        if cell is None:
            last = (self.nx - 1, self.ny - 1)
            c = np.stack([np.clip(np.floor(r[:, i]).astype(int), 0, k) for i, k in enumerate(last)], 1)
        else:
            c = np.stack([np.asarray(cell) % self.nx, np.asarray(cell) // self.nx], 1)
        s, n = r - c, np.arange(len(x))
        N, dN = np.zeros((len(x), self.size)), np.zeros((len(x), 2, self.size))
        for i in (0, 1):
            for j in (0, 1):
                k = (c[:, 1] + j) * (self.nx + 1) + c[:, 0] + i
                a, b = (s[:, 0] if i else 1 - s[:, 0]), (s[:, 1] if j else 1 - s[:, 1])
                N[n, k] = a * b
                dN[n, 0, k], dN[n, 1, k] = (1 if i else -1) / h[0] * b, (1 if j else -1) / h[1] * a
        return N, dN

    def samples(self, per_cell: int = 5) -> tuple[np.ndarray, np.ndarray]:
        """Points of every cell, its corners included, and the cells they belong to."""
        u = np.linspace(0.0, 1.0, per_cell)
        a, b = (v.ravel() for v in np.meshgrid(u, u, indexing="ij"))
        cells = np.arange(self.nx * self.ny)
        hx, hy = (self.high[0] - self.low[0]) / self.nx, (self.high[1] - self.low[1]) / self.ny
        x = self.low[0] + (cells[:, None] % self.nx + a) * hx
        y = self.low[1] + (cells[:, None] // self.nx + b) * hy
        return np.stack([x.ravel(), y.ravel()], 1), np.repeat(cells, a.size)


@dataclass(frozen=True)
class SteeredLayer:
    """Angle ``sign`` · θ + ``offset`` of the field with the name ``field``, or the constant ``offset`` for None."""

    material: PlyMaterial
    thickness: float
    field: str | None = None
    sign: float = 1.0
    offset: float = 0.0


class SteeredModel:
    """A flat shell with the ``layers`` from the bottom to the top and the angle ``grid`` for every field. The
    variables are the values at the nodes of the grid in degrees, field by field, within ``bounds``; angles are measured
    from x."""

    def __init__(self, mesh: ShellMesh, layers: Sequence[SteeredLayer], grid: AngleGrid, fixed: Any = (),
                 bounds: tuple[float, float] = (-90.0, 90.0), shear_model: str = "energy", **shell: Any) -> None:
        if np.ptp(mesh.nodes[:, 2]) > 1e-9 * np.ptp(mesh.nodes[:, :2]):
            raise ValueError("a steered model needs a flat mesh in the x-y plane")
        self.layers, self.grid, self.shear_model = tuple(layers), grid, shear_model
        self.fields = tuple(dict.fromkeys(x.field for x in self.layers if x.field is not None))
        if not self.fields:
            raise ValueError("no layer follows a field")
        self.space = DesignSpace(tuple(DesignVariable(f"{f}[{i}]", *bounds)
                                       for f in self.fields for i in range(grid.size)))
        self.lower, self.upper = (np.full(self.space.dim, v) for v in bounds)
        self._N, _ = grid.basis(mesh.nodes[mesh.facets].mean(axis=1)[:, :2])
        first = Laminate(tuple(Ply(x.material.stiffness, x.offset, x.thickness, x.material.alpha, x.material.rho)
                               for x in self.layers))
        self.shell = LaminatedShell(mesh, LaminateSection(first, shear_model), fixed, axis=(1.0, 0.0, 0.0), **shell)
        self.areas = self.shell.area
        self._Q = torch.from_numpy(np.stack([ply_reduced_stiffness(x.material.stiffness) for x in self.layers]))
        self._G = torch.from_numpy(np.stack([ply_transverse_shear(x.material.stiffness) for x in self.layers]))
        self._t = torch.tensor([x.thickness for x in self.layers], dtype=torch.float64)

    @property
    def names(self) -> tuple[str, ...]:
        return self.space.names

    @property
    def layups(self) -> Any:
        raise ValueError("the plies of a steered laminate differ from element to element: responses that go ply by ply "
                         "(PlyIndex, InterlaminarIndex, SandwichIndex) are not available for it")

    def _values(self, p: torch.Tensor, basis: np.ndarray) -> torch.Tensor:
        """Angles (n, layers) in degrees where the shape functions have the values ``basis`` (n, size)."""
        f = p.reshape(len(self.fields), self.grid.size)
        B, one = torch.from_numpy(basis), torch.ones(len(basis), dtype=p.dtype)
        return torch.stack([x.offset * one if x.field is None else
                            x.sign * (B @ f[self.fields.index(x.field)]) + x.offset for x in self.layers], 1)

    def angles(self, p: Any) -> np.ndarray:
        """Angles (elements, layers) in degrees at the centres of the elements."""
        return np.asarray(self._values(torch.as_tensor(np.asarray(p, float)), self._N))

    def state(self, p: torch.Tensor) -> LaminateState:
        ang = self._values(p, self._N)
        ne, n = ang.shape
        Q = self._Q.expand(ne, n, 3, 3).reshape(-1, 3, 3)
        Qb = transformed_reduced_stiffness(Q, ang.reshape(-1)).reshape(ne, n, 3, 3)
        Gb = rotated_shear(self._G.expand(ne, n, 2, 2).reshape(-1, 2, 2), ang.reshape(-1)).reshape(ne, n, 2, 2)
        t, I = self._t.expand(ne, n), None
        if all(x.material.rho is not None for x in self.layers):
            rho = torch.tensor([x.material.rho for x in self.layers], dtype=p.dtype)
            I = section_inertia(rho, self._t).expand(ne, 3)
        return LaminateState([], section_matrix(Qb, Gb, t, self.shear_model), None, I)

    def elements(self, per_element: torch.Tensor) -> torch.Tensor:
        """The sections already belong to the elements."""
        return per_element

    def _slopes(self, p: torch.Tensor, per_cell: int) -> tuple[torch.Tensor, torch.Tensor]:
        """Angles (n, steered layers) and gradients (n, steered layers, 2) in radians at the samples of the grid."""
        x, cell = self.grid.samples(per_cell)
        N, dN = self.grid.basis(x, cell)
        rad, f = np.pi / 180.0, p.reshape(len(self.fields), self.grid.size)
        on = [i for i, v in enumerate(self.layers) if v.field is not None]
        th = self._values(p, N)[:, on] * rad
        g = torch.stack([self.layers[i].sign * rad * torch.einsum("nak,k->na", torch.from_numpy(dN),
                                                                 f[self.fields.index(str(self.layers[i].field))])
                         for i in on], 1)
        return th, g

    def curvature(self, p: Any, per_cell: int = 5) -> Any:
        """κ (n, steered layers) of the paths at the samples of the grid [1/length]; Torch in, Torch out."""
        q = p if isinstance(p, torch.Tensor) else torch.as_tensor(np.asarray(p, float))
        th, g = self._slopes(q, per_cell)
        k = torch.cos(th) * g[..., 0] + torch.sin(th) * g[..., 1]
        return k if isinstance(p, torch.Tensor) else k.numpy()

    def divergence(self, p: Any, per_cell: int = 5) -> np.ndarray:
        """κ⊥ (n, steered layers) of the module notes [1/length]."""
        th, g = self._slopes(torch.as_tensor(np.asarray(p, float)), per_cell)
        return np.asarray(-torch.sin(th) * g[..., 0] + torch.cos(th) * g[..., 1])


class TurningIndex(LocalField):
    """R_min |κ| at the samples of the grid for every steered layer (module notes): ≤ 1 where a tow can follow."""

    name = "turning_index"

    def __init__(self, radius: float, per_cell: int = 5) -> None:
        if not radius > 0.0 or per_cell < 2:
            raise ValueError("radius > 0 and per_cell >= 2 are required")
        self.radius, self.per_cell = float(radius), int(per_cell)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        model = getattr(ctx.physics, "model", None)
        if not isinstance(model, SteeredModel):
            raise ValueError("TurningIndex needs a SteeredModel")
        k = model.curvature(ctx.E.reshape(-1), self.per_cell).reshape(-1) * self.radius
        return torch.sqrt(k * k + 1e-16)


def trace_path(model: SteeredModel, p: Any, start: tuple[float, float], layer: int = 0,
               step: float | None = None) -> np.ndarray:
    """Points (n, 2) of the fibre of ``layer`` through ``start`` until it leaves the panel, by the classical fourth
    order Runge-Kutta rule with steps of ``step`` (default 1/400 of the longer side)."""
    q, g = torch.as_tensor(np.asarray(p, float)), model.grid
    h = max(g.high[0] - g.low[0], g.high[1] - g.low[1]) / 400.0 if step is None else float(step)

    def t(x: np.ndarray) -> np.ndarray:
        a = float(model._values(q, g.basis(x[None])[0])[0, layer]) * np.pi / 180.0
        return np.array([np.cos(a), np.sin(a)])
    out = []
    for sign in (-1.0, 1.0):
        x, line = np.array(start, float), []
        for _ in range(4000):
            k1 = t(x)
            k2 = t(x + 0.5 * sign * h * k1)
            k3 = t(x + 0.5 * sign * h * k2)
            k4 = t(x + sign * h * k3)
            x = x + sign * h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
            if not all(g.low[i] <= x[i] <= g.high[i] for i in (0, 1)):
                break
            line.append(x)
        out.append(line)
    return np.array([*out[0][::-1], np.array(start, float), *out[1]])
