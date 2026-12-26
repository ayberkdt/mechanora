"""Steady heat conduction in a part, for temperatures and for the loads they put on a stress analysis.

``HeatModel(mesh, k)`` takes held temperatures, convection h (T∞ − T), given heat flows and sources, by the names of
the faces like :class:`~toporlogy.fem.mesh.model.ElasticModel`. The temperature T satisfies −∇·(k ∇T) = s. What the
solution knows: the temperature at the nodes, the heat that enters through every boundary (they add up to zero), the
smooth heat flux and an estimate of the error by the same recovery as for stresses. A face without a condition is
insulated. The conductivity does not depend on the temperature (:mod:`toporlogy.fem.mesh.nonlinear_heat` has that).
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import ModelError, OnMesh, Where
from toporlogy.fem.mesh.problem import Dirichlet, HeatProblem
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.recovery import ErrorEstimate, smooth_field

__all__ = ["HeatModel", "HeatSolution"]


class HeatModel(OnMesh):
    """``k``: conductivity, one number or a mapping from region to number. ``thickness``: of a plane part; ``around``:
    the plane mesh is half of the section of a body of revolution about x = 0."""

    def __init__(self, mesh: Mesh, k: float | Mapping[str, float], thickness: float = 1.0, around: bool = False
                 ) -> None:
        self.mesh, self.dim, self.thickness = mesh, mesh.dim, float(thickness)
        self.region = np.zeros(mesh.n_cells, np.int64)
        if isinstance(k, Mapping):
            missing = [r for r in mesh.regions if r not in k]
            if missing or not mesh.regions:
                raise ModelError(f"the regions {', '.join(missing) or '(none)'} have no conductivity")
            self.k = np.full(mesh.n_cells, np.nan)
            for i, name in enumerate(mesh.regions):
                on = mesh.region(name)
                self.k[on], self.region[on] = float(k[name]), i
            if np.isnan(self.k).any():
                raise ModelError(f"{int(np.isnan(self.k).sum())} cell(s) belong to no region")
        else:
            self.k = np.full(mesh.n_cells, float(k))
        if not (np.isfinite(self.k).all() and (self.k > 0.0).all()):
            raise ModelError("a conductivity must be a positive number")
        self.problem = HeatProblem(mesh, self.k, self.thickness, around=around)
        self.load = np.zeros(self.problem.ndof)
        self._held: list[tuple[str, np.ndarray, np.ndarray]] = []
        self._films: list[tuple[str, np.ndarray, float, float]] = []
        self._given: list[tuple[str, float]] = []

    def _label(self, name: str) -> str:
        used = {n for n, *_ in (*self._held, *self._films, *self._given)}
        return name if name not in used else next(f"{name} ({i})" for i in range(2, 10 ** 6)
                                                  if f"{name} ({i})" not in used)

    def held(self, where: Where, value: Any, name: str | None = None) -> HeatModel:
        """The temperature of a set of nodes: a number or a function of the points."""
        n = self.nodes(where)
        v = np.broadcast_to(np.asarray(value(self.mesh.points[n]) if callable(value) else value, float), (len(n),))
        new = ~np.isin(n, self.held_nodes())                                      # a common edge keeps its first value
        label = self._label(name or (where if isinstance(where, str) else "held temperature"))
        self._held.append((label, n[new], np.array(v)[new]))
        return self

    def held_nodes(self) -> np.ndarray:
        return np.unique(np.concatenate([n for _, n, _ in self._held])) if self._held else np.zeros(0, np.int64)

    def convection(self, where: Where, h: float, ambient: float, name: str | None = None) -> HeatModel:
        """Heat h (ambient − T) per area into the body."""
        f = self.facets(where)
        if not (np.isfinite(h) and h > 0.0 and np.isfinite(ambient)):
            raise ModelError(f"convection needs a positive film coefficient and a finite ambient temperature, got {h!r}"
                             f" and {ambient!r}")
        self.load += self.problem.robin(f, float(h), float(ambient))
        self._films.append((self._label(name or (where if isinstance(where, str) else "convection")), f, float(h),
                            float(ambient)))
        return self

    def flux(self, where: Where, q: Any, name: str | None = None) -> HeatModel:
        """Heat per area into the body, a number or a function of the points."""
        load = self.problem.flux(self.facets(where), _column(q))
        self.load += load
        self._given.append((self._label(name or (where if isinstance(where, str) else "flux")), float(load.sum())))
        return self

    def source(self, s: Any, region: str | None = None, name: str = "source") -> HeatModel:
        """Heat per volume: a number or a function of the points; ``region``: only there."""
        g = self.problem.geom
        v = s(g.x.reshape(-1, self.dim)).reshape(g.dV.shape) if callable(s) else np.full(g.dV.shape, float(s))
        if region is not None:
            v = np.where(np.isin(np.arange(self.mesh.n_cells), self.mesh.region(region))[:, None], v, 0.0)
        fe = np.einsum("qn,eq,eq->en", g.N, v, g.dV) * (self.thickness if self.dim == 2 else 1.0)
        load = np.bincount(self.mesh.cells.ravel(), fe.ravel(), self.mesh.n_nodes)
        self.load += load
        self._given.append((self._label(name), float(load.sum())))
        return self

    def solve(self) -> HeatSolution:
        """The temperature. Without a held temperature and without convection there is none (MechanismError)."""
        bc = Dirichlet([(n, v) for _, n, v in self._held if len(n)])
        s = self.problem.solve(self.load, bc)
        T = s.u[:, 0]
        power = {label: float(s.reactions[n, 0].sum()) for label, n, _ in self._held}
        for label, f, h, ambient in self._films:
            fg, f = self.problem.facet_geometry(f)
            there = np.einsum("qn,fn->fq", fg.N, T[self.mesh.facet_nodes(f)])
            power[label] = float((h * (ambient - there) * fg.dS).sum()) * (self.thickness if self.dim == 2 else 1.0)
        power.update(self._given)
        return HeatSolution(self, T, power)


def _column(q: Any) -> Any:
    """A function with one value per point as the kernel wants it, (n, 1)."""
    if not callable(q):
        return float(q)
    f: Callable[[np.ndarray], np.ndarray] = q
    return lambda x: np.asarray(f(x), float).reshape(-1, 1)


@dataclass
class HeatSolution:
    """``T``: temperature at the nodes. ``power``: heat per time into the body through each boundary, by name."""

    model: HeatModel
    T: np.ndarray
    power: dict[str, float]

    @property
    def balance(self) -> float:
        """What is left of all heat flows, in parts of their sum without signs."""
        return abs(sum(self.power.values())) / max(sum(abs(v) for v in self.power.values()), 1e-300)

    def flux(self, degree: int | None = None) -> np.ndarray:
        """−k ∇T (n_cells, points, dim) at a rule (default: the one of the matrix)."""
        m = self.model
        ref = m.mesh.ref
        q = rule(ref.cell, m.problem.degree if degree is None else degree)
        g = kn.geometry(ref, m.mesh.cell_points(), q)
        return np.asarray(-m.k[:, None, None] * kn.gradients(g, self.T[m.mesh.cells][..., None])[:, :, 0])

    def smooth_flux(self) -> np.ndarray:
        """(n_cells, nodes per cell, dim), one value per node within a region."""
        return smooth_field(self.model.mesh, self.flux, self.model.region)

    def estimate_error(self) -> ErrorEstimate:
        """Error in the norm √∫ k |∇T|², from the difference between the smooth flux and the one of the cells."""
        m = self.model
        deg = 2 * m.mesh.ref.degree
        g = m.problem.at(rule(m.mesh.ref.cell, deg))
        w = g.dV * (m.thickness if m.dim == 2 else 1.0) / m.k[:, None]
        q = self.flux(deg)
        d = np.einsum("qn,enk->eqk", g.N, self.smooth_flux()) - q
        cells = np.einsum("eqk,eqk,eq->e", d, d, w)
        energy = float(np.einsum("eqk,eqk,eq->", q, q, w))
        return ErrorEstimate(np.sqrt(cells), float(np.sqrt(cells.sum())), float(np.sqrt(energy)))
