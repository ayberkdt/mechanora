"""The lay-up of a laminated shell as the design of a :class:`~toporlogy.optimization.study.Study`.

A shell is divided into zones; every zone has a :class:`LayUp`, a list of layers from the bottom to the top. The angle
and the thickness of a layer are numbers or names of :class:`~toporlogy.optimization.design_space.DesignVariable`\\ s,
so layers and zones share variables where they have the same name and ``"-name"`` turns a layer the other way (balanced
pairs). A symmetric lay-up lists the layers up to the middle and, where there is one, the layer in the middle: the core
of a sandwich.

:class:`LaminateModel` holds the :class:`~toporlogy.fem.laminated_shell.LaminatedShell` and turns the values p of the
variables into the sections of the zones (Torch, so every quantity has its derivative):

    p → angles, thicknesses → Q̄, ᾱ → C (8 × 8), thermal resultants, inertias → u = K(C)⁻¹ (F + F_T) → responses.

:class:`LaminatePhysics` is the physics of a ``Study``: its "elements" are the variables, ``interp`` maps [0, 1]ⁿ to the
ranges of the variables, and ``ctx.E`` holds p. :func:`laminate_study` puts the parts together. Responses:
:mod:`toporlogy.optimization.laminate_responses`.

The thickness variables are continuous. What comes out is no stacking sequence yet: whole plies, their order and the
rules of the workshop are the next step, after which all constraints have to be checked again.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import torch

from toporlogy.core.laminate import Laminate, Ply, ply_reduced_stiffness, transformed_reduced_stiffness
from toporlogy.core.laminate_section import (LaminateSection, in_plane_expansion, ply_transverse_shear, rotated_shear,
                                             section_inertia, section_matrix, thermal_matrix)
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.sandwich import CoreData
from toporlogy.design.chain import Chain, Embed
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh
from toporlogy.optimization.design_space import DesignSpace, DesignVariable
from toporlogy.optimization.study import Constraint, Study

__all__ = ["PlyMaterial", "DesignLayer", "LayUp", "ZoneState", "ZoneSections", "LaminateModel", "LaminatePhysics",
           "VariableDomain", "VariableRange", "laminate_study"]


@dataclass(frozen=True)
class PlyMaterial:
    """What a layer is made of: ``stiffness`` in ply axes, density ``rho``, thermal expansion ``alpha`` = (α₁, α₂) and
    ``strength``; only what the responses ask for is needed. ``core`` marks the core of a sandwich
    (:class:`~toporlogy.core.sandwich.CoreData`)."""

    stiffness: ElasticTensor
    rho: float | None = None
    alpha: tuple[float, float] | None = None
    strength: OrthotropicStrength | None = None
    name: str = "ply"
    core: CoreData | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.stiffness, ElasticTensor):
            raise TypeError(f"the stiffness of a ply is an ElasticTensor, got {type(self.stiffness).__name__}")


@dataclass(frozen=True)
class DesignLayer:
    """``angle`` in degrees or the name of a variable, with a minus sign for the opposite angle; ``thickness`` or the
    name of a variable."""

    material: PlyMaterial
    angle: float | str
    thickness: float | str


@dataclass(frozen=True)
class LayUp:
    """Layers from the bottom to the top; ``symmetric``: up to the middle, the upper half is their mirror image, with
    the single layer ``middle`` between the halves where it is given."""

    layers: tuple[DesignLayer, ...]
    symmetric: bool = False
    middle: DesignLayer | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "layers", tuple(self.layers))
        if not self.layers or not all(isinstance(v, DesignLayer) for v in self.layers):
            raise ValueError("a lay-up needs at least one DesignLayer")
        if self.middle is not None and not self.symmetric:
            raise ValueError("a middle layer belongs to a symmetric lay-up")
        cores = [k for k, x in enumerate(self.plies) if x.material.core is not None]
        if len(cores) > 1:
            raise ValueError(f"a sandwich has one core, got the layers {cores}: in a symmetric lay-up the core is the "
                             "middle layer")
        if cores and not 0 < cores[0] < len(self.plies) - 1:
            raise ValueError("the core of a sandwich needs a face below and above it")

    @property
    def listed(self) -> tuple[DesignLayer, ...]:
        """The layers without their mirror images."""
        return self.layers if self.middle is None else (*self.layers, self.middle)

    @property
    def plies(self) -> tuple[DesignLayer, ...]:
        return self.listed + self.layers[::-1] if self.symmetric else self.layers

    @property
    def core(self) -> int | None:
        """Number of the core among ``plies``, None without one."""
        return next((k for k, x in enumerate(self.plies) if x.material.core is not None), None)

    @property
    def names(self) -> set[str]:
        """Names of the variables it uses."""
        return {str(v).lstrip("-") for y in self.listed for v in (y.angle, y.thickness) if isinstance(v, str)}


@dataclass
class ZoneState:
    """The plies of one zone for one design: ``angles`` (n,), ``t`` (n,), ``Q`` (n, 3, 3) in ply axes, ``Qbar``,
    ``alpha_bar`` and the transverse shear stiffnesses ``Gbar`` (n, 2, 2) in the axes of the laminate (``alpha_bar``
    None when a material has no expansion)."""

    layers: tuple[DesignLayer, ...]
    angles: torch.Tensor
    t: torch.Tensor
    Q: torch.Tensor
    Qbar: torch.Tensor
    alpha_bar: torch.Tensor | None
    Gbar: torch.Tensor


@dataclass
class ZoneSections:
    """All zones: sections ``C`` (nz, 8, 8), thermal resultants ``rT`` (nz, 8, 2) per unit of [ΔT₀, ΔT₁], inertias
    ``I`` (nz, 3); ``rT`` or ``I`` is None when a material lacks the property."""

    zones: list[ZoneState]
    C: torch.Tensor
    rT: torch.Tensor | None
    I: torch.Tensor | None


class LaminateModel:
    """The shell of ``mesh`` with one lay-up for every zone.

    ``layups``: one, or one per zone with the zone of every element in ``zone_of`` (ne,). ``variables``: the design
    variables; every name in a lay-up must be among them and every variable must be used. ``start``: values for which
    the shell object is built (default: the middle of the ranges). Other options go to
    :class:`~toporlogy.fem.laminated_shell.LaminatedShell`."""

    def __init__(self, mesh: ShellMesh, layups: LayUp | Sequence[LayUp], variables: Sequence[DesignVariable],
                 fixed: Any = (), zone_of: Any = None, start: Any = None, shear_model: str = "energy",
                 **shell: Any) -> None:
        self.layups = (layups,) if isinstance(layups, LayUp) else tuple(layups)
        self.space = DesignSpace(tuple(variables))
        used = set().union(*(y.names for y in self.layups))
        known = set(self.space.names)
        if used != known:
            raise ValueError(f"variables and lay-ups do not match: not declared {sorted(used - known)}, "
                             f"not used {sorted(known - used)}")
        for v in self.space.variables:
            if v.kind != "continuous" or v.log:
                raise ValueError(f"variable {v.name}: only continuous variables on a linear scale have a derivative")
        for y in self.layups:
            for x in y.listed:
                if isinstance(x.thickness, str) and x.thickness.startswith("-"):
                    raise ValueError(f"thickness {x.thickness!r}: only an angle can have the opposite sign")
        self.shear_model = shear_model
        self.lower = np.array([v.lower for v in self.space.variables])
        self.upper = np.array([v.upper for v in self.space.variables])
        for name, low in zip(self.space.names, self.lower, strict=True):
            if low <= 0.0 and any(x.thickness == name for y in self.layups for x in y.listed):
                raise ValueError(f"thickness variable {name}: its lower bound must be positive")
        p = 0.5 * (self.lower + self.upper) if start is None else np.asarray(start, float)
        self.zone_of = np.zeros(mesh.ne, np.int64) if zone_of is None else np.asarray(zone_of, np.int64)
        self.shell = LaminatedShell(mesh, self.sections(p), fixed, section_of=self.zone_of, **shell)
        self._options = shell
        self.areas = np.bincount(self.zone_of, self.shell.area, len(self.layups))
        self._thermal: torch.Tensor | None = None
        self._weight: torch.Tensor | None = None

    @property
    def names(self) -> tuple[str, ...]:
        return self.space.names

    def moved(self, mesh: ShellMesh, start: Any) -> LaminateModel:
        """The same model on ``mesh``, the old one with its nodes moved, for the values ``start`` of the variables."""
        fixed = np.setdiff1d(np.arange(self.shell.ndof), self.shell.free)
        out = LaminateModel(mesh, self.layups, self.space.variables, fixed, self.zone_of, start, self.shear_model,
                            **self._options)
        out.shell.lumped = self.shell.lumped.copy()
        return out

    def _pick(self, p: torch.Tensor, value: float | str) -> torch.Tensor:
        if not isinstance(value, str):
            return torch.tensor(float(value), dtype=p.dtype)
        v = p[self.space.names.index(value.lstrip("-"))]
        return -v if value.startswith("-") else v

    def laminates(self, p: Any) -> list[Laminate]:
        """The laminates of the zones for the values ``p`` of the variables."""
        q = torch.as_tensor(np.asarray(p, float))

        def ply(x: DesignLayer) -> Ply:
            m = x.material
            return Ply(m.stiffness, float(self._pick(q, x.angle)), float(self._pick(q, x.thickness)), m.alpha, m.rho)
        return [Laminate(tuple(ply(x) for x in y.plies)) for y in self.layups]

    def sections(self, p: Any) -> list[LaminateSection]:
        return [LaminateSection(lam, self.shear_model) for lam in self.laminates(p)]

    def state(self, p: torch.Tensor) -> ZoneSections:
        """Everything about the zones that depends on the design."""
        zones, C, rT, I = [], [], [], []
        for y in self.layups:
            plies = y.plies
            ang = torch.stack([self._pick(p, x.angle) for x in plies])
            t = torch.stack([self._pick(p, x.thickness) for x in plies])
            Q = torch.from_numpy(np.stack([ply_reduced_stiffness(x.material.stiffness) for x in plies]))
            G = torch.from_numpy(np.stack([ply_transverse_shear(x.material.stiffness) for x in plies]))
            Qb: torch.Tensor = transformed_reduced_stiffness(Q, ang)
            al = None
            if all(x.material.alpha is not None for x in plies):
                al = torch.stack([in_plane_expansion(x.material.alpha, a) for x, a in zip(plies, ang, strict=True)])
                r = thermal_matrix(Qb, al, t)
                rT.append(torch.cat([r, torch.zeros(2, 2, dtype=p.dtype)]))
            if all(x.material.rho is not None for x in plies):
                I.append(section_inertia(torch.tensor([x.material.rho for x in plies], dtype=p.dtype), t))
            Gb: torch.Tensor = rotated_shear(G, ang)
            C.append(section_matrix(Qb, Gb, t, self.shear_model))
            zones.append(ZoneState(plies, ang, t, Q, Qb, al, Gb))
        n = len(self.layups)
        return ZoneSections(zones, torch.stack(C), torch.stack(rT) if len(rT) == n else None,
                             torch.stack(I) if len(I) == n else None)

    def elements(self, per_zone: torch.Tensor) -> torch.Tensor:
        """Values of the zones for every element."""
        return per_zone[torch.from_numpy(self.zone_of)]

    def thermal_load(self, state: ZoneSections, dT0: torch.Tensor, dT1: torch.Tensor) -> torch.Tensor:
        """Loads (6 nn, nc) of the temperature changes ΔT₀ + z ΔT₁ (nc,) each."""
        if state.rT is None:
            raise ValueError("a temperature change needs the thermal expansion alpha of every ply material")
        if self._thermal is None:                                    # unit resultants of every zone: (6 nn, nz, 6)
            s, out = self.shell, np.zeros((self.shell.ndof, len(self.layups), 6))
            f = np.einsum("eqij,eq->eij", s.B[:, :, :6], s.dA)                                    # (ne, 6, 24)
            for z in range(len(self.layups)):
                on = self.zone_of == z
                for i in range(6):
                    out[:, z, i] = np.bincount(s.edof[on].ravel(), f[on, i].ravel(), s.ndof)
            self._thermal = torch.from_numpy(out)
        r = torch.einsum("zia,ca->ciz", state.rT[:, :6], torch.stack([dT0, dT1], -1))
        return torch.einsum("nzi,ciz->nc", self._thermal, r)

    def weight(self, state: ZoneSections, field: torch.Tensor) -> torch.Tensor:
        """Loads (6 nn, nc) of the uniform fields (nc, 3), force per mass, on the plies and the point masses."""
        if state.I is None:
            raise ValueError("a gravity field needs the density rho of every ply material")
        s, e = self.shell, np.zeros((self.shell.ndof, 3))
        for c in range(3):
            e[c::6, c] = 1.0
        if self._weight is None:                                    # ∫ρ = 1 and ∫ρz = 1 in every zone: (6 nn, nz, 2, 3)
            out = np.zeros((s.ndof, len(self.layups), 2, 3))
            for z in range(len(self.layups)):
                for j in (0, 1):
                    unit = np.zeros((s.mesh.ne, 3))
                    unit[self.zone_of == z, j] = 1.0
                    out[:, z, j] = s.mass_matrix(1.0, unit, points=False) @ e
            self._weight = torch.from_numpy(out)
        points = torch.from_numpy(s.lumped[:, None] * e) @ field.T
        return torch.einsum("nzjk,zj,ck->nc", self._weight, state.I[:, :2], field) + points


class LaminatePhysics:
    """Physics of a ``Study`` whose variables are those of ``model``: ``solve(p, F)`` → U (6 nn, nc). ``dT0``, ``dT1``:
    temperature change ΔT₀ + z ΔT₁ of every load case, uniform over the shell (default none). ``gravity`` (nc, 3): a
    field in every load case, force per mass, that acts on the plies of the present design and on the point masses
    (default none)."""

    name = "laminate"
    element = "mitc4-laminate"
    assumes = ("linear_elastic", "small_displacements", "quasi_static", "straight_normals")

    def __init__(self, model: LaminateModel, dT0: Any = None, dT1: Any = None, gravity: Any = None) -> None:
        self.model = model
        self.gravity = None if gravity is None else np.atleast_2d(np.asarray(gravity, float))
        self.state_dofs, self.free = model.shell.ndof, model.shell.free
        self.dT0, self.dT1 = (None if v is None else np.atleast_1d(np.asarray(v, float)) for v in (dT0, dT1))
        self.n_solves = 0

    def temperatures(self, n_cases: int) -> tuple[torch.Tensor, torch.Tensor] | None:
        """(ΔT₀, ΔT₁) of the load cases, or None without temperature."""
        if self.dT0 is None and self.dT1 is None:
            return None
        out = []
        for name, v in (("dT0", self.dT0), ("dT1", self.dT1)):
            w = np.zeros(n_cases) if v is None else v
            if w.shape != (n_cases,):
                raise ValueError(f"{name} has {w.size} value(s) for {n_cases} load case(s)")
            out.append(torch.from_numpy(w))
        return out[0], out[1]

    def total_load(self, p: torch.Tensor, F: Any) -> torch.Tensor:
        """Mechanical and thermal loads and the weight (6 nn, nc)."""
        f = torch.as_tensor(np.asarray(F, float))
        f = f[:, None] if f.ndim == 1 else f
        T = self.temperatures(f.shape[1])
        if T is not None:
            f = f + self.model.thermal_load(self.model.state(p), *T)
        if self.gravity is not None:
            if self.gravity.shape != (f.shape[1], 3):
                raise ValueError(f"gravity has the shape {self.gravity.shape} for {f.shape[1]} load case(s)")
            f = f + self.model.weight(self.model.state(p), torch.from_numpy(self.gravity))
        return f

    def solve(self, p: torch.Tensor, F: Any) -> torch.Tensor:
        self.n_solves += 1
        C = self.model.elements(self.model.state(p).C)
        return self.model.shell.solve(1.0, self.total_load(p, F), C)


class VariableDomain:
    """The design variables as the "elements" of a ``Study``: a 1-D grid of ``n``, all active and full."""

    def __init__(self, n: int, ndof: int = 0) -> None:
        self.dim, self.shape, self.ndof = 1, (int(n),), int(ndof)
        self.ne = self.n_active = self.n_design = int(n)
        self.active, self.design = np.ones(n, bool), np.ones(n, bool)
        self.keep, self.void = np.zeros(n, bool), np.zeros(n, bool)
        self.frac = np.ones(n)
        self.active_elements = self.design_elements = np.arange(n, dtype=np.int64)

    def uniform_start(self, volume_fraction: float, weighted: bool = False) -> np.ndarray:
        return np.full(self.n_design, float(min(max(volume_fraction, 0.0), 1.0)))

    def __repr__(self) -> str:
        return f"VariableDomain(variables={self.n_design})"


class VariableRange(torch.nn.Module):
    """[0, 1]ⁿ → the ranges of the variables."""

    def __init__(self, lower: Any, upper: Any) -> None:
        super().__init__()
        self.lower, self.upper = (torch.as_tensor(np.asarray(v, float)) for v in (lower, upper))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.lower + x * (self.upper - self.lower)


def laminate_study(model: LaminateModel, loads: Any, objective: Any, constraints: Sequence[Constraint], optimizer: Any,
                   dT0: Any = None, dT1: Any = None, gravity: Any = None, **options: Any) -> Study:
    """The ``Study`` of ``model`` under ``loads`` (6 nn,) or (6 nn, nc) and what :class:`LaminatePhysics` adds to them.
    Its design vector is in [0, 1]ⁿ; ``study.interp`` gives the values of the variables. ``options`` go to ``Study``."""
    d: Any = VariableDomain(model.space.dim, model.shell.ndof)
    return Study(d, LaminatePhysics(model, dT0, dT1, gravity), loads, Chain([Embed(d)]),
                 VariableRange(model.lower, model.upper), objective, constraints, optimizer, **options)
