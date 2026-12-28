"""Responses of the mass distribution of a design (no state solve): centre of mass, inertia tensor, stability of a spin
and tilt of the principal axis, from :mod:`toporlogy.core.mass_properties` with the relative mass density x̄ (linear)
and the material density ``rho0``, on the regular grid or a general mesh. Differentiable in x̄ through torch.

``fixed``: masses that the design carries but does not shape (equipment, propellant), a
:class:`~toporlogy.core.mass_properties.MassDistribution`. A structure balances them: without them the centre of mass
and the axes are those of the bare structure.

* **Spin.** A body that loses energy inside (every real one: flexing, sloshing) keeps turning only about its axis of the
  largest moment. :class:`SpinStability` is λ_max(J_⊥)/J_aa, the larger of the two moments across the axis a over the
  one about it; below 1 the spin is stable, ``upper: 0.95`` leaves 5 %. A spin about a also needs a to be a principal
  axis.
* **Tilt.** :class:`AxisTilt` is the angle (rad) between a and the principal axis next to it, θ = ½ arctan 2|q| with
  q = (J_aa 1 − J_⊥)⁻¹ p and the products of inertia p of a. It is exact when the axis tilts in a principal plane, its
  error is of third order otherwise, and it never exceeds 45°, where another axis comes as near.

Pre-registered checks: ``docs/olcumler/kutle_ozellikleri_onkayit.md`` (MP7-MP9),
``docs/foundations/prereg/DY1_mass_distribution.md``.
"""
from __future__ import annotations

from typing import Any

import torch

from toporlogy.core.domain import is_grid
from toporlogy.core.mass_properties import ElementMoments, MassDistribution, MassProperties, grid_moments
from toporlogy.fem.mesh.kernels import cell_moments
from toporlogy.optimization.mesh_study import MeshDomain
from toporlogy.optimization.responses import EvalContext, Meaning, Response

__all__ = ["CentreOfMass", "InertiaComponent", "SpinStability", "AxisTilt"]

_AXES = {"x": 0, "y": 1, "z": 2}


def _axis(a: Any) -> int:
    if isinstance(a, str):
        if a not in _AXES:
            raise ValueError(f"axis: x | y | z, got {a!r}")
        return _AXES[a]
    i = int(a)
    if i not in (0, 1, 2):
        raise ValueError(f"axis: 0, 1 or 2, got {a!r}")
    return i


class _MassResponse(Response):
    """Mass properties of the design of the context; the moments of the cells are computed once per domain."""

    def __init__(self, rho0: float, fixed: MassDistribution | None) -> None:
        self.rho0, self.fixed = float(rho0), fixed
        self._moments: tuple[Any, ElementMoments] | None = None

    def properties(self, ctx: EvalContext, about: Any = "centre") -> MassProperties:
        d: Any = ctx.domain
        if self._moments is None or self._moments[0] is not d:
            if isinstance(d, MeshDomain):
                t = float(getattr(getattr(ctx.physics, "problem", None), "thickness", 1.0))
                self._moments = (d, cell_moments(d.mesh.ref, d.mesh.cell_points(), t))
            elif is_grid(d):
                self._moments = (d, grid_moments(d))
            else:
                raise ValueError(f"{type(self).__name__} needs a grid or a mesh of solid cells, got {type(d).__name__}")
        return self._moments[1].properties(self.rho0 * ctx.xphys.reshape(-1), about, self.fixed)


class CentreOfMass(_MassResponse):
    """Coordinate ``axis`` of the centre of mass of x̄ (length unit of the domain)."""

    name = "centre_of_mass"
    meaning = Meaning("length")

    def __init__(self, axis: Any = "x", rho0: float = 1.0, fixed: MassDistribution | None = None) -> None:
        super().__init__(rho0, fixed)
        self.axis = _axis(axis)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        out: torch.Tensor = self.properties(ctx).centre[self.axis]
        return out


class InertiaComponent(_MassResponse):
    """Component I_ij of the inertia tensor about the centre of mass (``about="centre"``) or a point."""

    name = "inertia"
    meaning = Meaning("mass*length^2")

    def __init__(self, i: Any = "z", j: Any = None, rho0: float = 1.0, about: Any = "centre",
                 fixed: MassDistribution | None = None) -> None:
        super().__init__(rho0, fixed)
        self.i = _axis(i)
        self.j = self.i if j is None else _axis(j)
        self.about = about

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        out: torch.Tensor = self.properties(ctx, self.about).inertia[self.i, self.j]
        return out


class SpinStability(_MassResponse):
    """λ_max(J_⊥)/J_aa about the centre of mass (module notes). The square root in λ_max is rounded off by ``smooth``
    times J_aa, so that a body that is round about the axis has a derivative; that raises the value by at most as
    much."""

    name = "spin_stability"
    meaning = Meaning("1")

    def __init__(self, axis: Any = "z", rho0: float = 1.0, fixed: MassDistribution | None = None,
                 smooth: float = 1e-4) -> None:
        super().__init__(rho0, fixed)
        self.axis, self.smooth = _axis(axis), float(smooth)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        J = self.properties(ctx).inertia
        a = self.axis
        b, c = (a + 1) % 3, (a + 2) % 3
        half, off, e = 0.5 * (J[b, b] - J[c, c]), J[b, c], self.smooth * J[a, a]
        out: torch.Tensor = (0.5 * (J[b, b] + J[c, c]) + torch.sqrt(half ** 2 + off ** 2 + e ** 2)) / J[a, a]
        return out


class AxisTilt(_MassResponse):
    """Angle (rad) between the axis and the principal axis next to it (module notes); the kink at zero is rounded off by
    ``smooth`` (rad)."""

    name = "axis_tilt"
    meaning = Meaning("1", "kinks", "where the axis is as far from two principal axes")

    def __init__(self, axis: Any = "z", rho0: float = 1.0, fixed: MassDistribution | None = None,
                 smooth: float = 1e-6) -> None:
        super().__init__(rho0, fixed)
        self.axis, self.smooth = _axis(axis), float(smooth)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        J = self.properties(ctx).inertia
        a = self.axis
        b, c = (a + 1) % 3, (a + 2) % 3
        A, B, q = J[a, a] - J[b, b], J[a, a] - J[c, c], J[b, c]
        u, v = B * J[a, b] + q * J[a, c], q * J[a, b] + A * J[a, c]         # adj(J_aa 1 − J_⊥) p; no division by zero
        det, e = A * B - q ** 2, self.smooth * J[a, a] ** 2
        out: torch.Tensor = 0.5 * torch.atan2(2.0 * torch.sqrt(u ** 2 + v ** 2 + e ** 2), torch.abs(det)) \
            - 0.5 * torch.atan2(2.0 * e, torch.abs(det))
        return out
