"""Steady heat conduction with cooled surfaces, then thermoelasticity: the temperature follows the design.

One-way coupling: T from :class:`~toporlogy.fem.steady_heat.SteadyHeat` (conductivity k(x̄), convection and radiation
on surfaces whose area depends on x̄), then K(E) u = F + F_th(E, T − T_ref) from
:class:`~toporlogy.fem.thermoelastic.ThermoElastic`. A design changes the stiffness, the thermal load through E, and
the temperature through k and the wetted faces; all three enter the gradient, because every solve is a differentiable
torch function. ``thermoelastic`` (a uniform, design-independent temperature rise) stays for cases where the
temperature is known.

The state is (u, T): displacements, then nodal temperatures, one column per mechanical load case (the temperature is
the same in all of them). The solid's thermal stress E₀ β (T_e − T_ref), with T_e the temperature at the element
centre, is given to the stress responses by :func:`solid_thermal_stress`.

Not modelled: material properties that change with T, the effect of the deformation on the heat flow, plasticity.
Pre-registered checks: ``docs/foundations/prereg/TMD_T4_thermomechanical.md``."""
from __future__ import annotations

from typing import Any

import numpy as np
import torch

from toporlogy.fem.steady_heat import SteadyHeatPhysics
from toporlogy.fem.thermoelastic import ThermoElastic

__all__ = ["ThermoMechanicalPhysics", "solid_thermal_stress"]


def solid_thermal_stress(te: ThermoElastic, T: torch.Tensor, E0: float, elements: np.ndarray) -> torch.Tensor:
    """E₀ β (T_e − T_ref) (n_elements, k) of the box element numbers ``elements``: what the total-strain stress E₀ D B u
    has to be reduced by. ``T``: nodal temperatures (nn,)."""
    from toporlogy.fem.heat import element_nodes
    dT = T[torch.as_tensor(element_nodes(te.domain, elements))].mean(dim=1) - te.T_ref
    return float(E0) * dT[:, None] * torch.as_tensor(te.beta, dtype=T.dtype)[None]


class ThermoMechanicalPhysics:
    """Study physics ``thermomechanical`` (module notes). ``te``: the thermoelastic model (its heat solver is not used),
    ``heat``: the heat problem with one heat load case, ``T_ref`` = ``te.T_ref`` the stress-free temperature."""

    name = "thermomechanical"
    needs_density = True
    load_needs_state = True                                    # the thermal load depends on the temperature state
    own_strain = True                                          # it moves without a load: twice the load is not twice U
    assumes = ("steady_heat", "linear_elastic", "small_displacements", "quasi_static")

    def __init__(self, te: ThermoElastic, heat: SteadyHeatPhysics) -> None:
        if te.domain is not heat.domain:
            raise ValueError("the thermoelastic model and the heat problem need the same domain")
        if heat.state_loads.shape[1] != 1:
            raise ValueError("thermomechanical takes one heat load case (several mechanical ones)")
        self.te, self.heat, self.domain = te, heat, te.domain
        self.temperature_offset = te.domain.ndof
        self.state_dofs = te.domain.ndof + te.domain.nn
        self.n_solves = 0

    @property
    def free(self) -> np.ndarray:
        """Unknowns of the state that no support or sink fixes."""
        return np.concatenate([self.te.mech.free, self.temperature_offset + self.heat.free])

    @property
    def reference_temperature(self) -> float:
        return self.heat.reference_temperature

    def extend_loads(self, F: np.ndarray) -> np.ndarray:
        """(ndof + nn, n_cases) loads of the state from mechanical loads (ndof, n_cases): the heat input stands in the
        first column only, so that thermal compliance counts it once."""
        F = np.asarray(F, float)
        F = F[:, None] if F.ndim == 1 else F
        Q = np.zeros((self.domain.nn, F.shape[1]))
        Q[:, 0] = self.heat.state_loads[:, 0]
        return np.concatenate([F, Q])

    def total_load(self, E: torch.Tensor, F: Any, U: torch.Tensor) -> torch.Tensor:
        """Mechanical plus thermal load in the displacement rows, zero in the temperature rows."""
        n = self.temperature_offset
        Fm = torch.as_tensor(np.asarray(F, float)[:n], dtype=E.dtype)
        th = self.te.thermal_load(E, U[n:, 0])
        return torch.cat([Fm + th[:, None], torch.zeros(self.domain.nn, Fm.shape[1], dtype=E.dtype)])

    def solid_stress_offset(self, U: torch.Tensor, E0: float, elements: np.ndarray) -> torch.Tensor:
        """Thermal part of the solid stress (n_elements, k, 1) for the stress responses."""
        return solid_thermal_stress(self.te, U[self.temperature_offset:, 0], E0, elements)[:, :, None]

    def solve(self, E: torch.Tensor, F: Any, x: torch.Tensor | None = None) -> torch.Tensor:
        if x is None:
            raise ValueError("thermomechanical needs the physical density of the active elements (needs_density)")
        F2 = np.asarray(F, float)
        if F2.ndim != 2 or F2.shape[0] != self.state_dofs:
            raise ValueError(f"loads need {self.state_dofs} rows (extend_loads), got {F2.shape}")
        T = self.heat.solve(E, self.heat.state_loads, x)[:, 0]
        n = self.temperature_offset
        Ft = torch.as_tensor(F2[:n], dtype=E.dtype) + self.te.thermal_load(E, T)[:, None]
        u = torch.stack([self.te.mech.solve(E, Ft[:, c]) for c in range(Ft.shape[1])], dim=1)
        self.n_solves += 1
        return torch.cat([u, T[:, None].expand(-1, Ft.shape[1])])

    def point_fields(self, U: np.ndarray) -> dict[str, np.ndarray]:
        """Nodal fields for output files: ``displacement_<case>`` (three components) and ``temperature``."""
        n, dim = self.temperature_offset, self.domain.dim
        U = np.asarray(U, float).reshape(self.state_dofs, -1)
        out: dict[str, np.ndarray] = {}
        for c in range(U.shape[1]):
            u = np.zeros((self.domain.nn, 3))
            u[:, :dim] = U[:n, c].reshape(-1, dim)
            out[f"displacement_{c}"] = u
        out["temperature"] = U[n:, 0].copy()
        return out

    def describe(self) -> list[str]:
        """Lines for ``toporlogy validate``."""
        return [f"stress-free temperature {self.te.T_ref:g}", *self.heat.describe()]
