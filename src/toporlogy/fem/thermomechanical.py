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

**While it warms up** (:class:`ThermoMechanicalInTime`). The largest stress of a heated part is often not that of the
end: a thin rib is hot long before the thick wall that holds it. The temperatures then come from
:mod:`~toporlogy.fem.transient_heat`, and the columns of the state are chosen times instead of load cases; the body is
in equilibrium at each of them. Every response with a load case can ask for a time.

**Buckling.** Heat that cannot expand presses. The stress that makes a part buckle is that of the total strain less the
free expansion, so both together are handed to :mod:`toporlogy.optimization.buckling`; its load factor multiplies the
loads and the temperature difference at once.

Not modelled: material properties that change with T, the effect of the deformation on the heat flow, plasticity.
Pre-registered checks: ``docs/foundations/prereg/TMD_T4_thermomechanical.md``, times and buckling:
``docs/foundations/prereg/FD_H06_heat_as_a_limit.md``."""
from __future__ import annotations

from typing import Any

import numpy as np
import torch

from toporlogy.fem.steady_heat import SteadyHeatPhysics
from toporlogy.fem.thermoelastic import ThermoElastic
from toporlogy.fem.transient_heat import TransientHeatPhysics

__all__ = ["ThermoMechanicalInTime", "ThermoMechanicalPhysics", "solid_thermal_stress"]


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
        return torch.cat([Fm + self._thermal_loads(E, U[n:]), torch.zeros(self.domain.nn, Fm.shape[1],
                                                                          dtype=E.dtype)])

    def _thermal_loads(self, E: torch.Tensor, T: torch.Tensor) -> torch.Tensor:
        """(ndof, 1) of the temperatures (nn, n_cases), which are the same in every load case."""
        return self.te.thermal_load(E, T[:, 0])[:, None]

    def solid_stress_offset(self, U: torch.Tensor, E0: float, elements: np.ndarray) -> torch.Tensor:
        """Thermal part of the solid stress (n_elements, k, 1) for the stress responses."""
        return solid_thermal_stress(self.te, U[self.temperature_offset:, 0], E0, elements)[:, :, None]

    def linear_buckling(self) -> Any:
        return self.te.linear_buckling()

    def own_motion(self, U: torch.Tensor, case: int) -> torch.Tensor:
        """(n_el, ndof_el) free expansion of every cell in a load case, see
        :meth:`~toporlogy.fem.thermoelastic.ThermoElastic.free_motion`."""
        return self.te.free_motion(U[self.temperature_offset:, case])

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


class ThermoMechanicalInTime(ThermoMechanicalPhysics):
    """The same with temperatures that follow the time (module notes). ``heat``: the transient heat problem, ``steps``:
    numbers of the time steps that become the columns of the state, 1 to ``heat.n_steps``; ``factors`` (load cases,
    times): how much of each mechanical load acts at each time, default all of the only one."""

    assumes = ("linear_elastic", "small_displacements", "quasi_static", "constant_heat_properties")

    def __init__(self, te: ThermoElastic, heat: TransientHeatPhysics, steps: Any, factors: Any = None) -> None:
        if te.domain is not heat.domain:
            raise ValueError("the thermoelastic model and the heat problem need the same domain")
        self.steps = np.asarray(steps, np.int64).ravel()
        if not len(self.steps) or self.steps.min() < 1 or self.steps.max() > heat.n_steps or len(
                np.unique(self.steps)) < len(self.steps):
            raise ValueError(f"steps: different numbers from 1 to {heat.n_steps}, got {self.steps.tolist()}")
        self.factors = None if factors is None else np.atleast_2d(np.asarray(factors, float))
        if self.factors is not None and self.factors.shape[1] != len(self.steps):
            raise ValueError(f"factors: one column for each of the {len(self.steps)} times")
        self.te, self.warming, self.domain = te, heat, te.domain
        self.temperature_offset = te.domain.ndof
        self.state_dofs = te.domain.ndof + te.domain.nn
        self.n_solves = 0

    @property
    def times(self) -> np.ndarray:
        return self.steps * self.warming.dt

    @property
    def free(self) -> np.ndarray:
        return np.concatenate([self.te.mech.free, self.temperature_offset + self.warming.free])

    @property
    def reference_temperature(self) -> float:
        """Coldest temperature of the beginning."""
        return float(self.warming.T0.min())

    def extend_loads(self, F: np.ndarray) -> np.ndarray:
        """(ndof + nn, n_times) loads of the state from mechanical load cases (ndof, n_cases)."""
        F = np.asarray(F, float)
        F = F[:, None] if F.ndim == 1 else F
        if self.factors is None and F.shape[1] != 1:
            raise ValueError(f"{F.shape[1]} load cases need factors: how much of each acts at each time")
        f = np.ones((1, len(self.steps))) if self.factors is None else self.factors
        if len(f) != F.shape[1]:
            raise ValueError(f"factors for {len(f)} load cases, there are {F.shape[1]}")
        return np.concatenate([F @ f, np.zeros((self.domain.nn, len(self.steps)))])

    def _thermal_loads(self, E: torch.Tensor, T: torch.Tensor) -> torch.Tensor:
        return torch.stack([self.te.thermal_load(E, T[:, c]) for c in range(T.shape[1])], dim=1)

    def solid_stress_offset(self, U: torch.Tensor, E0: float, elements: np.ndarray) -> torch.Tensor:
        T = U[self.temperature_offset:]
        return torch.stack([solid_thermal_stress(self.te, T[:, c], E0, elements) for c in range(T.shape[1])], dim=2)

    def solve(self, E: torch.Tensor, F: Any, x: torch.Tensor | None = None) -> torch.Tensor:
        if x is None:
            raise ValueError("thermomechanical needs the physical density of the active elements (needs_density)")
        F2 = np.asarray(F, float)
        if F2.ndim != 2 or F2.shape != (self.state_dofs, len(self.steps)):
            raise ValueError(f"loads need the shape {(self.state_dofs, len(self.steps))} (extend_loads), got "
                             f"{F2.shape}")
        full = torch.zeros(self.domain.ne, dtype=E.dtype).index_put(
            (torch.as_tensor(self.domain.active_elements),), x.reshape(-1))
        T = self.warming.history(E, full)[torch.as_tensor(self.steps)].T
        Ft = torch.as_tensor(F2[:self.temperature_offset], dtype=E.dtype) + self._thermal_loads(E, T)
        u = torch.stack([self.te.mech.solve(E, Ft[:, c]) for c in range(Ft.shape[1])], dim=1)
        self.n_solves += 1
        return torch.cat([u, T])

    def point_fields(self, U: np.ndarray) -> dict[str, np.ndarray]:
        """Displacements and temperatures of every chosen time."""
        out = super().point_fields(U)
        out.pop("temperature")
        T = np.asarray(U, float).reshape(self.state_dofs, -1)[self.temperature_offset:]
        return {**out, **{f"temperature_{c}": T[:, c].copy() for c in range(T.shape[1])}}

    def describe(self) -> list[str]:
        w = self.warming
        return [f"stress-free temperature {self.te.T_ref:g}", f"{w.n_steps} time steps of {w.dt:g}",
                "load cases are the times " + ", ".join(f"{t:g}" for t in self.times)]
