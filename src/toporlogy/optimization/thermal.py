"""Responses of a steady temperature field (physics ``heat_conduction``, :mod:`toporlogy.fem.steady_heat`, and
``conjugate_heat``, :mod:`toporlogy.fem.flow`, and ``thermomechanical``, :mod:`toporlogy.fem.thermomechanical`).

The temperatures are the whole state of ``heat_conduction`` and the last block of the state of the other two; the
loads ``ctx.F`` hold the nodal heat input Q in the same rows. With T_ref the level the heat flows to (the coldest sink
or ambient unless given):

* :class:`ThermalCompliance`: J = Σ_c w_c Σ_i Q_ic (T_ic − T_ref), the mean temperature rise weighted by the heat
  input. For one sink temperature and no surface loss it is Qᵀ K⁻¹ Q, the classical objective of conduction designs.
* :class:`MeanTemperature`: arithmetic mean of the nodal temperature over a node set (or its largest case).
* :class:`TemperatureRatio`: the local field r = (T − T_ref) / (T_max − T_ref) at a node set, optionally relaxed by
  the nodal density ρ̄^q (the mean density of the active elements around the node), for
  :class:`~toporlogy.optimization.local.Aggregated` (one constraint "peak temperature ≤ T_max") or an augmented
  Lagrangian. Entries may be negative (a node colder than T_ref); the power aggregates need r ≥ 0, so the field is
  clipped at 0, which changes neither the maximum nor its derivative when some node is warmer than T_ref.

All three are plain torch expressions of the state; their derivatives come from the adjoint of the heat solve.
Pre-registered checks: ``docs/foundations/prereg/TMD_T1_steady_heat.md``.
"""
from __future__ import annotations

from typing import Any

import numpy as np
import torch

from toporlogy.core.domain import Domain
from toporlogy.fem.heat import element_nodes
from toporlogy.optimization.local import LocalField
from toporlogy.optimization.responses import EvalContext, Meaning, Response

__all__ = ["ThermalCompliance", "MeanTemperature", "TemperatureRatio", "nodal_density"]


def _temperature(ctx: EvalContext, who: str) -> torch.Tensor:
    """The nodal temperatures (nn, n_cases) of the context, refused for a physics without a temperature state."""
    if getattr(ctx.physics, "name", "") not in ("heat_conduction", "conjugate_heat", "thermomechanical"):
        raise ValueError(f"{who} needs physics heat_conduction, conjugate_heat or thermomechanical (a nodal "
                         "temperature state)")
    if ctx.U is None:
        raise ValueError(f"{who} needs the temperature state")
    return ctx.U[getattr(ctx.physics, "temperature_offset", 0):]


def nodal_density(domain: Domain, x: torch.Tensor) -> torch.Tensor:
    """Mean density of the active elements around every node (0 at a node of no active element)."""
    el = domain.active_elements
    en = torch.as_tensor(element_nodes(domain, el))
    xe = x.reshape(-1)[torch.as_tensor(el)]
    total = torch.zeros(domain.nn, dtype=x.dtype).index_add(0, en.reshape(-1), xe.repeat_interleave(en.shape[1]))
    count = np.bincount(en.numpy().ravel(), minlength=domain.nn)
    return total / torch.as_tensor(np.maximum(count, 1), dtype=x.dtype)


class ThermalCompliance(Response):
    """Σ_c w_c Σ_i Q_ic (T_ic − T_ref); ``reference`` None = the physics' coldest sink or ambient temperature."""

    name = "thermal_compliance"
    needs = frozenset({"u"})
    meaning = Meaning("power*temperature")

    def __init__(self, reference: float | None = None, weights: Any = None) -> None:
        self.reference = None if reference is None else float(reference)
        self.weights = None if weights is None else np.asarray(weights, float).reshape(-1)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        T = _temperature(ctx, self.name)
        ref = float(ctx.physics.reference_temperature) if self.reference is None else self.reference
        Q = np.asarray(ctx.F, float)[getattr(ctx.physics, "temperature_offset", 0):]
        per = (torch.as_tensor(Q, dtype=T.dtype) * (T - ref)).sum(dim=0)
        if self.weights is None:
            return per.sum()
        if self.weights.size != per.numel():
            raise ValueError(f"{self.weights.size} weights for {per.numel()} heat load cases")
        return (torch.as_tensor(self.weights, dtype=per.dtype) * per).sum()


class MeanTemperature(Response):
    """Mean nodal temperature over ``nodes`` in load case ``case``."""

    name = "mean_temperature"
    needs = frozenset({"u"})
    meaning = Meaning("temperature")

    def __init__(self, nodes: Any, case: int = 0) -> None:
        self.nodes = np.unique(np.asarray(nodes, np.int64))
        if self.nodes.size == 0:
            raise ValueError("mean_temperature needs at least one node")
        self.case = int(case)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        T = _temperature(ctx, self.name)
        if not 0 <= self.case < T.shape[1]:
            raise ValueError(f"heat load case {self.case} of {T.shape[1]}")
        return T[torch.as_tensor(self.nodes), self.case].mean()


class TemperatureRatio(LocalField):
    """r = max(0, T − T_ref) / (T_max − T_ref) at ``nodes`` for every load case, times ρ̄^q (module notes)."""

    name = "temperature"
    needs = frozenset({"u"})

    def __init__(self, domain: Domain, T_max: float, nodes: Any = None, reference: float | None = None,
                 q: float = 0.0) -> None:
        if not np.isfinite(float(T_max)):
            raise ValueError("T_max must be finite")
        if q < 0:
            raise ValueError("the relaxation exponent q >= 0 is required")
        on = np.unique(element_nodes(domain, domain.active_elements))
        self.nodes = on if nodes is None else np.unique(np.asarray(nodes, np.int64))
        if self.nodes.size == 0 or not np.isin(self.nodes, on).all():
            raise ValueError("the temperature nodes must be nodes of the part (at least one)")
        self.domain, self.T_max, self.q = domain, float(T_max), float(q)
        self.reference = None if reference is None else float(reference)
        self.last_peak = float("nan")                       # hottest node of the set at the last evaluation

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        T = _temperature(ctx, "peak_temperature")
        ref = float(ctx.physics.reference_temperature) if self.reference is None else self.reference
        if not self.T_max > ref:
            raise ValueError(f"T_max = {self.T_max:g} must exceed the reference temperature {ref:g} (the coldest "
                             "sink or ambient, or the given reference)")
        idx = torch.as_tensor(self.nodes)
        Ts = T[idx]
        self.last_peak = float(Ts.detach().max())
        r = torch.clamp_min(Ts - ref, 0.0) / (self.T_max - ref)
        if self.q > 0:
            r = nodal_density(self.domain, ctx.xphys)[idx].clamp_min(1e-12)[:, None] ** self.q * r
        return r
