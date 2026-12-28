"""Responses of a flow state (physics ``flow`` and ``conjugate_heat``, :mod:`toporlogy.fem.flow`).

* :class:`FlowDissipation`: φ = ∫ ½ α u·u + ½ μ ∇u : (∇u + ∇uᵀ), half of the power lost in the fluid and in the porous
  solid, the usual objective of channel layouts;
* :class:`PressureDrop`: mean nodal pressure at the inlet minus that at the outlet;
* :class:`FluidVolume`: 1 − mean x̄, the bound "not more than this share of the box may be fluid". A density x̄ = 1 is
  solid in every physics of this library, so a channel layout bounds the fluid instead of the solid."""
from __future__ import annotations

from typing import Any

import numpy as np
import torch

from toporlogy.fem.flow import dissipation
from toporlogy.optimization.responses import EvalContext, Meaning, Response, Volume

__all__ = ["FlowDissipation", "PressureDrop", "FluidVolume"]


def _flow_state(ctx: EvalContext, who: str) -> torch.Tensor:
    if getattr(ctx.physics, "name", "") not in ("flow", "conjugate_heat"):
        raise ValueError(f"{who} needs physics flow or conjugate_heat")
    if ctx.U is None:
        raise ValueError(f"{who} needs the flow state")
    return ctx.U[: ctx.physics.flow.ndof, 0]


class FlowDissipation(Response):
    """The dissipation functional φ (module notes)."""

    name = "flow_dissipation"
    needs = frozenset({"u"})
    meaning = Meaning("power")

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        U = _flow_state(ctx, self.name)
        E = ctx.E.reshape(-1)[torch.as_tensor(ctx.domain.active_elements)]
        return dissipation(ctx.physics.flow, ctx.physics.resistance(E), U)


class PressureDrop(Response):
    """Mean nodal pressure over ``inlet`` minus the mean over ``outlet`` (node numbers)."""

    name = "pressure_drop"
    needs = frozenset({"u"})
    meaning = Meaning("force/length^2")

    def __init__(self, inlet: Any, outlet: Any) -> None:
        self.inlet, self.outlet = (np.unique(np.asarray(n, np.int64)) for n in (inlet, outlet))
        if not self.inlet.size or not self.outlet.size:
            raise ValueError("pressure_drop needs nodes at the inlet and at the outlet")

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        U = _flow_state(ctx, self.name)
        f = ctx.physics.flow
        p = U[f.dim * f.nn:]
        return p[torch.as_tensor(self.inlet)].mean() - p[torch.as_tensor(self.outlet)].mean()


class FluidVolume(Response):
    """1 − mean physical density over the active elements (``weighted``: by the elements' volume fractions)."""

    name = "fluid_volume"
    meaning = Meaning("1")

    def __init__(self, weighted: bool = False) -> None:
        self.weighted = bool(weighted)
        self._solid = Volume(weighted)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        return 1.0 - self._solid(ctx)
