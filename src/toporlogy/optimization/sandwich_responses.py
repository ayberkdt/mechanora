"""Local failure of the faces and the core of a sandwich as responses of a laminate study
(:mod:`toporlogy.optimization.laminate_design`); the mechanics is in :mod:`toporlogy.core.sandwich`.

:class:`SandwichIndex` is a local field with one value for every load case and element (dimpling: for each face):

* ``"wrinkling"`` - both faces on the core, any direction and wavelength;
* ``"dimpling"`` - buckling of a face into the open cells; needs ``cell`` of the core;
* ``"crimping"`` - shear instability of the core.

The shear strength of the core is ``InterlaminarIndex(part="core")`` and the strength of the faces ``PlyIndex``, both of
:mod:`~toporlogy.optimization.laminate_responses`. :func:`sandwich_constraints` makes one constraint for every mode and
zone, so that the result says which of them governs.

The direction and the wavelength of the critical wave come from a search with the present design; value and derivative
are those of this wave. The derivative of a maximum is that of the maximising wave, so nothing is missing as long as one
wave is the worst; where two are, the index has a kink.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

import numpy as np
import torch

from toporlogy.core.sandwich import (bending_along, compression, core_support, crimping_index, dimpling_index,
                                     face_matrices, neutral_offset, wrinkling_index, wrinkling_value)
from toporlogy.optimization.laminate_design import LaminateModel, ZoneState
from toporlogy.optimization.laminate_responses import InterlaminarIndex, _cases, _PlyField, laminate_state
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.study import Constraint

__all__ = ["SANDWICH_MODES", "SandwichIndex", "sandwich_constraints"]

SANDWICH_MODES = ("wrinkling", "dimpling", "crimping")


class SandwichIndex(_PlyField):
    """Index of one ``mode`` of :data:`SANDWICH_MODES` (module notes); ``knockdown`` ≤ 1: the share of the theoretical
    load that a real sandwich carries. ``last``: zone → (θ [degrees], wavelength) of the critical waves (cases,
    elements) of the last evaluation, for wrinkling."""

    def __init__(self, mode: str, knockdown: float = 1.0, cases: Sequence[int] | None = None,
                 zones: Sequence[int] | None = None) -> None:
        super().__init__(cases, zones)
        if mode not in SANDWICH_MODES:
            raise ValueError(f"mode: {' | '.join(SANDWICH_MODES)}, got {mode!r}")
        if not 0.0 < knockdown <= 1.0:
            raise ValueError("0 < knockdown <= 1 is required")
        self.mode, self.knockdown, self.name = mode, float(knockdown), f"{mode}_index"
        self.last: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def face_resultants(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        """Zone → membrane resultants (cases, elements, 2, 3) of the lower and the upper face at the centres of the
        elements, in the axes of the laminate."""
        model, state = laminate_state(ctx, "SandwichIndex")
        cases = _cases(ctx, self.cases)
        assert ctx.U is not None
        T = ctx.physics.temperatures(ctx.U.shape[1])
        e = torch.stack([model.shell.strains(ctx.U[:, c])[:, 0, :6] for c in cases])                  # (nc, ne, 6)
        out = {}
        for z in self._zones(model):
            zs, core = state.zones[z], model.layups[z].core
            if core is None:
                raise ValueError(f"{self.name}: zone {z} has no core; mark it with PlyMaterial(core=CoreData(...))")
            on = torch.from_numpy(np.flatnonzero(model.zone_of == z))
            top = torch.cumsum(zs.t, 0) - 0.5 * zs.t.sum()
            zm = top - 0.5 * zs.t
            eps = e[:, on, None, :3] + zm[:, None] * e[:, on, None, 3:]                               # (nc, ne, n, 3)
            if T is not None:
                if zs.alpha_bar is None:
                    raise ValueError("a temperature change needs the thermal expansion alpha of every ply material")
                eps = eps - ((T[0][cases][:, None] + T[1][cases][:, None] * zm)[..., None] * zs.alpha_bar)[:, None]
            n = torch.einsum("kij,cekj->ceki", zs.Qbar, eps) * zs.t[:, None]
            out[z] = torch.stack([n[:, :, :core].sum(2), n[:, :, core + 1:].sum(2)], 2)
        return out

    def _wrinkling(self, model: LaminateModel, z: int, zs: ZoneState, core: int, N: torch.Tensor) -> torch.Tensor:
        layer, t, Q = zs.layers[core], zs.t, zs.Qbar
        faces = [(*face_matrices(Q[s], t[s]), t[s].sum()) for s in (slice(0, core), slice(core + 1, None))]
        tc, phi = t[core], torch.deg2rad(zs.angles[core])
        tc0, phi0 = float(tc.detach()), float(phi.detach())
        m = wrinkling_index([tuple(v.detach().numpy() for v in f) for f in faces], N.detach().numpy(),
                            layer.material.stiffness, tc0, math.degrees(phi0))
        th, k = m.theta, 2.0 * np.pi / m.wavelength
        self.last[z] = (np.rad2deg(th), m.wavelength)
        sup = core_support(layer.material.stiffness)
        dx, dt = sup.slopes(k * tc0, th - phi0)
        kk = torch.from_numpy(k)
        terms = torch.from_numpy(sup.terms(k * tc0, th - phi0)) + torch.from_numpy(dx) * (kk * (tc - tc0)) - \
            torch.from_numpy(dt) * (phi - phi0)
        return wrinkling_value(kk, [bending_along(f[0], th) for f in faces],
                               [neutral_offset(f[1], f[2], th, i == 1) for i, f in enumerate(faces)],
                               [compression(N[:, :, i], th) for i in (0, 1)], terms, tc)

    def per_zone(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        model, state = laminate_state(ctx, "SandwichIndex")
        out = {}
        for z, N in self.face_resultants(ctx).items():
            zs, core = state.zones[z], model.layups[z].core
            assert core is not None
            data = zs.layers[core].material.core
            assert data is not None
            if self.mode == "wrinkling":
                v = self._wrinkling(model, z, zs, core, N)[..., None]
            elif self.mode == "dimpling":
                if data.cell is None:
                    raise ValueError(f"dimpling: the core of zone {z} has no cell size")
                parts = []
                for i, s in enumerate((slice(0, core), slice(core + 1, None))):
                    D, n = face_matrices(zs.Qbar[s], zs.t[s])[0], N[:, :, i]
                    _, th = dimpling_index(D.detach().numpy(), n.detach().numpy(), data.cell)
                    r = [compression(n, a).clamp_min(0.0) / bending_along(D, a) for a in (th, th + 0.5 * np.pi)]
                    parts.append((r[0] + r[1]) * data.cell ** 2 / 24.0)
                v = torch.stack(parts, -1)
            else:                                                       # the core carries hardly any membrane force
                v = crimping_index(state.C[z][6:, 6:], N.sum(2))[..., None]
            out[z] = v[..., None] / self.knockdown
        return out


def sandwich_constraints(model: LaminateModel, knockdown: Mapping[str, float] | None = None, upper: float = 1.0,
                         p: float = 20.0, adaptive: float | None = 0.5, cases: Sequence[int] | None = None,
                         zones: Sequence[int] | None = None) -> list[Constraint]:
    """``index ≤ upper`` for wrinkling, crimping, dimpling (cores with a cell size) and the shear strength of the core
    (cores with S13, S23), one constraint for every zone. ``knockdown``: mode → share of the theoretical load, default
    1: the theory of a perfect sandwich. Aggregation as in
    :func:`~toporlogy.optimization.laminate_responses.ply_constraints`."""
    share = dict(knockdown or {})
    if set(share) - set(SANDWICH_MODES):
        raise ValueError(f"knockdown: keys of {SANDWICH_MODES}, got {sorted(set(share) - set(SANDWICH_MODES))}")
    out = []
    for z in range(len(model.layups)) if zones is None else zones:
        k = model.layups[z].core
        if k is None or not (model.zone_of == z).any():
            continue
        data = model.layups[z].plies[k].material.core
        assert data is not None
        fields: list[tuple[str, _PlyField]] = [
            (m, SandwichIndex(m, share.get(m, 1.0), cases, [z])) for m in SANDWICH_MODES
            if m != "dimpling" or data.cell is not None]
        if data.S13 is not None:
            fields.append(("core shear", InterlaminarIndex(cases=cases, zones=[z], part="core")))
        for m, f in fields:
            name = f"zone {z} {m}"
            out.append(Constraint(Aggregated(f, "pmean", p, adaptive=adaptive, name=name), upper))
    if not out:
        raise ValueError("no zone has a core: mark it with PlyMaterial(core=CoreData(...))")
    return out
