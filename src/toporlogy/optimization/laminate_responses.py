"""What a laminated shell is judged by, as responses of a :class:`~toporlogy.optimization.study.Study` of
:mod:`toporlogy.optimization.laminate_design`.

* :class:`LaminateMass`;
* :class:`PlyIndex` - a local field: index of Tsai-Wu or Hashin at the bottom and the top of every ply at the centre of
  every element (:mod:`~toporlogy.optimization.laminate_failure`; 1 = first-ply failure, linear analysis);
* :class:`InterlaminarIndex` - a local field: √((τ₁₃/S₁₃)² + (τ₂₃/S₂₃)²) from the transverse shear stresses that follow
  from equilibrium (:mod:`~toporlogy.core.laminate_section`), at the bottom, the middle and the top of every ply;
* :class:`FrequencyRatio` - aggregate of (f_min/f_i)² over the lowest modes, ≤ 1 when all lie above f_min;
* :class:`BucklingRatio` - aggregate of λ_min/λ_i over the lowest modes and the load cases, ≤ 1 when no perfect elastic
  shell bifurcates below λ_min times the load. A bifurcation factor is not a collapse load;
* :class:`DisplacementRatio` - aggregate of |u_i|/limit over chosen degrees of freedom.

The two fields go into :class:`~toporlogy.optimization.local.Aggregated` (one smooth constraint) or into
:class:`~toporlogy.optimization.local.AugmentedLagrangian`. At the optimum of a laminate several plies are at their
limit in different modes, and one aggregate over all of them hides which. :func:`ply_constraints` therefore makes one
constraint for every zone, layer and mode (:class:`LayerIndex`), which is what MMA and GCMMA need to end in such a
corner (ST6b of ``docs/foundations/prereg/SD2_laminate_study.md``). The aggregates of the other responses are p-norms,
never below the largest entry.

**Eigenvalues.** The modes come from the eigensolver, the value and its derivative from the Rayleigh quotient of the
fixed modes. A p-norm is a symmetric function of the eigenvalues, so its derivative exists where eigenvalues coincide,
as long as all of them are among the modes that are taken.
"""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import torch

from toporlogy.core.laminate import in_plane_rotation
from toporlogy.core.laminate_section import equilibrium_shear, ply_stress_matrix, shear_flow
from toporlogy.optimization.aggregates import pnorm
from toporlogy.optimization.laminate_design import LaminateModel, LaminatePhysics, LaminateState
from toporlogy.optimization.laminate_failure import PLY_CRITERIA, failure_modes, mode_indices
from toporlogy.optimization.local import Aggregated, LocalField
from toporlogy.optimization.responses import EvalContext, Response
from toporlogy.optimization.study import Constraint

__all__ = ["laminate_state", "LaminateMass", "PlyIndex", "LayerIndex", "ply_constraints", "InterlaminarIndex",
           "FrequencyRatio", "BucklingRatio", "DisplacementRatio"]


def laminate_state(ctx: EvalContext, who: str = "this response") -> tuple[LaminateModel, LaminateState]:
    """Model and zones of the design of ``ctx``, computed once per evaluation."""
    if not isinstance(ctx.physics, LaminatePhysics):
        raise ValueError(f"{who} needs the physics LaminatePhysics, got {type(ctx.physics).__name__}")
    if "laminate" not in ctx.extra:
        ctx.extra["laminate"] = ctx.physics.model.state(ctx.E.reshape(-1))
    return ctx.physics.model, ctx.extra["laminate"]


def _cases(ctx: EvalContext, cases: Sequence[int] | None) -> list[int]:
    if ctx.U is None:
        raise ValueError("this response needs displacements")
    n = ctx.U.shape[1]
    out = list(range(n)) if cases is None else [int(c) for c in cases]
    if not out or min(out) < 0 or max(out) >= n:
        raise ValueError(f"load cases {out} of {n}")
    return out


class LaminateMass(Response):
    """Mass of the plies, ∫∫ρ dz dA, plus ``extra`` (a constant)."""

    name = "mass"

    def __init__(self, extra: float = 0.0) -> None:
        self.extra = float(extra)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        model, s = laminate_state(ctx, "LaminateMass")
        if s.I is None:
            raise ValueError("a mass needs the density rho of every ply material")
        return (s.I[:, 0] * torch.from_numpy(model.areas)).sum() + self.extra


class _PlyField(LocalField):
    needs = frozenset({"u"})

    def __init__(self, cases: Sequence[int] | None, zones: Sequence[int] | None) -> None:
        self.cases, self.zones = cases, None if zones is None else [int(z) for z in zones]

    def _zones(self, model: LaminateModel) -> list[int]:
        z = list(range(len(model.layups))) if self.zones is None else self.zones
        return [k for k in z if (model.zone_of == k).any()]

    def per_zone(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        """Zone → index (cases, elements of the zone, plies, places[, modes])."""
        raise NotImplementedError

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        return torch.cat([v.reshape(-1) for v in self.per_zone(ctx).values()])

    def table(self, ctx: EvalContext) -> dict[int, np.ndarray]:
        """Zone → largest index of every ply (n,) and, for a field with modes, of every mode (n, modes)."""
        with torch.no_grad():
            return {z: v.amax(dim=(0, 1, 3)).numpy() for z, v in self.per_zone(ctx).items()}


class PlyIndex(_PlyField):
    """Failure index at the bottom and top of the plies (module notes). ``criterion``: ``"hashin"`` or ``"tsai_wu"``;
    ``alpha``: share of the shear stress in Hashin's fibre tension; ``modes="max"``: the largest mode at every point,
    ``"all"``: every mode as an entry of its own. Layers without a strength are left out."""

    name = "ply_index"

    def __init__(self, criterion: str = "hashin", alpha: float = 1.0, modes: str = "max",
                 cases: Sequence[int] | None = None, zones: Sequence[int] | None = None) -> None:
        super().__init__(cases, zones)
        if criterion not in PLY_CRITERIA:
            raise ValueError(f"criterion: one of {PLY_CRITERIA}, got {criterion!r}")
        if modes not in ("max", "all"):
            raise ValueError(f"modes: max | all, got {modes!r}")
        self.criterion, self.alpha, self.modes = criterion, float(alpha), modes

    def mode_names(self, model: LaminateModel) -> tuple[str, ...]:
        s = next(x.material.strength for y in model.layups for x in y.listed if x.material.strength is not None)
        return tuple(m.name for m in failure_modes(self.criterion, s, self.alpha))

    def stresses(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        """Zone → [σ₁₁, σ₂₂, τ₁₂] (cases, elements, plies, 2, 3) at the centres of the elements."""
        model, state = laminate_state(ctx, "PlyIndex")
        cases = _cases(ctx, self.cases)
        assert ctx.U is not None
        T = ctx.physics.temperatures(ctx.U.shape[1])
        e = torch.stack([model.shell.strains(ctx.U[:, c])[:, 0, :6] for c in cases])                  # (nc, ne, 6)
        out = {}
        for z in self._zones(model):
            zs = state.zones[z]
            S = ply_stress_matrix(zs.Q, zs.angles, zs.t)                                              # (n, 2, 3, 6)
            s = torch.einsum("kpij,cej->cekpi", S, e[:, torch.from_numpy(np.flatnonzero(model.zone_of == z))])
            if T is not None:
                if zs.alpha_bar is None:
                    raise ValueError("a temperature change needs the thermal expansion alpha of every ply material")
                a = torch.tensor([x.material.alpha for x in zs.layers], dtype=zs.t.dtype)             # (n, 2)
                q = torch.einsum("kij,kj->ki", zs.Q[:, :, :2], a)
                top = torch.cumsum(zs.t, 0) - 0.5 * zs.t.sum()
                h = torch.stack([top - zs.t, top], -1)                                                # (n, 2)
                dT = T[0][cases][:, None, None] + T[1][cases][:, None, None] * h                      # (nc, n, 2)
                s = s - (dT[..., None] * q[:, None])[:, None]
            out[z] = s
        return out

    def per_zone(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        key = ("ply_index", id(self))
        if key not in ctx.extra:                                      # shared by all LayerIndex fields of this object
            ctx.extra[key] = self._per_zone(ctx)                      # type: ignore[index]
        out: dict[int, torch.Tensor] = ctx.extra[key]                 # type: ignore[index]
        return out

    def _per_zone(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        model, _ = laminate_state(ctx, "PlyIndex")
        out = {}
        for z, s in self.stresses(ctx).items():
            plies, parts = model.layups[z].plies, []
            for k, x in enumerate(plies):
                if x.material.strength is not None:
                    i = mode_indices(s[:, :, k], failure_modes(self.criterion, x.material.strength, self.alpha))
                    parts.append(i if self.modes == "all" else i.amax(-1))
            if parts:
                out[z] = torch.stack(parts, 2)
        if not out:
            raise ValueError("PlyIndex: no layer of these zones has a strength")
        return out


class LayerIndex(LocalField):
    """One ``mode`` of one layer of one zone of ``field``, a :class:`PlyIndex` with ``modes="all"``. In a symmetric
    lay-up the layer and its mirror image belong together."""

    needs = frozenset({"u"})

    def __init__(self, field: PlyIndex, zone: int, layer: int, mode: int, name: str) -> None:
        if field.modes != "all":
            raise ValueError('LayerIndex needs a PlyIndex with modes="all"')
        self.field, self.zone, self.layer, self.mode, self.name = field, int(zone), int(layer), int(mode), name

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        model, _ = laminate_state(ctx, "LayerIndex")
        y = model.layups[self.zone]
        n = len(y.plies)
        with_strength = [k for k in range(n) if y.plies[k].material.strength is not None]
        both = {self.layer, n - 1 - self.layer} if y.symmetric else {self.layer}
        at = [with_strength.index(k) for k in sorted(both)]
        return self.field.per_zone(ctx)[self.zone][:, :, at, :, self.mode].reshape(-1)


def ply_constraints(model: LaminateModel, criterion: str = "hashin", upper: float = 1.0, p: float = 20.0,
                    adaptive: float | None = 0.5, alpha: float = 1.0, cases: Sequence[int] | None = None,
                    zones: Sequence[int] | None = None) -> list[Constraint]:
    """``index ≤ upper`` for every zone, layer with a strength and mode of ``criterion``: the p-mean over the elements,
    the load cases and the two faces, tied to their largest value by the adaptive factor
    (:class:`~toporlogy.optimization.local.Aggregated`)."""
    field, out = PlyIndex(criterion, alpha, "all", cases, zones), []
    names = field.mode_names(model)
    for z in field._zones(model):
        for k, x in enumerate(model.layups[z].listed):
            if x.material.strength is None:
                continue
            for m, mode in enumerate(names):
                name = f"zone {z} layer {k} {mode}"
                r = Aggregated(LayerIndex(field, z, k, m, name), "pmean", p, adaptive=adaptive, name=name)
                out.append(Constraint(r, upper))
    return out


class InterlaminarIndex(_PlyField):
    """Index of the transverse shear stresses (module notes). ``S13``, ``S23``: strengths; by default S13 (or S12) and
    S23 of the strength of every layer, divided by its safety factor, and those of a core. A layer without strength
    needs them given. ``part``: ``"all"`` layers, only the ``"core"`` of a sandwich, or only its ``"faces"``."""

    name = "interlaminar_index"

    def __init__(self, S13: float | None = None, S23: float | None = None, cases: Sequence[int] | None = None,
                 zones: Sequence[int] | None = None, places: Sequence[float] = (-1.0, 0.0, 1.0),
                 part: str = "all") -> None:
        super().__init__(cases, zones)
        if (S13 is None) != (S23 is None) or any(v is not None and not v > 0 for v in (S13, S23)):
            raise ValueError("give both S13 > 0 and S23 > 0, or none")
        if part not in ("all", "core", "faces"):
            raise ValueError(f"part: all | core | faces, got {part!r}")
        self.S, self.places = None if S13 is None or S23 is None else (float(S13), float(S23)), tuple(places)
        self.part = part

    def stresses(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        """Zone → [τ₁₃, τ₂₃] (cases, elements, plies, places, 2) in ply axes."""
        model, state = laminate_state(ctx, "InterlaminarIndex")
        cases, sh = _cases(ctx, self.cases), model.shell
        assert ctx.U is not None
        grad = [sh.strain_gradients(ctx.U[:, c]) for c in cases]
        gx, gy = (torch.stack([g[i] for g in grad]) for i in (0, 1))                                  # (nc, ne, 6)
        gam = torch.stack([sh.strains(ctx.U[:, c])[:, 0, 6:] for c in cases])
        out = {}
        for z in self._zones(model):
            zs, on = state.zones[z], torch.from_numpy(np.flatnonzero(model.zone_of == z))
            x, y = gx[:, on], gy[:, on]
            tau = equilibrium_shear(zs.Qbar, zs.t, x, y, self.places)
            C = state.C[z]
            mx, my = (torch.einsum("ij,cej->cei", C[3:6, :6], g) for g in (x, y))
            left = torch.einsum("ij,cej->cei", C[6:, 6:], gam[:, on]) - \
                torch.stack([mx[..., 0] + my[..., 2], mx[..., 2] + my[..., 1]], -1)
            flow = shear_flow(zs.Qbar, zs.t)
            tau = tau + torch.einsum("kpij,cej->cekpi", torch.stack([flow.at(v) for v in self.places], 1), left)
            out[z] = torch.einsum("kji,cekpj->cekpi", in_plane_rotation(zs.angles), tau)
        return out

    def per_zone(self, ctx: EvalContext) -> dict[int, torch.Tensor]:
        model, _ = laminate_state(ctx, "InterlaminarIndex")
        out = {}
        for z, tau in self.stresses(ctx).items():
            S, on, core = [], [], model.layups[z].core
            if self.part != "all" and core is None:
                raise ValueError(f"InterlaminarIndex(part={self.part!r}): zone {z} has no core")
            for k, x in enumerate(model.layups[z].plies):
                if self.part != "all" and (k == core) != (self.part == "core"):
                    continue
                on.append(k)
                if self.S is not None:
                    S.append(self.S)
                elif x.material.core is not None and x.material.core.S13 and x.material.core.S23:
                    S.append((x.material.core.S13, x.material.core.S23))
                elif x.material.strength is None:
                    raise ValueError(f"InterlaminarIndex: layer material {x.material.name!r} has no strength; give S13 "
                                     "and S23")
                else:
                    a = x.material.strength.allowables()
                    S.append((a["S13"], a["S23"]))
            r = tau[:, :, on] / torch.tensor(S, dtype=tau.dtype)[:, None]
            out[z] = torch.sqrt((r * r).sum(-1) + 1e-12)
        return out


class FrequencyRatio(Response):
    """p-norm of (f_min/f_i)² over the ``n_modes`` lowest frequencies [cycles per unit time]. ``last``: the frequencies
    of the last evaluation."""

    name = "frequency_ratio"

    def __init__(self, f_min: float, n_modes: int = 6, p: float = 8.0) -> None:
        if not f_min > 0 or n_modes < 1 or not p >= 1:
            raise ValueError("f_min > 0, n_modes >= 1 and p >= 1 are required")
        self.f_min, self.n_modes, self.p = float(f_min), int(n_modes), float(p)
        self.last = np.zeros(0)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        model, s = laminate_state(ctx, "FrequencyRatio")
        if s.I is None:
            raise ValueError("frequencies need the density rho of every ply material")
        C, I = model.elements(s.C), model.elements(s.I)
        w, phi = model.shell.modes(self.n_modes, C=C.detach().numpy(), I=I.detach().numpy())
        self.last = w / (2.0 * np.pi)
        if not w[0] > 0:
            raise ValueError("the shell has a rigid motion: a lowest frequency needs supports")
        lam = model.shell.stiffness_form(C, phi) / model.shell.mass_form(I, phi)
        return pnorm((2.0 * np.pi * self.f_min) ** 2 / lam, self.p)


class BucklingRatio(Response):
    """p-norm of λ_min/λ_i over the ``n_modes`` smallest positive load factors of every load case in ``cases``. The
    whole load of a case is multiplied by λ, its temperature change included. ``last``: the factors of the last
    evaluation, one array per case. 0 for a load that does not buckle the shell."""

    name = "buckling_ratio"
    needs = frozenset({"u"})

    def __init__(self, factor: float = 1.0, n_modes: int = 4, p: float = 8.0,
                 cases: Sequence[int] | None = None) -> None:
        if not factor > 0 or n_modes < 1 or not p >= 1:
            raise ValueError("factor > 0, n_modes >= 1 and p >= 1 are required")
        self.factor, self.n_modes, self.p, self.cases = float(factor), int(n_modes), float(p), cases
        self.last: list[np.ndarray] = []

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        model, s = laminate_state(ctx, "BucklingRatio")
        cases, sh, C = _cases(ctx, self.cases), model.shell, model.elements(s.C)
        assert ctx.U is not None
        T, mu = ctx.physics.temperatures(ctx.U.shape[1]), []
        self.last = []
        for c in cases:
            N = torch.einsum("eij,eqj->eqi", C[:, :3], sh.strains(ctx.U[:, c], "gauss"))
            if T is not None and s.rT is not None:
                N = N - model.elements(s.rT[:, :3] @ torch.stack([T[0][c], T[1][c]]))[:, None]
            lam, phi = sh.buckling(N=N.detach().numpy(), k=self.n_modes, C=C.detach().numpy())
            self.last.append(lam)
            if lam.size:
                mu.append(-sh.geometric_form(N, phi) / sh.stiffness_form(C, phi))
        if not mu:
            return 0.0 * ctx.E.sum()
        return pnorm(self.factor * torch.cat(mu).clamp_min(0.0), self.p)


class DisplacementRatio(Response):
    """p-norm of |u_i|/``limit`` over the degrees of freedom ``dofs`` (6 per node) and the load cases."""

    name = "displacement_ratio"
    needs = frozenset({"u"})

    def __init__(self, dofs: Any, limit: float, p: float = 8.0, cases: Sequence[int] | None = None) -> None:
        self.dofs = np.atleast_1d(np.asarray(dofs, np.int64))
        if not limit > 0 or not self.dofs.size or not p >= 1:
            raise ValueError("limit > 0, p >= 1 and at least one degree of freedom are required")
        self.limit, self.p, self.cases = float(limit), float(p), cases

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        cases = _cases(ctx, self.cases)
        assert ctx.U is not None
        u = ctx.U[torch.from_numpy(self.dofs)][:, cases] / self.limit
        return pnorm(torch.sqrt(u * u + 1e-24), self.p)
