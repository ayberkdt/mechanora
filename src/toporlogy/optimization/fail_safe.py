"""Fail-safe design: how much compliance is left when any one patch of the structure is lost.

A minimum-compliance design is a truss-like structure in which every bar is needed: losing one bar can make it a
mechanism. The local damage model of Jansen, Lombaert, Schevenels & Sigmund (2014) removes a square (cube) patch of
material at every position in turn and minimises the worst compliance. Zhou & Fleury (2016) use patches that do not
overlap: far fewer damage cases for similar designs. Only the records and abstracts of both papers were seen; the
formulas below are written from first principles.

Damage case d with the patch P_d::

    E_e^(d) = (1 − ℓ) E_e + ℓ E_floor   for e in P_d,        E_e otherwise          (ℓ = loss, 1 = the patch is gone)
    c_d     = Σ_c w_c F_cᵀ U_c^(d),     K(E^(d)) U^(d) = F
    J       = aggregate_d c_d            (p-norm: an upper bound of the maximum; or ks, max, …)

Compliance is self-adjoint, so ∂c_d/∂E_e = −(1 − ℓ [e ∈ P_d]) Σ_c w_c u_eᵀ k u_e needs no further solve. One
evaluation costs one factorisation per damage case and nothing else; U^(d) is not stored, only one row of element
energies per case.

A patch is left out when a protected node (loaded nodes always; supported nodes with ``protect_supports``) would lose
all its elements: the load would act on nothing. Patches without design material (only frozen or outside cells) are
left out as well. :attr:`DamagePatches.skipped` counts them, so a structure is never reported as safe against a loss
that was not tried.

What this does not cover: damage of supports or loads, dynamic effects of the failure, stress in the damaged state,
several patches lost at once.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import torch

from toporlogy.core.domain import Domain
from toporlogy.optimization.aggregates import AGGREGATES, aggregate
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.references import cite

__all__ = ["DamagePatches", "damage_patches", "damage_scan", "FailSafeCompliance"]


@dataclass(frozen=True)
class DamagePatches:
    """``elements[d]``: active-element numbers (0 … n_active − 1) of damage case d; ``corners[d]``: its first cell."""

    size: tuple[int, ...]
    stride: tuple[int, ...]
    corners: np.ndarray
    elements: tuple[np.ndarray, ...]
    skipped: int = 0
    n_active: int = 0

    def __len__(self) -> int:
        return len(self.elements)

    @property
    def covered(self) -> np.ndarray:
        """(n_active,) bool: elements lost in at least one damage case."""
        m = np.zeros(self.n_active, bool)
        for e in self.elements:
            m[e] = True
        return m


def _starts(n: int, size: int, stride: int) -> list[int]:
    """Patch positions along one axis; the last one is moved back so that the end is covered."""
    s = list(range(0, n - size + 1, stride))
    return s if s[-1] == n - size else [*s, n - size]


def damage_patches(domain: Domain, size: int | Sequence[int], stride: int | Sequence[int] | None = None,
                   protect: Sequence[int] | np.ndarray = ()) -> DamagePatches:
    """Patches of ``size`` elements per axis every ``stride`` elements (None = ``size``: no overlap apart from the last
    row). ``protect``: node numbers that must keep at least one element."""
    def per_axis(v: int | Sequence[int], what: str) -> tuple[int, ...]:
        t = (int(v),) * domain.dim if np.ndim(v) == 0 else tuple(int(k) for k in v)  # type: ignore[arg-type,union-attr]
        if len(t) != domain.dim or min(t) < 1:
            raise ValueError(f"{what}: one positive integer or one per axis ({domain.dim}), got {v}")
        return t
    sz = per_axis(size, "size")
    st = sz if stride is None else per_axis(stride, "stride")
    if any(s > n for s, n in zip(sz, domain.shape, strict=True)):
        raise ValueError(f"size {sz} is larger than the domain {tuple(domain.shape)}")
    if any(b > a for a, b in zip(sz, st, strict=True)):
        raise ValueError(f"stride {st} is larger than size {sz}: cells between the patches would never be lost")
    active = np.asarray(domain.active_elements)
    number = np.full(domain.ne, -1)
    number[active] = np.arange(len(active))
    grid = number.reshape(domain.shape)
    free = ~np.asarray(domain.keep, bool)
    nodes = np.asarray(domain.edof)[active][:, ::domain.dim] // domain.dim               # nodes of the active elements
    prot = np.unique(np.asarray(protect, int))
    total = np.bincount(nodes.ravel(), minlength=domain.nn)
    corners, elements, skipped = [], [], 0
    for idx in np.ndindex(*(len(_starts(n, s, t)) for n, s, t in zip(domain.shape, sz, st, strict=True))):
        c = tuple(_starts(n, s, t)[i] for i, n, s, t in zip(idx, domain.shape, sz, st, strict=True))
        box = tuple(slice(a, a + s) for a, s in zip(c, sz, strict=True))
        e = grid[box][free[box]]
        e = e[e >= 0]
        if not len(e):
            continue                                                                    # nothing to lose here
        lost = np.bincount(nodes[e].ravel(), minlength=domain.nn)
        if prot.size and np.any((lost[prot] > 0) & (lost[prot] == total[prot])):
            skipped += 1
            continue
        corners.append(c)
        elements.append(np.sort(e))
    if not elements:
        raise ValueError("no damage case is left: every patch holds a protected node or no design material")
    return DamagePatches(sz, st, np.asarray(corners), tuple(elements), skipped, len(active))


def _weights(w: Any, n: int) -> np.ndarray:
    v = np.ones(n) if w is None else np.asarray(w, float).reshape(-1)
    if v.size != n:
        raise ValueError(f"{v.size} weights for {n} load cases")
    return v


def damage_scan(physics: Any, E_active: np.ndarray, F: np.ndarray, patches: DamagePatches, *, loss: float = 1.0,
                E_floor: float = 1e-9, weights: Any = None, gradient: bool = False) -> dict[str, np.ndarray]:
    """Compliance of the intact structure (``intact``) and of every damage case (``compliance``); with ``gradient``
    also ∂c_d/∂E_active (``gradient``, n_damage × n_active)."""
    if not 0.0 <= loss <= 1.0 or not E_floor > 0:
        raise ValueError("0 <= loss <= 1 and E_floor > 0 are required")
    E = np.asarray(E_active, float)
    F2 = np.asarray(F, float)
    F2 = F2[:, None] if F2.ndim == 1 else F2
    w = _weights(weights, F2.shape[1])
    c = np.empty(len(patches))
    G = np.empty((len(patches), E.size)) if gradient else np.empty((0, E.size))
    for d, e in enumerate(patches.elements):
        Ed = E.copy()
        Ed[e] = (1.0 - loss) * E[e] + loss * E_floor
        U = physics.solve_numpy(Ed, F2)
        c[d] = (F2 * U).sum(axis=0) @ w
        if gradient:
            G[d] = -physics.geom * (physics.element_energy(U) @ w)
            G[d, e] *= 1.0 - loss
    out = {"compliance": c, "gradient": G}
    if not gradient:
        out["intact"] = np.asarray((F2 * physics.solve_numpy(E, F2)).sum(axis=0) @ w)
    return out


class _Damaged(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, E_active: torch.Tensor, physics: Any, F: np.ndarray, patches: DamagePatches,
                kw: dict[str, Any]) -> torch.Tensor:
        r = damage_scan(physics, E_active.detach().cpu().numpy(), F, patches, gradient=True, **kw)
        ctx.G, ctx.like = r["gradient"], (E_active.device, E_active.dtype)
        return torch.from_numpy(r["compliance"]).to(E_active.device)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[Any, None, None, None, None]:
        dev, dt = ctx.like
        return torch.from_numpy(g.detach().cpu().numpy() @ ctx.G).to(device=dev, dtype=dt), None, None, None, None


@dataclass
class FailSafeCompliance(Response):
    """Aggregate of the compliances after the loss of each patch (module notes). ``kind``: an aggregate of
    :mod:`toporlogy.optimization.aggregates` or ``"max"``; ``scale`` divides the compliances before a ``ks``."""

    patches: DamagePatches
    loss: float = 1.0
    E_floor: float = 1e-9
    kind: str = "pnorm"
    parameter: float | None = 12.0
    weights: Any = None
    scale: float = 1.0
    name: str = "fail_safe_compliance"
    needs: frozenset[str] = field(default_factory=frozenset)
    meaning: Meaning = Meaning("energy")

    def __post_init__(self) -> None:
        if self.kind != "max" and self.kind not in AGGREGATES:
            raise ValueError(f"aggregate: one of {('max', *AGGREGATES)}")
        if not self.scale > 0:
            raise ValueError("scale > 0")
        if self.kind == "max":
            self.meaning = Meaning("energy", "kinks", "where the loss of another patch is as bad")

    def per_damage(self, ctx: EvalContext) -> torch.Tensor:
        """Compliance of every damage case (differentiable)."""
        ph = ctx.physics
        if ctx.F is None or not all(hasattr(ph, a) for a in ("solve_numpy", "element_energy", "geom")):
            raise ValueError("fail_safe_compliance needs the static physics elasticity or tensor_elasticity and loads")
        act = torch.as_tensor(ctx.domain.active_elements, dtype=torch.long, device=ctx.E.device)
        kw = {"loss": self.loss, "E_floor": self.E_floor, "weights": self.weights}
        return _Damaged.apply(ctx.E.reshape(-1)[act], ph, ctx.F, self.patches, kw)

    @cite("jansen_2014", note="local damage model: a patch lost at every position, worst compliance minimised; "
                              "record and abstract, text not read")
    @cite("zhou_fleury_2016", note="patches without overlap; record and abstract, text not read")
    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        return self.scale * aggregate(self.per_damage(ctx) / self.scale, self.kind, self.parameter)
