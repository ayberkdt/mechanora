"""Design of the cell of a periodic structure for a gap between two bands of waves, as a Study response.

The whole box of the study is the cell (:mod:`toporlogy.fem.bloch`); no state of the study is needed. With ω_j(φ) the
waves of the present design at a few phases φ, ::

    a = (Σ_{φ, j ≤ n} ω_j(φ)^p)^{1/p},     b = (Σ_{φ, n < j ≤ n + m} ω_j(φ)^{−p})^{−1/p},     value = 2(b − a)/(b + a).

a is not below the largest frequency of the lower bands at these phases and b not above the smallest of the upper ones,
so that the value is not larger than the gap between them; it is a smooth function of the design also where bands meet,
because it does not know their order within the two groups. The unit of the frequency drops out.

The phases of the design are samples. What a finished design has for all waves is another question, which
:meth:`~toporlogy.fem.bloch.PeriodicCell.gap` answers with a proof. The corners and edges of the irreducible zone
(``edges``) are where the extrema usually lie in a cell with the symmetry of its lattice, and only there.

**Start.** A uniform cell has no gap and, by symmetry, no derivative that leads to one: begin with something in the
middle. **Two solids** need the ratio of their densities (``density_ratio``) and moduli (the interpolation of the
study). **Holes**: the waves of the void have to lie above the bands that matter. With ``density_ratio`` equal to
``emin_ratio`` they are as fast as in the solid, which is enough for holes smaller than the wavelength; a smaller ratio
is safer and makes the proof longer.
"""
from __future__ import annotations

from typing import Any

import numpy as np
import torch

from toporlogy.core.domain import require_grid
from toporlogy.fem.bloch import Bands, PeriodicCell
from toporlogy.optimization.responses import EvalContext, Response
from toporlogy.references import cite

__all__ = ["RelativeBandGap", "edges"]


def edges(dim: int, per: int = 4) -> np.ndarray:
    """Phases (q, dim) along the edges of the irreducible zone of a square (Γ X M Γ) or cubic lattice (Γ X M R Γ and
    X R), ``per`` steps an edge; Γ itself is left out of the repeated corners."""
    c = np.pi * np.array([[0, 0], [1, 0], [1, 1], [0, 0]] if dim == 2 else
                         [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1], [0, 0, 0]], float)
    pts = [a + (b - a) * t for a, b in zip(c[:-1], c[1:], strict=True) for t in np.arange(per) / per]
    if dim == 3:
        pts += [np.pi * np.array([1.0, t, t]) for t in np.arange(1, per) / per]
    return np.stack(pts)


class _Bands(torch.autograd.Function):
    """(E, ρ) of the elements → ω (phases, bands)."""

    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, rho: torch.Tensor, owner: Any) -> torch.Tensor:
        cell = owner.cell.with_fields(*(v.detach().cpu().double().numpy() for v in (E, rho)))
        found = [cell.bands(p, owner.total, owner.last[i]) for i, p in enumerate(owner.phases)]
        owner.last = found
        ctx.cell, ctx.found, ctx.total = cell, found, owner.total
        ctx.kind = E.dtype, E.device
        return torch.as_tensor(np.stack([f.omega[:owner.total] for f in found]), dtype=E.dtype, device=E.device)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> Any:
        G, cell = g.detach().cpu().double().numpy(), ctx.cell
        dE, dr = np.zeros(len(cell.cells)), np.zeros(len(cell.cells))
        for f, row in zip(ctx.found, G, strict=True):
            w = f.omega[:ctx.total]
            k, m = cell.energies(f, np.where(w > 0.0, row / np.where(w > 0.0, 2.0 * w, 1.0), 0.0))
            dE, dr = dE + k, dr - m
        dtype, device = ctx.kind
        return *(torch.as_tensor(v, dtype=dtype, device=device) for v in (dE, dr)), None


class RelativeBandGap(Response):
    """Lower bound of the relative gap between band ``n`` and the next at the ``phases`` (q, m) (module notes; default
    :func:`edges`), to be maximised. ``density``: module x̄ → ρ on the element grid; ``upper``: bands above the gap that
    take part; ``p``: exponent; ``D``: elasticity of modulus one."""

    needs: frozenset[str] = frozenset()
    name = "band_gap"

    @cite("sigmund_jensen_2003", note="the aim; the smooth form is another one")
    def __init__(self, domain: Any, n: int, density: Any, nu: float = 0.3, phases: Any = None, upper: int = 3,
                 p: float = 100.0, D: np.ndarray | None = None) -> None:
        require_grid(domain, "RelativeBandGap")
        if n < 1 or upper < 1 or not p >= 1.0:
            raise ValueError("n >= 1, upper >= 1 and p >= 1 are required")
        self.n, self.total, self.p, self.density = int(n), int(n) + int(upper), float(p), density
        self.phases = edges(domain.dim) if phases is None else np.atleast_2d(np.asarray(phases, float))
        ones = np.ones(domain.n_active)
        self.cell = PeriodicCell.from_grid(domain, ones, ones, nu, D)
        if self.phases.shape[1] != len(self.cell.lattice):
            raise ValueError(f"a phase has {len(self.cell.lattice)} components")
        self.last: list[Bands | None] = [None] * len(self.phases)

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        act = torch.as_tensor(ctx.domain.active_elements, dtype=torch.long, device=ctx.E.device)
        w = _Bands.apply(ctx.E.reshape(-1)[act], self.density(ctx.xphys).reshape(-1)[act], self)
        low, high = w[:, :self.n], w[:, self.n:]
        a, b = low.detach().max(), high.detach().min()                                      # no overflow; they drop out
        top = a * ((low / a) ** self.p).sum() ** (1.0 / self.p)
        bottom = b * ((b / high) ** self.p).sum() ** (-1.0 / self.p)
        out: torch.Tensor = 2.0 * (bottom - top) / (bottom + top)
        return out
