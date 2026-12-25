"""Design for a number of cycles: the damage of a programme of load blocks as a local stress index.

A block repeats one load case: stresses (m + a sin)·σ_c with the amplitude factor a, the mean factor m and n cycles.
Its fully reversed tension with the same effect has the amplitude ::

    s = [a σ_vM/√3 + α(a|I₁| + m I₁)/3]/q,      α = 3q − √3,     q = torsion limit / tension limit

(Crossland's criterion written as an amplitude; q = 1/√3 is von Mises without an effect of the mean stress). With the
S–N line N = N₀(σ_N/s)^k for amplitudes, σ_N the strength at N₀ cycles, Miner's sum over the blocks is ::

    D = Σ_b n_b/N_b = index^k,      index = (Σ_b (n_b/N₀)(s_b/σ_N)^k)^{1/k}.

The index is a stress over a stress: it grows with the load to the first power, whatever k is, so that an optimiser can
work with it, and "index ≤ 1" says exactly "D ≤ 1". A life of L programmes asks for index ≤ L^{−1/k}. It is relaxed and
gathered over the elements like every other stress index (:class:`~toporlogy.optimization.stress.VonMises`).

**Smooth?** D is a smooth function of the stresses where they are not zero; |I₁| has a corner at zero, rounded here. A
rainflow count of a history would not be: when the design changes, two cycles can join to one, and the count has a jump
in its derivative (not in its value). Blocks avoid that, and they cannot describe loads that act together out of phase.

**Limits.** Proportional loading in each block, one after the other and without an effect of the order (Miner); no
endurance limit; stress at the element centres of a finished design, not at a notch that the mesh does not show.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import torch

from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.stress import VonMises, centroid_stress

__all__ = ["FatigueIndex"]


class FatigueIndex(VonMises):
    """Field of D^{1/k} (module notes), one column. ``blocks``: mappings with ``cycles`` and ``amplitude``, ``mean``
    (0), ``case`` (0); ``strength`` σ_N: amplitude in fully reversed tension at ``life`` N₀ cycles; ``k``: exponent of
    the S–N line; ``torsion_ratio`` q in [1/√3, 1). Other arguments as
    :class:`~toporlogy.optimization.stress.VonMises`."""

    name = "fatigue"

    def __init__(self, domain: Any, blocks: Sequence[Mapping[str, Any]], strength: float, k: float, life: float,
                 torsion_ratio: float = 1.0 / math.sqrt(3.0), nu: float = 0.3, E0: float | None = None,
                 q: float = 0.5, exclude: Any = None, eps: float = 1e-6) -> None:
        super().__init__(domain, strength, nu=nu, E0=E0, form="ratio", q=q, exclude=exclude, eps=eps)
        if not blocks:
            raise ValueError("at least one block of cycles is required")
        rows = []
        for b in blocks:
            if set(b) - {"case", "amplitude", "mean", "cycles"} or "cycles" not in b or "amplitude" not in b:
                raise ValueError("a block has amplitude and cycles, and may have mean and case")
            rows.append((int(b.get("case", 0)), float(b["amplitude"]), float(b.get("mean", 0.0)), float(b["cycles"])))
        if any(r[0] < 0 or not r[1] > 0.0 or not r[3] > 0.0 or not math.isfinite(sum(r)) for r in rows):
            raise ValueError("amplitudes and cycles must be > 0 and cases >= 0")
        if not (k > 1.0 and life > 0.0) or not 1.0 / math.sqrt(3.0) - 1e-9 <= torsion_ratio < 1.0:
            raise ValueError("k > 1, life > 0 and 1/sqrt(3) <= torsion_ratio < 1 are required")
        self.blocks, self.k, self.life, self.ratio = rows, float(k), float(life), float(torsion_ratio)
        self.n_values = 1

    def amplitudes(self, ctx: EvalContext) -> torch.Tensor:
        """(elements, blocks): amplitudes s of the solid material, over the strength."""
        if ctx.U is None:
            raise ValueError("FatigueIndex needs U")
        if getattr(ctx.physics, "solid_stress_offset", None) is not None:
            raise ValueError("fatigue scales the stress of a load case; a thermal stress does not follow its amplitude")
        if max(b[0] for b in self.blocks) >= ctx.U.shape[1]:
            raise ValueError(f"a block names load case {max(b[0] for b in self.blocks)}, there are {ctx.U.shape[1]}")
        s = centroid_stress(self.domain, ctx.U, self.nu, self._modulus(ctx), self.elements)
        V, floor = torch.as_tensor(self._V, dtype=s.dtype), (self.eps * self.sigma_lim) ** 2
        vm = torch.sqrt(torch.einsum("evc,vw,ewc->ec", s, V, s) + floor)
        first = s[:, :self.domain.dim].sum(dim=1)
        alpha = 3.0 * self.ratio - math.sqrt(3.0)
        out = []
        for case, a, mean, _ in self.blocks:
            p = (a * torch.sqrt(first[:, case] ** 2 + floor) + mean * first[:, case]) / 3.0
            out.append((a * vm[:, case] / math.sqrt(3.0) + alpha * p) / self.ratio)
        return torch.clamp(torch.stack(out, dim=1), min=self.eps * self.sigma_lim) / self.sigma_lim

    def solid_ratio(self, ctx: EvalContext) -> torch.Tensor:
        n = torch.as_tensor([b[3] / self.life for b in self.blocks], dtype=torch.float64)
        r = self.amplitudes(ctx)
        top = r.detach().max(dim=1, keepdim=True).values                                       # no overflow for large k
        return top * ((n * (r / top) ** self.k).sum(dim=1, keepdim=True)) ** (1.0 / self.k)

    def weights(self, ctx: EvalContext) -> torch.Tensor:
        return torch.as_tensor(self.domain.frac.ravel()[self.elements], dtype=ctx.xphys.dtype)[:, None]

    def programmes(self, index: float | np.ndarray) -> float | np.ndarray:
        """How often the programme of blocks can be repeated until D = 1, from the ``index`` of one."""
        x = np.maximum(np.asarray(index, float), 1e-300) ** (-self.k)
        return float(x) if x.ndim == 0 else np.asarray(x)
