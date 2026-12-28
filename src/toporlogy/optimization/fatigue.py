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

**Between two states.** A block can also go to and fro between two load cases, ``between: [i, j]``, or between a load
case and the cold part without loads, ``[null, j]``: the amplitude is that of (σ_j − σ_i)/2, the mean stress that of
(σ_i + σ_j)/2. So a part that is heated and cools down again can be asked for its number of starts: its thermal stress
is part of the state. With two times of a warming part as the two cases the stress of the way up counts, too.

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

from toporlogy.optimization.responses import EvalContext, Meaning
from toporlogy.optimization.stress import VonMises, centroid_stress, von_mises_matrix

__all__ = ["FatigueIndex", "FatigueBlocks"]


class FatigueBlocks:
    """A programme of blocks and what it does with the stress of the load cases (module notes). ``blocks``: mappings
    with ``cycles`` and ``amplitude``, ``mean`` (0), ``case`` (0), or with ``cycles`` and ``between``: two load cases,
    None for the part at rest; ``strength`` σ_N: amplitude in fully reversed tension at ``life`` N₀ cycles; ``k``:
    exponent of the S–N line; ``torsion_ratio`` q in [1/√3, 1). ``eps``: over the strength, where the square roots are
    rounded off."""

    def __init__(self, blocks: Sequence[Mapping[str, Any]], strength: float, k: float, life: float,
                 torsion_ratio: float = 1.0 / math.sqrt(3.0), eps: float = 1e-6) -> None:
        if not blocks:
            raise ValueError("at least one block of cycles is required")
        rows: list[tuple[int, float, float, float]] = []
        self.pairs: list[tuple[int | None, int | None] | None] = []                  # of the blocks between two states
        for b in blocks:
            if "between" in b:
                if set(b) != {"between", "cycles"} or len(b["between"]) != 2 or b["between"][0] == b["between"][1]:
                    raise ValueError("a block between two states has cycles and between: [case, case], two "
                                     "different ones, null for the part at rest")
                i, j = (None if v is None else int(v) for v in b["between"])
                self.pairs.append((i, j))
                rows.append((max(-1 if v is None else v for v in (i, j)), 1.0, 0.0, float(b["cycles"])))
                if min(0 if v is None else v for v in (i, j)) < 0:
                    raise ValueError("amplitudes and cycles must be > 0 and cases >= 0")
                continue
            if set(b) - {"case", "amplitude", "mean", "cycles"} or "cycles" not in b or "amplitude" not in b:
                raise ValueError("a block has amplitude and cycles, and may have mean and case; or it has between "
                                 "and cycles")
            self.pairs.append(None)
            rows.append((int(b.get("case", 0)), float(b["amplitude"]), float(b.get("mean", 0.0)), float(b["cycles"])))
        if any(r[0] < 0 or not r[1] > 0.0 or not r[3] > 0.0 or not math.isfinite(sum(r)) for r in rows):
            raise ValueError("amplitudes and cycles must be > 0 and cases >= 0")
        if not (k > 1.0 and life > 0.0) or not 1.0 / math.sqrt(3.0) - 1e-9 <= torsion_ratio < 1.0:
            raise ValueError("k > 1, life > 0 and 1/sqrt(3) <= torsion_ratio < 1 are required")
        if not strength > 0.0:
            raise ValueError("strength > 0 is required")
        self.blocks, self.k, self.life, self.ratio = rows, float(k), float(life), float(torsion_ratio)
        self.strength, self.eps = float(strength), float(eps)

    @property
    def highest_case(self) -> int:
        return max(b[0] for b in self.blocks)

    def amplitudes(self, s: torch.Tensor) -> torch.Tensor:
        """(places, blocks): amplitudes over the strength for the stresses ``s`` (places, 3 or 6, cases) of plane stress
        or space."""
        if self.highest_case >= s.shape[2]:
            raise ValueError(f"a block names load case {self.highest_case}, there are {s.shape[2]}")
        dim = 2 if s.shape[1] == 3 else 3
        V = torch.as_tensor(von_mises_matrix(dim), dtype=s.dtype, device=s.device)
        floor = (self.eps * self.strength) ** 2
        vm = torch.sqrt(torch.einsum("evc,vw,ewc->ec", s, V, s) + floor)
        first = s[:, :dim].sum(dim=1)
        alpha = 3.0 * self.ratio - math.sqrt(3.0)
        out = []
        for (case, a, mean, _), pair in zip(self.blocks, self.pairs, strict=True):
            if pair is not None:
                lo, hi = (torch.zeros_like(s[:, :, 0]) if c is None else s[:, :, c] for c in pair)
                d, m1 = (hi - lo) / 2.0, (hi + lo)[:, :dim].sum(dim=1) / 2.0
                of = torch.sqrt(torch.einsum("ev,vw,ew->e", d, V, d) + floor)
                p = (torch.sqrt(d[:, :dim].sum(dim=1) ** 2 + floor) + m1) / 3.0
                out.append((of / math.sqrt(3.0) + alpha * p) / self.ratio)
                continue
            p = (a * torch.sqrt(first[:, case] ** 2 + floor) + mean * first[:, case]) / 3.0
            out.append((a * vm[:, case] / math.sqrt(3.0) + alpha * p) / self.ratio)
        return torch.clamp(torch.stack(out, dim=1), min=self.eps * self.strength) / self.strength

    def index(self, s: torch.Tensor) -> torch.Tensor:
        """(places, 1): D^{1/k} of one programme."""
        n = torch.as_tensor([b[3] / self.life for b in self.blocks], dtype=torch.float64)
        r = self.amplitudes(s)
        top = r.detach().max(dim=1, keepdim=True).values                                       # no overflow for large k
        return top * ((n * (r / top) ** self.k).sum(dim=1, keepdim=True)) ** (1.0 / self.k)

    def programmes(self, index: float | np.ndarray) -> float | np.ndarray:
        """How often the programme of blocks can be repeated until D = 1, from the ``index`` of one."""
        x = np.maximum(np.asarray(index, float), 1e-300) ** (-self.k)
        return float(x) if x.ndim == 0 else np.asarray(x)


class FatigueIndex(VonMises):
    """Field of D^{1/k} (module notes) on the grid, one column; on a general mesh:
    :class:`~toporlogy.optimization.mesh_responses.MeshFatigueIndex`. ``blocks`` to ``torsion_ratio``: as for
    :class:`FatigueBlocks`, other arguments as for :class:`~toporlogy.optimization.stress.VonMises`."""

    name = "fatigue"
    meaning = Meaning("1", assumes=("miner", "proportional_blocks"))

    def __init__(self, domain: Any, blocks: Sequence[Mapping[str, Any]], strength: float, k: float, life: float,
                 torsion_ratio: float = 1.0 / math.sqrt(3.0), nu: float = 0.3, E0: float | None = None,
                 q: float = 0.5, exclude: Any = None, eps: float = 1e-6) -> None:
        super().__init__(domain, strength, nu=nu, E0=E0, form="ratio", q=q, exclude=exclude, eps=eps)
        self.programme = FatigueBlocks(blocks, strength, k, life, torsion_ratio, eps)
        self.blocks, self.pairs, self.k, self.life, self.ratio = (
            self.programme.blocks, self.programme.pairs, self.programme.k, self.programme.life, self.programme.ratio)
        self.n_values = 1

    def _stresses(self, ctx: EvalContext) -> torch.Tensor:
        if ctx.U is None:
            raise ValueError("FatigueIndex needs U")
        own = getattr(ctx.physics, "solid_stress_offset", None)
        if own is not None and None in self.pairs:
            raise ValueError("fatigue scales the stress of a load case; a thermal stress does not follow its amplitude."
                             " A block between: [null, case] goes from the cold part to the state of a load case and "
                             "back")
        if self.programme.highest_case >= ctx.U.shape[1]:
            raise ValueError(f"a block names load case {self.programme.highest_case}, there are {ctx.U.shape[1]}")
        s = centroid_stress(self.domain, ctx.U, self.nu, self._modulus(ctx), self.elements)
        return s if own is None else s - own(ctx.U, self._modulus(ctx), self.elements)

    def amplitudes(self, ctx: EvalContext) -> torch.Tensor:
        """(elements, blocks): amplitudes s of the solid material, over the strength."""
        return self.programme.amplitudes(self._stresses(ctx))

    def solid_ratio(self, ctx: EvalContext) -> torch.Tensor:
        return self.programme.index(self._stresses(ctx))

    def weights(self, ctx: EvalContext) -> torch.Tensor:
        return torch.as_tensor(self.domain.frac.ravel()[self.elements], dtype=ctx.xphys.dtype)[:, None]

    def programmes(self, index: float | np.ndarray) -> float | np.ndarray:
        """:meth:`FatigueBlocks.programmes`."""
        return self.programme.programmes(index)
