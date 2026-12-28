"""Design responses of the steady harmonic solution (:mod:`toporlogy.fem.harmonic`): dynamic compliance |Fᵀu| and the
amplitude of a chosen displacement, at one or several frequencies.

``aggregate``: ``sum`` (Σ_k w_k v_k), ``max`` / ``pnorm`` / ``ks`` over the frequencies, or ``rms`` = √(Σ_k w_k v_k²):
with w_k = S(f_k) Δf_k that is the RMS value under a random excitation of spectrum S, as good as the frequencies
resolve the resonances.

Between two resonances the dynamic compliance can fall by raising *or* by lowering a natural frequency; an optimiser
started above the first resonance usually lowers it, down to a structure with no static stiffness (Olhoff & Du 2016,
Silva et al. 2019; from memory). Constrain the static compliance as well when that is not wanted. Low-density elements
can have local modes: use the mass law ``two_range``.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
import torch

from toporlogy.fem.harmonic import HarmonicElasticity
from toporlogy.optimization.aggregates import aggregate
from toporlogy.optimization.responses import EvalContext, Meaning, Response
from toporlogy.references import cite

__all__ = ["HarmonicResponse", "HARMONIC_AGGREGATES"]

HARMONIC_AGGREGATES = ("sum", "max", "pnorm", "ks", "rms")


class HarmonicResponse(Response):
    """Dynamic compliance (``dofs`` None) or amplitude |Σ_i c_i u_i| at ``frequencies`` (Hz), aggregated.

    ``base``: unit vector of a unit base acceleration instead of the study's loads (needs ``dofs``; the displacement is
    relative to the base). Several load cases: the amplitudes add up with the case weights.
    """

    needs: frozenset[str] = frozenset()

    def __init__(self, model: HarmonicElasticity, frequencies: Sequence[float], dofs: np.ndarray | None = None,
                 coefficients: np.ndarray | None = None, base: np.ndarray | None = None, kind: str = "sum",
                 parameter: float | None = None, weights: Any = None, case_weights: Any = None,
                 name: str = "harmonic_compliance") -> None:
        f = np.atleast_1d(np.asarray(frequencies, float))
        if f.ndim != 1 or not f.size or np.any(f < 0):
            raise ValueError("frequencies >= 0 are required")
        if kind not in HARMONIC_AGGREGATES:
            raise ValueError(f"aggregate: one of {HARMONIC_AGGREGATES}")
        if base is not None and dofs is None:
            raise ValueError("a moving base has no dynamic compliance: give the displacement to watch")
        w = np.ones(f.size) if weights is None else np.asarray(weights, float).reshape(-1)
        if w.size != f.size or np.any(w < 0):
            raise ValueError(f"{w.size} weights (>= 0) for {f.size} frequencies")
        self.model, self.frequencies, self.kind, self.parameter = model, f, kind, parameter
        self.dofs, self.base, self.weights, self.name = dofs, base, w, name
        top = kind == "max"
        self.meaning = Meaning("energy" if dofs is None else "length" if base is None else "time^2",
                               "kinks" if top else "smooth", "where another frequency has the maximum" if top else "",
                               ("linear_vibration",))
        self.coefficients = None if dofs is None else np.ones(len(dofs)) if coefficients is None else np.asarray(
            coefficients, float)
        self.case_weights = None if case_weights is None else np.asarray(case_weights, float).reshape(-1)

    def amplitudes(self, ctx: EvalContext) -> torch.Tensor:
        """|value| at every frequency (differentiable)."""
        d, m = ctx.domain, self.model
        act = torch.as_tensor(d.active_elements, dtype=torch.long, device=ctx.E.device)
        E, rho = ctx.E.reshape(-1)[act], m.modal.density(ctx.xphys).reshape(-1)[act]
        F = None if self.base is not None else np.asarray(ctx.F, float)
        U = m.solve(E, rho, F, 2 * math.pi * self.frequencies, self.base)              # (ndof, cases, frequencies)
        if self.dofs is None:
            v = torch.einsum("dc,dcw->cw", torch.as_tensor(F, dtype=torch.complex128), U)
        else:
            c = torch.as_tensor(self.coefficients, dtype=torch.complex128)
            v = torch.einsum("d,dcw->cw", c, U[torch.as_tensor(self.dofs, dtype=torch.long)])
        a = v.abs()
        if self.case_weights is not None:
            a = a * torch.as_tensor(self.case_weights, dtype=a.dtype)[:, None]
        return a.sum(dim=0)

    @cite("ma_1993", "olhoff_du_2016", note="dynamic compliance / amplitude as a design objective; from memory")
    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        v, w = self.amplitudes(ctx), torch.as_tensor(self.weights)
        if self.kind == "sum":
            return (w * v).sum()
        if self.kind == "rms":
            return torch.sqrt((w * v ** 2).sum())
        return aggregate(w * v, self.kind, self.parameter)
