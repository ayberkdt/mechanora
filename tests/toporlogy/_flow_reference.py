"""The optimisation loop of a published flow code, shared by ``test_flow`` (NF6) and ``test_continuation`` (IC3)."""
from __future__ import annotations

import math

import numpy as np
import torch

from toporlogy.fem.flow import Flow, dissipation


def topflow(flow: Flow, vf: float, amax: float, amin: float, ainit: float) -> tuple[float, int, np.ndarray]:
    """The optimisation loop of Alexandersen's topFlow.m (design g = 1 fluid, optimality criteria, continuation of
    the interpolation) around our flow solver: (objective, iterations, g)."""
    qinit = (-vf * (amax - amin) - ainit + amax) / (vf * (ainit - amin))
    qs = [qinit / k for k in (1, 2, 10, 20)]
    n = flow.domain.ne
    g = np.full(n, vf)
    U = None
    old, step, loop, inner, small = math.inf, 0, 0, 0, 0
    while True:
        q = qs[step]
        a = torch.tensor(amin + (amax - amin) * (1 - g) / (1 + q * g), requires_grad=True)
        S = flow.solve(a, U)
        U = S.detach().numpy().copy()
        phi = dissipation(flow, a, S)
        (da,) = torch.autograd.grad(phi, a)
        obj = float(phi.detach())
        change, old = (abs(old - obj) / old if math.isfinite(old) else math.inf), obj
        small = small + 1 if change < 1e-3 else 0
        if step == 3 and (small == 5 or inner == 50):
            return obj, loop, g
        loop, inner = loop + 1, inner + 1
        dg = q * (amax - amin) * (g - 1) / (1 + q * g) ** 2 - (amax - amin) / (1 + q * g)
        oc = g * np.maximum(1e-10, -da.numpy() * dg * n) ** (1 / 3)
        l1, l2_ = 0.0, (oc.sum() / (n * vf)) ** 3
        new = g
        while (l2_ - l1) / (l1 + l2_) > 1e-3:
            mid = 0.5 * (l1 + l2_)
            new = np.maximum(0, np.maximum(g - 0.2, np.minimum(1, np.minimum(g + 0.2, oc / mid ** (1 / 3)))))
            l1, l2_ = (mid, l2_) if new.mean() > vf else (l1, mid)
        g = new
        if step < 3 and (inner == 50 or small == 5):
            inner, small, step = 0, 0, step + 1
