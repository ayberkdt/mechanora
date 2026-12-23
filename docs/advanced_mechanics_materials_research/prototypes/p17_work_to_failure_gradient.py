"""P17: the derivative of the work to failure when the load drops suddenly.

Isolated prototype, no code of the library. An elastic bar (length L, stiffness k = EA/L) in series with a cohesive
section with a linear softening law; the end displacement is prescribed in N equal steps. If k is smaller than the
softening slope the section fails at once (snap-back) and the load drops from its peak to zero within one step.

Rate-independent limit, by hand: the drop is at delta_c = t_c / k + s_0, the work is W = t_c delta_c / 2, so dW/dL =
t_c^2 / (2 E A) > 0 (a longer bar takes up more energy before the section fails). What a discrete adjoint returns is
the derivative of the sum over the load steps for a FIXED failing step. It has no term for the displacement at which
the drop happens: dW/dL = (derivative at fixed drop) + (F_before - F_after) d(delta_c)/dL.

Studied: number of steps N, viscous regularisation tau (traction tau * ds/d(delta)), finite differences as the check
of the derivative, and the adjoint corrected by the jump term. The regularised drop has the width tau / (softening
slope - k) in delta; r is the step in units of it.

Usage: python p17_work_to_failure_gradient.py [--json results/p17.json]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import torch

torch.set_default_dtype(torch.float64)
E, A, T_C, S0, SF, DMAX = 1.0, 1.0, 1.0, 0.01, 0.2, 1.5


def work(L: torch.Tensor, n: int, tau: float) -> tuple[torch.Tensor, float]:
    """Work of the prescribed displacement (trapezium rule) and the largest fall of the load within one step."""
    k, slope, dd = E * A / L, T_C / (SF - S0), DMAX / n
    c, s, F, W, falling = tau / dd, torch.zeros(()), torch.zeros(()), torch.zeros(()), 0.0
    smax = 0.0
    for i in range(1, n + 1):
        d = i * dd
        el = (k * d + c * s) / (k + c + T_C / S0)  # elastic branch of the section
        if smax <= S0 and float(el.detach()) <= S0:
            new = el
        else:
            den = k + c - slope
            new = (
                (k * d + c * s - T_C * SF / (SF - S0)) / den if float(den.detach()) > 0 else torch.full((), 9.9)
            )  # softening branch
            if float(new.detach()) >= SF or float(den.detach()) <= 0:
                new = (k * d + c * s) / (k + c)  # broken: only the viscous term is left
        smax = max(smax, float(new.detach()))
        F_new = k * (d - new)
        falling = max(falling, float(F.detach()) - float(F_new.detach()))
        W, s, F = W + (F + F_new) * dd / 2, new, F_new
    return W, falling


def derivative(L0: float, n: int, tau: float) -> tuple[float, float, float]:
    L = torch.tensor(L0, requires_grad=True)
    W, falling = work(L, n, tau)
    W.backward()
    return float(W.detach()), float(L.grad), falling


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    L0, k = 1.0, E * A / 1.0
    exact_W, exact_d, d_drop = T_C * (T_C / k + S0) / 2, T_C**2 / (2 * E * A), T_C / (E * A)
    width = 1 / (T_C / (SF - S0) - k)
    rows: list[dict[str, Any]] = []
    print(f"rate-independent limit: W = {exact_W:.4f}, dW/dL = {exact_d:+.4f}")
    print(f"{'tau':>6s} {'N':>6s} {'r':>8s} {'W':>8s} {'adjoint':>9s} {'FD 1e-2':>9s} {'largest fall per step':>22s}")
    for tau in (0.0, 0.01, 0.03, 0.1):
        for n in (50, 100, 200, 400, 800, 1600, 3200, 6400):
            W, g, fall = derivative(L0, n, tau)
            h, r = 1e-2, (DMAX / n) / (tau * width) if tau else None
            fd = float(work(torch.tensor(L0 + h), n, tau)[0] - work(torch.tensor(L0 - h), n, tau)[0]) / (2 * h)
            rows.append(
                {
                    "tau": tau,
                    "steps": n,
                    "step_over_drop_width": r,
                    "work": W,
                    "adjoint": g,
                    "finite_difference_1e-2": fd,
                    "largest_fall_per_step": fall,
                    "adjoint_plus_jump_term": g + T_C * d_drop if not tau else None,
                }
            )
            print(
                f"{tau:6.2f} {n:6d} {'-' if r is None else format(r, '8.3f'):>8s} {W:8.4f} {g:+9.4f} {fd:+9.4f} "
                f"{fall:22.3f}"
            )
    best = [x for x in rows if x["tau"] == 0.0][-1]
    print(
        f"without regularisation, N = {best['steps']}: adjoint {best['adjoint']:+.4f}, with the jump term "
        f"{best['adjoint_plus_jump_term']:+.4f}, by hand {exact_d:+.4f}"
    )
    if a.json:
        Path(a.json).write_text(
            json.dumps(
                {
                    "parameters": {"E": E, "A": A, "t_c": T_C, "s_0": S0, "s_f": SF, "delta_max": DMAX, "L": L0},
                    "rate_independent_work": exact_W,
                    "rate_independent_derivative": exact_d,
                    "drop_width_over_tau": width,
                    "rows": rows,
                },
                indent=1,
            ),
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
