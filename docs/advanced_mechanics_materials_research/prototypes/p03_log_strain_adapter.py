"""P03: can one adapter give every small-strain model of toporlogy finite rotations and strains?

Isolated prototype. Kinematics of the logarithmic strain space (idea: Miehe, Apel & Lambrecht 2002, CMAME 191; formulas
derived here, the paper was not read). With C = F^T F and E_log = 1/2 ln C the small-strain model gives (T, EE, state)
at E_log; work conjugacy T : dE_log = S : dE then gives

    S     = L_C[T]                                          L_C = d ln(C)[.]  (self-adjoint)
    CC dE = L_C[ EE : L_C[dE] ] + 2 d^2 ln(C)[T, dE]        (dC = 2 dE)

Both derivatives exist in toporlogy.core.spectral and are exact at repeated eigenvalues. S depends on C only, so the
law is objective by construction. The additive split of E_log is a model assumption: it equals the multiplicative
split for coaxial loading and deviates in large shear, which is measured below against FiniteJ2Hencky.

Usage: python p03_log_strain_adapter.py [--json results/p03.json]
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Mapping
from typing import Any

import numpy as np
from p01_constitutive_conformance import G, K, SY, check, models

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import Kinematics, MaterialRequest, MaterialResponse, TimeStep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.spectral import spectral_frechet, spectral_function, spectral_second
from toporlogy.core.viscoplastic import PhysicalJ2

_PAIRS = list(T.VOIGT_3D)
_BASIS = np.zeros((6, 3, 3))  # unit engineering strain directions
for _k, (_a, _b) in enumerate(_PAIRS):
    _BASIS[_k, _a, _b] = _BASIS[_k, _b, _a] = 1.0 if _a == _b else 0.5


class LogStrain:
    """Finite-strain form of a small-strain model of the constitutive contract (3-D points)."""

    kinematics = "finite"
    conservative = False
    physical = True

    def __init__(self, small: Any) -> None:
        if small.kinematics != "small":
            raise ValueError("LogStrain wraps a small-strain model")
        self.small = small
        self.name = f"log_strain({getattr(small, 'name', type(small).__name__)})"
        self.state_fields = tuple(small.state_fields)

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        return self.small.initial_state(n)

    def evaluate(
        self,
        kin: Kinematics,
        params: Mapping[str, Any] | None = None,
        committed: Mapping[str, np.ndarray] | None = None,
        request: MaterialRequest | None = None,
    ) -> MaterialResponse:
        request = MaterialRequest() if request is None else request
        H = kin.grad
        if kin.dim == 2:  # plane strain: embedded
            H3 = np.zeros((kin.n, 3, 3))
            H3[:, :2, :2] = H
            H = H3
        C = np.eye(3) + H + np.swapaxes(H, 1, 2) + np.swapaxes(H, 1, 2) @ H
        C = 0.5 * (C + np.swapaxes(C, 1, 2))
        r = self.small.evaluate(Kinematics(0.5 * spectral_function(C, "log"), "small"), params, committed, request)
        Ts = T.voigt_to_stress(r.stress)
        S = spectral_frechet(C, Ts, "log")
        CC = None
        if r.tangent is not None:
            L = np.stack(
                [T.strain_to_voigt(spectral_frechet(C, np.broadcast_to(B, C.shape), "log")) for B in _BASIS], 2
            )
            dT = np.einsum("nij,njk->nik", r.tangent, L)  # columns: dT for a unit dE
            cols = [
                T.stress_to_voigt(
                    spectral_frechet(C, T.voigt_to_stress(dT[:, :, k]), "log")
                    + 2.0 * spectral_second(C, Ts, np.broadcast_to(_BASIS[k], C.shape), "log")
                )
                for k in range(6)
            ]
            CC = np.stack(cols, 2)
        s = T.stress_to_voigt(S)
        if kin.dim == 2:
            ip = [0, 1, _PAIRS.index((0, 1)) if (0, 1) in _PAIRS else 5]
            s, CC = s[:, ip], None if CC is None else CC[:, ip][:, :, ip]
        return MaterialResponse(s, CC, r.energy, r.trial_state, r.dissipation, dict(r.diagnostics))


def shear_comparison() -> list[dict[str, float]]:
    """Simple shear: Cauchy shear stress of the additive (log strain) and the multiplicative J2 law, same parameters."""
    a, b = LogStrain(PhysicalJ2(K, G, SY, hardening=2e9)), FiniteJ2Hencky(K, G, SY, hardening=2e9)
    out = []
    n = 400
    gam = np.linspace(0, 4.0, n + 1)[1:]
    sa, sb = a.initial_state(1), b.initial_state(1)
    for g in gam:
        H = np.zeros((1, 3, 3))
        H[0, 0, 1] = g
        F = np.eye(3) + H[0]
        tau = []
        for m, st in ((a, sa), (b, sb)):
            r = m.evaluate(Kinematics(H, "finite"), None, st, MaterialRequest())
            s = F @ T.voigt_to_stress(r.stress[0]) @ F.T
            tau.append(s[0, 1])
            for k, v in r.trial_state.items():
                st[k] = np.array(v, copy=True)
        if any(abs(g - x) < 0.5 * gam[0] for x in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0)):
            out.append({"gamma": float(g), "additive_over_multiplicative": float(tau[0] / tau[1])})
    return out


def fe_bar() -> dict[str, Any]:
    """A bar of 4 x 1 x 1 H8 cells stretched by 5 % with the wrapped Chaboche law: Newton iterations per step and the
    difference to the same homogeneous material point."""
    from toporlogy.core.cyclic_plasticity import Chaboche
    from toporlogy.fem.mesh.history import HistoryProblem
    from toporlogy.fem.mesh.mesh import box

    m = LogStrain(Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0))
    mesh = box(4, 1, 1, 4.0, 1.0, 1.0)
    X = mesh.points
    p = HistoryProblem(mesh, m)
    left, right = np.flatnonzero(X[:, 0] < 1e-9), np.flatnonzero(X[:, 0] > 4 - 1e-9)
    y0, z0 = np.flatnonzero(X[:, 1] < 1e-9), np.flatnonzero(X[:, 2] < 1e-9)
    it = []
    for k in range(1, 21):
        d = np.concatenate([3 * left, 3 * right, 3 * y0 + 1, 3 * z0 + 2])
        v = np.concatenate([np.zeros(len(left)), np.full(len(right), 4 * 0.05 * k / 20), np.zeros(len(y0) + len(z0))])
        d, i = np.unique(d, return_index=True)
        res = p.step(TimeStep(k - 1.0, 1.0), prescribed=(d, v[i]))
        it.append(int(getattr(res, "iterations", -1)))
    s = res.stress.reshape(-1, 6)
    return {"iterations": it, "stress_spread": float(np.abs(s - s[0]).max() / np.abs(s).max())}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    np.seterr(all="ignore")
    res: dict[str, Any] = {"models": {}}
    print(
        f"{'wrapped model':26s}{'objective':>11s}{'isotropy':>11s}{'tangent':>11s}{'balance_8N':>11s}"
        f"{'order':>8s}{'Dmin':>10s}"
    )
    for name, (m, amp, ttot, scale) in models().items():
        if m.kinematics != "small":
            continue
        r = res["models"][name] = check(name, (LogStrain(m), 10 * amp if amp < 0.004 else 4 * amp, ttot, scale))
        f = lambda v: "-" if v is None else f"{v:.1e}"  # noqa: E731
        print(
            f"{name:26s}{f(r.get('objective')):>11s}{f(r.get('isotropy')):>11s}{f(r.get('tangent')):>11s}"
            f"{f(r.get('balance_8N')):>11s}{f(r.get('balance_order')):>8s}{f(r.get('Dmin_rel')):>10s}  "
            f"{r.get('error', '')}",
            flush=True,
        )
    res["simple_shear"] = shear_comparison()
    for q in res["simple_shear"]:
        print(
            f"  simple shear gamma = {q['gamma']:.2f}: additive / multiplicative shear stress = "
            f"{q['additive_over_multiplicative']:.5f}"
        )
    try:
        res["fe_bar"] = fe_bar()
        print("  FE bar:", res["fe_bar"])
    except Exception as e:  # noqa: BLE001
        res["fe_bar"] = f"{type(e).__name__}: {e}"
        print("  FE bar failed:", res["fe_bar"])
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1, ensure_ascii=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
