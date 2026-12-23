"""P01: one conformance check for every material model that implements the constitutive contract of toporlogy.

Isolated prototype: it calls the public API only and changes nothing in the library. Parameters are synthetic
(orders of magnitude of a metal or a rubber), so the numbers test the algorithms, not a material.

Checks per model
  zero       H = 0 gives zero stress, zero dissipation and an unchanged state
  C0sym      the initial tangent is symmetric and positive definite (Mandel form)
  objective  finite strain: a random rotation superposed on every step leaves S unchanged along a loading path
  isotropy   the response rotates with the loading (expected to fail for the anisotropic models: negative control)
  tangent    algorithmic tangent against central differences at the end of a non-proportional path
  tsym       relative skew part of that tangent (non-associated and porous models are not symmetric)
  balance    trapezoidal work - stored energy - dissipation over a closed non-proportional path, relative to the work,
             with N and 2N steps, and the observed order: a consistent model tends to zero
  Dmin       smallest dissipation increment of a step relative to the largest one (negative: second law violated)
  order      observed order of the end stress under step refinement (N, 2N, 4N)

Usage: python p01_constitutive_conformance.py [--json results/p01.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import Any

import numpy as np

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import (
    ConstitutiveFailure,
    J2Plasticity,
    Kinematics,
    LinearElastic,
    MaterialRequest,
    NeoHooke,
    SaintVenantKirchhoff,
    TimeStep,
)
from toporlogy.core.creep import NortonBaileyCreep, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.finite_plasticity import FiniteGTNHencky, FiniteJ2Hencky, FinitePerzynaHencky
from toporlogy.core.finite_viscoelastic import FiniteMaxwellHencky
from toporlogy.core.hyperelastic import ArrudaBoyce, FiberTension, Gent, MooneyRivlin, Ogden
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoelastic_aniso import AnisotropicMaxwell
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2
from toporlogy.fem.elements import D_iso

K, G, SY = 160e9, 80e9, 400e6  # synthetic metal
KR, GR = 1e9, 1e6  # synthetic rubber


def models() -> dict[str, tuple[Any, float, float, float]]:
    """name -> (model, strain amplitude, total time, stress scale)."""
    metal = 4.0 * SY / (2 * G)  # four times the yield strain
    pr = PronySeries(0.4 * G, np.array([0.3 * G, 0.3 * G]), np.array([0.2, 2.0]))
    pk = PronySeries(K, np.array([]), np.array([]))
    return {
        "SaintVenantKirchhoff": (SaintVenantKirchhoff(D_iso(0.3)), 0.10, 0.0, 1.0),
        "NeoHooke": (NeoHooke(0.3), 0.15, 0.0, 1.0),
        "MooneyRivlin": (MooneyRivlin(0.35 * GR, 0.15 * GR, KR), 0.20, 0.0, GR),
        "Gent": (Gent(GR, 20.0, KR), 0.20, 0.0, GR),
        "ArrudaBoyce": (ArrudaBoyce(GR, 8.0, KR), 0.20, 0.0, GR),
        "Ogden": (Ogden([0.6 * GR, 0.1 * GR], [2.5, -2.0], KR), 0.20, 0.0, GR),
        "FiberTension": (FiberTension(MooneyRivlin(0.5 * GR, 0.0, KR), 2 * GR, 1.0, (1.0, 0.0, 0.0)), 0.15, 0.0, GR),
        "FiniteMaxwellHencky": (
            FiniteMaxwellHencky(MooneyRivlin(0.5 * GR, 0.0, KR), [GR, 0.5 * GR], [0.2 * GR, 1.0 * GR]),
            0.15,
            1.0,
            GR,
        ),
        "FiniteJ2Hencky": (FiniteJ2Hencky(K, G, SY, hardening=2e9), 0.05, 0.0, SY),
        "FinitePerzynaHencky": (FinitePerzynaHencky(K, G, SY, 2e9, 1.0, SY, 5.0), 0.05, 1.0, SY),
        "FiniteGTNHencky": (FiniteGTNHencky(K, G, SY, 1.5, 1.0, 2.25, 0.02), 0.02, 0.0, SY),
        "LinearElastic": (LinearElastic(D_iso(0.3)), 0.01, 0.0, 0.01),
        "J2Plasticity": (J2Plasticity(0.3, 0.002, hardening=0.01), 0.008, 0.0, 0.002),
        "PhysicalJ2": (PhysicalJ2(K, G, SY, hardening=2e9), metal, 0.0, SY),
        "PhysicalJ2_Voce": (
            PhysicalJ2(K, G, SY, hardening=5e8, saturation_stress=1.5 * SY, saturation_rate=50.0),
            metal,
            0.0,
            SY,
        ),
        "Perzyna": (Perzyna(K, G, SY, 2e9, 1.0, SY, 5.0), metal, 1.0, SY),
        "DruckerPrager_assoc": (DruckerPrager(K, G, 0.2, SY, hardening=2e9), metal, 0.0, SY),
        "DruckerPrager_nonassoc": (DruckerPrager(K, G, 0.2, SY, hardening=2e9, a_flow=0.05), metal, 0.0, SY),
        "Chaboche": (Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0), metal, 0.0, SY),
        "Hill48": (Hill48(K, G, SY, (0.40, 0.55, 0.60, 1.6, 1.5, 1.4), hardening=2e9), metal, 0.0, SY),
        "IsotropicDamage": (IsotropicDamage(20e9, 12e9, 3e6, 100.0, 0.01), 6 * 3e6 / 30e9, 0.0, 3e6),
        "GTN": (GTN(K, G, SY, 1.5, 1.0, 2.25, 0.02), metal, 0.0, SY),
        "GTN_nucl_coal": (
            GTN(K, G, SY, 1.5, 1.0, 2.25, 0.01, nucleation=(0.04, 0.02, 0.01), coalescence=(0.05, 0.25)),
            metal,
            0.0,
            SY,
        ),
        "NortonCreep": (NortonCreep(K, G, 1e-3, SY, 5.0), metal, 10.0, SY),
        "NortonBaileyCreep": (NortonBaileyCreep(K, G, 1e-3, SY, 5.0, 0.5, 1.0, hardening="strain"), metal, 10.0, SY),
        "CreepPlasticJ2": (CreepPlasticJ2(K, G, 1e-3, SY, 5.0, SY, hardening=2e9), metal, 10.0, SY),
        "GeneralizedMaxwell": (GeneralizedMaxwell(pr, pk), 0.005, 2.0, 0.005 * G),
        "AnisotropicMaxwell": (AnisotropicMaxwell(_ortho6(), [(0.3 * _ortho6(), 0.5)]), 0.005, 2.0, 0.005 * G),
    }


def _ortho6() -> np.ndarray:
    S = np.zeros((6, 6))
    E, nu = (140e9, 10e9, 10e9), 0.3
    S[0, 0], S[1, 1], S[2, 2] = 1 / E[0], 1 / E[1], 1 / E[2]
    S[0, 1] = S[1, 0] = S[0, 2] = S[2, 0] = -nu / E[0]
    S[1, 2] = S[2, 1] = -0.4 / E[1]
    S[3, 3], S[4, 4], S[5, 5] = 1 / 3.5e9, 1 / 5e9, 1 / 5e9
    return np.linalg.inv(S)


DIR = np.array([[0.7, 0.35, -0.2], [0.35, -0.4, 0.25], [-0.2, 0.25, 0.1]])
DIR /= np.linalg.norm(DIR)
DIR2 = np.array([[-0.2, 0.5, 0.3], [0.5, 0.6, -0.1], [0.3, -0.1, -0.3]])
DIR2 /= np.linalg.norm(DIR2)


def path(s: float) -> np.ndarray:
    """Unit non-proportional closed path, s in [0, 1]: out along A, across to B, back to zero."""
    pts = [np.zeros((3, 3)), DIR, 0.6 * DIR + 0.8 * DIR2, -0.5 * DIR + 0.5 * DIR2, np.zeros((3, 3))]
    x = s * (len(pts) - 1)
    i = min(int(x), len(pts) - 2)
    return pts[i] + (x - i) * (pts[i + 1] - pts[i])


def rot(rng: np.random.Generator) -> np.ndarray:
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return q * np.sign(np.linalg.det(q))


def grad_of(model: Any, eps: np.ndarray) -> np.ndarray:
    """Displacement gradient with strain eps: small strain: eps; finite: F = exp(eps) (Hencky strain eps)."""
    if model.kinematics == "small":
        return eps
    w, v = np.linalg.eigh(eps)
    return (v * np.exp(w)) @ v.T - np.eye(3)


def call(model: Any, H: np.ndarray, state: Any, step: TimeStep | None, tangent: bool = False) -> Any:
    return model.evaluate(
        Kinematics(H[None], model.kinematics), None, state, MaterialRequest(energy=True, tangent=tangent, step=step)
    )


def run(
    model: Any, amp: float, ttot: float, n: int, frac: float = 1.0, Qs: Any = None, R: np.ndarray | None = None
) -> dict[str, Any]:
    """Follow the path in n steps up to ``frac``; optional superposed rotations Qs[k] (F -> Q F) or a rotation R of the
    loading (eps -> R eps R^T)."""
    st = model.initial_state(1)
    S_prev, E_prev = np.zeros((3, 3)), np.zeros((3, 3))
    W = 0.0
    D: list[float] = []
    hist = []
    r = None
    for k in range(1, n + 1):
        e = amp * path(frac * k / n)
        if R is not None:
            e = R @ e @ R.T
        H = grad_of(model, e)
        if Qs is not None:
            H = Qs[k - 1] @ (np.eye(3) + H) - np.eye(3)
        step = TimeStep((k - 1) * ttot / n, ttot / n) if ttot > 0 else None
        r = call(model, H, st, step)
        S = T.voigt_to_stress(r.stress[0])
        E = 0.5 * (H + H.T) if model.kinematics == "small" else 0.5 * (H + H.T + H.T @ H)
        W += 0.5 * float(np.sum((S + S_prev) * (E - E_prev)))
        if r.dissipation is not None:
            D.append(float(np.asarray(r.dissipation).reshape(-1)[0]))
        S_prev, E_prev = S, E
        hist.append(S)
        if r.trial_state is not None:
            st = {a: np.array(b, copy=True) for a, b in r.trial_state.items()}
    psi = None if r is None or r.energy is None else float(np.asarray(r.energy).reshape(-1)[0])
    return dict(S=hist, state=st, W=W, D=D, Dsum=sum(D), psi=psi, H=H, step=step)


def tangent_error(model: Any, amp: float, ttot: float, n: int, scale: float) -> tuple[float, float]:
    """Relative error of the algorithmic tangent against central differences in the next step of the path."""
    f = 0.55
    a = run(model, amp, ttot, n, frac=f)
    e = amp * path(f + 0.25 / n * 2)
    H = grad_of(model, e)
    step = TimeStep(f * ttot, ttot / n) if ttot > 0 else None
    r = call(model, H, a["state"], step, tangent=True)
    C = np.asarray(r.tangent[0], float)
    num = np.zeros((6, 6))
    if model.kinematics == "small":
        base = T.strain_to_voigt(0.5 * (H + H.T))
        h = 1e-6 * amp
        for j in range(6):
            s = []
            for sg in (1, -1):
                v = base.copy()
                v[j] += sg * h
                s.append(call(model, T.voigt_to_strain(v), a["state"], step).stress[0])
            num[:, j] = (s[0] - s[1]) / (2 * h)
    else:  # dS/dE at fixed rotation: F = U(E)
        E0 = T.strain_to_voigt(0.5 * (H + H.T + H.T @ H))
        h = 1e-6 * amp
        for j in range(6):
            s = []
            for sg in (1, -1):
                v = E0.copy()
                v[j] += sg * h
                Cg = np.eye(3) + 2 * T.voigt_to_strain(v)
                w, q = np.linalg.eigh(Cg)
                s.append(call(model, (q * np.sqrt(w)) @ q.T - np.eye(3), a["state"], step).stress[0])
            num[:, j] = (s[0] - s[1]) / (2 * h)
    nrm = np.linalg.norm(num)
    return float(np.linalg.norm(C - num) / nrm), float(np.linalg.norm(C - C.T) / np.linalg.norm(C))


def check(name: str, spec: tuple[Any, float, float, float]) -> dict[str, Any]:
    model, amp, ttot, scale = spec
    out: dict[str, Any] = {
        "kinematics": model.kinematics,
        "physical": bool(getattr(model, "physical", False)),
        "state_fields": list(model.state_fields),
    }
    step = TimeStep(0.0, max(ttot, 1.0) / 100) if ttot > 0 else None
    st0 = model.initial_state(1)
    r0 = call(model, np.zeros((3, 3)), st0, step, tangent=True)
    ds = max(
        (
            float(np.abs(np.asarray(r0.trial_state[k]) - np.asarray(st0[k])).max())
            for k in st0
            if k in (r0.trial_state or {}) and np.asarray(st0[k]).size
        ),
        default=0.0,
    )
    out["zero"] = max(float(np.abs(r0.stress).max()) / scale, ds)
    C = np.asarray(r0.tangent[0])
    M = T.stiffness_to_mandel(C)
    out["C0_min_eig_over_max"] = float(
        np.linalg.eigvalsh(0.5 * (M + M.T)).min() / np.linalg.eigvalsh(0.5 * (M + M.T)).max()
    )
    out["C0_skew"] = float(np.linalg.norm(M - M.T) / np.linalg.norm(M))
    N = 64
    rng = np.random.default_rng(0)
    try:
        a = run(model, amp, ttot, N)
        smax = max(np.abs(s).max() for s in a["S"])
        if model.kinematics == "finite":
            Qs = [rot(rng) for _ in range(N)]
            b = run(model, amp, ttot, N, Qs=Qs)
            out["objective"] = max(np.abs(s - t).max() for s, t in zip(a["S"], b["S"], strict=True)) / smax
        R = rot(rng)
        c = run(model, amp, ttot, N, R=R)
        out["isotropy"] = max(np.abs(R @ s @ R.T - t).max() for s, t in zip(a["S"], c["S"], strict=True)) / smax
        out["tangent"], out["tsym"] = tangent_error(model, amp, ttot, N, scale)
        runs = {n: run(model, amp, ttot, n) for n in (N, 2 * N, 4 * N, 8 * N)}
        if a["psi"] is not None and (a["D"] or not model.state_fields):
            ref = max(runs[8 * N]["Dsum"], _absolute_work(model, amp, ttot, N))
            bal = {n: (q["W"] - q["psi"] - q["Dsum"]) / ref for n, q in runs.items()}
            out["balance_N"], out["balance_8N"] = bal[N], bal[8 * N]
            out["balance_order"] = (
                float(np.log2(abs(bal[2 * N] / bal[4 * N])))
                if abs(bal[4 * N]) > 1e-13 and abs(bal[2 * N]) > 1e-13
                else None
            )
        if a["D"]:
            out["Dmin_rel"] = min(a["D"]) / max(max(a["D"]), 1e-300)
        half = {n: run(model, amp, ttot, n, frac=0.75)["S"][-1] for n in (N, 2 * N, 4 * N)}
        e1, e2 = np.abs(half[N] - half[2 * N]).max(), np.abs(half[2 * N] - half[4 * N]).max()
        out["order"] = float(np.log2(e1 / e2)) if e2 > 1e-10 * smax else None
        out["step_error"] = float(e1 / smax)
    except (ConstitutiveFailure, ArithmeticError, ValueError) as e:
        out["error"] = f"{type(e).__name__}: {e}"[:200]
    return out


def _absolute_work(model: Any, amp: float, ttot: float, n: int) -> float:
    """Sum of |increment of work| along the path: the scale of the energy balance (finite also for elastic models)."""
    st = model.initial_state(1)
    S0, E0, w = np.zeros((3, 3)), np.zeros((3, 3)), 0.0
    for k in range(1, n + 1):
        H = grad_of(model, amp * path(k / n))
        r = call(model, H, st, TimeStep((k - 1) * ttot / n, ttot / n) if ttot > 0 else None)
        S = T.voigt_to_stress(r.stress[0])
        E = 0.5 * (H + H.T) if model.kinematics == "small" else 0.5 * (H + H.T + H.T @ H)
        w += abs(0.5 * float(np.sum((S + S0) * (E - E0))))
        S0, E0 = S, E
        if r.trial_state is not None:
            st = {a: np.array(b, copy=True) for a, b in r.trial_state.items()}
    return w


def fmt(v: Any, p: int = 1) -> str:
    return (
        "—"
        if v is None
        else (
            f"{v:.{p}e}"
            if isinstance(v, float) and (abs(v) < 0.01 or abs(v) >= 1e4)
            else f"{v:.2f}"
            if isinstance(v, float)
            else str(v)
        )
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    np.seterr(all="ignore")
    res = {}
    cols = [
        "zero",
        "C0_min_eig_over_max",
        "objective",
        "isotropy",
        "tangent",
        "tsym",
        "balance_N",
        "balance_8N",
        "balance_order",
        "Dmin_rel",
        "order",
        "step_error",
    ]
    print(f"{'model':24s}" + "".join(f"{c[:12]:>13s}" for c in cols))
    for name, spec in models().items():
        r = res[name] = check(name, spec)
        print(
            f"{name:24s}"
            + "".join(f"{fmt(r.get(c)):>13s}" for c in cols)
            + ("  " + r["error"] if "error" in r else ""),
            flush=True,
        )
    if a.json:
        with open(a.json, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=1, ensure_ascii=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
