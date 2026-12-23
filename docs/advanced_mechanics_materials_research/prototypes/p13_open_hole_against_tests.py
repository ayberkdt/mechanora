"""P13: the first comparison of toporlogy with published measurements: open-hole tension of an IM7/8552 laminate.

Isolated prototype (public API only: Laminate, CohesiveLaw, InterfaceElements, CohesiveProblem).

Data: P. P. Camanho, P. Maimi, C. G. Davila, "Prediction of size effects in notched laminates using continuum damage
mechanics", Composites Science and Technology (accepted 21 February 2007), manuscript at NASA NTRS 20070035071.
[90/0/+45/-45]3s, w/d = 6, five specimens per hole diameter. The inputs of A and C are lamina properties and the
strength of the unnotched laminate from the same paper; no notched strength enters them.

    A  first fibre failure at the hole edge: unnotched strength over the gross stress concentration of the strip
    B  point-stress criterion, one length calibrated on the 6 mm hole (engineering practice, for comparison)
    C  cohesive crack in the net section, solved by toporlogy.fem.mesh.interface: strength = unnotched strength,
       toughness between two bounds,
         low:  only the fibres of the 0 degree plies break,  G = G1+ / 4 + matrix parts
         high: the fibres of the +-45 plies break as well,   G = G1+ (1/4 + cos(45 degrees) / 2) + matrix parts

Limits of the model: one straight crack path, a bilinear law, no delamination, no splitting, plane stress. Checks of the
solver: a tiny toughness must return A, a very large one the net-section strength.

Usage: python p13_open_hole_against_tests.py [--json results/p13.json]
"""

from __future__ import annotations

import argparse
import json
from typing import Any

import numpy as np

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.laminate import Laminate
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.mesh.history import StepRejected
from toporlogy.fem.mesh.interface import CohesiveProblem, InterfaceElements
from toporlogy.fem.mesh.mesh import Mesh

TESTS = {2: (555.7, 15.3), 4: (480.6, 21.4), 6: (438.7, 25.3), 8: (375.7, 15.1), 10: (373.7, 14.1)}  # MPa: mean, STDV
CDM = {2: 553.6, 4: 463.0, 6: 430.0, 8: 415.0, 10: 405.6}  # continuum damage model of the paper
UNNOTCHED, XT = 845.1e6, 2326.2e6
E1, E2, G12, NU12 = 171.42e9, 9.08e9, 5.29e9, 0.32
G1T, G2T, G6 = 81.5e3, 0.2774e3, 0.7879e3  # J/m2
LAYUP = [90, 0, 45, -45] * 3 + [-45, 45, 0, 90] * 3


def laminate() -> tuple[np.ndarray, float]:
    """(in-plane stiffness A/h, remote stress along 0 degrees at which the 0 degree plies reach X_T, no "
    "residual stress)."""
    ply = ElasticTensor.orthotropic(E1, E2, E2, G12, G12, 3.0e9, NU12, NU12, 0.45)  # 23-values do not enter A
    lam = Laminate.from_angles(ply, LAYUP, 0.131e-3)
    A = np.asarray(lam.A) / lam.thickness
    e = np.linalg.solve(A, [1.0, 0.0, 0.0])  # unit stress along x = 0 degrees
    nu21 = NU12 * E2 / E1
    return A, XT / (E1 / (1 - NU12 * nu21) * (e[0] + nu21 * e[1]))


def strip(d: float, h0: float, grow: float = 1.05, m: int = 14) -> tuple[Mesh, dict[str, np.ndarray]]:
    """Half strip x >= 0 with a hole of diameter d, w = 6 d, height 2 L = 2 w; two halves joined on y = 0 by "
    "paired faces."""
    a, W = d / 2, 3 * d
    r = [0.0]
    s = h0
    while r[-1] < W - a:
        r.append(r[-1] + s)
        s = min(s * grow, W / 12)
    t = np.array(r) / r[-1]
    nr, nt = len(t), 2 * m + 1
    i = np.arange(nt)
    out = np.stack([np.where(i <= m, W, W * (1 - (i - m) / m)), np.where(i <= m, W * i / m, W)], 1)
    th = np.pi / 2 * i / (2 * m)
    inn = a * np.stack([np.cos(th), np.sin(th)], 1)
    inn[-1, 0] = 0.0
    X = inn[:, None] + t[None, :, None] * (out - inn)[:, None]
    pts = X.reshape(-1, 2)
    idx = np.arange(nt * nr).reshape(nt, nr)
    cells = [[idx[p, q], idx[p, q + 1], idx[p + 1, q + 1], idx[p + 1, q]] for p in range(nt - 1) for q in range(nr - 1)]
    top, row, ny = [idx[p, nr - 1] for p in range(m, nt)], None, 10
    ys = W + (np.arange(1, ny + 1) / ny) * W  # rectangle above the square, L = 2 W = w
    prev = np.array(top)
    for y in ys:
        row = np.arange(len(pts), len(pts) + len(prev))
        pts = np.vstack([pts, np.stack([pts[prev, 0], np.full(len(prev), y)], 1)])
        cells += [[prev[k], row[k], row[k + 1], prev[k + 1]] for k in range(len(prev) - 1)]
        prev = row
    P, C = pts, np.array(cells)
    n = len(P)
    Pb = P * [1, -1]
    mesh = Mesh(np.vstack([Pb, P]), np.vstack([C[:, ::-1], C + n]), "Q4")
    line = idx[0]
    mf = np.stack([line[:-1], line[1:]], 1)
    cen = P[C[: nr - 1]].mean(1)
    faces = InterfaceElements(mesh, mf, mf + n, cen * [1, -1], cen)
    sym = np.flatnonzero(np.abs(mesh.points[:, 0]) < 1e-12)
    bot = np.flatnonzero(np.abs(mesh.points[:, 1] + 2 * W) < 1e-9 * W)
    tp = np.flatnonzero(np.abs(mesh.points[:, 1] - 2 * W) < 1e-9 * W)
    return mesh, {"faces": faces, "sym": sym, "bottom": bot, "top": tp, "W": np.array(W), "line": line + n}


def cohesive_strength(d: float, A: np.ndarray, N: float, G: float, h0: float, du: float) -> dict[str, float]:
    """Largest remote stress of the strip with a cohesive net section (displacement control, cuts on rejection)."""
    mesh, b = strip(d, h0)
    W = float(b["W"])
    law = CohesiveLaw(penalty=1e15, normal_strength=N, shear_strength=N, G_Ic=G, G_IIc=G, eta=1.0)
    D = np.array([[A[1, 1], A[0, 1], 0], [A[0, 1], A[0, 0], 0], [0, 0, A[2, 2]]])  # load along y = laminate 0 degrees
    pb = CohesiveProblem(mesh, D, b["faces"], law)
    dofs = np.concatenate([2 * b["sym"], 2 * b["bottom"] + 1, 2 * b["top"] + 1])

    def bc(u: float) -> tuple[np.ndarray, np.ndarray]:
        return dofs, np.concatenate([np.zeros(len(b["sym"]) + len(b["bottom"])), np.full(len(b["top"]), u)])

    E = 1.0 / np.linalg.inv(D)[1, 1]
    H = 4 * W
    u, inc, peak, S, cuts = 0.0, du * N / E * H, 0.0, 0.0, 0
    while cuts < 12:
        try:
            r = pb.step(bc(u + inc), tol=1e-8, max_iter=25)
        except StepRejected:
            inc *= 0.5
            cuts += 1
            continue
        u += inc
        S = float(r.reactions[2 * b["top"] + 1].sum()) / W
        peak = max(peak, S)
        if 0.97 * peak > S:
            break
    zone = float(np.count_nonzero((r.damage > 0) & (r.damage < 1)))
    return {
        "strength_MPa": peak / 1e6,
        "end_stress_over_peak": S / peak,
        "cuts": cuts,
        "cells": len(mesh.cells),
        "active_points": zone,
    }


def gross_factor(ratio: float = 1 / 6) -> float:
    """Stress concentration of a central hole in a strip, d/w = ratio, on the gross section (Howland's results as fitted
    in Peterson's handbook for the net section)."""
    return (3 - 3.14 * ratio + 3.667 * ratio**2 - 1.527 * ratio**3) / (1 - ratio)


def ligament(x: float, R: float) -> float:
    """sigma_y / remote stress at the distance x from the hole edge: infinite isotropic plate times the width factor."""
    q = R / (R + x)
    return gross_factor() / 3 * (1 + 0.5 * q**2 + 1.5 * q**4)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    ap.add_argument("--h0", type=float, default=0.05e-3)
    a = ap.parse_args()
    A, clt = laminate()
    matrix = 0.25 * G2T + 0.5 * G6
    G = {"low": 0.25 * G1T + matrix, "high": (0.25 + 0.5 / np.sqrt(2)) * G1T + matrix}
    E = 1.0 / np.linalg.inv(A)[0, 0]
    out: dict[str, Any] = {
        "E_GPa": E / 1e9,
        "unnotched_CLT_MPa": clt / 1e6,
        "unnotched_test_MPa": UNNOTCHED / 1e6,
        "G_kJm2": {k: v / 1e3 for k, v in G.items()},
        "K_gross": gross_factor(),
        "holes": [],
    }
    print(
        f"laminate: E = {E / 1e9:.2f} GPa; unnotched strength {clt / 1e6:.0f} MPa from laminate theory and X_T, "
        f"{UNNOTCHED / 1e6:.0f} MPa measured; toughness {G['low'] / 1e3:.1f} to {G['high'] / 1e3:.1f} kJ/m2"
    )
    lo, hi, need = 0.0, 6e-3, UNNOTCHED / (TESTS[6][0] * 1e6)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ligament(mid, 3e-3) > need else (lo, mid)
    a0 = 0.5 * (lo + hi)
    out["a0_mm"] = a0 * 1e3
    print(
        f"gross stress concentration {gross_factor():.3f}; point-stress length from the 6 mm hole {a0 * 1e3:.2f} mm "
        f"(the paper gives 0.75 mm)"
    )
    run = lambda d, g, n=UNNOTCHED, h=a.h0, du=0.02: cohesive_strength(d * 1e-3, A, n, g, h, du)["strength_MPa"]  # noqa: E731
    brittle, tough = run(6, 0.05 * G["low"], h=a.h0 / 5, du=0.005), run(6, 400 * G["low"])
    out["limits_d6"] = {
        "brittle_over_A": brittle / (UNNOTCHED / 1e6 / gross_factor()),
        "tough_over_net": tough / (UNNOTCHED / 1e6 * 5 / 6),
    }
    print(
        f"solver limits at 6 mm: toughness / 20 {out['limits_d6']['brittle_over_A']:.3f} x A, large toughness "
        f"{out['limits_d6']['tough_over_net']:.3f} x net-section strength",
        flush=True,
    )
    print(f"{'d':>3s}{'test':>13s}{'A edge':>17s}{'B point':>17s}{'C low':>17s}{'C high':>17s}{'CDM (paper)':>17s}")
    for d, (mean, sd) in TESTS.items():
        pA, pB = UNNOTCHED / gross_factor() / 1e6, UNNOTCHED / ligament(a0, d * 0.5e-3) / 1e6
        c = {k: run(d, g) for k, g in G.items()}
        out["holes"].append(
            {
                "d_mm": d,
                "test_MPa": mean,
                "stdv_MPa": sd,
                "A_edge_MPa": pA,
                "B_point_MPa": pB,
                "C_low_MPa": c["low"],
                "C_high_MPa": c["high"],
                "paper_CDM_MPa": CDM[d],
            }
        )
        cell = lambda p, m=mean: f"{p:8.1f} ({100 * (p / m - 1):+5.1f}%)"
        print(
            f"{d:3d}{mean:7.1f} ±{sd:4.1f}{cell(pA):>17s}{cell(pB):>17s}{cell(c['low']):>17s}{cell(c['high']):>17s}"
            f"{cell(CDM[d]):>17s}",
            flush=True,
        )
    base = out["holes"][2]["C_low_MPa"]
    S = {
        "half mesh size": run(6, G["low"], h=a.h0 / 2),
        "half step": run(6, G["low"], du=0.01),
        "strength +5 %": run(6, G["low"], n=1.05 * UNNOTCHED),
    }
    out["sensitivity_d6_C_low"] = {k: v / base - 1 for k, v in S.items()}
    print("d = 6 mm, change of C low: " + ", ".join(f"{k} {100 * (v / base - 1):+.2f} %" for k, v in S.items()))
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
