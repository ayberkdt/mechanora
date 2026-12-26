"""E2, E3, E5, E6, E7: gaps of media, enclosed for all wave vectors. One experiment a call.

    python research/01_certified_band_gaps/experiments/media.py e2|e3|e5|e6|e7 OUT.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.build import build_setup
from toporlogy.core.domain import Domain
from toporlogy.fem.bloch import PeriodicCell
from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.homogenization import homogenize_elasticity
from toporlogy.fem.pixel_medium import PixelMedium, bounding_element


def record(m: PixelMedium, n: int, tol: float, **what: Any) -> dict[str, Any]:
    t = time.time()
    g = m.gap(n, tol)
    group = m.symmetry()
    return {**what, "band": n, "tol": tol, "ω_n": list(g.bottom), "ω_n+1": list(g.top), "relative width": list(g.width),
            "mesh": list(g.mesh), "solves": [g.below.solves, g.above.solves],
            "boxes": [len(g.below.boxes), len(g.above.boxes)],
            "margins": [g.below.margin, g.above.margin], "symmetries": len(group),
            "complete": g.below.complete(group) and g.above.complete(group),
            "phases of the extrema / π": [(v / np.pi).round(4).tolist() for v in (g.at_bottom, g.at_top)],
            "seconds": round(time.time() - t, 1)}


def e2() -> list[dict[str, Any]]:
    """The example of Hoang, Plum and Wieners; λ = ω²."""
    out = []
    for M in (16, 32):
        c = (np.arange(M) + 0.5) / M
        inside = np.minimum(c, 1 - c) > 1 / 16
        m = PixelMedium(np.ones((M, M)), np.where(inside[:, None] & inside[None, :], 1.0, 5.0), 1.0)
        for tol in (0.005, 0.001, 0.0002):
            r = record(m, 3, tol, pixels=M)
            low, high = r["ω_n"][1] ** 2, r["ω_n+1"][0] ** 2
            out.append({**r, "proven interval of λ": [low, high],
                        "share of (17.26, 19.19)": (high - low) / (19.19 - 17.26)})
            print(out[-1], flush=True)
    return out


def e3() -> list[dict[str, Any]]:
    """What the pixels leave: the present bound, the bound λ_h/(1 + k₁…λ_h) of second order, bilinear elements."""
    square, frame = np.zeros((8, 8), bool), np.ones((8, 8), bool)
    square[2:6, 2:6] = True
    frame[2:6, 2:6] = False
    out, C = [], D_plane_stress(0.3)
    for name, on, soft, n in (("stiff square", square, (1.0, 1.0), 3), ("frame with holes", frame, (0.0, 0.0), 3)):
        for k in (1, 2, 4):
            x = np.kron(on, np.ones((k, k))) > 0
            E, rho = np.where(x, 50.0, soft[0]), np.where(x, 7.0, soft[1])
            m, M = PixelMedium(E, rho, C), len(x)
            p = np.array([1.0, 0.5])
            low, up = m.bands(p, n + 1)
            e, F, solid = bounding_element(C, np.eye(2)), m.bounding(1.001 * up[-1] ** 2), rho > 0
            inside = np.diag((np.arange(len(e.K)) < e.inner) + 1e-12)
            old = F.with_kinds(F.K, np.unique(rho[solid])[:, None, None] / M ** 2 * inside, F.kind)
            lam = old.lowest(p, n + 1, 3.0, tol=1e-6).lam
            kappa = e.k1 / M ** 2 * float((rho[solid] / E[solid]).max())
            d = Domain((M, M), 1.0 / M)
            q4 = PeriodicCell.from_grid(d, np.where(solid, E, 1e-6).ravel(), np.where(solid, rho, 1e-9).ravel(), 0.3)
            w = q4.bands(p, n + 1).omega[:n + 1]
            out.append({"medium": name, "pixels": M, "phases": p.tolist(), "from above": up.tolist(),
                        "present bound": low.tolist(), "bilinear elements": w.tolist(),
                        "bound of second order": np.sqrt(lam / (1.0 + kappa * lam)).tolist()})
            print(out[-1], flush=True)
    return out


def e5() -> list[dict[str, Any]]:
    """The designs of demonstration D of DY20, made again as in its test."""
    def problem(stiffness: float) -> dict[str, Any]:
        M = 16
        cons: list[dict[str, Any]] = [{"response": "volume", "upper": 0.8}]
        cons += [{"name": f"C{i}", "response": {"type": "effective_stiffness", "i": i, "j": i, "negate": True},
                  "upper": -stiffness} for i in (0, 1)]
        return {"material": {"E0": 1.0, "nu": 0.34, "rho": 1.0},
                "domain": {"type": "box", "shape": [M, M], "h": 1.0 / M},
                "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
                "load_cases": [{"loads": [{"type": "force", "where": {"type": "plane", "axis": "x", "at": "max"},
                                           "force": [1, 0]}]}],
                "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": 0.02},
                "chain": [{"type": "symmetry", "planes": {"x": "mid", "y": "mid"}},
                          {"type": "density_filter", "rmin": 1.6, "periodic": True},
                          {"type": "heaviside_projection", "beta": 1.0}],
                "objective": {"type": "maximize",
                              "response": {"type": "band_gap", "band": 3, "density_ratio": 0.154, "per": 4}},
                "constraints": cons, "optimizer": "mma",
                "schedule": {"type": "beta_continuation", "beta_max": 32, "every": 15}, "run": {"max_iter": 60}}
    out, c = [], (np.arange(16) + 0.5) / 16
    r2 = (c[:, None] - 0.5) ** 2 + (c[None, :] - 0.5) ** 2
    for demand in (0.15, 0.3):
        s = build_setup(problem(demand)).study
        x0 = np.asarray(s._reduce(np.clip(0.3 + 0.6 * np.exp(-r2 / 0.05), 0, 1).ravel()))
        x = (np.asarray(s.run(x0=x0, max_iter=60).xphys).reshape(16, 16) > 0.5).astype(float)
        E, rho = 0.02 + 0.98 * x, 0.154 + 0.846 * x
        g = PeriodicCell.from_grid(Domain((16, 16), 1 / 16), E.ravel(), rho.ravel(), 0.34).gap(3, 0.01)
        C = homogenize_elasticity(Domain((16, 16), 1 / 16), E.ravel(), 0.34).C
        common = {"demand": demand, "design": ["".join("#" if v else "." for v in r) for r in x],
                  "stiffness of the mesh": float(min(C[0, 0], C[1, 1])), "relative width of the mesh": list(g.width)}
        for k in (1, 2):
            m = PixelMedium(np.kron(E, np.ones((k, k))), np.kron(rho, np.ones((k, k))), D_plane_stress(0.34))
            out.append(record(m, 3, 0.01, pixels=16 * k, **common))
            print(out[-1], flush=True)
    return out


def cube(N: int, a: int) -> np.ndarray:
    x = np.zeros((N,) * 3, bool)
    x[:a, :a, :a] = True
    return x


def e6() -> list[dict[str, Any]]:
    out = []
    for N, a in ((4, 3), (6, 4)):
        x = cube(N, a)
        m = PixelMedium(np.where(x, 50.0, 1.0), np.where(x, 7.0, 1.0), D_iso(0.3))
        out.append(record(m, 6, 0.03, voxels=N, cube=a))
        print(out[-1], flush=True)
    return out


def e7() -> list[dict[str, Any]]:
    """Epoxy and tungsten carbide; frequencies in units of the shear wave speed of epoxy over the length of the cell."""
    soft, hard = (4.3438, 0.3679, 1.18), (387.5559, 0.3459, 13.8)
    G, out = soft[0] / (2 * (1 + soft[1])), []
    for N, a in ((4, 3), (6, 4)):
        x = cube(N, a)
        m = PixelMedium(np.where(x, hard[0], soft[0]) / G, np.where(x, hard[2], soft[2]) / soft[2],
                        [D_iso(soft[1]), D_iso(hard[1])], None, x.astype(int))
        out.append(record(m, 6, 0.03, voxels=N, cube=a, filling=(a / N) ** 3))
        print(out[-1], flush=True)
    return out


if __name__ == "__main__":
    result = {"e2": e2, "e3": e3, "e5": e5, "e6": e6, "e7": e7}[sys.argv[1]]()
    Path(sys.argv[2]).write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    assert math.isfinite(sum(r.get("seconds", 0.0) for r in result))
