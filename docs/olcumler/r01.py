"""R-01 experiment (pre-registration: docs/olcumler/r01_onkayit.md, written before this script ran).

usage: PYTHONPATH="src;<folder with gmsh>" python docs/olcumler/r01.py [out.json] [problem ...]
Writes the raw record (default docs/olcumler/r01.json). Every number in r01.md comes from that file.
"""
from __future__ import annotations

import json
import sys
import tempfile
import time
import types
from pathlib import Path

import numpy as np
import yaml

from toporlogy import geometry as G
from toporlogy.configuration.boundary_mapping import bc_mapping
from toporlogy.configuration.build import build_setup
from toporlogy.execution.runner import run_setup
from toporlogy.post import sdf as S
from toporlogy.post.verify import CONVERGED, mesh_convergence, voxel_reference

ROOT = Path(__file__).resolve().parents[2]
PROBLEMS = {"P1": "cantilever3d", "P2": "symmetric_am3d", "P3": "lbracket_bore3d"}
UPSAMPLE = 3
T10_SIZES = (1.0, 0.65, 0.42)                    # x h
METHODS = {                                      # finalize parameters (section 3 of the pre-registration)
    "B1": {"volume_match": "none", "level": 0.5, "r_open": 0.0, "r_close": 0.0, "smoothing": "none"},
    "B2": {},
    "B3": {"volume_match": "threshold", "r_open": 0.0, "r_close": 0.0, "smoothing": "none"},
    "M1": {"volume_match": "none"},              # + level from compliance_matched_level
    "M1-ham": {"volume_match": "none", "r_open": 0.0, "r_close": 0.0, "smoothing": "none"},
}


def total(cases: list[dict]) -> float:
    return float(sum(c["compliance"] for c in cases))


def compliance_matched_level(domain, xphys, supports, cases, E, nu, target, lo=0.05, hi=0.95, iterations=30):
    """Level t such that the H8 model with E = E0 · (volume share of {upsampled x̄ > t} in each element) has the
    compliance ``target`` (bisection; the compliance grows with t). Returns (t, compliance at t, note)."""
    grid = S.grid_for_domain(domain, UPSAMPLE, pad=0.0)
    rf = S.upsample(domain, xphys, grid, order=1)
    n = np.asarray(domain.shape)
    idx = [(np.arange(grid.shape[k]) - 2) // UPSAMPLE for k in range(3)]
    inside = [(i >= 0) & (i < n[k]) for k, i in enumerate(idx)]
    sub = rf[np.ix_(*[np.flatnonzero(m) for m in inside])]      # samples inside the box, UPSAMPLE^3 per element
    blocks = sub.reshape(n[0], UPSAMPLE, n[1], UPSAMPLE, n[2], UPSAMPLE)

    def comp(t: float) -> float:
        share = (blocks > t).mean(axis=(1, 3, 5))
        return total(voxel_reference(domain, share, supports, cases, E, nu, penal=1.0)["cases"])
    c_lo, c_hi = comp(lo), comp(hi)
    if not c_lo <= target <= c_hi:
        t = lo if target < c_lo else hi
        return t, comp(t), f"target {target:.6g} outside [{c_lo:.6g}, {c_hi:.6g}]: level clamped to {t}"
    a, b = lo, hi
    for _ in range(iterations):
        m = 0.5 * (a + b)
        if comp(m) < target:
            a = m
        else:
            b = m
    t = 0.5 * (a + b)
    return t, comp(t), ""


def run_problem(code: str, stem: str) -> dict:
    raw = yaml.safe_load((ROOT / "examples" / f"{stem}.yaml").read_text(encoding="utf-8"))
    preserve = next((st.get("preserve") for st in raw.get("post") or [] if st.get("type") == "finalize"), None)
    opt = dict(raw, post=[])
    s = build_setup(opt)
    out: dict = {"problem": code, "example": stem}
    with tempfile.TemporaryDirectory() as td:
        t0 = time.perf_counter()
        sm = run_setup(s, Path(td) / "run")
        out["optimisation"] = {"status": sm["status"], "iterations": sm["iterations"], "objective": sm["objective"],
                               "verdict": sm.get("verdict"), "seconds": time.perf_counter() - t0}
        xp = np.load(Path(td) / "run" / "result.npz")["xphys"].reshape(s.study.domain.shape)
    d = s.study.domain
    E, nu = float(s.config["material"]["E0"]), float(s.config["material"]["nu"])
    bcm = bc_mapping(s.bc)
    supports, cases = bcm["supports"], bcm["cases"]
    out["bc_fidelity"] = bcm["fidelity"]
    grey = voxel_reference(d, xp, supports, cases, E, nu, penal=3.0)
    c_g = total(grey["cases"])
    out["grey"] = {"compliance": c_g, "volume": grey["volume"]}
    t1, c1, note = compliance_matched_level(d, xp, supports, cases, E, nu, c_g)
    out["m1_level"] = {"level": t1, "surrogate_compliance": c1, "note": note}
    out["methods"] = {}
    for name, params in METHODS.items():
        pp = dict(params, upsample=UPSAMPLE)
        if name.startswith("M1"):
            pp["level"] = t1
        step_cfg = {"type": "finalize", **pp, **({"preserve": preserve} if preserve else {})}
        row: dict = {"params": pp}
        try:
            sp = build_setup(dict(raw, post=[step_cfg]))
            step = next(fn for n, fn in sp.post if n == "finalize")
            with tempfile.TemporaryDirectory() as td:
                t0 = time.perf_counter()
                rep = step(types.SimpleNamespace(xphys=xp), sp.study, Path(td))
                row["finalize"] = {"volume_mesh": rep["volume_mesh"], "volume_vs_target": rep["volume_vs_target"],
                                   "triangles": rep["triangles"], "seconds": time.perf_counter() - t0}
                V, F = G.read_stl(Path(td) / "part.stl")
            mc = mesh_convergence((V, F), supports, cases, E, nu, sizes=[f * d.h for f in T10_SIZES],
                                  surface_edge=0, subdivide=True)
            c_fine = sum(m["compliance"][k] for m in mc["meshes"][-1:] for k in m["compliance"])
            ext = [c.get("extrapolated") for c in mc["cases"].values()]
            conv = mc["verdict"] == CONVERGED
            c_t = float(sum(ext)) if conv else float(c_fine)
            row["t10"] = {"verdict": mc["verdict"], "compliance": c_t, "compliance_finest": float(c_fine),
                          "reasons": {k: c["reasons"] for k, c in mc["cases"].items()},
                          "meshes": [{k: m[k] for k in ("size", "elements", "mode", "h", "compliance", "seconds")}
                                     | {"q_min": m["quality"]["q_min"]} for m in mc["meshes"]],
                          "volume_spread": mc["volume_spread"]}
            row["d"] = float(abs(np.log(c_t / c_g)))
            row["volume_ratio"] = rep["volume_mesh"] / grey["volume"]
            row["volume_violated"] = bool(row["volume_ratio"] > 1.05)
        except Exception as e:  # noqa: BLE001 - every failure is part of the record
            row["error"] = f"{type(e).__name__}: {e}"
        out["methods"][name] = row
        print(f"{code} {name}: {row.get('d', row.get('error'))}", flush=True)
    return out


def decide(rows: list[dict]) -> dict:
    """Section 5 of the pre-registration."""
    wins = losses = undecided = 0
    m1_d, best_d = [], []
    for r in rows:
        ms = r["methods"]
        base = {k: ms[k] for k in ("B1", "B2", "B3") if "d" in ms[k]}
        if "d" not in ms["M1"] or not base:
            undecided += 1
            continue
        bk = min(base, key=lambda k: base[k]["d"])
        if ms["M1"]["t10"]["verdict"] != CONVERGED or base[bk]["t10"]["verdict"] != CONVERGED:
            undecided += 1
        elif ms["M1"]["d"] < base[bk]["d"]:
            wins += 1
        else:
            losses += 1
        m1_d.append(ms["M1"]["d"])
        best_d.append(base[bk]["d"])
    med_m1 = float(np.median(m1_d)) if m1_d else None
    med_b = float(np.median(best_d)) if best_d else None
    if wins >= 2 and med_m1 is not None and med_b is not None and med_m1 <= 0.75 * med_b:
        verdict = "desteklendi"
    elif losses >= 2:
        verdict = "reddedildi"
    else:
        verdict = "kararsız"
    return {"wins": wins, "losses": losses, "undecided": undecided, "median_d_m1": med_m1,
            "median_d_best_baseline": med_b, "verdict": verdict}


if __name__ == "__main__":
    dst = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("r01.json")
    which = sys.argv[2:] or list(PROBLEMS)
    rows = [run_problem(c, PROBLEMS[c]) for c in which]
    rec = {"preregistration": "docs/olcumler/r01_onkayit.md", "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
           "rows": rows, "decision": decide(rows) if len(rows) == len(PROBLEMS) else None}
    dst.write_text(json.dumps(rec, indent=1, default=float) + "\n", encoding="utf-8")
    print(json.dumps(rec["decision"], indent=1))
