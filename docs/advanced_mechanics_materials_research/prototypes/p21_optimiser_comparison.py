"""P21: OC, MMA, GCMMA and SiMPL on three small problems, with the criteria that the repository's own table lacks.

``docs/olcumler/yontemler.md`` compares the optimisers on one MBB beam from one start. Added here: several starts,
several meshes, a second and a third problem, forward and adjoint solves counted separately, wall time and peak
memory.

* mbb        half MBB beam, compliance, volume <= 0.5 (the benign case)
* heat_sink  volume-to-point conduction, thermal compliance, volume <= 0.4 (many local minima)
* inverter   force inverter, output displacement, volume <= 0.3 (not self-adjoint; OC does not apply)

Density filter, SIMP p = 3, no projection, no continuation, so every run solves one fixed problem. Every run has the
same number of outer iterations (default 200). "binary" is the design cut at exactly the volume limit and analysed
again. "stationarity" is ``diagnostics.kkt_estimate``: multipliers fitted to the returned design, the same rule for
every method. A small value means a stationary point, not a global minimum. Exploratory: three small 2-D problems.

The inverter exposed a default that depends on the start: MMA and GCMMA divide the objective by its first value.
``--scaling`` repeats the five starts with that rule, without scaling, and with a scale taken from the first gradient.

Usage: python p21_optimiser_comparison.py [--json results/p21.json] [--iterations 200] [--starts 5] [--memory]
       [--scaling]
       python p21_optimiser_comparison.py --only-scaling --json results/p21.json        (adds the section to an
       existing file)
"""

from __future__ import annotations

import argparse
import json
import resource
import subprocess
import sys
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import zoom

warnings.filterwarnings("ignore")
from toporlogy.configuration.build import study_from_dict  # noqa: E402
from toporlogy.optimization.benchmark import binarize  # noqa: E402
from toporlogy.optimizers import MMA  # noqa: E402

OPT: dict[str, dict[str, Any]] = {
    "OC": {"type": "oc"},
    "MMA": {"type": "mma", "move": 0.2},
    "GCMMA": {"type": "gcmma"},
    "SiMPL": {"type": "simpl", "line_search": "armijo"},
}
VOL = {"mbb": 0.5, "heat_sink": 0.4, "inverter": 0.3}


def config(problem: str, optimiser: str, k: float = 1.0) -> dict[str, Any]:
    simp = {"type": "simp", "penal": 3.0}
    common: dict[str, Any] = {
        "name": f"{problem}_{optimiser}",
        "optimizer": OPT[optimiser],
        "constraints": [{"response": "volume", "upper": VOL[problem]}],
    }
    if problem == "mbb":
        nx, ny = int(round(90 * k)), int(round(30 * k))
        return {
            **common,
            "domain": {"type": "box", "shape": [nx, ny], "h": 1.0},
            "material": {"E0": 1.0, "nu": 0.3},
            "supports": [
                {"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}, "dofs": "x"},
                {"type": "fixed", "where": {"type": "point", "at": ["max", "min"]}, "dofs": "y"},
            ],
            "load_cases": [
                {
                    "name": "centre",
                    "loads": [{"type": "force", "where": {"type": "point", "at": ["min", "max"]}, "force": [0, -1]}],
                }
            ],
            "chain": [{"type": "density_filter", "rmin": 2.4 * k}],
            "interpolation": {**simp, "emin_ratio": 1e-9},
            "objective": "compliance",
        }
    if problem == "heat_sink":
        n = int(round(60 * k))
        return {
            **common,
            "domain": {"type": "box", "shape": [n, n], "h": 1.0},
            "supports": [{"type": "fixed", "where": {"type": "in_box", "lo": [-0.5, 0.45 * n], "hi": [0, 0.55 * n]}}],
            "physics": {"type": "heat_conduction", "conductivity": 1.0, "source_density": 0.01},
            "chain": [{"type": "density_filter", "rmin": 1.5 * k}],
            "interpolation": {**simp, "emin_ratio": 1e-3},
            "objective": "thermal_compliance",
        }
    nx, ny = int(round(60 * k)), int(round(30 * k))
    ends = {
        "left": {"type": "in_box", "lo": [0, 0], "hi": [0, 2 * k]},
        "right": {"type": "in_box", "lo": [nx, 0], "hi": [nx, 2 * k]},
    }
    return {
        **common,
        "domain": {"type": "box", "shape": [nx, ny], "h": 1.0},
        "material": {"E0": 1.0, "nu": 0.3},
        "supports": [
            {"type": "fixed", "where": {"type": "in_box", "lo": [0, 26 * k], "hi": [0, ny]}},
            {"type": "symmetry", "axis": "y", "at": "min"},
            {"type": "elastic", "where": ends["left"], "total": 0.1, "direction": [1, 0]},
            {"type": "elastic", "where": ends["right"], "total": 0.1, "direction": [1, 0]},
        ],
        "load_cases": [{"name": "input", "loads": [{"type": "force", "where": ends["left"], "force": [1, 0]}]}],
        "chain": [{"type": "density_filter", "rmin": 1.5 * k}],
        "interpolation": {**simp, "emin_ratio": 1e-6},
        "objective": {"type": "displacement", "where": ends["right"], "direction": "x"},
    }


def start(shape: tuple[int, ...], volume: float, seed: int) -> np.ndarray:
    """Seed 0: uniform. Otherwise a smooth random field (6 x 4 values, linear interpolation, amplitude 0.35) "
    "with the same mean."""
    if seed == 0:
        return np.full(int(np.prod(shape)), volume)
    c = np.random.default_rng(seed).uniform(-0.35, 0.35, (6, 4))
    f = zoom(c, [shape[0] / 6, shape[1] / 4], order=1)[: shape[0], : shape[1]]
    lo, hi = -1.0, 1.0
    for _ in range(60):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if np.clip(f + m, 0.01, 0.99).mean() < volume else (lo, m)
    return np.clip(f + lo, 0.01, 0.99).ravel()


def run(problem: str, optimiser: str, seed: int = 0, k: float = 1.0, iterations: int = 200) -> dict[str, Any]:
    study = study_from_dict(config(problem, optimiser, k))
    x0 = start(tuple(study.domain.shape), VOL[problem], seed)
    path: list[tuple[int, float, float]] = []

    def watch(_i: int, ev: Any, _change: float) -> None:
        path.append((int(study.physics.n_solves), float(ev.f0), float(max(np.max(ev.g), 0.0))))

    t = time.perf_counter()
    r = study.run(x0, max_iter=iterations, tol=1e-6, callback=watch)
    seconds = time.perf_counter() - t
    xb = binarize(r.xphys, study.domain, VOL[problem])
    b = study.evaluate_density(xb).values[study.objective.name]
    return {
        "problem": problem,
        "optimiser": optimiser,
        "seed": seed,
        "elements": int(np.prod(study.domain.shape)),
        "objective": float(r.objective),
        "objective_binary": float(b),
        "violation": float(r.max_violation or 0.0),
        "stationarity": r.stationarity,
        "kkt_with_own_multipliers": r.kkt_residual,
        "iterations": int(r.iterations),
        "termination": r.termination,
        "forward_solves": path[-1][0],
        "adjoint_solves": int(getattr(study.physics, "n_adjoint_solves", 0)),
        "seconds": seconds,
        "grey": float(np.mean(4 * r.xphys * (1 - r.xphys))),
        "path": path,
        "solid": np.packbits(xb.astype(bool)).tobytes().hex(),
    }


class GradientScaledMMA(MMA):
    """MMA whose objective scale makes the largest first gradient entry 0.3 (the size it has in the compliance "
    "problems)."""

    def step(self, x: Any, f0: float, df0: Any, g: Any, dg: Any, constraint_fn: Any = None) -> Any:
        if self.f0_scale is None:
            self.f0_scale = 0.3 / max(float(np.abs(df0).max()), 1e-300)
        return super().step(x, f0, df0, g, dg, constraint_fn)


def scaling(iterations: int, starts: int) -> list[dict[str, Any]]:
    rows = []
    for seed in range(starts):
        for rule, make in (
            ("first value (default)", MMA),
            ("none", lambda: MMA(normalise=None)),
            ("first gradient", GradientScaledMMA),
        ):
            study = study_from_dict(config("inverter", "MMA"))
            study.optimizer = make()
            x0 = start(tuple(study.domain.shape), VOL["inverter"], seed)
            f0 = float(study.evaluate(x0).f0)
            r = study.run(x0, max_iter=iterations, tol=1e-6)
            rows.append(
                {
                    "seed": seed,
                    "rule": rule,
                    "first_value": f0,
                    "objective": float(r.objective),
                    "violation": float(r.max_violation or 0.0),
                    "feasible": bool(r.feasible),
                    "multiplier": float(study.optimizer.last_lambda[0]),
                    "penalty_c": float(study.optimizer.c),
                }
            )
            print("scaling", rows[-1], flush=True)
    return rows


def solves_to(path: list[tuple[int, float, float]], target: float) -> int | None:
    return next((s for s, f, v in path if f <= target and v <= 1e-3), None)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    ap.add_argument("--iterations", type=int, default=200)
    ap.add_argument("--starts", type=int, default=5)
    ap.add_argument("--memory", action="store_true", help="also one process per optimiser on the 180 x 60 beam")
    ap.add_argument("--scaling", action="store_true")
    ap.add_argument("--only-scaling", action="store_true")
    ap.add_argument("--one", default="", help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.only_scaling:
        old = json.loads(Path(a.json).read_text(encoding="utf-8")) if a.json and Path(a.json).exists() else {}
        old["scaling"] = scaling(a.iterations, a.starts)
        if a.json:
            Path(a.json).write_text(json.dumps(old, indent=1), encoding="utf-8")
        return 0
    if a.one:  # child process: peak memory above the built study
        study_from_dict(config("mbb", a.one, 2.0))
        before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        r = run("mbb", a.one, 0, 2.0, 30)
        print(
            json.dumps(
                {
                    "before_MB": before / 1024,
                    "peak_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                    "seconds": r["seconds"],
                    "forward_solves": r["forward_solves"],
                }
            )
        )
        return 0
    rows: list[dict[str, Any]] = []
    for problem in VOL:
        names = [o for o in OPT if not (problem == "inverter" and o == "OC")]
        for seed in range(a.starts):
            group = [run(problem, o, seed, 1.0, a.iterations) for o in names]
            best = min(g["objective"] for g in group)
            for g in group:
                g["forward_solves_to_1_percent_of_best"] = solves_to(g["path"], best + 0.01 * abs(best))
            rows += group
            for g in group:
                print(
                    f"{problem:10s} seed {seed} {g['optimiser']:6s} f {g['objective']:.5g} binary "
                    f"{g['objective_binary']:.5g} viol {g['violation']:.1e} "
                    f"stat {g['stationarity']:.1e} it {g['iterations']} fwd {g['forward_solves']} adj "
                    f"{g['adjoint_solves']} "
                    f"to 1% {g['forward_solves_to_1_percent_of_best']} {g['seconds']:.1f} s",
                    flush=True,
                )
    out: dict[str, Any] = {"iterations": a.iterations, "summary": {}, "mesh": [], "memory": {}}
    for problem in VOL:
        for o in OPT:
            g = [r for r in rows if r["problem"] == problem and r["optimiser"] == o]
            if not g:
                continue
            f, b = np.array([r["objective"] for r in g]), np.array([r["objective_binary"] for r in g])
            solid = [np.unpackbits(np.frombuffer(bytes.fromhex(r["solid"]), np.uint8)) for r in g]
            change = [float(np.logical_xor(solid[0], s).sum() / solid[0].sum()) for s in solid[1:]]
            to = [r["forward_solves_to_1_percent_of_best"] for r in g]
            out["summary"][f"{problem}/{o}"] = {
                "objective_median": float(np.median(f)),
                "objective_spread_over_best": float((f.max() - f.min()) / abs(f.min())),
                "binary_median": float(np.median(b)),
                "binary_spread_over_best": float((b.max() - b.min()) / abs(b.min())),
                "feasible_runs": sum(r["violation"] <= 1e-3 for r in g),
                "largest_violation": max(r["violation"] for r in g),
                "stationarity_median": float(np.median([r["stationarity"] for r in g])),
                "stationarity_largest": max(r["stationarity"] for r in g),
                "iterations": [r["iterations"] for r in g],
                "forward_solves_median": float(np.median([r["forward_solves"] for r in g])),
                "adjoint_solves_median": float(np.median([r["adjoint_solves"] for r in g])),
                "forward_solves_to_1_percent_of_best": to,
                "seconds_median": float(np.median([r["seconds"] for r in g])),
                "solid_changed_against_uniform_start": change,
            }
    for k in (2 / 3, 1.0, 4 / 3, 2.0):
        for o in OPT:
            r = run("mbb", o, 0, k, a.iterations)
            out["mesh"].append(
                {
                    key: r[key]
                    for key in (
                        "optimiser",
                        "elements",
                        "objective",
                        "objective_binary",
                        "stationarity",
                        "forward_solves",
                        "seconds",
                    )
                }
            )
            print("mesh", out["mesh"][-1], flush=True)
    if a.memory:
        for o in OPT:
            p = subprocess.run([sys.executable, __file__, "--one", o], capture_output=True, text=True, check=True)  # noqa: S603
            out["memory"][o] = json.loads(p.stdout.strip().splitlines()[-1])
            print("memory", o, out["memory"][o], flush=True)
    if a.scaling:
        out["scaling"] = scaling(a.iterations, a.starts)
    out["runs"] = [{k: v for k, v in r.items() if k not in ("path", "solid")} for r in rows]
    for k, v in out["summary"].items():
        print(k, json.dumps(v))
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
