"""P12: the same input, the same versions, another processor: how often is the optimised design another one?

Isolated prototype. Every example of the repository runs three times on ONE machine with the code paths that NumPy,
OpenBLAS, MKL and torch choose on three kinds of processor (AVX2, native = AVX-512 here, SSE4). The runs differ only
in rounding. Compared are the objective and the elements that change between solid and void (threshold 1/2).

Limits: one machine, one version of every library, one start per example, post-processing removed. Repeated runs with
the same code path are identical bit for bit (checked by hand for three examples), so every difference is due to
rounding.

Usage: python p12_same_input_other_processor.py --repo <toporlogy> --work <folder> [--evaluate-only] [--json
       results/p12.json]
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np

A512 = "AVX512F AVX512CD AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL AVX512_SPR"
PATHS = {
    "haswell": {
        "OPENBLAS_CORETYPE": "Haswell",
        "NPY_DISABLE_CPU_FEATURES": A512,
        "ATEN_CPU_CAPABILITY": "avx2",
        "MKL_ENABLE_INSTRUCTIONS": "AVX2",
    },
    "native": {},
    "sse": {
        "OPENBLAS_CORETYPE": "Nehalem",
        "NPY_DISABLE_CPU_FEATURES": A512 + " AVX2 FMA3",
        "ATEN_CPU_CAPABILITY": "default",
        "MKL_ENABLE_INSTRUCTIONS": "SSE4_2",
    },
}


def run_all(repo: Path, work: Path) -> None:
    import yaml

    for src in sorted((repo / "examples" / "research").glob("*.yaml")) + sorted((repo / "examples").glob("*.yaml")):
        cfg = yaml.safe_load(src.read_text(encoding="utf-8"))
        cfg.pop("post", None)
        y = work / src.name
        y.write_text(yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True), encoding="utf-8")
        for kind, env in PATHS.items():
            e = {**os.environ, "PYTHONPATH": str(repo / "src"), "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", **env}
            subprocess.run(  # noqa: S603
                [sys.executable, "-m", "toporlogy", "run", str(y), "--out", str(work / f"{src.stem}__{kind}"), "-q"],
                env=e,
                capture_output=True,
                timeout=900,
                check=False,
            )


def evaluate(work: Path) -> list[dict[str, Any]]:
    rows = []
    for n in sorted({d.name.split("__")[0] for d in work.glob("*__*") if d.is_dir() and not d.name.startswith("rep_")}):
        s, x = {}, {}
        for k in PATHS:
            d = work / f"{n}__{k}"
            if (d / "summary.json").is_file():
                s[k] = json.loads((d / "summary.json").read_text(encoding="utf-8"))
                x[k] = np.asarray(np.load(d / "result.npz")["xphys"], float).ravel()
        if len(s) < 3:
            continue
        f = np.array([s[k]["objective"] for k in PATHS])
        solid = [x[k] >= 0.5 for k in PATHS]
        flip = max(
            (solid[a] != solid[b]).sum() / max(1, min(solid[a].sum(), solid[b].sum()))
            for a, b in ((0, 1), (0, 2), (1, 2))
        )
        rows.append(
            {
                "example": n,
                "objective": f.tolist(),
                "objective_spread": float(np.ptp(f) / abs(f).min()),
                "changed_solid_share": float(flip),
                "max_density_difference": float(max(np.abs(x["haswell"] - x[k]).max() for k in ("native", "sse"))),
                "iterations": [int(s[k]["iterations"]) for k in PATHS],
                "status": sorted({str(s[k]["status"]) for k in PATHS}),
            }
        )
    return sorted(rows, key=lambda r: -r["changed_solid_share"])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--evaluate-only", action="store_true")
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    if not a.evaluate_only:
        a.work.mkdir(parents=True, exist_ok=True)
        run_all(a.repo, a.work)
    rows = evaluate(a.work)
    print(f"{'example':34s}{'solid changed':>14s}{'objective':>11s}  iterations")
    for r in rows:
        print(
            f"{r['example']:34s}{100 * r['changed_solid_share']:13.2f}%{r['objective_spread']:11.1e}  "
            f"{r['iterations']} {r['status']}"
        )
    base = [r for r in rows if not r["example"].endswith("_long")]
    print(
        f"{len(base)} examples: objective within 1e-6 in {sum(r['objective_spread'] <= 1e-6 for r in base)}, a "
        f"changed element in "
        f"{sum(r['changed_solid_share'] > 0 for r in base)}, more than 1 % of the solid changed in "
        f"{sum(r['changed_solid_share'] > 0.01 for r in base)}"
    )
    if a.json:
        Path(a.json).write_text(json.dumps({"code_paths": list(PATHS), "examples": rows}, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
