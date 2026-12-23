"""P16: is the effect of P12 a property of toporlogy? The same question put to another package, topoptlab (GPL-3).

Isolated prototype. Four examples that topoptlab ships run three times on ONE machine with the code paths that NumPy,
OpenBLAS and MKL choose on three kinds of processor. topoptlab is only executed; none of its code is copied here.
Compared are the objective history and the elements that change between solid and void (threshold 1/2).

Limits: one machine, small grids chosen by me, one start per example; the stress example stops at the iteration limit
(400).

Usage: python p16_external_package_other_processor.py --source <topoptlab clone> --work <folder> [--evaluate-only]
       [--json results/p16.json]
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np

from p12_same_input_other_processor import PATHS

EX = "examples/topology_optimization/"
CASES = {
    "heat": (EX + "compliance_minimization/heatplate2d.py", "80 40 0.4 2.4 3.0 0 0 1 1", "heatplate_2d.vtk"),
    "mbb": (EX + "compliance_minimization/mbb_beam2d.py", "120 40 0.5 2.4 3.0 1 0 1 1", "mbb_2d.vtk"),
    "inverter": (
        EX + "compliant_mechanisms/force_inverter2d.py",
        "120 60 0.3 1.8 3.0 0 0 1 1",
        "force-inverter_2d.vtk",
    ),
    "lbracket": (EX + "stress_constraint/Lbracket.py", "50 50 0.3 2.5 3.0 1 400 1 1 0", "Lbracket_it0400.vtk"),
}


def run_all(source: Path, work: Path) -> None:
    for name, (script, args, _) in CASES.items():
        for kind, env in PATHS.items():
            d = work / f"{name}__{kind}"
            d.mkdir(parents=True, exist_ok=True)
            e = {
                **os.environ,
                "PYTHONPATH": str(source),
                "OMP_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
                "MPLBACKEND": "Agg",
                **env,
            }
            with open(d / "out.txt", "w", encoding="utf-8") as f:
                subprocess.run(  # noqa: S603
                    [sys.executable, str(source / script), *args.split()],
                    cwd=d,
                    env=e,
                    stdout=f,
                    stderr=subprocess.STDOUT,
                    timeout=1200,
                    check=False,
                )


def history(path: Path) -> np.ndarray:
    """Objective per iteration, as printed by the package (ten decimals)."""
    text = re.sub(r"\s+", " ", path.read_text(encoding="utf-8", errors="replace"))
    return np.array([float(m) for m in re.findall(r"it\.: \d+ obj\.: (-?[0-9.]+(?:e[+-]?\d+)?)", text)])


def cell_field(path: Path, name: str) -> np.ndarray:
    raw = path.read_bytes()
    raw = raw[raw.index(b"CELL_DATA") :]
    m = re.search(rb"\n" + name.encode() + rb" 1 (\d+) double\n", raw)
    assert m, (path, name)
    return np.frombuffer(raw, ">f8", int(m.group(1)), m.end()).astype(float)


def evaluate(work: Path) -> list[dict[str, Any]]:
    rows = []
    for name, (_, _, vtk) in CASES.items():
        h, x = {}, {}
        for k in PATHS:
            h[k], x[k] = history(work / f"{name}__{k}" / "out.txt"), cell_field(work / f"{name}__{k}" / vtk, "x")
        n = min(map(len, h.values()))
        H = np.array([h[k][:n] for k in PATHS])
        spread = np.ptp(H, axis=0) / np.maximum(np.abs(H).min(axis=0), 1e-300)
        first = {f"{t:g}": (int(np.argmax(spread > t)) + 1 if (spread > t).any() else None) for t in (1e-9, 1e-6, 1e-3)}
        solid = [x[k] >= 0.5 for k in PATHS]
        flip = max(
            (solid[a] != solid[b]).sum() / max(1, min(solid[a].sum(), solid[b].sum()))
            for a, b in ((0, 1), (0, 2), (1, 2))
        )
        rows.append(
            {
                "example": name,
                "elements": int(x["native"].size),
                "iterations": [len(h[k]) for k in PATHS],
                "final_objective": [float(h[k][-1]) for k in PATHS],
                "objective_spread": float(spread[-1]),
                "largest_spread_on_the_way": float(spread.max()),
                "first_iteration_with_spread_above": first,
                "changed_solid_share": float(flip),
                "max_density_difference": float(max(np.abs(x["haswell"] - x[k]).max() for k in ("native", "sse"))),
            }
        )
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", type=Path)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--evaluate-only", action="store_true")
    ap.add_argument("--json", default="")
    a = ap.parse_args()
    if not a.evaluate_only:
        run_all(a.source, a.work)
    rows = evaluate(a.work)
    for r in rows:
        print(
            f"{r['example']:10s} {r['iterations']} objective {r['objective_spread']:.1e} (largest on the way "
            f"{r['largest_spread_on_the_way']:.1e}), "
            f"solid changed {100 * r['changed_solid_share']:.2f} %, first above "
            f"{r['first_iteration_with_spread_above']}"
        )
    if a.json:
        Path(a.json).write_text(
            json.dumps(
                {
                    "package": "topoptlab (heat, mbb, inverter: 1.0.0 from PyPI; lbracket: git c1a30bc, 2026-05-31)",
                    "code_paths": list(PATHS),
                    "examples": rows,
                },
                indent=1,
            ),
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
