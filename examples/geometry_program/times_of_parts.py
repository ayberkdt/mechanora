"""Where the time goes for parts that others have drawn, of 6 to 1700 faces (record GP_G15a).

    python examples/geometry_program/times_of_parts.py LIBRARY OUT.json [--source OTHER/src] [--parts 28] [--cells 6000]
    python examples/geometry_program/times_of_parts.py LIBRARY TWO.json --together 2 --beside OUT.json

LIBRARY is the clone that ``foreign_parts.py`` made; the names, numbers of faces and outcomes are those of
``docs/geometry_program/corpus.json``. Taken are the parts that became meshes there, spread evenly over the logarithm of
their number of faces. Every part runs in a process of its own with one thread and a limit of time, one after the other;
run it alone on the machine. ``--source`` takes the library from another place, for a comparison before and after."""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LIMIT = 300.0
ONE = """
import json, os, sys, warnings
warnings.filterwarnings("ignore")
from toporlogy.execution.part_times import part_times
r = part_times(sys.argv[1], float(sys.argv[2]), tell=lambda k, v: print("@@" + json.dumps([k, v]), flush=True))
print("##" + json.dumps({**{k: v for k, v in r.items() if k != "stages"}, "processor seconds": sum(os.times()[:4])}), flush=True)
"""


def picked(n: int) -> list[tuple[int, str]]:
    """``n`` parts, spread over the logarithm of their number of faces."""
    files = json.loads((ROOT / "docs" / "geometry_program" / "corpus.json").read_text(encoding="utf-8"))["files"]
    good = sorted((v["faces"], k) for k, v in files.items() if v["outcome"] == "meshed" and v["faces"] >= 6 and v["seconds"] < 120)
    at = [math.log(f) for f, _ in good]
    out: list[tuple[int, str]] = []
    for i in range(n):
        want = at[0] + (at[-1] - at[0]) * i / (n - 1)
        rest = [g for g in range(len(good)) if good[g] not in out]
        out.append(good[min(rest, key=lambda g: (abs(at[g] - want), good[g][1]))])
    return sorted(out)


def measured(name: str, a: argparse.Namespace, env: dict[str, str]) -> dict:
    """One part in a process of its own."""
    t, why = time.time(), None
    try:
        r = subprocess.run([sys.executable, "-c", ONE, str(a.library / name), str(a.cells)], capture_output=True, text=True, timeout=LIMIT, env=env)
        text, why = r.stdout, None if r.returncode == 0 else f"the process ended with {r.returncode}: {r.stderr[-200:]}"
    except subprocess.TimeoutExpired as e:
        text, why = (e.stdout.decode() if isinstance(e.stdout, bytes) else e.stdout or ""), f"limit of {LIMIT:.0f} s"
    stages = dict(json.loads(x[2:]) for x in text.splitlines() if x.startswith("@@"))
    about = next((json.loads(x[2:]) for x in text.splitlines() if x.startswith("##")), {})
    return {**about, "stages": stages, "why": why, "seconds": round(time.time() - t, 1)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("library", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--source", type=Path, default=ROOT / "src")
    ap.add_argument("--parts", type=int, default=28)
    ap.add_argument("--cells", type=float, default=6000)
    ap.add_argument("--together", type=int, default=1, help="so many parts at the same time; OUT gets the time of all of them and whether the numbers are those of --beside")
    ap.add_argument("--beside", type=Path, help="with --together: what the same parts gave one after the other")
    a = ap.parse_args()
    env = {**os.environ, "PYTHONPATH": str(a.source), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    if a.together > 1:
        alone = json.loads(a.beside.read_text(encoding="utf-8"))
        names = [n for n in alone if alone[n]["why"] is None]
        t = time.time()
        with ThreadPoolExecutor(a.together) as pool:
            got = dict(zip(names, pool.map(lambda n: measured(n, a, env), names), strict=True))
        wall = time.time() - t

        def said(r: dict) -> dict:
            return {k: v.get("what") for k, v in r["stages"].items() if k != "store"}                                 # its files are packed and differ in size
        out = {"together": a.together, "parts": len(names), "wall seconds": round(wall, 1), "one after the other": round(sum(alone[n]["seconds"] for n in names), 1),
               "other numbers": [n for n in names if said(got[n]) != said(alone[n])], "ended early": [n for n in names if got[n]["why"]]}
        a.out.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(out)
        return
    got = json.loads(a.out.read_text(encoding="utf-8")) if a.out.is_file() else {}
    for faces, name in picked(a.parts):
        if name in got:
            continue
        got[name] = {"faces of the file": faces, **measured(name, a, env)}
        a.out.write_text(json.dumps(got, indent=1, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")
        print(faces, name.split("/")[-1], got[name]["seconds"], "s", got[name]["why"] or "", flush=True)


if __name__ == "__main__":
    main()
