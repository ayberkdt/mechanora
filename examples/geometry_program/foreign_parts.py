"""Files that others have drawn: read, examined, measured twice and meshed (record GP_G2, RC1).

    git clone --filter=blob:none --no-checkout --depth 1 https://github.com/FreeCAD/FreeCAD-library.git LIBRARY
    python examples/geometry_program/foreign_parts.py LIBRARY OUT.json

The parts of the FreeCAD library are CC-BY 3.0, each by its own author (see the commits there); none is copied into this
repository. The sample is drawn by lot from every category (seed 20261229) and fetched by git. Every file is handled in a
process of its own with a limit of time and memory, so that a crash of the kernel is an entry in the table and no more.

What is asked of each file: does it arrive (all faces and solids that its text names); is every solid of it sound; how far
is the volume that the kernel's surfaces give from the one that the text of the file gives without any kernel; does the
largest sound solid become a mesh of tetrahedra (gmsh) with the right volume."""
from __future__ import annotations

import argparse
import collections
import json
import os
import random
import resource
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LIMIT, MEMORY = 150.0, 5 * 2 ** 30


def drawn(library: Path) -> list[str]:
    """Names of the sample, fetched if they are not there."""
    names = subprocess.run(["git", "ls-tree", "-r", "--name-only", "HEAD"], cwd=library, capture_output=True, text=True, check=True).stdout.splitlines()
    kinds = collections.defaultdict(list)
    for p in sorted(n for n in names if not n.startswith('"') and n.lower().endswith((".step", ".stp"))):
        kinds["/".join(p.split("/")[:2])].append(p)
    rng, pick = random.Random(20261229), []
    for c in sorted(kinds):
        n = len(kinds[c])
        pick += rng.sample(kinds[c], min(n, 1 if n < 4 else 2 if n < 12 else 3 if n < 40 else 6))
    if any(not (library / p).is_file() for p in pick):
        subprocess.run(["git", "checkout", "-q", "HEAD", "--", *pick], cwd=library, check=True)
    return pick


def one(path: Path) -> dict:
    """Everything about one file."""
    from toporlogy.cad.files import read_cad
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.step_measures import text_measures
    from toporlogy.cad.step_text import StepText
    out: dict = {"stage": "read", "times": {}}
    t = time.time()

    def done(stage: str) -> None:
        nonlocal t
        out["times"][stage] = round(time.time() - t, 2)
        t = time.time()
        print("@@" + json.dumps(out), flush=True)
    a = read_cad(path)
    out |= {"schema": a.source.schema, "program": a.source.program, "unit": a.source.unit, "parts": len(a.parts), "instances": len(a.instances), "levels": a.levels,
            "named": sum(k.split("(")[0] not in ("part", "") for k in a.parts), "faces": sum(len(p.faces) for p in a.parts.values()), "solids": sum(len(p.solids) for p in a.parts.values()),
            "left_out": [[x.level, x.what, x.number] for x in a.source.left_out], "complete": a.source.complete,
            "materials": sum(p.material is not None for p in a.parts.values()), "coloured": sum(p.colour is not None or any(f.colour for f in p.faces) for p in a.parts.values()),
            "surfaces": dict(collections.Counter(f.kind for p in a.parts.values() for f in p.faces)), "stage": "measured"}
    volume = {k: [float(p.volume), float(p.errors["volume"])] if p.solids else None for k, p in a.parts.items()}
    done("read")
    text = text_measures(StepText.read(path))
    theirs = [m for m in text.values() if not m.missing]
    ours = [v for v in volume.values() if v is not None]
    pairs = []
    for m in theirs:                                             # the names may repeat: the nearest volume is the partner
        k = min(range(len(ours)), key=lambda i: abs(ours[i][0] - m.volume), default=None)
        if k is not None:
            pairs.append(abs(ours[k][0] - m.volume) / max(abs(m.volume), 1e-300))
    out |= {"text_parts": len(text), "text_measured": len(theirs), "text_missing": dict(sum((collections.Counter(m.missing) for m in text.values()), collections.Counter())),
            "worst": max(pairs, default=None), "volume": sum(v[0] for v in ours), "volume_error": sum(v[1] for v in ours), "stage": "text"}
    done("text")
    found, good = collections.Counter(), []
    for k, p in a.parts.items():
        f = examine(p, deep=len(p.faces) <= 60)
        found.update({x.code for x in f})
        out.setdefault("errors", []).extend(f"{k}: {x}"[:200] for x in f if x.level == "error")
        if sound(f) and p.solids:
            good.append(p)
    out |= {"found": dict(found), "sound": len(good), "with_solids": sum(bool(p.solids) for p in a.parts.values()), "stage": "examined"}
    out["errors"] = out.get("errors", [])[:6]
    done("examine")
    if good:
        import tempfile

        import numpy as np

        from toporlogy.cad.files import write_cad
        from toporlogy.fem.mesh.cad import cad_mesh
        p = max(good, key=lambda q: (len(q.solids) == 1, q.volume))
        size = float(((p.box[1] - p.box[0]) ** 2).sum() ** 0.5)
        with tempfile.TemporaryDirectory() as d:
            f = write_cad(p, Path(d) / "part.brep")
            for share in (15.0, 6.0, 2.0):                      # coarser when there would be more than 200 000 cells
                try:
                    mesh, _ = cad_mesh(f, size / share, "T4")
                    X = mesh.points[mesh.cells]
                    v = float(np.linalg.det(X[:, 1:] - X[:, :1]).sum() / 6.0)
                    out |= {"mesh_cells": len(mesh.cells), "mesh_volume": v / p.volume - 1.0, "mesh_share": share}
                    out.pop("mesh_failed", None)
                    break
                except Exception as e:                          # noqa: BLE001 - the reason is the result
                    out["mesh_failed"] = f"{type(e).__name__}: {e}"[:300]
                    if type(e).__name__ != "TooManyCells":
                        break
        out["stage"] = "meshed"
        done("mesh")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("library", type=Path)
    ap.add_argument("out", type=Path, nargs="?")
    ap.add_argument("--one", type=Path)
    a = ap.parse_args()
    if a.one:
        resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
        try:
            one(a.one)
        except Exception as e:                                   # noqa: BLE001 - the reason is the result
            print("@@" + json.dumps({"stage": "failed", "why": f"{type(e).__name__}: {e}"[:300]}), flush=True)
        return
    pick = drawn(a.library)

    def run(p: str) -> tuple[str, dict]:
        t, why = time.time(), None
        try:
            r = subprocess.run([sys.executable, __file__, str(a.library), "--one", str(a.library / p)], capture_output=True, text=True, timeout=LIMIT,
                               env={**os.environ, "OMP_NUM_THREADS": "1"})
            text, why = r.stdout, None if r.returncode == 0 else f"the process ended with {r.returncode}"
        except subprocess.TimeoutExpired as e:
            text, why = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else e.stdout or "", f"limit of {LIMIT:.0f} s"
        steps = [json.loads(x[2:]) for x in text.splitlines() if x.startswith("@@")]
        out: dict = {}
        for s in steps:
            out |= s
        if why:
            out["stopped"] = why
        return p, {**out, "kB": (a.library / p).stat().st_size // 1024, "seconds": round(time.time() - t, 1)}
    rows = {}
    with ThreadPoolExecutor(2) as pool:
        for p, r in pool.map(run, pick):
            rows[p] = r
            if a.out:
                a.out.write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf-8")
    print(len(rows), "files")


if __name__ == "__main__":
    main()
