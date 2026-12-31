"""Parts of others that did not become a mesh: tried again with finer cells where the mesh failed (record GP_G7f, AG5).

    python examples/geometry_program/foreign_meshes.py LIBRARY docs/geometry_program/meshed_again.json

LIBRARY: the FreeCAD library as ``foreign_parts.py`` has fetched it (CC-BY 3.0, each part by its own author; none is
copied). Taken are the parts whose outcome in ``docs/geometry_program/corpus.json`` is "not meshed": of each file the
largest sound solid, with cells of a fifteenth of its diagonal, coarser only if there would be more than 200 000. Every
part and element in a process of its own with a limit of time and memory. ``--again`` repeats what was stopped."""
from __future__ import annotations

import argparse
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LIMIT, MEMORY = 300.0, 14 * 2 ** 30                                    # address space; the packages reserve 5 of it


def one(path: Path, element: str) -> dict:
    import numpy as np

    from toporlogy.cad.files import read_cad
    from toporlogy.cad.findings import examine, sound
    from toporlogy.fem.mesh import kernels as kn
    from toporlogy.fem.mesh.planar import TooManyCells
    from toporlogy.fem.mesh.quadrature import rule
    from toporlogy.workflow.meshing import mesh_part
    good = [p for p in read_cad(path).parts.values() if p.solids and sound(examine(p, deep=len(p.faces) <= 60))]
    part = max(good, key=lambda q: (len(q.solids) == 1, q.volume))
    size = float(np.linalg.norm(part.box[1] - part.box[0]))
    for share in (15.0, 6.0, 2.0):
        try:
            pm = mesh_part(part, size / share, element)
        except TooManyCells as e:
            why = str(e)
            continue
        m = pm.mesh
        volume = float(kn.geometry(m.ref, m.cell_points(), rule(m.ref.cell, 2 * m.ref.degree)).dV.sum())
        return {"outcome": "meshed", "why": "", "cells": len(m.cells), "volume": volume / part.volume - 1.0, "share": share, "finer": len(pm.plan),
                "plan": [str(q) for q in pm.plan]}
    return {"outcome": "not meshed", "why": why}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("library", type=Path)
    ap.add_argument("out", type=Path, nargs="?")
    ap.add_argument("--one", nargs=2)
    ap.add_argument("--again", action="store_true")
    a = ap.parse_args()
    if a.one:
        resource.setrlimit(resource.RLIMIT_AS, (MEMORY, MEMORY))
        try:
            print("@@" + json.dumps(one(Path(a.one[0]), a.one[1])))
        except Exception as e:                                   # noqa: BLE001 - the reason is the result
            print("@@" + json.dumps({"outcome": "not meshed", "why": f"{type(e).__name__}: {e}"[:300]}))
        return
    corpus = json.loads((ROOT / "docs" / "geometry_program" / "corpus.json").read_text(encoding="utf-8"))["files"]
    files: dict[str, dict] = json.loads(a.out.read_text(encoding="utf-8"))["files"] if a.again else {}
    for name in [k for k, v in corpus.items() if v["outcome"] == "not meshed"]:
        files.setdefault(name, {})
        for element in ("T4", "T10"):
            if a.again and files[name][element]["outcome"] != "stopped":
                continue
            t = time.time()
            try:
                r = subprocess.run([sys.executable, __file__, str(a.library), "--one", str(a.library / name), element], capture_output=True, text=True,
                                   timeout=LIMIT, env={**os.environ, "OMP_NUM_THREADS": "1"})
                said = [x for x in r.stdout.splitlines() if x.startswith("@@")]
                got = json.loads(said[-1][2:]) if said else {"outcome": "stopped", "why": f"the process ended with {r.returncode}"}
            except subprocess.TimeoutExpired:
                got = {"outcome": "stopped", "why": f"limit of {LIMIT:.0f} s"}
            files[name][element] = {**got, "seconds": round(time.time() - t, 1)}
            print(name.split("/")[-1], element, files[name][element]["outcome"], files[name][element].get("finer", ""), files[name][element]["why"][:120], flush=True)
    a.out.write_text(json.dumps({"what": __doc__.splitlines()[0], "limits": {"seconds": LIMIT, "bytes": MEMORY, "cells": 200000},
                                 "machine": f"{platform.machine()}, {os.cpu_count()} processors, Python {platform.python_version()}", "files": files}, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
