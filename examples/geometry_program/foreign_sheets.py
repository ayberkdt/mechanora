"""Middle surfaces of parts that others have drawn (record GP_G6b, MS8).

    python examples/geometry_program/foreign_sheets.py LIBRARY CORPUS.json OUT.json

LIBRARY: a clone of the FreeCAD library (see ``foreign_parts.py``); CORPUS.json: what that script wrote. The 100 parts are
those of ``foreign_features.py``. Asked of each: is there a middle surface, how much of the volume do its walls explain,
does it hang together, does it become a mesh of quadrilaterals with the right areas. Every part has a process of its own."""
from __future__ import annotations

import json
import os
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def one(path: Path) -> dict:
    from toporlogy.cad.files import read_cad, write_cad
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.middle import NotThin, middle_of
    from toporlogy.fem.mesh.cad import cad_sheet
    from toporlogy.fem.mesh.planar import MeshingError
    a = read_cad(path)
    good = [p for p in a.parts.values() if p.solids and sound(examine(p))]
    p = max(good, key=lambda q: q.volume)
    out: dict = {"part": p.name, "faces": len(p.faces), "solids": len(p.solids)}
    t = time.time()
    try:
        m = middle_of(p)
    except NotThin as e:
        return {**out, "not thin": str(e), "seconds": round(time.time() - t, 1)}
    q = m.surface
    root = list(range(len(q.faces)))

    def top(i: int) -> int:
        while root[i] != i:
            i = root[i]
        return i
    for f in q.edge_faces:
        for g in f[1:]:
            root[top(f[0])] = top(g)
    out |= {"sheet": len(q.faces), "rest": round(m.rest, 4), "pieces": len({top(i) for i in range(len(q.faces))}), "notes": list(m.notes), "seconds": round(time.time() - t, 1)}
    if m.rest < 0.15:
        t, area = time.time(), sum(f.area for f in q.faces)
        try:
            with tempfile.TemporaryDirectory() as d:
                g = cad_sheet(write_cad(q, Path(d) / "m.brep"), (area / 3000) ** 0.5, wait=120.0)
            out["quads"] = len(g.quads)
        except MeshingError as e:
            out["mesh refused"] = str(e)
        out["mesh seconds"] = round(time.time() - t, 1)
    return out


def main() -> None:
    if sys.argv[1] == "--one":
        print("@@" + json.dumps(one(Path(sys.argv[2]))))
        return
    library, corpus, target = (Path(p) for p in sys.argv[1:4])
    known = json.loads(corpus.read_text(encoding="utf-8"))
    fit = sorted(k for k, v in known.items() if v.get("sound") and v.get("faces", 1e9) <= 600)
    pick = random.Random(20261231).sample(fit, min(100, len(fit)))
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    rows: dict[str, dict] = {}
    for p in pick:
        t = time.time()
        try:
            r = subprocess.run([sys.executable, __file__, "--one", str(library / p)], capture_output=True, text=True, timeout=300, env=env)
            line = next((x for x in r.stdout.splitlines() if x.startswith("@@")), None)
            rows[p] = json.loads(line[2:]) if line else {"failed": (r.stderr.strip().splitlines() or [str(r.returncode)])[-1][:300]}
        except subprocess.TimeoutExpired:
            rows[p] = {"failed": "limit of 300 s"}
        rows[p]["whole"] = round(time.time() - t, 1)
        target.write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
