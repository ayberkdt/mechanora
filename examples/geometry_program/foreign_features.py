"""Features and suggestions on parts that others have drawn, and pictures to judge them by eye (record GP_G4, FE9).

    python examples/geometry_program/foreign_features.py LIBRARY CORPUS.json OUT.json PICTURES

LIBRARY: a clone of the FreeCAD library (see ``foreign_parts.py``); CORPUS.json: what that script wrote. 100 files are
drawn by lot (seed 20261231) from those with at most 600 faces and at least one sound solid; the largest sound part of
each is looked at. From all features of all parts 40 are drawn by lot (seed 20261232) and painted red on their part, seen
from two sides."""
from __future__ import annotations

import collections
import json
import os
import random
import subprocess
import sys
import time
from pathlib import Path

import numpy as np


def one(path: Path) -> dict:
    from toporlogy.cad.features import find_features
    from toporlogy.cad.files import read_cad
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.patterns import patterns
    from toporlogy.cad.suggestions import suggestions_for
    a = read_cad(path)
    good = [p for p in a.parts.values() if p.solids and sound(examine(p))]
    p = max(good, key=lambda q: q.volume)
    t = time.time()
    f = find_features(p)
    seconds = time.time() - t
    s = suggestions_for(f)
    before = p.fingerprint
    return {"part": p.name, "faces": len(p.faces), "seconds": round(seconds, 2), "features": dict(f.count), "rest": len(f.rest), "patterns": [str(q) for q in patterns(f)],
            "suggestions": dict(collections.Counter(q.kind for q in s)), "screws": sorted({q.name for q in s if q.kind in ("screw", "tapped hole")}), "unchanged": p.fingerprint == before,
            "text": [str(q) for q in f.items]}


def paint(part, faces: tuple[int, ...], target: Path, side: int = 420) -> None:
    """The part in grey with some faces in red, from two opposite corners, by a depth buffer."""
    from toporlogy.cad.tessellation import triangles_of
    lo, hi = part.box
    size = float(np.linalg.norm(hi - lo))
    t = triangles_of(part, 4e-3 * size, angle=0.5)
    X = t.points[t.cells]
    N = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    N /= np.maximum(np.linalg.norm(N, axis=1, keepdims=True), 1e-300)
    red = np.isin(t.face, faces)
    views = []
    for d in (np.array([1.0, 0.8, 0.7]), np.array([-1.0, -0.7, -0.8])):
        d = d / np.linalg.norm(d)
        x = np.cross([0.0, 0.0, 1.0], d)
        x /= np.linalg.norm(x)
        y = np.cross(d, x)
        c = 0.5 * (lo + hi)
        P = np.stack([(X - c) @ x, (X - c) @ y, (X - c) @ d], axis=2) / size
        U = (P[..., :2] * 0.95 + 0.5) * side
        picture, depth = np.full((side, side, 3), 255.0), np.full((side, side), -np.inf)
        light = 0.35 + 0.65 * np.abs(N @ d)
        for k in np.flatnonzero(N @ d > 0):
            (a0, b0), (a1, b1) = np.floor(U[k].min(axis=0)).astype(int), np.ceil(U[k].max(axis=0)).astype(int)
            i, j = np.meshgrid(np.arange(max(a0, 0), min(a1 + 1, side)), np.arange(max(b0, 0), min(b1 + 1, side)))
            A, B, C = U[k]
            det = (B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0])
            if abs(det) < 1e-12 or not i.size:
                continue
            q = np.stack([i + 0.5 - A[0], j + 0.5 - A[1]])
            v = (q[0] * (C[1] - A[1]) - q[1] * (C[0] - A[0])) / det
            w = (q[1] * (B[0] - A[0]) - q[0] * (B[1] - A[1])) / det
            z = P[k, 0, 2] + v * (P[k, 1, 2] - P[k, 0, 2]) + w * (P[k, 2, 2] - P[k, 0, 2])
            on = (v >= -1e-6) & (w >= -1e-6) & (v + w <= 1 + 1e-6)
            on &= z > depth[j, i]
            depth[j[on], i[on]] = z[on]
            picture[j[on], i[on]] = np.array([225.0, 40.0, 30.0] if red[k] else [165.0, 170.0, 178.0]) * light[k]
        views.append(picture[::-1])
    from PIL import Image
    Image.fromarray(np.concatenate(views, axis=1).clip(0, 255).astype(np.uint8)).save(target)


def main() -> None:
    if sys.argv[1] == "--one":
        print("@@" + json.dumps(one(Path(sys.argv[2]))))
        return
    if sys.argv[1] == "--paint":
        from toporlogy.cad.files import read_cad
        part = read_cad(sys.argv[2]).parts[sys.argv[3]]
        paint(part, tuple(map(int, sys.argv[4].split())), Path(sys.argv[5]))
        return
    library, corpus, target, pictures = (Path(p) for p in sys.argv[1:5])
    known = json.loads(corpus.read_text(encoding="utf-8"))
    fit = sorted(k for k, v in known.items() if v.get("sound") and v.get("faces", 1e9) <= 600)
    rng = random.Random(20261231)
    pick = rng.sample(fit, min(100, len(fit)))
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
    every = [(p, i) for p in sorted(rows) for i in range(len(rows[p].get("text", ())))]
    pictures.mkdir(parents=True, exist_ok=True)
    sample = []
    for n, (p, i) in enumerate(random.Random(20261232).sample(every, min(40, len(every)))):
        text = rows[p]["text"][i]
        faces = text.rsplit("faces ", 1)[1]
        subprocess.run([sys.executable, __file__, "--paint", str(library / p), rows[p]["part"], faces, str(pictures / f"{n:02d}.png")], env=env, timeout=300, check=False)
        sample.append({"number": n, "file": p, "feature": text})
    (pictures / "sample.json").write_text(json.dumps(sample, indent=1, ensure_ascii=False), encoding="utf-8")
    print(len(rows), "parts,", len(every), "features")


if __name__ == "__main__":
    main()
