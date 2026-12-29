"""How far beams and shells are off, against solids (record GP_G6d).

    python examples/geometry_program/idealizations.py OUT.json SEED NUMBER [KNOWN.json]

Parts are drawn by lot from ten families: bars, angles, channels, Z and I sections, hats, boxes, round tubes, plates with
ribs, conical tubes; with a seed from 1000 on from four others: T and cross sections, channels with lips, boxes of two
cells. One end is held, the other takes a force of 100 N along each axis; the work of the three loads and
four natural frequencies are compared. The solids are sections in T6 cells, pushed along the part or turned about its
axis to T10 cells that are not larger than a wall is thick by much; for some parts cells of 0.7 times the size show what
they are worth. With KNOWN.json, an earlier file of the same seed, its solids are taken and only the beams and shells
are computed again."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad.kernel import occ
from toporlogy.cad.model import cad_part
from toporlogy.core.drawing import Outline, polygon
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import extrude, revolve
from toporlogy.fem.structure import static_solution
from toporlogy.workflow.idealize import Question, answer_by

STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
FAMILIES = ("bar", "angle", "channel", "zed", "I section", "hat", "box", "round tube", "ribbed plate", "conical tube")
OTHERS = ("tee", "cross", "lipped channel", "two cells")
"""Families for seeds from 1000 on: the weights of the doubt have never seen them."""


def section(kind: str, rng: Any) -> tuple[list[list[tuple[float, float]]], float]:
    """Loops of a section (the outer one first) and its thickness."""
    t = float(rng.uniform(1.5, 4.0))
    b, h = float(rng.uniform(20, 60)), float(rng.uniform(20, 60))
    if kind == "bar":
        t = float(rng.uniform(6, 14))
        return [[(0, 0), (t, 0), (t, b / 2), (0, b / 2)]], t
    if kind == "angle":
        return [[(0, 0), (b, 0), (b, t), (t, t), (t, h), (0, h)]], t
    if kind == "channel":
        return [[(0, 0), (b, 0), (b, t), (t, t), (t, h - t), (b, h - t), (b, h), (0, h)]], t
    if kind == "zed":
        return [[(0, 0), (b, 0), (b, t), (t, t), (t, h), (t - b, h), (t - b, h - t), (0, h - t)]], t
    if kind == "I section":
        m = b / 2
        return [[(0, 0), (b, 0), (b, t), (m + t / 2, t), (m + t / 2, h - t), (b, h - t), (b, h), (0, h), (0, h - t), (m - t / 2, h - t), (m - t / 2, t), (0, t)]], t
    if kind == "hat":
        f = 0.6 * b
        return [[(0, 0), (f, 0), (f, h - t), (f + b, h - t), (f + b, 0), (2 * f + b, 0), (2 * f + b, t), (f + b + t, t), (f + b + t, h), (f - t, h), (f - t, t), (0, t)]], t
    if kind == "tee":
        m = b / 2
        return [[(0, 0), (b, 0), (b, t), (m + t / 2, t), (m + t / 2, h), (m - t / 2, h), (m - t / 2, t), (0, t)]], t
    if kind == "cross":
        m, n = b / 2, h / 2
        return [[(m - t / 2, 0), (m + t / 2, 0), (m + t / 2, n - t / 2), (b, n - t / 2), (b, n + t / 2), (m + t / 2, n + t / 2), (m + t / 2, h), (m - t / 2, h),
                 (m - t / 2, n + t / 2), (0, n + t / 2), (0, n - t / 2), (m - t / 2, n - t / 2)]], t
    if kind == "lipped channel":
        c = 0.35 * h
        return [[(0, 0), (b, 0), (b, c), (b - t, c), (b - t, t), (t, t), (t, h - t), (b - t, h - t), (b - t, h - c), (b, h - c), (b, h), (0, h)]], t
    if kind == "two cells":
        m = 0.45 * b
        return [[(0, 0), (b, 0), (b, h), (0, h)], [(t, t), (m, t), (m, h - t), (t, h - t)], [(m + t, t), (b - t, t), (b - t, h - t), (m + t, h - t)]], t
    if kind == "box":
        return [[(0, 0), (b, 0), (b, h), (0, h)], [(t, t), (b - t, t), (b - t, h - t), (t, h - t)]], t
    n = int(rng.integers(1, 4))                                                                       # a plate with ribs
    w, r = 3.0 * b, float(rng.uniform(8, 30))
    at = [(k + 0.5) * w / n for k in range(n)]
    P = [(0.0, 0.0), (w, 0.0), (w, t)]
    for x in at[::-1]:
        P += [(x + t / 2, t), (x + t / 2, t + r), (x - t / 2, t + r), (x - t / 2, t)]
    return [[*P, (0.0, t)]], t


def drawn(K: Any, loops: list[list[tuple[float, float]]], L: float) -> Any:
    faces = []
    for p in loops:
        w = K.BRepBuilderAPI_MakePolygon()
        for x, y in p:
            w.Add(K.gp_Pnt(float(x), float(y), 0.0))
        w.Close()
        faces.append(w.Wire())
    f = K.BRepBuilderAPI_MakeFace(faces[0])
    for inner in faces[1:]:
        inner.Reverse()
        f.Add(inner)
    return K.BRepPrimAPI_MakePrism(f.Face(), K.gp_Vec(0.0, 0.0, L)).Shape()


def family(seed: int, number: int) -> str:
    names = OTHERS if seed >= 1000 else FAMILIES
    return names[number % len(names)]


def one(seed: int, number: int, known: dict | None = None) -> dict:
    rng = np.random.default_rng([seed, number])
    kind = family(seed, number)
    K = occ()
    if kind in ("round tube", "conical tube"):
        t, R = float(rng.uniform(1.2, 5.0)), float(rng.uniform(12, 35))
        L = R * float(rng.uniform(2.5, 16))
        R2 = R if kind == "round tube" else R * float(rng.uniform(0.6, 0.85))

        def body(a: float, b: float) -> Any:
            return K.BRepPrimAPI_MakeCylinder(a, L).Shape() if a == b else K.BRepPrimAPI_MakeCone(a, b, L).Shape()
        shape = K.BRepAlgoAPI_Cut(body(R, R2), body(R - t, R2 - t)).Shape()
        o, size = Outline(polygon([(R - t, 0), (R, 0), (R2, L), (R2 - t, L)])), max(t, L / 45)

        def solid(h: float) -> Any:
            return revolve(mesh_outline(o, h * size, "T6", layers=1.0), 360.0, max(16, round(24 / h)))
        d = 2 * R
    else:
        loops, t = section(kind, rng)
        P = np.array(loops[0])
        d = float(np.linalg.norm(np.ptp(P, axis=0)))
        L = d * float(rng.uniform(1.0, 2.5) if kind == "ribbed plate" else rng.uniform(1.8, 12))
        shape = drawn(K, loops, L)
        o = Outline(polygon(loops[0]))
        for q in loops[1:]:
            o.hole(polygon(q))
        size = 1.8 * t if kind != "bar" else t / 2

        def solid(h: float) -> Any:
            rows = max(10, min(36, round(L / (2.2 * size) / h)))
            return extrude(mesh_outline(o, h * size, "T6", layers=1.0), L, rows)
    p = cad_part(shape, kind)
    ends = {at: next(f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[2]) - 1) < 1e-9 and abs(f.centre[2] - at) < 1e-6) for at in (0.0, L)}
    p = p.named({ends[0.0]: "root", ends[L]: "tip"})
    q = Question(("root",), {c: [("tip", 100.0 * np.eye(3)[i])] for i, c in enumerate("xyz")}, 4)
    out: dict = {"family": kind, "length": L, "size": d, "thickness": t, "answers": {}}

    def truth(h: float) -> tuple[dict[str, float], int]:
        m = solid(h)
        b = m.boundary_facets()
        mid = m.points[m.facet_nodes(b)[:, :3]].mean(axis=1)
        e = ElasticModel(m, STEEL).fix(b[np.abs(mid[:, 2]) < 1e-6 * L])
        for i, c in enumerate("xyz"):
            e.force(b[np.abs(mid[:, 2] - L) < 1e-6 * L], 100.0 * np.eye(3)[i], case=c)
        s = static_solution(e, "direct")
        v = {c: float(s.F[:, s.cases.index(c)] @ s.U[:, s.cases.index(c)]) for c in "xyz"}
        return v | {f"f{i + 1}": float(x) for i, x in enumerate(e.modes(4)[0])}, e.n_total
    clock = time.time()
    if known is not None:
        assert known["family"] == kind and abs(known["length"] - L) < 1e-9 * L
        out |= {k: known[k] for k in ("solid", "unknowns", "seconds", "finer") if k in known}
    else:
        out["solid"], out["unknowns"] = truth(1.0)
        out["seconds"] = {"solid": round(time.time() - clock, 1)}
        if number % 10 == 9 or number < 3:
            out["finer"] = truth(0.7)[0]
    for k in ("beam", "shell"):
        clock = time.time()
        try:
            a = answer_by(k, p, STEEL, q)
        except (ValueError, RuntimeError) as err:
            out["answers"][k] = {"refused": str(err)[:200]}
            continue
        out["answers"][k] = {"values": a.values, "reasons": a.reasons, "more": a.more, "unknowns": a.unknowns, "notes": len(a.notes)}
        out["seconds"][k] = round(time.time() - clock, 1)
    return out


if __name__ == "__main__":
    if sys.argv[1] == "--one":
        old = json.loads(Path(sys.argv[4]).read_text(encoding="utf-8"))[int(sys.argv[3])] if len(sys.argv) > 4 else None
        print("@@" + json.dumps(one(int(sys.argv[2]), int(sys.argv[3]), old)))
        sys.exit()
    target, seed, n = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rows = []
    for i in range(n):
        try:
            r = subprocess.run([sys.executable, __file__, "--one", str(seed), str(i), *sys.argv[4:5]], capture_output=True, text=True, timeout=400, env={**os.environ, "OMP_NUM_THREADS": "1"})
            line = next((x for x in r.stdout.splitlines() if x.startswith("@@")), None)
            rows.append(json.loads(line[2:]) if line else {"failed": (r.stderr.strip().splitlines() or [str(r.returncode)])[-1][:300], "family": family(seed, i)})
        except subprocess.TimeoutExpired:
            rows.append({"failed": "400 s", "family": family(seed, i)})
        target.write_text(json.dumps(rows, indent=1), encoding="utf-8")
