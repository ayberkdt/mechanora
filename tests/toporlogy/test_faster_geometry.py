"""GP_G15a, b: times of a part, and two steps that are faster with the same answers
(docs/foundations/prereg/GP_G15a_times.md, GP_G15b_faster.md)."""
from __future__ import annotations

import json
import math
import tracemalloc
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test, here
from toporlogy.cad import fitting as ft
from toporlogy.fem.mesh import locate as lc
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.reference import get

DOCS = Path(__file__).resolve().parents[2] / "docs" / "geometry_program"


def _frame(rng: np.random.Generator) -> np.ndarray:
    return np.linalg.qr(rng.normal(size=(3, 3)))[0]


def test_ff1_derivatives_of_distances() -> None:
    rng, worst = np.random.default_rng(1), 0.0
    for _ in range(50):
        X, t = rng.normal(size=(40, 3)) * 3.0, ft._Tilt(_frame(rng)[0])
        for f, p in ((ft._of_ball, [*rng.normal(size=3), rng.uniform(0.5, 4)]), (ft._of_cylinder(t), [*rng.normal(size=2) * 0.3, *rng.normal(size=2), -2.0]),
                     (ft._of_cone(t), [*rng.normal(size=3), *rng.normal(size=2) * 0.3, rng.uniform(0.1, 1.4)]),
                     (ft._of_ring(t), [*rng.normal(size=3), *rng.normal(size=2) * 0.3, rng.uniform(1, 4), rng.uniform(0.2, 1)])):
            p = np.array(p)                                                                                    # type: ignore[assignment]
            d, J = f(p, X)
            e = 1e-6
            D = np.column_stack([(f(p + e * q, X)[0] - f(p - e * q, X)[0]) / (2 * e) for q in np.eye(len(p))])
            keep = np.abs(d) > 1e-3                                                    # away from the kinks at axis, tip and tube
            worst = max(worst, float((np.abs(J - D)[keep] / (1.0 + np.abs(D[keep]))).max()))
    print("FF1", worst)
    assert worst < 1e-6


def _points(kind: str, rng: np.random.Generator, turn: float) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Points and normals on a piece of a form that goes round by ``turn``."""
    a, u, v = _frame(rng)
    q, s = rng.uniform(0, turn, 150), rng.uniform(0, 1, 150)
    e = np.cos(q)[:, None] * u + np.sin(q)[:, None] * v
    o = rng.normal(size=3) * 30
    if kind == "cylinder":
        r = rng.uniform(2, 20)
        return o + r * e + 25 * s[:, None] * a, e, {"radius": r}
    if kind == "cone":
        w, z = rng.uniform(0.15, 1.2), 5 + 20 * s
        return o + z[:, None] * (a + math.tan(w) * e), math.cos(w) * e - math.sin(w) * a, {"angle": w}
    if kind == "torus":
        R, r = rng.uniform(8, 20), rng.uniform(1, 5)
        n = np.cos(2 * math.pi * s)[:, None] * e + np.sin(2 * math.pi * s)[:, None] * a
        return o + R * e + r * n, n, {"radius": R, "minor": r}
    r = rng.uniform(2, 20)
    n = rng.normal(size=(150, 3))
    n = np.abs(n) / np.linalg.norm(n, axis=1, keepdims=True)
    return o + r * n @ np.stack([a, u, v]), n @ np.stack([a, u, v]), {"radius": r}


def test_ff2_planted_forms() -> None:
    rng, worst = np.random.default_rng(2), 0.0
    for k in range(120):
        kind = ("sphere", "cylinder", "cone", "torus")[k % 4]
        P, N, want = _points(kind, rng, math.radians(rng.uniform(30, 360)))
        size = float(np.abs(P - P.mean(0)).max())
        got = ft.recognised(P, N, 1e-7 * size)
        assert got is not None and got.form.kind == kind, (k, kind, got)
        worst = max(worst, *(abs((getattr(got.form, w) or 0.0) - v) / size for w, v in want.items()))
    for _ in range(40):                                                                          # surfaces that are none of them
        x, y = rng.uniform(-1, 1, (2, 150))
        c = rng.uniform(0.2, 1.0, 3)
        P = np.column_stack([x, y, c[0] * x * y + c[1] * x ** 3 + c[2] * y ** 2])
        N = np.column_stack([-c[0] * y - 3 * c[1] * x * x, -c[0] * x - 2 * c[2] * y, np.ones(150)])
        assert ft.recognised(P, N, 1e-6) is None
    print("FF2", worst)
    assert worst < 1e-9


@pytest.mark.parametrize("name", ["T6", "T7", "T10", "T11"])
def test_ff3_the_bound(name: str) -> None:
    ref, rng = get(name), np.random.default_rng(3)
    d = ref.dim
    xi = rng.dirichlet(np.ones(d + 1), 10_000)[:, :d]
    most = float(np.abs(ref.shape(xi)[:, d + 1:]).sum(axis=1).max())
    L = lc._bulge_factor(name)
    X = np.repeat(ref.nodes[None], 300, axis=0) * 2.0 + rng.normal(size=(300, ref.n_nodes, d)) * rng.uniform(0.0, 0.2, (300, 1, 1))
    f = lc._flat(ref, X)
    x = np.einsum("qn,eni->eqi", ref.shape(xi[:2000]), X)
    lam = np.column_stack([1 - xi[:2000].sum(axis=1), xi[:2000]])
    away = np.linalg.norm(x - np.einsum("qn,eni->eqi", lam, X[:, :d + 1]), axis=2).max(axis=1)
    back = np.einsum("eij,eqj->eqi", f.inverse, x - f.first[:, None])
    corner = np.concatenate([1 - back.sum(axis=2, keepdims=True), back], axis=2)
    print("FF3", name, L, most, "largest share of the bound", (away / np.maximum(f.bulge, 1e-300)).max())
    assert most <= L <= 1.1 * most and (away <= f.bulge).all() and (corner >= -f.short[:, None] - 1e-12).all()


@pytest.mark.parametrize("name", ["T3", "T6", "T7", "Q4", "Q9", "T4", "T10", "T11", "H8"])
def test_ff4_points_that_were_made(name: str) -> None:
    rng = np.random.default_rng(4)
    flat = name in ("T3", "T6", "T7", "Q4", "Q9")
    for curved in (0.0, 0.15, 0.3):
        m = rectangle(9, 7, 9.0, 7.0, element=name) if flat else box(5, 4, 4, 5.0, 4.0, 4.0, element=name)
        X = m.points + curved * np.sin(1.3 * m.points[:, ::-1] + 0.4)
        m = Mesh(X, m.cells, name)
        ref = m.ref
        n = 3000
        e = rng.integers(0, m.n_cells, n)
        xi = rng.uniform(-1, 1, (n, ref.dim)) if ref.kind == "Q" else rng.dirichlet(np.ones(ref.dim + 1), n)[:, :ref.dim]
        P = np.einsum("pn,pni->pi", ref.shape(xi), X[m.cells[e]])
        got = lc.locate(m, P)
        assert (got.cell == e).all() and (got.status == lc.INSIDE).all() and np.abs(got.xi - xi).max() < 1e-10, (name, curved)
        on = lc.locate(m, X)                                                                    # nodes: in a cell that has them
        assert (on.status != lc.OUTSIDE).all()
        x = np.einsum("pn,pni->pi", ref.shape(on.xi), X[m.cells[on.cell]])
        assert np.abs(x - X).max() < 1e-9
        out = lc.locate(m, X.max(axis=0) + rng.uniform(0.01, 3.0, (200, ref.dim)))
        assert (out.cell == -1).all() and np.isnan(out.xi).all() and (out.n_hits == 0).all()


def test_ff5_memory_does_not_grow_with_the_points() -> None:
    m = box(12, 12, 12, 1.0, 1.0, 1.0, element="T10")
    m = Mesh(m.points + 0.01 * np.sin(5 * m.points[:, ::-1]), m.cells, "T10")
    P = np.random.default_rng(5).uniform(0.02, 0.98, (200_000, 3))
    tracemalloc.start()
    got = lc.locate(m, P)
    most = tracemalloc.get_traced_memory()[1] / 1e6
    tracemalloc.stop()
    print("FF5", most, "MB for", len(P), "points in", m.n_cells, "cells; outside", (got.cell < 0).sum())
    assert most < 200.0


def test_ff6_beside_the_state_of_before() -> None:
    d = json.loads((DOCS / "same_answers.json").read_text(encoding="utf-8"))
    f, c = d["forms"], d["points"]
    print("FF6 forms", f["faces"], f["kinds"], round(f["before"] / f["after"], 1), "times; points", len(c),
          [round(q["before"] / q["after"], 1) for q in c])
    assert f["faces"] >= 100 and f["different kinds"] == 0 and f["largest difference"] < 1e-9 and f["after"] < f["before"]
    assert len(c) == 10 and all(q["other cells"] == q["other states"] == q["other hits"] == 0 and q["largest difference"] < 1e-9 for q in c)


def test_ff7_meshes_read_beside_the_state_of_before() -> None:
    m = json.loads((DOCS / "same_answers.json").read_text(encoding="utf-8"))["meshes"]
    print("FF7", [(q["faces"], q["cells"], round(q["before"], 2), round(q["after"], 2)) for q in m])
    assert len(m) == 10 and all(q["same"] for q in m) and sum(q["after"] for q in m) < 0.5 * sum(q["before"] for q in m)


def _times(name: str) -> dict[str, Any]:
    return dict(json.loads((DOCS / name).read_text(encoding="utf-8")))


def test_tp1_tp2_the_table_of_times() -> None:
    before, after = _times("times_before.json"), _times("times_after.json")
    assert set(before) == set(after) and len(after) == 24
    same = 0
    for k, a in after.items():
        b = before[k]
        assert a["machine"]["torch_threads"] == 1 and a["machine"]["threads"]["OMP_NUM_THREADS"] == "1"
        assert a["faces of the file"] == b["faces of the file"] and (b["why"] or a["faces"] == b["faces"])           # one that was ended says less
        for s, v in a["stages"].items():
            w = b["stages"].get(s)
            if w is None or "what" not in v or s == "store":                              # not reached before; bytes of a packed file
                continue
            if s == "stresses":
                assert float(v["what"].split()[0]) == pytest.approx(float(w["what"].split()[0]), rel=1e-3), (k, s)        # four digits
            else:
                assert v["what"] == w.get("what"), (k, s, v, w)
            same += 1
    print("TP2", same, "stages with the same numbers; ended early", [k.split("/")[-1] for k, v in after.items() if v["why"]],
          "before", [k.split("/")[-1] for k, v in before.items() if v["why"]])
    assert same > 300


def test_tp4_two_parts_at_a_time() -> None:
    two = _times("times_together.json")
    print("TP4", two)
    assert two["together"] == 2 and two["parts"] >= 15 and not two["other numbers"] and not two["ended early"]


def test_tp5b_measured_from_outside() -> None:
    """31 December 2026, in place of a share of the clock that the processor has to be charged for (0.85 or more; 0.82 and 0.84 for the two shortest
    parts of 8 and 9 s). What is not charged is the wait for the disk at the start: 0.6 to 2.2 s, for parts of 7 s as for parts of two
    minutes. So the seconds are looked at, and that they do not grow with the time of the part."""
    left, clock, idle = [], [], []
    for r in _times("times_after.json").values():
        if r["why"] is None:
            left.append(r["seconds"] - sum(v["seconds"] for v in r["stages"].values() if "seconds" in v))
            clock.append(r["seconds"])
            idle.append(r["seconds"] - r["processor seconds"])
    slope, start = np.polyfit(clock, idle, 1)
    print("TP5b start and imports", min(left), max(left), "s; not charged", min(idle), max(idle), "s,", start, "at the start and", slope, "of the time")
    assert len(left) >= 15 and min(left) >= 0.5 and max(left) <= 10.0
    assert min(idle) >= -0.1 * min(clock) and max(idle) <= 3.0 and abs(slope) <= 0.02


def test_tp6_the_way_back() -> None:
    r = _times("times_rebuilding.json")
    print("TP6", {n: (q["voxels"], q["patches"], q["faces"], {k: round(v, 1) for k, v in q["seconds"].items()}, round(q["memory"] / 1e9, 2)) for n, q in r.items()})
    assert {n: q["faces"] for n, q in r.items()} == {"cantilever": 560, "bridge": 757, "bracket": 945, "stool": 860, "crank": 477}
    assert all(q["machine"]["torch_threads"] == 1 and min(q["seconds"].values()) > 0.0 for q in r.values())


@cad_test
def test_tp_one_part(tmp_path: Path) -> None:
    here("gmsh")
    from _cad_templates import DESIGNS
    from toporlogy.cad.files import write_cad
    from toporlogy.execution.part_times import STAGES, growth, part_times
    heard: list[str] = []
    r = part_times(write_cad(DESIGNS["hanger"].make().part(), tmp_path / "h.step"), 1500, tell=lambda k, v: heard.append(k))
    assert heard == [s for s in STAGES if s != "contacts"] and all("what" in v and v["seconds"] >= 0.0 for v in r["stages"].values())
    assert r["faces"] == 10 and r["machine"]["numpy"]
    x = np.array([10.0, 30.0, 100.0, 1000.0])
    p, c, s = growth(x, 3e-3 * x ** 1.5)
    assert (p, c, s) == pytest.approx((1.5, 3e-3, 0.0), abs=1e-9) and math.isnan(growth(x[:2], x[:2])[0])
    (tmp_path / "bad.step").write_text("nothing")
    assert "failed" in part_times(tmp_path / "bad.step")["stages"]["read"]
