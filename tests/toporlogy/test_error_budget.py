"""EB — shares of the error of a number, several meshes (preregistration: docs/foundations/prereg/FD_V05_error_budget.md)."""
import json
import math
from dataclasses import replace

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.error_budget import ErrorBudget, Share, mesh_study
from toporlogy.execution.cli import main
from toporlogy.execution.mesh_study import coarser, study_meshes
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.recovery import recover_stress


@pytest.mark.parametrize("p", [0.4, 1.0, 1.7, 2.0, 4.0, 6.0])
@pytest.mark.parametrize("sizes", [(1.0, 2.0, 4.0), (0.3, 0.41, 0.7), (1.0, 1.5, 3.5, 4.4)])
def test_eb1_exact_orders(p, sizes):
    f = [92.7 - 3.1 * h ** p for h in sizes]
    m = mesh_study(sizes[::-1], f[::-1], (0.4, 6.0), safety=1.25)
    assert m.behaviour == "order"
    assert m.order == pytest.approx(p, rel=1e-8) and m.limit == pytest.approx(92.7, rel=1e-8)
    assert m.uncertainty == pytest.approx(1.25 * 3.1 * sizes[0] ** p, rel=1e-6)
    assert m.share.source == "discretization" and m.share.known == "estimate"


def test_eb2_numbers_that_have_no_order():
    h = (1.0, 2.0, 4.0)
    for f, behaviour in (((1.0, 1.2, 0.9), "to and fro"), ((1.0, 1.4, 1.5), "apart"), ((3.0, 3.0, 3.0), "settled"), ((1.0, 1.0, 2.0), "no order"),
                         ((1.0, 1.5, 2.0), "apart")):
        m = mesh_study(h, f, (1.0, 4.0))
        assert m.behaviour == behaviour, (f, m)
        assert (m.uncertainty is None) == (behaviour != "settled") and (m.share.size is None) == (behaviour != "settled")
    m = mesh_study(h, [2.0 * v ** 2 for v in h], (1.0, 4.0))                                      # true value zero
    assert m.limit == pytest.approx(0.0, abs=1e-9) and m.uncertainty == pytest.approx(2.5, rel=1e-9)
    assert mesh_study(h, (0.0, 0.0, 0.0)).uncertainty == 0.0
    assert "factor of 1.1" in mesh_study((1.0, 1.1, 1.21), [1 + v ** 2 for v in (1.0, 1.1, 1.21)], (1.0, 4.0)).notes[0]
    for bad in (((1.0, 2.0), (1.0, 2.0)), ((1.0, 1.0, 2.0), (1.0, 2.0, 3.0)), ((1.0, 2.0, 3.0), (1.0, math.nan, 3.0)), ((-1.0, 2.0, 3.0), (1.0, 2.0, 3.0))):
        with pytest.raises(ValueError):
            mesh_study(*bad)


def test_eb3_a_steady_but_slow_order():
    h = (1.0, 2.0, 4.0, 8.0)
    f = [5.0 + 0.3 * v ** 0.6 for v in h]
    three, four = mesh_study(h[:3], f[:3], (2.0, 4.0)), mesh_study(h, f, (2.0, 4.0))
    assert three.behaviour == "no order" and three.uncertainty is None and "too coarse" in three.why
    assert four.behaviour == "order" and four.uncertainty == pytest.approx(1.25 * 0.3, rel=1e-9)
    fast = mesh_study(h[:3], [5.0 + 0.3 * v ** 4.8 for v in h[:3]], (2.0, 4.0))         # faster than it can be: the index takes 4
    assert fast.order == pytest.approx(4.8, rel=1e-9) and fast.uncertainty > 1.25 * 0.3


def test_eb4_adding_and_judging():
    cells, steps = Share("discretization", 3.0, "estimate", "three meshes"), Share("time steps", 4.0, "estimate", "half the step")
    rest = tuple(Share(k, 0.0, "judged", "left out in this test") for k in ("algebraic", "input", "measurement", "model form"))
    b = ErrorBudget(100.0, (cells, steps, *rest))
    assert b.total == 7.0 and b.interval == (93.0, 107.0) and b.unknown == ()
    assert ErrorBudget(100.0, (cells, steps, *rest), (frozenset({"discretization", "time steps"}), "found in separate runs")).total == 5.0
    assert [b.verdict(upper=v)[0] for v in (107.0, 106.9, 93.0, 92.9)] == ["PASS", "UNVERIFIED", "UNVERIFIED", "FAIL"]
    assert [b.verdict(lower=v)[0] for v in (93.0, 93.1, 107.1)] == ["PASS", "UNVERIFIED", "FAIL"]
    c = ErrorBudget(100.0, (cells, steps, *rest[:3]))
    assert c.unknown == ("model form",) and c.verdict(upper=200.0) == ("UNVERIFIED", "unknown: model form")
    said = c.verdict(upper=200.0, accepted={"model form": "a statement about the model only"})
    assert said[0] == "PASS" and "model form (a statement" in said[1]
    assert c.verdict(upper=50.0)[0] == "FAIL"
    for wrong in (lambda: ErrorBudget(1.0, (cells, cells)), lambda: Share("discretization", -1.0, "estimate", "three meshes"), lambda: Share("luck", 1.0, "bound", "none at all"),
                  lambda: Share("input", None, "estimate", "none at all"), lambda: Share("input", 1.0, "estimate", " "), lambda: ErrorBudget(math.nan, ()),
                  lambda: ErrorBudget(1.0, (cells, steps), (frozenset({"discretization", "input"}), "found in separate runs")),
                  lambda: ErrorBudget(1.0, (cells, steps), (frozenset({"discretization", "time steps"}), "so")), lambda: c.verdict(),
                  lambda: c.verdict(upper=1.0, accepted={"model form": "no"}), lambda: c.verdict(upper=1.0, accepted={"input": "it is known here"})):
        with pytest.raises(ValueError):
            wrong()


def tube(element, n, b):
    """Radial displacement inside and hoop stresses inside and outside of a thick tube under pressure, plane strain."""
    m = rectangle(n, n, b - 1.0, math.pi / 2, element)
    r, w = 1.0 + m.points[:, 0], m.points[:, 1]
    s = ElasticModel(replace(m, points=np.column_stack([r * np.cos(w), r * np.sin(w)])), Elastic(1.0, 0.3), plane="strain")
    s = s.fix("bottom", "y").fix("top", "x").pressure("left", 1.0).solve()
    six = recover_stress(s, "load").full
    out = []
    for radius in (1.0, b):
        node = int(np.argmin(np.linalg.norm(s.model.mesh.points - [radius, 0.0], axis=1)))
        out.append(float(six[s.model.mesh.cells == node][:, 1].mean()))
    node = int(np.argmin(np.linalg.norm(s.model.mesh.points - [1.0, 0.0], axis=1)))
    return [float(s.displacement()[node, 0]), *out]


def test_eb5_a_tube_with_a_known_answer():
    held, accepted, all_ = 0, 0, 0
    for element, k in (("T3", 1), ("Q4", 1), ("T6", 2), ("Q9", 2)):
        for b in (1.5, 2.0, 4.0):
            exact = [1.3 * ((1 - 2 * 0.3) + b * b) / (b * b - 1), (b * b + 1) / (b * b - 1), 2 / (b * b - 1)]
            for counts in ((16, 8, 4), (18, 12, 8), (24, 12, 6), (30, 20, 13)):
                got = np.array([tube(element, n, b) for n in counts])
                for i, formal in enumerate(((k + 1, 2 * k), (k, 2 * k), (k, 2 * k))):
                    m = mesh_study([1.0 / n for n in counts], got[:, i], (float(formal[0]), float(formal[1])))
                    all_ += 1
                    if m.uncertainty is not None:
                        accepted += 1
                        held += abs(got[0, i] - exact[i]) <= m.uncertainty
    print("EB5", all_, accepted, held, held / accepted)
    assert accepted >= 0.5 * all_ and held >= 0.9 * accepted


def test_eb6_a_published_value(tmp_path):
    from pathlib import Path
    file = next(Path(__file__).resolve().parents[2].glob("examples/analysis/nafems_le1*.yaml"))
    raw = dict(read_analysis(file).raw)
    raw["solve"] = {k: v for k, v in (raw.get("solve") or {}).items() if k not in ("error", "peak", "rounds", "goal")}
    t = study_meshes(read_analysis(raw, file.parent), 3)
    row = next(q for q in (*t.limits, *t.results) if 80.0 < abs(q["values"][0]) < 105.0)
    print("EB6", row["what"], row["values"], row["order"], row["limit"], row["uncertainty"], row["why"])
    assert row["uncertainty"] is not None and abs(row["values"][0] - 92.7) <= row["uncertainty"]


CORNER = """
name: corner
units: {length: mm, force: N}
part: {type: drawing, outline: {type: polygon, points: [[0, 0], [60, 0], [60, 20], [20, 20], [20, 60], [0, 60]], sides: [bottom, right, under, inner, top, left]}}
mesh: {size: 2.5, element: T6}
thickness: 5
material: {E: 200 GPa, nu: 0.3, yield: 300 MPa}
supports: [{type: fixed, where: top}]
loads: {pull: [{type: traction, where: right, value: [0, -5 MPa]}]}
results: [{displacement: y, where: right, take: mean}]
limits: [{stress: von_mises, upper: 5000 MPa}, {displacement: size, upper: 1 mm}]
"""


def test_eb7_a_sharp_corner(tmp_path):
    p = tmp_path / "corner.yaml"
    p.write_text(CORNER)
    t = study_meshes(read_analysis(p), 4)
    stress, way = t.limits
    fine = CORNER.replace("size: 2.5", "size: 2.5, near: {inner: 0.05}")
    p.write_text(fine)
    from toporlogy.execution.analyse import run_analysis
    true = run_analysis(read_analysis(p)).summary["results"][0]["cases"]["pull"]["value"]
    row = t.results[0]
    print("EB7", stress["values"], stress["behaviour"], stress["verdict"], stress["verdict why"])
    print("EB7", row["values"], row["order"], row["why"], row["uncertainty"], true, way["verdict"])
    assert stress["uncertainty"] is None and stress["verdict"] == "UNVERIFIED"
    assert row["uncertainty"] is not None and abs(row["values"][0] - true) <= row["uncertainty"]
    assert way["verdict"] == "PASS" and "model form" in way["verdict why"]


TUBE = """
name: tube
units: {length: mm, force: N}
plane: axisymmetric
part: {type: rectangle, origin: [10, 0], size: [10, 2], cells: [18, 5]}
mesh: {element: Q9}
material: {E: 205 GPa, nu: 0.29, yield: 800 MPa, law: {type: j2, hardening: 2 GPa}}
supports: [{type: fixed, where: [bottom, top], components: y}]
loads: {pressure: [{type: pressure, where: left, value: 100 MPa}]}
history: {loads: {pressure: {table: [[0, 0], [1, 5.5], [2, 0]]}}, step: 0.5, report: {pressed: 1, released: 2}}
results: [{displacement: x, where: left, take: mean}, {stress: zz, where: left, take: mean}]
limits: [{strain: plastic, upper: 0.01}, {displacement: x, upper: 1 mm, cases: [pressed]}]
"""


def test_eb8_time_steps(tmp_path):
    from toporlogy.execution.analyse import run_analysis
    p = tmp_path / "tube.yaml"
    p.write_text(TUBE)
    t = study_meshes(read_analysis(p), 3)
    fine = run_analysis(read_analysis(dict(read_analysis(p).raw) | {"history": {**read_analysis(p).raw["history"], "step": 0.05}}, tmp_path))
    for i, q in enumerate(t.limits):
        share = next(s for s in q["shares"] if s["source"] == "time steps")
        off = abs(fine.summary["limits"][i]["value"] - q["values"][0])
        print("EB8", q["what"], q["values"], share["size"], off, q["verdict"], q["verdict why"])
        assert off <= share["size"] + 1e-12 * abs(q["values"][0])


def test_eb9_the_command(tmp_path, capsys):
    p = tmp_path / "corner.yaml"
    p.write_text(CORNER)
    assert main(["analyse", str(p), "--meshes", "4", "--out", str(tmp_path / "out")]) == 1
    said = capsys.readouterr().out
    r = json.loads((tmp_path / "out" / "results.json").read_text())
    page = (tmp_path / "out" / "report.html").read_text(encoding="utf-8")
    assert len(r["mesh study"]["meshes"]) == 4 and {s["source"] for s in r["mesh study"]["limits"][0]["shares"]} == {
        "discretization", "algebraic", "time steps", "input", "measurement", "model form"}
    assert "On several meshes" in page and "What the limits may be off by" in page and "unknown" in page and "UNVERIFIED, unknown: discretization" in said
    p.write_text(CORNER.replace("[{stress: von_mises, upper: 5000 MPa}, ", "["))
    assert main(["analyse", str(p), "--meshes", "4", "--out", str(tmp_path / "ok")]) == 0
    p.write_text(CORNER + "solve: {error: 0.02}\n")
    with pytest.raises(ConfigError, match=r"solve\.error"):
        study_meshes(read_analysis(p))
    with pytest.raises(ConfigError, match="three meshes"):
        study_meshes(read_analysis(p), 2)
    with pytest.raises(ConfigError, match="cannot be made coarser"):
        coarser({"part": {"type": "file", "path": "a.msh"}}, 2.0)
    raw = coarser({"part": {"type": "extruded", "layers": [{"height": 2, "n": 4}]}, "mesh": {"size": "3 mm", "near": {"a": "1.5 mm"}}}, 2.0)
    assert raw["mesh"] == {"size": "6.0 mm", "near": {"a": "3.0 mm"}} and raw["part"]["layers"][0]["n"] == 2
    with pytest.raises(ConfigError, match="coarser meshes are the same"):
        small = tmp_path / "small.yaml"
        small.write_text(TUBE.split("history:")[0].replace("cells: [18, 5]", "cells: [1, 1]").replace(", law: {type: j2, hardening: 2 GPa}", ""))
        study_meshes(read_analysis(small), 3)
