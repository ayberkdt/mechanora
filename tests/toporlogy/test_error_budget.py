"""EB — shares of the error of a number, several meshes (preregistration: docs/foundations/prereg/FD_V05_error_budget.md)."""
import json
import math
from dataclasses import replace

import numpy as np
import pytest
import yaml

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.error_budget import ErrorBudget, Share, mesh_study
from toporlogy.execution.cli import main
from toporlogy.execution.mesh_study import coarser, study_meshes
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.nested import halved
from toporlogy.fem.mesh.recovery import recover_stress


@pytest.mark.parametrize("p", [0.4, 1.0, 1.7, 2.0, 4.0, 6.0])
@pytest.mark.parametrize("sizes", [(1.0, 2.0, 4.0), (0.3, 0.41, 0.7), (1.0, 1.5, 3.5, 4.4)])
def test_eb1_exact_orders(p, sizes):
    f = [92.7 - 3.1 * h ** p for h in sizes]
    m = mesh_study(sizes[::-1], f[::-1], (p, 6.0), safety=1.25)                          # three meshes: the lowest order counts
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
    m = mesh_study(h, [2.0 * v ** 2 for v in h], (2.0, 4.0))                                      # true value zero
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
    fast = mesh_study(h[:3], [5.0 + 0.3 * v ** 4.8 for v in h[:3]], (2.0, 4.0))         # faster than it can be: the index takes 2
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
    file = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "nafems_le1.yaml"
    raw = dict(read_analysis(file).raw)
    raw["solve"] = {}
    for size, meshes in ((0.05, 3), (0.05, 4), (0.025, 5)):                     # published with three digits; 92.658: NGSolve (GA10)
        raw["mesh"] = {"size": size, "element": "T6"}
        row = study_meshes(read_analysis(raw, file.parent), meshes).results[0]
        print("EB6", size, meshes, row["values"], row["order"], row["limit"], row["uncertainty"], row["why"])
        assert row["uncertainty"] is not None and abs(row["values"][0] - 92.7e6) <= row["uncertainty"] + 0.05e6
        assert abs(row["values"][0] - 92.658e6) <= row["uncertainty"]


CORNER = """
name: corner
units: {length: mm, force: N}
part: {type: drawing, outline: {type: polygon, points: [[0, 0], [60, 0], [60, 20], [20, 20], [20, 60], [0, 60]], names: [bottom, right, under, inner, top, left]}}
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
    p.write_text(CORNER.replace("size: 2.5", "size: 1.25"))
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
    # the exponents of an angle of 270 degrees: 0.5445 for the displacements, twice that for a mean over a face, and 1 less for the stress
    far = study_meshes(read_analysis(dict(read_analysis(p).raw) | {"mesh": {"size": 0.3, "element": "T6"}}, tmp_path), 6)
    growth = math.log2(far.limits[0]["values"][0] / far.limits[0]["values"][1])
    print("EB7", far.results[0]["order"], growth)
    assert far.results[0]["order"] == pytest.approx(2 * 0.5445, rel=0.02) and growth == pytest.approx(1 - 0.5445, rel=0.02)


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


@pytest.mark.parametrize("step", [0.5, 0.25, 0.125])
def test_eb8_time_steps(tmp_path, step):
    """0.5 was registered. One half of the step told too little (first run), so there are two shorter ones now, and the share
    is unknown where they do not follow an order."""
    from toporlogy.execution.analyse import run_analysis
    p = tmp_path / "tube.yaml"
    p.write_text(TUBE.replace("step: 0.5", f"step: {step}"))
    t = study_meshes(read_analysis(p), 3)
    fine = run_analysis(read_analysis(dict(read_analysis(p).raw) | {"history": {**read_analysis(p).raw["history"], "step": 0.1 * step}}, tmp_path))
    for i, q in enumerate(t.limits):
        share = next(s for s in q["shares"] if s["source"] == "time steps")
        off = abs(fine.summary["limits"][i]["value"] - q["values"][0])
        print("EB8", step, q["what"], q["values"][0], share["size"], off, q["verdict"], share["basis"])
        assert off <= share["size"] + 1e-12 * abs(q["values"][0]) if share["size"] is not None else q["verdict"] == "UNVERIFIED"


def test_eb9_the_command(tmp_path, capsys):
    p = tmp_path / "corner.yaml"
    p.write_text(CORNER)
    assert main(["analyse", str(p), "--meshes", "4", "--out", str(tmp_path / "out")]) == 1
    said = capsys.readouterr().out
    r = json.loads((tmp_path / "out" / "results.json").read_text())
    page = (tmp_path / "out" / "report.html").read_text(encoding="utf-8")
    assert len(r["mesh study"]["meshes"]) == 4 and {s["source"] for s in r["mesh study"]["limits"][0]["shares"]} == {
        "discretization", "algebraic", "time steps", "input", "measurement", "model form"}
    assert [v["verdict"] for v in r["limits"]] == ["UNVERIFIED", r["mesh study"]["limits"][1]["verdict"]] and "on several meshes" in r["limits"][0]["why"]
    assert "On several meshes" in page and "What the limits may be off by" in page and "unknown" in page and "UNVERIFIED, unknown: discretization" in said
    ok = tmp_path / "ok.yaml"
    ok.write_text(TUBE.split("history:")[0].replace(", law: {type: j2, hardening: 2 GPa}", "") + "limits: [{stress: von_mises, upper: 800 MPa}]\n")
    assert main(["analyse", str(ok), "--meshes", "3", "--out", str(tmp_path / "ok")]) == 0
    p.write_text(CORNER + "solve: {error: 0.02}\n")
    with pytest.raises(ConfigError, match=r"solve\.error"):
        study_meshes(read_analysis(p))
    with pytest.raises(ConfigError, match="three meshes"):
        study_meshes(read_analysis(p), 2)
    with pytest.raises(ConfigError, match="cannot be made coarser"):
        coarser({"part": {"type": "file", "path": "a.msh"}}, 2.0)
    raw = coarser({"part": {"type": "extruded", "layers": [{"height": 2, "n": 4}]}, "mesh": {"size": "3 mm", "near": {"a": "1.5 mm"}}}, 2.0)
    assert raw["mesh"] == {"size": "6.0 mm", "near": {"a": "3.0 mm"}} and raw["part"]["layers"][0]["n"] == 2


# ------------------------------------------------------------------------------------------------ divided meshes
def volume(m):
    return float(ElasticModel(m, Elastic(1.0, 0.3)).problem.geom.dV.sum())


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_eb10_divided_cells(element):
    """Added after the first run: volumes, faces, regions and nodes of a mesh whose cells are divided."""
    flat = element in ("T3", "T6", "Q4", "Q9")
    m = rectangle(3, 2, 3.0, 2.0, element) if flat else box(3, 2, 2, 3.0, 2.0, 2.0, element)
    m = replace(m, points=m.points + 0.08 * np.sin(3.0 * m.points[:, ::-1]), cell_tags=np.arange(m.n_cells) % 2, regions={"a": 0, "b": 1},
                node_sets={**m.node_sets, "corner": np.array([0])})
    h = halved(m)
    kids = 4 if flat else 8
    even = rectangle(6, 4, 3.0, 2.0, element) if flat else box(6, 4, 4, 3.0, 2.0, 2.0, element)
    assert h.n_cells == kids * m.n_cells and h.n_nodes == even.n_nodes and volume(h) == pytest.approx(volume(m), rel=1e-12)
    np.testing.assert_array_equal(h.cell_tags, np.repeat(m.cell_tags, kids))
    assert len(h.boundary_facets()) == (2 if flat else 4) * len(m.boundary_facets())
    a, b = (ElasticModel(v, Elastic(1.0, 0.3)).problem for v in (m, h))
    for name, f in m.facet_sets.items():
        g = h.facet_sets[name]
        assert len(g) == (2 if flat else 4) * len(f)
        assert b.facet_geometry(g)[0].dS.sum() == pytest.approx(a.facet_geometry(f)[0].dS.sum(), rel=1e-6)
        np.testing.assert_allclose(np.einsum("fqi,fq->i", b.facet_geometry(g)[0].normal, b.facet_geometry(g)[0].dS),
                                   np.einsum("fqi,fq->i", a.facet_geometry(f)[0].normal, a.facet_geometry(f)[0].dS), atol=1e-12)
        np.testing.assert_array_equal(h.node_sets[name], np.unique(h.facet_nodes(g)))
    np.testing.assert_allclose(h.points[h.node_sets["corner"]], m.points[[0]], atol=1e-14)


def test_eb10_on_the_drawing(tmp_path):
    """Divided meshes tend to the part that was drawn; without its sides they keep the polygon or parabolas of the first one."""
    text = """
name: ring
part:
  type: TYPE
  outline: {type: path, start: [10, 0], moves: [{to: [20, 0], name: low}, {to: [0, 20], centre: [0, 0], name: outside}, {to: [0, 10], name: left}, {to: start, centre: [0, 0], clockwise: true, name: inside}]}
  MORE
mesh: {size: 8, element: ELEMENT, arc: 45}
material: {E: 1, nu: 0.3}
supports: [{type: fixed, where: low}]
loads: {p: [{type: pressure, where: inside, value: 1}]}
limits: [{displacement: size, upper: 1000}]
"""
    area = math.pi * 300.0 / 4.0
    for kind, element, more, want in (("drawing", "T6", "", area), ("drawing", "T3", "", area), ("extruded", "T10", "height: 3\n  n: 1", 3.0 * area),
                                      ("extruded", "H8", "height: 3\n  n: 1", 3.0 * area)):
        a = read_analysis(yaml.safe_load(text.replace("TYPE", kind).replace("ELEMENT", element).replace("MORE", more)), tmp_path)
        off = [abs(volume(replace(a, halvings=k).mesher()) / want - 1.0) for k in range(4)]
        plain = halved(halved(halved(a.mesher())))
        print("EB10", kind, element, off, abs(volume(plain) / want - 1.0))
        assert off[3] < off[0] / (900.0 if element in ("T6", "T10") else 50.0) and abs(volume(plain) / want - 1.0) == pytest.approx(off[0], rel=1e-6)
        m = replace(a, halvings=2).mesher()
        r = np.linalg.norm(m.points[m.node_sets["inside"], :2], axis=1)
        assert np.abs(r - 10.0).max() < 1e-12
    text = """
name: cup
part: {type: revolved, angle: 90, n: 2, outline: {type: polygon, points: [[4, 0], [10, 0], [10, 3], [7, 8], [4, 8]]}}
mesh: {size: 5, element: T10}
material: {E: 1, nu: 0.3, rho: 1}
supports: [{type: fixed, where: {z: min}}]
loads: {p: [{type: gravity, acceleration: [0, 0, -1]}]}
limits: [{displacement: size, upper: 1000}]
"""
    a = read_analysis(yaml.safe_load(text), tmp_path)
    x, y = np.array([4.0, 10, 10, 7, 4]), np.array([0.0, 0, 3, 8, 8])
    c = x * np.roll(y, -1) - np.roll(x, -1) * y
    want = math.pi / 2.0 * abs(((x + np.roll(x, -1)) * c).sum()) / 6.0
    off = [abs(volume(replace(a, halvings=k).mesher()) / want - 1.0) for k in range(3)]
    print("EB10 revolved", off)
    assert off[2] < off[0] / 100.0


def test_eb10_refused():
    m = rectangle(2, 2, 2.0, 2.0, "Q4")
    m = replace(m, cell_tags=np.array([0, 0, 1, 1]), regions={"a": 0, "b": 1})
    from toporlogy.fem.mesh.model import cut_open, interface_facets
    with pytest.raises(ValueError, match="before it is cut open"):
        halved(cut_open(m, interface_facets(m, "a", "b"), "cut"))
    with pytest.raises(ValueError, match="how: plane"):
        halved(m, how="bent")
