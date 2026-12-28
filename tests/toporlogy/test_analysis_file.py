"""GA7: analyses from one file (docs/foundations/prereg/GA7_analysis_file.md)."""
from __future__ import annotations

import base64
import copy
import json
import re

import numpy as np
import pytest
import yaml

from toporlogy.configuration.analysis import read_analysis, select
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.drawing import Outline, circle, polygon
from toporlogy.core.vtu import read_vtu
from toporlogy.execution.analyse import Outcome, analyse, describe, run_analysis, stress_measure
from toporlogy.execution.analysis_report import surface
from toporlogy.execution.cli import main
from toporlogy.fem.mesh import box
from toporlogy.fem.mesh.files import write_mesh
from toporlogy.fem.mesh.findings import check_mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.recovery import adapt
from toporlogy.fem.mesh.solid import extrude

LUG = """
name: lug
units: {length: mm, force: N}
part:
  type: extruded
  outline: {type: rectangle, lo: [0, 0], hi: [80, 40], radii: [0, 8, 8, 0]}
  holes: [{type: circle, centre: [60, 20], radius: 8, name: bore}]
  height: 10
  n: 2
mesh: {size: 10, element: T10, near: {bore: 4}}
material: {E: 210 GPa, nu: 0.3, rho: 7850 kg/m^3, yield: 355 MPa}
supports: [{type: fixed, where: left}]
loads:
  pull: [{type: bearing, where: bore, force: [20 kN, 0, 0]}]
  up: [{type: bearing, where: bore, force: [0, 3 kN, 0]}]
"""
BRACKET = """
name: bracket
units: {length: mm, force: N}
part:
  type: drawing
  outline:
    type: polygon
    points: [[0, 0], [100, 0], [100, 25], [30, 25], [30, 110], [0, 110]]
    names: [bottom, tip, upper, inner, top, wall]
    radii: [0, 4, 4, 8, 4, 0]
    corners: ["", "", "", fillet, "", ""]
thickness: 6 mm
mesh: {size: 8, element: T6}
material: {E: 70 GPa, nu: 0.33, alpha: 2.3e-5}
supports: [{type: fixed, where: wall}]
loads:
  weight: [{type: force, where: tip, force: [0, -1.2 kN]}]
"""


def run(text_or_dict, **changes) -> Outcome:
    d = yaml.safe_load(text_or_dict) if isinstance(text_or_dict, str) else copy.deepcopy(text_or_dict)
    d.update(changes)
    return run_analysis(read_analysis(d))


def test_an1_same_as_python():
    o = run(LUG)
    drawing = Outline(polygon([(0, 0), (80, 0), (80, 40), (0, 40)], ["bottom", "right", "top", "left"], [0, 8, 8, 0]))
    mesh = extrude(mesh_outline(drawing.hole(circle((60, 20), 8, "bore")), 10.0, "T6", near={"bore": 4.0}), 10.0, 2)
    m = ElasticModel(mesh, Elastic(E=210e3, nu=0.3, rho=7.85e-9)).fix("left")
    m.bearing("bore", [20e3, 0, 0], case="pull").bearing("bore", [0, 3e3, 0], case="up")
    s = m.solve()
    assert o.solution.names == ["pull", "up"]
    assert np.abs(o.solution.U - s.U).max() < 1e-12 * np.abs(s.U).max()
    assert o.summary["cases"]["pull"]["reactions"]["left"]["force"][0] == pytest.approx(-20e3, rel=1e-6)


OUTLINE = {"type": "rectangle", "lo": [0, 0], "hi": [2, 1]}
STEEL = {"E": 1000.0, "nu": 0.3}


def parts(tmp_path):
    write_mesh(tmp_path / "part.msh", box(4, 2, 2, 2.0, 1.0, 1.0, "T10"))
    write_mesh(tmp_path / "part.inp", box(4, 2, 2, 2.0, 1.0, 1.0, "H8"))
    solid = {"type": "solid", "shapes": [{"type": "box", "lo": [0, 0, 0], "hi": [2, 1, 1]},
                                         {"type": "cylinder", "p0": [1.3, 0.5, -1], "p1": [1.3, 0.5, 2], "radius": 0.2, "op": "cut"}],
             "faces": {"left": {"type": "halfspace", "point": [0, 0, 0], "normal": [1, 0, 0]},
                       "right": {"type": "halfspace", "point": [2, 0, 0], "normal": [-1, 0, 0]}}}
    return {
        "rectangle": ({"type": "rectangle", "size": [2, 1], "cells": [6, 3]}, {}, "left", "right"),
        "box": ({"type": "box", "size": [2, 1, 1], "cells": [4, 2, 2]}, {}, "left", "right"),
        "drawing": ({"type": "drawing", "outline": OUTLINE, "marks": {"p": [1, 0.5]}}, {"size": 0.4}, "left", "right"),
        "extruded": ({"type": "extruded", "outline": OUTLINE, "height": 1, "n": 2}, {"size": 0.5}, "left", "right"),
        "layers": ({"type": "extruded", "outline": OUTLINE, "layers": [{"height": 0.4}, {"height": 0.6, "n": 2}], "start": -0.4},
                   {"size": 0.5}, "left", {"x": "max"}),
        "revolved": ({"type": "revolved", "outline": {"type": "rectangle", "lo": [1, 0], "hi": [2, 1]}, "n": 12}, {"size": 0.5},
                     "bottom", "top"),
        "solid": (solid, {"size": 0.3}, "left", "right"),
        "msh": ({"type": "file", "path": "part.msh"}, {}, "left", "right"),
        "inp": ({"type": "file", "path": "part.inp", "names": {"left": "wall"}}, {}, "wall", {"x": 2.0, "y": [0, 1]}),
    }


@pytest.mark.parametrize("kind", ["rectangle", "box", "drawing", "extruded", "layers", "revolved", "solid", "msh", "inp"])
def test_an2_every_kind_of_part(kind, tmp_path):
    part, mesh, held, pulled = parts(tmp_path)[kind]
    flat = kind in ("rectangle", "drawing")
    force = [3.0, -1.0] if flat else [3.0, -1.0, 0.5]
    d = {"part": part, "mesh": mesh, "material": STEEL, "supports": [{"type": "fixed", "where": held, "name": "wall support"}],
         "loads": [{"type": "force", "where": pulled, "force": force}]}
    o = run_analysis(read_analysis(d, tmp_path))
    got = o.summary["cases"]["load"]["reactions"]["wall support"]["force"]
    assert np.abs(np.array(got) + force).max() < 1e-8 * 3.0
    assert o.summary["status"] == "ok" and o.summary["mesh"]["element"] == ("H8" if kind == "inp" else "T6" if flat else "T10")


def test_an2_two_tied_parts():
    plate = {"type": "extruded", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [60, 20]}, "height": 4, "n": 2}
    tab = {"type": "extruded", "outline": {"type": "rectangle", "lo": [40, 2], "hi": [90, 18]}, "height": 3, "start": 4, "mesh": {"size": 6}}
    d = {"parts": {"plate": plate, "tab": tab}, "mesh": {"size": 8}, "materials": {"plate": STEEL, "tab": {"E": 3000.0, "nu": 0.3}},
         "supports": [{"type": "fixed", "where": "plate.left"}], "connections": [{"type": "tie", "from": "tab.lower", "to": "plate.upper"}],
         "loads": [{"type": "force", "where": "tab.right", "force": [100, 0, -20]}]}
    o = run(d)
    assert o.summary["mesh"]["regions"] == ["plate", "tab"]
    assert np.allclose(o.summary["cases"]["load"]["reactions"]["plate.left"]["force"], [-100, 0, 20], atol=1e-6)
    wrong = copy.deepcopy(d)
    del wrong["connections"]
    with pytest.raises(Exception, match="can move without strain"):
        run(wrong)


def test_an3_units():
    a = run(BRACKET)
    d = yaml.safe_load(BRACKET)
    text = yaml.safe_dump(d).replace("length: mm", "length: m")
    e = yaml.safe_load(text)
    p = e["part"]["outline"]
    p["points"] = [[f"{v} mm" for v in q] for q in p["points"]]
    p["radii"] = [f"{v} mm" for v in p["radii"]]
    e["mesh"]["size"] = "8 mm"
    b = run(e)
    x, y = a.summary["cases"]["weight"], b.summary["cases"]["weight"]
    assert x["largest displacement"] == pytest.approx(1e3 * y["largest displacement"], rel=1e-9)
    assert x["largest von Mises stress"] == pytest.approx(1e-6 * y["largest von Mises stress"], rel=1e-9)
    assert a.summary["units"] == ["mm", "N", "K"] and b.summary["units"] == ["m", "N", "K"]


def test_an4_combinations():
    d = yaml.safe_load(BRACKET)
    d["loads"]["heat"] = [{"type": "temperature", "change": "40 K"}]
    d["combinations"] = {"both": {"weight": 1.35, "heat": 0.5}}
    s = run(d).solution
    e = yaml.safe_load(BRACKET)
    e["loads"] = {"both": [{"type": "force", "where": "tip", "force": [0, -1.62e3]}, {"type": "temperature", "change": "20 K"}]}
    t = run(e).solution
    assert np.abs(s.displacement("both") - t.displacement()).max() < 1e-9 * np.abs(t.displacement()).max()
    assert np.abs(s.stress("both") - t.stress()).max() < 1e-9 * np.abs(t.stress()).max()
    assert s.energy("both") == pytest.approx(t.energy(), rel=1e-9)
    assert np.allclose(s.reaction("wall", "both")[0], t.reaction("wall")[0], rtol=1e-9, atol=1e-6)
    with pytest.raises(ModelError, match="already"):
        s.combined({"heat": {"weight": 1.0}})
    with pytest.raises(ModelError, match="empty"):
        s.combined({"x": {}})


def bar(**limit):
    return {"part": {"type": "rectangle", "size": [4, 1], "cells": [8, 2]}, "material": STEEL,
            "supports": [{"type": "roller", "where": "left"}, {"type": "fixed", "where": {"x": 0, "y": 0}}],
            "loads": [{"type": "force", "where": "right", "force": [10, 0]}], "limits": [{"stress": "von_mises", "safety": 2.0, **limit}]}


def test_an5_verdicts():
    good, bad = run(bar(upper=20.2)), run(bar(upper=19.8))
    assert good.summary["limits"][0]["verdict"] == "PASS" and good.summary["status"] == "ok"
    assert bad.summary["limits"][0]["verdict"] == "FAIL" and bad.summary["status"] == "check"
    assert good.summary["limits"][0]["reserve"] == pytest.approx(1.01, rel=1e-9)
    coarse = yaml.safe_load(BRACKET)
    coarse["mesh"]["size"] = 20
    first = run(coarse, limits=[{"stress": "von_mises", "upper": 1.0, "where": "fillet"}]).summary["limits"][0]
    assert first["verdict"] == "FAIL" and first["uncertainty"] > 0.02
    edge = run(coarse, limits=[{"stress": "von_mises", "upper": first["value"] * (1 + first["uncertainty"] / 2), "where": "fillet"}])
    assert edge.summary["limits"][0]["verdict"] == "UNVERIFIED"
    d = yaml.safe_load(BRACKET)
    d["loads"] = {"heat": [{"type": "temperature", "change": "40 K"}], **d["loads"]}
    d["solve"] = {"error": 0.02, "peak": 0.02}
    whole = run(d, limits=[{"stress": "von_mises", "upper": 1e9}])
    assert whole.summary["limits"][0]["verdict"] == "UNVERIFIED" and any("still grows" in n for n in whole.notes)
    fillet = run(d, limits=[{"stress": "von_mises", "upper": 1e3, "where": "fillet"}, {"displacement": "size", "upper": 5.0}])
    assert [q["verdict"] for q in fillet.summary["limits"]] == ["PASS", "PASS"] and fillet.adapted.reached


def test_an6_wrong_files():
    d = yaml.safe_load(LUG)
    d["materiel"] = 1
    d["supports"] = [{"type": "fixd", "where": "left"}, {"type": "fixed", "were": "left"}]
    d["material"]["E"] = "210 kg"
    d["loads"]["pull"][0]["force"] = ["20 mm", 0, 0]
    d["combinations"] = {"x": {"pul": 1.0}}
    d["part"]["holes"][0]["radius"] = "big"
    with pytest.raises(ConfigError) as e:
        read_analysis(d)
    where = dict(e.value.errors)
    assert "did you mean" in where["materiel"] and "radius" in " ".join(where)
    d["part"]["holes"][0]["radius"] = 8
    with pytest.raises(ConfigError) as e:
        read_analysis(d)
    where = dict(e.value.errors)
    assert {"materiel", "supports.0.type", "supports.1.were", "supports.1.where", "material.E", "loads.pull.0.force.0"} <= set(where)
    assert "fixed" in where["supports.0.type"] and "pressure" in where["material.E"]
    with pytest.raises(ConfigError, match='called "where"'):
        read_analysis(yaml.safe_load(LUG.replace("where: left", "on: left")))
    cases = [({"loads": {}}, "loads", "missing"), ({"solve": {"peak": 0.1}}, "solve.peak", "solve.error"),
             ({"combinations": {"up": {"pull": 1}}}, "combinations.up", "already"), ({"modes": -1}, "modes", "number"),
             ({"limits": [{"stress": "mises", "upper": 1}]}, "limits.0.stress", "von_mises"),
             ({"limits": [{"frequency": 1, "lower": 1}]}, "limits.0.frequency", "number of a mode"),
             ({"results": [{"point": "tip"}]}, "results.0.point", "no point"), ({"thickness": 2}, "thickness", "plane parts"),
             ({"mesh": {"element": "Q9", "size": 3}}, "mesh.element", "T10"), ({"mesh": {}}, "mesh.size", "missing")]
    for change, place, text in cases:
        with pytest.raises(ConfigError) as e:
            read_analysis({**yaml.safe_load(LUG), **change})
        assert any(p == place and text in t for p, t in e.value.errors), (change, e.value.errors)
    with pytest.raises(ConfigError, match="bore2") as e:
        run(LUG, loads=[{"type": "pressure", "where": "bore2", "value": 1.0}])
    assert e.value.errors[0][0] == "loads.load.0" and "upper" in str(e.value)
    with pytest.raises(ConfigError, match="crosses"):
        read_analysis({**yaml.safe_load(LUG), "part": {"type": "drawing", "outline": {"type": "polygon", "points": [[0, 0], [4, 3], [4, 0], [0, 2]]}}})


def test_an7_written_files(tmp_path):
    (tmp_path / "lug.yaml").write_text(LUG + "modes: 2\nresults: [{displacement: x, where: bore, take: mean}, {reaction: left}]\n")
    lines = []
    o, folder, code = analyse(tmp_path / "lug.yaml", tmp_path / "out", lines.append)
    r = json.loads((folder / "results.json").read_text(encoding="utf-8"))
    assert code == 0 and r == json.loads(json.dumps(o.summary)) and any("pull" in v for v in lines) and lines[-1].endswith("out")
    v = read_vtu(folder / "fields.vtu")
    assert np.abs(v.point_data["pull displacement"] - o.solution.displacement("pull")).max() < 1e-12
    assert np.nanmax(v.point_data["up von Mises"]) <= r["cases"]["up"]["largest von Mises stress"] * (1 + 1e-9)
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "http" not in re.sub(r"<script type='application/json'.*?</script>", "", page, flags=re.S)
    D = json.loads(re.search(r"id=data>(.*?)</script>", page, re.S).group(1))
    points, tri, edge, at = surface(o.model.mesh, o.model.material_of)
    raw = lambda s, t: np.frombuffer(base64.b64decode(s), t)
    assert D["n"] == len(points) and np.array_equal(raw(D["tri"], "<u4").reshape(-1, 3), tri) and len(raw(D["edge"], "<u4")) == 2 * len(edge)
    assert np.allclose(raw(D["x"], "<f4").reshape(-1, 3), o.model.mesh.points[points[:, 0]], rtol=1e-6)
    case = D["cases"][1]
    move = raw(case["move"]["d"], "<i2").reshape(-1, 3) / 32767 * case["move"]["top"]
    assert np.abs(move - o.solution.displacement("up")[points[:, 0]]).max() <= case["move"]["top"] * 2 ** -15
    f = case["fields"][0]
    shown = f["lo"] + raw(f["d"], "<u2") * (f["hi"] - f["lo"]) / 65535
    s = o.recovered("up")
    assert np.abs(shown - s.von_mises()[at[:, 0], at[:, 1]]).max() <= (f["hi"] - f["lo"]) * 2 ** -15
    assert [c["name"][:6] for c in D["cases"]] == ["pull", "up", "mode 1", "mode 2"]


def test_an8_frequency():
    d = {"part": {"type": "box", "size": [20, 1, 1], "cells": [20, 2, 2]}, "material": {"E": 1.0, "nu": 0.0, "rho": 1.0},
         "supports": [{"type": "fixed", "where": "left"}], "modes": 2, "limits": [{"frequency": 1, "lower": 1e-4}]}
    f = run(d).summary["frequencies"][0]
    exact = 1.875104068711961 ** 2 / (2 * np.pi * 400) * np.sqrt(1 / 12)
    assert f["frequency"] == pytest.approx(exact, rel=1e-2)
    d["part"]["cells"] = [8, 1, 1]
    d["material"]["nu"] = 0.3
    rough = run(d).summary["frequencies"][0]
    d["part"]["cells"] = [40, 4, 4]
    fine = run(d).summary["frequencies"][0]["frequency"]
    true = 1 - fine / rough["frequency"]
    assert true / 3 < rough["error"] < 3 * true


def test_an9_findings():
    codes = lambda o: {f["code"] for f in o.summary["findings"] if f["level"] != "note"}
    base = {"part": {"type": "box", "size": [4, 1, 1], "cells": [8, 3, 3]}, "material": {"E": 1e5, "nu": 0.3, "yield": 1e3},
            "supports": [{"type": "fixed", "where": "left"}], "loads": [{"type": "force", "where": "right", "force": [0, 0, -1]}]}
    assert codes(run(base)) == {"held_edge"}                                       # the end of a held face, since FD_T01_held_edges
    assert "linear_cells" in codes(run(base, mesh={"element": "T4"})) and "coarse" in codes(run(base, mesh={"element": "T4"}))
    soft = {"E": 1e5, "nu": 0.499}                                                  # since FD_M03 the default cells can do this: a note only
    assert "incompressible" not in codes(run(base, material=soft))
    assert "incompressible" in codes(run(base, material=soft, solve={"dilatation": "full"}))
    big = run(base, loads=[{"type": "force", "where": "right", "force": [0, 0, -450]}])  # -300 moves it by a fifth of its length and
                                                                                         # changes 4 %: no warning since FD_V01b
    assert {"yield", "large_displacement"} <= codes(big) and "no yielding" in " ".join(describe(big.summary))
    a = box(2, 2, 2, element="T10")
    from toporlogy.fem.mesh.solid import joined
    split = joined(a, box(2, 2, 2, element="T10", origin=(1, 0, 0)), tol=0.0)
    f = [v for v in check_mesh(split) if v.code == "gap"]
    assert len(f) == 1 and "25 pair" in f[0].text and str(f[0]).startswith("warning")


def test_an10_command(tmp_path, capsys):
    good, bad, wrong = tmp_path / "good.yaml", tmp_path / "bad.yaml", tmp_path / "wrong.yaml"
    good.write_text(yaml.safe_dump(bar(upper=30.0)))
    bad.write_text(yaml.safe_dump(bar(upper=10.0)))
    wrong.write_text("part: {type: rectangle}\n")
    assert main(["analyse", str(good), "--out", str(tmp_path / "a")]) == 0
    assert main(["analyse", str(bad), "--out", str(tmp_path / "b")]) == 1 and "FAIL" in capsys.readouterr().out
    assert main(["analyse", str(wrong)]) == 2 and "part.size" in capsys.readouterr().err
    assert main(["analyse", str(good), "--check"]) == 0
    text = capsys.readouterr().out
    assert "bottom, left, right, top" in text and "every rigid motion is stopped" in text
    d = bar(upper=30.0)
    d["supports"] = d["supports"][:1]
    good.write_text(yaml.safe_dump(d))
    assert main(["analyse", str(good), "--check"]) == 1 and "slides along" in capsys.readouterr().out


HOOK = """
name: hook
domain:
  type: mesh
  generator: drawing
  h: 3.0
  outline: {type: polygon, points: [[0, 0], [60, 0], [60, 24], [24, 24], [24, 70], [0, 70]], names: [bottom, tip, upper, inner, top, wall]}
  holes: [{type: circle, centre: [48, 12], radius: 4, name: pin}]
  inside: [{region: ring, type: circle, centre: [48, 12], radius: 7}]
  keep: [ring]
supports: [{set: wall, fix: all}]
load_cases: [{name: pull, loads: [{set: pin, force: [0, -1], distribute: traction}]}]
chain: [{type: density_filter, rmin: 5.0}]
constraints: [{response: volume, upper: 0.4}]
run: {max_iter: 12, tol: 0.001}
"""


@pytest.mark.parametrize("kind", ["drawing", "file"])
def test_an11_topology_study(kind, tmp_path):
    d = yaml.safe_load(HOOK)
    if kind == "file":
        o = Outline(polygon([(0, 0), (60, 0), (60, 24), (24, 24), (24, 70), (0, 70)], ["bottom", "tip", "upper", "inner", "top", "wall"]))
        o.hole(circle((48, 12), 4, "pin")).inside(circle((48, 12), 7), "ring")
        write_mesh(tmp_path / "hook.msh", mesh_outline(o, 3.0, "T3"))
        d["domain"] = {"type": "mesh", "generator": "file", "path": str(tmp_path / "hook.msh"), "keep": ["ring"]}
    (tmp_path / "hook.yaml").write_text(yaml.safe_dump(d))
    assert main(["run", str(tmp_path / "hook.yaml"), "--out", str(tmp_path / "a"), "-q"]) in (0, 1)
    x = np.load(tmp_path / "a" / "result.npz")["xphys"]
    from toporlogy.configuration.mesh_build import _mesh
    cfg = yaml.safe_load((tmp_path / "a" / "config.resolved.yaml").read_text(encoding="utf-8"))
    m = _mesh(cfg["domain"])
    ring = m.region("ring")
    assert len(x) == m.n_cells and (x[ring] == 1.0).all() and 0 < len(ring) < m.n_cells
    V = ElasticModel(m, Elastic(E=1.0, nu=0.3)).problem.geom.dV.sum(axis=1)
    summary = json.loads((tmp_path / "a" / "summary.json").read_text(encoding="utf-8"))
    assert summary["constraints"][0]["value"] == pytest.approx(x @ V / V.sum(), rel=1e-6) and x @ V / V.sum() < 0.4 * (1 + 1e-3)
    assert main(["run", str(tmp_path / "a" / "config.resolved.yaml"), "--out", str(tmp_path / "b"), "-q"]) in (0, 1)
    assert np.array_equal(x, np.load(tmp_path / "b" / "result.npz")["xphys"])
    assert main(["report", str(tmp_path / "a")]) == 0
    page = (tmp_path / "a" / "report.html").read_text(encoding="utf-8")
    assert "density of the design" in page and page.count("fill-opacity") > 3


def test_an11_refusals():
    from toporlogy.configuration.resolve import resolve
    from toporlogy.optimization.mesh_study import MeshDomain
    for change, place in (({"keep": ["rng"]}, "domain.keep.0"), ({"void": ["ring"]}, "domain.void"), ({"element": "H8"}, "domain.element"),
                          ({"h": -1.0}, "domain")):
        d = yaml.safe_load(HOOK)
        d["domain"].update(change)
        with pytest.raises(ConfigError) as e:
            resolve(d)
        assert any(p.startswith(place) for p, _ in e.value.errors), e.value.errors
    d = yaml.safe_load(HOOK)
    d["supports"][0]["set"] = "left"
    with pytest.raises(ConfigError, match="wall"):
        resolve(d)
    m = box(2, 2, 2)
    with pytest.raises(ValueError, match="no cell"):
        MeshDomain(m, keep=np.ones(8, bool))
    with pytest.raises(ValueError, match="no cell in both"):
        MeshDomain(m, keep=np.arange(8) < 2, void=np.arange(8) < 3)
    dom = MeshDomain(m, keep=np.arange(8) < 2, void=np.arange(8) == 7)
    assert dom.n_design == 5 and np.allclose(dom.uniform_start(0.5, weighted=True), (4 - 2) / 5)


def test_an12_watched_places():
    a = read_analysis(yaml.safe_load(BRACKET) | {"loads": {"heat": [{"type": "temperature", "change": "40 K"}, {"type": "force", "where": "tip", "force": [0, -500]}]}})
    r = adapt(a.mesher, a.setup, a.size, 0.02, peak=0.02, watch=lambda m: select(m, "fillet", False))
    assert r.reached and not r.growing and "watched stress" in r.table()
    assert abs(r.steps[-1].watched / r.steps[-2].watched - 1) < 0.02 and r.steps[-1].stress > r.steps[-1].watched
    free = adapt(a.mesher, a.setup, a.size, 0.02, peak=0.02)
    assert not free.reached and free.growing and any("still grows" in n and "(0, " in n for n in free.notes)


def test_measures():
    s = np.array([[3.0, 1.0, 0.0, 0.0, 0.0, 2.0]])
    w = np.linalg.eigvalsh([[3.0, 2, 0], [2, 1, 0], [0, 0, 0]])
    assert stress_measure(s, "max_principal", "stress", 0.3)[0] == pytest.approx(w[-1])
    assert stress_measure(s, "min_principal", "stress", 0.3)[0] == pytest.approx(w[0])
    assert stress_measure(s[:, [0, 1, 5]], "zz", "strain", 0.3)[0] == pytest.approx(1.2)
    assert stress_measure(s[:, [0, 1, 5]], "zz", "stress", 0.3)[0] == 0.0 and stress_measure(s, "xy", "stress", 0.3)[0] == 2.0
