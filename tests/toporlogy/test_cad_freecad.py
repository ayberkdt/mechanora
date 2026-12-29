"""FreeCAD as a program beside the library (prereg docs/foundations/prereg/GP_G3_freecad.md, and RT2 of GP_G2_files.md)."""
from __future__ import annotations

import math
import os
import stat
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pytest
from _cad_samples import _freecad, box, box_body, cad_test, compound, cut, freecad_test, known_parts, rod

HERE = Path(__file__).resolve().parent
pi = math.pi


@pytest.fixture(scope="module")
def docs(tmp_path_factory) -> Path:
    """The documents of _freecad_docs.py, drawn by FreeCAD."""
    d = tmp_path_factory.mktemp("docs")
    r = subprocess.run([_freecad(), str(HERE / "_freecad_docs.py")], env={**os.environ, "TOPORLOGY_DOCS": str(d), "FREECAD_USER_HOME": str(d), "QT_QPA_PLATFORM": "offscreen"},
                       capture_output=True, text=True, timeout=300)
    assert "ALL DRAWN" in r.stdout, (r.stdout + r.stderr)[-3000:]
    return d


@pytest.fixture(scope="module")
def opened(docs) -> dict:
    from toporlogy.cad.freecad import open_freecad
    return {n: open_freecad(docs / f"{n}.FCStd") for n in NAMES}


NAMES = ("bracket", "block", "variables", "shaft", "ribs", "rounded", "tray", "primitives", "angle", "machine", "joined")
PLATE = box_body(60, 40, 8, (30, 20, 4))


def turn(axis, degrees, t=(0.0, 0.0, 0.0)):
    a, w = np.asarray(axis, float) / np.linalg.norm(axis), math.radians(degrees)
    X = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    T = np.eye(4)
    T[:3, :3], T[:3, 3] = np.eye(3) + math.sin(w) * X + (1 - math.cos(w)) * X @ X, t
    return T


#: volume as a function of the values of the free parameters, for documents that are recomputed
VOLUMES = {
    "bracket": lambda v: v["width"] * v["depth"] * v["thick"] - 2 * pi * (v["hole"] / 2) ** 2 * v["thick"],
    "block": lambda v: v["Length"] * v["Width"] * v["Height"] - pi * v["Radius"] ** 2 * v["Height"],
    "variables": lambda v: 2 * v["side"] ** 2 * v["height"],
    "shaft": lambda v: pi * v["width"] ** 2 * v["depth"],
    "ribs": lambda v: v["width"] * v["depth"] * 3 + v["number"] * 2 * v["depth"] * 7,
    "rounded": lambda v: v["width"] * v["depth"] * 10 - (1 - pi / 4) * v["Radius"] ** 2 * 10 - v["Size"] ** 2 / 2 * 10,
    "tray": lambda v: v["Length"] * v["Width"] * v["Height"] - (v["Length"] - 4) * (v["Width"] - 4) * (v["Height"] - 2),
    "angle": lambda v: v["length"] ** 2 * math.tan(math.radians(v["slope"])) / 2 * 10,
}
BIND = {
    "bracket": {"width": ("Sizes.width", 40, 90), "depth": ("Sizes.depth", 25, 60), "thick": ("Sizes.thick", 3, 15), "hole": ("Sizes.hole", 2, 12)},
    "block": {"Length": ("Box.Length", 20, 50), "Width": ("Box.Width", 15, 40), "Height": ("Box.Height", 5, 14), "Radius": ("Rod.Radius", 1, 4.5)},
    "variables": {"side": ("Vars.side", 10, 40), "height": ("Vars.height", 5, 30)},
    "shaft": {"width": ("Half.Constraints.width", 2, 15), "depth": ("Half.Constraints.depth", 20, 90)},
    "ribs": {"number": ("Vars.number", 2, 9), "width": ("Outline.Constraints.width", 90, 140)},
    "rounded": {"width": ("Outline.Constraints.width", 40, 40), "depth": ("Outline.Constraints.depth", 30, 30), "Radius": ("Fillet.Radius", 1, 9), "Size": ("Chamfer.Size", 1, 8)},
    "tray": {"Length": ("Box.Length", 20, 90), "Width": ("Box.Width", 20, 70), "Height": ("Box.Height", 8, 40)},
    "angle": {"length": ("Wedge.Constraints.length", 15, 60), "slope": ("Wedge.Constraints.slope", 10, 50)},
}
START = {n: {"bracket": 19200 - 144 * pi, "block": 6000 - 160 * pi, "variables": 15000, "shaft": 1440 * pi, "ribs": 11100, "rounded": 12000 - 40 * 4 * (1 - pi / 4) - 45, "tray": 10192,
             "angle": 4500 * math.tan(math.radians(30))}[n] for n in VOLUMES}


# ------------------------------------------------------------------------------------------------ the program
@freecad_test
def test_fc1_the_program_is_found_and_described(tmp_path, monkeypatch):
    from toporlogy.cad.freecad import NoFreeCad, find_freecad
    p = find_freecad()
    assert p.version[:2] >= (1, 1) and {"PartDesign", "Sketcher", "Spreadsheet", "Import"} <= set(p.can) and p.kernel.count(".") == 2
    with pytest.raises(NoFreeCad, match="there is no FreeCAD"):
        find_freecad(tmp_path / "FreeCADCmd")
    monkeypatch.setenv("TOPORLOGY_FREECADCMD", str(tmp_path / "nothing"))
    with pytest.raises(NoFreeCad, match="TOPORLOGY_FREECADCMD"):
        find_freecad()
    for name, text, says in (("other", "echo hello", "does not answer"), ("old", "echo '@@[[\"0\", \"21\", \"2\"], \"7.6.3\", [\"Part\"]]'", "1.1 or later")):
        f = tmp_path / name
        f.write_text(f"#!/bin/sh\n{text}\n")
        f.chmod(f.stat().st_mode | stat.S_IEXEC)
        with pytest.raises(NoFreeCad, match=says):
            find_freecad(f)


@freecad_test
def test_fc2_measures_by_freecad_by_us_and_by_formulas(opened):
    seen = 0
    for name, d in opened.items():
        assert not d.errors and d.assembly() is d.shape
        for k, p in d.shape.parts.items():
            m, own = d.measures[k], p.mass()
            seen += 1
            assert len(m["solids"]) == len(p.solids) == 1 and m["faces"] == len(p.faces) and m["valid"], (name, k)
            s = m["solids"][0]
            assert abs(s["volume"] / p.volume - 1) < 1e-9 and abs(m["area"] / p.area - 1) < 1e-9
            assert np.abs(np.array(s["centre"]) - own.centre).max() < 1e-7
            assert np.abs(np.array(s["inertia"]).reshape(3, 3) - own.inertia).max() < 1e-9 * np.trace(own.inertia)
        if name in START:
            assert abs(d.shape.one().volume / START[name] - 1) < 1e-9
    assert seen == 8 + 4 + 2 + 1
    v = {k: p.volume for k, p in opened["primitives"].shape.parts.items()}
    want = {"Ball": 4 / 3 * pi * 125, "Ring": 2 * pi ** 2 * 8 * 4, "Cone": pi * 9 / 3 * (36 + 12 + 4), "Prism": 1.5 * math.sqrt(3) * 49 * 11}
    assert v == pytest.approx(want, rel=1e-9)


@freecad_test
def test_fc3_groups_links_rows_and_an_assembly(opened):
    a = opened["machine"].shape
    assert list(a.tree()) == ["machine", "  joint", "    plate  [plate]", "    pin  [pin]", "    upper plate  [plate]", "  second joint", "    plate  [plate]", "    pin  [pin]",
                              "    upper plate  [plate]", "  row", "    row_0  [pin]", "    row_1  [pin]", "    row_2  [pin]"]
    top, up, second = turn((0, 0, 1), 15, (1, 2, 3)), turn((0, 0, 1), 90, (0, 0, 20)), turn((1, 2, 3), 40, (100, 0, 0))
    row = [turn((0, 0, 1), 0, (10 * i, 60, 0)) for i in range(3)]
    want = [top, top, top @ up, top @ second, top @ second, top @ second @ up, *[top @ r for r in row]]
    for i, T in zip(a.instances, want, strict=True):
        assert np.abs(i.place - T).max() < 1e-9, i.path
    assert a.used == {"plate": 4, "pin": 5}
    m = a.mass()
    assert abs(m.mass - (4 * 6000 + 5 * 225 * pi)) < 1e-6
    b = opened["joined"].shape
    assert [(i.path, i.place[2, 3]) for i in b.instances] == [("assembly/Base", 0.0), ("assembly/lid", 5.0)] and b.used == {"Base": 2}


# ------------------------------------------------------------------------------------------------ safety
@freecad_test
def test_fc4_code_and_other_files_are_refused_before_freecad_starts(docs, monkeypatch):
    from toporlogy.cad import freecad as F
    program = F.find_freecad()
    with monkeypatch.context() as m:
        m.setattr(F, "_run", lambda *a, **k: pytest.fail("FreeCAD was started"))
        with pytest.raises(F.FreeCadError, match="handled by _freecad_docs.Grower") as e:
            F.open_freecad(docs / "scripted.FCStd", program=program)
        assert e.value.stage == "refused"
        with pytest.raises(F.FreeCadError, match="opens source.FCStd"):
            F.open_freecad(docs / "linked.FCStd", program=program)
    d = F.open_freecad(docs / "linked.FCStd", allow_code=True)
    assert abs(d.shape.one().volume - 1000) < 1e-9


HANG = """
import FreeCAD as App, Part, os, sys
doc = App.newDocument("slow")
body = doc.addObject("PartDesign::Body", "Body")
s = body.newObject("Sketcher::SketchObject", "S")
s.addGeometry(Part.Circle(App.Vector(0, 0, 0), App.Vector(0, 0, 1), 1), False)
p = body.newObject("PartDesign::Pad", "Pad"); p.Profile = s; p.Length = 1
n = body.newObject("PartDesign::LinearPattern", "Row"); n.Originals = [p]; n.Direction = (s, ["H_Axis"]); n.Length = 100; n.Occurrences = 2
body.Tip = n; doc.recompute(); doc.saveAs(sys.argv[-1] if sys.argv[-1].endswith("FCStd") else os.environ["OUT"]); os._exit(0)
"""


@freecad_test
def test_fc5_a_document_that_hangs_is_ended(tmp_path):
    from toporlogy.cad.freecad import FreeCadDesign
    (tmp_path / "s.py").write_text(HANG)
    subprocess.run([_freecad(), str(tmp_path / "s.py")], env={**os.environ, "OUT": str(tmp_path / "slow.FCStd"), "FREECAD_USER_HOME": str(tmp_path)}, capture_output=True, timeout=120)
    d = FreeCadDesign(tmp_path / "slow.FCStd", {"n": "Row.Occurrences"}, pieces=None, timeout=6.0)
    t = time.time()
    m = d.make({"n": 20000})
    took = time.time() - t
    assert not m.ok and "within 6 s" in m.why[0] and 6.0 <= took < 12.0
    left = subprocess.run(["ps", "-eo", "args"], capture_output=True, text=True).stdout
    assert not [x for x in left.splitlines() if "FreeCADCmd" in x and "_freecad_worker" in x]


@freecad_test
def test_fc6_the_original_never_changes(docs, tmp_path):
    from toporlogy.cad.freecad import FreeCadDesign, FreeCadError, open_freecad
    from toporlogy.core.digest import file_digest
    f = docs / "bracket.FCStd"
    before = file_digest(f), f.stat().st_mtime_ns
    d = FreeCadDesign(f, {"width": "Sizes.width"})
    made = d.make({"width": 71.0}, save=tmp_path / "wider.FCStd")
    assert made.ok and open_freecad(tmp_path / "wider.FCStd").parameter("Sizes.width").value == 71.0
    with pytest.raises(FreeCadError, match="over itself"):
        open_freecad(f, save=f)
    assert (file_digest(f), f.stat().st_mtime_ns) == before


@freecad_test
def test_fc7_addons_of_the_user_are_not_loaded(docs, tmp_path, monkeypatch):
    from toporlogy.cad.freecad import open_freecad
    trace = tmp_path / "trace.txt"
    for where in ("Mod", "v1-1/Mod"):
        d = tmp_path / "home" / where / "Planted"
        d.mkdir(parents=True)
        (d / "Init.py").write_text(f"open({str(trace)!r}, 'a').write('loaded')\n")
    for v in ("FREECAD_USER_HOME", "FREECAD_USER_DATA"):
        monkeypatch.setenv(v, str(tmp_path / "home"))
    open_freecad(docs / "block.FCStd")
    assert not trace.exists()
    open_freecad(docs / "block.FCStd", addons=True)
    assert trace.exists()


# ------------------------------------------------------------------------------------------------ parameters
@freecad_test
def test_fp1_the_parameters_are_found(opened):
    def of(name):
        return {p.target: (round(p.value, 9), p.unit, p.driven_by) for p in opened[name].parameters}
    b = of("bracket")
    assert b["Sizes.width"] == (60.0, "mm", None) and b["Sizes.pitch"] == (40.0, "mm", "width - 20 mm")
    assert b["Outline.Constraints.width"] == (60.0, "mm", "Sizes.width") and b["Holes.Constraints.radius1"][2] == "Sizes.hole / 2" and b["Pad.Length"][2] == "Sizes.thick"
    assert of("block")["Rod.Radius"] == (4.0, "mm", None) and of("block")["Rod.Height"][2] == "Box.Height + 20 mm"
    v = of("variables")
    assert v["Vars.side"] == (25.0, "mm", None) and v["Vars.double"] == (50.0, "mm", "side * 2")
    assert {p.note for p in opened["variables"].parameters if p.target == "Vars.height"} == {"height of the block"}
    assert of("shaft")["Half.Constraints.width"] == (6.0, "mm", None) and of("shaft")["Turned.Angle"] == (360.0, "deg", None)
    assert of("ribs")["Vars.number"] == (5.0, "", None) and of("rounded")["Fillet.Radius"] == (4.0, "mm", None) and of("rounded")["Chamfer.Size"] == (3.0, "mm", None)
    assert of("tray")["Tray.Value"] == (-2.0, "mm", None) and of("primitives")["Ring.Radius2"] == (2.0, "mm", None)
    assert of("angle")["Wedge.Constraints.slope"] == (30.0, "deg", None) and of("machine")["Pin.Height"] == (25.0, "mm", None) and of("joined")["Base.Length"] == (20.0, "mm", None)


@freecad_test
@pytest.mark.parametrize("name", list(VOLUMES))
def test_fp2_other_values_give_the_shape_of_the_formula(docs, name):
    from toporlogy.cad.freecad import FreeCadDesign
    d = FreeCadDesign(docs / f"{name}.FCStd", BIND[name])
    rng = np.random.default_rng(len(name))
    own = {p.name: p.value for p in d.parameters}
    if name == "ribs":
        own["depth"] = 30.0
    assert abs(d.start.shape.one().volume / VOLUMES[name](own) - 1) < 1e-9
    for _ in range(4):
        x = {p.name: round(float(rng.uniform(p.lower, p.upper)), 3) for p in d.parameters}
        if name == "ribs":
            x["number"] = float(round(x["number"]))
        m = d.make(x)
        assert m.ok, (x, m.why)
        assert abs(m.part().volume / VOLUMES[name]({**own, **x}) - 1) < 1e-9, x
    if name == "bracket":
        assert m.driven["Sizes.pitch"] == pytest.approx(x["width"] - 20)


@freecad_test
@pytest.mark.parametrize("name", ["bracket", "block", "shaft", "tray"])
def test_fp6_the_same_design_drawn_twice(docs, name):
    """FreeCAD recomputes a document; we draw the same shape with our kernel from the same numbers (added after the first
    run, as evidence by another program)."""
    from _cad_samples import box, cut, rod

    from toporlogy.cad.freecad import FreeCadDesign
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    draw = {
        "bracket": lambda v: cut(K, box(K, v["width"], v["depth"], v["thick"]), *(rod(K, v["hole"] / 2, 60, (x, v["depth"] / 2, -20)) for x in (10.0, v["width"] - 10))),
        "block": lambda v: cut(K, box(K, v["Length"], v["Width"], v["Height"]), rod(K, v["Radius"], 60, (15, 10, -20))),
        "shaft": lambda v: rod(K, v["width"], v["depth"]),
        "tray": lambda v: cut(K, box(K, v["Length"], v["Width"], v["Height"]), box(K, v["Length"] - 4, v["Width"] - 4, 60, (2, 2, 2)))}
    d = FreeCadDesign(docs / f"{name}.FCStd", BIND[name])
    rng = np.random.default_rng(100 + len(name))
    for _ in range(3):
        x = {p.name: round(float(rng.uniform(p.lower, p.upper)), 3) for p in d.parameters}
        a, b = d.make(x).part(), cad_part(draw[name](x), name)
        assert abs(a.volume / b.volume - 1) < 1e-9 and abs(a.area / b.area - 1) < 1e-9, x
        assert sorted(f.kind for f in a.faces if f.area > 1e-9) == sorted(f.kind for f in b.faces)
        for own, other in zip(a.mass().principal.moments, b.mass().principal.moments, strict=True):
            assert own == pytest.approx(other, rel=1e-9)
        size = b.box[1] - b.box[0]
        assert np.abs((a.box[1] - a.box[0]) / (size[[0, 2, 1]] if name == "shaft" and abs(a.box[1][2] - a.box[0][2] - size[2]) > 1e-6 else size) - 1).max() < 1e-9


@freecad_test
def test_fp3_failures_are_answers_with_reasons(docs, tmp_path):
    from toporlogy.cad.freecad import FreeCadDesign
    from toporlogy.cad.parameters import DesignHistory
    r = FreeCadDesign(docs / "rounded.FCStd", {"radius": "Fillet.Radius", "size": "Chamfer.Size"})
    b = FreeCadDesign(docs / "bracket.FCStd", {"thick": "Sizes.thick", "hole": "Sizes.hole", "width": "Sizes.width"},
                      limits={"the plate is wider than twice the hole": lambda v: v["width"] > 2 * v["hole"]})
    c = FreeCadDesign(docs / "block.FCStd", {"radius": "Rod.Radius"})
    s = FreeCadDesign(docs / "shaft.FCStd", {"width": "Half.Constraints.width"})
    h = DesignHistory("planted", path=tmp_path / "history.jsonl")
    h.add(b.make({"thick": 9.0}))
    cases = [("fillet", r, {"radius": 41.0}), ("thickness 0", b, {"thick": 0.0}), ("larger than the plate", b, {"hole": 41.0, "width": 83.0}), ("in two pieces", c, {"radius": 10.5}),
             ("negative", c, {"radius": -1.0}), ("a condition", b, {"hole": 35.0}), ("no width", s, {"width": 0.0})]
    for what, d, x in cases:
        m = d.make(x)
        assert not m.ok and m.shape is None and m.why and all(m.why), what
        h.add(m)
    assert h.rows[-2]["why"] == ["not allowed: the plate is wider than twice the hole"]
    assert "pieces" in " ".join(h.rows[4]["why"]) and h.last_sound["values"]["thick"] == 9.0 and len(h.rows) == 8


@freecad_test
def test_fp3_a_division_by_zero_in_an_expression(docs, tmp_path):
    """A cell that divides: width 20 makes the pitch 0; the holes fall together, which FreeCAD draws; a broken formula is reported."""
    from toporlogy.cad.freecad import FreeCadDesign
    f = tmp_path / "broken.FCStd"
    with zipfile.ZipFile(docs / "bracket.FCStd") as a, zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED) as b:
        for n in a.namelist():
            data = a.read(n)
            if n == "Document.xml":
                assert b"=width - 20 mm" in data
                data = data.replace(b"=width - 20 mm", b"=1600 mm^2 / (width - 20 mm)")
            b.writestr(n, data)
    d = FreeCadDesign(f, {"width": "Sizes.width"})
    assert d.make({"width": 60.0}).ok
    m = d.make({"width": 20.0})
    assert not m.ok and m.why


@freecad_test
def test_fp4_bounds_units_and_names(docs):
    from dataclasses import replace

    from toporlogy.cad.freecad import FreeCadDesign
    d = FreeCadDesign(docs / "bracket.FCStd", {"width": ("Sizes.width", 40, 90)})
    for x, says in (({"width": 95.0}, "outside 40 to 90"), ({"width": float("nan")}, "outside")):
        with pytest.raises(ValueError, match=says):
            d.make(x)
    with pytest.raises(KeyError, match="no such parameters: with"):
        d.make({"with": 1.0})
    with pytest.raises(ValueError, match="follows 'width - 20 mm'"):
        FreeCadDesign(docs / "bracket.FCStd", {"pitch": "Sizes.pitch"})
    with pytest.raises(KeyError, match="no parameter 'Sizes.wide'"):
        FreeCadDesign(docs / "bracket.FCStd", {"w": "Sizes.wide"})
    d._own = (replace(d.parameters[0], unit="inch", value=2.0, lower=1.0, upper=4.0),)
    assert abs(d.make({"width": 3.0}).part().volume / VOLUMES["bracket"]({"width": 76.2, "depth": 40, "thick": 8, "hole": 6}) - 1) < 1e-9
    w = FreeCadDesign(docs / "angle.FCStd", {"slope": "Wedge.Constraints.slope"})
    w._own = (replace(w.parameters[0], unit="rad", value=0.5),)
    assert abs(w.make({"slope": 0.6}).part().volume / (4500 * math.tan(0.6)) - 1) < 1e-9
    free = FreeCadDesign(docs / "bracket.FCStd")
    assert [p.name for p in free.parameters] == ["width", "depth", "thick", "hole"]


@freecad_test
def test_fp5_the_same_values_give_the_same_design(docs, tmp_path):
    from toporlogy.cad.freecad import FreeCadDesign
    from toporlogy.cad.parameters import DesignHistory
    h = DesignHistory("bracket", path=tmp_path / "h.jsonl")
    rows = []
    for _ in range(2):
        d = FreeCadDesign(docs / "bracket.FCStd", {"width": "Sizes.width"})
        for x in (55.0, 66.0):
            rows.append(h.add(d.make({"width": x}), mass=x))
    a, b, c, e = rows
    assert a["shape"] == c["shape"] and b["shape"] == e["shape"] and a["shape"] != b["shape"]
    assert a["digest"] == c["digest"] != b["digest"]
    back = DesignHistory.load(tmp_path / "h.jsonl")
    assert back.design == "bracket" and back.rows == h.rows and back.last_sound["results"] == {"mass": 66.0}


# ------------------------------------------------------------------------------------------------ files both ways
@freecad_test
def test_rt2_freecad_reads_our_files(tmp_path):
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.freecad import read_by_freecad
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    for i, k in enumerate(known_parts(occ())):
        p = cad_part(k.shape, k.name)
        tol = 1e-6 if k.name in ("elliptic prism", "ball of splines") else 1e-9
        for suffix in (".step", ".brep"):
            whole, m = read_by_freecad(write_cad(p, tmp_path / f"{i}{suffix}"))
            rows = [s for v in m.values() for s in v["solids"]]
            assert len(rows) == k.solids and sum(v["faces"] for v in m.values()) == len(p.faces)
            V = sum(s["volume"] for s in rows)
            if k.name != "ball of splines":                                            # see RT1: the kernel's plain rule
                assert abs(V / k.volume - 1) < tol, k.name
                assert abs(sum(v["area"] for v in m.values()) / k.area - 1) < max(tol, 1e-5 if k.name == "elliptic prism" else 0), k.name
            got = sum(q.volume * whole.used[n] for n, q in whole.parts.items())
            assert abs(got / k.volume - 1) < 1e-9, k.name


@freecad_test
def test_rt2_the_machine_in_freecad(tmp_path):
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.freecad import read_by_freecad
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    plate = cad_part(cut(K, box(K, 40, 30, 10), rod(K, 5, 20, (20, 15, -5))), "plate")
    pin = cad_part(rod(K, 5, 20), "pin")
    joint = (CadNode("a", np.eye(4), "plate"), CadNode("b", turn((0, 0, 1), 0, (0, 0, 10)), "plate"), CadNode("c", turn((0, 0, 1), 0, (20, 15, 0)), "pin"))
    whole = CadAssembly({"plate": plate, "pin": pin}, CadNode("machine", children=(CadNode("first", np.eye(4), children=joint), CadNode("second", turn((1, 2, 3), 35, (100, -20, 7)), children=joint))))
    back, _ = read_by_freecad(write_cad(whole, tmp_path / "m.step"))
    assert len(back.instances) == 6 and back.levels == 3
    for i, j in zip(whole.instances, back.instances, strict=True):
        p, q = whole.placed(i.path), back.placed(j.path)
        assert abs(p.volume / q.volume - 1) < 1e-9 and np.abs(p.mass().centre - q.mass().centre).max() < 1e-9 and np.abs(np.array(p.box) - np.array(q.box)).max() < 1e-6
        assert np.abs(i.place - j.place).max() < 1e-9


@freecad_test
def test_fx1_an_assembly_with_numbers_and_a_report_for_freecad(tmp_path):
    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.fcstd import look_into
    from toporlogy.cad.freecad import open_freecad, write_freecad
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()
    plate, pin = cad_part(box(K, 40, 30, 10), "plate"), cad_part(rod(K, 5, 20, (3, 4, 5)), "pin")
    leaves = (CadNode("plate", turn((0, 0, 1), 10, (1, 2, 3)), "plate"), CadNode("pin", np.eye(4), "pin"), CadNode("another pin", turn((1, 0, 0), 50, (9, 9, 9)), "pin"))
    whole = CadAssembly({"plate": plate, "pin": pin}, CadNode("whole", children=leaves))
    f = write_freecad(whole, tmp_path / "back.FCStd", cells=[("width", 41.5, "mm", "found by the study"), ("ribs", 7, "", "")], texts={"report": "line 1\nüç ve 4"})
    d = open_freecad(f)
    assert d.shape.used == {"plate": 1, "pin": 2} and [i.path for i in d.shape.instances] == ["whole/plate", "whole/pin", "whole/another pin"]
    for i, j in zip(whole.instances, d.shape.instances, strict=True):
        assert np.abs(i.place - j.place).max() < 1e-9
        assert abs(whole.parts[i.part].volume / d.shape.parts[j.part].volume - 1) < 1e-9 and np.abs(whole.placed(i.path).mass().centre - d.shape.placed(j.path).mass().centre).max() < 1e-9
    assert (d.parameter("Mechanora.width").value, d.parameter("Mechanora.width").unit, d.parameter("Mechanora.ribs").value) == (41.5, "mm", 7.0)
    text = next(o for o in look_into(f).objects if o.kind == "App::TextDocument")
    assert text.label == "report" and text.properties["Text"] == "line 1\nüç ve 4"
    with pytest.raises(FileExistsError):
        write_freecad(plate, f)


# ------------------------------------------------------------------------------------------------ without FreeCAD
@cad_test
def test_ft1_a_design_that_a_function_draws():
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.parameters import CadDesign, CadParameter, TemplateDesign
    K = occ()

    def draw(width, gap, rows, depth):
        if width > 70:
            raise RuntimeError("too wide for the machine")
        return cad_part(compound(K, *[box(K, width, depth, 4, (0, i * (depth + gap), 0)) for i in range(int(rows))]) if gap else box(K, width, depth * rows, 4), "slats")
    d = TemplateDesign(draw, [CadParameter("width", 5.0, "cm", 2.0, 8.0), CadParameter("gap", 0.0, "mm", 0.0, 3.0), CadParameter("rows", 3, "", 1, 9, whole=True)], {"depth": lambda v: v["width"] / 5})
    assert isinstance(d, CadDesign)
    m = d.make({"width": 6.0})
    assert m.ok and m.driven == {"depth": 12.0} and abs(m.part().volume - 60 * 36 * 4) < 1e-9 and d.make({"width": 6.0}).digest == m.digest != d.make().digest
    assert d.make({"width": 7.5}).why == ("RuntimeError: too wide for the machine",)
    assert "fell into 3 pieces" in d.make({"gap": 1.0}).why[0]
    with pytest.raises(ValueError, match="whole number"):
        d.make({"rows": 2.5})
    with pytest.raises(ValueError, match="no shape"):
        d.make({"width": 7.5}).part()
    with pytest.raises(ValueError, match="twice"):
        TemplateDesign(draw, [CadParameter("a", 1.0), CadParameter("a", 1.0)])
    with pytest.raises(ValueError, match="unit"):
        CadParameter("a", 1.0, "furlong")


@freecad_test
def test_fs1_the_look_sees_what_freecad_sees(docs, opened):
    from toporlogy.cad.fcstd import look_into, stored_shapes
    for name, d in opened.items():
        look = look_into(docs / f"{name}.FCStd")
        assert look.safe and sorted((o.name, o.label, o.kind) for o in look.objects) == sorted((o["name"], o["label"], o["type"]) for o in d.objects)
        for o in d.objects:
            assert dict(look.object(o["name"]).expressions) == {k: v for k, v in o["expressions"].items()} or {k.lstrip("."): v for k, v in look.object(o["name"]).expressions.items()} == o["expressions"]
        values = {p.target: p.value for p in d.parameters}
        for k, v in look.dimensions.items():
            assert abs(values[k] - v) < 1e-9, (name, k)
        kept = {o.name: p for o, p in stored_shapes(docs / f"{name}.FCStd")}
        solids = {o["name"] for o in d.objects if o["solids"] and not o["type"].startswith(("App::", "Assembly::"))}
        assert solids <= set(kept)
        if name in START:
            tip = {"bracket": "Body", "block": "Cut", "tray": "Tray"}.get(name, "Body")
            assert abs(kept[tip].volume / START[name] - 1) < 1e-9
    s, x = look_into(docs / "scripted.FCStd"), look_into(docs / "linked.FCStd")
    assert not s.safe and s.runs_code == ("Grower (Grower) is handled by _freecad_docs.Grower",) and x.other_files == ("source.FCStd",)


def test_fs2_archives_that_are_refused(tmp_path):
    from toporlogy.cad.fcstd import FcStdError, look_into

    def pack(name, members):
        with zipfile.ZipFile(tmp_path / name, "w", zipfile.ZIP_DEFLATED) as z:
            for n, data in members.items():
                z.writestr(n, data)
        return tmp_path / name
    empty = "<Document SchemaVersion='4' ProgramVersion='1.1'><Objects Count='0'/><ObjectData Count='0'/></Document>"
    assert look_into(pack("good.FCStd", {"Document.xml": empty, "macro.FCMacro": "import os"})).included == ("macro.FCMacro",)
    cases = {"bomb": ({"Document.xml": empty, "a.brp": b"\0" * 30_000_000}, "unpacks to 30 MB"), "outside": ({"Document.xml": empty, "../../evil.py": "x"}, "points outside"),
             "root": ({"Document.xml": empty, "/etc/x": "x"}, "points outside"), "drive": ({"Document.xml": empty, "C:\\x.py": "x"}, "points outside"),
             "entity": ({"Document.xml": "<!DOCTYPE x [<!ENTITY a 'b'>]>" + empty}, "declares entities"), "none": ({"x": "y"}, "no Document.xml"), "torn": ({"Document.xml": empty[:40]}, "cannot be read")}
    for name, (members, says) in cases.items():
        with pytest.raises(FcStdError, match=says):
            look_into(pack(name + ".FCStd", members))
    (tmp_path / "text.FCStd").write_text("hello")
    with pytest.raises(FcStdError, match="no ZIP"):
        look_into(tmp_path / "text.FCStd")


def test_without_freecad_one_sentence(monkeypatch, tmp_path):
    from toporlogy.cad.freecad import NoFreeCad, find_freecad
    monkeypatch.delenv("TOPORLOGY_FREECADCMD", raising=False)
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr("toporlogy.cad.freecad.PLACES", ())
    with pytest.raises(NoFreeCad, match="there is no FreeCAD; install version 1.1 or later"):
        find_freecad()
    assert sys.version_info >= (3, 11)


# ------------------------------------------------------------------------------------------------ features of what FreeCAD drew (GP_G4)
@freecad_test
def test_fe10_the_recipe_of_freecad_is_found_in_the_shape(opened):
    """FreeCAD knows what it drew; the features are read from the bare faces."""
    from toporlogy.cad.features import find_features
    from toporlogy.cad.patterns import patterns
    want = {"bracket": [("through hole", {"diameter": 6, "depth": 8})] * 2, "block": [("through hole", {"diameter": 8, "depth": 10})], "shaft": [("shaft", {"diameter": 12, "length": 40})],
            "ribs": [("rib", {"thickness": 2, "height": 7, "length": 30, "bases": 1})] * 5, "rounded": [("round", {"radius": 4, "length": 10}), ("chamfer", {"width": 3 * math.sqrt(2), "leg": 3, "other_leg": 3, "length": 10})],
            "tray": [("pocket", {"width": 36, "length": 46, "depth": 18, "area": 36 * 46})] + [("flange", {"thickness": 2, "height": 18, "corner_angle": pi / 2})] * 4, "variables": [], "angle": []}
    for name, features in want.items():
        found = find_features(opened[name].shape.one())
        rest = [f for f in found.items if f.kind != "groove"]                                  # the spaces between ribs
        for kind, m in features:
            k = next((i for i, f in enumerate(rest) if f.kind == kind and all(abs(f.measures[q] - v) < 1e-9 for q, v in m.items())), None)
            assert k is not None, (name, kind, m, found.text())
            rest.pop(k)
        assert not rest, (name, [str(f) for f in rest])
    row = patterns(find_features(opened["ribs"].shape.one()))
    assert [(p.kind, len(p.members), round(p.pitches[0], 9)) for p in row if p.of == "rib"] == [("row", 5, 20.0)]


@freecad_test
def test_fe10_the_features_follow_the_spreadsheet(docs):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.freecad import FreeCadDesign
    d = FreeCadDesign(docs / "bracket.FCStd", {"w": "Sizes.width", "t": "Sizes.thick", "h": "Sizes.hole"})
    rng = np.random.default_rng(20261231)
    for _ in range(6):
        v = {"w": float(rng.uniform(50, 90)), "t": float(rng.uniform(4, 14)), "h": float(rng.uniform(3, 9))}
        f = find_features(d.make(v).part())
        assert f.count == {"through hole": 2} and all(abs(x.measures["diameter"] - v["h"]) < 1e-9 and abs(x.measures["depth"] - v["t"]) < 1e-9 for x in f)
        assert abs(math.dist(f.items[0].place, f.items[1].place) - (v["w"] - 20)) < 1e-9
