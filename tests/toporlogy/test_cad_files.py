"""CAD files: reading, writing, a second reading without the kernel, triangle files, faults, other programs
(prereg docs/foundations/prereg/GP_G2_files.md)."""
from __future__ import annotations

import importlib.util
import json
import math
import struct
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pytest
from _cad_samples import box, cad_test, compound, cut, known_parts, planted_faults, rod

REPO = Path(__file__).resolve().parents[2]
pi = math.pi
KEYS = ("vertices", "edges", "faces", "wires", "shells", "solids")


@pytest.fixture(scope="module")
def K():
    from toporlogy.cad.kernel import occ
    return occ()


@pytest.fixture(scope="module")
def parts(K):
    from toporlogy.cad.model import cad_part
    return {k.name: (k, cad_part(k.shape, k.name)) for k in known_parts(K)}


NAMES = ("box", "plate with a hole", "ball", "ring", "frustum", "cone with a tip", "hollow ball", "tube", "two crossed rods",
         "rounded box", "elliptic prism", "ball of splines", "plate with five holes", "two boxes")
FREE = ("elliptic prism", "ball of splines")


def turn(axis, degrees, t=(0.0, 0.0, 0.0)):
    from toporlogy.cad.model import placement
    a, w = np.asarray(axis, float) / np.linalg.norm(axis), math.radians(degrees)
    X = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return placement(np.eye(3) + math.sin(w) * X + (1 - math.cos(w)) * X @ X, t)


@pytest.fixture(scope="module")
def machine(K):
    """machine: two joints (the second turned) of two plates and a pin, and one loose pin; colours, materials, names of faces."""
    from dataclasses import replace

    from toporlogy.cad.assembly import CadAssembly, CadNode
    from toporlogy.cad.model import cad_part
    plate = cad_part(cut(K, box(K, 40, 30, 10), rod(K, 5, 20, (20, 15, -5))), "plate")
    bore = next(f.id for f in plate.faces if f.kind == "cylinder")
    top = next(f.id for f in plate.faces if f.kind == "plane" and abs(f.centre[2] - 10) < 1e-9)
    plate = plate.named({bore: "bore", top: "seat Ø10 übung"})
    plate = replace(plate, colour=(0.25, 0.5, 0.75), material="EN AW-6082", density=2700.0,
                    faces=tuple(replace(f, colour=(1.0, 0.0, 0.0)) if f.id == top else f for f in plate.faces))
    pin = replace(cad_part(rod(K, 5, 20), "pin"), material="42CrMo4", density=7850.0)
    joint = (CadNode("lower", np.eye(4), "plate"), CadNode("upper", turn((0, 0, 1), 0, (0, 0, 10)), "plate"),
             CadNode("pin:1", turn((0, 0, 1), 0, (20, 15, 0)), "pin", colour=(0.0, 1.0, 0.0)))
    root = CadNode("machine", children=(CadNode("joint:1", np.eye(4), children=joint),
                                        CadNode("joint:2", turn((1, 2, 3), 35.0, (100, -20, 7)), children=joint),
                                        CadNode("spare", turn((0, 1, 0), 90.0, (0, 0, 80)), "pin")))
    return CadAssembly({"plate": plate, "pin": pin}, root)


# ------------------------------------------------------------------------------------------------ reading
@cad_test
@pytest.mark.parametrize("unit, name, size", [("mm", "millimetre", 1.0), ("inch", "inch", 25.4), ("cm", "centimetre", 10.0), ("m", "metre", 1000.0)])
@pytest.mark.parametrize("schema, said", [("AP203", "CONFIG_CONTROL_DESIGN"), ("AP214", "AUTOMOTIVE_DESIGN"), ("AP242", "AP242")])
def test_fr1_units_and_schemas(parts, tmp_path, unit, name, size, schema, said):
    from toporlogy.cad.files import read_cad, write_cad
    k, p = parts["plate with a hole"]
    a = read_cad(write_cad(p, tmp_path / "plate.step", unit, schema))
    q = a.one()
    assert abs(q.volume / k.volume - 1.0) < 1e-9 and np.abs(np.array(q.box) - ((0, 0, 0), (40, 30, 10))).max() < 1e-9
    assert (a.source.unit, a.source.kind) == (name, "STEP") and abs(a.source.unit_mm / size - 1.0) < 1e-15 and said in a.source.schema
    assert q.name == "plate with a hole" and not a.source.left_out and "Open CASCADE" in a.source.program


def same_machine(a, b, tol):
    assert list(a.parts) == list(b.parts) and list(a.tree()) == list(b.tree()) and a.used == b.used and a.levels == b.levels == 3
    for i, j in zip(a.instances, b.instances, strict=True):
        assert (i.path, i.part) == (j.path, j.part) and np.abs(i.place - j.place).max() < tol
        assert (i.colour is None) == (j.colour is None) and (i.colour is None or np.abs(np.subtract(i.colour, j.colour)).max() < 1e-6)
    for k in a.parts:
        p, q = a.parts[k], b.parts[k]
        assert p.material == q.material and p.density == pytest.approx(q.density, rel=1e-12)
        assert (p.colour is None) == (q.colour is None) and (p.colour is None or np.abs(np.subtract(p.colour, q.colour)).max() < 1e-6)
        assert sorted((f.name, f.kind, round(f.area, 6)) for f in p.faces if f.name) == sorted((f.name, f.kind, round(f.area, 6)) for f in q.faces if f.name)
        red = [[f.kind for f in x.faces if f.colour is not None and np.abs(np.subtract(f.colour, (1, 0, 0))).max() < 1e-6] for x in (p, q)]
        assert red[0] == red[1]


@cad_test
def test_fr2_and_fw2_an_assembly_with_everything_that_is_kept(machine, tmp_path):
    from toporlogy.cad.files import read_cad, write_cad
    a = read_cad(write_cad(machine, tmp_path / "machine.step"))
    same_machine(a, machine, 1e-9)
    assert a.used == {"plate": 4, "pin": 3} and [i.path for i in a.instances][:3] == ["machine/joint:1/lower", "machine/joint:1/upper", "machine/joint:1/pin:1"]
    assert a.parts["plate"].face("bore").kind == "cylinder" and a.parts["plate"].face("seat Ø10 übung").colour == pytest.approx((1, 0, 0))
    m, n = machine.mass({"plate": 2.7e-6, "pin": 7.85e-6}), a.mass({k: p.density * 1e-9 for k, p in a.parts.items()})
    want = 4 * (12000 - 250 * pi) * 2.7e-6 + 3 * 500 * pi * 7.85e-6
    assert abs(m.mass / want - 1) < 1e-12 and abs(n.mass / want - 1) < 1e-9 and np.abs(m.centre - n.centre).max() < 1e-9
    again = read_cad(write_cad(a, tmp_path / "again.step", "inch", "AP214"))
    same_machine(again, machine, 1e-9)


@cad_test
def test_fr2b_places_to_the_digits_that_the_file_has(machine, tmp_path):
    """31 December 2026, in place of 1e-12 mm for every place (3.9e-12 at 103 mm). The kernel writes numbers from 0.1 to 1000 with twelve decimals
    and has no more to give (a longer format loses its exponent), so a direction is off by up to 5e-13 in each part, and a place at the
    distance r by up to 3 r times that in each level of the tree. The tolerance of the shapes is 1e-7 mm."""
    import re
    from toporlogy.cad.files import read_cad, write_cad
    f = write_cad(machine, tmp_path / "machine.step")
    decimals = {len(x) for t in re.findall(r"DIRECTION\('',\((.*?)\)\)", f.read_text()) for x in re.findall(r"0\.(\d+)(?![\dE])", t)}
    a = read_cad(f)
    off = max(np.abs(i.place - j.place).max() for i, j in zip(a.instances, machine.instances, strict=True))
    r = max(np.abs(i.place[:3, 3]).max() for i in machine.instances)
    print("FR2b", off, "mm at", r, "decimals", sorted(decimals))
    assert max(decimals) == 12 and off <= 2 * 5e-13 * (3 * r + 1) and off < 1e-9 * r


@cad_test
def test_fr3_the_text_says_the_same_as_the_kernel(machine, parts, tmp_path):
    from toporlogy.cad.files import read_cad, write_cad
    from toporlogy.cad.step_text import StepText
    f = write_cad(machine, tmp_path / "machine.step")
    a, t = read_cad(f), StepText.read(f)
    assert sorted(t.products.values()) == ["joint:1", "joint:2", "machine", "pin", "plate"] or sorted(set(t.products.values())) >= ["machine", "pin", "plate"]
    uses = {(n, part): T for n, _, part, T in t.uses}

    def walk(node):
        for c in node.children:
            name = c.part or c.name
            hit = [T for (n, part), T in uses.items() if n == c.name and (part == name or c.part is None)]
            assert hit and min(np.abs(T - c.place).max() for T in hit) < 1e-9, c.name
            walk(c)
    walk(a.root)
    assert t.count("ADVANCED_FACE") == sum(len(p.faces) for p in a.parts.values()) == 10
    assert t.count("MANIFOLD_SOLID_BREP") == 2 and t.length_unit == ("millimetre", 1e-3)
    for _, p in parts.values():
        s = StepText.read(write_cad(p, tmp_path / "p.step"))
        assert s.count("ADVANCED_FACE") == len(p.faces) and s.count("MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS") >= len(p.solids)


@cad_test
@pytest.mark.parametrize("name", [n for n in NAMES if n not in FREE])
def test_fr4_and_rt3_measures_from_the_text_alone(parts, tmp_path, name):
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.step_measures import text_measures
    from toporlogy.cad.step_text import StepText
    k, p = parts[name]
    m = text_measures(StepText.read(write_cad(p, tmp_path / "p.step")))
    assert len(m) == 1
    m = next(iter(m.values()))
    assert not m.missing and m.faces == len(p.faces) and m.solids == k.solids
    assert abs(m.volume / k.volume - 1) < 1e-10 and abs(m.area / k.area - 1) < 1e-10
    if k.body is not None:
        assert np.abs(m.centre - k.body.centre).max() < 1e-9 and np.abs(m.second - k.body.second).max() < 1e-10 * np.trace(k.body.second)


@cad_test
@pytest.mark.parametrize("name", FREE)
def test_fr4_what_the_text_cannot_measure_is_said(parts, tmp_path, name):
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.step_measures import text_measures
    from toporlogy.cad.step_text import StepText
    m = next(iter(text_measures(StepText.read(write_cad(parts[name][1], tmp_path / "p.step"))).values()))
    assert m.missing and math.isnan(m.volume)


def edited(path: Path, more: str = "", swap: tuple[str, str] | None = None) -> Path:
    s = path.read_text(encoding="latin-1")
    if swap:
        assert swap[0] in s
        s = s.replace(*swap, 1)
    i = s.rindex("ENDSEC;")
    path.write_text(s[:i] + more + s[i:], encoding="latin-1")
    return path


@cad_test
def test_fr5_what_did_not_arrive_is_named(parts, tmp_path):
    from toporlogy.cad.files import read_cad, write_cad
    f = write_cad(parts["box"][1], tmp_path / "box.step")
    more = """#9001 = FLATNESS_TOLERANCE('flat','',#9002,$);
#9002 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#9100);
#9003 = DRAUGHTING_CALLOUT('note',(#9001));
#9004 = REVOLUTE_PAIR('hinge','',$,$,$,$);
#9005 = SOMETHING_NEW('x',(1,2.5,.T.,*,$),'it''s');
#9006 = SOMETHING_NEW('y',(),'');
#9100 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );
#9101 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9100)) REPRESENTATION_CONTEXT('','') );
"""
    a = read_cad(edited(f, more))
    got = {x.what: x for x in a.source.left_out}
    assert got["geometric tolerances"].number == 1 and got["geometric tolerances"].entities == ("FLATNESS_TOLERANCE",)
    assert got["notes and drawings"].number == 1 and got["motion and joints"].number == 1
    assert got["entities that this library does not know"].number == 2 and got["entities that this library does not know"].level == "warning"
    assert got["units of length in one file"].number == 2 and a.source.complete and abs(a.one().volume - 12000) < 1e-6
    # a face on a plane that does not exist: the kernel drops it
    g = write_cad(parts["box"][1], tmp_path / "broken.step")
    s = g.read_text(encoding="latin-1")
    i = s.index("ADVANCED_FACE(")
    j = s.index(";", i)
    parts_of = s[i:j].rsplit(",", 2)
    g.write_text(s[:i] + ",".join([parts_of[0], "#99999", parts_of[2]]) + s[j:], encoding="latin-1")
    try:
        b = read_cad(g)
    except ValueError as e:
        assert "is damaged: it names 1 entities" in str(e)                       # refused before the kernel sees it
    else:
        assert not b.source.complete and any("did not arrive" in x.what and x.level == "error" for x in b.source.left_out)


@cad_test
def test_fr6_the_volume_that_a_file_declares(parts, tmp_path):
    from toporlogy.cad.files import read_cad, write_cad
    f = write_cad(parts["box"][1], tmp_path / "box.step")
    t = f.read_text(encoding="latin-1")
    import re
    shape = re.search(r"#(\d+) = PRODUCT_DEFINITION_SHAPE\('','',#\d+\)", t).group(1)
    context = re.search(r"#(\d+) = \( GEOMETRIC_REPRESENTATION_CONTEXT\(3\)\s*GLOBAL_UNC", t).group(1)
    more = f"""#9001 = PROPERTY_DEFINITION('geometric validation property','volume of box',#{shape});
#9002 = PROPERTY_DEFINITION_REPRESENTATION(#9001,#9003);
#9003 = REPRESENTATION('volume',(#9004,#9005),#{context});
#9004 = MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(12000.),#9006);
#9005 = CARTESIAN_POINT('centre point',(20.,15.,5.));
#9006 = DERIVED_UNIT((#9007));
#9007 = DERIVED_UNIT_ELEMENT(#9008,3.);
#9008 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
"""
    d = read_cad(edited(f, more)).source.declared
    assert d == {"box": {"volume": pytest.approx(12000.0), "centre": pytest.approx((20.0, 15.0, 5.0))}}


@cad_test
def test_fr7_files_that_cannot_be_read(parts, tmp_path):
    from toporlogy.cad.files import CadFileError, read_cad, write_cad
    from toporlogy.cad.step_text import StepError, StepText
    whole = write_cad(parts["box"][1], tmp_path / "box.step").read_bytes()
    cases = {"empty.step": b"", "word.step": b"hello", "half.step": whole[:len(whole) // 2], "empty.igs": b"", "empty.brep": b"", "part.sldprt": b"x"}
    for name, data in cases.items():
        (tmp_path / name).write_bytes(data)
        with pytest.raises((CadFileError, StepError)) as e:
            read_cad(tmp_path / name)
        assert name in str(e.value) or "shape" in str(e.value), name
    with pytest.raises(CadFileError, match="no file"):
        read_cad(tmp_path / "nothing.step")
    with pytest.raises(CadFileError, match="own unit"):
        read_cad(tmp_path / "box.step", unit="inch")
    (tmp_path / "s.step").write_bytes(whole.replace(b"'box'", b"'box", 1)[:4000])
    with pytest.raises(StepError, match="no end|no data"):
        StepText.read(tmp_path / "s.step")
    with pytest.raises(CadFileError, match="schema"):
        write_cad(parts["box"][1], tmp_path / "x.step", schema="AP999")


# ------------------------------------------------------------------------------------------------ writing
@cad_test
@pytest.mark.parametrize("name", NAMES)
@pytest.mark.parametrize("suffix", [".step", ".brep", ".igs"])
def test_fw1_what_is_written_comes_back(parts, tmp_path, name, suffix):
    from toporlogy.cad.files import read_cad, write_cad
    k, p = parts[name]
    q = read_cad(write_cad(p, tmp_path / f"p{suffix}")).one()
    tol = 1e-6 if suffix == ".igs" else 1e-9
    assert abs(q.volume / k.volume - 1) < tol and abs(q.area / k.area - 1) < tol
    assert np.abs(q.mass().centre - p.mass().centre).max() < tol * 100
    if suffix == ".igs":
        assert (len(q.solids), len(q.faces)) == (len(p.solids), len(p.faces))
    else:
        assert {n: q.counts[n] for n in KEYS} == {n: p.counts[n] for n in KEYS} and sorted(f.kind for f in q.faces) == sorted(f.kind for f in p.faces)


@cad_test
def test_fw1_a_brep_file_in_another_unit(parts, tmp_path):
    from toporlogy.cad.files import CadFileError, read_cad, write_cad
    f = write_cad(parts["box"][1], tmp_path / "b.brep")
    a = read_cad(f, unit="cm")
    assert abs(a.one().volume - 12e6) < 1e-3 and "not stated" in a.source.unit
    with pytest.raises(CadFileError, match="written in mm"):
        write_cad(parts["box"][1], tmp_path / "c.brep", unit="inch")


@cad_test
def test_fr8_numbers_that_the_reader_of_the_kernel_does_not_bear(K, parts, tmp_path):
    """Found in a document of the FreeCAD library: a line without end, its ends written with a hundred digits, on which
    the kernel (8.0.1) reads for ever. Numbers of thirty characters are enough for that."""
    import re

    from toporlogy.cad.files import read_cad, write_cad
    from toporlogy.cad.kernel import brep_shape
    f = write_cad(parts["frustum"][1], tmp_path / "f.brep")
    long = re.sub(rb"-?\d+\.\d+(e[-+]\d+)?", lambda m: b"%.32f" % float(m.group()), f.read_bytes())
    (tmp_path / "long.brep").write_bytes(long)
    assert max(len(w) for w in long.split()) > 33 and abs(read_cad(tmp_path / "long.brep").one().volume / parts["frustum"][1].volume - 1) < 1e-14
    line = K.BRepBuilderAPI_MakeEdge(K.gp_Lin(K.gp_Pnt(0, 0, 0), K.gp_Dir(0, 0, 1)), -2e100, 2e100).Edge()
    K.BRepTools.Write_s(line, str(tmp_path / "line.brep"))
    text = re.sub(rb"-?[0-9.]+e\+100", lambda m: b"%.15f" % float(m.group()), (tmp_path / "line.brep").read_bytes())
    assert max(len(w) for w in text.split()) > 100
    back = brep_shape(text)
    assert back is not None and tuple(K.BRep_Tool.Range_s(K.as_edge(back))) == (-2e100, 2e100)
    K.BinTools.Write_s(parts["frustum"][1].shape, str(tmp_path / "f.bin"))
    kept = brep_shape((tmp_path / "f.bin").read_bytes(), binary=True)
    assert kept is not None and brep_shape((tmp_path / "f.bin").read_bytes()[:90], binary=True) is None


@cad_test
def test_fr9_damaged_files_do_not_take_the_program_with_them(parts, tmp_path):
    from toporlogy.cad.assembly import CadAssembly
    from toporlogy.cad.files import CadFileError, read_cad, write_cad
    from toporlogy.cad.kernel import brep_shape
    b = write_cad(parts["frustum"][1], tmp_path / "f.brep").read_bytes()
    assert all(brep_shape(b[:n]) is None for n in range(0, len(b) - 20, 97))                # no cut makes it read for ever
    s = write_cad(parts["frustum"][1], tmp_path / "f.step").read_bytes()
    lines = s.split(b"\n")
    k = next(i for i, x in enumerate(lines) if b"= CARTESIAN_POINT(" in x and x.endswith(b";"))
    (tmp_path / "gone.step").write_bytes(b"\n".join(lines[:k] + lines[k + 1:]))
    with pytest.raises(CadFileError, match="gone.step is damaged: it names 1 entities"):
        read_cad(tmp_path / "gone.step")
    at = b.split(b"\n")                                                       # a knot of a curve is missing: reads for ever
    first = next(i for i, x in enumerate(at) if x.startswith(b"Curve2ds"))
    cases = {"knot.brep": b"\n".join(at[:first + 1] + at[first + 2:]), "whole.brep": b, "whole.step": s}
    x = s.index(b"= LINE(")
    cases["noise.step"] = s[:x + 12] + b",#6[ukcVa1e4db#" + s[x + 12:]
    for name, data in cases.items():
        (tmp_path / name).write_bytes(data)
        try:
            out = read_cad(tmp_path / name, limit=20)
        except CadFileError as e:
            assert not name.startswith("whole") and name in str(e)
        else:
            assert isinstance(out, CadAssembly)


# ------------------------------------------------------------------------------------------------ triangles
def cube():
    P = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float) * (2.0, 3.0, 4.0) + 1 / 3
    F = np.array([[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5], [0, 4, 5], [0, 5, 1], [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]])
    return P, F


def volume(t) -> float:
    X = t.points[t.cells]
    return float(np.einsum("ti,ti->", X[:, 0], np.cross(X[:, 1], X[:, 2]))) / 6.0


def test_ft1_triangles_come_back(tmp_path):
    from toporlogy.cad.triangle_files import read_triangles, write_triangles
    from toporlogy.post.export import write_obj, write_ply
    P, F = cube()
    for name, tol in (("a.stl", 1e-6), ("a.ply", 0.0), ("a.obj", 1e-8), ("a.3mf", 0.0)):
        f = tmp_path / name
        (write_ply if name.endswith("ply") else write_obj if name.endswith("obj") else write_triangles)(f, P, F)
        t = read_triangles(f)
        assert np.abs(t.points[t.cells] - P[F]).max() <= tol, name
        assert t.unit == ("mm" if name.endswith("3mf") else None) and abs(volume(t) - 24.0) < 1e-5
    head = "ply\nformat {}\ncomment by hand\nelement vertex 8\nproperty float x\nproperty float y\nproperty float z\nproperty uchar red\nelement face 6\nproperty list uchar int vertex_indices\nend_header\n"
    quads = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
    text = head.format("ascii 1.0") + "".join(f"{x!r} {y!r} {z!r} 7\n" for x, y, z in P.tolist()) + "".join("4 " + " ".join(map(str, q)) + "\n" for q in quads)
    (tmp_path / "t.ply").write_text(text)
    big = head.format("binary_big_endian 1.0").encode() + b"".join(struct.pack(">fffB", *p, 7) for p in P.tolist()) + b"".join(struct.pack(">B4i", 4, *q) for q in quads)
    (tmp_path / "b.ply").write_bytes(big)
    for name in ("t.ply", "b.ply"):
        t = read_triangles(tmp_path / name)
        assert len(t.cells) == 12 and abs(volume(t) - 24.0) < 1e-5


CORE = 'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02"'


def threemf(path, model, name="3D/3dmodel.model"):
    rels = f'<Relationships><Relationship Target="/{name}" Id="r" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>'
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("_rels/.rels", rels)
        z.writestr(name, model)
    return path


def body(i, name="cube"):
    P, F = cube()
    return f'<object id="{i}" name="{name}"><mesh><vertices>' + "".join(f'<vertex x="{x!r}" y="{y!r}" z="{z!r}"/>' for x, y, z in P.tolist()) + "</vertices><triangles>" + \
        "".join(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>' for a, b, c in F.tolist()) + "</triangles></mesh></object>"


def test_ft2_places_units_groups(tmp_path):
    from toporlogy.cad.triangle_files import read_triangles
    m = f'<model unit="inch" {CORE}><resources>{body(1)}<object id="2"><components><component objectid="1"/><component objectid="1" transform="0 1 0 -1 0 0 0 0 1 10 0 0"/>' \
        '<component objectid="1" transform="-1 0 0 0 1 0 0 0 1 0 20 0"/></components></object></resources><build><item objectid="2" transform="1 0 0 0 1 0 0 0 1 0 0 5"/><item objectid="1"/></build></model>'
    t = read_triangles(threemf(tmp_path / "a.3mf", m))
    assert t.names == ("cube",) * 4 and abs(volume(t) / (4 * 24 * 25.4 ** 3) - 1) < 1e-12
    second = t.points[np.unique(t.cells[t.group == 1])]
    assert np.allclose(second.min(0) / 25.4, (10 - 3 - 1 / 3, 1 / 3, 5 + 1 / 3)) and np.allclose(second.max(0) / 25.4, (10 - 1 / 3, 2 + 1 / 3, 9 + 1 / 3))
    obj = "o left\nv 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0.5 0.5 1\nf 4/1 3/2 2/3 1/4\ng right side\nf -5//1 -4//1 -1//1\nf 2 3 5\nf 3 4 5\nf 4 1 5\n"
    (tmp_path / "p.obj").write_text(obj)
    t = read_triangles(tmp_path / "p.obj")
    assert t.names == ("left", "right side") and (t.group == 0).sum() == 2 and abs(volume(t) - 1 / 3) < 1e-14


def test_ft3_triangle_files_that_are_refused(tmp_path, monkeypatch):
    from toporlogy.cad import triangle_files as T
    with pytest.raises(T.TriangleFileError, match="entities"):
        T.read_triangles(threemf(tmp_path / "a.3mf", f'<!DOCTYPE x [<!ENTITY a "aaaa">]><model {CORE}/>'))
    with pytest.raises(T.TriangleFileError, match="contains itself"):
        T.read_triangles(threemf(tmp_path / "b.3mf", f'<model {CORE}><resources><object id="1"><components><component objectid="1"/></components></object></resources><build><item objectid="1"/></build></model>'))
    with pytest.raises(T.TriangleFileError, match="not there"):
        T.read_triangles(threemf(tmp_path / "c.3mf", f'<model {CORE}><resources>{body(1)}</resources><build><item objectid="1"/></build></model>'.replace('v3="3"', 'v3="33"')))
    with pytest.raises(T.TriangleFileError, match="does not exist"):
        T.read_triangles(threemf(tmp_path / "d.3mf", f'<model {CORE}><resources/><build><item objectid="4"/></build></model>'))
    monkeypatch.setattr(T, "MOST", 1000)
    with pytest.raises(T.TriangleFileError, match="unpacks"):
        T.read_triangles(threemf(tmp_path / "e.3mf", f"<model {CORE}>" + " " * 5000 + "</model>"))
    (tmp_path / "x.ply").write_text("solid")
    with pytest.raises(T.TriangleFileError, match="not a PLY"):
        T.read_triangles(tmp_path / "x.ply")
    (tmp_path / "x.obj").write_text("v 0 0 0\nv 1 0 0\nf 1 2 9\n")
    with pytest.raises(T.TriangleFileError, match="not there"):
        T.read_triangles(tmp_path / "x.obj")
    with pytest.raises(T.TriangleFileError, match="stl, .ply"):
        T.read_triangles(tmp_path / "x.dxf")


# ------------------------------------------------------------------------------------------------ faults
FAULTS = ("no lid", "a lid that floats", "a face twice", "a short edge", "a narrow face", "a face turned round", "inside out",
          "a cavity that comes out", "an outline that crosses itself", "two solids in one place", "a fin on an edge",
          "a corner that may miss by half a millimetre", "a part in the wrong unit")


@cad_test
@pytest.mark.parametrize("name", FAULTS)
def test_fd1_planted_faults_are_found_where_they_are(K, name):
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.model import cad_part
    q = next(q for q in planted_faults(K) if q.name == name)
    found = examine(cad_part(q.shape, q.name))
    hit = [f for f in found if f.code == q.code]
    assert hit and hit[0].level == q.level and sound(found) == (q.level != "error" and not any(f.level == "error" for f in found))
    if q.size is not None:
        assert abs(hit[0].size / q.size - 1) < 0.01
    if q.place is not None:
        d = [a - b for a, b in zip(hit[0].place, q.place, strict=True) if b is not None]
        extent = {"crossing": 4.0, "short_edge": 2.5}.get(q.code, 0.0)        # radius of the rod; half the length of the short edge's face
        assert np.linalg.norm(d) <= 0.01 + extent


@cad_test
@pytest.mark.parametrize("name", NAMES)
def test_fd2_no_alarm_on_sound_parts(parts, name):
    from toporlogy.cad.findings import examine, sound
    _, p = parts[name]
    for q in (p, p.moved(turn((1, 2, 3), 77.0, (300, -20, 5)))):
        f = examine(q, deep=True)
        assert sound(f) and not f, [str(x) for x in f]


@cad_test
def test_fd2_what_was_not_compared_in_time_is_said(K, parts):
    """Added on 29 Dec 2026: on parts with thread-like splines the kernel compares two faces for seconds."""
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.model import cad_part
    f = examine(parts["plate with five holes"][1], patience=0.0)
    late = [x for x in f if x.code == "unchecked"]
    assert len(late) == 1 and late[0].level == "warning" and late[0].size > 0 and "within 0 s" in late[0].text and sound(f)
    pair = compound(K, box(K, 10, 10, 10), box(K, 10, 10, 10, (5, 0, 0)))
    codes = [x.code for x in examine(cad_part(pair, "pair"), patience=0.0)]
    assert codes.count("unchecked") == 2 and "overlap" not in codes


def test_fd3_faults_of_triangles():
    from toporlogy.cad.findings import examine_triangles
    P, F = cube()
    codes = lambda T, X=P: [f.code for f in examine_triangles(X, T)]                                        # noqa: E731
    assert codes(F) == [] and codes(F[1:]) == ["open"] and codes(F[:, ::-1]) == ["turned"]
    assert "double_face" in codes(np.vstack([F, F[:1]])) and "turned" in codes(np.vstack([F[:1, ::-1], F[1:]]))
    X = np.vstack([P, [[9.0, 9.0, 9.0]]])
    assert "branch" in codes(np.vstack([F, [[0, 1, 8]]]), X) and "sliver" in codes(np.vstack([F, [[0, 0, 1]]]))


# ------------------------------------------------------------------------------------------------ other programs
GMSH = """
import json, sys, gmsh
gmsh.initialize(["-nopopup"]); gmsh.option.setNumber("General.Terminal", 0); gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
out = {}
for f in sys.argv[1:]:
    gmsh.clear(); tags = gmsh.model.occ.importShapes(f, highestDimOnly=False); gmsh.model.occ.synchronize()
    V = [t for d, t in gmsh.model.getEntities(3)]; A = [t for d, t in gmsh.model.getEntities(2)]
    out[f] = {"solids": len(V), "volume": [gmsh.model.occ.getMass(3, t) for t in V], "centre": [gmsh.model.occ.getCenterOfMass(3, t) for t in V],
              "area": sorted(gmsh.model.occ.getMass(2, t) for t in A)}
print("@@" + json.dumps(out))
"""


def gmsh_reads(files) -> dict:
    r = subprocess.run([sys.executable, "-c", GMSH, *[str(f) for f in files]], capture_output=True, text=True, timeout=300)
    assert "@@" in r.stdout, r.stderr[-2000:]
    return json.loads(r.stdout.split("@@")[-1])


@cad_test
@pytest.mark.gmsh
@pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")
def test_rt1_gmsh_reads_our_files(parts, machine, tmp_path):
    from toporlogy.cad.files import write_cad
    parts = {n: v for n, v in parts.items() if n != "ball of splines"}
    files = {n: [write_cad(p, tmp_path / f"{i}{s}") for s in (".step", ".brep")] for i, (n, (_, p)) in enumerate(parts.items())}
    whole = write_cad(machine, tmp_path / "machine.step")
    got = gmsh_reads([*(f for v in files.values() for f in v), whole])
    for name, two in files.items():
        k, p = parts[name]
        tol = 1e-6 if name in FREE else 1e-9
        for f in two:
            g = got[str(f)]
            assert g["solids"] == k.solids and len(g["area"]) == len(p.faces)
            assert abs(sum(g["volume"]) / k.volume - 1) < tol, name
            if name not in FREE:
                assert np.allclose(g["area"], sorted(x.area for x in p.faces), rtol=tol)
                c = np.einsum("i,ix->x", g["volume"], g["centre"]) / sum(g["volume"])
                assert np.abs(c - p.mass().centre).max() < 1e-7
    g = got[str(whole)]
    assert g["solids"] == 7 and abs(sum(g["volume"]) / machine.mass().mass - 1) < 1e-9
    assert np.abs(np.einsum("i,ix->x", g["volume"], g["centre"]) / sum(g["volume"]) - machine.mass().centre).max() < 1e-7


@cad_test
@pytest.mark.gmsh
@pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")
def test_rt1b_gmsh_does_not_measure_a_ball_of_splines_well(parts, tmp_path):
    """31 December 2026, in place of a limit of 1e-6 against gmsh: its rule of integration is 4.4e-4 off on rational splines (as the plain rule of
    the kernel, GP_G1). The ball in the file is the right one: our own integration of what comes back agrees with the closed form."""
    from toporlogy.cad.files import read_cad, write_cad
    k, p = parts["ball of splines"]
    f = write_cad(p, tmp_path / "b.step")
    g, own = gmsh_reads([f])[str(f)], read_cad(f).one()
    print("RT1b gmsh", g["volume"][0] / k.volume - 1, "own", own.volume / k.volume - 1)
    assert g["solids"] == 1 and 1e-5 < abs(g["volume"][0] / k.volume - 1) < 2e-3
    assert abs(own.volume / k.volume - 1) < 1e-9
