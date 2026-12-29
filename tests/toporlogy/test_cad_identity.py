"""How faces meet, hidden analytic surfaces, and faces that are found again after a change
(prereg docs/foundations/prereg/GP_G3_identity.md, AD1 to ID6)."""
from __future__ import annotations

import math
from collections import Counter

import numpy as np
import pytest
from _cad_samples import box, cad_test, cut, edges_of, freecad_test, fuse, known_parts, rod
from _identity_parts import DRAWINGS, plane

pi, deg = math.pi, math.degrees


@pytest.fixture(scope="module")
def K():
    from toporlogy.cad.kernel import occ
    return occ()


# ------------------------------------------------------------------------------------------------ angles
@cad_test
def test_ad1_angles_of_the_material(K):
    from toporlogy.cad.adjacency import FaceGraph
    from toporlogy.cad.model import cad_part
    parts = {k.name: k.shape for k in known_parts(K)}
    slope = math.atan(2 / 7)
    want = {"box": {pi / 2}, "frustum": {pi / 2 + slope, pi / 2 - slope}, "cone with a tip": {pi / 2 - math.atan(3 / 7)}, "elliptic prism": {pi / 2}, "tube": {pi / 2}}
    block = box(K, 160, 160, 160, (-60, -60, -60))
    for name, angles in want.items():
        own = FaceGraph(cad_part(parts[name], name))
        got = [e.angle for e in own.edges.values()]
        assert got and all(min(abs(g - a) for a in angles) < 1e-9 for g in got) and all(e.kind == "convex" and e.high - e.low < 1e-9 for e in own.edges.values()), name
        shape = cut(K, block, parts[name])                                    # the part as a cavity: every angle is the rest of the full turn
        hollow = cad_part(shape, "hollow")
        cavity = {f for h in hollow.solids[0].shells[1:] for f, _ in hollow.shells[h].faces}
        inner = [e for e in FaceGraph(hollow).edges.values() if set(e.faces) <= cavity]
        assert len(inner) == len(got) and all(min(abs(e.angle - (2 * pi - a)) for a in angles) < 1e-9 and e.kind == "concave" for e in inner), name


@cad_test
def test_ad2_kinds_of_edges(K):
    from toporlogy.cad.adjacency import FaceGraph
    from toporlogy.cad.model import cad_part
    s = fuse(K, box(K, 60, 40, 8), box(K, 8, 40, 50))
    f = K.BRepFilletAPI_MakeFillet(s)
    for e in edges_of(K, s):
        c = K.BRepAdaptor_Curve(e)
        p = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()))
        if (abs(p.X() - 8) < 1e-9 and abs(p.Z() - 8) < 1e-9) or (abs(p.X() - 60) < 1e-9 and abs(p.Z() - 8) < 1e-9):
            f.Add(4.0, e)
    p = cad_part(cut(K, f.Shape(), rod(K, 5, 30, (40, 20, -5))), "bracket")
    g = FaceGraph(p)
    # 6 edges of an L on each side less the two that were rounded and the ends of the roundings: counted by hand
    kinds = Counter(e.kind for e in g.edges.values())
    assert kinds["smooth"] == 4 and kinds["concave"] == 0 and kinds["convex"] == len(g.edges) - 4 - kinds["mixed"] and kinds["mixed"] == 0
    rounds = [x for x in p.faces if x.kind == "cylinder" and abs(x.form.axis[1]) > 0.99]
    assert sorted((x.inside, len(g.beside(x.id, "smooth"))) for x in rounds) == [(False, 2), (True, 2)]
    bare = FaceGraph(cad_part(s, "L"))
    assert Counter(e.kind for e in bare.edges.values()) == {"convex": 17, "concave": 1}
    a, b = next(e.faces for e in bare.edges.values() if e.kind == "concave")
    assert [e.angle for e in bare.between(a, b)] == [pytest.approx(1.5 * pi, abs=1e-9)] and b in bare.beside(a, "concave")


def random_surface(kind: str, rng: np.random.Generator, n: int = 60):
    """Points and normals on a random piece of a random surface, and its numbers."""
    R = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    R = R * np.sign(np.linalg.det(R))
    o, r, m, w = rng.uniform(-50, 50, 3), rng.uniform(2, 30), rng.uniform(1, 10), rng.uniform(0.15, 1.2)
    start, part = rng.uniform(0, 2 * pi), rng.uniform(0.1, 1.0) * 2 * pi
    u, v = start + part * rng.random(n), rng.random(n)
    e = np.c_[np.cos(u), np.sin(u), np.zeros(n)]
    z = np.array([0.0, 0.0, 1.0])
    if kind == "plane":
        P, N, want = np.c_[rng.uniform(-r, r, (n, 2)), np.zeros(n)], np.tile(z, (n, 1)), {}
    elif kind == "cylinder":
        P, N, want = r * e + (2 * v[:, None] - 1) * r * z, e, {"radius": r}
    elif kind == "sphere":
        t = rng.uniform(-1.2, 1.2, n)
        N = np.cos(t)[:, None] * e + np.sin(t)[:, None] * z
        P, want = r * N, {"radius": r}
    elif kind == "cone":
        s = (1 + 2 * v)[:, None] * r
        P, N, want = s * (math.sin(w) * e + math.cos(w) * z), math.cos(w) * e - math.sin(w) * z, {"angle": w}
    else:
        r += m
        t = start + rng.uniform(0.3, 1.0) * 2 * pi * rng.random(n)
        N = np.cos(t)[:, None] * e + np.sin(t)[:, None] * z
        P, want = r * e + m * N, {"radius": r, "minor": m}
    return P @ R.T + o, N @ R.T * rng.choice([-1.0, 1.0]), o, R[:, 2], want


@pytest.mark.parametrize("kind", ["plane", "sphere", "cylinder", "cone", "torus"])
def test_ad3_hidden_surfaces_are_recognised(kind):
    from toporlogy.cad.fitting import recognised
    rng = np.random.default_rng(["plane", "sphere", "cylinder", "cone", "torus"].index(kind))
    for k in range(40):
        P, N, o, a, want = random_surface(kind, rng)
        size = float(np.ptp(P, axis=0).max())
        f = recognised(P, N, 1e-7 * size)
        assert f is not None and f.form.kind == kind, (k, f)
        for name, x in want.items():
            assert abs(getattr(f.form, name) / x - 1) < 1e-7, (k, name)
        if kind != "sphere":
            assert np.linalg.norm(np.cross(f.form.axis, a)) < 1e-7
        if kind in ("sphere", "cone", "torus"):
            assert np.abs(np.asarray(f.form.origin) - o).max() < 1e-7 * max(size, 50.0)
        if kind == "cylinder":
            assert np.linalg.norm(np.cross(np.asarray(f.form.origin) - o, a)) < 1e-7 * max(size, 50.0)


@cad_test
def test_ad3_faces_that_the_kernel_turned_into_splines(K):
    from toporlogy.cad.adjacency import true_form
    from toporlogy.cad.model import cad_part
    for k in known_parts(K):
        p = cad_part(k.shape, k.name)
        q = cad_part(K.BRepBuilderAPI_NurbsConvert(k.shape, True).Shape(), "splines")
        if k.name in ("elliptic prism", "ball of splines") or len(q.faces) != len(p.faces):
            continue
        assert all(f.kind == "bspline" for f in q.faces)
        for f, g in zip(p.faces, q.faces, strict=True):
            t = true_form(q, g.id)
            assert t.kind == f.kind, k.name
            for name in ("radius", "minor", "angle"):
                if getattr(f.form, name):
                    assert abs(getattr(t, name) / getattr(f.form, name) - 1) < 1e-7


@cad_test
def test_ad5_the_same_answer_as_the_recognition_of_the_kernel(K):
    """OpenCASCADE has a recognition of its own (since 7.7): the same cylinders, cones, balls and planes behind splines."""
    from OCP.gp import gp_Cone, gp_Cylinder, gp_Pln, gp_Sphere
    from OCP.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition
    from toporlogy.cad.adjacency import true_form
    from toporlogy.cad.model import cad_part
    rng, seen = np.random.default_rng(77), 0
    for _ in range(12):
        r, h, a, b = (float(v) for v in rng.uniform(2.0, 9.0, 4))
        shape = cut(K, box(K, 40, 40, 20, (-20, -20, 0)), rod(K, r, 30, (0, 0, -5)))
        shape = fuse(K, shape, K.BRepPrimAPI_MakeCone(K.gp_Ax2(K.gp_Pnt(-14, -14, 15), K.gp_Dir(0, 0, 1)), 3 + a / 9, 1 + b / 9, 5 + h).Shape())
        shape = fuse(K, shape, K.BRepPrimAPI_MakeSphere(K.gp_Pnt(14, 14, 20), 2 + a / 3).Shape())
        p = cad_part(K.BRepBuilderAPI_NurbsConvert(shape, True).Shape(), "p")
        for f in p.faces:
            mine = true_form(p, f.id)
            c = ShapeAnalysis_CanonicalRecognition(p.parts_of_shape["faces"][f.id])
            if mine.kind == "plane":
                q = gp_Pln()
                assert c.IsPlane(1e-7, q) and abs(abs(q.Axis().Direction().Dot(K.gp_Dir(*mine.axis))) - 1) < 1e-9
            elif mine.kind == "cylinder":
                q = gp_Cylinder()
                assert c.IsCylinder(1e-7, q) and abs(q.Radius() - mine.radius) < 1e-7
            elif mine.kind == "cone":
                q = gp_Cone()
                assert c.IsCone(1e-7, q) and abs(abs(q.SemiAngle()) - mine.angle) < 1e-7
            else:
                q = gp_Sphere()
                assert mine.kind == "sphere" and c.IsSphere(1e-7, q) and abs(q.Radius() - mine.radius) < 1e-7
            seen += 1
    assert seen > 100


def test_ad4_noise_stays_noise_and_a_saddle_is_no_cylinder():
    from toporlogy.cad.fitting import fitted, recognised
    rng = np.random.default_rng(11)
    for kind in ("plane", "sphere", "cylinder", "cone", "torus"):
        P, N, *_ = random_surface(kind, rng, 400)
        s = 1e-3 * float(np.ptp(P, axis=0).max())
        unit = N / np.linalg.norm(N, axis=1, keepdims=True)
        f = fitted(kind, P + s * rng.normal(size=(400, 1)) * unit, N)
        assert f.rms <= 1.1 * s, kind
    x, y = rng.uniform(-1, 1, (2, 200))
    P = np.c_[x, y, 0.3 * (x * x - y * y)]
    N = np.c_[-0.6 * x, 0.6 * y, np.ones(200)]
    assert recognised(P, N, 1e-4) is None
    with pytest.raises(ValueError, match="n >= 6"):
        fitted("plane", P[:3], N[:3])
    with pytest.raises(ValueError, match="kind"):
        fitted("egg", P, N)


# ------------------------------------------------------------------------------------------------ faces that are found again
def roles_of(drawing, part, v):
    out = {}
    for role, test in drawing.roles(v).items():
        hit = [f.id for f in part.faces if test(f)]
        if len(hit) != 1:
            return None                                        # these dimensions drew another kind of part: roles are not clear
        out[role] = hit[0]
    return out


@cad_test
@pytest.mark.parametrize("d", DRAWINGS, ids=lambda d: d.name)
def test_id1_no_wrong_face_in_random_changes(K, d, record_property):
    from toporlogy.cad.identity import remember
    from toporlogy.cad.model import cad_part
    rng = np.random.default_rng(1000 + len(d.name))
    asked = found = wrong = skipped = 0
    why: Counter[str] = Counter()
    for _ in range(100):
        v, w = d.random(rng), d.random(rng)
        a, b = cad_part(d.draw(K, v), "a"), cad_part(d.draw(K, w), "b")
        ra, rb = roles_of(d, a, v), roles_of(d, b, w)
        if ra is None or rb is None:
            skipped += 1
            continue
        for role, x in remember(a, ra).find(b).items():
            asked += 1
            why[x.state] += 1
            found += x.state == "found"
            wrong += x.state == "found" and x.face != rb[role]
    record_property("found", f"{found} of {asked}, skipped {skipped}, {dict(why)}")
    print(f"@@ {d.name}: {found} of {asked} found, {wrong} wrong, {skipped} skipped, {dict(why)}")
    assert wrong == 0 and asked > 200


@cad_test
def test_id2_divided_joined_and_gone(K):
    from toporlogy.cad.identity import FacesLost, remember
    from toporlogy.cad.model import cad_part
    block = cad_part(box(K, 60, 40, 10), "block")
    top = next(f.id for f in block.faces if plane(2, 10, 1)(f))
    slot = cad_part(cut(K, box(K, 60, 40, 10), box(K, 6, 60, 4, (30, -10, 6))), "slot")
    a = remember(block, {"load": top}).find(slot)["load"]
    assert a.state == "divided" and a.face is None and "2 faces now" in a.says
    left = next(f.id for f in slot.faces if plane(2, 10, 1, hi=(30, None, None))(f))
    b = remember(slot, {"load": left}).find(block)["load"]
    assert b.state != "found"
    step = cad_part(fuse(K, box(K, 60, 40, 10), box(K, 20, 40, 15)), "step")
    low = next(f.id for f in step.faces if plane(2, 10, 1)(f))
    high = next(f.id for f in step.faces if plane(2, 15, 1)(f))
    riser = next(f.id for f in step.faces if plane(0, 20, 1)(f))
    m = remember(step, {"low": low, "high": high, "riser": riser})
    flat = m.find(block)
    assert flat["riser"].state != "found" and sum(x.state == "found" for x in flat.values()) <= 1
    if flat["low"].state == "found" or flat["high"].state == "found":
        assert (flat["low"].face or flat["high"].face) == top
    holed = cad_part(cut(K, box(K, 60, 40, 10), rod(K, 4, 30, (15, 20, -5))), "holed")
    bore = next(f.id for f in holed.faces if f.kind == "cylinder")
    m = remember(holed, {"pin": bore})
    assert m.find(block)["pin"].state == "lost"
    with pytest.raises(FacesLost, match="pin: no face resembles") as e:
        m.bind(block)
    assert set(e.value.answers) == {"pin"}


@cad_test
def test_id3_a_new_hole_in_a_loaded_face(K):
    from toporlogy.cad.identity import remember
    from toporlogy.cad.model import cad_part
    block = cad_part(box(K, 60, 40, 10), "block")
    top = next(f.id for f in block.faces if plane(2, 10, 1)(f))
    holed = cad_part(cut(K, box(K, 60, 40, 10), rod(K, 4, 30, (15, 20, -5))), "holed")
    x = remember(block, {"load": top}).find(holed)["load"]
    assert x.state == "found" and plane(2, 10, 1)(holed.faces[x.face]) and x.confidence > 0.5
    assert remember(block, {"load": top}).bind(holed).face("load").kind == "plane"


@cad_test
def test_id4_a_hole_near_the_old_place_of_its_twin(K):
    from toporlogy.cad.identity import remember
    from toporlogy.cad.model import cad_part
    draw = lambda x, y: cad_part(cut(K, box(K, 100, 40, 10), rod(K, 4, 30, (x, 20, -5)), rod(K, 4, 30, (y, 20, -5))), "p")                    # noqa: E731
    at = lambda p, x: next(f.id for f in p.faces if f.kind == "cylinder" and abs(f.form.origin[0] - x) < 1e-6)                             # noqa: E731
    a = draw(20, 60)
    m = remember(a, {"one": at(a, 20), "two": at(a, 60)})
    b = draw(50, 90)                                                        # both moved: 'one' is now nearer to where 'two' was
    got = m.find(b)
    assert all(x.state != "found" or x.face == at(b, {"one": 50, "two": 90}[k]) for k, x in got.items())
    assert got["one"].state == "ambiguous"
    c = draw(24, 57)
    got = m.find(c)
    assert {k: (x.state, x.face) for k, x in got.items()} == {"one": ("found", at(c, 24)), "two": ("found", at(c, 57))}


@freecad_test
def test_id5_the_names_of_freecad(tmp_path):
    import os
    import subprocess
    from pathlib import Path

    from _cad_samples import _freecad
    from toporlogy.cad.freecad import FreeCadDesign, open_freecad
    from toporlogy.cad.identity import FaceMemory, find_again, remember
    here = Path(__file__).resolve().parent
    subprocess.run([_freecad(), str(here / "_freecad_docs.py")], env={**os.environ, "TOPORLOGY_DOCS": str(tmp_path), "FREECAD_USER_HOME": str(tmp_path), "QT_QPA_PLATFORM": "offscreen"}, capture_output=True, timeout=300)
    d = open_freecad(tmp_path / "bracket.FCStd")
    p, names = d.shape.one(), d.faces["Body"]
    assert len(names) == len(p.faces) == len(set(names)) == 8

    def roles(part, v):
        w, e, t = v["width"], v["depth"], v["thick"]
        x = 10.0
        from _identity_parts import hole
        tests = {"below": plane(2, 0, -1), "above": plane(2, t, 1), "left": plane(0, 0, -1), "right": plane(0, w, 1), "front": plane(1, 0, -1), "back": plane(1, e, 1), "one": hole(2, x, e / 2), "two": hole(2, w - x, e / 2)}
        return {k: next(f.id for f in part.faces if q(f)) for k, q in tests.items()}
    start = {"width": 60.0, "depth": 40.0, "thick": 8.0, "hole": 6.0}
    m = remember(p, roles(p, start), names)
    design = FreeCadDesign(tmp_path / "bracket.FCStd", {k: "Sizes." + k for k in start})
    rng = np.random.default_rng(1)
    from toporlogy.cad import freecad as F
    for _ in range(30):
        v = {"width": rng.uniform(40, 120), "depth": rng.uniform(20, 90), "thick": rng.uniform(2, 20), "hole": rng.uniform(2, 14)}
        doc = F._work(design.path, {q.target: (v[q.name], "mm") for q in design.parameters}, design.program, design.look, 60.0, False, None, None)
        part = doc.shape.one()
        got, want = m.find(part, doc.faces["Body"]), roles(part, v)
        assert {k: (x.state, x.face, x.how) for k, x in got.items()} == {k: ("found", want[k], "name") for k in want}, v
    # names against geometry
    swapped = list(names)
    a, b = m.roles["left"], m.roles["right"]
    swapped[a], swapped[b] = swapped[b], swapped[a]
    got = m.find(p, swapped)
    assert got["left"].state == got["right"].state == "disputed" and got["above"].state == "found"
    swapped[m.roles["one"]] = names[m.roles["above"]]
    swapped[m.roles["above"]] = "gone"
    got = find_again(m, p, swapped)
    assert got["above"].state == "disputed" and got["one"].state != "found" and got["below"].state == "found"
    assert isinstance(m, FaceMemory)


@cad_test
def test_id6_memory_in_a_file(K, tmp_path):
    from toporlogy.cad.identity import FaceMemory, remember
    from toporlogy.cad.model import cad_part
    d = DRAWINGS[1]
    v = {k: 0.5 * (a + b) for k, (a, b) in d.ranges.items()}
    a, b = cad_part(d.draw(K, v), "a"), cad_part(d.draw(K, {**v, "w": 100.0, "t": 8.0}), "b")
    m = remember(a, roles_of(d, a, v))
    n = FaceMemory.from_json(m.to_json(tmp_path / "m.json"))
    assert n.roles == dict(m.roles) and n.find(b) == m.find(b) and all(x.state == "found" for x in m.find(a).values())
    with pytest.raises(KeyError, match="lid"):
        remember(a, {"x": "lid"})
    with pytest.raises(ValueError, match="names for"):
        remember(a, {"x": 0}, names=["one"])
