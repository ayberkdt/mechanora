"""Repairs of CAD parts and features that are left out (record GP_G5_repairs)."""
from __future__ import annotations

import importlib.util
import math

import numpy as np
import pytest
from _cad_samples import box, cad_test, compound, cut, fuse, known_parts, planted_faults, prism, rod, shifted
from _planted_features import random_plate

pi = math.pi


@pytest.fixture(scope="module")
def K():
    from toporlogy.cad.kernel import occ
    return occ()


@pytest.fixture(scope="module")
def faults(K):
    from toporlogy.cad.model import cad_part
    return {f.name: cad_part(f.shape, f.name) for f in planted_faults(K)}


#: fault: the wish, the volume of the sound part, how far a surface moves (None: not limited for this wish)
REPAIRED = {
    "no lid": ({"lids": True}, 12000.0, None), "a lid that floats": ({"sew": 0.03}, None, 0.02), "a face twice": ({"doubles": True}, 12000.0, 0.0),
    "a narrow face": ({"slivers": 0.01}, 1000.0, 0.003 / math.sqrt(2)), "a short edge": ({"slivers": 0.01}, 1000.0, 0.003 / math.sqrt(2)), "a face turned round": ({"turn": True}, 12000.0, 0.0),
    "inside out": ({"turn": True}, 12000.0, 0.0), "two solids in one place": ({"join": True}, 12500.0, None), "a fin on an edge": ({"fins": True}, 12000.0, None)}
LEFT = {"a cavity that comes out": "crossing", "an outline that crosses itself": "crossing", "a corner that may miss by half a millimetre": "wide_tolerance", "a part in the wrong unit": "scale"}


@cad_test
@pytest.mark.parametrize("name", list(REPAIRED))
def test_he1_faults_that_can_be_repaired(faults, name):
    from toporlogy.cad.findings import sound
    from toporlogy.cad.healing import repair
    wish, volume, moved = REPAIRED[name]
    p = faults[name]
    before = p.fingerprint
    r = repair(p, most=0.05, **wish)
    assert p.fingerprint == before and sound(r.left) and len(r.part.solids) == 1 and len(r.steps) == 1 and r.steps[0].touched > 0
    c = r.steps[0].change
    if volume is not None:
        assert abs(r.part.volume / volume - 1) < 1e-9
    else:                                                                                  # the lid floats at 10.02 above walls of 10
        assert 12000.0 <= r.part.volume <= 12024.0
    if moved is not None:
        assert abs(c.farthest - moved) < 1e-6
    old = p.volume if p.solids else 0.0
    assert abs(c.volume - (r.part.volume - old)) < 1e-9 and abs(c.area - (r.part.area - p.area)) < 1e-9


@cad_test
@pytest.mark.parametrize("name", list(LEFT))
def test_he1_faults_that_nobody_can_repair_stay_named(faults, name):
    from toporlogy.cad.healing import repair
    r = repair(faults[name], most=0.05, sew=0.01, turn=True, doubles=True, loose=True, unify=True)
    assert LEFT[name] in {f.code for f in r.left} and abs(r.part.volume - faults[name].volume) < 1e-9


@cad_test
def test_he2_no_farther_than_allowed(faults):
    from toporlogy.cad.healing import NotRepaired, repair
    p = faults["a lid that floats"]
    before = p.fingerprint
    with pytest.raises(NotRepaired, match="0.02 mm .* 0.01 mm were allowed") as e:
        repair(p, most=0.01, sew=0.03)
    assert p.fingerprint == before and len(e.value.steps) == 1 and abs(e.value.steps[0].change.farthest - 0.02) < 1e-6
    r = repair(p, most=0.05, sew=0.01)                                                       # the gap is wider than the wish
    assert r.steps[0].touched == 0 and {f.code for f in r.left} >= {"open", "gap"}
    with pytest.raises(ValueError, match="unless it is asked for"):
        repair(p, most=0.05)
    with pytest.raises(ValueError, match="most"):
        repair(p, most=-1.0, turn=True)


@cad_test
def test_he3_sound_parts_stay_as_they_are(K):
    from toporlogy.cad.healing import repair
    from toporlogy.cad.model import cad_part
    for k in known_parts(K):
        p = cad_part(k.shape, k.name)
        r = repair(p, most=0.0, sew=1e-3, lids=True, turn=True, doubles=True, fins=True, loose=True, short_edges=1e-3, slivers=1e-3)
        assert all(s.touched == 0 and s.change.farthest == 0.0 and s.change.volume == 0.0 for s in r.steps), (k.name, str(r))
        assert r.part.fingerprint == p.fingerprint, k.name


@cad_test
def test_he4_a_ridge_that_is_too_short(K):
    """A roof over 10 × 10.003 mm: its ridge is 0.003 mm long and all its faces are large."""
    from toporlogy.cad.findings import sound
    from toporlogy.cad.healing import repair
    from toporlogy.cad.model import cad_part
    P = np.array([[0, 0, 0], [10.003, 0, 0], [10.003, 10, 0], [0, 10, 0], [5, 5, 4], [5.003, 5, 4]], float)
    s = K.BRepBuilderAPI_Sewing(1e-6)
    for w in ([0, 1, 5, 4], [1, 2, 5], [2, 3, 4, 5], [3, 0, 4], [3, 2, 1, 0]):
        poly = K.BRepBuilderAPI_MakePolygon()
        for i in w:
            poly.Add(K.gp_Pnt(*P[i].tolist()))
        poly.Close()
        s.Add(K.BRepBuilderAPI_MakeFace(poly.Wire(), True).Face())
    s.Perform()
    p = cad_part(K.ShapeFix_Solid().SolidFromShell(K.as_shell(s.SewedShape())), "roof")
    V = 4 / 3 * (10 * 10.003 + 10 * 0.003 / 2 * 0) + 0.0                                       # checked below against the part itself
    assert p.counts["edges"] == 9 and abs(p.volume / V - 1) < 1e-3
    r = repair(p, most=0.01, short_edges=0.01)
    assert r.steps[0].touched == 1 and r.part.counts["edges"] == 8 and r.part.counts["vertices"] == 5 and sound(r.left)
    assert r.steps[0].change.farthest <= 0.01 and abs(r.part.volume - p.volume) <= 0.01 * p.area


@cad_test
def test_he5_one_surface_one_face(K):
    from toporlogy.cad.healing import repair
    from toporlogy.cad.model import cad_part
    a = K.BRepAlgoAPI_Fuse(box(K, 20, 10, 5), box(K, 20, 10, 5, (20, 0, 0))).Shape()
    p = cad_part(a, "two in a row")
    r = repair(p, most=0.0, unify=True)
    assert len(p.faces) > 6 and r.part.counts["faces"] == 6 and r.part.counts["edges"] == 12 and r.steps[0].change.farthest < 1e-9
    assert abs(r.part.volume - 2000) < 1e-9 and "faces and" in r.steps[0].did


@cad_test
def test_he6_names_and_distances(K):
    from toporlogy.cad.healing import change_of, repair
    from toporlogy.cad.model import cad_part
    b = cad_part(box(K, 40, 30, 10), "b")
    c = change_of(b, cad_part(shifted(K, b.shape, 0, 0, 0.7), "b"))
    assert abs(c.farthest - 0.7) < 1e-9 and c.volume == 0.0 and c.places > 50
    lid = next(f.id for f in b.faces if abs(f.centre[2] - 10) < 1e-9)
    twice = cad_part(compound(K, b.shape, K.BRepBuilderAPI_Copy(b.parts_of_shape["faces"][lid], True, False).Shape()), "t")
    names = {f.id: f"side {k}" for k, f in enumerate(twice.faces)}
    r = repair(twice.named(names), most=0.0, doubles=True)
    lost = [n for n, s in r.names.items() if s != "found"]
    assert len(r.names) == 7 and len(lost) == 1 and sorted(f.name for f in r.part.faces) == sorted(n for n in names.values() if n not in lost)
    for f in r.part.faces:                                                                   # every name is where it was
        old = twice.faces[next(i for i, n in names.items() if n == f.name)]
        assert math.dist(old.centre, f.centre) < 1e-9


@pytest.mark.gmsh
@pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")
@cad_test
def test_he7_another_program_takes_the_repaired_parts(faults, K, tmp_path):
    """gmsh reads them with a kernel of its own: one body, the same volume, and tetrahedra that fill it."""
    from toporlogy.cad.features import find_features
    from toporlogy.cad.files import write_cad
    from toporlogy.cad.healing import repair
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import simplify
    from toporlogy.fem.mesh.cad import cad_mesh
    parts = {n: repair(faults[n], most=0.05, **REPAIRED[n][0]).part for n in REPAIRED if n != "a lid that floats"}
    found = find_features(cad_part(random_plate(K, np.random.default_rng(5200))[0], "plate"))
    parts["bare plate"] = simplify(found, range(len(found.items))).part
    for name, p in parts.items():
        size = float(np.linalg.norm(p.box[1] - p.box[0]))
        mesh, solid = cad_mesh(write_cad(p, tmp_path / "p.step"), size / 8, "T4")
        X = mesh.points[mesh.cells]
        assert len(solid.bodies) == 1 and abs(sum(solid.bodies.values()) / p.volume - 1) < 1e-9 and len(solid.faces) == len(p.faces), name
        flat = all(f.kind == "plane" for f in p.faces)
        assert abs(np.linalg.det(X[:, 1:] - X[:, :1]).sum() / 6 / p.volume - 1) < (1e-9 if flat else 1e-2), name


# ------------------------------------------------------------------------------------------------ leaving features out
@cad_test
@pytest.mark.parametrize("block", range(3))
def test_si1_what_is_left_is_the_bare_plate(K, block):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.findings import examine, sound
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import simplify
    n, bad = 0, []
    for seed in range(5000 + 20 * block, 5020 + 20 * block):
        info: dict[str, float] = {}
        shape, _ = random_plate(K, np.random.default_rng(seed), info)
        found = find_features(cad_part(shape, f"{seed}"))
        s = simplify(found, range(len(found.items)))
        n += len(found.items)
        if s.kept or abs(s.part.volume / info["bare"] - 1) > 1e-9 or not sound(examine(s.part)) or find_features(s.part).items:
            bad.append((seed, s.kept, s.part.volume / info["bare"] - 1))
    print(f"@@ {n} features left out of 20 plates, {len(bad)} plates wrong")
    assert not bad, bad[:3]


@cad_test
def test_si2_some_of_them(K):
    """A random half goes: the volume changes by the sum of the closed forms, and the other features are still there."""
    from toporlogy.cad.features import find_features
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import feature_volume, simplify
    counted = 0
    for seed in range(5100, 5120):
        rng = np.random.default_rng(seed)
        shape, _ = random_plate(K, rng)
        found = find_features(cad_part(shape, "p"))
        whole = [i for i, f in enumerate(found.items) if f.part_of is None and f.kind not in ("fillet", "round", "chamfer")]
        pick = [i for i in whole if rng.integers(2)]
        s = simplify(found, pick)
        assert not s.kept and set(s.removed) == set(pick)
        after = find_features(s.part)
        rest = sorted((f.kind, round(max(f.measures.values()), 6)) for i, f in enumerate(found.items) if i in set(whole) - set(pick))
        assert rest == sorted((f.kind, round(max(f.measures.values()), 6)) for f in after.items if f.part_of is None and f.kind not in ("fillet", "round", "chamfer")), seed
        plain = [i for i in pick if not any(f.part_of == i for f in found.items) and "fillet" not in " ".join(g.kind for j, g in enumerate(found.items) if set(g.faces) & {n for x in found.items[i].faces for n in found.part.neighbours(x)})]
        volumes = [feature_volume(found.items[i]) for i in pick]                                # None for a hole of three steps
        if set(plain) == set(pick) and pick and None not in volumes:
            want = sum(volumes)
            assert abs(s.part.volume - found.part.volume - want) < 1e-9 * found.part.volume, seed
            counted += 1
    assert counted >= 5


@cad_test
def test_si3_protected_faces_and_what_is_no_detail(K):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import pick_features, simplify
    plate = cut(K, box(K, 80, 40, 10), rod(K, 3, 30, (20, 20, -5)), rod(K, 6, 30, (55, 20, -5)))
    p = cad_part(fuse(K, plate, rod(K, 5, 25, (38, 20, 0))), "p")
    top = next(f.id for f in p.faces if abs(f.centre[2] - 10) < 1e-6)
    bore = next(f.id for f in p.faces if f.kind == "cylinder" and abs(f.form.radius - 6) < 1e-9)
    p = p.named({bore: "bearing", top: "top"})
    found = find_features(p)
    assert found.count == {"through hole": 2, "boss": 1}
    holes = pick_features(found, "through hole")
    s = simplify(found, holes, protect=["bearing"])
    assert len(s.removed) == 1 and list(s.kept.values()) == ["the protected face bearing would be changed"]
    assert s.names == {"bearing": "found", "top": "found"} and s.part.face("bearing").form.radius == 6.0
    assert abs(s.part.volume - p.volume - pi * 9 * 10) < 1e-9
    s = simplify(found, holes, protect=["top"])                                                # both open into it
    assert not s.removed and len(s.kept) == 2 and s.part is p
    assert pick_features(found, below=8.0) == tuple(i for i in holes if found.items[i].measures["diameter"] == 6.0)
    shaft = find_features(cad_part(rod(K, 5, 40), "s"))
    assert "not a detail" in simplify(shaft, [0]).kept[0]
    with pytest.raises(ValueError, match="no feature 7"):
        simplify(shaft, [7])


@cad_test
def test_si4_cavities_and_roundings(K):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import simplify
    block = cut(K, box(K, 40, 40, 40), K.BRepPrimAPI_MakeSphere(K.gp_Pnt(20, 20, 20), 8.0).Shape())
    f = find_features(cad_part(block, "b"))
    s = simplify(f, range(len(f.items)))
    assert not s.kept and abs(s.part.volume - 64000) < 1e-9 and abs(s.volumes[s.removed[0]] - 4 / 3 * pi * 512) < 1e-9 and len(s.part.faces) == 6
    angle = prism(K, [(0, 0), (30, 0), (30, 5), (5, 5), (5, 25), (0, 25)], 20.0)
    from _planted_features import _upright
    m = K.BRepFilletAPI_MakeFillet(angle)
    m.Add(3.0, _upright(K, angle, 5.0, 5.0)[0])
    f = find_features(cad_part(m.Shape(), "a"))
    s = simplify(f, [i for i, x in enumerate(f.items) if x.kind == "fillet"])
    assert len(s.removed) == 1 and abs(s.part.volume - 250 * 20) < 1e-9 and abs(s.change.volume + 20 * 9 * (1 - pi / 4)) < 1e-9
    assert abs(s.change.farthest - 3.0 * (math.sqrt(2) - 1)) < 1e-6                             # the corner, from the arc


@cad_test
def test_si5_holes_and_bosses_on_curved_faces() -> None:
    """Found while GP_G5b was prepared: the depth of a radial hole in a ring times its area is not its volume, and the
    part was refused for it."""
    from scipy.integrate import quad

    from toporlogy.cad.features import find_features
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import simplify
    K = occ()
    ring = cut(K, rod(K, 40.0, 20.0, (0, 0, 0), (0.0, 1.0, 0.0)), rod(K, 32.0, 30.0, (0, -5, 0), (0.0, 1.0, 0.0)), box(K, 100, 40, 50, (-50, -10, -50)))
    whole = np.pi * (40 ** 2 - 32 ** 2) / 2 * 20
    drilled = cad_part(cut(K, ring, rod(K, 3.0, 60.0, (0, 10, 0))), "ring")
    # the hole lies along a radius: at the distance y from its axis the wall is sqrt(R^2 - y^2) - sqrt(r^2 - y^2) thick
    gone = quad(lambda y: 2 * np.sqrt(9 - y * y) * (np.sqrt(1600 - y * y) - np.sqrt(1024 - y * y)), -3, 3, epsabs=1e-12)[0]
    assert drilled.volume == pytest.approx(whole - gone, rel=1e-9)
    found = find_features(drilled)
    i = next(k for k, f in enumerate(found.items) if f.kind == "through hole")
    got = simplify(found, [i])
    assert got.removed == (i,) and got.part.volume == pytest.approx(whole, rel=1e-9)
    bossed = cad_part(fuse(K, ring, rod(K, 4.0, 14.0, (0, 10, 34))), "ring")
    found = find_features(bossed)
    i = next(k for k, f in enumerate(found.items) if f.kind == "boss")
    got = simplify(found, [i])
    assert got.removed == (i,) and got.part.volume == pytest.approx(whole, rel=1e-9)
