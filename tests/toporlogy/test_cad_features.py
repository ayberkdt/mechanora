"""Features of parts, walls, patterns and what they may mean (record GP_G4_features)."""
from __future__ import annotations

import math

import numpy as np
import pytest
from _cad_samples import box, cad_test, cut, fuse, known_parts, prism, rod, shifted
from _planted_features import THIN_KINDS, compare, random_pattern, random_placement, random_plate, random_thin, random_turned

pi = math.pi
HOLES = ("through hole", "blind hole", "countersunk hole", "counterbored hole", "stepped hole", "tapered hole", "dimple")


@pytest.fixture(scope="module")
def K():
    from toporlogy.cad.kernel import occ
    return occ()


def _found(K, make, seed, change=None):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.model import cad_part
    rng = np.random.default_rng(seed)
    got = make(rng)
    T = random_placement(rng)
    part = cad_part(got[0], f"{seed}").moved(T)
    if change is not None:
        part = cad_part(change(part.shape), f"{seed}")
    lo, hi = part.box
    return find_features(part), got, T, float(np.linalg.norm(hi - lo))


def _all_right(rows, label, limit):
    planted, bad, worst = 0, [], 0.0
    for seed, (found, got, T, size) in rows:
        m, e, w = compare(found, got[1], T, size)
        planted, worst = planted + len(got[1]), max(worst, w)
        if m or e:
            bad.append((seed, m, e))
    print(f"@@ {label}: {planted} planted, {sum(len(b[1]) for b in bad)} missed or wrong, {sum(len(b[2]) for b in bad)} that are not there, worst measure {worst:.1e}")
    assert not bad, bad[:3]
    assert worst < limit


# ------------------------------------------------------------------------------------------------ planted
@cad_test
@pytest.mark.parametrize("block", range(10))
def test_fe1_random_plates(K, block):
    _all_right([(s, _found(K, lambda r: random_plate(K, r), s)) for s in range(20 * block, 20 * block + 20)], f"plates {20 * block}", 1e-9)


@cad_test
def test_fe2_random_turned_parts(K):
    _all_right([(s, _found(K, lambda r: random_turned(K, r), s)) for s in range(1000, 1100)], "turned parts", 1e-9)


@cad_test
@pytest.mark.parametrize("what", THIN_KINDS)
def test_fe3_thin_sections_and_their_walls(K, what):
    from toporlogy.cad.walls import walls
    rows = [(s, _found(K, lambda r: random_thin(K, r, what), s)) for s in range(2000, 2015)]
    _all_right(rows, what, 1e-9)
    for seed, (found, got, _, _) in rows:
        w = [x for x in walls(found.part, surfaces=found.surfaces) if x.thin]
        assert len(w) == sum(got[2].values()), (seed, got[2], list(map(str, w)))
        for t, n in got[2].items():
            assert sum(x.exact and abs(x.thickness - t) < 1e-9 for x in w) == n, (seed, t)


@cad_test
def test_fe4_random_patterns(K):
    from toporlogy.cad.patterns import patterns
    bad = []
    for s in range(3000, 3100):
        found, got, T, size = _found(K, lambda r: random_pattern(K, r), s)
        want, p = got[1], patterns(found)
        ok = len(p) == 1 and p[0].kind == want["kind"] and len(p[0].members) == want["number"]
        if ok and want["kind"] == "circle":
            c = [T[:3, :3] @ (0, 0, z) + T[:3, 3] for z in want["level"]]
            ok = abs(p[0].radius - want["radius"]) < 1e-9 * size and abs(p[0].angle - want["angle"]) < 1e-9 and p[0].whole is want["whole"] and min(np.linalg.norm(np.subtract(p[0].centre, x)) for x in c) < 1e-9 * size
        elif ok:
            pairs = sorted(zip(p[0].pitches, p[0].counts, strict=True))
            ok = len(pairs) == len(want["pitches"]) and all(abs(a - b) < 1e-9 * size and n == m for (a, n), (b, m) in zip(pairs, sorted(zip(want["pitches"], want["counts"], strict=True)), strict=True))
            ok = ok and all(abs(np.dot(w, T[:3, 2])) < 1e-9 for w in p[0].ways)
        if not ok:
            bad.append((s, want, list(map(str, p))))
    print(f"@@ patterns: {len(bad)} of 100 wrong")
    assert not bad, bad[:3]


# ------------------------------------------------------------------------------------------------ the same part said otherwise
@cad_test
@pytest.mark.parametrize("way", ["splines", "quarters", "STEP"])
def test_fe5_the_same_part_written_otherwise(K, way, tmp_path):
    def change(shape):
        if way == "splines":
            return K.BRepBuilderAPI_NurbsConvert(shape, True).Shape()
        if way == "quarters":                                                             # no face goes more than a quarter round
            d = K.ShapeUpgrade_ShapeDivideAngle(pi / 2, shape)
            d.Perform()
            return d.Result()
        from toporlogy.cad.files import read_cad, write_cad
        from toporlogy.cad.model import cad_part
        return read_cad(write_cad(cad_part(shape, "p"), tmp_path / "p.step")).one().shape
    n = 12 if way != "splines" else 6
    _all_right([(s, _found(K, lambda r: random_plate(K, r), s, change)) for s in range(4000, 4000 + n)], way, 1e-7)


# ------------------------------------------------------------------------------------------------ nothing that is not there
@cad_test
def test_fe6_a_cylinder_is_not_a_hole(K):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.model import cad_part
    b = box(K, 40, 30, 10)
    f = K.BRepFilletAPI_MakeFillet(b)
    from _planted_features import _upright
    for e in _upright(K, b):
        f.Add(4.0, e)
    half = cut(K, b, rod(K, 5, 30, (20, 0, -5)))                                           # open along its side
    angle = prism(K, [(0, 0), (30, 0), (30, 5), (5, 5), (5, 25), (0, 25)], 20.0)
    g = K.BRepFilletAPI_MakeFillet(angle)
    for e in _upright(K, angle, 5.0, 5.0):
        g.Add(3.0, e)
    cases = {"rod": (rod(K, 5, 20), "shaft"), "rounded block": (f.Shape(), "round"), "half hole": (half, None), "rounded corner": (g.Shape(), "fillet"),
             "boss": (fuse(K, b, rod(K, 5, 12, (20, 15, 5))), "boss"), "ball": (K.BRepPrimAPI_MakeSphere(5.0).Shape(), None), "ring": (K.BRepPrimAPI_MakeTorus(9.0, 2.0).Shape(), None)}
    for name, (shape, want) in cases.items():
        found = find_features(cad_part(shape, name))
        assert not found.of(*HOLES), name
        assert want is None and not found.of("slot", "pocket", "window") or found.of(want), (name, found.text())
    hollow = find_features(cad_part({k.name: k.shape for k in known_parts(K)}["hollow ball"], "b"))
    c = hollow.of("cavity")
    assert len(c) == 1 and abs(c[0].measures["volume"] / (4 / 3 * pi * 216) - 1) < 1e-12 and np.linalg.norm(c[0].place) < 1e-9 and hollow.rest


@cad_test
def test_fe6_confidence_is_the_distance_from_the_limit(K):
    from toporlogy.cad.features import LONG, SINK, find_features
    from toporlogy.cad.model import cad_part
    from _planted_features import _bar, _cone
    for ratio in (1.5, 2.7, 2.99, 3.01, 3.3, 6.0):
        f = find_features(cad_part(cut(K, box(K, 60, 60, 10, (-30, -30, 0)), _bar(K, 6.0, 6.0 * ratio, 30, 4.0)), "p")).items
        assert len(f) == 1 and f[0].kind == ("slot" if ratio >= LONG else "pocket") and abs(f[0].confidence - min(1.0, abs(ratio / LONG - 1))) < 1e-9
    for w in (0.1, 0.34, 0.36, 0.9):
        f = find_features(cad_part(cut(K, box(K, 60, 60, 10, (-30, -30, 0)), fuse(K, rod(K, 4.0, 30, (0, 0, -5)), _cone(K, 4.0, 4 * (1 + w), 4 * w, 10 - 4 * w))), "p")).items
        assert len(f) == 1 and f[0].kind == ("countersunk hole" if w >= SINK else "through hole") and abs(f[0].confidence - min(1.0, abs(w / SINK - 1))) < 1e-9


# ------------------------------------------------------------------------------------------------ walls
@cad_test
def test_fe7_walls_of_known_thickness(K):
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.walls import walls, ways_through
    S, C, T = K.BRepPrimAPI_MakeSphere, K.BRepPrimAPI_MakeCone, K.BRepPrimAPI_MakeTorus
    a = math.atan(2 / 7)
    cases = {
        "ball shell": (cut(K, S(10.0).Shape(), S(9.0).Shape()), 1.0, (4 * pi * 81, 4 * pi * 100)),
        "tube": (cut(K, rod(K, 12, 50), rod(K, 10.5, 60, (0, 0, -5))), 1.5, (2 * pi * 10.5 * 50, 2 * pi * 12 * 50)),
        "cone shell": (cut(K, C(6.0, 4.0, 7.0).Shape(), shifted(K, C(6.0 - 0.5, 4.0 - 0.5, 7.0).Shape(), 0, 0, 0)), 0.5 * math.cos(a), (2 * pi * 4.5 * 7 / math.cos(a) * 0.9, 2 * pi * 5 * 7 / math.cos(a))),
        "ring shell": (cut(K, T(20.0, 5.0).Shape(), T(20.0, 4.6).Shape()), 0.4, (4 * pi * pi * 20 * 4.6, 4 * pi * pi * 20 * 5)),
        "plate": (box(K, 100, 80, 3), 3.0, (8000.0, 8000.0)),
        "rod": (rod(K, 2.0, 60), 4.0, (2 * pi * 2 * 60, 2 * pi * 2 * 60)),
    }
    for name, (shape, t, (low, high)) in cases.items():
        w = walls(cad_part(shape, name))[0]
        assert w.exact and abs(w.thickness - t) < 1e-9 and abs(w.low - t) < 1e-6 and abs(w.high - t) < 1e-6, (name, str(w))
        assert low - 4 * w.area_error <= w.area <= high + 4 * w.area_error, (name, w.area, w.area_error, low, high)
    wedge = cad_part(prism(K, [(0, 0), (50, 0), (50, 4), (0, 1)], 30.0), "wedge")            # from 1 to 4 mm: no single thickness
    w = max(walls(wedge, rays=400), key=lambda x: x.area)
    assert not w.exact and 0.95 < w.low < 1.3 and 3.7 < w.high < 4.01
    out = ways_through(wedge, [[25.0, 0.0, 15.0], [25.0, 0.0, 15.0]], [[0, 1, 0], [0, -1, 0]])
    assert abs(out.distance[0] - 2.5) < 1e-9 and math.isinf(out.distance[1]) and out.face[1] == -1
    with pytest.raises(ValueError, match="no solid"):
        walls(cad_part(cad_part(shape, "x").parts_of_shape["faces"][0], "face"))


# ------------------------------------------------------------------------------------------------ guesses
@cad_test
def test_fe8_suggestions_name_their_reasons_and_change_nothing(K):
    from toporlogy.cad.features import find_features
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.suggestions import CLEARANCE, fastener, suggestions_for
    plate = box(K, 100, 100, 10, (-50, -50, 0))
    ring = [rod(K, 4.5, 30, (35 * math.cos(k * pi / 3), 35 * math.sin(k * pi / 3), -5)) for k in range(6)]
    part = cad_part(cut(K, plate, *ring, rod(K, 5.7, 30, (0, 0, -5)), rod(K, 3.4, 8, (20, 0, 4))), "p")
    before = part.fingerprint
    found = find_features(part)
    got = suggestions_for(found)
    assert part.fingerprint == before and all(s.because or s.kind == "sharp corner" for s in got)
    screws = [s for s in got if s.kind == "screw"]
    assert len(screws) == 6 and all(s.name == "M8" and s.confidence == 0.8 and "one of 6 in a circle" in s.text for s in screws)
    tapped = [s for s in got if s.kind == "tapped hole"]
    assert [s.name for s in tapped] == ["M8"] and tapped[0].confidence == 0.5                 # 6.8 mm: 8 less 1.25
    cells = {round(s.value, 9) for s in got if s.kind == "cells"}
    assert cells == {round(pi / 8 * r, 9) for r in (4.5, 5.7, 3.4)}
    sharp = [s for s in got if s.kind == "sharp corner"]                                     # the floor of the blind hole
    assert len(sharp) == 1 and abs(sharp[0].value - 1.5 * pi) < 1e-9 and "no finite value" in sharp[0].text
    assert fastener(11.4, True) is None and fastener(CLEARANCE["M5"][1], True) == ("M5", "the medium clearance hole of M5")
    fork = fuse(K, box(K, 40, 30, 8), box(K, 40, 30, 8, (0, 0, 20)), box(K, 8, 30, 28))
    fork = cut(K, fork, rod(K, 5, 60, (28, 15, -10)))
    pins = [s for s in suggestions_for(find_features(cad_part(fork, "fork"))) if s.kind == "pin"]
    assert len(pins) == 1 and abs(pins[0].value - 10) < 1e-12 and "about 12 mm between" in pins[0].text
