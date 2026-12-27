"""Parts beyond their limit load: the factor of a load is found, not given.
Registered in docs/foundations/prereg/FD_S04_beyond.md (BL1 to BL10)."""
import csv
import json
from dataclasses import replace
from math import pi

import numpy as np
import pytest
from scipy.optimize import brentq, minimize_scalar

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.constitutive import ConstitutiveFailure
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import MooneyRivlin
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.fem.mesh.findings import check_history
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Beyond, Course, PartHistory

from _calculix import CCX, run_history
from test_crooked_parts import A, D, L, T, arch, last_factor, load_of

needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]


def follow(m, case, first, end, points, laws=None, step=0.1, large=True, **others):
    """A history that brings the load ``case`` to ``first`` and then goes on until a node has moved by ``end``."""
    p = PartHistory(m, laws, large=large)
    s = p.run({case: Course([0, 1], [0, first]), **others}, step, {"given": 1.0}, beyond=Beyond(case, end, points))
    lam = np.array([p.courses[p.cases.index(case)](q["t"]) for q in s.log])
    return s, lam, np.array([q["displacement"] for q in s.log])


# ------------------------------------------------------------------------------------------------------ BL1
def test_bl1_the_whole_path_of_an_arch():
    """w goes down by the displacement of its middle: load_of is a cubic with a largest and a smallest load."""
    rise = 1.3 * T
    a = np.sqrt((rise ** 2 - 4 * D / A) / 3)
    top, low = load_of(a, rise), load_of(-a, rise)
    s, lam, w = follow(arch(rise), "press", 0.3 * top, 2.2 * rise, 40)
    off = np.abs(lam - load_of(rise - w, rise)) / top
    print("BL1", len(lam), "points, off", off.max(), "limit", s.beyond.limit / top, "lowest", s.beyond.lowest / top, low / top, s.beyond)
    assert off.max() < 0.05 and abs(s.beyond.limit / top - 1) < 0.05 and abs(s.beyond.lowest - low) < 0.05 * top and low < 0
    assert not s.stopped and s.beyond.why == "" and w[-1] >= 2.2 * rise and s.names == ["given", "limit of press", "beyond, press"]
    assert s.state("limit of press").t == s.beyond.at and max(q["residual"] for q in s.log) < 1e-6


# ------------------------------------------------------------------------------------------------------ BL2
def test_bl2_a_bar_until_it_would_neck():
    """tau = sy + H p, eps = tau / E + p, load per undeformed area tau exp(-eps): largest where H (1 - tau / E) = tau."""
    E, nu, sy, H, length = 200e3, 0.3, 200.0, 300.0, 2.0
    m = ElasticModel(box(1, 1, 1, length, 1.0, 1.0, "H8"), Elastic(E, nu)).roller("left").roller("bottom").roller("back").traction("right", [1.0, 0, 0], case="pull")

    def state(p):
        tau = sy + H * p
        eps, side = tau / E + p, -nu * tau / E - p / 2
        return tau * np.exp(-eps), np.sqrt((length * np.expm1(eps)) ** 2 + 2 * np.expm1(side) ** 2)
    best = minimize_scalar(lambda p: -state(p)[0], bounds=(0, 2), method="bounded", options={"xatol": 1e-12})
    s, lam, u = follow(m, "pull", 0.9 * sy, state(2 * best.x)[1], 40, FiniteJ2Hencky(E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), sy, H))
    flows = [i for i, q in enumerate(s.log) if q["plastic strain"] > 1e-9]
    want = np.array([state(brentq(lambda p, v=u[i]: state(p)[1] - v, 0, 5, xtol=1e-15))[0] for i in flows])
    off = np.abs(lam[flows] / want - 1)
    print("BL2", len(flows), "points that flow, off", off.max(), "largest", s.beyond.limit / -best.fun - 1, s.beyond)
    assert len(flows) > 20 and off.max() < 1e-6 and -1e-3 < s.beyond.limit / -best.fun - 1 < 1e-9
    assert s.beyond.last < 0.98 * s.beyond.limit


def test_bl2_rejected_steps_leave_nothing(monkeypatch):
    """Added after the first run: three attempts are made to fail in the middle of an iteration while the bar flows. The
    path goes on with half the step, and the plastic strain that it remembers is still that of the closed form."""
    E, sy, H = 200e3, 200.0, 300.0
    m = ElasticModel(box(1, 1, 1, 1.0, 1.0, 1.0, "H8"), Elastic(E, 0.0)).roller("left").roller("bottom").roller("back").traction("right", [1.0, 0, 0], case="pull")
    p = PartHistory(m, FiniteJ2Hencky(E / 3, E / 2, sy, H), large=True)
    calls, plain = [0], p.hp._evaluate

    def spoiled(*a, **k):
        calls[0] += 1
        if p.hp.times and p.hp.times[-1] >= 1.0 and calls[0] in bad:
            raise ConstitutiveFailure("spoiled", "for the test")
        return plain(*a, **k)
    s = p.run({"pull": Course([0, 1], [0, 0.9 * sy])}, 0.25, {"given": 1.0})
    begin = calls[0]
    bad = {begin + 25, begin + 40, begin + 61}
    monkeypatch.setattr(p.hp, "_evaluate", spoiled)
    s = p.run({"pull": Course([0, 1], [0, 0.9 * sy])}, 0.1, {"next": 1.1}, beyond=Beyond("pull", 0.8, 25))
    lam, q = s.beyond.last, s.log[-1]
    plastic = q["plastic strain"]
    print("BL2 spoiled", s.beyond, lam, plastic)
    tau = sy + H * plastic
    side = np.expm1(-plastic / 2)
    assert s.beyond.short == 3 and abs(lam / (tau * np.exp(-(tau / E + plastic))) - 1) < 1e-6
    assert abs(q["displacement"] - np.hypot(np.expm1(tau / E + plastic), np.sqrt(2) * side)) < 1e-6


# ------------------------------------------------------------------------------------------------------ BL3
def pushed(rise, given=None, element="T6"):
    """An arch, clamped, with a force of 1 on the middle of its upper face, or with ``given`` as its displacement there."""
    span, t = 100.0, 2.0
    mesh = rectangle(20, 1 if element != "Q4" else 2, span, t, element)
    x, y = mesh.points.T
    mesh = replace(mesh, points=np.column_stack([x, y + rise * np.sin(pi * x / span)]))
    mesh.node_sets["crown"] = np.array([int(np.argmin(np.hypot(x - span / 2, y - t)))])
    m = ElasticModel(mesh, Elastic(1000.0, 0.3)).fix("left").fix("right")
    return m.force("crown", [0.0, -1.0], case="push") if given is None else m.fix("crown", "y", given, case="push")


def on_the_way(rise, element):
    """The flat arch (rise 3) that was registered has no limit load under this force; the higher one has."""
    s, lam, _ = follow(pushed(rise, element=element), "push", 0.5, 7.0 if rise == 3 else 2.2 * rise, 30)
    c = s.model.mesh.node_sets["crown"][0]
    assert (s.beyond.limit is None) == (rise == 3) and len(s.names) == 2 + (rise != 3)
    return {k: (float(s.displacement(k)[c, 1]), float(s.part.courses[0](s.state(k).t))) for k in s.names}, s


@pytest.mark.parametrize(("rise", "element"), [(3, "T6"), (3, "Q4"), (6, "T6"), (6, "Q4")])
def test_bl3_the_same_displacement_given(rise, element):
    there, s = on_the_way(rise, element)
    c = 2 * s.model.mesh.node_sets["crown"][0] + 1
    most = max(abs(f) for _, f in there.values())
    for name, (v, f) in there.items():
        g = PartHistory(pushed(rise, v, element), large=True).run({"push": Course([0, 1], [0, 1])}, 0.02, {"end": 1.0})
        off = abs(-g.state("end").rest[c] - f) / most, np.abs(g.displacement("end") - s.displacement(name)).max() / abs(v)
        print("BL3", rise, element, name, v, f, "off", off, g.stopped)
        assert not g.stopped and max(off) < 1e-6


@pytest.mark.parametrize(("rise", "element"), [pytest.param(r, e, marks=needs) for r in (3, 6) for e in ("T6", "Q4")])
def test_bl3_the_same_displacement_in_calculix(rise, element, tmp_path):
    there, s = on_the_way(rise, element)
    c, most = s.model.mesh.node_sets["crown"][0], max(abs(f) for _, f in there.values())
    for i, (name, (v, f)) in enumerate(there.items()):
        (tmp_path / str(i)).mkdir()
        r = run_history(pushed(rise, v, element), tmp_path / str(i), "push", [1.0], 50, large=True)[0]
        off = abs(-r["force"][c, 1] - f) / most, np.abs(r["displacement"][:, :2] - s.displacement(name)).max() / abs(v)
        print("BL3 CalculiX", rise, element, name, "off", off)
        assert max(off) < 1e-5


# ------------------------------------------------------------------------------------------------------ BL4
def test_bl4_a_balloon():
    """One of 24 equal pieces of a sphere, 1 inside and 1.2 outside. p = G/2 [(4 lb^3 + 1)/lb^4 - (4 la^3 + 1)/la^4]."""
    a, b = 1.0, 1.2
    mesh = box(3, 3, 1, 1.0, 1.0, 1.0, "T10")
    x, y, z = mesh.points.T
    way = np.column_stack([x, y, np.ones_like(x)])
    mesh = replace(mesh, points=(a + (b - a) * z)[:, None] * way / np.linalg.norm(way, axis=1)[:, None])
    m = ElasticModel(mesh, Elastic(9 * 200 / (3 * 200 + 1), (3 * 200 - 2) / (2 * (3 * 200 + 1))))
    for side in ("left", "right", "bottom", "top"):
        m.roller(side)
    m.pressure("back", 1.0, case="blow")

    def closed(la):
        lb = np.cbrt(b ** 3 + a ** 3 * (la ** 3 - 1)) / b
        return 0.5 * ((4 * lb ** 3 + 1) / lb ** 4 - (4 * la ** 3 + 1) / la ** 4)
    best = minimize_scalar(lambda v: -closed(v), bounds=(1.01, 3), method="bounded")
    s, lam, u = follow(m, "blow", 0.5 * -best.fun, 2.0 * a, 40, MooneyRivlin(0.5, 0.0, 200.0))
    off = np.abs(lam - closed(1 + u / a)) / -best.fun
    print("BL4", len(lam), "points, off", off.max(), "largest", s.beyond.limit / -best.fun, "at", best.x, s.beyond, s.info)
    assert off.max() < 0.02 and abs(s.beyond.limit / -best.fun - 1) < 0.02 and s.beyond.last < 0.8 * s.beyond.limit


# ------------------------------------------------------------------------------------------------------ BL5
@pytest.mark.parametrize("element", ["T6", "Q9"])
def test_bl5_an_ideal_metal_stands_still(element):
    E, nu, sy, a, b = 200e3, 0.3, 200.0, 1.0, 2.0
    mesh = rectangle(4, 4, 1.0, 1.0, element)
    r, q = a + (b - a) * mesh.points[:, 0], pi / 2 * mesh.points[:, 1]
    mesh = replace(mesh, points=np.column_stack([r * np.cos(q), r * np.sin(q)]))
    m = ElasticModel(mesh, Elastic(E, nu), plane="strain").fix("bottom", "y").fix("top", "x").pressure("left", 1.0, case="p")
    limit, first = 2 / np.sqrt(3) * sy * np.log(b / a), sy / np.sqrt(3) * (1 - a ** 2 / b ** 2)
    elastic = first * (1 + nu) / E * a ** 2 / (b ** 2 - a ** 2) * ((1 - 2 * nu) * a + b ** 2 / a)
    s, lam, u = follow(m, "p", first, 20 * elastic, 30, PhysicalJ2(E / (3 * (1 - 2 * nu)), E / (2 * (1 + nu)), sy), large=False)
    print("BL5", element, lam[-1] / limit, s.beyond, u[-1] / elastic)
    assert s.beyond.still is True and s.beyond.limit is None and abs(lam[-1] / limit - 1) < 0.015 and lam.max() < 1.015 * limit
    assert any(f.code == "limit_load" and "the load does not" in f.text for f in check_history(s))


# ------------------------------------------------------------------------------------------------------ BL6
def test_bl6_points():
    rise = 1.3 * T
    top = load_of(np.sqrt((rise ** 2 - 4 * D / A) / 3), rise)
    got = [follow(arch(rise), "press", 0.3 * top, 2.2 * rise, n, step=0.02)[0] for n in (15, 30, 60)]
    left = [s.imbalance("beyond, press") for s in got]
    most = [s.beyond.limit / top for s in got]
    print("BL6 energy", left, left[0] / left[1], left[1] / left[2], "limit", most, [len(s.log) for s in got])
    assert all(3 < v < 5 for v in (left[0] / left[1], left[1] / left[2])) and abs(most[0] / most[2] - 1) < 0.02


# ------------------------------------------------------------------------------------------------------ BL7
def test_bl7_a_load_that_is_there_already():
    rise = 1.3 * T
    top = load_of(np.sqrt((rise ** 2 - 4 * D / A) / 3), rise)
    alone = follow(arch(rise), "press", 0.5 * top, 1.2 * rise, 60)[0].beyond.limit
    m = arch(rise)
    m.traction(m.mesh.facet_sets["top"], lambda X: np.column_stack([0 * X[:, 0], -np.sin(np.pi * X[:, 0] / L)]), case="dead")
    s, lam, _ = follow(m, "press", 0.001 * top, 1.2 * rise, 60, dead=Course([0, 1], [0, 0.5 * top]))
    print("BL7", alone / top, (0.5 * top + s.beyond.limit) / top, s.beyond)
    assert abs((0.5 * top + s.beyond.limit) / alone - 1) < 1e-3 and s.part.courses[s.part.cases.index("dead")](1e9) == 0.5 * top


def test_bl7_interrupted():
    rise = 1.3 * T
    top = load_of(np.sqrt((rise ** 2 - 4 * D / A) / 3), rise)
    way, more = {"press": Course([0, 1], [0, 0.6 * top])}, Beyond("press", 1.8 * rise, 20)
    one = PartHistory(arch(rise), large=True).run(way, 0.1, {"half": 0.5, "all": 1.0}, beyond=more)
    a, b = PartHistory(arch(rise), large=True), PartHistory(arch(rise), large=True)
    a.run(way, 0.1, {"half": 0.5})
    two = b.restore(a.checkpoint()).run(way, 0.1, {"all": 1.0}, beyond=more)
    last = one.displacement("beyond, press"), two.displacement("beyond, press")
    print("BL7", one.beyond, two.beyond, np.abs(last[0] - last[1]).max())
    assert np.abs(last[0] - last[1]).max() < 1e-9 * np.abs(last[0]).max() and abs(one.beyond.last - two.beyond.last) < 1e-9 * abs(top)
    assert abs(one.state("beyond, press").work["loads"] - two.state("beyond, press").work["loads"]) < 1e-9 * one.state("all").work["loads"]


# ------------------------------------------------------------------------------------------------------ BL8
@pytest.fixture(scope="module")
def high():
    """An arch of four thicknesses without deviation; the load of its symmetric shape with one half wave at which its thrust is
    the second and the third Euler load, and the largest one."""
    rise = 4 * T
    waves = [load_of(np.sqrt(rise ** 2 - 4 * (k * k) * D / A), rise) for k in (2, 3)]
    return follow(arch(rise), "press", 0.5 * waves[0], 1.2 * rise, 60)[0], *waves, load_of(np.sqrt((rise ** 2 - 4 * D / A) / 3), rise)


@pytest.mark.xfail(strict=True, reason="missed as registered: the second of the two points around the branch is 35 % above it")
def test_bl8_the_point_after_the_branch(high):
    s, tip, *_ = high
    print("BL8 perfect: branch", s.beyond.branch[1] / tip)
    assert abs(s.beyond.branch[1] / tip - 1) < 0.10


@pytest.mark.xfail(strict=True, reason="missed as registered: a wrong expectation, the arch gives way in three half waves long before this load")
def test_bl8_the_largest_load_with_one_half_wave(high):
    s, _, _, top = high
    print("BL8 perfect: limit", s.beyond.limit / top)
    assert abs(s.beyond.limit / top - 1) < 0.05


def test_bl8_a_branch_is_named(high):
    """Between two points of the path, before the limit load; with four times the points the interval is a quarter. The limit
    load of the symmetric path is where the thrust is the third Euler load."""
    s, tip, third, _ = high
    told = {f.code: f for f in check_history(s)}
    fine = follow(arch(4 * T), "press", 0.5 * tip, 1.2 * 4 * T, 240)[0].beyond
    print("BL8 perfect: branch", [v / tip for v in s.beyond.branch], [v / tip for v in fine.branch], "limit", s.beyond.limit / third, s.beyond)
    for b, wide in ((s.beyond, 0.45), (fine, 0.12)):
        assert 0.97 * b.branch[0] < tip < 1.03 * b.branch[1] and b.branch[1] - b.branch[0] < wide * tip and b.branch_at < b.at
        assert abs(b.limit / third - 1) < 0.05
    assert told["branch"].level == "warning" and "another path begins" in told["branch"].text


def test_bl8_a_branch_behind_the_limit_load():
    """The flat arch of BL1 snaps first; on its way down its thrust is still more than the second Euler load for a while."""
    rise = 1.3 * T
    a = np.sqrt((rise ** 2 - 4 * D / A) / 3)
    top, tip = load_of(a, rise), load_of(np.sqrt(rise ** 2 - 16 * D / A), rise)
    s = follow(arch(rise), "press", 0.3 * top, 1.2 * rise, 60)[0]
    lo, hi = sorted(s.beyond.branch)
    told = {f.code: f for f in check_history(s)}
    print("BL8 behind", lo / tip, hi / tip, s.beyond)
    assert 0.97 * lo < tip < 1.03 * hi and s.beyond.branch_at > s.beyond.at and told["branch"].level == "note" and "behind the limit load" in told["branch"].text


def test_bl8_with_a_deviation():
    rise, size = 4 * T, 0.03 * T
    tip = load_of(np.sqrt(rise ** 2 - 16 * D / A), rise)
    steps = last_factor(arch(rise, size), tip) * tip
    s, lam, _ = follow(arch(rise, size), "press", 0.5 * tip, 1.0 * rise, 60)
    print("BL8 crooked: limit", s.beyond.limit / tip, "steps", steps / tip, s.beyond)
    assert abs(s.beyond.limit / steps - 1) < 0.01 and (s.beyond.branch is None or s.beyond.branch_at > s.beyond.at)


# ------------------------------------------------------------------------------------------------------ BL9
def test_bl9_refusals():
    m = arch(1.3 * T)
    m.fix([0], "x", 0.1, case="move")

    def run(b, model=m, large=True, **also):
        p = PartHistory(model, large=large)
        return p.run({c: also.get(c, 0.0) for c in p.cases}, 0.5, {"end": 1.0}, beyond=b)
    for b, text in ((Beyond("pres", 1.0), "no load case 'pres'"), (Beyond("move", 1.0), "moves supports"), (Beyond("press", 0.0), "displacement > 0"),
                    (Beyond("press", 1.0, 0), "points > 0")):
        with pytest.raises(ModelError, match=text):
            run(b)
    bar = ElasticModel(rectangle(4, 1, 4.0, 1.0, "Q4"), Elastic(1000.0, 0.3, alpha=1e-5)).fix("left").temperature(10.0, case="heat").traction("right", [0.0, 0.0], case="none")
    for case, text in (("heat", "heats the part"), ("none", "has no forces")):
        with pytest.raises(ModelError, match=text):
            run(Beyond(case, 1.0), bar, large=False)
    with pytest.raises(ModelError, match="are for the states of the path"):
        PartHistory(arch(1.3 * T), large=True).run({"press": 1e-6}, 0.5, {"limit of press": 1.0}, beyond=Beyond("press", 1.0))
    # an end that was passed before: the history stays, and it is said
    top = load_of(np.sqrt((1.69 * T ** 2 - 4 * D / A) / 3), 1.3 * T)
    s = follow(arch(1.3 * T), "press", 0.9 * top, 0.01, 40)[0]
    assert s.names == ["given"] and "moved by" in s.beyond.why and s.beyond.limit is None
    assert any(f.code == "limit_load" and f.level == "warning" and "was not followed" in f.text for f in check_history(s))


def test_bl9_too_few_points():
    top = load_of(np.sqrt((1.69 * T ** 2 - 4 * D / A) / 3), 1.3 * T)
    p = PartHistory(arch(1.3 * T), large=True)
    p.run({"press": Course([0, 1], [0, 0.5 * top])}, 0.25, {"end": 1.0})
    rest = p._at([Course([0], [0.0])], 1.0)
    path = p.hp.beyond(p.dead[:, 0], 0.5 * top, 1e-3, lambda u, f: False, lambda t, f, r: None, 0.1, rest["conditions"], max_points=4)
    assert not path.ok and "4 points are not enough" in path.reason and len(path.factor) == 5
    with pytest.raises(ValueError, match="does nothing"):
        p.hp.beyond(0 * p.dead[:, 0], 0.0, 1e-3, lambda u, f: False, lambda t, f, r: None, 0.1, rest["conditions"])


# ------------------------------------------------------------------------------------------------------ BL10
FILE = {"name": "click", "units": {"length": "mm", "force": "N"}, "thickness": 10.0, "mesh": {"element": "T6", "size": 1.0},
        "part": {"type": "drawing", "outline": {"type": "path", "start": [0, 0], "moves": [
            {"to": [60, 0], "through": [30, 1.2], "name": "under"}, {"to": [60, 0.5], "name": "right"}, {"to": [0, 0.5], "through": [30, 1.7], "name": "top"},
            {"to": [0, 0], "name": "left"}]}},
        "material": {"E": 206e3, "nu": 0.3, "yield": 1200.0}, "supports": [{"type": "fixed", "where": "left"}, {"type": "fixed", "where": "right"}],
        "loads": {"press": [{"type": "traction", "where": "top", "value": [0, -0.02]}]},
        "history": {"loads": {"press": {"ramp": 1.0}}, "step": 0.2, "report": {"at work": 1.0}, "large": True, "beyond": {"case": "press", "displacement": 2.2, "points": 25}},
        "limits": [{"stress": "von_mises", "upper": 60.0}], "output": {"folder": "x"}}


def test_bl10_from_a_file(tmp_path):
    o, folder, code = analyse({**FILE, "output": {"folder": str(tmp_path)}}, say=lambda s: None)
    r = json.loads((folder / "results.json").read_text(encoding="utf-8"))
    b, log = r["history"]["beyond"], r["history"]["log"]
    print("BL10", {k: v for k, v in b.items() if k != "factors"})
    assert code == 0 and list(r["cases"]) == ["at work", "limit of press", "beyond, press"] == ["at work", *b["states"]]
    assert b["limit"] == max(b["factors"][:15]) and len(b["factors"]) == len(log) and b["factors"][-1] == b["last"] and b["lowest"] < b["limit"]
    # the stress limit is kept at work and not at the limit load; only the first is judged
    assert r["limits"][0]["verdict"] == "PASS" and r["limits"][0]["case"] == "at work" and r["cases"]["limit of press"]["largest von Mises stress"] > 60.0
    rows = list(csv.reader((folder / "history.csv").open(encoding="utf-8")))
    assert rows[0][-1] == "factor of press" and [float(q[-1]) for q in rows[1:]] == b["factors"]
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "Factor of press" in page and "its limit load" in page
    assert any(f["code"] == "limit_load" and f["level"] == "note" for f in r["findings"])


def test_bl10_a_history_that_ends_early():
    """The loads of the file go on to 6 times the load: the part does not carry them, which stays an error; the path begins where they end."""
    spec = {**FILE, "history": {**FILE["history"], "loads": {"press": {"table": [[0, 0], [6, 6]]}}, "report": {"at work": 1.0, "six": 6.0}, "step": 0.5}}
    o = run_analysis(read_analysis(spec), say=lambda s: None)
    b = o.solution.beyond
    print("BL10", b, o.solution.stopped)
    assert o.solution.stopped and list(o.summary["cases"]) == ["at work", "limit of press", "beyond, press"] and o.summary["status"] == "check"
    assert any(f["code"] == "history" and f["level"] == "error" and "limit load" in f["text"] for f in o.summary["findings"])
    assert o.summary["limits"][0]["verdict"] == "UNVERIFIED" and b.limit is not None and b.start < 6.0


def test_bl10_an_ideal_metal_in_a_file(tmp_path):
    """A bar without hardening: the factor stands still at the yield stress; no state of a limit load."""
    bar = {"name": "bar", "part": {"type": "rectangle", "size": [40, 10], "cells": [4, 1]}, "mesh": {"element": "Q4"}, "supports": [{"type": "fixed", "where": "left", "components": "x"},
           {"type": "fixed", "where": "bottom", "components": "y"}], "material": {"E": 210e3, "nu": 0.3, "yield": 200.0, "law": {"type": "j2", "hardening": 0.0}},
           "loads": {"pull": [{"type": "traction", "where": "right", "value": [100.0, 0.0]}]}, "history": {"step": 0.5, "report": {"half": 1.0}, "beyond": {"displacement": 0.4}},
           "output": {"folder": str(tmp_path)}}
    lines = []
    _, folder, _ = analyse(bar, say=lines.append)
    b = json.loads((folder / "results.json").read_text(encoding="utf-8"))["history"]["beyond"]
    print("BL10", b["last"], b["still"], b["states"])
    assert b["still"] is True and b["limit"] is None and abs(b["last"] - 2.0) < 1e-6 and b["states"] == ["beyond, pull"]
    assert any("pull stands still at 2 times" in line for line in lines)


@pytest.mark.parametrize(("beyond", "place", "text"), [
    ({"displacement": 2.0, "case": "pres"}, "history.beyond.case", "no load case"), ({"case": "press"}, "history.beyond.displacement", "missing"),
    ({"displacement": -1.0}, "history.beyond.displacement", "above 0"), ({"displacement": 2.0, "points": 2}, "history.beyond.points", "from 5"),
    ({"displacement": 2.0, "factor": 3}, "history.beyond", "factor")])
def test_bl10_mistakes(beyond, place, text):
    with pytest.raises(ConfigError) as e:
        read_analysis({**FILE, "history": {**FILE["history"], "beyond": beyond}})
    assert place in str(e.value) and text in str(e.value)
    assert read_analysis({**FILE, "history": {**FILE["history"], "beyond": {"displacement": 2.0}}}).beyond() == Beyond("press", 2.0, 40)
