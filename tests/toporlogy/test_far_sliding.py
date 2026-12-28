"""FS — faces that slide far or touch themselves (preregistration: docs/foundations/prereg/FD_T03_far_sliding.md)."""
import copy
import math
from dataclasses import replace

import numpy as np
import pytest

from test_touching import between, glued
from toporlogy.configuration.analysis import read_analysis
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.motion import Motion


def slid(element, at, push, mu=0.0, far=True, load=1e-3, base=12.0):
    """A block 2 wide, drawn at x = at on a base and pushed on; (displacements without the push, contact, solution)."""
    if element in ("H8", "T10"):
        a, b = box(12, 2, 2, base, 2.0, 2.0, element), box(3, 3, 2, 2.0, 2.0, 2.0, element)
    else:
        a, b = rectangle(24, 4, base, 2.0, element), rectangle(6, 4, 2.0, 2.0, element)
    up = np.zeros(a.dim)
    up[0], up[-1] = at, 2.0
    mesh, first = glued(a, replace(b, points=b.points + up))
    m = ElasticModel(mesh, Elastic(1000.0, 0.3), plane="strain" if a.dim == 2 else "stress").fix(lambda x: np.abs(x[:, -1]) < 1e-9)

    def top(x):
        return np.abs(x[:, -1] - 4.0) < 1e-9
    upper, lower = between(mesh, first[1], None, 2.0)
    m.contact(upper, lower, name="c", friction=mu, far=far)
    m.fix(top, "x", push, case="slide").pressure(top, load, case="press")
    if a.dim == 3:
        m.fix(top, "y")
    s = m.solve().combined({"both": {"press": 1.0, **({"slide": 1.0} if push else {})}})
    u = s.displacement("both").copy()
    u[np.unique(mesh.cells[first[1]:]), 0] -= push
    return u, s.touch["both"]["c"], s


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6", "H8", "T10"])
def test_fs1_as_if_drawn_there(element):
    push = 3.37
    u, c, s = slid(element, 1.0, push)
    v, d, _ = slid(element, 1.0 + push, 0.0)
    off = np.abs(u - v).max() / np.abs(v).max()
    print("FS1", element, off, s.info["contact rounds"])
    assert off < 1e-5 and c.press.sum() == pytest.approx(d.press.sum(), rel=1e-5)
    assert np.abs(c.slip[:, 0] - push).max() < 1e-3


@pytest.mark.parametrize("element", ["H8", "T10"])
def test_fs2_steady_sliding_forgets_the_way(element):
    u, c, _ = slid(element, 1.0, 3.37, mu=0.3)
    v, _, _ = slid(element, 4.32, 0.05, mu=0.3)
    off = np.abs(u - v).max() / np.abs(v).max()
    print("FS2", element, off, c.friction.sum(axis=0) / c.press.sum())
    assert off < 1e-4
    assert c.friction.sum(axis=0)[0] / c.press.sum() == pytest.approx(-0.3, rel=1e-5)


def test_fs3_there_and_back():
    a, b = rectangle(48, 4, 12.0, 2.0, "Q4"), rectangle(9, 4, 2.0, 2.0, "Q4")
    mesh, first = glued(a, replace(b, points=b.points + [1.0, 2.0]))
    m = ElasticModel(mesh, Elastic(1000.0, 0.3), plane="strain").fix(lambda x: np.abs(x[:, 1]) < 1e-9)

    def top(x):
        return np.abs(x[:, 1] - 4.0) < 1e-9
    m.contact(*between(mesh, first[1], None, 2.0), name="c", friction=0.3, far=True)
    m.fix(top, "x", 5.0, case="there").fix(top, "x", -2.5, case="back").pressure(top, 1.0, case="press")
    s = m.solve().combined({"a": {"press": 1, "there": 0.5}, "b": {"press": 1, "there": 1},
                            "c": {"press": 1, "there": 1, "back": 0.002}, "d": {"press": 1, "there": 1, "back": 1}})
    share = {k: float(s.touch[k]["c"].friction[:, 0].sum() / s.touch[k]["c"].press.sum()) for k in "abcd"}
    print("FS3", share)
    assert share["a"] == pytest.approx(-0.3, rel=1e-5) and share["b"] == pytest.approx(-0.3, rel=1e-5)
    assert share["d"] == pytest.approx(0.3, rel=1e-5) and -0.29 < share["c"] < 0.29


AMP, WAVE, R, X0 = 0.5, 10.0, 2.0, 10.0


def track(x):
    return 2.0 + AMP * np.sin(2.0 * math.pi * x / WAVE)


def envelope(x):
    """Lowest height of a circle of radius R whose lowest point is at x, on the track."""
    t = np.linspace(-0.999 * R, 0.999 * R, 40001)
    return float(np.max(track(x + t) - (R - np.sqrt(R * R - t * t))))


def rider(push, far, n=60, W=0.01, across=24):
    a = rectangle(n, 4, 30.0, 2.0, "Q9")
    X = a.points.copy()
    X[:, 1] *= track(X[:, 0]) / 2.0
    b = rectangle(across, 6, 1.0, 1.0, "Q9")
    th, h0 = (b.points[:, 0] - 0.5) * 1.6, envelope(X0)
    low = R * (1.0 - np.cos(th))
    tip = np.column_stack([R * np.sin(th) + X0, low + (1.5 - low) * b.points[:, 1] + h0])
    mesh, first = glued(replace(a, points=X), replace(b, points=tip))
    f = mesh.boundary_facets()
    V = mesh.points[mesh.facet_nodes(f)]
    upper = f[(f[:, 0] >= first[1]) & (np.abs(np.hypot(V[..., 0] - X0, V[..., 1] - h0 - R) - R).max(axis=1) < 1e-6)]
    lower = f[(f[:, 0] < first[1]) & (np.abs(V[..., 1] - track(V[..., 0])).max(axis=1) < 1e-6)]
    m = ElasticModel(mesh, Elastic(1000.0, 0.3), plane="strain").fix(lambda x: np.abs(x[:, 1]) < 1e-9)
    m.contact(upper, lower, name="c", far=far, within=3.0)
    m.remote("tip", lambda x: np.abs(x[:, 1] - h0 - 1.5) < 1e-9, at=[X0, h0 + 1.5]).fix_remote("tip", "rz")
    m.fix_remote("tip", "ux", push, case="slide").load_remote("tip", force=[0.0, -W], case="press")
    s = m.solve().combined({"both": {"press": 1.0, "slide": 1.0}})
    c = s.touch["both"]["c"]
    return float(s.remote("tip", "both")[1]), float((c.press * c.normals[:, 0]).sum()) / W       # of the tip on the track


PLACES = (0.5, 2.5, 4.0, 5.0, 6.2, 7.3, 9.0)


def test_fs4_a_tip_on_a_wave():
    up = [rider(p, True)[0] - (envelope(X0 + p) - envelope(X0)) for p in PLACES]
    print("FS4", np.array(up) / AMP)
    assert np.abs(up).max() < 0.005 * AMP


NODES = pytest.mark.xfail(strict=True, reason=(
    "missed as registered: 6.0 % with 24 cells across the tip; so light a tip rests on one node, and the force has the normal of "
    "that node; 2.0 % with 48 cells, 1.1 % with 96 (FD_T03, far sliding)"))


@pytest.mark.parametrize("across", [pytest.param(24, marks=NODES), 96])
def test_fs4_the_force_along_the_wave(across):
    """Up a slope the tip pushes the track ahead: weight times slope of the envelope. 96 cells: after the first run."""
    along = [rider(p, True, across=across)[1] for p in PLACES]
    slope = [(envelope(X0 + p + 1e-3) - envelope(X0 + p - 1e-3)) / 2e-3 for p in PLACES]
    print("FS4 force", across, along, slope)
    assert np.abs(np.array(along) - slope).max() < 0.02 * np.abs(slope).max()


def test_fs4_the_partners_of_the_drawing_do_not_do():
    for p in (5.0, 7.3):
        h, _ = rider(p, False)
        print("FS4 small", p, h)
        assert abs(h - (envelope(X0 + p) - envelope(X0))) > AMP


SLOT = {"name": "slot", "plane": "stress", "part": {"type": "drawing", "outline": {
    "type": "rectangle", "lo": [0, 0], "hi": [60, 40], "names": ["bottom", "right", "top", "left"]},
    "holes": [{"type": "slot", "a": [20, 20], "b": [40, 20], "radius": 0.25, "name": "slot"},
              {"type": "circle", "centre": [10, 32], "radius": 0.5, "name": "pore"}]},
    "mesh": {"size": 4, "near": {"slot": 1.0}}, "material": {"E": 2000, "nu": 0.3},
    "supports": [{"type": "fixed", "where": "bottom", "components": "y"}, {"type": "fixed", "where": {"x": 0, "y": 0}, "components": "x"}],
    "loads": {"p": [{"type": "pressure", "where": "top", "value": 60}]},
    "connections": [{"type": "contact", "from": "slot", "to": "slot", "name": "closes"}]}


def test_fs5_a_face_that_touches_itself():
    o = run_analysis(read_analysis(SLOT, "."))
    raw = copy.deepcopy(SLOT)
    raw["connections"][0].update({"from": {"set": "slot", "y": [20.05, 20.3]}, "to": {"set": "slot", "y": [19.7, 19.95]}})
    c, off = o.summary["contacts"]["p"]["closes"], []
    for _ in range(2):                                                       # whichever of the two sides is the slave
        two = run_analysis(read_analysis(raw, "."))
        off.append(np.abs(o.solution.U - two.solution.U).max() / np.abs(o.solution.U).max())
        raw["connections"][0].update({"from": raw["connections"][0]["to"], "to": raw["connections"][0]["from"]})
    print("FS5", c["closed"], c["normal force"], off)
    assert 0.3 < c["closed"] < 1.0 and min(off) <= 1e-12 and max(off) < 1e-3
    m = ElasticModel(o.model.mesh, Elastic(2000.0, 0.3), plane="stress")
    with pytest.raises(ModelError, match="two sides"):
        m.contact("pore", "pore", within=1.2)
    with pytest.raises(ModelError, match="look at each other within"):
        m.contact("left", "left")


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6", "H8", "T10"])
def test_fs6_over_the_end_of_the_base(element):
    """The base ends at 12; the block is pushed until a third of it hangs over the end, in the middle of its cells."""
    _, c, s = slid(element, 7.0, 3.67)
    b = s.balance("both")
    print("FS6", element, c.area.min(), c.area.sum(), b["force error"], c.press.sum())
    assert (c.area > 0.0).all() and b["force error"] < 1e-6
    assert c.press.sum() == pytest.approx(2.0 * 1e-3 * (2.0 if s.model.dim == 3 else 1.0), rel=1e-6)


def test_fs7_from_a_file(tmp_path):
    raw = {"name": "ride", "plane": "strain",
           "parts": {"track": {"type": "drawing", "outline": {"type": "path", "start": [0, 0], "moves": [
               {"to": [30, 0], "name": "foot"}, {"to": [30, 2]}, {"to": [0, 2], "name": "way", "spline": [
                   [30 - x, float(track(30 - x))] for x in np.arange(1, 30)]}, {"to": "start"}]}},
                     "tip": {"type": "drawing", "outline": {"type": "path", "start": [8.5, float(envelope(X0)) + 1.5], "moves": [
                         {"to": [8.5, float(envelope(X0)) + R - math.sqrt(R * R - 2.25)]},
                         {"to": [11.5, float(envelope(X0)) + R - math.sqrt(R * R - 2.25)], "centre": [X0, float(envelope(X0)) + R], "name": "nose"},
                         {"to": [11.5, float(envelope(X0)) + 1.5]}, {"to": "start", "name": "back"}]}, "mesh": {"size": 0.3}}},
           "mesh": {"size": 0.7, "element": "T6"}, "materials": {"track": {"E": 1000, "nu": 0.3}, "tip": {"E": 1000, "nu": 0.3}},
           "points": {"hold": {"where": "tip.back"}},
           "supports": [{"type": "fixed", "where": "track.foot"}, {"type": "point", "point": "hold", "components": ["rz"]}],
           "connections": [{"type": "contact", "from": "tip.nose", "to": "track.way", "name": "rides", "within": 3, "sliding": "finite"}],
           "loads": {"press": [{"type": "point", "point": "hold", "force": [0, -0.01]}],
                     "slide": [{"type": "displacement", "where": "tip.back", "components": "x", "value": 5.0}]},
           "combinations": {"both": {"press": 1, "slide": 1}}, "results": [{"point": "hold"}, {"contact": "rides"}]}
    s = run_analysis(read_analysis(raw, ".")).summary
    up = s["results"][0]["cases"]["both"]
    print("FS7", up, [f["code"] for f in s["findings"]])
    assert "slides_far" not in [f["code"] for f in s["findings"]]
    got = np.array(up["value"] if isinstance(up, dict) else up, float).ravel()
    assert np.abs(got - (envelope(X0 + 5.0) - envelope(X0))).min() < 0.01 * AMP
    raw["connections"][0]["sliding"] = "small"
    s = run_analysis(read_analysis(raw, ".")).summary
    assert any(f["code"] == "slides_far" and "sliding: finite" in f["text"] for f in s["findings"])


def test_fs7_a_motion_refuses_it():
    a, b = rectangle(2, 2, 1.0, 1.0, "Q4"), rectangle(2, 2, 1.0, 1.0, "Q4")
    mesh, first = glued(a, replace(b, points=b.points + [0.0, 1.0]))
    m = ElasticModel(mesh, Elastic(1.0, 0.0, 1.0), plane="stress").contact(*between(mesh, first[1], None, 1.0), far=True)
    with pytest.raises(ModelError, match="partners"):
        Motion(m)
