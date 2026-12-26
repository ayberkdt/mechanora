"""GA8: ellipses and splines in drawings (docs/foundations/prereg/GA8_curves.md)."""
from __future__ import annotations

import numpy as np
import pytest
from _studies import observe_order
from scipy.special import ellipe

from toporlogy.configuration import units
from toporlogy.configuration.drawings import read_outline
from toporlogy.core.curves import biarcs, ellipse_curve, spline_curve
from toporlogy.core.drawing import Curve, DrawingError, Outline, _curve, circle, ellipse, enclosed_area, path, polygon, side_distance, spline
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.recovery import adapt
from toporlogy.fem.mesh.solid import revolve
from toporlogy.fem.mesh.stuffing import tetrahedra
from toporlogy.solids import Extruded, Revolved

SHAPES = [(2.0, 1.0, 0.0), (1.0, 1.0, 20.0), (0.3, 3.0, 65.0)]


def directions(side):
    """First and last direction of every line and arc."""
    a = np.concatenate([p.at(1e-7) - p.at(0.0) for p in side.pieces])
    b = np.concatenate([p.at(1.0) - p.at(1.0 - 1e-7) for p in side.pieces])
    return a / np.linalg.norm(a, axis=1)[:, None], b / np.linalg.norm(b, axis=1)[:, None]


@pytest.mark.parametrize(("a", "b", "angle"), SHAPES)
def test_cu1_ellipse(a, b, angle):
    sides = ellipse((5.0, -3.0), a, b, angle, "rim")
    size = max(a, b)
    f = ellipse_curve((5.0, -3.0), a, b, np.radians(angle))[0]
    X = f(np.linspace(0.0, 2 * np.pi, 20001))
    assert np.min([side_distance(s, X) for s in sides], axis=0).max() < 1.1e-6 * size
    assert enclosed_area(sides) == pytest.approx(np.pi * a * b, rel=2e-6)
    length = 4.0 * size * ellipe(1.0 - (min(a, b) / size) ** 2)
    assert sum(s.length for s in sides) == pytest.approx(length, rel=2e-6)
    first, last = np.concatenate([directions(s)[0] for s in sides]), np.concatenate([directions(s)[1] for s in sides])
    assert np.abs(np.roll(first, -1, axis=0) - last).max() < 1e-5            # 1e-7 of an arc of at most 90°, and tol
    assert {s.name for s in sides} == {"rim"} and all(isinstance(s, Curve) or a == b for s in sides)


def test_cu2_order_of_the_distance():
    """Pieces of equal length: the distance falls with the third power."""
    curve = ellipse_curve((0.0, 0.0), 2.0, 1.0)
    X = curve[0](np.linspace(0.0, np.pi / 2, 20001))
    e = []
    for n in (12, 24, 48, 96):
        chain = biarcs(curve, np.linspace(0.0, np.pi / 2, n + 1), 1.0)
        assert len(chain.curvature) == 2 * n
        e.append(side_distance(_curve(chain, ""), X).max())
    order = -np.polyfit(np.log([12, 24, 48, 96]), np.log(e), 1)[0]
    assert order == pytest.approx(3.0, abs=0.2)
    observe_order([(1.0 / n, v) for n, v in zip((12, 24, 48, 96), e, strict=True)], formal_order=3, tolerance=0.2)


def test_cu3_splines():
    P = np.array([(0.0, 0.0), (1.0, 0.5), (2.0, 0.2), (2.5, 1.5), (4.0, 1.0)])
    s = spline(P, "s", start=(1.0, 0.0), end=(0.0, -2.0))[0]
    assert side_distance(s, P).max() < 1e-12 and s.a == tuple(P[0]) and s.b == tuple(P[-1])
    first, last = directions(s)
    assert np.abs(first[0] - [1, 0]).max() < 1e-5 and np.abs(last[-1] - [0, -1]).max() < 1e-5
    assert np.abs(first[1:] - last[:-1]).max() < 1e-5
    (f, _), u = spline_curve(P, (1.0, 0.0), (0.0, -2.0))
    assert side_distance(s, f(np.linspace(0, u[-1], 20001))).max() < 1.1e-6 * 4.0
    c = spline(P[:4], "c", closed=True)
    first, last = np.concatenate([directions(x)[0] for x in c]), np.concatenate([directions(x)[1] for x in c])
    assert np.abs(np.roll(first, -1, axis=0) - last).max() < 1e-5
    back = [x.reversed() for x in reversed(c)]
    assert enclosed_area(back) == pytest.approx(-enclosed_area(c), rel=1e-12)
    t = np.linspace(0, 1, 101)
    assert np.abs(c[0].at(t) - back[-1].at(1 - t)).max() < 1e-12
    line = spline([(0, 0), (1, 0), (3, 0)])[0]                                # three points on a line
    assert line.length == pytest.approx(3.0, rel=1e-12)


RING = [{"to": (3.25, 0), "name": "DC"}, {"to": (0, 2.75), "centre": (0, 0), "axes": (3.25, 2.75), "name": "BC"},
        {"to": (0, 1), "name": "AB"}, {"to": "start", "centre": (0, 0), "axes": (2, 1), "clockwise": True, "name": "AD"}]


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9"])
def test_cu4_meshes(element):
    o = Outline(path((2.0, 0.0), *RING))
    m = mesh_outline(o, 0.4, element)
    inner, outer = m.points[m.node_sets["AD"]], m.points[m.node_sets["BC"]]
    corners = np.unique(m.cells[:, :m.ref.n_vertices])
    on = np.isin(m.node_sets["AD"], corners) if element == "T3" else slice(None)
    assert np.abs(np.hypot(inner[on, 0] / 2, inner[on, 1]) - 1).max() < 2e-6
    assert np.abs(np.hypot(outer[:, 0] / 3.25, outer[:, 1] / 2.75) - 1).max() < 2e-6 or element == "T3"
    edges, arcs = len(m.facet_sets["BC"]), sum(len(s.pieces) for s in o.sides if s.name == "BC")
    n = 2 * int(np.ceil(4.72 / 0.76)) if element[0] == "Q" else int(np.ceil(4.72 / 0.4))   # length 4.72; may be halved
    assert n <= edges <= 1.6 * n and edges < arcs / 2                          # registered: a quarter of the arcs
    V = ElasticModel(m, Elastic(E=1.0, nu=0.3)).problem.geom.dV.sum()
    assert pytest.approx(np.pi / 4 * (3.25 * 2.75 - 2.0), rel=1e-2 if element in ("T3", "Q4") else 2e-4) == V
    small = mesh_outline(Outline(path((2e-3, 0.0), *[{**v, "to": v["to"] if v["to"] == "start" else tuple(1e-3 * np.array(v["to"])),
                                                       **({"axes": tuple(1e-3 * np.array(v["axes"]))} if "axes" in v else {})} for v in RING])), 0.4e-3, element)
    assert np.array_equal(m.cells, small.cells) and np.abs(m.points - 1e3 * small.points).max() < 1e-10


@pytest.mark.parametrize("ratio", [2.0, 0.5])
def test_cu5_elliptic_hole(ratio):
    """Inglis: 1 + 2 a/b at the end of the axis a across the load; plate of 40 times the hole."""
    w = 40.0 * max(ratio, 1.0)
    o = Outline(path((ratio, 0.0), {"to": (w, 0.0), "name": "low"}, {"to": (w, w), "name": "right"}, {"to": (0.0, w), "name": "top"},
                     {"to": (0.0, 1.0), "name": "left"}, {"to": "start", "centre": (0, 0), "axes": (ratio, 1.0), "clockwise": True, "name": "hole"}))
    r = adapt(lambda h: mesh_outline(o, h, "T6"), lambda m: ElasticModel(m, Elastic(E=1.0, nu=0.3)).fix("low", "y").fix("left", "x")
              .traction("top", [0.0, 1.0]), w / 5, 0.01, peak=0.003)
    assert r.reached and r.steps[-1].stress == pytest.approx(1.0 + 2.0 * ratio, rel=0.01)
    assert ratio < 1 or np.allclose(r.steps[-1].place, [ratio, 0.0], atol=0.02 * ratio)          # else it is flat there


def test_cu6_solids_and_sharp_tips():
    a, b, h = 2.0, 1.0, 0.5
    half = path((0.0, -b), {"to": (0.0, b), "centre": (0, 0), "axes": (a, b), "name": "skin"}, {"to": "start", "name": "axis"})
    spheroid = Revolved(Outline(half))
    v = np.random.default_rng(1).normal(size=(400, 3))
    q = v / np.sqrt((v[:, 0] ** 2 + v[:, 1] ** 2) / a ** 2 + v[:, 2] ** 2 / b ** 2)[:, None]      # on the spheroid
    assert np.abs(spheroid.sdf(q)).max() < 1e-5 and (spheroid.sdf(0.9 * q) < 0).all() and (spheroid.sdf(1.1 * q) > 0).all()
    m = tetrahedra(Extruded(Outline(ellipse((0, 0), a, b)), 0.0, h), 0.2, "T10")
    V = ElasticModel(m, Elastic(E=1.0, nu=0.3)).problem.geom.dV.sum()
    assert pytest.approx(np.pi * a * b * h, rel=2e-3) == V
    # wall of a nozzle: spline contour, revolved
    R = spline([(1.0, 0.0), (0.7, 0.6), (0.5, 1.0), (0.75, 1.6), (1.3, 2.6)], "inner")[0]
    wall = [(p[0] + 0.12, p[1]) for p in R.at(np.linspace(1, 0, 7))]
    nozzle = path(R.a, {"to": R.b, "spline": [(0.7, 0.6), (0.5, 1.0), (0.75, 1.6)], "name": "inner"}, {"to": wall[0], "name": "exit"},
                  {"to": wall[-1], "spline": wall[1:-1], "name": "outer"}, {"to": "start", "name": "inlet"})
    solid = revolve(mesh_outline(Outline(nozzle), 0.12, "T6"), 360.0, 16)
    assert {"inner", "outer", "exit", "inlet"} <= set(solid.facet_sets)
    # a lens: two arcs of ellipses that meet at 26 degrees, the refinement comes to an end
    axes = (np.sqrt(4.5), np.sqrt(0.64 / (1 - 1 / 4.5)))
    tip = path((-1.0, 0.0), {"to": (1.0, 0.0), "centre": (0, 0.8), "axes": axes}, {"to": "start", "centre": (0, -0.8), "axes": axes})
    lens = mesh_outline(Outline(tip), 0.05, "T6", layers=0.0)
    P = lens.points[lens.cells[:, :3]]
    e = np.sort(np.linalg.norm(P - np.roll(P, -1, axis=1), axis=2), axis=1)
    small = np.degrees(np.arccos((e[:, 1] ** 2 + e[:, 2] ** 2 - e[:, 0] ** 2) / (2 * e[:, 1] * e[:, 2])))
    tips = np.linalg.norm(P[:, :, None] - np.array([[-1.0, 0.0], [1.0, 0.0]]), axis=3).min(axis=(1, 2))
    assert small.min() > 12.0 and small[tips > 1.2 * 0.05].min() > 28.0 - 1.0     # corners of T6: before the sides bend


def test_cu7_files_and_refusals():
    errors, plain = [], {"holes": [], "inside": [], "marks": None, "region": "part"}
    cm = lambda v: v if v == "start" else [1e-2 * x for x in v]
    moves = [{k: cm(x) if k in ("to", "axes", "centre") else x for k, x in v.items()} for v in RING]
    slit = {"type": "ellipse", "centre": [0.018, 0.012], "semi_axes": [0.002, 0.001], "angle": 30, "name": "slit"}
    given = {**plain, "outline": {"type": "path", "start": ["20 mm", 0], "moves": moves}, "holes": [slit]}
    with units.use(units.UnitSystem.from_config({"length": "m", "force": "N"})):
        o = read_outline(given, "part", errors)
    assert not errors and o.area == pytest.approx(1e-4 * np.pi / 4 * (3.25 * 2.75 - 2) - np.pi * 2e-6, rel=1e-5)
    blob = read_outline({**plain, "outline": {"type": "spline", "points": [[0, 0], [2, 0], [2, 2], [0, 2]], "name": "skin"}}, "part", errors)
    assert not errors and 4.0 < blob.area < 8.0 and {s.name for s in blob.sides} == {"skin"}
    assert read_outline(given, "part", errors) is None and "units: section" in errors[0][1]       # a unit without a system
    for moves, match in (([{"to": (0, 2), "centre": (0, 0), "axes": (2, 1)}], "not on the ellipse"),
                         ([{"to": (0, 1), "axes": (2, 1)}], "'axes'"), ([{"to": (0, 1), "centre": (0, 0), "axes": (2, -1)}], "positive"),
                         ([{"to": (3, 0), "spline": [(2, 0)]}], "different from their neighbours"),
                         ([{"to": (3, 0), "leave": (1, 0)}], "'leave'"), ([{"to": (3, 0), "spline": [(2.5, 1)], "leave": (0, 0)}], "direction")):
        with pytest.raises(DrawingError, match=match):
            path((2.0, 0.0), *moves, {"to": (1, 5)}, {"to": "start"})
    for make, match in ((lambda: ellipse((0, 0), 1.0, 0.0), "semi-axes"), (lambda: spline([(0, 0), (1, 1)], closed=True), "three points"),
                        (lambda: spline([(0, 0), (1, 1), (0, 2)], closed=True, start=(1, 0)), "no directions")):
        with pytest.raises(DrawingError, match=match):
            make()
    with pytest.raises(ValueError, match="corner"):
        biarcs((lambda u: np.stack([u, np.abs(u - 0.3)], axis=1), lambda u: np.stack([np.ones_like(u), np.sign(u - 0.3)], axis=1)), [0.0, 1.0], 1e-9)
    crossing = Outline(ellipse((0, 0), 2, 1)).hole(circle((1.5, 0.0), 0.6))
    with pytest.raises(DrawingError, match="crosses"):
        crossing.check()
    assert polygon([(0, 0), (1, 0), (0, 1)])[0].sweep == 0.0


@pytest.mark.parametrize("element", ["T3", "T6", "Q9"])
def test_cu8_points_on_sides(element):
    """A named point on a line, an arc, a curve or where two arcs of a curve meet: the side is cut there."""
    o = Outline(polygon([(0, 0), (3, 0), (3, 2), (0, 2)], ["low", "right", "top", "left"], [0, 0.5, 0, 0]))
    o.hole(circle((1, 1), 0.4, "bore")).hole(ellipse((2.2, 1.2), 0.4, 0.2, 20, "slit"))
    slit = o.sides[-4:]
    at = {"line": (3, 0.9), "arc": (1 + 0.4 * np.cos(0.7), 1 + 0.4 * np.sin(0.7)), "corner": (0, 0), "quarter": (1.4, 1.0),
          "curve": slit[3].at(0.3)[0], "joint": slit[2].pieces[7].b, "inside": (0.3, 0.3)}
    for name, x in at.items():
        o.point(x, name)
    cut = o.cut_at_points()
    assert len(cut.sides) == len(o.sides) + 4 and cut.area == pytest.approx(o.area, rel=1e-13)
    assert sum(s.length for s in cut.sides) == pytest.approx(sum(s.length for s in o.sides), rel=1e-13)
    m = mesh_outline(o, 0.3, element)
    for name, x in at.items():
        assert (m.points[m.node_sets[name][0]] == np.asarray(x, float)).all(), name
    assert set(m.facet_sets) == {"low", "right", "top", "left", "bore", "slit"}
