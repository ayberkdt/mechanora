"""SH, RS, TL, MS — thin walls that turn far and yield, stresses before the loads, warmth at large displacements, measured shapes
(preregistration: docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md)."""
import json
import math
from dataclasses import replace

import numpy as np
import pytest
import yaml
from _calculix import CCX, bricks20, load_of
from scipy.special import ellipeinc, ellipkinc

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.drawing import Outline, circle
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.execution.analyse import analyse, describe, run_analysis
from toporlogy.fem.mesh.measured import Measured, beside
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Beyond, Course, PartHistory
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import extrude

ONCE = Course([0.0, 1.0], [0.0, 1.0])
E, NU = 210000.0, 0.3
K, G = E / 3 / (1 - 2 * NU), E / 2 / (1 + NU)
EXAMPLE = "examples/analysis/welded_panel.yaml"


def bent(cells, shape):
    """H8 cells of the unit cube, moved by ``shape(a, b, c)``."""
    m = box(*cells, 1.0, 1.0, 1.0, "H8")
    return replace(m, points=np.column_stack(shape(*m.points.T))), m.points


def picked(m, **sets):
    for name, on in sets.items():
        m.node_sets[name] = np.flatnonzero(on)
    return m


# ------------------------------------------------------------------------------------------- SH: thin cells in a history
def gutter(cells=(6, 4, 2)):
    """A curved wall, 2 thick."""
    return bent(cells, lambda a, b, c: ((40.0 + 2.0 * c) * np.sin(1.2 * a), 30.0 * b, (40.0 + 2.0 * c) * np.cos(1.2 * a)))[0]


def across(axis):
    """v × as a matrix."""
    v = np.asarray(axis, float) / np.linalg.norm(axis)
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def turn(angle, axis):
    X = across(axis)
    return np.eye(3) + math.sin(angle) * X + (1.0 - math.cos(angle)) * X @ X


@pytest.mark.parametrize("law", [None, FiniteJ2Hencky(K, G, 250.0, 1000.0)], ids=["elastic", "metal"])
def test_sh1_a_rigid_turn(law):
    m = gutter()
    p = PartHistory(ElasticModel(m, Elastic(E, NU), thin=True), law, large=True)
    axis, angle, times = [1.0, 2.0, -0.5], math.radians(100.0), np.linspace(0.0, 1.0, 51)
    Q, V = turn(angle, axis), across(axis)
    u = m.points @ (Q - np.eye(3)).T + [30.0, -20.0, 5.0]
    f = np.abs(p.hp.linearize(u.ravel(), TimeStep(0.0, 1.0))[0]).max() / (E * 2.0)
    out = []
    for q in (np.eye(3), Q):
        a = ElasticModel(m, Elastic(E, NU), thin=True).fix("left")
        if q is Q:                                                     # sin φ V + (1 − cos φ) V² is a turn at every step, φ (Q − I) is none
            a = ElasticModel(m, Elastic(E, NU), thin=True).fix("left", value=lambda x: x @ V.T, case="sine").fix(
                "left", value=lambda x: x @ (V @ V).T, case="cosine")
        a.traction("right", q @ np.array([0.0, 4.0, 12.0]) * (1.0 if law is None else 0.33), case="F")                # it carries 0.37
        turned = {"sine": Course(times, np.sin(angle * times)), "cosine": Course(times, 1.0 - np.cos(angle * times))} if q is Q else {}
        p, courses = PartHistory(a, law, large=True), {**turned, "F": Course([1, 2], [0, 1])}
        p.run(courses, 0.02 if turned else 1.0, {"turned": 1.0})
        s = p.run(courses, 0.1, {"end": 2.0})                                                      # the same steps for both
        out.append((s.displacement("end") + m.points) @ q)
        plastic = s.log[-1]["plastic strain"]
    way = np.abs(out[0] - m.points).max()
    print("SH1", f, "way", way, "difference", np.abs(out[1] - out[0]).max() / way, "plastic", plastic)
    assert f < 1e-10 and way > 1.0 and (law is None or plastic > 1e-3)
    assert np.abs(out[1] - out[0]).max() < 1e-6 * way


def test_sh1b_after_a_lost_secant_the_steps_begin_with_the_tangent(monkeypatch):
    """31 December 2026. The secant of a wall that turns stretches it: the iteration from there took 25 rounds and failed, in each of the 50 steps of SH1 with metal,
    before the tangent found the state in three. What failed once is tried last from then on, also after a restart; where the secant is good, nothing changes."""
    from toporlogy.fem.mesh import history
    found, plain = [], history.newton

    def newton(*args, **more):
        out = plain(*args, **more)
        found.append((out.converged, out.record.iterations))
        return out
    monkeypatch.setattr(history, "newton", newton)
    axis, angle, times = [1.0, 2.0, -0.5], math.radians(100.0), np.linspace(0.0, 1.0, 51)
    V = across(axis)
    turned = {"sine": Course(times, np.sin(angle * times)), "cosine": Course(times, 1.0 - np.cos(angle * times))}

    def part(law):
        a = ElasticModel(gutter(), Elastic(E, NU), thin=True).fix("left", value=lambda x: x @ V.T, case="sine").fix("left", value=lambda x: x @ (V @ V).T, case="cosine")
        return PartHistory(a, law, large=True)
    metal = FiniteJ2Hencky(K, G, 250.0, 1000.0)
    p = part(metal)
    s = p.run(turned, 0.02, {"half": 0.06})
    kept = p.checkpoint()
    s = p.run(turned, 0.02, {"end": 0.1})
    print("SH1b metal", [(q["start"], q["iterations"]) for q in s.log], found)
    assert [q["start"] for q in s.log] == ["tangent"] * 5 and [ok for ok, _ in found] == [True, False, True, True, True, True]
    assert max(n for ok, n in found if ok) <= 4
    found.clear()
    again = part(metal).restore(kept).run(turned, 0.02, {"end": 0.1})
    assert [ok for ok, _ in found] == [True, True] and np.array_equal(again.displacement("end"), s.displacement("end"))
    found.clear()
    s = part(None).run(turned, 0.02, {"end": 0.1})
    print("     elastic", [(q["start"], q["iterations"]) for q in s.log], found)
    assert [q["start"] for q in s.log] == ["tangent"] + ["secant"] * 4 and all(ok for ok, _ in found)


@pytest.mark.parametrize("name", ["elastic, large", "metal, large", "metal, small"])
def test_sh2_the_tangent(name):
    m = gutter((3, 2, 2))
    large = "large" in name
    law = None if "elastic" in name else FiniteJ2Hencky(K, G, 250.0, 1000.0) if large else PhysicalJ2(K, G, 250.0, 1000.0)
    p = PartHistory(ElasticModel(m, Elastic(E, NU), thin=True), law, large=large)
    rng = np.random.default_rng(2)
    X = m.points / 40.0
    u = 0.2 * np.column_stack([X[:, 1] * X[:, 2], X[:, 0] ** 2, X[:, 0] * X[:, 1]]) + 1e-3 * rng.standard_normal(X.shape)
    if large:
        u = u + (m.points + u) @ (turn(0.8, [1, 1, 0]) - np.eye(3)).T
    c = p.hp.tangent_check(u.ravel(), TimeStep(0.0, 1.0))
    r = p.hp._evaluate(u.ravel(), TimeStep(0.0, 1.0))
    flowed = 0.0 if law is None else float(r.trial_state["alpha" if "alpha" in r.trial_state else "p"].max())
    print("SH2", name, c, "plastic", flowed)
    assert c.best < 1e-6 and c.asymmetry < 1e-10 and (law is None or flowed > 1e-4)


def test_sh3_small_displacements():
    a = ElasticModel(gutter(), Elastic(E, NU), thin=True).fix("left").traction("right", [0.0, 2.0, 3.0], case="F")
    one, two = a.solve(), PartHistory(a, large=False).run({"F": ONCE}, 1.0, {"end": 1.0})
    u = one.displacement("F")
    assert np.abs(two.displacement("end") - u).max() < 1e-9 * np.abs(u).max()
    assert np.abs(two.stress("end") - one.stress("F")).max() < 1e-8 * np.abs(one.stress("F")).max()
    assert two.energy("end") == pytest.approx(one.energy("F"), rel=1e-9)


def elastica(alpha):
    """Ways of the end of a cantilever, over its length, under an end force α EI/L² that keeps its direction (Bisshopp and Drucker
    1945): along the undeformed bar and across it."""
    def left(k):
        return ellipkinc(math.pi / 2, k * k) - ellipkinc(math.asin(1.0 / (k * math.sqrt(2.0))), k * k) - math.sqrt(alpha)
    lo, hi = math.sqrt(0.5) + 1e-14, 1.0 - 1e-14
    for _ in range(200):
        k = 0.5 * (lo + hi)
        lo, hi = (k, hi) if left(k) < 0.0 else (lo, k)
    phi = math.asin(1.0 / (k * math.sqrt(2.0)))
    return 1.0 - math.sqrt(2.0 * (2.0 * k * k - 1.0)) / math.sqrt(alpha), 1.0 - 2.0 / math.sqrt(alpha) * (
        ellipeinc(math.pi / 2, k * k) - ellipeinc(phi, k * k))


SZE_2A = {1.0: (0.563, 3.015), 2.0: (1.604, 4.933), 4.0: (3.286, 6.698)}


def test_sh4_a_cantilever():
    """L 10, b 1, h 0.1, E 1.2e6: EI/L² = 1."""
    m = box(16, 1, 1, 10.0, 1.0, 0.1, "H8")
    a = ElasticModel(m, Elastic(1.2e6, 0.0), thin=True).fix("left").traction("right", [0.0, 0.0, 40.0], case="F")
    s = PartHistory(a, large=True).run({"F": ONCE}, 0.125, {f"{4 * t:g}": t for t in (0.25, 0.5, 1.0)})
    for load, table in SZE_2A.items():
        u = s.displacement(f"{load:g}")[a.nodes("right")].mean(axis=0)
        got, closed = np.array([-u[0], u[2]]), 10.0 * np.array(elastica(load))
        print("SH4", load, got, "elastica", closed, "table", table)
        assert got == pytest.approx(closed, rel=0.01) and got == pytest.approx(table, rel=0.01)
    print("iterations", [q["iterations"] for q in s.log])


def test_sh5_a_slit_ring():
    """Radii 6 and 10, 0.03 thick, one edge of the slit clamped, the other pulled by 0.8 for each unit of length."""
    m, _ = bent((6, 40, 1), lambda a, b, c: ((6 + 4 * a) * np.cos(2 * math.pi * b * (1 - 1e-9)), (6 + 4 * a) * np.sin(2 * math.pi * b * (1 - 1e-9)),
                                             0.03 * (c - 0.5)))
    a = ElasticModel(m, Elastic(21e6, 0.0), thin=True).fix("bottom").traction("top", [0.0, 0.0, 0.8 / 0.03], case="F")
    s = PartHistory(a, large=True).run({"F": ONCE}, 0.05, {"0.2": 0.2, "0.5": 0.5, "1": 1.0}, smallest=1e-5)
    end = a.nodes("top")
    r = np.hypot(*m.points[end, :2].T)
    for name, table in {"0.2": (6.725, 9.160), "0.5": (10.468, 13.768), "1": (13.891, 17.528)}.items():
        w = s.displacement(name)[end, 2]
        got = [w[r < 6.001].mean(), w[r > 9.999].mean()]
        print("SH5", name, got, "table", table)
        assert got == pytest.approx(table, rel=0.03)


def test_sh6_a_hemisphere():
    """R 10, h 0.04, a hole of 18° at the pole, pulled apart and pressed together at its equator by 400 (a quarter)."""
    def shape(a, b, c):
        R, th, ph = 10 + 0.04 * (c - 0.5), math.pi / 2 * a, math.radians(72.0) * b
        return R * np.cos(ph) * np.cos(th), R * np.cos(ph) * np.sin(th), R * np.sin(ph)
    m, at = bent((16, 16, 1), shape)
    picked(m, A=(at[:, 0] < 1e-9) & (at[:, 1] < 1e-9), B=(at[:, 0] > 1 - 1e-9) & (at[:, 1] < 1e-9), one=(at < 1e-9).all(axis=1))
    a = ElasticModel(m, Elastic(6.825e7, 0.3), thin=True).fix("left", "y").fix("right", "x").fix("one", "z")
    a.force("A", [200.0, 0.0, 0.0], case="F").force("B", [0.0, -200.0, 0.0], case="F")
    s = PartHistory(a, large=True).run({"F": ONCE}, 0.1, {"0.2": 0.2, "0.5": 0.5, "1": 1.0}, smallest=1e-5)
    for name, table in {"0.2": (2.321, 3.261), "0.5": (3.406, 5.902), "1": (4.067, 8.178)}.items():
        u = s.displacement(name)
        got = [u[m.node_sets["A"], 0].mean(), -u[m.node_sets["B"], 1].mean()]
        print("SH6", name, got, "table", table)
        assert got == pytest.approx(table, rel=0.05)


def roof(h, cells=(8, 8, 2), whole=False, off=0.0):
    """Radius 2540, angle 0.1 to either side, 508 long, hinged along its straight edges (the middle of the wall there), 3000 at its
    middle; a quarter or the whole. ``off``: a way sin(2π a) that is not symmetric, over the thickness."""
    R, L, more = 2540.0, 254.0, 2 if whole else 1

    def shape(a, b, c):
        th, y = (0.2 * (a - 0.5), 2 * L * (b - 0.5)) if whole else (0.1 * a, L * b)
        r = R + h * (c - 0.5) + (off * h * np.sin(2 * math.pi * (a - 0.5)) * np.cos(math.pi * (b - 0.5)) if whole else 0.0)
        return r * np.sin(th), y, r * np.cos(th) - R
    m, at = bent(cells, shape)
    middle = np.abs(at[:, 2] - 0.5) < 1e-9
    load = (np.abs(at[:, :2] - (0.5 if whole else 0.0)) < 1e-9).all(axis=1) & middle
    picked(m, hinge=middle & ((at[:, 0] > 1 - 1e-9) | (whole & (at[:, 0] < 1e-9))), mid=load)
    a = ElasticModel(m, Elastic(3102.75, 0.3), thin=True).fix("hinge").force("mid", [0.0, 0.0, -3000.0 * more ** 2 / 4], case="P")
    return a if whole else a.fix("left", "x").fix("bottom", "y")


_PATHS = {}


def path_of(h, cells=(8, 8, 2), whole=False, off=0.0, to=30.0, points=40):
    """The path of a roof: its :class:`Path` and (way of the middle, factor) of its points."""
    key = h, cells, whole, off, to, points
    if key not in _PATHS:
        a = roof(h, cells, whole, off)
        p = PartHistory(a, large=True)
        keep = []

        def say(_):
            keep.append((-p.hp.u.reshape(-1, 3)[a.mesh.node_sets["mid"][0], 2], p.courses[0](p.t)))
        s = p.run({"P": ONCE}, 0.05, {"end": 0.1}, beyond=Beyond("P", to, points), say=say)
        _PATHS[key] = s.beyond, np.array(keep), s
        print("roof", key, s.beyond, "iterations", sum(q["iterations"] for q in s.log), "in", len(s.log), "steps")
    return _PATHS[key]


@pytest.mark.parametrize(("h", "cells", "table"), [(12.7, (8, 8, 2), (0.7421, 0.1729)), (6.35, (12, 12, 2), (0.1953, -0.1288))])
def test_sh7_hinged_roofs(h, cells, table):
    """Over the largest load and, for the thin one, back in displacement too."""
    b, w, _ = path_of(h, cells, points=40 if h > 10 else 50)
    i = int(np.argmax(w[:, 1] >= b.limit * (1 - 1e-12)))
    after = w[i:]
    j = i + int(np.argmin(after[:, 1]))
    print("SH7", h, "largest", w[i], "lowest", w[j], "table", table, "farthest before it goes back", w[:j + 1, 0].max())
    assert b.limit == pytest.approx(table[0], rel=0.05)
    assert abs(w[j, 1] - table[1]) < 0.05 * table[0]
    if h < 10:
        assert (np.diff(w[:, 0]) < 0.0).any()                                                                # it snaps back
    else:
        fine = path_of(h, cells, points=80)[0]
        assert fine.limit == pytest.approx(b.limit, rel=2e-3)


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_sh8_a_roof_in_calculix(tmp_path):
    h, R, L = 12.7, 2540.0, 254.0
    X, el, at = bricks20((8, 8, 2), lambda a, b, c: ((R + h * (c - 0.5)) * np.sin(0.1 * a), L * b, (R + h * (c - 0.5)) * np.cos(0.1 * a) - R))
    middle = np.abs(at[:, 2] - 0.5) < 1e-9
    sets = {"HINGE": middle & (at[:, 0] > 1 - 1e-9), "XZERO": at[:, 0] < 1e-9, "YZERO": at[:, 1] < 1e-9, "MID": middle & (at[:, :2] < 1e-9).all(axis=1)}
    f = load_of(tmp_path, X, el, sets, ["*ELASTIC", "3102.75, 0.3"], ["HINGE, 1, 3", "XZERO, 1, 1", "YZERO, 2, 2"], ("MID", 3, -15.0), 50)
    there = np.column_stack([np.linspace(0.3, 15.0, 50), -4.0 * f / 3000.0])
    _, w, _ = path_of(h)
    first = w[:int(np.argmax(w[:, 0] > 15.5)) + 1]
    mine = np.interp(there[:, 0], np.concatenate([[0.0], first[:, 0]]), np.concatenate([[0.0], first[:, 1]]))
    off = np.abs(mine - there[:, 1]).max() / there[:, 1].max()
    print("SH8 largest", there[:, 1].max(), mine.max(), "largest difference over it", off)
    assert off < 0.02


def test_sh9_another_path_is_named():
    """The quarter of a roof knows symmetric shapes only. The whole one turns aside before its largest load, and says so."""
    b = path_of(6.35, whole=True, to=20.0)[0]
    c = path_of(6.35, whole=True, off=0.01, to=20.0)[0]
    print("SH9 symmetric", b.limit, "another path between", b.branch, "with 1 % of the thickness", c.limit)
    assert b.branch is not None and max(b.branch) < b.limit
    assert c.limit < b.limit and c.limit == pytest.approx(np.mean(b.branch), rel=0.05)


@pytest.mark.parametrize(("through", "wanted", "within"), [(1, 1.155, 0.03), (2, 1.0, 0.02), (4, 1.0, 0.02)])
def test_sh10_the_plastic_moment(through, wanted, within):
    """A strip in plane strain whose end turns: the moment of a metal without hardening, over (2/√3) Y t²/4."""
    t, Y, L = 2.0, 250.0, 40.0
    m = box(8, 1, through, L, 5.0, t, "H8")
    a = ElasticModel(m, Elastic(E, NU), thin=True).fix("left", "x").fix("bottom", "y").fix("top", "y").fix(lambda x: (np.abs(x[:, 0]) < 1e-9) & (
        np.abs(x[:, 2]) < 1e-9), "z")
    angle = 30.0 * Y / E * L / (t / 2)
    a.fix("right", "x", lambda x: -angle * (x[:, 2:] - t / 2), case="turn")
    s = PartHistory(a, PhysicalJ2(K, G, Y, 0.0)).run({"turn": ONCE}, 0.05, {"end": 1.0})
    M = abs(s.reaction("right", "end", about=[L, 2.5, t / 2])[1][1]) / 5.0
    out = M / (2.0 / math.sqrt(3.0) * Y * t * t / 4.0)
    print("SH10", through, out)
    assert abs(out - wanted) < within


A, T = 250.0, 10.0


def panel(w0, cells=(8, 8, 2), residual=None, law=(250.0, 1000.0), end=-1.5):
    """A quarter of a plate 500 × 500 × 10 with a cosine of ``w0``, held across at the middle of its edges, pressed along x."""
    m, at = bent(cells, lambda a, b, c: (A * a, A * b, T * (c - 0.5) + w0 * np.cos(math.pi / 2 * a) * np.cos(math.pi / 2 * b)))
    middle = np.abs(at[:, 2] - 0.5) < 1e-9
    picked(m, end=middle & (at[:, 0] > 1 - 1e-9), side=middle & (at[:, 1] > 1 - 1e-9))
    a = ElasticModel(m, Elastic(E, NU), thin=True).fix("left", "x").fix("bottom", "y").fix("end", "z").fix("side", "z").fix("right", "x", end, case="push")
    return PartHistory(a, None if law is None else FiniteJ2Hencky(K, G, *law), large=True, residual=residual)


def pushed(s):
    """−F/A of the pushed end after every step."""
    return np.array([-q["reactions"]["right"][0] / (A * T) for q in s.log])


def test_sh11_panels_that_are_less_and_less_flat():
    most = [pushed(panel(k * T, (6, 6, 2), end=-1.0).run({"push": ONCE}, 0.1, {"end": 1.0})).max() for k in (0.02, 0.1, 0.4, 0.8)]
    print("SH11", most)
    assert (np.diff(most) < 0.0).all()


# ------------------------------------------------------------------------------------------- RS: stresses before the loads
def along(f):
    """Residual stresses along x that depend on y."""
    def of(x, cells):
        out = np.zeros((*x.shape[:2], 6))
        out[..., 0] = f(x[..., 1])
        return out
    return of


@pytest.mark.parametrize("large", [False, True])
def test_rs1_a_field_in_balance_stays(large):
    m = rectangle(12, 6, 200.0, 40.0, "Q9", origin=(0.0, -20.0))
    a = ElasticModel(m, Elastic(E, NU)).fix("left", "x").fix("right", "x").fix(lambda x: np.hypot(x[:, 0], x[:, 1]) < 1e-9, "y")
    given = along(lambda y: 200.0 * (1.0 - 3.0 * (y / 20.0) ** 2))
    p = PartHistory(a, large=large, residual=given)
    s = p.run({"load": 0.0}, 1.0, {"end": 1.0})
    x = p.hp.geom.x
    off = np.abs(s.stress("end")[..., 0] - given(x, None)[..., 0]).max() / 200.0
    print("RS1", large, off, s.settled)
    assert off < 1e-9 and s.settled.changed < 1e-9 and s.settled.given == pytest.approx(s.settled.left, rel=1e-9)


def test_rs2_what_a_free_strip_keeps():
    m = rectangle(40, 6, 400.0, 40.0, "Q9", origin=(-200.0, -20.0))
    a = ElasticModel(m, Elastic(E, NU))
    for name, comp in ((0.0, "all"), (200.0, "y")):
        a.fix(lambda x, c=name: np.hypot(x[:, 0] - c, x[:, 1]) < 1e-9, comp)
    s = PartHistory(a, residual=along(lambda y: 100.0 * (0.3 + 0.5 * y / 20.0 + (y / 20.0) ** 2 - 1.0 / 3.0))).run({"load": 0.0}, 1.0, {"end": 1.0})
    x = s.part.hp.geom.x
    near = np.abs(x[..., 0]) < 40.0
    off = np.abs(s.stress("end")[..., 0] - 100.0 * ((x[..., 1] / 20.0) ** 2 - 1.0 / 3.0))[near].max() / 100.0
    print("RS2", off, s.settled)
    assert off < 1e-3 and s.settled.changed > 0.3


def test_rs3_first_yield_and_collapse():
    """Two bars with stresses ± s and no hardening: the first yields at Y − s, both together carry Y as ever."""
    Y, given = 250.0, 90.0
    m = rectangle(4, 2, 40.0, 20.0, "Q9", origin=(0.0, -10.0))

    def model():
        return ElasticModel(m, Elastic(E, 0.0)).fix("left", "x").fix(lambda x: np.hypot(x[:, 0], x[:, 1]) < 1e-9, "y")
    field = along(lambda y: np.where(y > 0.0, given, -given))
    law = PhysicalJ2(E / 3, E / 2, Y, 0.0)
    a = model().fix("right", "x", 40.0 * (Y - given) / E, case="pull")
    s = PartHistory(a, law, residual=field).run({"pull": Course([0, 1], [0, 1.001])}, 0.25, {"before": 1.0 / 1.001 * 0.9999, "after": 1.0})
    assert s.plastic_strain("before").max() == 0.0 and s.plastic_strain("after").max() > 0.0
    a = model().fix("right", "x", 40.0 * 5.0 * Y / E, case="pull")
    s = PartHistory(a, law, residual=field).run({"pull": ONCE}, 0.1, {"end": 1.0})
    print("RS3", s.reaction("right", "end")[0][0] / (20.0 * Y), s.settled)
    assert s.reaction("right", "end")[0][0] == pytest.approx(20.0 * Y, rel=1e-6)


WELD = along(lambda y: np.where(y > A - 60.0, 60.0, -60.0 * 60.0 / (A - 60.0)))


def test_rs4_energy_and_going_on():
    s = panel(2.0, (4, 4, 2), WELD).run({"push": ONCE}, 0.05, {"half": 0.5, "end": 1.0})
    print("RS4 energy", s.imbalance("half"), s.imbalance("end"), s.settled)
    assert max(s.imbalance("half"), s.imbalance("end")) < 5e-3 and s.log[-1]["plastic strain"] > 1e-3
    p = panel(2.0, (4, 4, 2), WELD)
    p.run({"push": ONCE}, 0.05, {"half": 0.5})
    q = panel(2.0, (4, 4, 2), WELD).restore({k: np.array(v) for k, v in p.checkpoint().items()})
    t = q.run({"push": ONCE}, 0.05, {"end": 1.0})
    assert t.settled == s.settled
    assert np.abs(t.displacement("end") - s.displacement("end")).max() < 1e-12 * np.abs(s.displacement("end")).max()


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_rs5_a_welded_panel_in_calculix(tmp_path):
    """CalculiX 2.21 counts the stresses of its deck twice if the material has a plastic law (see the preregistration): it gets half
    of them, and the elastic deck with all of them shows that this is the same field."""
    X, el, at = bricks20((8, 8, 2), lambda a, b, c: (A * a, A * b, T * (c - 0.5) + 2.0 * np.cos(math.pi / 2 * a) * np.cos(math.pi / 2 * b)))
    middle = np.abs(at[:, 2] - 0.5) < 1e-9
    sets = {"XZERO": at[:, 0] < 1e-9, "YZERO": at[:, 1] < 1e-9, "EDGE": middle & ((at[:, 0] > 1 - 1e-9) | (at[:, 1] > 1 - 1e-9)), "MOVED": at[:, 0] > 1 - 1e-9}
    elastic, held, most = ["*ELASTIC", f"{E}, {NU}"], ["XZERO, 1, 1", "YZERO, 2, 2", "EDGE, 3, 3"], {}

    def run(name, material, share, steps):
        (tmp_path / name).mkdir()
        field = (lambda x: share * np.where(x[:, 1] > A - 60.0, 60.0, -60.0 * 60.0 / (A - 60.0))) if share else None
        return -load_of(tmp_path / name, X, el, sets, material, held, ("MOVED", 1, -1.5 if steps > 2 else -1e-9), steps, field) / (A * T)
    metal = [*elastic, "*PLASTIC", "250., 0.", "1250., 1."]
    before = {"elastic": run("elastic", elastic, 1.0, 1)[0], "metal, all": run("all", metal, 1.0, 1)[0]}
    half, flat = run("half", metal, 0.5, 60), run("none", metal, 0.0, 60)
    mine = panel(2.0, residual=WELD).run({"push": ONCE}, 0.03, {"end": 1.0})
    bare = panel(2.0).run({"push": ONCE}, 0.03, {"end": 1.0})
    most = {"welded": (pushed(mine).max(), half.max()), "without": (pushed(bare).max(), flat.max())}
    print("RS5 before the loads", pushed(mine)[0], half[0], before, "largest", most)
    assert abs(half[0] - before["elastic"]) < 0.05 and abs(before["metal, all"] - 2.0 * before["elastic"]) < 0.05
    assert abs(pushed(mine)[0] - before["elastic"]) < 0.05
    for a, b in most.values():
        assert a == pytest.approx(b, rel=0.01)


def test_rs6_what_it_refuses():
    m = rectangle(4, 2, 40.0, 20.0, "Q9")
    a = ElasticModel(m, Elastic(E, NU)).fix("left")

    def shear(x, cells):
        out = np.zeros((*x.shape[:2], 6))
        out[..., 3] = 1.0
        return out
    with pytest.raises(ModelError, match="no stresses yz"):
        PartHistory(a, residual=shear)
    with pytest.raises(ModelError, match="six finite numbers"):
        PartHistory(a, residual=lambda x, cells: x)


# --------------------------------------------------------------------------------------- TL: warmth at large displacements
@pytest.mark.parametrize("what", ["H8", "thin", "T10", "plane stress", "metal"])
def test_tl1_free_expansion(what):
    m = rectangle(3, 2, 30.0, 20.0, "Q9") if what == "plane stress" else box(3, 2, 2, 30.0, 20.0, 4.0, "T10" if what == "T10" else "H8")
    a = ElasticModel(m, Elastic(E, NU, alpha=1e-5), thin=what == "thin")
    for side, comp in (("left", "x"), ("bottom", "y"), ("back", "z"))[:m.dim]:
        a.fix(side, comp)
    a.temperature(1000.0, case="hot")
    s = PartHistory(a, FiniteJ2Hencky(K, G, 250.0, 1000.0) if what == "metal" else None, large=True).run({"hot": ONCE}, 0.5, {"end": 1.0})
    print("TL1", what, np.abs(s.stress("end")).max() / E)
    assert np.abs(s.stress("end")).max() < 1e-12 * E
    assert np.abs(s.displacement("end") - 0.01 * m.points).max() < 1e-12 * 30.0


def test_tl2_a_heated_strut():
    """Between walls that hold the middle of its ends: α ΔT = π² (a² − a0²)/(4 L²) + (π r/L)² (1 − a0/a)."""
    L, t, a0 = 100.0, 1.0, 0.1
    m, at = bent((40, 1, 2), lambda a, b, c: (L * a, 2.0 * b, t * (c - 0.5) + a0 * np.sin(math.pi * a)))
    middle = np.abs(at[:, 2] - 0.5) < 1e-9
    picked(m, ends=middle & ((at[:, 0] < 1e-9) | (at[:, 0] > 1 - 1e-9)), mid=middle & (np.abs(at[:, 0] - 0.5) < 1e-9))
    alpha = 1e-5
    slowly = Course([0.0, 1.0, 1.9], [0.0, 0.1, 1.0])                       # it turns aside at 8 K; a step over that may end on either side
    s = PartHistory(ElasticModel(m, Elastic(E, 0.0, alpha=alpha), thin=True).fix("ends").temperature(300.0, case="hot"), large=True).run(
        {"hot": slowly}, 0.05, {f"{k}": 0.9 + 0.1 * k for k in range(1, 11)})
    for k in range(1, 11):
        a = a0 + s.displacement(f"{k}")[m.node_sets["mid"], 2].mean()
        need = (math.pi ** 2 * (a * a - a0 * a0) / (4 * L * L) + (math.pi / L) ** 2 * t * t / 12.0 * (1.0 - a0 / a)) / alpha
        print("TL2", 30.0 * k, "a", a, "warmth for it", need)
        lo, hi = a0, 10.0
        for _ in range(100):
            z = 0.5 * (lo + hi)
            q = (math.pi ** 2 * (z * z - a0 * a0) / (4 * L * L) + (math.pi / L) ** 2 * t * t / 12.0 * (1.0 - a0 / z)) / alpha
            lo, hi = (z, hi) if q < 30.0 * k else (lo, z)
        assert a == pytest.approx(z, rel=0.02)
    assert a > 3.0 * t


# --------------------------------------------------------------------------------------------------- MS: measured fields
def test_ms1_between_the_points():
    rng = np.random.default_rng(4)
    P = rng.random((400, 3)) * [100.0, 60.0, 20.0]
    line = np.column_stack([P @ [0.3, -0.2, 1.0] + 5.0, P @ [1.0, 2.0, 3.0]])
    x = 10.0 + rng.random((300, 3)) * [80.0, 40.0, 5.0]
    v = Measured(P, line).at(x)
    assert np.abs(v.values - np.column_stack([x @ [0.3, -0.2, 1.0] + 5.0, x @ [1.0, 2.0, 3.0]])).max() < 1e-9 * 500.0
    a, b = (q.ravel() for q in np.meshgrid(np.linspace(0, 1, 21), np.linspace(0, 1, 21)))
    s, t = rng.random((2, 500))
    c = 0.02 * (rng.random(500) - 0.5)

    def wave(a, b):
        return (np.sin(2 * math.pi * a) * np.cos(math.pi * b))[:, None]

    def tube(a, b, r=1.0):
        return np.column_stack([r * np.cos(1.5 * a), r * np.sin(1.5 * a), 2.0 * b])
    plane = Measured(np.column_stack([a, b, 0 * a]), wave(a, b), True).at(np.column_stack([s, t, c])).values
    round_ = Measured(tube(a, b), wave(a, b), True).at(tube(s, t, 1.0 + c)).values
    g = np.linspace(0, 1, 21)
    bow = Measured(g[:, None], np.sin(2 * math.pi * g)).at(s[:, None]).values
    off = [np.abs(plane - wave(s, t)).max(), np.abs(round_ - wave(s, t)).max(), np.abs(bow[:, 0] - np.sin(2 * math.pi * s)).max()]
    print("MS1", off)
    assert max(off) < 0.01
    far = Measured(np.column_stack([a, b, 0 * a]), wave(a, b), True).at([[0.5, 0.5, 0.3], [0.5, 1.4, 0.0], [1.02, 0.5, 0.0]])
    assert far.beyond.tolist() == [False, True, False] and far.values[1, 0] == pytest.approx(wave(np.array([0.5]), np.array([1.0]))[0, 0], abs=1e-12)
    assert Measured([[0.0, 0.0]], [3.0]).at([[5.0, 5.0]]).values[0, 0] == 3.0
    assert Measured([[0.0], [0.0], [1.0]], [1.0, 3.0, 4.0]).at([[0.5]]).values[0, 0] == pytest.approx(3.0)            # the mean of two


def test_ms2_a_scan():
    rng = np.random.default_rng(5)
    m = mesh_outline(Outline(circle((0.0, 0.0), 50.0, "rim")), 8.0, "T6")
    a = rng.random(400) * 2 * math.pi
    d = 0.5 * np.cos(3 * a)
    x, n, h = beside(m, m.facet_sets["rim"], np.column_stack([(50 + d) * np.cos(a), (50 + d) * np.sin(a)]))
    print("MS2 circle", np.abs(h - d).max() / 0.5)
    assert np.abs(h - d).max() < 1e-3 * 0.5 and np.abs(n - np.column_stack([np.cos(a), np.sin(a)])).max() < 5e-3
    q = rectangle(24, 2, 1.0, 1.0, "T6")
    q = replace(q, points=np.column_stack([(50 + 4 * q.points[:, 1]) * np.sin(1.5 * q.points[:, 0]), (50 + 4 * q.points[:, 1]) * np.cos(1.5 * q.points[:, 0])]))
    solid = extrude(q, 40.0, 5)
    a, z = 0.05 + 1.4 * rng.random(400), 40.0 * rng.random(400)
    d = 0.3 * np.cos(4 * a) * np.sin(math.pi * z / 40)
    _, n, h = beside(solid, solid.facet_sets["top"], np.column_stack([(54 + d) * np.sin(a), (54 + d) * np.cos(a), z]))
    print("MS2 cylinder", np.abs(h - d).max() / 0.3)
    assert np.abs(h - d).max() < 1e-3 * 0.3


PLATE = """
units: {length: mm, force: N}
part: {type: extruded, outline: {type: rectangle, lo: [0, 0], hi: [100, 60]}, height: 2, n: 1}
mesh: {size: 12, element: H8, thin: true}
material: {E: 210 GPa, nu: 0.3}
supports: [{type: fixed, where: left}]
loads: {push: [{type: traction, where: right, value: [-1 MPa, 0, 0]}]}
history: {step: 1, report: {end: 1}, large: true}
"""


def test_ms3_three_kinds_of_tables(tmp_path):
    a, b = (q.ravel() for q in np.meshgrid(np.linspace(0, 100, 21), np.linspace(0, 60, 13)))
    w = 0.6 * np.sin(math.pi * a / 100) * np.cos(math.pi * b / 60)
    tables = {"ways.csv": ("x,y,z,dz", [a, b, 0 * a + 2.0, w]), "normal.csv": ("x;y;z;n", [a, b, 0 * a + 2.0, w]), "scan.csv": ("x,y,z", [a, b, 2.0 + w])}
    X = {}
    for name, (head, columns) in tables.items():
        (tmp_path / name).write_text(head + "\n" + "\n".join((";" if ";" in head else ",").join(
            f"{v:.9g}".replace(".", ",") if ";" in head else f"{v:.9g}" for v in row) for row in zip(*columns, strict=True)) + "\n")
        (tmp_path / "a.yaml").write_text(PLATE + f"imperfection: [{{file: {name}{'' if name == 'ways.csv' else ', where: upper'}, factor: 0.5}}]\n")
        o = run_analysis(read_analysis(tmp_path / "a.yaml"))
        X[name] = o.model.mesh.points
        q = o.summary["imperfection"][0]
        print("MS3", name, q)
        assert q["points"] == len(a) and q["beyond"] == 0 and q["size"] == pytest.approx(0.3, rel=0.02)
        assert any(f"measured at {len(a)} points ({name})" in line for line in describe(o.summary))
    drawn = o.model.places.points
    want = drawn[:, 2] + 0.3 * np.sin(math.pi * drawn[:, 0] / 100) * np.cos(math.pi * drawn[:, 1] / 60)
    assert max(np.abs(v[:, 2] - want).max() for v in X.values()) < 0.01 * 0.3
    assert max(np.abs(v - X["ways.csv"]).max() for v in X.values()) < 1e-3 * 0.3


def test_ms4_wrong_tables(tmp_path):
    good = {"scan.csv": "x,y,z\n0,0,2\n100,0,2\n0,60,2.1\n", "far.csv": "x,y,z\n0,0,900\n", "both.csv": "x,y,z,n,dz\n0,0,2,1,1\n",
            "odd.csv": "x,y,z,up\n0,0,2,1\n", "none.csv": "dz\n1\n", "line.csv": "x,n\n0,1\n", "stress.csv": "y,xx\n0,1\n60,-1\n", "only.csv": "y\n0\n1\n"}
    for name, text in good.items():
        (tmp_path / name).write_text(text)
    im = [({"file": "scan.csv"}, "imperfection.0.where", "is missing"), ({"file": "far.csv", "where": "upper"}, "imperfection.0.file", "away from the face"),
          ({"file": "both.csv", "where": "upper"}, "imperfection.0.file", "not both"), ({"file": "odd.csv"}, "imperfection.0.file", "no column 'up'"),
          ({"file": "none.csv"}, "imperfection.0.file", "needs the places"), ({"file": "line.csv", "where": "upper"}, "imperfection.0.file", "all of x, y, z"),
          ({"file": "gone.csv"}, "imperfection.0.file", "gone.csv"), ({"file": "scan.csv", "where": "roof"}, "imperfection.0.where", "roof"),
          ({"file": "scan.csv", "where": "upper", "size": 1}, "imperfection.0.size", "buckling shape"), ({"case": "push"}, "imperfection.0.size", "is missing"),
          ({"case": "push", "size": 1, "where": "upper"}, "imperfection.0.where", "measured deviation")]
    rs = [({"file": "stress.csv", "xx": 1}, "residual.0", "one of the two"), ({}, "residual.0", "one of the two"), ({"file": "only.csv"}, "residual.0.file", "needs stresses"),
          ({"xx": 1, "region": "weld"}, "residual.0.region", "weld"), ({"file": "odd.csv"}, "residual.0.file", "no column 'up'")]
    for section, cases in (("imperfection", im), ("residual", rs)):
        for entry, place, words in cases:
            tree = {**yaml.safe_load(PLATE), section: [entry]}
            (tmp_path / "a.yaml").write_text(yaml.safe_dump(tree))
            with pytest.raises(ConfigError) as e:
                run_analysis(read_analysis(tmp_path / "a.yaml"))
            assert any(p == place and words in t for p, t in e.value.errors), (entry, e.value.errors)
    tree = {**yaml.safe_load(PLATE), "residual": [{"xx": 5}]}
    del tree["history"]
    (tmp_path / "a.yaml").write_text(yaml.safe_dump(tree))
    with pytest.raises(ConfigError, match="needs a section history"):
        read_analysis(tmp_path / "a.yaml")


def test_ms5_the_example(tmp_path):
    o, folder, code = analyse(EXAMPLE, tmp_path, say=lambda s: None)
    r = o.summary
    text, page = "\n".join(describe(r)), (folder / "report.html").read_text(encoding="utf-8")
    most = r["history"]["most"]
    print("MS5", most, r["residual"], r["imperfection"])
    assert code == 0 and len(most) == 1 and most[0]["support"] == "end" and most[0]["along"] == "x" and abs(most[0]["last"]) < 0.95 * abs(most[0]["force"])
    assert 0.0 < r["residual"]["changed"] < 0.2 and r["imperfection"][0]["beyond"] == 0
    for words in ("measured at 36 points", "stresses before the loads", "largest force of end along x"):
        assert words in text
    for words in ("Stresses before the loads", "welded_panel_shape.csv", "taken away"):
        assert words in page
    assert "stress_free_start" not in {q["name"] for q in r["assumptions"]}
    json.dumps(r)
