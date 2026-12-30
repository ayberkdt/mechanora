"""T01 of the foundation plan: one linear part, its load cases, cuts and walls (``docs/foundations/prereg/FD_T01_linear_parts.md``).

* TL1: forces in a cut are the loads and supports on one side, on any mesh.
* TL2: loads along a part; area, centroid and inertia of a cut.
* TL3: a frame as members and as a part: the same section forces.
* TL4: a body of revolution, a rigid face with a load on its point.
* TL5: membrane and bending parts of stresses that are known, with the weight of the radius.
* TL6: beside a sharp corner the largest stress grows with the mesh and the linear part does not.
* TL7: forces on inner faces in CalculiX.
* TL8: factors that are used again, digests of load cases.
* TL9: cuts, lines and their limits in a file; refusals.
"""
from __future__ import annotations

import copy
import dataclasses
import datetime
import json
import math

import numpy as np
import pytest
import yaml
from _calculix import CCX, deck, run
from scipy.integrate import quad

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.drawing import Outline, path, polygon
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.locate import locate
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.sections import linearized, section_forces, stress_at_points, stress_tensor
from toporlogy.fem.mesh.solid import extrude, joined

E, NU, RHO = 210e3, 0.3, 7.85e-9
STEEL = Elastic(E, NU, rho=RHO, alpha=1.2e-5)


# ------------------------------------------------------------------------------------------------------ TL1
@pytest.mark.parametrize("name", ["T4", "T10", "H8"])
def test_tl1_a_cut_carries_what_acts_behind_it(name):
    """A block on an uneven, coarse mesh, held at one end and loaded at the other: every cut, straight or oblique, has the force
    and the moment of the load, although single stresses are far off."""
    m = perturb(box(6, 2, 3, 60.0, 20.0, 30.0, name), 1.2, seed=3)
    F, M = np.array([700.0, -300.0, 500.0]), np.array([4e3, -9e3, 6e3])
    s = ElasticModel(m, STEEL).fix("left").force("right", F, M).solve()
    end = np.array([60.0, 10.0, 15.0])
    for at, n in (((30.0, 0, 0), "x"), ((21.0, 0, 0), [1, 0, 0]), ((33.0, 10, 15), [1.0, 0.3, -0.2]), ((40.0, 10, 15), [1, 0, 0.4])):
        r = section_forces(s, at, n)
        np.testing.assert_allclose(r.force, F, atol=1e-9 * 900)
        np.testing.assert_allclose(r.moment, M + np.cross(end - r.about, F), atol=1e-8 * 2e4)
        back = section_forces(s, at, -np.asarray([1.0, 0, 0] if n == "x" else n), about=r.about)
        np.testing.assert_allclose(back.force, -F, atol=1e-9 * 900)
        np.testing.assert_allclose(back.moment, -r.moment, atol=1e-7 * 2e4)
    r = section_forces(s, (30.0, 0, 0), "x")
    N, Vy, Vz, T, My, Mz = r.values                                                        # y is up (z), z is x × z = −y
    np.testing.assert_allclose([N, Vy, Vz], [F[0], F[2], -F[1]], atol=1e-8 * 900)
    np.testing.assert_allclose([T, My, Mz], [r.moment[0], r.moment[2], -r.moment[1]], atol=1e-8 * 2e4)
    assert r.names == ("N", "Vy", "Vz", "T", "My", "Mz")


@pytest.mark.parametrize("name", ["T3", "T6", "Q4", "Q9"])
def test_tl1_in_the_plane(name):
    m = perturb(rectangle(8, 3, 80.0, 20.0, name), 1.5, seed=2)
    for plane, t in (("stress", 4.0), ("strain", 1.0)):
        s = ElasticModel(m, STEEL, plane, t).fix("left").force("right", [500.0, -200.0], 3e3).solve()
        r = section_forces(s, (37.0, 10.0), "x")
        np.testing.assert_allclose(r.values, [500.0, -200.0, 3e3 - 200.0 * (80.0 - r.about[0])], rtol=1e-8)
        assert r.names == ("N", "V", "M") and r.area == pytest.approx(20.0 * t, rel=1e-9)


def test_tl1_loads_near_the_cut():
    """Found by the first run: a layer that reaches a loaded face counts a part of its load. It stops before such a face now;
    loads along the part count with their share before the plane."""
    m = box(6, 2, 2, 60.0, 20.0, 20.0, "T10")
    F = np.array([0.0, 0.0, -400.0])
    s = ElasticModel(m, STEEL).fix("left").force("right", F).solve()
    for x in (0.0, 3.0, 51.0, 58.0, 60.0):                                                       # beside and at both ends
        r = section_forces(s, (x, 0, 0), "x")
        np.testing.assert_allclose(r.force, F, atol=1e-8 * 400)
        np.testing.assert_allclose(r.moment, [0, (60 - x) * 400.0, 0], atol=1e-7 * 400 * 60)
        back = section_forces(s, (x, 0, 0), [-1, 0, 0])
        np.testing.assert_allclose(back.force, -F, atol=1e-8 * 400)
    # a bracket with a shoulder: the load sits on a face in the middle of the part
    o = Outline(polygon([(0, 0), (30, 0), (30, 40), (12, 40), (12, 100), (0, 100)], names=["foot", "right", "seat", "neck", "top", "back"]))
    shoulder = ElasticModel(mesh_outline(o, 5.0, "T6"), STEEL, "stress", 2.0).fix("foot").force("seat", [0, -90.0]).force("top", [0, 30.0]).solve()
    for y, N in ((39.5, -60.0), (36.0, -60.0), (40.5, 30.0), (44.0, 30.0)):
        assert section_forces(shoulder, (0, y), "y").values[0] == pytest.approx(N, rel=1e-8), y
    with pytest.raises(ModelError, match="changes at once"):
        section_forces(shoulder, (0, 40.0), "y")
    # a pressure along one side, all of it or a part: V(x) of statics
    side = ElasticModel(m, STEEL).fix("left").pressure("top", 0.5).solve()
    w = 0.5 * 20.0
    for x in (10.0, 20.0, 25.0, 37.0):
        r = section_forces(side, (x, 0, 0), "x")
        assert r.force[1] == pytest.approx(-w * (60 - x - r.offset), rel=1e-8) and abs(r.offset) < (1e-9 if x in (10.0, 20.0) else 1.6)
    part = ElasticModel(m, STEEL).fix("left").pressure(lambda X: (X[:, 1] > 20 - 1e-9) & (X[:, 0] > 30 - 1e-9), 0.5).solve()
    for x, load in ((25.0, 30.0), (30.0, 30.0), (40.0, 20.0)):
        assert section_forces(part, (x, 0, 0), "x").force[1] == pytest.approx(-w * load, rel=1e-8), x
    # a tie of meshes that do not fit, beside the cut and in it
    a, b = box(4, 2, 2, 30.0, 20.0, 20.0, "T10"), box(5, 3, 3, 30.0, 20.0, 20.0, "T10", (30.0, 0, 0))
    tied = ElasticModel(joined(a, b, tol=0), STEEL).fix(a.facet_sets["left"]).tie(b.facet_sets["left"] + [a.n_cells, 0], a.facet_sets["right"])
    tied = tied.force(b.facet_sets["right"] + [a.n_cells, 0], F).solve()
    for x in (28.0, 30.0, 33.0):
        r = section_forces(tied, (x, 0, 0), "x")
        np.testing.assert_allclose(r.force, F, atol=1e-7 * 400)
        np.testing.assert_allclose(r.moment, [0, (60 - x) * 400.0, 0], atol=1e-6 * 400 * 60)


# ------------------------------------------------------------------------------------------------------ TL2
def test_tl2_weight_along_a_beam_and_the_cut_itself():
    """An angle section under its weight: V and M follow the length behind the cut; A, centroid and I are those of the drawing."""
    corners = [(0, 0), (40, 0), (40, 5), (5, 5), (5, 30), (0, 30)]
    flat = mesh_outline(Outline(polygon(corners, names=["a", "b", "c", "d", "e", "f"])), 4.0, "T6")
    L = 200.0
    m = extrude(flat, L, 16)                                                                          # T10, along z
    g = 9810.0
    s = ElasticModel(m, STEEL).fix("lower").gravity([0, -g, 0]).solve()
    P = Section.polygon(corners, J=1.0)
    for z in (0.0, 30.0, 100.0, 171.0, 200.0):
        r = section_forces(s, (0, 0, z), "z", up="x")                                       # axes: y = global x, z = global y
        rest, w = L - z - r.offset, RHO * g * P.A
        N, Vy, Vz, T, My, Mz = r.values
        assert r.area == pytest.approx(P.A, rel=1e-9)
        np.testing.assert_allclose(r.centroid[:2], P.centroid, rtol=1e-9)
        got = r.axes[1:] @ r.inertia @ r.axes[1:].T
        np.testing.assert_allclose(got, [[P.Iz, P.Iyz], [P.Iyz, P.Iy]], rtol=2e-3)
        assert Vz == pytest.approx(-w * rest, abs=1e-9 * w * L) and max(abs(N), abs(Vy), abs(T)) < 1e-6 * w * L
        # loads of the layer count with their share: w h² / 6 with its thickness on one side, where that ends at cells
        side = r.width / 2 if 20 < z < 180 else r.width
        off = (w * (L - z) ** 2 / 2 - My) / (w * side ** 2 / 6)
        assert off == pytest.approx(1.0, rel=1e-6) if z in (0.0, 100.0, 200.0) else 0.5 < off < 1.5, (z, off)
        assert abs(r.offset) < (1e-9 if 20 < z < 180 else 6.3)


def test_tl2_a_heated_bar_between_walls():
    s = ElasticModel(box(6, 2, 2, 60.0, 10.0, 10.0, "T10"), STEEL).fix("left", "x").fix("right", "x").fix("bottom", "y").fix("back", "z")
    r = section_forces(s.temperature(50.0).solve(), (25.0, 5, 5), "x")
    assert r.values[0] == pytest.approx(-E * STEEL.alpha * 50.0 * 100.0, rel=1e-9) and np.abs(r.values[1:]).max() < 1e-6 * abs(r.values[0])


# ------------------------------------------------------------------------------------------------------ TL3
def test_tl3_a_portal_as_members_and_as_a_part():
    """A closed rectangular frame, 400 × 300 between the middles, 12 wide: twice too many, so stiffness decides what goes where."""
    B, H, h, t, P = 400.0, 300.0, 12.0, 5.0, 1e3
    o = Outline(polygon([(-h / 2, -h / 2), (B + h / 2, -h / 2), (B + h / 2, H + h / 2), (-h / 2, H + h / 2)], names=["low", "right", "top", "left"]))
    o.hole(polygon([(h / 2, h / 2), (B - h / 2, h / 2), (B - h / 2, H - h / 2), (h / 2, H - h / 2)], names=["il", "ir", "it", "ie"]))
    o.point((-h / 2, 0.0), "foot").point((B + h / 2, 0.0), "wheel").point((0.4 * B, H + h / 2), "load")
    mesh = mesh_outline(o, 4.0, "T6")
    m = ElasticModel(mesh, STEEL, "stress", t)
    m.fix("foot").fix("wheel", "y").force("load", [0.3 * P, -P])
    s = m.solve()
    X = [(0, 0), (B, 0), (B, H), (0.4 * B, H), (0, H)]
    f = Frame(X, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], Section.rectangle(t, h), STEEL).fix(0, "x y").fix(1, "y").force(3, [0.3 * P, -P])
    r = f.solve()
    cuts = {0: ((200.0, 0), [1, 0], lambda c: c[:, 1] < 50), 1: ((B, 100.0), [0, 1], lambda c: c[:, 0] > 350), 2: ((300.0, H), [-1, 0], lambda c: c[:, 1] > 250),
            3: ((60.0, H), [-1, 0], lambda c: c[:, 1] > 250), 4: ((0, 200.0), [0, -1], lambda c: c[:, 0] < 50)}
    size = np.array([P, P, P * 100.0])
    worst = 0.0
    for e, (at, n, where) in cuts.items():
        a = f.X[f.members[e, 0]]
        want = r.forces(e, [abs(np.dot(np.subtract(at, a), n))])[0]
        got = section_forces(s, at, n, cells=where)
        worst = max(worst, float(np.abs((got.values - want) / size).max()))
        assert got.area == pytest.approx(h * t, rel=0.02)
    print("largest difference between members and part", worst)
    assert worst < 0.03


# ------------------------------------------------------------------------------------------------------ TL4
def test_tl4_vessel_and_rigid_face():
    a, b, p = 50.0, 58.0, 10.0
    o = Outline(path((a, 0.0), {"to": (b, 0.0), "name": "cut"}, {"to": (b, 60.0)}, {"to": (0.0, 118.0), "centre": (0.0, 60.0)}, {"to": (0.0, 110.0)},
                     {"to": (a, 60.0), "centre": (0.0, 60.0), "clockwise": True, "name": "in"}, {"to": "start", "name": "wall"}))
    s = ElasticModel(mesh_outline(o, 4.0, "T6"), STEEL, "axisymmetric").roller("cut").pressure("in", p).pressure("wall", p).solve()
    for y in (10.0, 45.0):
        r = section_forces(s, (0.0, y), "y")
        assert r.names == ("N",) and r.values[0] == pytest.approx(p * math.pi * a ** 2, rel=1e-6)         # the bore is no exact circle
        assert r.area == pytest.approx(math.pi * (b ** 2 - a ** 2), rel=1e-6)
    m = ElasticModel(box(6, 2, 2, 60.0, 10.0, 10.0, "T10"), STEEL).fix("left").remote("arm", "right", at=(90.0, 30.0, 5.0))
    F, M = np.array([10.0, 200.0, -30.0]), np.array([1e3, 0, 2e3])
    r = section_forces(m.load_remote("arm", F, M).solve(), (20.0, 5, 5), "x")
    np.testing.assert_allclose(r.force, F, atol=1e-7 * 200)
    np.testing.assert_allclose(r.moment, M + np.cross([90.0 - 20.0, 25.0, 0.0], F), atol=1e-7 * 2e4)


# ------------------------------------------------------------------------------------------------------ TL5
def split(f, a: float, b: float, weight=lambda r: 1.0):
    """Mean and linear part at both ends of a stress f(r) with a weight, by numerical integration."""
    q = lambda g: quad(g, a, b, epsrel=1e-12)[0]
    A = q(weight)
    c = q(lambda r: r * weight(r)) / A
    mean = q(lambda r: f(r) * weight(r)) / A
    k = q(lambda r: f(r) * (r - c) * weight(r)) / q(lambda r: (r - c) ** 2 * weight(r))
    return mean, mean + k * (a - c), mean + k * (b - c)


def test_tl5_tube_under_pressure():
    a, b, p = 50.0, 80.0, 60.0
    A, B = p * a ** 2 / (b ** 2 - a ** 2), p * a ** 2 * b ** 2 / (b ** 2 - a ** 2)
    s = ElasticModel(rectangle(8, 4, b - a, 20.0, "Q9", (a, 0.0)), STEEL, "axisymmetric").fix("bottom", "y").fix("top", "y").pressure("left", p).solve()
    r = linearized(s, (a, 10.0), (b, 10.0))
    around, at_a, at_b = split(lambda x: A + B / x ** 2, a, b)
    assert around == pytest.approx(p * a / (b - a), rel=1e-12)                                            # half of the tube in balance
    got = r.membrane[2, 2], r.linear[0, 2, 2], r.linear[1, 2, 2]
    through = split(lambda x: A - B / x ** 2, a, b)[0]
    print("around", np.array(got) / [around, at_a, at_b] - 1, "through", r.membrane[0, 0] / through - 1)
    np.testing.assert_allclose(got, [around, at_a, at_b], rtol=2e-3)
    assert r.membrane[0, 0] == pytest.approx(through, rel=5e-3) and np.abs(r.bending[:, 0]).max() == 0.0     # no bending through the wall
    assert r.peak[0, 2, 2] == pytest.approx(A + B / a ** 2 - at_a, rel=0.05) and r.thickness == pytest.approx(30.0)
    for use, limit in (("cells", 5e-3), ("corner", 0.06)):                      # eight cells are few for the second; 16 give 1 %
        np.testing.assert_allclose(linearized(s, (a, 10.0), (b, 10.0), use=use).linear, r.linear, atol=limit * at_a)


def test_tl5_the_weight_of_the_radius():
    """Stress along a hot tube with free ends: no force along it, so the membrane part is nothing. A plain mean is far from that."""
    a, b, hot = 30.0, 60.0, 100.0
    ln = math.log(b / a)
    c = E * STEEL.alpha * hot / (2 * (1 - NU) * ln)
    along = lambda r: c * (1 - 2 * math.log(b / r) - 2 * a ** 2 / (b ** 2 - a ** 2) * ln)
    m = ElasticModel(rectangle(8, 40, b - a, 300.0, "Q9", (a, 0.0)), STEEL, "axisymmetric").roller("bottom")
    s = m.temperature(lambda X: hot * np.log(b / X[:, 0]) / ln).solve()
    r = linearized(s, (a, 20.0), (b, 20.0))                                                            # far from the free end
    want, plain = split(along, a, b, lambda x: x), split(along, a, b)
    print("membrane", r.membrane[1, 1], want[0], "plain", plain[0], "ends", r.linear[:, 1, 1], want[1:])
    assert abs(want[0]) < 1e-9 * c and abs(r.membrane[1, 1]) < 2e-3 * c and abs(plain[0]) > 0.05 * c
    np.testing.assert_allclose(r.linear[:, 1, 1], want[1:], atol=3e-3 * c)


def test_tl5_bending_in_the_plane_and_in_space():
    """A pure bending and a tension: the linear part is all of it, in every direction of the line."""
    h, L, sigma, pull = 20.0, 100.0, 90.0, 30.0
    for m, a, b, normal in ((ElasticModel(rectangle(10, 2, L, h, "Q9"), STEEL), (50.0, 0.0), (50.0, h), np.array([1.0, 0])),
                            (ElasticModel(box(10, 2, 2, L, h, h, "T10"), STEEL), (50.0, 0.0, 7.0), (50.0, h, 7.0), np.array([1.0, 0, 0]))):
        m.fix("left", "x")
        corner = m.nodes(lambda X: np.linalg.norm(X, axis=1) < 1e-9)
        m.fix(corner)
        if m.dim == 3:
            m.fix(m.nodes(lambda X: np.linalg.norm(X - [0, h, 0], axis=1) < 1e-9), "z")
        s = m.traction("right", lambda X: (sigma * (1 - 2 * X[:, 1] / h) + pull)[:, None] * normal).solve()                      # noqa: B023
        r = linearized(s, a, b)
        k = int(np.argmax([abs(v @ np.pad(normal, (0, 3 - m.dim))) for v in r.axes]))                       # the axis along the beam
        np.testing.assert_allclose([r.membrane[k, k], *r.linear[:, k, k]], [pull, pull + sigma, pull - sigma], rtol=1e-6)
        assert np.abs(r.peak).max() < 1e-6 * sigma


# ------------------------------------------------------------------------------------------------------ TL6
def corner(near: float) -> dict:
    """An angle bracket with a sharp inner corner, pulled at its foot."""
    return yaml.safe_load(f"""
name: bracket
units: {{length: mm, force: N}}
thickness: 5
part:
  type: drawing
  outline: {{type: polygon, corners: [], points: [[0, 0], [80, 0], [80, 20], [20, 20], [20, 100], [0, 100]], names: [low, tip, shelf, inside, top, back]}}
  marks: {{K: [20, 20]}}
mesh: {{size: 5, element: T6, near: {{K: {near}}}}}
material: {{E: 210 GPa, nu: 0.3}}
supports: [{{type: fixed, where: top}}]
loads:
  pull: [{{type: force, where: tip, force: [0, -400]}}]
  side: [{{type: force, where: tip, force: [300, 0]}}]
combinations: {{both: {{pull: 1.3, side: 1.0}}}}
results:
  - {{section: [10, 40], normal: y, name: leg}}
  - {{line: [[20, 20], [0, 20]], name: root}}
  - {{line: [[20, 20], [0, 20]], stress: along, name: bending of the root}}
  - {{stress: von_mises, name: largest}}
limits:
  - {{line: [[20, 20], [0, 20]], upper: 200 MPa}}
  - {{line: [[20, 20], [0, 20]], take: membrane, upper: 100 MPa}}
  - {{line: [[20, 20], [0, 20]], upper: 40 MPa}}
""")


@pytest.fixture(scope="module")
def corners():
    """Largest stress; von Mises stress of the membrane part and of the linear part at both ends; stress along the wall (membrane and
    first end); value and uncertainty of the limit on the membrane part. For three sizes of the cells at the corner."""
    seen = []
    for near in (2.0, 0.5, 0.05):
        d = corner(near)
        d["part"]["outline"].pop("corners")
        s = run_analysis(read_analysis(d)).summary
        by = {q["name"]: q["cases"]["pull"]["value"] for q in s["results"]}
        assert [q["verdict"] for q in s["limits"]] == ["PASS", "PASS", "FAIL"], s["limits"]
        seen.append((by["largest"], *by["root"][:3], *by["bending of the root"][:2], s["limits"][1]["value"], s["limits"][1]["uncertainty"]))
    v = np.array(seen)
    print(np.round(v, 3).tolist())
    return v


def test_tl6_beside_a_sharp_corner(corners):
    v = corners
    assert v[2, 0] > 2.0 * v[0, 0]                                                              # this one has no value
    np.testing.assert_allclose(v[:, 4:6], [[4.0, 4.0 + 84.0]] * 3, rtol=1e-6)     # statics: 400 / (20 · 5), 6 · 400 · 70 / (5 · 20²)
    q = np.abs(v[:, 2:4] / v[2, 2:4] - 1)
    assert q.max() < 0.05 and q[1].max() < 0.02


@pytest.mark.xfail(strict=True, reason="missed as registered: the mean of the stress across the wall is an integral up to the corner, order 0.54")
def test_tl6_membrane_von_mises_in_the_corner(corners):
    q = np.abs(corners[:, 1] / corners[2, 1] - 1)
    assert q.max() < 0.05 and q[1] < 0.02


CORNERS = {                                                  # outline, line from its corner, held and pulled side, force, λ of the corner
    90: ([(0, 0), (80, 0), (80, 20), (20, 20), (20, 100), (0, 100)], ((20, 20), (0, 20)), 4, 1, (0, -400), 0.5445),
    -90: ([(0, 0), (60, 0), (60, 40), (44, 40), (44, 100), (16, 100), (16, 40), (0, 40)], ((16, 40), (44, 40)), 0, 4, (150, 900), 0.5445),
    60: ([(0, 0), (100, 0), (100, 40), (55.77, 40), (50, 30), (44.23, 40), (0, 40)], ((50, 30), (50, 0)), 6, 1, (900, 200), 0.5122),
    135: ([(0, 0), (80, 0), (80, 20), (40, 20), (20, 40), (20, 100), (0, 100)], ((20, 40), (0, 40)), 5, 1, (0, -400), 0.6736)}


@pytest.mark.parametrize("angle", CORNERS)
def test_tl6_the_uncertainty_shows_what_is_missing(angle):
    """The mean of the stress across the wall, which only an integral up to the corner gives: against the value for cells of size
    zero (from two meshes and the order of the corner), the second way of the integral has the right size, up to a factor of two."""
    points, line, hold, pull, F, lam = CORNERS[angle]
    sides = [f"s{i}" for i in range(len(points))]
    o = Outline(polygon(points, names=sides))
    ends = [p for p in line if tuple(p) in points and tuple(p) not in ((0, 20), (0, 40), (50, 0))]
    for i, p in enumerate(ends):
        o.point(p, f"K{i}")
    v, way, sizes = [], [], np.array([2.0, 0.5, 0.05])
    for near in sizes:
        mesh = mesh_outline(o, 5.0, "T6", near={f"K{i}": near for i in range(len(ends))})
        s = ElasticModel(mesh, STEEL, "stress", 3.0).fix(sides[hold]).force(sides[pull], F).solve()
        v.append(linearized(s, *line).membrane[0, 0])
        way.append(linearized(s, *line, use="corner").membrane[0, 0])
    v, way, h = np.array(v), np.array(way), sizes ** lam
    limit = v[2] + (v[2] - v[1]) * h[2] / (h[1] - h[2])
    again = v[1] + (v[1] - v[0]) * h[1] / (h[0] - h[1])
    print(angle, "value", v, "for size zero", limit, again, "missing", limit / v - 1, "second way", way / v - 1)
    assert abs(limit / again - 1) < 0.05
    ratio = (limit / v - 1) / (way / v - 1)
    assert (ratio > 0.1).all() and (ratio < 2.0).all(), ratio


def test_tl6_which_part_of_the_wall_carries(corners):
    """The forces are taken from a side where the layer is the wall: one side at the corner, both sides above it, none if the line
    ends inside the part; and never in space."""
    d = corner(1.0)
    d["part"]["outline"].pop("corners")
    s = run_analysis(read_analysis(d)).solution
    for y in (20.0, 23.0, 60.0):
        r = linearized(s, (20.0, y), (0.0, y), "pull")
        assert r.balanced
        np.testing.assert_allclose([r.membrane[1, 1], *r.linear[:, 1, 1]], [4.0, 88.0, -80.0], rtol=1e-6)
    r = linearized(s, (0.0, y), (20.0, y), "side")                                                   # V = 300, M = 300 (y − 10)
    np.testing.assert_allclose([abs(r.membrane[0, 1]), *r.linear[:, 1, 1]], [3.0, 45.0, -45.0], rtol=1e-6)
    arms = [(-10, -50), (10, -50), (10, -10), (50, -10), (50, 10), (10, 10), (10, 50), (-10, 50), (-10, 10), (-50, 10), (-50, -10), (-10, -10)]
    cross = mesh_outline(Outline(polygon(arms, names=[f"s{i}" for i in range(12)])), 4.0, "T6")
    s = ElasticModel(cross, STEEL).fix("s0").force("s6", [50.0, 100.0]).solve()
    assert linearized(s, (-10.0, 30.0), (10.0, 30.0)).balanced and linearized(s, (-10.0, -10.0), (10.0, -10.0)).balanced
    assert not linearized(s, (-10.0, 30.0), (0.0, 30.0)).balanced                                      # it ends inside the part
    solid = ElasticModel(box(3, 3, 3), STEEL).fix("left").force("right", [1.0, 0, 0]).solve()
    assert not linearized(solid, (0.5, 0, 0.5), (0.5, 1.0, 0.5)).balanced


# ------------------------------------------------------------------------------------------------------ TL7
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_tl7_forces_on_inner_faces_in_calculix(tmp_path):
    """CalculiX adds up its stresses on faces in the middle of the same T10 cells; that is no balance, so only near."""
    m = box(8, 3, 4, 80.0, 20.0, 30.0, "T10")
    F, M = np.array([700.0, -300.0, 500.0]), np.array([4e3, -9e3, 6e3])
    model = ElasticModel(m, STEEL).fix("left").force("right", F, M)
    s = model.solve()
    pairs, keys = m._all_facets()                                                  # faces of the cells before x = 40 that lie in the plane
    X = m.points[m.facet_nodes(pairs)]
    inner = pairs[(np.abs(X[..., 0] - 40.0) < 1e-9).all(axis=1) & (m.cell_centroids()[pairs[:, 0], 0] < 40.0)]
    faces = "\n".join(f"{c + 1}, S{f + 1}" for c, f in inner)
    f = s.F[:, 0].reshape(-1, 3)
    loads = "\n".join(f"{i + 1}, {k + 1}, {f[i, k]:.13e}" for i, k in np.argwhere(f != 0.0).tolist())
    d = deck(tmp_path, m, f"*STEP\n*STATIC\n*CLOAD\n{loads}\n*SECTION PRINT, SURFACE=CUT, NAME=C1\nSOF, SOM\n*END STEP",
             f"*SURFACE, NAME=CUT\n{faces}\n*MATERIAL, NAME=M\n*ELASTIC\n{E}, {NU}\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n*BOUNDARY\nleft, 1, 3")
    table = run(d)
    force = next(v for k, v in table.items() if "total surface force" in k)[0]
    print({k: v[:2].tolist() for k, v in table.items()})
    r = section_forces(s, (40.0, 0, 0), "x", about=(0, 0, 0))
    there = force[:3] * np.sign(force[:3] @ F)
    print("CalculiX", there, force[3:6], "here", r.force, r.moment)
    assert np.abs(there - r.force).max() < 0.03 * np.linalg.norm(F)
    assert np.abs(np.abs(force[3:6]) - np.abs(r.moment)).max() < 0.03 * np.linalg.norm(r.moment)


# ------------------------------------------------------------------------------------------------------ TL8
def test_tl8_factors_are_used_again():
    m = ElasticModel(box(8, 3, 3, 80.0, 20.0, 20.0, "T10"), STEEL).fix("left").force("right", [0, 0, 100.0], case="a")
    one = m.solve("direct")
    m.pressure("top", 2.0, case="b").temperature(10.0, case="c")
    two = m.solve("direct")
    assert one.info["factors"] == "new" and two.info["factors"] == "used again"
    assert np.abs(two.displacement("a") - one.displacement("a")).max() < 1e-12 * np.abs(one.displacement("a")).max()
    fresh = ElasticModel(m.mesh, STEEL).fix("left").pressure("top", 2.0, case="b").solve("direct")
    assert np.abs(two.displacement("b") - fresh.displacement("b")).max() < 1e-11 * np.abs(fresh.displacement("b")).max()
    assert m.forget().solve("direct").info["factors"] == "new"
    assert m.springs("bottom", normal=5.0).solve("direct").info["factors"] == "new"
    assert m.fix("right", "y").solve("direct").info["factors"] == "new"
    moved = m.fix("right", "z", 0.1, case="b").solve("direct")
    assert moved.info["factors"] == "new" and m.solve("direct").info["factors"] == "used again"


def test_tl8_digests_of_load_cases():
    def model(pull=100.0, name="a", E=E, extra=False):
        m = ElasticModel(rectangle(4, 2, 40.0, 10.0, "T6"), Elastic(E, NU, alpha=1e-5)).fix("left").force("right", [pull, 0], case=name)
        m.temperature(10.0, case="warm")
        return m.pressure("top", 1.0, case="more") if extra else m
    d = model().case_digests()
    assert set(d) == {"a", "warm"} and d["a"] != d["warm"]
    assert model().case_digests() == d
    assert model(extra=True).case_digests()["a"] == d["a"]                                            # another case does not matter
    assert model(name="b").case_digests()["b"] == d["a"]                                              # nor does the name
    more = model(pull=100.0 * (1 + 2e-16)).case_digests()
    assert more["a"] != d["a"] and more["warm"] == d["warm"]
    assert not set(model(E=E * (1 + 1e-12)).case_digests().values()) & set(d.values())
    given = lambda v: ElasticModel(rectangle(4, 2, 40.0, 10.0, "T6"), STEEL).fix("left").fix("right", "x", v).case_digests()["load"]
    assert given(0.1) != given(0.2)


# ------------------------------------------------------------------------------------------------------ TL9
def test_tl9_a_file(tmp_path):
    d = corner(1.0)
    d["part"]["outline"].pop("corners")
    f = tmp_path / "bracket.yaml"
    f.write_text(yaml.safe_dump(d))
    lines = []
    o, folder, code = analyse(f, tmp_path / "out", lines.append)
    r = json.loads((folder / "results.json").read_text())
    leg = r["results"][0]["cases"]
    for case, F in (("pull", [0, -400.0]), ("side", [300.0, 0]), ("both", [300.0, -520.0])):
        # behind the cut (above it) is the support; it pulls the part before it up, against the load
        assert leg[case]["parts"] == ["N", "V", "M"]
        moment = np.cross(np.append(np.subtract([80, 10], [10, 40]), 0), np.append(F, 0))[2]
        np.testing.assert_allclose(leg[case]["value"], [-F[1], F[0], -moment], atol=1e-6 * 400 * 70)
    assert r["results"][1]["cases"]["pull"]["parts"][0] == "membrane" and len(r["results"][1]["cases"]["pull"]["value"]) == 5
    assert any("leg [pull]: N 400" in v for v in lines) and any("membrane + bending, first end" in v for v in lines)
    page = (folder / "report.html").read_text()
    assert "membrane + bending, second end" in page and code == 1                                      # one limit is not kept
    # digests: the same file, another load, another name, a combination
    same = run_analysis(read_analysis(f)).summary["digests"]
    assert same == r["digests"] and set(same["cases"]) == {"pull", "side", "both"} and len(set(same["cases"].values())) == 3
    other = copy.deepcopy(d)
    other["loads"]["side"][0]["force"] = [301, 0]
    new = run_analysis(read_analysis(other)).summary["digests"]
    assert new["file"] != same["file"] and new["cases"]["pull"] == same["cases"]["pull"]
    assert new["cases"]["side"] != same["cases"]["side"] and new["cases"]["both"] != same["cases"]["both"]
    f.write_text("# the same in another order\n" + yaml.safe_dump(dict(reversed(list(d.items())))))
    assert read_analysis(f).digest == same["file"]
    named = copy.deepcopy(d)
    named["name"] = datetime.date(2026, 12, 26)                                                 # what YAML makes of 2026-12-26
    assert read_analysis(named).digest not in ("", same["file"])
    assert run_analysis(read_analysis(named)).summary["digests"]["cases"] == same["cases"]


def test_tl9_refusals():
    m = ElasticModel(rectangle(8, 2, 80.0, 20.0, "Q9"), STEEL).fix("left").force("right", [1.0, 0])
    s = m.solve()
    for call, words in (
            (lambda: section_forces(s, (90.0, 0), "x"), "does not cut"), (lambda: section_forces(s, (10.0, 0, 0), "x"), "2 coordinates"),
            (lambda: section_forces(s, (10.0, 0), "z"), "normal of a cut"), (lambda: section_forces(s, (10.0, 0), "q"), "a direction is"),
            (lambda: section_forces(s, (10.0, 0), "x", cells=lambda c: c[:, 0] > 50), "in these cells"),
            (lambda: section_forces(s, (10.0, 0), [0, 0]), "normal of a cut"), (lambda: linearized(s, (10.0, -5), (10.0, 20)), r"leaves the part at \(10, "),
            (lambda: linearized(s, (10.0, 5), (10.0, 5)), "from one point to another"), (lambda: linearized(s, (10.0, 5, 0), (10.0, 5)), "2 coordinates")):
        with pytest.raises(ModelError, match=words):
            call()
    with pytest.raises(ValueError, match="parts of a stress"):
        linearized(s, (10.0, 0), (10.0, 20)).part("all")
    ring = ElasticModel(rectangle(4, 4, 10.0, 20.0, "Q4", (5.0, 0.0)), STEEL, "axisymmetric").fix("bottom", "y").pressure("left", 1.0).solve()
    with pytest.raises(ModelError, match="across its axis"):
        section_forces(ring, (7.0, 0), "x")
    solid = ElasticModel(box(2, 2, 2), STEEL).fix("left").force("right", [1.0, 0, 0]).solve()
    with pytest.raises(ModelError, match="up is along"):
        section_forces(solid, (0.5, 0, 0), "x", up="x")
    np.testing.assert_allclose(stress_tensor(np.array([1.0, 2, 3]), "strain", 0.25), [[1, 3, 0], [3, 2, 0], [0, 0, 0.75]])
    good = corner(2.0)
    good["part"]["outline"].pop("corners")
    for change, at in (
            (lambda d: d["results"].append({"section": [10, 200], "normal": "y"}), "results.4"),
            (lambda d: d["results"].append({"section": [10, 40, 0], "normal": "y"}), "results.4.section"),
            (lambda d: d["results"].append({"section": [10, 40]}), "results.4.normal"),
            (lambda d: d["results"].append({"section": [10, 40], "normal": "y", "region": "steel"}), "results.4"),
            (lambda d: d["results"].append({"line": [[20, 20], [0, 20], [1, 1]]}), "results.4.line"),
            (lambda d: d["results"].append({"line": [[20, 20, 0], [0, 20, 0]]}), "results.4.line.0"),
            (lambda d: d["results"].append({"line": [[20, 20], [50, 50]]}), "results.4"),
            (lambda d: d["results"].append({"line": [[20, 20], [0, 20]], "stress": "xx"}), "results.4.stress"),
            (lambda d: d["limits"].append({"line": [[20, 20], [0, 20]], "take": "total", "upper": 1}), "limits.3.take"),
            (lambda d: d["limits"].append({"line": [[20, 20], [0, 20]]}), "limits.3.upper")):
        d = copy.deepcopy(good)
        change(d)
        with pytest.raises(ConfigError) as e:
            run_analysis(read_analysis(d))
        assert at in [p for p, _ in e.value.errors], (at, e.value.errors)


# ------------------------------------------------------------------------------------------------------ TL10
def test_tl10_small_cells_far_from_the_origin():
    """Found by the first run: in cells of 0.05 mm at (20, 20) a few of 20 000 points inside were called outside, because the last step
    of Newton's method was asked for with more digits than a coordinate of 20 has. 1 m away it was every sixth."""
    mesh = rectangle(6, 6, 0.3, 0.3, "T6")
    rng = np.random.default_rng(1)
    cell = rng.integers(0, mesh.n_cells, 4000)
    xi = rng.dirichlet(np.ones(3), 4000)[:, 1:]
    for shift in (0.0, 20.0, 1e3):
        far = dataclasses.replace(mesh, points=mesh.points + shift)
        P = np.einsum("pn,pni->pi", mesh.ref.shape(xi), far.cell_points(cell))
        spot = locate(far, P)
        assert (spot.cell == cell).all(), (shift, int((spot.cell != cell).sum()))
        assert np.abs(spot.xi - xi).max() < 1e-13 + 1e-15 * shift / 0.05


def test_stress_at_places_of_the_part():
    """Added with demonstrator D1: a bar that is bent by a moment of its own faces has a stress that is linear over the height, which cells of
    ten nodes hold exactly; the cells of a place give it without any smoothing. A place outside of the part is refused."""
    E = 70e3
    m = ElasticModel(perturb(box(6, 2, 2, 30.0, 4.0, 6.0, "T10"), 0.1, seed=2), Elastic(E, 0.0))
    X = m.mesh.points
    U = np.zeros_like(X)
    k = 1e-4                                                                                    # curvature
    U[:, 0], U[:, 2] = -k * X[:, 0] * (X[:, 2] - 3.0), 0.5 * k * X[:, 0] ** 2
    m.fix("left")
    m.force("right", (0.0, 0.0, 1.0), case="any")
    s = dataclasses.replace(m.solve(), U=U.reshape(-1, 1))
    P = np.random.default_rng(5).uniform((1.0, 0.5, 0.5), (29.0, 3.5, 5.5), (40, 3))
    got = stress_at_points(s, P, "any")
    want = np.zeros((40, 6))
    want[:, 0] = -E * k * (P[:, 2] - 3.0)
    np.testing.assert_allclose(got, want, atol=1e-8 * E * k)
    with pytest.raises(ModelError, match="no cell holds"):
        stress_at_points(s, [[31.0, 2.0, 3.0]])
