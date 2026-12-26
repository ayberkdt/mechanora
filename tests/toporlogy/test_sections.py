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
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.sections import linearized, section_forces, stress_tensor
from toporlogy.fem.mesh.solid import extrude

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
        rest = L - z - r.offset
        w = RHO * g * P.A
        N, Vy, Vz, T, My, Mz = r.values
        assert r.area == pytest.approx(P.A, rel=1e-9)
        np.testing.assert_allclose(r.centroid[:2], P.centroid, rtol=1e-9)
        got = r.axes[1:] @ r.inertia @ r.axes[1:].T
        np.testing.assert_allclose(got, [[P.Iz, P.Iyz], [P.Iyz, P.Iy]], rtol=2e-3)
        assert Vz == pytest.approx(-w * rest, abs=1e-9 * w * L) and max(abs(N), abs(Vy), abs(T)) < 1e-6 * w * L
        # M is the mean over the layer: the parabola and the square of its half thickness
        spread = (r.width / 2) ** 2 / 2
        assert abs(My - w * rest ** 2 / 2) < 1.01 * w * spread + 1e-9 * w * L ** 2, (z, My, w * rest ** 2 / 2, w * spread)
        assert abs(r.offset) < (1e-9 if 20 < z < 180 else 13.0)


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
    raw = linearized(s, (a, 10.0), (b, 10.0), smooth=False)
    np.testing.assert_allclose(raw.linear, r.linear, atol=5e-3 * at_a)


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


def test_tl6_beside_a_sharp_corner():
    seen = []
    for near in (2.0, 0.5, 0.05):
        d = corner(near)
        d["part"]["outline"].pop("corners")
        s = run_analysis(read_analysis(d)).summary
        by = {q["name"]: q["cases"]["pull"]["value"] for q in s["results"]}
        seen.append((by["largest"], by["root"][0], by["root"][1], by["root"][2], by["bending of the root"][1]))
        assert [q["verdict"] for q in s["limits"]] == ["PASS", "PASS", "FAIL"], s["limits"]
    v = np.array(seen)
    print(np.round(v, 2).tolist())
    assert v[2, 0] > 2.0 * v[0, 0]                                                              # this one has no value
    assert np.abs(v[:, 1:] / v[2, 1:] - 1).max() < 0.05 and np.abs(v[1, 1:] / v[2, 1:] - 1).max() < 0.02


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
    loads = "\n".join(f"{i + 1}, {k + 1}, {f[i, k]!r}" for i, k in np.argwhere(f != 0.0).tolist())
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
    moved = m.fix("top", "z", 0.1, case="b").solve("direct")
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
    named = copy.deepcopy(d)
    named["name"] = "the same bracket"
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
