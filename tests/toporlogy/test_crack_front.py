"""CF — cracks in general meshes and their stress intensities (preregistration: docs/foundations/prereg/FD_F05_cracks.md)."""
import math

import numpy as np
import pytest
import yaml

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.units import parse_quantity
from toporlogy.core.drawing import DrawingError, Outline, circle, path, polygon
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh.crack_front import crack_fronts, open_crack, stress_intensities
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined

E, NU = 200.0, 0.3
MU = E / 2.6


def inside_facets(mesh, axis, on):
    """Facets on the plane x_axis = 0 for which ``on`` holds at all nodes, from the cells below it."""
    pairs, _ = mesh._all_facets()
    X = mesh.points[mesh.facet_nodes(pairs)]
    low = mesh.cell_centroids()[pairs[:, 0], axis] < 0.0
    return pairs[(np.abs(X[..., axis]) < 1e-9).all(axis=1) & on(X).all(axis=1) & low]


def williams(X, K, side):
    """Displacements of the fields of plane strain, written down apart from the library; y > 0 is side b."""
    r, t = np.hypot(X[:, 0], X[:, 1]), np.arctan2(X[:, 1], X[:, 0])
    t = np.where((np.abs(X[:, 1]) < 1e-12) & (X[:, 0] < 0), np.pi * side, t)
    k, a = 3 - 4 * NU, np.sqrt(r / 2 / np.pi) / 2 / MU
    c, s = np.cos(t / 2), np.sin(t / 2)
    return np.column_stack([a * (K[0] * c * (k - np.cos(t)) + K[1] * s * (k + 2 + np.cos(t))),
                            a * (K[0] * s * (k - np.cos(t)) - K[1] * c * (k - 2 + np.cos(t))), 4 * a * K[2] * s])


# --------------------------------------------------------------------------------------------- CF1: opening
def test_cf1_opening_a_crack():
    """Nodes that become two and nodes that stay one: a crack inside, one at a surface, one that goes through, in the plane and in space."""
    flat = rectangle(8, 4, 8.0, 2.0, "T6", origin=(-4.0, -1.0))
    middle = open_crack(flat, inside_facets(flat, 1, lambda X: np.abs(X[..., 0]) < 2.0 + 1e-9), "c")
    edge = open_crack(flat, inside_facets(flat, 1, lambda X: X[..., 0] < 1e-9), "c")
    through = open_crack(flat, inside_facets(flat, 1, lambda X: X[..., 0] < 9.0), "c")
    assert [m.n_nodes - flat.n_nodes for m in (middle, edge, through)] == [7, 8, 17]
    solid = box(4, 4, 2, 4.0, 4.0, 1.0, "T10", origin=(-2.0, -2.0, 0.0))
    for m, on, fronts in ((solid, lambda X: X[..., 0] < 1e-9, [(5, False)]), (solid, lambda X: np.abs(X[..., 0]) < 1.0 + 1e-9, [(5, False)] * 2)):
        c = open_crack(m, inside_facets(m, 1, on), "c")
        model = ElasticModel(c, Elastic(E, NU))
        got = crack_fronts(model, "c")
        assert [(len(f.nodes), f.closed) for f in got] == fronts
        assert all(np.allclose(f.normal, [0, 1, 0]) and f.weights.sum() == pytest.approx(1.0) for f in got)
        assert all(np.allclose(f.ahead, [np.sign(f.points[0, 0]) or 1.0, 0, 0]) for f in got)
        a, b = (c.points[c.facet_nodes(c.facet_sets[f"c_{q}"])].mean(axis=1) for q in "ab")
        assert np.allclose(a, b)
        assert np.allclose(sum(np.abs(np.linalg.det(c.cell_points()[:, 1:4] - c.cell_points()[:, :1])) / 6), 16.0)
    with pytest.raises(ModelError, match="inside the mesh"):
        open_crack(flat, flat.facet_sets["left"], "c")


# --------------------------------------------------------------------------------------------- CF2: the fields themselves
@pytest.mark.parametrize("mode", [0, 1, 2])
def test_cf2_known_fields_around_a_straight_front(mode):
    """The displacements of one mode on the sides of a block, T10 cells of an eighth of the length of the crack: K of the three modes at
    all nodes of the front, the ends too, and the J-integral."""
    n = 8
    mesh = box(n, n, 2, 2.0, 2.0, 0.5, "T10", origin=(-1.0, -1.0, 0.0))
    mesh = open_crack(mesh, inside_facets(mesh, 1, lambda X: X[..., 0] < 1e-9))
    side = np.zeros(mesh.n_nodes)
    np.add.at(side, mesh.cells.ravel(), np.repeat(mesh.cell_centroids()[:, 1], 10))
    b = np.unique(mesh.facet_nodes(np.concatenate([mesh.facet_sets[k] for k in ("left", "right", "bottom", "top")])))
    K = np.eye(3)[mode]
    m = ElasticModel(mesh, Elastic(E, NU)).fix(b, "xyz", williams(mesh.points, K, np.sign(side))[b], case="K")
    m.fix(np.setdiff1d(np.union1d(mesh.node_sets["front"], mesh.node_sets["back"]), b), "xy" if mode == 2 else "z")
    r, = stress_intensities(m.solve("direct"), case="K")
    print("mode", mode + 1, np.round(r.mean, 4).tolist(), "spread", r.spread.max(), "closure", np.abs(r.closure).max())
    assert np.abs(r.mean - K).max() < 0.03 and r.spread.max() < 0.02 and np.abs(r.closure).max() < 0.05


# --------------------------------------------------------------------------------------------- CF3: a round crack
def penny(h, half=5.0, load="tension"):
    """A quarter of a block with a round crack of radius 1 in its middle; T10 cells of the size ``h`` at the front."""
    a, L = 1.0, half
    near = {"near": {"front": h}, "growth": 0.4, "arc": 12}
    disc = mesh_outline(Outline(path([0, 0], {"to": [a, 0], "name": "y0"}, {"to": [0, a], "centre": [0, 0], "name": "front"}, {"to": [0, 0], "name": "x0"})), L / 4, "T6", **near)
    rest = mesh_outline(Outline(path([a, 0], {"to": [L, 0], "name": "y0"}, {"to": [L, L], "name": "far"}, {"to": [0, L]}, {"to": [0, a], "name": "x0"},
                                     {"to": [a, 0], "centre": [0, 0], "name": "front", "clockwise": True})), L / 4, "T6", **near)
    rows, s = [], h
    while sum(rows) + s < 0.98 * L:
        rows.append(s)
        s *= 1.6
    rows[-1] += L - sum(rows)
    solid = extrude(joined(disc, rest, tol=1e-9), [SweepLayer(q) for q in rows[::-1] + rows], start=-L)
    solid = open_crack(solid, inside_facets(solid, 2, lambda X: np.hypot(X[..., 0], X[..., 1]) < 1.0 + 1e-6))
    m = ElasticModel(solid, Elastic(E, NU))
    ends = [int(np.argmin(np.linalg.norm(solid.points - [0, 0, z], axis=1))) for z in (-L, L)]
    if load == "shear":
        m.fix("x0", "yz").fix("y0", "y").fix(ends, "x")
        return m.traction("upper", [1.0, 0, 0]).traction("lower", [-1.0, 0, 0]).traction("far", [0, 0, 1.0])
    m.fix("x0", "x").fix("y0", "y").fix([ends[0]], "z")
    if load == "pressure":
        return m.pressure("crack_a", 1.0).pressure("crack_b", 1.0)
    return m.traction("upper", [0, 0, 1.0]).traction("lower", [0, 0, -1.0])


@pytest.mark.parametrize("load", ["tension", "pressure", "shear"])
def test_cf3_a_round_crack(load):
    """Against the closed solutions for an endless body: K_I = 2 √(a/π) under tension and under the same pressure on the faces; under
    shear K_II = 4/(2 - ν) √(a/π) cos φ and K_III = 4 (1 - ν)/(2 - ν) √(a/π) sin φ. Every radius, all nodes but the ends."""
    r, = stress_intensities(penny(0.2, load=load).solve())
    P = r.front.points
    phi, root = np.arctan2(P[:, 1], P[:, 0]), math.sqrt(1 / math.pi)
    want = np.column_stack([0 * phi, 4 / (2 - NU) * root * np.cos(phi), 4 * (1 - NU) / (2 - NU) * root * np.sin(phi)]) if load == "shear" else \
        np.column_stack([2 * root + 0 * phi, 0 * phi, 0 * phi])
    top, on = np.abs(want).max(), ~r.front.ends
    off = np.abs(r.K - want)[:, on].max(axis=(1, 2)) / top
    print("round crack", load, "largest error for each radius", np.round(off, 4), "mean", np.round(np.abs(r.mean - want)[on].max() / top, 4),
          "closure", np.abs(r.closure[on]).max())
    assert off[1:].max() < 0.05 and np.ptp(r.K[1:], axis=0)[on].max() < 0.02 * top


def test_cf3_control_without_the_faces():
    """The term on the faces of the crack matters: without it K_II around the front depends on the radius. Registered was half of K_II;
    with the smaller tubes that are allowed since the first run it is a quarter."""
    from toporlogy.fem.mesh import crack_front
    m = penny(0.25, load="shear")
    s = m.solve()
    real = crack_front._surface
    try:
        crack_front._surface = lambda *a: (v for v in real(*a) if v[4] is None)
        r, = stress_intensities(s)
    finally:
        crack_front._surface = real
    good, = stress_intensities(s)
    assert np.ptp(r.K[:, 0, 1]) > 0.2 * np.abs(good.mean[0, 1]) > 5 * np.ptp(good.K[:, 0, 1])


# --------------------------------------------------------------------------------------------- CF4: energy, without any field
def test_cf4_the_energy_of_a_growing_crack():
    """G = -dΠ/dA of a pulled block with an edge crack that gets longer, from its energies, against the mean of K_I along the front."""
    def solve(a):
        n = 20
        mesh = box(n, 8, 2, 2.0, 2.0, 0.6, "T10", origin=(0.0, -1.0, 0.0))
        mesh = open_crack(mesh, inside_facets(mesh, 1, lambda X: X[..., 0] < a + 1e-9))
        m = ElasticModel(mesh, Elastic(E, NU)).fix("bottom", "y").fix([int(np.argmin(np.linalg.norm(mesh.points - [2.0, -1.0, 0.0], axis=1)))], "xz")
        m.fix([int(np.argmin(np.linalg.norm(mesh.points - [2.0, -1.0, 0.6], axis=1)))], "x")
        return m.traction("top", [0, 1.0, 0]).solve("direct")
    s = [solve(a) for a in (0.6, 0.7, 0.8)]
    G = (s[2].energy() - s[0].energy()) / (0.2 * 0.6)                                         # of a force that stays: G = dU/dA
    r, = stress_intensities(s[1])
    w = r.front.weights
    from_J, k = float(w @ r.energy / w.sum()), r.mean
    from_K = float(w @ ((k[:, 0] ** 2 + k[:, 1] ** 2) / r.E + k[:, 2] ** 2 / 2 / r.mu) / w.sum())
    print("energy", G, "J", from_J / G, "K", from_K / G)
    assert abs(from_J / G - 1) < 0.02 and abs(from_K / G - 1) < 0.04


# --------------------------------------------------------------------------------------------- CF5, CF6: from a file
EDGE = """
name: edge_crack
units: {length: mm, force: N}
part:
  type: drawing
  outline: {type: rectangle, lo: [0, -100], hi: [50, 100]}
  lines: {slit: [[0, 0], [15, 0]]}
  marks: {tip: [15, 0]}
plane: strain
thickness: 1
mesh: {size: 6, near: {tip: 0.8}}
material: {E: 210 GPa, nu: 0.3, yield: 600 MPa}
cracks: {edge: {face: slit}}
supports: [{type: fixed, where: bottom, components: y}, {type: fixed, where: {x: max, y: min}, components: x}]
loads: [{type: traction, where: top, value: [0, 100 MPa]}]
results: [{crack: edge}]
limits: [{crack: edge, upper: 60 MPa*m^0.5, safety: 1.1}]
"""
SLANTED = """
name: slanted_crack
units: {length: mm, force: N}
part:
  type: drawing
  outline: {type: rectangle, lo: [-100, -100], hi: [100, 100]}
  lines: {slit: [[-5, -5], [5, 5]]}
plane: stress
thickness: 2
mesh: {size: 15, near: {slit: 0.8}, growth: 0.3}
material: {E: 70 GPa, nu: 0.33}
cracks: {slit: {face: slit}}
supports: [{type: fixed, where: bottom, components: y}, {type: fixed, where: {x: max, y: min}, components: x}]
loads: [{type: traction, where: top, value: [0, 100 MPa]}]
results: [{crack: slit}]
"""


def test_cf5_an_edge_crack_from_a_file():
    """K_I of an edge crack over 0.3 of a strip that is pulled: the polynomial of the handbooks, right to half a per cent."""
    o = run_analysis(read_analysis(yaml.safe_load(EDGE)))
    x = 0.3
    want = 100.0 * math.sqrt(math.pi * 15.0) * (1.12 - 0.231 * x + 10.55 * x ** 2 - 21.72 * x ** 3 + 30.39 * x ** 4)
    v, q = o.summary["results"][0]["cases"]["load"], o.summary["limits"][0]
    print("edge crack", v["value"][0] / want, v["value"][1] / want, "uncertainty", v["uncertainty"], q["verdict"], q["reserve"])
    assert abs(v["value"][0] / want - 1.0) < 0.01 and abs(v["value"][1]) < 0.01 * want and v["uncertainty"] < 0.02
    assert np.allclose(v["at"], [15.0, 0.0]) and q["verdict"] == "PASS" and q["value"] == pytest.approx(want, rel=0.01)


def test_cf6_a_slanted_crack_from_a_file():
    """A crack at 45 degrees in a wide pulled plate: K_I = σ √(πa) sin² β and K_II = σ √(πa) sin β cos β at both tips. The upper side,
    which is b, slides up along the crack: ahead at the right tip, back at the left one."""
    o = run_analysis(read_analysis(yaml.safe_load(SLANTED)))
    fronts = o.summary["results"][0]["cases"]["load"]["fronts"]
    half = 5.0 * math.sqrt(2.0)
    want = 100.0 * math.sqrt(math.pi * half) * 0.5
    got = {round(f["at"][0][0]): f["K"][0] for f in fronts}
    print("slanted crack", {k: (v[0] / want, v[1] / want) for k, v in got.items()})
    assert set(got) == {-5, 5} and all(abs(v[0] / want - 1.0) < 0.02 and abs(abs(v[1]) / want - 1.0) < 0.02 for v in got.values())
    assert got[5][1] > 0.0 > got[-5][1] and o.summary["results"][0]["cases"]["load"]["parts"] == ["K_I", "K_II", "K_III", "all modes"]


EMBEDDED = """
name: buried_flaw
units: {length: mm, force: N}
part:
  type: extruded
  outline: {type: rectangle, lo: [0, 0], hi: [60, 60], names: [y0, x1, y1, x0]}
  inside: [{region: flaw, type: ellipse, centre: [30, 30], semi_axes: [6, 5], name: rim}]
  layers: [{height: 23, name: low}, {height: 5.8, name: low}, {height: 1.2, name: low}, {height: 1.2, name: high}, {height: 5.8, name: high},
           {height: 23, name: high}]
mesh: {size: 15, near: {rim: 1.0}, growth: 0.7}
material: {E: 210 GPa, nu: 0.3, yield: 900 MPa}
cracks: {flaw: {between: [flaw.low, flaw.high]}}
supports: [{type: fixed, where: lower}]
loads: {pull: [{type: traction, where: upper, value: [0, 0, 200]}], press: [{type: traction, where: upper, value: [0, 0, -200]}]}
results: [{crack: flaw}]
limits: [{crack: flaw, upper: 40 MPa*m^0.5, cases: [pull]}, {crack: flaw, upper: 40 MPa*m^0.5, cases: [press]}, {crack: flaw, upper: 11 MPa*m^0.5, cases: [pull], safety: 2}]
"""


def test_cf7_a_buried_flaw_from_a_file():
    """An elliptic crack drawn as a region between two layers. K_I at the end of its short axis against the exact σ √(πb)/E(k); a pressed
    crack is not judged, a tough and a brittle material are."""
    o = run_analysis(read_analysis(yaml.safe_load(EMBEDDED)))
    from scipy.special import ellipe
    want = 200.0 * math.sqrt(math.pi * 5.0) / ellipe(1 - (5 / 6) ** 2)
    v = o.summary["results"][0]["cases"]["pull"]
    k = np.array(v["fronts"][0]["K"])
    P = np.array(v["fronts"][0]["at"])[:, :2] - 30.0
    along = want * ((P[:, 1] / 5) ** 2 + (P[:, 0] / 6) ** 2 * (5 / 6) ** 2) ** 0.25
    print("buried flaw", v["value"][0] / want, "along the front", (k[:, 0] / along).min(), (k[:, 0] / along).max(), "at", v["at"])
    assert v["fronts"][0]["closed"] and np.abs(k[:, 0] / along - 1.0).max() < 0.06
    tough, shut, brittle = o.summary["limits"]
    assert tough["verdict"] == "PASS" and brittle["verdict"] == "FAIL"
    assert shut["verdict"] == "UNVERIFIED" and "press on each other" in shut["why"]


def test_cf8_units_and_refusals():
    assert parse_quantity("60 MPa*m^0.5")[0] == pytest.approx(60e6)
    good = yaml.safe_load(EMBEDDED)
    a = read_analysis(good)
    assert a.spec["limits"][0]["upper"] == pytest.approx(40 * math.sqrt(1000.0)) and set(a.spec["cracks"]) == {"flaw"}

    def wrong(change):
        d = yaml.safe_load(EMBEDDED)
        change(d)
        with pytest.raises(ConfigError) as e:
            run_analysis(read_analysis(d))
        return str(e.value)
    assert "no crack" in wrong(lambda d: d.update(results=[{"crack": "floor"}]))
    assert "one of face" in wrong(lambda d: d["cracks"]["flaw"].update(face="rim"))
    assert "no line or face" in wrong(lambda d: d.update(cracks={"flaw": {"face": "slot"}}))
    assert "no region" in wrong(lambda d: d["cracks"]["flaw"].update(between=["flaw.low", "flaw.top"]))
    assert "no face of a cell" in wrong(lambda d: d["cracks"]["flaw"].update(where={"x": [100, 200]}))
    assert "no axis" in wrong(lambda d: d["cracks"]["flaw"].update(where={"r": [1, 2]}))
    assert "smaller and a larger" in wrong(lambda d: d["cracks"]["flaw"].update(where={"x": [2, 1]}))
    small = yaml.safe_load(EDGE)
    small["material"]["yield"] = "150 MPa"
    o = run_analysis(read_analysis(small))
    assert o.summary["limits"][0]["verdict"] == "UNVERIFIED" and "plastic zone is not small" in o.summary["limits"][0]["why"]
    mesh = open_crack(rectangle(8, 8, 2.0, 2.0, "Q9", origin=(-1.0, -1.0)), inside_facets(rectangle(8, 8, 2.0, 2.0, "Q9", origin=(-1.0, -1.0)), 1, lambda X: X[..., 0] < 1e-9))
    m = ElasticModel(mesh, Elastic(E, NU, rho=1.0)).fix("bottom").gravity([0, -1.0], case="own").traction("top", [0, 1.0], case="pull")
    s = m.solve()
    with pytest.raises(ModelError, match="gravity"):
        stress_intensities(s, case="own")
    with pytest.raises(ModelError, match="radii between"):
        stress_intensities(s, case="pull", radii=[5.0])
    with pytest.raises(ModelError, match="too large"):
        stress_intensities(ElasticModel(open_crack(rectangle(4, 4, 1.0, 1.0, "T6", origin=(-0.5, -0.5)), inside_facets(
            rectangle(4, 4, 1.0, 1.0, "T6", origin=(-0.5, -0.5)), 1, lambda X: X[..., 0] < 1e-9)), Elastic(E, NU)).fix("bottom").traction("top", [0, 1.0]).solve())


def test_cf9_lines_in_a_drawing():
    """The cells follow a line from a side to the middle, a bent one, one that ends on another; the part stays whole. What is refused."""
    o = Outline(polygon([[0, 0], [10, 0], [10, 6], [0, 6]])).hole(circle([8, 3], 1.0))
    o.line(polygon([[0, 3], [3, 3], [5, 4]], closed=False), "bent").line(polygon([[3, 3], [3, 1]], closed=False), "branch")
    for element in ("T3", "T6", "Q4"):
        m = mesh_outline(o, 1.0, element, near={"bent": 0.5})
        X = m.points[m.facet_nodes(m.facet_sets["bent"])][:, :2]
        assert np.linalg.norm(X[:, 1] - X[:, 0], axis=1).sum() == pytest.approx(3.0 + math.sqrt(5.0))
        assert not m.is_boundary(m.facet_sets["bent"]).any() and m.regions == {"part": 1}
        assert len(open_crack(m, m.facet_sets["branch"]).points) > m.n_nodes
    base = polygon([[0, 0], [10, 0], [10, 6], [0, 6]])
    for points, says in (([[5, 3], [12, 3]], "crosses"), ([[7, 3], [9, 3]], "crosses|not in the part"), ([[12, 1], [14, 1]], "not in the part")):
        with pytest.raises(DrawingError, match=says):
            Outline(base).hole(circle([8, 3], 0.5)).line(polygon(points, closed=False), "l").check()
    with pytest.raises(DrawingError, match="crosses another"):
        Outline(base).line(polygon([[1, 1], [5, 5]], closed=False), "a").line(polygon([[1, 5], [5, 1]], closed=False), "b").check()
