"""TF — parts that touch (preregistration: docs/foundations/prereg/FD_T03_contact.md)."""
import math
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml

from _calculix import CCX, deck, tables
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh.contact import node_pairs, solve_contact
from toporlogy.fem.mesh.interface import split_mesh
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.problem import Dirichlet
from toporlogy.fem.mesh.touching import ContactStuck, solve_touching

E, NU = 200000.0, 0.3


def glued(*meshes):
    """Meshes beside each other as one, and where the cells of each begin."""
    n = np.cumsum([0, *(m.n_nodes for m in meshes)])
    mesh = Mesh(np.vstack([m.points for m in meshes]), np.vstack([m.cells + a for m, a in zip(meshes, n, strict=False)]), meshes[0].element)
    return mesh, np.cumsum([0, *(m.n_cells for m in meshes)])


def between(mesh, first, up, at):
    """Facets of the upper and the lower body in the plane ``at`` of the last axis."""
    f = mesh.boundary_facets()
    on = f[np.abs(mesh.points[mesh.facet_nodes(f)][:, :, -1] - at).max(axis=1) < 1e-9]
    return on[on[:, 0] >= first], on[on[:, 0] < first]


def stack(element, plane="strain"):
    if element in ("T4", "T10", "H8"):
        a, b = box(3, 3, 2, 1.0, 1.0, 1.0, element), box(4, 5, 2, 1.0, 1.0, 1.0, element)
    else:
        a, b = rectangle(3, 2, 1.0, 1.0, element), rectangle(5, 2, 1.0, 1.0, element)
    up = np.zeros(a.dim)
    up[-1] = 1.0
    mesh, first = glued(a, replace(b, points=b.points + up))
    m = ElasticModel(mesh, Elastic(1000.0, 0.3), plane=plane if a.dim == 2 else "stress")
    m.fix(lambda x: np.abs(x[:, -1]) < 1e-9, "z" if a.dim == 3 else "y")
    for i, name in enumerate("xy"[:a.dim - 1]):
        if plane != "axisymmetric":
            m.fix(lambda x, i=i: np.abs(x[:, i]) < 1e-9, name)
    return m, *between(mesh, first[1], up, 1.0)


@pytest.mark.parametrize(("element", "plane"), [("H8", ""), ("T4", ""), ("T10", ""), ("T6", "strain"), ("Q9", "strain"), ("Q9", "axisymmetric"), ("Q4", "axisymmetric")])
def test_tf1_a_uniform_pressure(element, plane):
    m, up, low = stack(element, plane or "strain")
    m.contact(up, low, name="c").pressure(lambda x: np.abs(x[:, -1] - 2.0) < 1e-9, 5.0, case="p")
    s = m.solve()
    c = s.touch["p"]["c"]
    raw = c.press / c.area
    area = math.pi if plane == "axisymmetric" else 1.0
    print("TF1", element, plane, np.abs(raw / 5.0 - 1.0).max(), c.closed)
    assert np.abs(raw - 5.0).max() < 5e-9 and np.abs(c.pressure - 5.0).max() < 5e-9
    assert c.area.sum() == pytest.approx(area, rel=1e-12) and c.closed == 1.0
    assert np.abs(s.full_stress("p")[..., 2 if m.dim == 3 else 1] + 5.0).max() < 5e-8


def lifted(element="T10", mu=0.0, swap=False):
    """Two blocks, the upper one pressed at one end and lifted at the other."""
    a, b = box(8, 3, 2, 40.0, 10.0, 8.0, element), box(7, 2, 2, 40.0, 10.0, 8.0, element)
    mesh, first = glued(a, replace(b, points=b.points + [0.0, 0.0, 8.0]))
    up, low = between(mesh, first[1], None, 8.0)
    X = mesh.points
    m = ElasticModel(mesh, Elastic(E, NU))
    bottom = np.flatnonzero(np.abs(X[:, 2]) < 1e-9)
    left = np.flatnonzero((np.abs(X[:, 0]) < 1e-9) & (np.arange(len(X)) >= a.n_nodes))
    m.fix(bottom).fix(left, "xy")
    m.contact(*((low, up) if swap else (up, low)), friction=mu, name="c")
    F = np.zeros(m.n)
    top = np.flatnonzero((np.abs(X[:, 2] - 16.0) < 1e-9) & (X[:, 0] > 29.0))
    end = np.flatnonzero((np.abs(X[:, 2] - 16.0) < 1e-9) & (X[:, 0] < 1e-9))
    F[3 * top + 2], F[3 * end + 2] = -20000.0 / len(top), 3000.0 / len(end)
    m._extra_load("P", np.flatnonzero(F), F[F != 0.0])
    return m, up, low, bottom, left, F


def test_tf2_conditions_and_balance():
    s = lifted()[0].solve()
    c = s.touch["P"]["c"]
    b = s.balance("P")
    size = np.abs(s.displacement("P")).max()
    print("TF2", c.gap.min() / size, (c.press * c.gap).sum() / (c.press.sum() * size), b["force error"], b["moment error"], c.closed)
    assert c.gap.min() > -1e-10 * size and (c.press >= 0.0).all()
    assert np.abs(c.press * c.gap).max() < 1e-10 * c.press.max() * size
    assert b["force error"] < 1e-8 and b["moment error"] < 1e-8
    assert 0.05 < c.closed < 0.6
    np.testing.assert_allclose(c.force, [0.0, 0.0, 17000.0], atol=1e-6)
    other = lifted(swap=True)[0].solve()
    d = np.abs(other.displacement("P") - s.displacement("P")).max() / size
    print("TF2 swapped", d)
    assert d < 0.02


def grade(t, q):
    return np.expm1(q * t) / np.expm1(q)


def round_on_flat(element, n, plane, whole=False, q=6.0, load=1.0, mu=0.0):
    """A cylinder or a sphere of radius 50 on a block, both 25 wide and high; contact radius 1 by the closed form."""
    L, R, star = 25.0, 50.0, E / (1.0 - NU ** 2) / 2.0
    a, b = rectangle(n, n, 1.0, 1.0, element), rectangle(n + 3, n, 1.0, 1.0, element)
    if plane == "axisymmetric":
        P = 4.0 * star / (3.0 * R)
        p0 = (6.0 * P * star ** 2 / (math.pi ** 3 * R ** 2)) ** (1.0 / 3.0)
    else:
        P = math.pi * star / (4.0 * R)
        p0 = math.sqrt(P * star / (math.pi * R))

    def place(m, up):
        X = m.points
        x = L * (np.sign(X[:, 0] - 0.5) * grade(np.abs(2.0 * X[:, 0] - 1.0), q) if whole else grade(X[:, 0], q))
        y = L * grade(X[:, 1], q) if up else -L * grade(1.0 - X[:, 1], q)
        return replace(m, points=np.column_stack([x, y + (x ** 2 / (2.0 * R) * (1.0 - y / L) if up else 0.0)]))
    mesh, first = glued(place(a, False), place(b, True))
    X, f = mesh.points, mesh.boundary_facets()
    V = X[mesh.facet_nodes(f)]
    c = V.mean(axis=1)
    up = f[(f[:, 0] >= first[1]) & (np.abs(V[..., 1] - V[..., 0] ** 2 / (2.0 * R)).max(axis=1) < 1e-9) & (np.abs(c[:, 0]) < 3.5)]
    low = f[(f[:, 0] < first[1]) & (np.abs(c[:, 1]) < 1e-9) & (np.abs(c[:, 0]) < 4.5)]
    m = ElasticModel(mesh, Elastic(E, NU), plane=plane)
    m.contact(up, low, friction=mu, name="c", within=1.0)
    return m, L, P, p0


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6"])
@pytest.mark.parametrize("plane", ["axisymmetric", "strain"])
def test_tf3_hertz(element, plane):
    for n in (24, 40):
        m, L, P, p0 = round_on_flat(element, n, plane)
        m.fix(lambda x: np.abs(x[:, 1] + L) < 1e-9, "y")
        around = plane == "axisymmetric"
        if not around:
            m.fix(lambda x: np.abs(x[:, 0]) < 1e-9, "x")
        m.pressure(lambda x: np.abs(x[:, 1] - L) < 1e-5, P / (math.pi * L * L) if around else 0.5 * P / L, case="P")
        s = m.solve()
        c = s.touch["P"]["c"]
        on = c.status != 0
        a = math.sqrt(c.area[on].sum() / math.pi) if around else c.area[on].sum()
        x = np.sort(c.places[:, 0])
        cell = float(np.diff(x[(x > 0.6) & (x < 1.6)]).max()) * (1 if element == "Q4" else 2)
        print("TF3", element, plane, n, "p0", c.pressure.max() / p0, "a", a, "cell", cell, s.info["contact rounds"])
        assert c.press.sum() == pytest.approx(P if around else P / 2.0, rel=1e-3)
    assert c.pressure.max() == pytest.approx(p0, rel=0.03)
    assert abs(a - 1.0) < max(0.03, cell)


def test_tf4_partial_slip():
    mu, share = 0.3, 0.6
    m, L, P, p0 = round_on_flat("Q4", 96, "strain", whole=True, mu=mu)
    m.fix(lambda x: np.abs(x[:, 1] + L) < 1e-9)
    m.remote("T", lambda x: np.abs(x[:, 1] - L) < 1e-5, [0.0, L]).fix_remote("T", "rz")
    m.load_remote("T", force=[0.0, -P], case="press").load_remote("T", force=[share * mu * P, 0.0], case="push")
    s = m.solve().combined({"both": {"press": 1.0, "push": 1.0}})
    assert "push" in s.info["without a state"]
    c = s.touch["both"]["c"]
    x, q = c.places[:, 0], np.linalg.norm(c.friction, axis=1) / c.area
    inner = math.sqrt(1.0 - share)
    exact = mu * p0 * (np.sqrt(np.maximum(1.0 - x ** 2, 0.0)) - inner * np.sqrt(np.maximum(1.0 - (x / inner) ** 2, 0.0)))
    stuck = 0.5 * c.area[c.status == 1].sum()
    on = np.sort(x)
    cell = np.diff(on[(on > 0.4) & (on < 0.9)]).max()
    off = math.sqrt(((q - exact) ** 2 * c.area).sum() / (exact ** 2 * c.area).sum())
    print("TF4", stuck, inner, cell, off, c.held)
    assert abs(stuck - inner) < max(0.05 * inner, 0.5 * cell)
    assert off < 0.12
    assert np.linalg.norm(c.friction.sum(axis=0)) == pytest.approx(share * mu * P, rel=1e-3)


def test_tf5_nodes_on_nodes():
    """The older solver for flat faces with coincident nodes, Q4."""
    split = split_mesh(rectangle(8, 6, 4.0, 2.0, "Q4"), 1, 1.0)
    mesh = split.mesh
    f = mesh.boundary_facets()
    of = {tuple(sorted(v)): i for i, v in enumerate(mesh.facet_nodes(f).tolist())}
    low, up = (f[[of[tuple(sorted(v))] for v in faces.tolist()]] for faces in (split.minus_faces, split.plus_faces))
    m = ElasticModel(mesh, Elastic(1000.0, 0.3)).fix(lambda x: np.abs(x[:, 1]) < 1e-9).fix(lambda x: (np.abs(x[:, 0]) < 1e-9) & (x[:, 1] > 1.5), "x")
    m.pressure(lambda x: (np.abs(x[:, 1] - 2.0) < 1e-9) & (x[:, 0] > 2.9), 3.0, case="p")
    m.traction(lambda x: (np.abs(x[:, 1] - 2.0) < 1e-9) & (x[:, 0] < 0.6), [0.0, 0.5], case="p")
    held = m.reduce(["p"]).slaves
    old = solve_contact(m.problem, m.loads()[1][:, 0], Dirichlet([(held, np.zeros(len(held)))]), node_pairs(split))
    s = m.contact(up, low, name="c").solve()
    d = np.abs(s.vector("p") - old.u).max() / np.abs(old.u).max()
    print("TF5", d, s.touch["p"]["c"].closed)
    assert 0.1 < s.touch["p"]["c"].closed < 0.9
    assert d < 1e-8


@pytest.mark.skipif(CCX is None, reason="ccx (CalculiX) is not installed")
@pytest.mark.parametrize(("mu", "limit"), [(0.0, 0.01), (0.3, 0.03)])
def test_tf6_calculix(tmp_path: Path, mu, limit):
    m, up, low, bottom, left, F = lifted(mu=mu)
    u = m.solve().displacement("P")
    mesh = Mesh(m.mesh.points, m.mesh.cells, "T10", m.mesh.cell_tags, {"SLV": up, "MST": low}, {}, {})

    def ids(v):
        return "\n".join(str(i + 1) for i in v)
    text = (f"*MATERIAL, NAME=M\n*ELASTIC\n{E},{NU}\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n*NSET, NSET=BOT\n{ids(bottom)}\n"
            f"*NSET, NSET=LEF\n{ids(left)}\n*BOUNDARY\nBOT,1,3\nLEF,1,2\n*SURFACE INTERACTION, NAME=SI\n"
            "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=HARD\n" + (f"*FRICTION\n{mu},1.e8\n" if mu else "")
            + "*CONTACT PAIR, INTERACTION=SI, TYPE=MORTAR\nSLV, MST\n")
    step = ("*STEP, INC=200\n*STATIC\n0.2,1.\n*CLOAD\n" + "\n".join(f"{i // 3 + 1},{i % 3 + 1},{F[i]}" for i in np.flatnonzero(F))
            + "\n*NODE PRINT, NSET=NALL\nU\n*END STEP")
    p = deck(tmp_path, mesh, step, text)
    subprocess.run([CCX, "-i", p.stem], cwd=p.parent, capture_output=True, timeout=600, check=True)
    t = tables(p.with_suffix(".dat").read_text())
    v = t[next(k for k in reversed(t) if "displacements" in k)][:, 1:4]
    print("TF6", mu, np.abs(u - v).max() / np.abs(v).max())
    assert np.abs(u - v).max() < limit * np.abs(v).max()


@pytest.mark.parametrize(("element", "limit"), [("Q4", 5e-3), ("Q9", 1e-4)])
def test_tf7_a_press_fit(element, limit):
    a, b, c, d = 20.0, 30.0, 45.0, 0.03

    def ring(r0, r1, n):
        m = rectangle(n, 2, r1 - r0, 5.0, element)
        return replace(m, points=m.points + [r0, 0.0])
    mesh, first = glued(ring(a, b, 8), ring(b, c, 10))
    f = mesh.boundary_facets()
    on = f[np.abs(mesh.points[mesh.facet_nodes(f)][:, :, 0] - b).max(axis=1) < 1e-9]
    m = ElasticModel(mesh, Elastic(E, NU), plane="axisymmetric").fix(lambda x: np.abs(x[:, 1]) < 1e-9, "y")
    m.contact(on[on[:, 0] < first[1]], on[on[:, 0] >= first[1]], gap=-d, name="fit")
    m.pressure(lambda x: np.abs(x[:, 0] - c) < 1e-9, 1e-9)
    k = m.solve().touch["load"]["fit"]
    p = E * d / (b * ((c * c + b * b) / (c * c - b * b) + (b * b + a * a) / (b * b - a * a)))
    print("TF7", element, k.pressure.min() / p - 1.0, k.pressure.max() / p - 1.0)
    assert np.abs(k.pressure / p - 1.0).max() < limit


RIGID = pytest.mark.xfail(strict=True, reason=(
    "missed as registered: the slip points 4.8 (H8) and 3.9 degrees (T10) beside the push; the limit took the block for rigid, "
    "but it also widens under the pressure, and not all of it slides (FD_T03)"))


@pytest.mark.parametrize(("element", "direction"), [("H8", False), ("T10", False), pytest.param("H8", True, marks=RIGID),
                                                    pytest.param("T10", True, marks=RIGID)])
def test_tf8_friction_in_space(element, direction):
    a, b = box(3, 3, 1, 2.0, 2.0, 0.5, element), box(2, 2, 2, 1.0, 1.0, 1.0, element)
    mesh, first = glued(a, replace(b, points=b.points + [0.5, 0.5, 0.5]))
    up, low = between(mesh, first[1], None, 0.5)
    m = ElasticModel(mesh, Elastic(1000.0, 0.3)).fix(lambda x: np.abs(x[:, 2]) < 1e-9).contact(up, low, friction=0.4, name="c")

    def top(x):
        return np.abs(x[:, 2] - 1.5) < 1e-9
    way = np.array([0.6, 0.8, 0.0])
    m.pressure(top, 1.0, case="press").traction(top, 0.36 * way, case="hold").traction(top, 0.41 * way, case="slip")
    if direction:
        c = m.solve().combined({"holds": {"press": 1.0, "hold": 1.0}}).touch["holds"]["c"]
        mean = (c.slip * (c.area * (c.status == 2))[:, None]).sum(axis=0)
        angle = math.degrees(math.acos(mean @ way / np.linalg.norm(mean)))
        print("TF8 direction", element, angle)
        assert angle < 2.0
        return
    s = m.solve().combined({"holds": {"press": 1.0, "hold": 1.0}, "slides": {"press": 1.0, "slip": 1.0}})
    assert set(s.info["without a state"]) == {"hold", "slip", "slides"}
    c = s.touch["holds"]["c"]
    on = c.status == 2
    print("TF8", element, c.friction.sum(axis=0), on.sum(), c.told()["friction used"])
    np.testing.assert_allclose(c.friction.sum(axis=0), -0.36 * way, atol=1e-9)
    assert (np.linalg.norm(c.friction, axis=1) <= 0.4 * c.press * (1.0 + 1e-9) + 1e-15).all()
    assert on.any()
    # in one step from the pressed state every sliding node is held back exactly against its way (after the first run)
    one = solve_touching(m, 1).combined({"holds": {"press": 1.0, "hold": 1.0}})
    c, before = one.touch["holds"]["c"], one.touch["press"]["c"]
    on, step = c.status == 2, c.slip - before.slip
    along = (c.friction * step).sum(axis=1) / (np.linalg.norm(c.friction, axis=1) * np.linalg.norm(step, axis=1) + 1e-300)
    print("TF8 one step", on.sum(), along[on].max())
    assert on.any() and (along[on] < -1.0 + 1e-9).all()
    with pytest.raises(ContactStuck, match="no state"):
        ElasticModel(mesh, Elastic(1000.0, 0.3)).fix(lambda x: np.abs(x[:, 2]) < 1e-9).contact(up, low, friction=0.4).traction(
            top, [0.0, 0.0, 1.0]).solve()


def test_tf9_what_friction_remembers():
    def pushed():
        a = rectangle(24, 4, 12.0, 1.0, "Q4")
        mesh, first = glued(a, replace(rectangle(20, 4, 10.0, 1.0, "Q4"), points=rectangle(20, 4, 10.0, 1.0, "Q4").points + [0.0, 1.0]))
        up, low = between(mesh, first[1], None, 1.0)
        m = ElasticModel(mesh, Elastic(1000.0, 0.3)).fix(lambda x: np.abs(x[:, 1]) < 1e-9).contact(up, low, friction=0.3, name="c")
        m.pressure(lambda x: np.abs(x[:, 1] - 2.0) < 1e-9, 1.0, case="press")
        m.traction(lambda x: np.abs(x[:, 0] - 10.0) < 1e-9, [2.7, 0.0], case="pull")
        return m
    m = pushed()
    m.traction(lambda x: np.abs(x[:, 0] - 10.0) < 1e-9, [-2.7, 0.0], case="back")
    every = solve_touching(m, 40).combined({"on": {"press": 1.0, "pull": 1.0}, "off": {"press": 1.0, "pull": 1.0, "back": 1.0}})
    few = solve_touching(m, 1).combined({"on": {"press": 1.0, "pull": 1.0}})
    on, off = every.touch["on"]["c"], every.touch["off"]["c"]
    end = np.argmax(on.places[:, 0])
    a, b = np.linalg.norm(on.slip, axis=1), np.linalg.norm(few.touch["on"]["c"].slip, axis=1)
    print("TF9", on.slip[end], off.slip[end], a.max(), b.max(), np.abs(off.friction).max(), on.held)
    assert abs(off.friction.sum(axis=0)[0]) < 1e-9 and np.abs(off.friction).max() > 1e-3 * on.press.max()
    assert 0.0 < abs(off.slip[end, 0]) < 0.9 * abs(on.slip[end, 0])
    assert float((-on.friction * on.slip).sum()) > 0.0
    assert b.max() == pytest.approx(a.max(), rel=0.03)


FILE = """
name: two blocks
units: {length: mm, force: N}
thickness: 5
parts:
  under: {type: drawing, outline: {type: polygon, points: [[0, 0], [40, 0], [40, 10], [0, 10]], names: [floor, a, top, b]}}
  over: {type: drawing, outline: {type: polygon, points: [[0, 10], [40, 10], [40, 20], [0, 20]], names: [floor, a, top, b]}}
mesh: {size: 3, element: T6}
material: {E: 200000, nu: 0.3}
supports: [{type: fixed, where: under.floor}, {type: fixed, where: over.b, components: x}]
connections: [{type: contact, name: seat, from: over.floor, to: under.top, friction: 0.2}]
loads:
  press: [{type: force, where: over.top, force: [0, -2000]}]
  lift: [{type: force, where: over.a, force: [0, 300]}]
combinations: {both: {press: 1, lift: 1}}
results: [{contact: seat}]
"""


def test_tf10_from_a_file(tmp_path):
    p = tmp_path / "a.yaml"
    p.write_text(FILE + "limits: [{contact: seat, upper: 40 MPa}, {contact: seat, closed: 0.95}, {contact: seat, friction_used: 0.9}]\n")
    o = run_analysis(read_analysis(p))
    r = o.summary
    t = r["contacts"]["both"]["seat"]
    direct = o.model.solve().combined({"both": {"press": 1.0, "lift": 1.0}}).touch["both"]["seat"].told()
    print("TF10", t, [(v["what"], v["value"], v["verdict"]) for v in r["limits"]])
    assert t["normal force"] == pytest.approx(1700.0, rel=1e-9) and direct["largest pressure"] == pytest.approx(t["largest pressure"], rel=1e-9)
    assert any(f["code"] == "no_state" and "'lift'" in f["text"] for f in r["findings"])
    assert {"no_new_contact", "coulomb_friction"} <= {q["name"] for q in r["assumptions"]}
    assert r["results"][0]["cases"]["both"]["parts"][0] == "normal force"
    fields = o.fields()[0]
    assert fields["both pressure of seat"].max() == pytest.approx(t["largest pressure"], rel=1e-9)
    p.write_text(FILE + "solve: {error: 0.006}\n")
    fine = run_analysis(read_analysis(p)).summary
    print("TF10 refined", fine["refinement"]["rounds"][-1]["error"], fine["mesh"]["cells"], r["mesh"]["cells"])
    assert fine["refinement"]["reached"] and fine["mesh"]["cells"] > r["mesh"]["cells"]


@pytest.mark.parametrize(("old", "new", "at", "says"), [
    ("from: over.floor", "from: over.flor", "connections.0", "flor"),
    ("results: [{contact: seat}]", "results: [{contact: seal}]", "results.0.contact", 'no contact "seal"'),
    ("results: [{contact: seat}]", "limits: [{contact: seat}]", "limits.0", "needs one of upper"),
    ("results: [{contact: seat}]", "modes: 2", "modes", "whose contacts do not open"),
    ("results: [{contact: seat}]", "buckling: [press]", "buckling", "whose contacts do not open"),
])
def test_tf10_refused(tmp_path, old, new, at, says):
    p = tmp_path / "a.yaml"
    assert old in FILE
    p.write_text(FILE.replace("E: 200000, nu: 0.3", "E: 200000, nu: 0.3, rho: 7.8e-9").replace(old, new))
    with pytest.raises(ConfigError) as e:
        a = read_analysis(p)
        a.setup(a.mesher())
    assert any(q == at and says in t for q, t in e.value.errors), e.value.errors


def test_tf10_shared_nodes():
    m = box(2, 2, 2, 1.0, 1.0, 1.0, "H8")
    model = ElasticModel(m, Elastic(1.0, 0.3)).fix("back")
    with pytest.raises(ModelError, match="share nodes"):
        model.contact("left", "top")


def test_tf11_when_newton_goes_round(monkeypatch):
    """Found by demonstrator E (docs/foundations/prereg/FD_V08_demonstrators.md): a bolted joint with friction 0.1 was refused, since the
    choice of nodes that stick and slide went round in a circle. The slower method that takes over then gives the same states."""
    from toporlogy.fem.mesh import touching
    plain = lifted(mu=0.3)[0].solve().displacement("P")
    monkeypatch.setattr(touching, "_PATIENCE", 0)
    forced = lifted(mu=0.3)[0].solve().displacement("P")
    monkeypatch.undo()
    asked = []
    old = touching._Condensed._apart
    monkeypatch.setattr(touching._Condensed, "_apart", lambda self, *a: asked.append(a[-1]) or old(self, *a))
    here = Path(__file__).resolve().parents[2] / "examples" / "demonstrators"
    monkeypatch.syspath_prepend(str(here))
    import e_bolted_connection as e
    part = yaml.safe_load((here / "e_bolted_connection.yaml").read_text(encoding="utf-8"))["part"]
    s = run_analysis(read_analysis(e.joint(part, 5, 8, friction=0.1)), lambda q: None).solution
    b, t = s.balance("tighten"), s.touch["tighten"]
    over = max(float((np.linalg.norm(c.friction, axis=1) - 0.1 * c.press).max() / c.press.max()) for c in t.values() if c.mu)
    print("TF11", np.abs(forced - plain).max() / np.abs(plain).max(), asked, s.bolt("screw", "tighten")["tension"], b["force error"], over)
    assert np.abs(forced - plain).max() < 1e-8 * np.abs(plain).max()
    assert asked and s.bolt("screw", "tighten")["tension"] == pytest.approx(9000.0, rel=1e-9) and b["force error"] < 1e-8 and over < 1e-9
