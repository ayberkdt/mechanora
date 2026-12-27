"""BR — brittle parts until they are broken (preregistration: docs/foundations/prereg/FD_F07_breaking.md)."""
import copy
import math
from dataclasses import replace

import numpy as np
import pytest
import yaml

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.drawing import Outline, polygon
from toporlogy.core.phase_field import cohesive_degradation
from toporlogy.execution.analyse import analyse, describe, run_analysis
from toporlogy.execution.part_breaking import breaking_limit
from toporlogy.fem.mesh.breaking import Breaking, until_it_breaks
from toporlogy.fem.mesh.crack_front import open_crack, stress_intensities
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.planar import SizeField, mesh_outline
from toporlogy.fem.mesh.problem import ElasticProblem

E, S0, GF = 30e3, 3.0, 0.1


def energy_is_kept(r, within=0.15):
    print("BR7", np.diff(r.dissipated).min() / r.dissipated[-1], r.dissipated[-1] / r.crack[-1])
    assert np.diff(r.dissipated).min() > -1e-6 * r.dissipated[-1] and abs(r.dissipated[-1] / r.crack[-1] - 1.0) < within
    assert np.all(np.diff(r.crack) > 0.0) and np.all(np.diff(r.left) < 1e-9) and r.left[0] == 1.0


def bar(width, h, loaded, space=False):
    """Half of a bar of 100 mm; its section is smallest at the plane of symmetry."""
    L, H, nick = 100.0, 4.0, 0.04
    m = box(int(L / h), int(H / h), 1, L, H, 2.0) if space else rectangle(int(L / h), int(H / h), L, H, "Q4")
    P = m.points.copy()
    P[:, 1] *= 1.0 - nick * np.exp(-(P[:, 0] / 6.0) ** 2)
    M = ElasticModel(replace(m, points=P), Elastic(E, 0.0), **({} if space else {"plane": "stress", "thickness": 2.0}))
    M.roller("left").roller("bottom")
    if space:
        M.fix("back" if "back" in M.mesh.facet_sets else {"z": 0}, "z")
    M = M.traction("right", [1.0] + [0.0] * (M.dim - 1), case="pull") if loaded else M.fix("right", "x", 0.01, case="pull")
    A = 2.0 * H
    r = Breaking(M, S0, GF, width).run("pull", until=5e-3, step=GF * A / 80.0)
    F = r.factor * A if loaded else 2.0 * r.stored / r.factor / 0.01
    way = r.moved / A if loaded else r.moved * 0.01
    s, A = F / A / (1.0 - nick), A * (1.0 - nick)
    opening = 2.0 * (way - F / (A / (1.0 - nick)) * L / E)
    return r, s, opening, A


@pytest.mark.parametrize("loaded", [False, True])
def test_br1_br2_a_bar(loaded):
    tops = []
    for width, h in ((8.0, 1.0), (4.0, 0.5)):
        r, s, w, A = bar(width, h, loaded)
        off = np.abs(s - np.maximum(S0 * (1.0 - w * S0 / (2.0 * GF)), 0.0)).max() / S0
        tops.append(s.max())
        print("BR1", loaded, width, s.max() / S0, off, r.crack[-1] / (GF * A / 2.0), r.ended, r.turns, len(s))
        assert r.ended == "broken" and s.max() == pytest.approx(S0, rel=0.02)
        assert off < 0.08 and 0.98 < r.crack[-1] / (GF * A / 2.0) < 1.12
        energy_is_kept(r)
    print("BR2", tops[0] / tops[1] - 1.0)
    assert tops[0] == pytest.approx(tops[1], rel=0.01)


def test_br9_a_bar_in_space():
    r, s, _, A = bar(8.0, 2.0, True, space=True)
    print("BR9", s.max() / S0, r.crack[-1] / (GF * A / 2.0))
    assert s.max() == pytest.approx(S0, rel=0.02) and r.ended == "broken"


def strip(h, height=60.0, nu=0.2, element="Q4", way=0.01):
    """Even cells, a slot of one cell to the middle."""
    nx, ny = round(100.0 / h), 2 * round(height / h / 2) + 1
    m = rectangle(nx, ny, 100.0, height, element)
    c, hy = m.cell_centroids(), height / ny
    cells = m.cells[~((np.abs(c[:, 1] - height / 2) < 0.51 * hy) & (c[:, 0] < 50.0))]
    used, new = np.unique(cells), np.full(m.n_nodes, -1)
    new[used] = np.arange(len(used))
    M = ElasticModel(Mesh(m.points[used], new[cells], element), Elastic(E, nu), plane="strain")
    M.fix(lambda x: np.abs(x[..., 1]) < 1e-9, "y").fix(lambda x: np.abs(x[..., 1]) + np.abs(x[..., 0]) < 1e-9, "x")
    return M.fix(lambda x: np.abs(x[..., 1] - height) < 1e-9, "y", way, case="pull"), hy


def test_br3_stiffness_that_is_left():
    M, _ = strip(4.0, element="T3")
    b = Breaking(M, S0, 0.03, 12.0)
    r = b.run("pull")
    assert b.nq == 1 and len(r.kept) >= 5
    m, D = M.mesh, np.asarray(M.problem.D)
    names, F = M.loads()
    red = M.reduce(["pull"])
    u0 = np.asarray(red.u0).reshape(M.n_total, -1)[:, 0]
    work = []
    for d in r.damage[np.linspace(0, len(r.kept) - 1, 5).astype(int)]:
        g = cohesive_degradation(d[m.cells].mean(axis=1), b.a1, 1e-6)[0]
        K = ElasticProblem(m, g[:, None, None] * D).K
        free = np.asarray(red.masters)
        from scipy.sparse.linalg import spsolve
        u = u0.copy()
        u[free] = spsolve(K[free][:, free].tocsc(), -(K @ u0)[free])
        work.append(float(u @ (K @ u)))
    left = r.left[np.array(r.kept)[np.linspace(0, len(r.kept) - 1, 5).astype(int)]]
    print("BR3", left, np.array(work) / work[0] - left)
    np.testing.assert_allclose(np.array(work) / work[0], left, rtol=1e-8)


def test_br4_a_long_crack():
    strength, W, H, a = 10.0, 900.0, 1800.0, 300.0
    o = Outline(polygon([[0, 0], [W, 0], [W, H], [0, H]], ["bottom", "right", "top", "left"]))
    o.line(polygon([[0, H / 2], [a, H / 2]], closed=False), "slit")

    def model(mesh):
        M = ElasticModel(open_crack(mesh, mesh.facet_sets["slit"], "crack", below=True), Elastic(E, 0.2), plane="stress")
        M.fix(lambda x: np.abs(x[..., 1]) < 1e-9, "y").fix(lambda x: np.abs(x[..., 1]) + np.abs(x[..., 0]) < 1e-9, "x")
        return M.traction("top", [0.0, 1.0], case="pull").traction("bottom", [0.0, -1.0], case="pull")
    fine = SizeField(120.0, 0.3, [[a, H / 2]], [2.0])
    K = float(stress_intensities(model(mesh_outline(o, fine, "T6")).solve("direct"), "crack", "pull")[0].mean[0, 0])
    x = np.arange(a - 6.0, a + 50.0, 0.4)
    near = SizeField(120.0, 0.35, np.vstack([np.column_stack([x, np.full(len(x), H / 2 + y)]) for y in (-4.0, -2.0, 0.0, 2.0, 4.0)]), np.full(5 * len(x), 0.45))
    m = model(mesh_outline(o, near, "T3"))
    r = Breaking(m, strength, GF, 2.0, ("crack",)).run("pull", until=0.9)
    want = math.sqrt(E * GF) / K
    print("BR4", m.mesh.n_cells, K, r.load.max(), want, r.load.max() / want, r.peak, len(r.load), r.ended, r.cells_over_width)
    assert 0 < r.peak < len(r.load) - 1 and r.load.max() == pytest.approx(want, rel=0.05)


def test_br4_quadratic_cells():
    """Added after the first run: displacements of second degree, and two widths of the crack, in cells that are even around its way."""
    strength, W, H, a = 10.0, 900.0, 1800.0, 300.0
    o = Outline(polygon([[0, 0], [W, 0], [W, H], [0, H]], ["bottom", "right", "top", "left"]))
    o.line(polygon([[0, H / 2], [a, H / 2]], closed=False), "slit")
    want, out = math.sqrt(E * GF) / 54.870304, []
    for width, h in ((3.0, 1.0), (2.0, 0.67)):
        x, y = np.meshgrid(np.arange(a - 3.0 * width, a + 25.0, 0.9 * h), np.arange(-9.0, 9.0, 0.9 * h))
        mesh = mesh_outline(o, SizeField(120.0, 0.35, np.column_stack([x.ravel(), H / 2 + y.ravel()]), np.full(x.size, h)), "T6")
        M = ElasticModel(open_crack(mesh, mesh.facet_sets["slit"], "crack", below=True), Elastic(E, 0.2), plane="stress")
        M.fix(lambda x: np.abs(x[..., 1]) < 1e-9, "y").fix(lambda x: np.abs(x[..., 1]) + np.abs(x[..., 0]) < 1e-9, "x")
        M.traction("top", [0.0, 1.0], case="pull").traction("bottom", [0.0, -1.0], case="pull")
        r = Breaking(M, strength, GF, width, ("crack",)).run("pull", until=0.95)
        energy_is_kept(r, 0.03)
        out.append(float(r.load.max()) / want)
    print("BR4 T6", out)
    assert out == pytest.approx([1.0, 1.0], abs=0.05) and out[0] == pytest.approx(out[1], rel=0.01)


def test_br5_against_a_crack_band():
    M, h = strip(2.5, nu=0.0, way=0.02)
    p = PartHistory(M, IsotropicDamage(E / 3.0, E / 2.0, S0, 0.03, h))
    s = p.run({"pull": Course([0, 1], [0, 1])}, 0.02, {"end": 0.5}, smallest=1e-4)
    band = max(max(abs(v[1]) for v in q["reactions"].values()) for q in s.log)
    M, _ = strip(1.0, nu=0.0)
    r = Breaking(M, S0, 0.03, 4.0).run("pull", until=0.3)
    top = float((2.0 * r.stored / r.factor / 0.01).max())
    print("BR5", band, top, top / band - 1.0)
    assert top == pytest.approx(band, rel=0.05)


def test_br6_half_of_a_strip():
    """A crack of 40 mm in the middle of a strip of 100 mm."""
    out = []
    for half in (True, False):
        nx, ny, lo = (25, 31, 0.0) if half else (50, 31, -50.0)
        m = rectangle(nx, ny, 50.0 if half else 100.0, 62.0, "Q4", origin=(lo, 0.0))
        c = m.cell_centroids()
        cells = m.cells[~((np.abs(c[:, 1] - 31.0) < 1.01) & (np.abs(c[:, 0]) < 20.0))]
        used, new = np.unique(cells), np.full(m.n_nodes, -1)
        new[used] = np.arange(len(used))
        M = ElasticModel(Mesh(m.points[used], new[cells], "Q4"), Elastic(E, 0.2), plane="strain")
        M.fix(lambda x: np.abs(x[..., 1]) < 1e-9, "y").fix(lambda x: np.abs(x[..., 0]) < 1e-9, "x")
        M.fix(lambda x: np.abs(x[..., 1] - 62.0) < 1e-9, "y", 0.01, case="pull")
        r = Breaking(M, S0, 0.03, 8.0).run("pull", step=0.5 * 0.03 * 8.0 * (1.0 if half else 2.0))
        energy_is_kept(r)
        out.append((r.load.max(), r.crack[-1] * (2.0 if half else 1.0)))
    print("BR6", out)
    assert out[0][0] == pytest.approx(out[1][0], rel=0.01) and out[0][1] == pytest.approx(out[1][1], rel=0.05)


BEAM = """
name: beam
units: {length: mm, force: N}
part:
  type: drawing
  outline: {type: polygon, points: [[0, 0], [6, 0], [60, 0], [114, 0], [120, 0], [120, 30], [70, 30], [50, 30], [0, 30]], names: [a, "", "", b, "", "", stamp, "", ""]}
  lines: {notch: [[60, 0], [60, 10]]}
plane: stress
thickness: 10
mesh: {size: 8}
material: {E: 30 GPa, nu: 0.2, fracture: {strength: 3 MPa, energy: 0.05 N/mm}}
cracks: {notch: {face: notch}}
supports: [{type: fixed, where: a, components: y}, {type: fixed, where: b, components: y}, {type: fixed, where: {x: 120, y: 0}, components: x, name: c}]
loads: {press: [{type: force, where: stamp, force: [0, -100 N]}]}
breaking: [{case: press, width: 2.5 mm, first: 5 mm, until: 0.1}]
"""


def test_br8_from_a_file(tmp_path):
    raw = yaml.safe_load(BEAM)
    raw["limits"] = [{"breaking": "press", "lower": 1.0}, {"breaking": "press", "lower": 50.0}]
    (tmp_path / "beam.yaml").write_text(yaml.safe_dump(raw))
    o, folder, code = analyse(tmp_path / "beam.yaml", tmp_path / "out", lambda s: None)
    t = o.summary["breaking"][0]
    print("BR8", t["carries"], t["uncertainty"], t["rounds"], t["ended"], [q["verdict"] for q in o.summary["limits"]], [f["code"] for f in o.summary["findings"]])
    assert t["ended"] == "broken" and len(t["rounds"]) == 2 and [q["verdict"] for q in o.summary["limits"]] == ["PASS", "FAIL"] and code == 1
    at = {"what": "", "lower": t["carries"], "safety": 1.0}
    assert breaking_limit(t, at)["verdict"] == "UNVERIFIED" and "open" in breaking_limit(t, at)["why"]
    assert breaking_limit({**t, "ended": "steps"}, {**at, "lower": 1e3})["verdict"] == "UNVERIFIED"
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "Breaking under press" in page and (folder / "breaking_press.vtu").stat().st_size > 10_000
    assert any("the part carries" in line for line in describe(o.summary))
    assert t["path"]["left"][-1] < 0.1 and max(t["path"]["load"]) == t["carries"]
    assert np.hypot(t["began"][0] - 60.0, t["began"][1] - 10.0) < 5.0 and "energy_of_the_crack" not in [f["code"] for f in o.summary["findings"]]


def test_br8_a_support_that_breaks_out():
    """Added after the first run: a block that stands on two points and is pressed in the middle."""
    raw = yaml.safe_load(BEAM)
    raw["part"] = {"type": "drawing", "outline": {"type": "polygon", "points": [[0, 0], [20, 0], [20, 20], [12, 20], [8, 20], [0, 20]], "names": ["", "", "", "stamp", "", ""]}}
    raw["supports"] = [{"type": "fixed", "where": {"x": 0, "y": 0}, "components": "y", "name": "a"}, {"type": "fixed", "where": {"x": 20, "y": 0}, "components": "xy", "name": "b"}]
    raw.update(mesh={"size": 2}, breaking=[{"case": "press", "width": 2, "first": 2}])
    del raw["cracks"]
    s = run_analysis(read_analysis(raw, ".")).summary
    t = s["breaking"][0]
    print("BR8 block", t["carries"], t["energy"], t["began"], [f["code"] for f in s["findings"]])
    assert "energy_of_the_crack" in [f["code"] for f in s["findings"]] and t["began"][1] < 2.0


def test_br8_refusals():
    raw = yaml.safe_load(BEAM)

    def changed(**kw):
        r = copy.deepcopy(raw)
        r.update(kw)
        return r
    two = {"materials": {"part": raw["material"], "other": raw["material"]}}
    for bad, says in ((changed(material={"E": 3e4, "nu": 0.2}), "needs material.fracture"), (changed(breaking=[{"case": "pull"}]), "a load case is needed: press"),
                      (changed(history={"step": 0.1, "report": {"end": 1}}), "does not go together with history"),
                      (changed(limits=[{"breaking": "pull", "lower": 1}]), "no case \"pull\""), ({**{k: v for k, v in raw.items() if k != "material"}, **two}, "of one material"),
                      (changed(mesh={"size": 8, "thin": True}), "mesh.thin"), (changed(breaking=[{"case": "press", "until": 2}]), "breaking.0.until")):
        with pytest.raises(ConfigError) as e:
            read_analysis(bad, ".")
        assert says in str(e.value), (says, str(e.value))
    with pytest.raises(ConfigError, match="too large"):
        run_analysis(read_analysis(changed(breaking=[{"case": "press", "width": 60}]), "."))
    M, _ = strip(10.0)
    for bad, says in (((0.0, 1.0, 1.0), "positive"), ((S0, 0.03, 90.0), "small beside")):
        with pytest.raises(ModelError, match=says):
            Breaking(M, *bad)
    with pytest.raises(ModelError, match="no load case"):
        Breaking(M, S0, 0.03, 20.0).run("push")
    r = Breaking(M, S0, 0.03, 20.0).run("pull", steps=3)
    assert r.ended == "steps" and "3 steps" in r.why and len(r.load) == 4
    with pytest.raises(ModelError, match="not smaller"):
        until_it_breaks(lambda h: M.mesh, lambda m: M, S0, 0.03, 4.0, first=2.0)
