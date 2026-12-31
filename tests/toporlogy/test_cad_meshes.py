"""Solids of STEP files and of shapes, meshed by gmsh.
Registered in docs/foundations/prereg/FD_C05_cad_meshes.md (CM1 to CM13)."""
import importlib.util
import subprocess
import sys
from dataclasses import replace
from math import pi
from pathlib import Path

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import analyse, check, run_analysis
from toporlogy.fem.mesh import cad
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.cad import CadSolid, NoKernel, cad_mesh, cad_solid
from toporlogy.fem.mesh.findings import check_mesh, one_cell_walls
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import MeshingError, TooManyCells
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.quality import cell_quality
from toporlogy.fem.mesh.recovery import recover_stress

sys.path.insert(0, str(Path(__file__).parent))
from _step_maker import VOLUMES  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "cad_bracket.yaml"
needs_gmsh = [pytest.mark.gmsh, pytest.mark.skipif(importlib.util.find_spec("gmsh") is None, reason="gmsh not installed")]


def gmsh_test(f):
    for m in needs_gmsh:
        f = m(f)
    return f


@pytest.fixture(scope="module")
def step(tmp_path_factory):
    folder = tmp_path_factory.mktemp("step")

    def make(name):
        p = folder / f"{name}.step"
        if not p.is_file():
            subprocess.run([sys.executable, str(Path(__file__).with_name("_step_maker.py")), name, str(p)], check=True, timeout=120)
        return p
    return make


def volume(m):
    return kn.geometry(m.ref, m.cell_points(), rule(m.ref.cell, 4)).dV.sum()


def edges(m, facets):
    """Lengths and middles of the edges of some facets, corner to corner."""
    P = m.points[m.facet_nodes(facets)[:, :3]]
    a, b = np.concatenate([P[:, i] for i in (0, 1, 2)]), np.concatenate([P[:, i] for i in (1, 2, 0)])
    return np.linalg.norm(a - b, axis=1), 0.5 * (a + b)


# ------------------------------------------------------------------------------------------------ CM1, CM2, CM3
SIZES = {"cylinder": 4.0, "plate": 12.0, "holed": 10.0, "octant": 6.0, "frustum": 4.0, "torus": 5.0, "rib": 8.0, "sheet": 5.0, "pinned": 10.0}


@gmsh_test
@pytest.mark.parametrize("name", list(VOLUMES))
def test_cm1_volumes_and_areas(step, name):
    m, s = cad_mesh(step(name), SIZES[name])
    want = VOLUMES[name]
    areas = [cad._areas(m, m.facet_sets[f.name]).sum() / f.area - 1 for f in s.faces]
    print(name, m.n_cells, "volume", volume(m) / want - 1, "kernel", sum(s.bodies.values()) / want - 1, "worst area", max(areas, key=abs), "worst cell", cell_quality(m).mean_ratio_min.min())
    assert abs(sum(s.bodies.values()) / want - 1) < 1e-9 and abs(volume(m) / want - 1) < 1e-3 and np.abs(areas).max() < 2e-3


@gmsh_test
@pytest.mark.parametrize("name", ["cylinder", "holed", "torus", pytest.param("octant", marks=pytest.mark.xfail(
    strict=True, reason="missed as registered: 2.4 % (limit 1.3 %); the limit was that of a cylinder, a sphere is round in two directions, 1 - (sin t / t)^2 = 2.3 %"))])
def test_cm2_straight_cells(step, name):
    m, s = cad_mesh(step(name), SIZES[name], "T4", arc=15.0)
    off = volume(m) / VOLUMES[name] - 1
    print(name, m.n_cells, off)
    assert m.element == "T4" and abs(off) < 0.013
    assert all(abs(cad._areas(m, m.facet_sets[f.name]).sum() / f.area - 1) < 0.013 for f in s.faces)


@gmsh_test
def test_cm3_faces_and_where_they_are(step):
    m, s = cad_mesh(step("plate"), 12.0)
    all_ = np.concatenate([m.facet_sets[f.name] for f in s.faces])
    assert len(np.unique(all_, axis=0)) == len(all_) == len(m.boundary_facets())
    round_ = [f for f in s.faces if f.kind == "cylinder"]
    assert len(s.faces) == 10 and len(round_) == 4 and all(abs(f.radius - 5) < 1e-9 for f in round_)
    for f in s.faces:
        X = m.points[np.unique(m.facet_nodes(m.facet_sets[f.name]))]
        if f.kind == "cylinder":
            off = np.hypot(X[:, 0] - f.centre[0], X[:, 1] - f.centre[1]) - 5
        else:
            k = int(np.argmin(np.ptp(X, axis=0)))
            off = X[:, k] - f.centre[k]
        assert np.abs(off).max() < 1e-4, f
    ball, t = cad_mesh(step("octant"), 6.0)
    for f in t.faces:
        X = np.linalg.norm(ball.points[np.unique(ball.facet_nodes(ball.facet_sets[f.name]))], axis=1)
        assert f.kind != "sphere" or np.abs(X - f.radius).max() < 2e-5
    for mesh in (m, ball):
        f = mesh.boundary_facets()
        g = kn.facet_geometry(cad.get("T6"), mesh.points[mesh.facet_nodes(f)], mesh.cell_centroids()[f[:, 0]], 6)
        assert abs(np.einsum("fqi,fqi,fq->", g.x, g.normal, g.dS) / (3 * volume(mesh)) - 1) < 1e-9


# ------------------------------------------------------------------------------------------------ CM4, CM5
@gmsh_test
def test_cm4_two_bodies(step):
    m, s = cad_mesh(step("pinned"), 10.0)
    own = kn.geometry(m.ref, m.cell_points(), rule(m.ref.cell, 4)).dV.sum(axis=1)
    got = sorted(float(own[m.region(k)].sum()) for k in m.regions)
    assert len(m.regions) == 2 and m.components()[0] == 1 and list(s.bodies) == list(m.regions)
    assert np.allclose(got, sorted([24000 - 360 * pi, 720 * pi]), rtol=1e-3)
    between = [f for f in s.faces if len(f.bodies) == 2]
    assert len(between) == 1 and abs(between[0].area - 120 * pi) < 1e-6
    f = m.facet_sets[between[0].name]
    assert not m.is_boundary(f).any() and abs(cad._areas(m, f).sum() / (120 * pi) - 1) < 2e-3


@gmsh_test
def test_cm5_units(step, tmp_path):
    p = step("holed")
    a, s = cad_mesh(p, 10.0)
    for u in (1e-3, 1 / 25.4):
        b, t = cad_mesh(p, 10.0 * u, factor=u)
        assert np.array_equal(a.cells, b.cells) and np.abs(b.points / u - a.points).max() < 1e-11
        assert abs(t.faces[-1].radius / u - 6) < 1e-9 and abs(sum(t.bodies.values()) / u ** 3 / sum(s.bodies.values()) - 1) < 1e-12
    text = p.read_text()
    assert text.count("SI_UNIT(.MILLI.,.METRE.)") == 1
    big = tmp_path / "metre.step"
    big.write_text(text.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)"))
    assert abs(sum(cad_solid(big).bodies.values()) / VOLUMES["holed"] / 1e9 - 1) < 1e-9
    spec = {"units": {"length": "m", "force": "N"}, "part": {"type": "step", "path": str(p)}, "mesh": {"size": "10 mm"}, "material": {"E": "200 GPa", "nu": 0.3},
            "supports": [{"type": "fixed", "where": {"x": "min"}}], "loads": [{"type": "traction", "where": {"x": "max"}, "value": ["1 MPa", 0, 0]}]}
    m = read_analysis(spec).mesher()
    assert np.array_equal(m.cells, a.cells) and abs(np.ptp(m.points[:, 0]) - 0.06) < 1e-9


# ------------------------------------------------------------------------------------------------ CM6
@gmsh_test
def test_cm6_sizes(step):
    p = step("holed")
    hole = next(f for f in cad_solid(p).faces if f.kind == "cylinder")
    m, _ = cad_mesh(p, 10.0, near={(hole.number,): 1.0}, growth=0.3)
    at_hole, _ = edges(m, m.facet_sets[hole.name])
    every, where = edges(m, m.boundary_facets())
    away = np.maximum(np.hypot(where[:, 0] - 30, where[:, 1] - 20) - 6, 0)
    allowed = np.minimum(1.0 + 0.3 * away, 10.0)
    print("cells", m.n_cells, "at the hole: mean", at_hole.mean(), "largest", at_hole.max(), "over what is allowed", (every / allowed).max())
    assert at_hole.max() < 1.6 and (every / allowed).max() < 1.6
    for arc in (30.0, 10.0):
        m, _ = cad_mesh(p, 10.0, arc=arc)
        n = m.facet_nodes(m.facet_sets[hole.name])[:, :3]
        q = np.arctan2(m.points[n, 1] - 20, m.points[n, 0] - 30)
        turn = np.abs((np.stack([q[:, 0] - q[:, 1], q[:, 1] - q[:, 2], q[:, 2] - q[:, 0]]) + pi) % (2 * pi) - pi)
        print("arc", arc, "largest turn", np.degrees(turn.max()))
        assert np.degrees(turn.max()) < 1.6 * arc


# ------------------------------------------------------------------------------------------------ CM7
def pulled(program, error, size=8.0):
    hole = {"type": "cylinder", "p0": [30, 20, -1], "p1": [30, 20, 11], "radius": 6}
    return {"part": {"type": "solid", "shapes": [{"type": "box", "lo": [0, 0, 0], "hi": [60, 40, 10]}, {**hole, "op": "cut"}], "faces": {"hole": hole}},
            "mesh": {"size": size, **({"program": "gmsh"} if program else {})}, "material": {"E": 70e3, "nu": 0.33},
            "supports": [{"type": "fixed", "where": {"x": "min"}, "components": "x"}, {"type": "fixed", "where": {"x": 0, "y": 0, "z": 0}, "components": "yz"},
                         {"type": "fixed", "where": {"x": 0, "y": 40, "z": 0}, "components": "z"}],
            "loads": {"pull": [{"type": "traction", "where": {"x": "max"}, "value": [100, 0, 0]}]}, **({"solve": {"error": error}} if error else {})}


def run(spec, folder=None):
    return run_analysis(read_analysis(spec, folder), say=lambda s: None)


@gmsh_test
def test_cm7_refinement_with_graded_cells():
    a, b, c = run(pulled(True, 0.03)), run(pulled(True, 0.01)), run(pulled(False, 0.03))
    u = [o.summary["cases"]["pull"]["largest displacement"] for o in (a, b, c)]
    n = [o.summary["mesh"]["unknowns"] for o in (a, b, c)]
    print("unknowns", n, "displacements over the finest", u[0] / u[1] - 1, u[2] / u[1] - 1, "stress", [o.summary["cases"]["pull"]["largest von Mises stress"] for o in (a, b, c)])
    assert all(o.summary["refinement"]["reached"] for o in (a, b, c))
    assert abs(u[0] / u[1] - 1) < 5e-3 and n[0] <= n[2] / 3


# ------------------------------------------------------------------------------------------------ CM8
@gmsh_test
@pytest.mark.parametrize(("size", "limits"), [
    pytest.param(2.0, (0.005, 0.02), marks=pytest.mark.xfail(strict=True, reason="missed as registered: 0.8 % in single displacements and 6 % in single stresses, 863 cells")),
    (1.0, (0.002, 0.02))])
def test_cm8_a_hollow_sphere(step, size, limits):
    """Inner pressure p, radii a and b (Lamé): u(a) = p a³/(b³ − a³)/E ((1 − 2ν) a + (1 + ν) b³/(2 a²)), σ_θ(a) = p (b³/(2 a³) + 1) a³/(b³ − a³)."""
    p, E, nu, a, b = 10.0, 1000.0, 0.3, 10.0, 20.0
    s = cad_solid(step("octant"))
    inner = next(f for f in s.faces if f.kind == "sphere" and abs(f.radius - a) < 1e-6)
    m, _ = cad_mesh(step("octant"), 2 * size, near={(inner.number,): size})
    model = ElasticModel(m, Elastic(E, nu))
    for k, f in ((k, f) for f in s.faces if f.kind == "plane" for k in range(3) if abs(f.centre[k]) < 1e-9):
        model.fix(f.name, "xyz"[k])
    o = model.pressure(inner.name, p).solve()
    c = a ** 3 / (b ** 3 - a ** 3) * p
    want_u, want_s = c / E * ((1 - 2 * nu) * a + (1 + nu) * b ** 3 / (2 * a ** 2)), c * (1 + b ** 3 / (2 * a ** 3))
    at = np.unique(m.facet_nodes(m.facet_sets[inner.name]))
    u = np.linalg.norm(o.displacement()[at], axis=1)
    r = recover_stress(o)
    on = np.isin(m.cells, at)
    T = r.full[on]
    X = m.points[m.cells[on]] / a
    A = np.zeros((len(T), 3, 3))
    for v, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))):
        A[:, i, j] = A[:, j, i] = T[:, v]
    hoop = 0.5 * (np.trace(A, axis1=1, axis2=2) - np.einsum("ni,nij,nj->n", X, A, X))
    print("cells", m.n_cells, "u", u.min() / want_u - 1, u.max() / want_u - 1, "hoop", hoop.min() / want_s - 1, hoop.max() / want_s - 1)
    assert np.abs(u / want_u - 1).max() < limits[0] and np.abs(hoop / want_s - 1).max() < limits[1]


# ------------------------------------------------------------------------------------------------ CM9
@gmsh_test
def test_cm9_thin_walls(step):
    m, _ = cad_mesh(step("sheet"), 5.0)
    share, t, place = one_cell_walls(m)
    said = [f for f in check_mesh(m) if f.code == "one_cell_wall"]
    print("sheet", m.n_cells, share, t, said[0].text)
    assert abs(volume(m) / 1600 - 1) < 1e-9 and share > 0.8 and abs(t - 1) < 1e-9 and place is not None and said[0].level == "note" and "the thinnest 1;" in said[0].text
    fine, _ = cad_mesh(step("sheet"), 0.4, "T4", most=1e6)
    assert one_cell_walls(fine)[0] < 0.05 and not [f for f in check_mesh(fine) if f.code == "one_cell_wall"]
    r, s = cad_mesh(step("rib"), 5.0)
    high = r.cell_centroids()[:, 2] > 10
    assert abs(volume(r) / 16600 - 1) < 1e-9 and high.any() and abs(kn.geometry(r.ref, r.cell_points()[high], rule("tet", 4)).dV.sum() / 600 - 1) < 1e-9
    own = {"part": {"type": "solid", "shapes": [{"type": "box", "lo": [0, 0, 0], "hi": [40, 40, 1]}, {"type": "box", "lo": [0, 19.5, 1], "hi": [40, 20.5, 40]}]}, "mesh": {"size": 5}, "material": {"E": 1, "nu": 0.3}, "modes": 0,
           "loads": [{"type": "traction", "where": {"z": "max"}, "value": [1, 0, 0]}]}
    with pytest.raises(ConfigError, match="thinner than a|inside the lattice"):
        read_analysis(own).mesher()


def test_cm9_walls_of_hand_made_meshes():
    assert one_cell_walls(box(8, 8, 1, 8.0, 8.0, 0.5, "T10"))[:2] == (pytest.approx(64 * 2 / (128 + 16)), pytest.approx(0.5))
    for n in (2, 3):
        assert one_cell_walls(box(8, 8, n, 8.0, 8.0, 1.0, "T4"))[0] == 0.0
    flat = check_mesh(box(8, 8, 1, 8.0, 8.0, 0.5, "T4"))
    assert [f.level for f in flat if f.code == "one_cell_wall"] == ["warning"]


# ------------------------------------------------------------------------------------------------ CM10
def brick():
    m = box(3, 2, 2, 3.0, 2.0, 2.0, "T10")
    faces, names = [], {"left": 4.0, "right": 4.0, "bottom": 6.0, "top": 6.0, "back": 6.0, "front": 6.0}
    sets = {}
    for i, (k, a) in enumerate(names.items(), 1):
        sets[f"face{i}"] = m.facet_sets[k]
        faces.append(cad.CadFace(i, "plane", a, (0.0, 0.0, 0.0), None, (1,)))
    m = replace(m, facet_sets=sets, regions={"body1": 0})
    return m, CadSolid(tuple(faces), {"body1": 12.0}, (0, 0, 0), (3, 2, 2), "hand")


def test_cm10_bad_meshes_are_refused():
    m, s = brick()
    cad._complete(m, s)
    gone = replace(m, facet_sets={k: v for k, v in m.facet_sets.items() if k != "face3"})
    with pytest.raises(MeshingError, match="face3: plane, area 6, .* no cells"):
        cad._complete(gone, s)
    with pytest.raises(MeshingError, match="face2: plane, area 4, .* an area of 2"):
        cad._complete(replace(m, facet_sets={**m.facet_sets, "face2": m.facet_sets["face2"][::2]}), s)
    with pytest.raises(MeshingError, match="body1 has the volume 12.5, and 12 in the mesh"):
        cad._complete(m, replace(s, bodies={"body1": 12.5}))
    X = m.points.copy()
    inside = np.setdiff1d(np.arange(len(X)), m.boundary_nodes())
    k = next(int(n) for n in inside if n not in m.cells[:, :4])                          # the middle of an edge inside the brick
    X[k] += [1.4, 0.9, -0.8]
    bad = replace(m, points=X)
    assert cell_quality(bad).scaled_jacobian_min.min() < 0
    good = cad.straightened(bad)
    assert cell_quality(good).scaled_jacobian_min.min() > 0 and np.abs(good.points - m.points).max() < 1e-12
    X = m.points.copy()
    X[m.cells[0, 0]] += [5.0, 5.0, 5.0]
    with pytest.raises(MeshingError, match="turned inside out, the first near"):
        cad.straightened(replace(m, points=X))


# ------------------------------------------------------------------------------------------------ CM11
@gmsh_test
def test_cm11_two_meshers_one_part():
    a, b = run(pulled(True, None, 4.0)), run(pulled(False, None, 2.5))
    v = [volume(o.model.mesh) for o in (a, b)]
    hole = [cad._areas(o.model.mesh, o.model.mesh.facet_sets["hole"]).sum() for o in (a, b)]
    u = [o.summary["cases"]["pull"]["largest displacement"] for o in (a, b)]
    print("cells", a.model.mesh.n_cells, b.model.mesh.n_cells, "volume", v[0] / v[1] - 1, "hole", hole[0] / (120 * pi) - 1, hole[1] / (120 * pi) - 1, "u", u[0] / u[1] - 1)
    assert abs(v[0] / v[1] - 1) < 0.01 and all(abs(h / (120 * pi) - 1) < 0.01 for h in hole) and abs(u[0] / u[1] - 1) < 0.01
    shapes = [{"kind": "cone", "op": "add", "values": {"p0": [0, 0, 0], "p1": [0, 0, 12], "r0": 8, "r1": 4}}, {"kind": "ball", "op": "cut", "values": {"center": [0, 0, 0], "radius": 3}},
              {"kind": "torus", "op": "add", "values": {"center": [0, 0, 6], "ring": 6, "tube": 1.5, "axis": [0, 0, 1]}}, {"kind": "box", "op": "intersect", "values": {"lo": [0, -20, -20], "hi": [20, 20, 20]}}]
    s = cad_solid(shapes, 0.2)
    assert abs(cad_solid([shapes[0]], 0.2).bodies["body1"] / (448 * pi) - 1) < 1e-9 and 200 * pi < sum(s.bodies.values()) < 300 * pi and abs(s.lo[0]) < 1e-6


# ------------------------------------------------------------------------------------------------ CM12
def file_with(path, **more):
    return {"part": {"type": "step", "path": str(path), **more}, "mesh": {"size": 10}, "material": {"E": 1, "nu": 0.3}, "supports": [{"type": "fixed", "where": {"x": "min"}}],
            "loads": [{"type": "traction", "where": {"x": "max"}, "value": [1, 0, 0]}]}


@gmsh_test
def test_cm12_mistakes(step, tmp_path):
    p = step("holed")
    (tmp_path / "no.step").write_text("solid of nothing")
    known = file_with(p, names={"bore": 7})

    def wrong(spec, place, text):
        with pytest.raises(ConfigError, match=text) as e:
            read_analysis(spec, tmp_path)
        assert any(at == place for at, _ in e.value.errors), e.value.errors
    wrong(file_with("missing.step"), "part.path", "there is no file")
    wrong(file_with("no.step"), "part.path", "gmsh")
    wrong(file_with(step("surface")), "part.path", "no solid body")
    wrong(file_with(p, names={"bore": 99}), "part.names.bore", "there is no face 99; the solid has 7")
    wrong(file_with(p, names={"face3": 1}), "part.names.face3", "have already")
    wrong(file_with(p, names={"bore": "seven"}), "part.names.bore", "expected integer")
    wrong({**known, "mesh": {"size": 10, "near": {"boar": 1}}}, "mesh.near.boar", 'did you mean "bore"')
    wrong({**known, "mesh": {"size": 10, "program": "own"}}, "mesh.program", "read by gmsh")
    wrong({**known, "mesh": {"size": 10, "element": "H8"}}, "mesh.element", "T4, T10")
    wrong({**known, "mesh": {}}, "mesh.size", "missing")
    wrong({**pulled(False, None), "mesh": {"size": 8, "near": {"hole": 1}}}, "mesh.near", "one size")
    grown = pulled(True, None)
    grown["part"]["shapes"][0] = {"type": "grown", "shape": {"type": "box", "lo": [0, 0, 0], "hi": [60, 40, 10]}, "by": 1}
    wrong(grown, "part.shapes.0", "without mesh.program")
    with pytest.raises(ConfigError, match="more than 200000 cells"):
        read_analysis({**known, "mesh": {"size": 0.2}}).mesher()
    with pytest.raises(TooManyCells):
        cad_mesh(p, 10.0, near={(7,): 0.1}, most=500)
    with pytest.raises(MeshingError, match="did not finish within 0 s"):
        cad_solid(p, wait=0.01)
    with pytest.raises(ValueError, match="T4 or T10"):
        cad_mesh(p, 1.0, "H8")
    with pytest.raises(ValueError, match="positive"):
        cad_mesh(p, 0.0)
    with pytest.raises(MeshingError, match="kernel builds"):
        cad_solid([{"kind": "prism", "op": "add", "values": {}}])


def test_cm12_without_gmsh(monkeypatch, tmp_path):
    """The worker says that there is no gmsh; the file is told what to install."""
    (tmp_path / "a.step").write_text("ISO-10303-21;")
    worker = tmp_path / "worker.py"
    worker.write_text("import sys\nsys.exit('import: No module named gmsh')\n")
    monkeypatch.setattr(cad, "__file__", str(tmp_path / "cad.py"))
    worker.rename(tmp_path / "cad_worker.py")
    with pytest.raises(NoKernel, match="pip install"):
        cad_solid(tmp_path / "a.step")
    with pytest.raises(ConfigError, match="needs gmsh"):
        read_analysis(file_with("a.step"), tmp_path)


def test_cm12_near_for_cells_of_one_size():
    with pytest.raises(ConfigError, match="with program: gmsh they need not"):
        read_analysis({**pulled(False, None), "mesh": {"size": 8, "near": {"hole": 1}}})


def test_cm12_a_pin_along_its_bore():
    m = box(4, 4, 4, 1.0, 1.0, 1.0, "T10")
    model = ElasticModel(m, Elastic(1.0, 0.3))
    with pytest.raises(ModelError, match="points more along the bore"):
        model.bearing("top", [1.0, -1e-9 - 0.1, 0.0])
    model.bearing("top", [0.3, -1.0, 0.0])
    assert any("a pin cannot press" in w for w in model.warnings)


# ------------------------------------------------------------------------------------------------ CM13
@gmsh_test
def test_cm13_the_example(tmp_path):
    said = []
    assert check(EXAMPLE, said.append) == 0
    text = "\n".join(said)
    assert "face6: cylinder of radius 9, area 565.487" in text and "= bore" in text and text.count("= holes") == 4 and "45610.1" in text
    o = analyse(EXAMPLE, tmp_path / "out", say=lambda s: None)[0]
    print([(v["what"], v["value"], v["verdict"]) for v in o.summary["limits"]], o.summary["mesh"])
    assert [v["verdict"] for v in o.summary["limits"]] == ["PASS", "PASS"] and o.summary["mesh"]["made by"].startswith("gmsh ")
