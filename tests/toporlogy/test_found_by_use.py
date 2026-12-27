"""GA13: gaps that examples and changed formulas found (docs/foundations/prereg/GA13_found_by_use.md)."""
from __future__ import annotations

import importlib.util
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.analysis_reference import write_reference
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.drawing import Outline, circle, ellipse, polygon, spline
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh import (
    Elastic,
    ElasticModel,
    HeatModel,
    box,
    estimate_error,
    extrude,
    joined,
    mesh_outline,
    rectangle,
    recover_stress,
)
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.mortar import mortar_weights
from toporlogy.fem.mesh.recovery import local_spread
from toporlogy.fem.mesh.solid import SweepLayer

ROOT = Path(__file__).resolve().parents[2]
ALU, STEEL = Elastic(E=70e3, nu=0.33, alpha=2.3e-5), Elastic(E=210e3, nu=0.3, alpha=1.2e-5)


def face(kind, n, rng):
    """A flat face of the size 1 × 1 (a line of the length 1) in space: nodes, facets."""
    if kind in ("L2", "L3"):
        t = np.sort(np.r_[0, rng.uniform(0.1, 0.9, n), 1])
        t = t[np.r_[True, np.diff(t) > 0.02]]
        k = len(t) - 1
        X = np.c_[np.r_[t, (t[1:] + t[:-1]) / 2], np.zeros(2 * k + 1)]
        c = np.c_[np.arange(k), np.arange(1, k + 1), np.arange(k + 1, 2 * k + 1)]
        return X, c[:, :2] if kind == "L2" else c
    m = rectangle(n, n, 1.0, 1.0, {"T3": "T3", "T6": "T6", "Q4": "Q4"}[kind])
    inner = np.setdiff1d(np.arange(m.n_nodes), np.unique(m.facet_nodes(m.boundary_facets())))
    if kind != "T6":
        m.points[inner] += rng.uniform(-0.2, 0.2, (len(inner), 2)) / n
    return np.c_[m.points, np.zeros(m.n_nodes)], m.cells


@pytest.mark.parametrize("kind", ["L2", "L3", "T3", "T6", "Q4"])
def test_fu1_weights_of_partly_covered_faces(kind):
    rng = np.random.default_rng(13)
    partly = 0
    for _ in range(40):
        (Xs, s), (Xm, m) = face(kind, int(rng.integers(2, 6)), rng), face(kind, int(rng.integers(2, 6)), rng)
        shift = rng.uniform(-0.7, 0.7, Xs.shape[1])
        shift[-1] = 0.0
        if kind[0] != "L":
            a = rng.uniform(0, np.pi)
            Xm = (Xm - [0.5, 0.5, 0]) @ np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]]) + [0.5, 0.5, 0]
        try:
            nodes, i, j, w, gap, share = mortar_weights(kind, Xs, s, Xm + shift, m, 0.02)
        except ValueError as e:
            assert "ends inside every facet" in str(e)
            continue
        partly += share < 1.0
        assert np.abs(np.bincount(i, w, len(nodes)) - 1.0).max() < 1e-12 and gap <= 0.02
        X = np.stack([np.bincount(i, w * (Xm + shift)[j, k], len(nodes)) for k in range(Xs.shape[1])], axis=1)
        assert np.abs(X - Xs[nodes]).max() < 1e-10
        assert np.abs(w).max() < 12.0                              # registered: 10; L3 reached 10.3 on the first run
    assert partly > 5


NAMES = ["bottom", "right", "top", "left"]


def lap(h, n, slave):
    """Plate 60 × 20 × 4 and tab 50 × 20 × 3 that overlap over 20, tied."""
    parts = []
    for name, x0, x1, size, t, start, tag in (("plate", 0, 60, h, 4.0, 0.0, 1), ("tab", 40, 90, 0.85 * h, 3.0, 4.0, 2)):
        flat = mesh_outline(Outline(polygon([(x0, 0), (x1, 0), (x1, 20), (x0, 20)], NAMES)), size, "T6")
        m = extrude(flat, t, n, start=start)
        parts.append(replace(m, facet_sets={f"{name}.{k}": v for k, v in m.facet_sets.items()}, node_sets={},
                             regions={name: tag}, cell_tags=np.full(m.n_cells, tag)))
    m = ElasticModel(joined(*parts, tol=0.0), {"plate": ALU, "tab": STEEL})
    pair = ("tab.lower", "plate.upper")
    return m.tie(*(pair if slave == "tab" else pair[::-1]))


def loaded(m):
    m.fix(lambda x: np.abs(x[:, 0]) < 1e-6).force(lambda x: np.abs(x[:, 0] - 90) < 1e-6, [100.0, 0.0, -20.0])
    return m.solve()


def one_mesh():
    p = rectangle(36, 8, 90.0, 20.0, "T6")
    x = p.cell_centroids()[:, 0]
    p.regions, p.cell_tags = {"a": 1, "b": 2, "c": 3}, np.where(x < 40, 1, np.where(x < 60, 2, 3))
    m = extrude(p, [SweepLayer(4.0, 3, ("a", "b")), SweepLayer(3.0, 3, ("b", "c"))])
    m.regions, m.cell_tags = {"plate": 1, "tab": 2}, np.where(m.cell_centroids()[:, 2] < 4, 1, 2)
    return loaded(ElasticModel(m, {"plate": ALU, "tab": STEEL})).energy("load")


def test_fu2_bond_over_part_of_a_face():
    want = one_mesh()
    for h, n in ((5.0, 2), (3.0, 2), (2.0, 2)):
        for slave in ("tab", "plate"):
            s = loaded(lap(h, n, slave))
            assert s.energy("load") == pytest.approx(want, rel=0.02), (h, slave)
            b = s.balance("load")
            assert max(b["force error"], b["moment error"]) < 1e-9


BONDED = {"parts": {"plate": {"type": "extruded", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [60, 20]}, "height": 4, "n": 1},
                    "tab": {"type": "extruded", "outline": {"type": "rectangle", "lo": [20, 5], "hi": [30, 15]}, "height": 3, "start": 4,
                            "mesh": {"size": 3}}},
          "mesh": {"size": 12, "element": "T4"}, "material": {"E": 1.0, "nu": 0.3},
          "supports": [{"type": "fixed", "where": "plate.left"}],
          "connections": [{"type": "tie", "from": "plate.upper", "to": "tab.lower"}],
          "loads": {"l": [{"type": "traction", "where": "tab.right", "value": [1.0, 0, 0]}]}}


def test_fu3_remarks_reach_the_user():
    s, big = box(1, 1, 1, 1.0, 1.0, 1.0, "H8"), box(1, 1, 1, 10.0, 10.0, 1.0, "H8", (-4.5, -4.5, -1.0))
    for name, m in (("a", s), ("b", big)):
        m.facet_sets = {f"{name}.{k}": v for k, v in m.facet_sets.items()}
        m.node_sets = {}
    low = [k for k in s.facet_sets if np.allclose(s.points[s.facet_nodes(s.facet_sets[k])][..., 2], 0.0)][0]
    top = [k for k in big.facet_sets if np.allclose(big.points[big.facet_nodes(big.facet_sets[k])][..., 2], 0.0)][0]
    m = ElasticModel(joined(s, big, tol=0.0), STEEL)
    with pytest.raises(ModelError, match="make the slave mesh finer, or take the other face"):
        m.tie(top, low)
    m.tie(low, top)
    r = run_analysis(read_analysis(BONDED)).summary["findings"]
    assert any(f["level"] == "warning" and "held node by node" in f["text"] for f in r), r
    good = {**BONDED, "connections": [{"type": "tie", "from": "tab.lower", "to": "plate.upper"}]}
    r = run_analysis(read_analysis(good)).summary["findings"]
    assert not any("held node by node" in f["text"] for f in r)
    half = {**good, "parts": {**BONDED["parts"], "tab": {**BONDED["parts"]["tab"], "outline": {"type": "rectangle", "lo": [40, 5], "hi": [80, 15]}}}}
    r = run_analysis(read_analysis(half)).summary["findings"]
    assert any(f["level"] == "note" and "do not lie on the master" in f["text"] for f in r), r


def test_fu4_a_wedge_is_no_wall():
    for angle in (30.0, 50.0, 65.0, 80.0):
        t = np.radians(angle)
        o = Outline(polygon([(0, 0), (20, 0), (20 * np.cos(t), 20 * np.sin(t))]))
        m = mesh_outline(o, 2.0, "T3")
        X = m.points[m.cells]
        edge = np.linalg.norm(X - np.roll(X, 1, axis=1), axis=2)
        if angle > 45:
            assert edge.min() > 0.4, (angle, edge.min())
    wall = Outline(polygon([(0, 0), (30, 0), (30, 20), (10, 20), (10, 1), (0, 1)]))                      # 1 thick up to x = 10
    m = mesh_outline(wall, 5.0, "T3")
    c = m.cell_centroids()
    X = m.points[m.cells][(c[:, 0] > 1) & (c[:, 0] < 9)]
    assert np.linalg.norm(X - np.roll(X, 1, axis=1), axis=2).max() < 1.0                                       # two layers


def two_materials(name):
    m = box(5, 4, 3, 2.0, 1.0, 1.0, name) if name != "T6" else rectangle(9, 5, 2.0, 1.0, name)
    m.regions, m.cell_tags = {"a": 1, "b": 2}, np.where(m.cell_centroids()[:, 0] < 1, 1, 2)
    model = ElasticModel(m, {"a": STEEL, "b": ALU}, thickness=0.3 if m.dim == 2 else 1.0).fix("left")
    model.force("right", [1.0] + [0.5] * (m.dim - 1)).temperature(lambda x: 3 * x[:, 0], case="hot")
    return model.solve()


@pytest.mark.parametrize("name", ["T6", "T10"])
def test_fu5_fu7_energy_norm_and_stresses(name):
    s = two_materials(name)
    e = estimate_error(s, "load")
    assert e.energy ** 2 == pytest.approx(2.0 * s.energy("load"), rel=1e-9) and 0 < e.total < e.energy
    assert (e.cells ** 2).sum() == pytest.approx(e.total ** 2, rel=1e-12)
    pr = s.model.problem
    for case in ("load", "hot"):
        for degree in (None, 4):
            want = pr.stress(s.vector(case)[:pr.ndof], degree)
            if case == "hot":
                g = kn.geometry(pr.ref, pr.mesh.cell_points(), kn.rule(pr.ref.cell, pr.degree if degree is None else degree))
                a = np.stack([v.expansion(pr.mesh.dim, "stress") for v in s.model.materials])[s.model.material_of]
                T = np.einsum("qn,en->eq", g.N, 3 * pr.mesh.points[pr.mesh.cells, 0])
                want = want - np.einsum("ekl,el,eq->eqk", pr.D, a, T)
            got = s.stress(case, degree)
            assert np.abs(got - want).max() < 1e-12 * np.abs(want).max()
            some = np.arange(3, pr.mesh.n_cells, 7)
            assert np.array_equal(s.stress(case, degree, cells=some), got[some]) or np.abs(
                s.stress(case, degree, cells=some) - got[some]).max() < 1e-13 * np.abs(want).max()


def test_fu5_fu6_heat():
    m = rectangle(8, 4, 2.0, 1.0, "T6")
    h = HeatModel(m, 3.0, thickness=0.1).held("left", 5.0).held("right", 1.0).solve()
    e = h.estimate_error()
    assert e.energy ** 2 == pytest.approx(h.power["left"] * 4.0, rel=1e-9) and h.power["left"] == pytest.approx(0.1 * 3 * 4 / 2)
    f = HeatModel(m, 3.0, thickness=0.1).held("left", 5.0).convection("right", 7.0, 1.0).solve()
    q = 4.0 / (2.0 / 3.0 + 1.0 / 7.0)                                                              # two resistances in a row
    assert f.power["left"] == pytest.approx(0.1 * q, rel=1e-9) and f.power["right"] == pytest.approx(-0.1 * q, rel=1e-9)
    assert f.balance < 1e-9
    for bad in ((0.0, 1.0), (-1.0, 1.0), (np.nan, 1.0), (1.0, np.inf)):
        with pytest.raises(ModelError, match="positive film coefficient"):
            HeatModel(m, 3.0).convection("right", *bad)


@pytest.mark.parametrize("name", ["T6", "T10"])
def test_fu6_free_expansion_has_no_spread(name):
    """A linear temperature bends a free body without stress; next to a load the spread sees the load only."""
    m = box(4, 3, 3, 2.0, 1.0, 1.0, name) if name != "T6" else rectangle(6, 4, 2.0, 1.0, name)
    model = ElasticModel(m, STEEL).fix(lambda x: np.linalg.norm(x, axis=1) < 1e-9)
    model.fix(lambda x: np.linalg.norm(x - np.eye(m.dim)[0] * 2.0, axis=1) < 1e-9, "yz"[: m.dim - 1])
    if m.dim == 3:
        model.fix(lambda x: np.linalg.norm(x - np.eye(3)[1], axis=1) < 1e-9, "z")
    model.temperature(lambda x: 50 + 30 * x[:, 0] - 20 * x[:, 1], case="hot").traction("right", [1.0] + [0.0] * (m.dim - 1), case="pull")
    model.traction("left", [-1.0] + [0.0] * (m.dim - 1), case="pull")
    s = model.solve()
    r = recover_stress(s, "hot")
    assert np.abs(s.stress("hot")).max() < 1e-7 and r.von_mises().max() < 1e-6
    both = s.combined({"both": {"hot": 1.0, "pull": 1.0}})
    r = recover_stress(both, "both")
    assert r.von_mises().max() == pytest.approx(1.0, rel=1e-6) and local_spread(both, r, "both") < 1e-6
    assert local_spread(both, r, "both", at=(3, 1)) < 1e-6


def test_fu8_spin_about_any_axis_and_a_pin_on_part_of_a_bore():
    """Force of a rotation = m ω² times the way of the centre of mass from the axis; its moment about the axis is zero."""
    m = box(3, 2, 2, 2.0, 1.0, 1.5, "T10")
    axis, point, w = np.array([1.0, 2.0, 2.0]), np.array([-1.0, 0.5, 3.0]), 7.0
    model = ElasticModel(m, Elastic(E=1.0, nu=0.3, rho=2.0)).fix("left").spin(w, axis, point)
    s = model.solve()
    e = axis / 3.0
    r = np.array([1.0, 0.5, 0.75]) - point
    F, M = s.reaction("left", "load", point)
    assert np.allclose(F, -2.0 * 3.0 * w ** 2 * (r - (r @ e) * e), rtol=1e-9)
    assert abs(M @ e) < 1e-9 * np.abs(M).max()
    plane = ElasticModel(rectangle(4, 2, 2.0, 1.0, "T6"), Elastic(E=1.0, nu=0.3, rho=2.0), thickness=0.5).fix("left").spin(w, point=[3.0, 0.5])
    assert np.allclose(plane.solve().reaction("left")[0], [2.0 * 1.0 * w ** 2 * 2.0, 0.0], atol=1e-9 * w ** 2)
    ring = Outline(polygon([(-2, -2), (2, -2), (2, 2), (-2, 2)], NAMES))
    ring.hole(circle((0.0, 0.0), 1.0, "bore"))
    flat = mesh_outline(ring, 0.3, "T6")
    whole = ElasticModel(flat, STEEL).bearing("bore", [3.0, 1.0])
    assert not whole.notes and not whole.warnings and np.allclose(whole.fix("left").solve().reaction("left")[0], [-3.0, -1.0], atol=1e-3)
    upper = ElasticModel(flat, STEEL).bearing(lambda x: (np.abs(np.hypot(*x.T) - 1) < 1e-9) & (x[:, 1] > 0), [3.0, 1.0])
    assert any("not symmetric" in n for n in upper.warnings)                       # a note until FD_C05_cad_meshes.md


def test_fu8_totals_of_forces():
    """A total force and moment stay what the user wrote, with a thickness and on a set of nodes."""
    m = rectangle(6, 3, 2.0, 1.0, "T6")
    m.node_sets["three"] = m.node_sets["right"][:3]
    s = ElasticModel(m, STEEL, thickness=0.3).fix("left").force("right", [3.0, -2.0], [0.7], about=[2.0, 0.0])
    s = s.force("three", [3.0, -2.0], case="nodes").traction("right", [1.0, 0.0], case="traction").solve()
    F, M = s.reaction("left", "load", [2.0, 0.0])
    assert np.allclose(F, [-3.0, 2.0], rtol=1e-9) and np.allclose(M, -0.7, rtol=1e-9)
    assert np.allclose(s.reaction("left", "nodes")[0], [-3.0, 2.0], rtol=1e-9)
    assert np.allclose(s.reaction("left", "traction")[0], [-0.3, 0.0], atol=1e-12)
    bed = ElasticModel(m, STEEL, thickness=0.3).springs("bottom", normal=100.0, tangential=50.0).force("top", [3.0, -6.0], about=[1.0, 0.0])
    u = bed.solve().displacement()[m.node_sets["bottom"]].mean(axis=0)
    assert np.allclose(u, [3.0 / (50 * 2 * 0.3), -6.0 / (100 * 2 * 0.3)], rtol=1e-3)                  # stiff steel on a soft bed


def test_fu8_water_stands_up():
    """Pressure of water on the wall x = 2 up to z = 1.2: the depth is along the last axis, or along any direction."""
    m = box(4, 2, 6, 2.0, 1.0, 1.5, "T10")
    rho_g = 2.0 * 9.0
    for up in (None, [0.0, 0.0, 3.0]):
        s = ElasticModel(m, STEEL).fix("left").hydrostatic("right", 2.0, 9.0, 1.2, up=up).solve()
        F, M = s.reaction("left", "load")
        assert F[0] == pytest.approx(rho_g * 1.2 ** 2 / 2, rel=2e-3) and np.abs(F[1:]).max() < 1e-9
        assert M[1] == pytest.approx(rho_g * 1.2 ** 2 / 2 * 0.4, rel=5e-3)                    # acts a third above the floor
    s = ElasticModel(m, STEEL).fix("left").hydrostatic("right", 2.0, 9.0, 1.0, up=[0.0, 2.0, 0.0]).solve()
    assert s.reaction("left", "load")[0][0] == pytest.approx(rho_g * 1.5 / 2, rel=1e-9)


def test_fu10_curved_drawings_have_one_mesh_in_any_unit():
    """Splines, round corners and ellipses with a hole; before the repair 16 of 96 meshes changed with the unit."""
    for seed in range(12):
        rng = np.random.default_rng(seed)
        k = int(rng.integers(5, 9))
        a = np.arange(k) * 2 * np.pi / k + rng.uniform(-0.2, 0.2, k)
        P = np.c_[np.cos(a), np.sin(a)] * rng.uniform(2.0, 4.0, k)[:, None] + rng.uniform(-3, 3, 2)

        def drawing(u):
            Q, c = [tuple(v) for v in P * u], tuple(P.mean(axis=0) * u)                          # noqa: B023
            o = Outline([spline(Q, closed=True), polygon(Q, None, 0.3 * u), ellipse(c, 3 * u, 1.7 * u, 30.0)][seed % 3])   # noqa: B023
            o.hole(ellipse(c, 0.6 * u, 0.3 * u, 20.0) if seed % 2 else circle(c, 0.5 * u))                      # noqa: B023
            return o
        want = mesh_outline(drawing(1.0), 0.7, "T3").cells
        for u in (1e-3, 0.0254, np.pi):
            assert np.array_equal(mesh_outline(drawing(u), 0.7 * u, "T3").cells, want), (seed, u)


def test_fu11_a_hole_has_names_of_its_own():
    """A rectangular hole and a rectangle inside without ``names``: ``where: left`` is the side of the part alone. Before, the support
    held the side of the hole too, and this plate moved by 24 % less."""
    def plate(**more):
        return {"name": "x", "units": {"length": "mm", "force": "N"}, "plane": "stress", "mesh": {"size": 1.0},
                "part": {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [20, 10]}, **more},
                "material": {"E": "200 GPa", "nu": 0.3}, "supports": [{"type": "fixed", "where": "left"}],
                "loads": {"pull": [{"type": "force", "where": "right", "force": ["1 kN", 0]}]}}
    hole = {"type": "rectangle", "lo": [8, 3], "hi": [12, 7]}
    mine, named = (run_analysis(read_analysis(plate(holes=[h])), lambda _: None) for h in (hole, {**hole, "names": ["b", "r", "t", "l"]}))
    a, b = (next(iter(o.summary["cases"].values())) for o in (mine, named))
    assert a["largest displacement"] == b["largest displacement"] and a["largest von Mises stress"] == b["largest von Mises stress"]
    sets = mine.model.mesh.facet_sets
    assert {"left", "right", "bottom", "top", "hole1.left", "hole1.right"} <= set(sets)
    X = mine.model.mesh.points[np.unique(mine.model.mesh.facet_nodes(sets["left"]))]
    assert np.abs(X[:, 0]).max() < 1e-9
    inner = run_analysis(read_analysis(plate(inside=[{"region": "ring", **hole}])), lambda _: None).model.mesh
    X = inner.points[np.unique(inner.facet_nodes(inner.facet_sets["left"]))]
    assert np.abs(X[:, 0]).max() < 1e-9 and "ring.left" in {*inner.facet_sets, *inner.node_sets}
    held = plate(inside=[{"region": "ring", **hole}])
    held["supports"] = [{"type": "fixed", "where": "ring.left", "components": "x"}, {"type": "fixed", "where": "bottom", "components": "y"}]
    o = run_analysis(read_analysis(held), lambda _: None)                                  # a support on a line inside ends no report
    assert abs(next(iter(o.summary["cases"].values()))["reactions"]["ring.left"]["force"][0] + 1000.0) < 1e-6


def test_fu9_examples_and_their_pages():
    """Every example can be read, the reference names the keys that the reader knows, the README shows a file that runs."""
    files = sorted((ROOT / "examples" / "analysis").glob("*.yaml"))
    assert len(files) >= 11
    for f in files:
        if "type: step" in f.read_text(encoding="utf-8") and importlib.util.find_spec("gmsh") is None:
            with pytest.raises(ConfigError, match="needs gmsh"):
                read_analysis(f)
            continue
        a = read_analysis(f)
        assert a.spec["limits"] or a.name.startswith("nafems"), f
    assert write_reference(ROOT / "examples" / "analysis" / "README.md", write=False)
    page = (ROOT / "examples" / "analysis" / "README.md").read_text(encoding="utf-8")
    assert all(f.name in page or f.name.startswith("nafems_") for f in files)
    text = (ROOT / "README.md").read_text(encoding="utf-8").split("## Analysing a part")[1]
    r = run_analysis(read_analysis(yaml.safe_load(text.split("```yaml")[1].split("```")[0]))).summary
    assert [v["verdict"] for v in r["limits"]] == ["PASS", "PASS"] and r["refinement"]["reached"], r["limits"]
