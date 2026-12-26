"""GA9: heat conduction and fields in analyses (docs/foundations/prereg/GA9_heat_and_fields.md)."""
from __future__ import annotations

import copy
import json

import numpy as np
import pytest
import yaml
from scipy.optimize import brentq

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.formulas import Formula
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.drawing import Outline, path, polygon
from toporlogy.core.vtu import read_vtu
from toporlogy.execution.analyse import analyse, check, run_analysis
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh import box, rectangle
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import extrude


def series(x, y, a=0.6, b=1.0, k=52.0, h=750.0, bottom=100.0, terms=400):
    """Exact temperature of NAFEMS T4: insulated at x = 0, held at y = 0, film to 0 at x = a and y = b."""
    out = 0.0
    for n in range(terms):
        lam = brentq(lambda v, n=n: v * np.sin(v * a) - h / k * np.cos(v * a), n * np.pi / a + 1e-12, (n + 0.5) * np.pi / a)
        A = np.sin(lam * a) / lam / (a / 2 + np.sin(2 * lam * a) / (4 * lam))
        # [cosh λ(b−y) + h/(kλ) sinh λ(b−y)] / [the same at y = 0], without overflow
        c = h / (k * lam)
        f = lambda s: np.exp(lam * (s - b)) * ((1 + c) + (1 - c) * np.exp(-2 * lam * s)) / 2
        out += bottom * A * np.cos(lam * x) * f(b - y) / f(b)
    return out


def t4(mesh):
    m = HeatModel(mesh, 52.0)
    return m.held("bottom", 100.0).convection("right", 750.0, 0.0).convection("top", 750.0, 0.0).solve()


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9"])
def test_he1_convection_from_a_plate(element):
    """NAFEMS T4: 18.25 at (0.6, 0.2) by the benchmark; the series is exact."""
    exact = series(0.6, 0.2)
    assert exact == pytest.approx(18.25, abs=0.02)
    o = Outline(polygon([(0, 0), (0.6, 0), (0.6, 1.0), (0, 1.0)], ["bottom", "right", "top", "left"])).point((0.6, 0.2), "E")
    s = t4(mesh_outline(o, 0.04, element, near={"E": 0.01, "right": 0.02}))
    n = s.model.mesh.node_sets["E"][0]
    assert s.T[n] == pytest.approx(exact, rel=5e-3 if s.model.mesh.ref.degree == 1 else 1e-3)
    assert s.balance < 1e-9 and s.power["bottom"] > 0 > s.power["right"] + s.power["top"]


def pipe(element="T6", h=0.05):
    """Quarter of a pipe, radii 1 and 2."""
    o = Outline(path((1.0, 0.0), {"to": (2.0, 0.0), "name": "low"}, {"to": (0.0, 2.0), "centre": (0, 0), "name": "outer"},
                     {"to": (0.0, 1.0), "name": "side"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "inner"}))
    return mesh_outline(o, h, element, layers=0.0)


def test_he2_error_estimate_and_order():
    """T = ln(2/r)/ln 2 in a pipe: order of the energy error, and the estimate of it."""
    err, est, n = [], [], []
    for h in (0.25, 0.125, 0.0625):
        s = HeatModel(pipe("T6", h), 3.0).held("inner", 1.0).held("outer", 0.0).solve()
        m = s.model
        from toporlogy.fem.mesh import kernels as kn
        from toporlogy.fem.mesh.quadrature import rule
        g = kn.geometry(m.mesh.ref, m.mesh.cell_points(), rule("tri", 6))
        exact = 3.0 / np.log(2.0) * g.x / (g.x ** 2).sum(axis=2)[..., None]
        d = s.flux(6) - exact
        err.append(np.sqrt((d ** 2 * g.dV[..., None]).sum() / (exact ** 2 * g.dV[..., None]).sum()))
        est.append(s.estimate_error().relative)
        n.append(m.mesh.n_nodes)
        assert s.power["inner"] == pytest.approx(3.0 * np.pi / 2 / np.log(2.0), rel=20 * err[-1] ** 2 + 1e-9)
    assert -2 * np.polyfit(np.log(n), np.log(err), 1)[0] == pytest.approx(2.0, abs=0.25)
    assert all(0.8 < e / t < 1.2 for e, t in zip(est, err, strict=True))


def test_he3_sources_fluxes_regions_and_space():
    mesh = box(6, 3, 3, 3.0, 1.0, 1.0, "T10")
    left = mesh.cell_centroids()[:, 0] < 1.0
    mesh.regions, mesh.cell_tags = {"a": 1, "b": 2}, np.where(left, 1, 2)
    # k = 2 up to x = 1, then 5; source 4 in b; 10 leaves at x = 0 (held), nothing at x = 3
    s = HeatModel(mesh, {"a": 2.0, "b": 5.0}).held("left", 7.0).source(4.0, "b").solve()
    x = mesh.points[:, 0]
    want = np.where(x <= 1.0, 7.0 + 4.0 * x, 11.0 + (8.0 * (x - 1.0) - 2.0 * (x - 1.0) ** 2) / 5.0)
    assert np.abs(s.T - want).max() < 1e-9 and s.power["left"] == pytest.approx(-8.0, rel=1e-10)
    q = s.smooth_flux()
    inside = np.abs(mesh.points[mesh.cells][..., 0] - 1.0) > 1e-9
    assert np.abs(q[..., 0] - np.where(mesh.points[mesh.cells][..., 0] < 1.0, -8.0, -8.0 + 4.0 * (mesh.points[mesh.cells][..., 0] - 1.0)))[inside].max() < 1e-8
    f = HeatModel(mesh, {"a": 2.0, "b": 5.0}).held("left", 0.0).flux("right", lambda p: 3.0 * p[:, 1]).solve()
    assert f.power["right"] == pytest.approx(1.5, rel=1e-12) and f.balance < 1e-9
    g = HeatModel(mesh, {"a": 2.0, "b": 5.0}).held("left", lambda p: 1 + p[:, 1]).source(lambda p: p[:, 0]).solve()
    assert g.power["source"] == pytest.approx(4.5, rel=1e-12) and g.balance < 1e-9
    plate = HeatModel(rectangle(4, 2, 2.0, 1.0, "Q9"), 1.0, thickness=0.1).held("left", 1.0).held("right", 0.0).solve()
    assert plate.power["left"] == pytest.approx(0.05, rel=1e-12)


def test_he4_thermal_stress_of_a_pipe():
    """Hot inside, plane strain: hoop stress of Timoshenko and Goodier's thick cylinder with a logarithmic temperature."""
    mesh, E, nu, alpha, T = pipe("T6", 0.06), 200e3, 0.3, 1.2e-5, 100.0
    h = HeatModel(mesh, 40.0).held("inner", T).held("outer", 0.0).solve()
    m = ElasticModel(mesh, Elastic(E=E, nu=nu, alpha=alpha), plane="strain").fix("low", "y").fix("side", "x").temperature(h.T)
    from toporlogy.fem.mesh.recovery import recover_stress
    r = recover_stress(m.solve())
    a, b, L = 1.0, 2.0, np.log(2.0)

    def hoop(q):
        return E * alpha * T / (2 * (1 - nu) * L) * (1 - np.log(b / q) - a ** 2 / (b ** 2 - a ** 2) * (1 + b ** 2 / q ** 2) * L)
    low = mesh.node_sets["low"]
    x, s = mesh.points[low, 0], r.nodal()[low, 1]
    assert np.abs(s - hoop(x)).max() < 0.01 * np.abs(hoop(np.array([a, b]))).max()


HOT = """
name: hot
units: {length: mm, force: N}
part:
  type: extruded
  outline: {type: rectangle, lo: [0, 0], hi: [60, 20]}
  holes: [{type: circle, centre: [45, 10], radius: 5, name: bore}]
  height: 8
  n: 2
mesh: {size: 5}
material: {E: 210 GPa, nu: 0.3, alpha: 1.2e-5, k: 45 W/m/K}
supports: [{type: fixed, where: left}]
heat:
  boundaries:
    - {type: temperature, where: left, value: 293 K, name: wall}
    - {type: flux, where: bore, value: 4e4 W/m^2}
    - {type: convection, where: [top, bottom], h: 100 W/m^2/K, ambient: 300 K, name: air}
  reference: 293 K
loads:
  hot: [{type: temperature, from: heat}]
  wind: [{type: pressure, where: upper, field: "0.02 * x / 60"}]
results: [{temperature: max}, {temperature: mean, where: right}, {temperature: max, at: [60, 10, 4]}]
limits: [{temperature: max, upper: 600 K}, {temperature: min, lower: 400 K}]
"""


def test_he5_from_a_file(tmp_path):
    (tmp_path / "hot.yaml").write_text(HOT)
    o, folder, code = analyse(tmp_path / "hot.yaml", tmp_path / "out", lambda s: None)
    r = json.loads((folder / "results.json").read_text(encoding="utf-8"))
    mesh = o.model.mesh
    h = HeatModel(mesh, 45.0).held("left", 293.0).flux("bore", 40.0)                              # W/m² = 1e-3 N/(mm s)
    h = h.convection(np.vstack([mesh.facet_sets["top"], mesh.facet_sets["bottom"]]), 0.1, 300.0).solve()
    assert np.abs(o.heat.T - h.T).max() < 1e-9 * 293
    assert r["heat"]["heat into the part"]["bore"] == pytest.approx(2 * np.pi * 5 * 8 * 40.0, rel=2e-3)
    assert abs(sum(r["heat"]["heat into the part"].values())) < 1e-8 * r["heat"]["heat into the part"]["bore"]
    m = ElasticModel(mesh, Elastic(E=210e3, nu=0.3, alpha=1.2e-5)).fix("left").temperature(h.T - 293.0, case="hot")
    m.pressure("upper", lambda x: 0.02 * x[:, 0] / 60, case="wind")
    s = m.solve()
    assert np.abs(o.solution.U - s.U).max() < 1e-8 * np.abs(s.U).max()
    values = [v["cases"]["heat"]["value"] for v in r["results"]]
    assert values[0] == pytest.approx(h.T.max(), rel=1e-12) and values[1] == pytest.approx(h.T[mesh.node_sets["right"]].mean(), rel=1e-12)
    assert [q["verdict"] for q in r["limits"]] == ["PASS", "FAIL"] and code == 1
    v = read_vtu(folder / "fields.vtu")
    assert np.abs(v.point_data["temperature"] - h.T).max() < 1e-9 * 293 and v.point_data["heat flux"].shape == (mesh.n_nodes, 3)
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "heat into the part" in page and '"name":"temperature"' in page
    # conduction alone: no E, no supports, no loads
    d = yaml.safe_load(HOT)
    for key in ("supports", "loads"):
        del d[key]
    d["material"] = {"k": "45 W/m/K"}
    alone = run_analysis(read_analysis(d))
    assert alone.solution is None and np.array_equal(alone.heat.T, o.heat.T) and alone.summary["cases"] == {}
    (tmp_path / "alone.yaml").write_text(yaml.safe_dump(d))
    assert check(tmp_path / "alone.yaml", lambda s: None) == 0


def test_he6_formulas():
    X = np.random.default_rng(0).uniform(0.1, 2.0, (50, 3))
    x, y, z = X.T
    for text, want in (("100 * exp(-z / 20) + 0.5 * r", 100 * np.exp(-z / 20) + 0.5 * np.hypot(x, y)), ("-x**2 + 2*y - 3", -x ** 2 + 2 * y - 3),
                       ("min(x, y) * (z > 1)", np.minimum(x, y) * (z > 1)), ("atan2(y, x) / pi", np.arctan2(y, x) / np.pi),
                       ("7", np.full(50, 7.0)), ("0.5 < x <= 1.5", ((x > 0.5) & (x <= 1.5)) * 1.0)):
        assert np.allclose(Formula(text)(X), want, rtol=1e-14, atol=0)
    for text, match in (("x + ", "cannot read"), ("w * 2", 'unknown name "w"'), ("__import__('os')", 'unknown function "__import__"'),
                        ("x.real", "nothing else"), ("sinn(x)", "did you mean"), ("sqrt(x, y)", "takes 1 value"), ("[1, 2]", "nothing else"),
                        ("lambda: 1", "nothing else"), ("x if y else z", "nothing else"), ("'a'", "nothing else"), ("x" * 3000, "2000")):
        with pytest.raises(ConfigError, match=match):
            Formula(text)
    with pytest.raises(ConfigError, match="no finite number at"):
        Formula("log(x - 1)")(X)
    with pytest.raises(ConfigError, match="no finite number"):
        Formula("9**9**9")(X)
    with pytest.raises(ConfigError, match='unknown name "z"'):
        Formula("z", 2)
    # the pressure of water as a formula and as the load of its own
    base = {"part": {"type": "box", "size": [1, 1, 2], "cells": [2, 2, 4]}, "material": {"E": 1e4, "nu": 0.3},
            "supports": [{"type": "fixed", "where": "bottom"}]}
    a = run_analysis(read_analysis({**base, "loads": [{"type": "hydrostatic", "where": "left", "density": 2.0, "g": 10.0, "level": 1.5}]}))
    b = run_analysis(read_analysis({**base, "loads": [{"type": "pressure", "where": "left", "field": "20 * max(1.5 - z, 0)"}]}))
    c = run_analysis(read_analysis({**base, "loads": [{"type": "traction", "where": "left", "field": ["20 * max(1.5 - z, 0)", "0", "0"]}]}))
    assert np.abs(a.solution.U - b.solution.U).max() < 1e-12 * np.abs(a.solution.U).max()
    assert np.abs(a.solution.U - c.solution.U).max() < 1e-12 * np.abs(a.solution.U).max()


def test_he7_refusals():
    def errors(change):
        d = yaml.safe_load(HOT)
        change(d)
        with pytest.raises(ConfigError) as e:
            a = read_analysis(d)
            a.setup(a.mesher())
        return dict(e.value.errors)
    cases = [
        (lambda d: d["material"].pop("k"), "material.k", "conductivity"), (lambda d: d["heat"].pop("reference"), "heat.reference", "no stress"),
        (lambda d: d.pop("heat"), "loads.hot.0.from", "no section heat"),
        (lambda d: d["heat"].update(boundaries=d["heat"]["boundaries"][1:2]), "heat.boundaries", "no temperature is defined"),
        (lambda d: d["heat"]["boundaries"][1].update(field="2 * x"), "heat.boundaries.1", "needs one of"),
        (lambda d: d["heat"]["boundaries"][0].update(where="lft"), "heat.boundaries.0", "no set 'lft'"),
        (lambda d: d["loads"]["wind"][0].update(field="0.1 * w"), "loads.wind.0.field", 'unknown name "w"'),
        (lambda d: d["loads"]["wind"].append({"type": "traction", "where": "right", "field": ["x"]}), "loads.wind.1.field", "3 formulas"),
        (lambda d: d["loads"]["hot"][0].update(change=3), "loads.hot.0", "needs one of"),
        (lambda d: d["material"].pop("E"), "material.E", "missing"), (lambda d: d["limits"][0].update(lower=3), "limits.0", "one of upper and lower"),
        (lambda d: d["limits"][0].update(temperature="mx"), "limits.0.temperature", "max"),
        (lambda d: d.update(connections=[{"type": "tie", "from": "upper", "to": "lower"}]), "heat", "does not cross ties"),
        (lambda d: (d.pop("loads"), d.update(solve={"error": 0.1})), "solve.error", "needs loads")]
    for change, place, text in cases:
        got = errors(change)
        assert place in got and text in got[place], (place, got)
    mesh = box(2, 2, 2)
    with pytest.raises(MechanismError, match="free up to a constant"):
        HeatModel(mesh, 1.0).flux("left", 1.0).solve()
    for make, match in ((lambda: HeatModel(mesh, -1.0), "positive"), (lambda: HeatModel(mesh, {"a": 1.0}), "no conductivity"),
                        (lambda: HeatModel(mesh, 1.0).convection("left", 0.0, 1.0), "positive film"), (lambda: HeatModel(mesh, 1.0).held("lft", 0.0), "no set")):
        with pytest.raises(ModelError, match=match):
            make()
    d = copy.deepcopy(yaml.safe_load(HOT))
    d["heat"]["source"] = [{"value": "1e6 W/m^3"}, {"field": "x"}]
    a = read_analysis(d)
    s = a.heat_model(extrude(mesh_outline(a.parts[0].outline, 8.0, "T6"), 8.0, 1)).solve()
    assert set(s.power) == {"wall", "bore", "air", "source", "source (2)"} and s.balance < 1e-9

