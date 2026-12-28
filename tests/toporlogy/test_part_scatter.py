"""UP — a part whose numbers scatter (preregistration: docs/foundations/prereg/FD_V06_scatter.md)."""
import json
import math
from dataclasses import replace

import numpy as np
import pytest
import yaml
from scipy import stats

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.scatter_section import Specimens
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.execution.analyse import run_analysis
from toporlogy.execution.cli import main
from toporlogy.execution.part_scatter import draws_needed, partial_ranks, study_scatter
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.optimization.calibration import SpecimenTest, answer, calibrate
from toporlogy.optimization.history_adjoint import SolvedHistory
from toporlogy.optimization.uq import Parameter, ParameterSpace, propagate

BAR = """
name: bar
units: {length: mm, force: N}
part: {type: rectangle, size: [40, 10], cells: [2, 1]}
mesh: {element: Q4}
thickness: 5 mm
material: {E: 200 GPa, nu: 0.3, yield: 300 MPa}
supports: [{type: roller, where: left}, {type: roller, where: bottom}]
loads: {pull: [{type: force, where: right, force: [10 kN, 0]}]}
limits: [{stress: xx, upper: 240 MPa}]
"""


def bar(scatter, more=""):
    return {**yaml.safe_load(BAR + more), "scatter": scatter}


def far(level=0.999):
    return stats.norm.ppf(0.5 + level / 2)


def test_up1_a_normal_force(tmp_path):
    t = study_scatter(read_analysis(bar({"samples": 400, "seed": 3, "values": {"loads.pull.0.force.0": {"normal": ["10 kN", "1 kN"]}}}), tmp_path))
    q, v = t.told["limits"][0], t.values[:, 0]
    true = 1.0 - stats.norm.cdf(2.0)                                                               # 200 MPa with 20; 240 allowed
    low, high = stats.binom.ppf([0.0005, 0.9995], 400, true) / 400
    print("UP1", v.mean(), v.std(ddof=1), q["missed"], true, (low, high), q["verdict"], q["why"])
    np.testing.assert_allclose(v, t.draws[:, 0] * 20.0, rtol=1e-10)
    assert abs(v.mean() - 200.0) < far() * 20.0 / 20.0 and abs(v.std(ddof=1) - 20.0) < far() * 20.0 / math.sqrt(798)
    assert low <= q["missed"] <= high and t.failed == {}
    np.testing.assert_allclose(t.reserves[:, 0], 240.0 / v, rtol=1e-10)


def test_up2_up3_correlated_logarithms(tmp_path):
    def run(rho):
        s = {"samples": 400, "seed": 5, "values": {"loads.pull.0.force.0": {"lognormal": ["10 kN", "1.5 kN"]}, "thickness": {"lognormal": ["5 mm", "0.5 mm"]}}}
        if rho:
            s["correlation"] = [{"between": ["thickness", "loads.pull.0.force.0"], "value": rho}]
        return study_scatter(read_analysis(bar(s), tmp_path))
    a, b = math.sqrt(math.log1p(0.15 ** 2)), math.sqrt(math.log1p(0.1 ** 2))
    middle = math.log(200.0) - 0.5 * a * a + 0.5 * b * b
    t, u = run(0.6), run(0.0)
    s = math.sqrt(a * a + b * b - 2.0 * 0.6 * a * b)
    x = np.log(t.values[:, 0])
    true = 1.0 - stats.norm.cdf((math.log(240.0) - middle) / s)
    low, high = stats.binom.ppf([0.0005, 0.9995], 400, true) / 400
    print("UP2", x.mean() - middle, x.std(ddof=1), s, np.log(u.values[:, 0]).std(ddof=1), t.told["limits"][0]["missed"], true)
    assert abs(x.mean() - middle) < far() * s / 20.0 and abs(x.std(ddof=1) - s) < far() * s / math.sqrt(798)
    assert low <= t.told["limits"][0]["missed"] <= high
    assert np.log(u.values[:, 0]).std(ddof=1) - x.std(ddof=1) > 4.0 * s / math.sqrt(798)
    # another sampler: Box-Muller on the Mersenne twister
    r = np.random.RandomState(11)
    z = np.sqrt(-2.0 * np.log(1.0 - r.rand(20000, 2))) * np.cos(2.0 * np.pi * r.rand(20000, 2))
    other = (np.exp(math.log(200.0) - 0.5 * a * a + 0.5 * b * b + a * z[:, 0] - b * (0.6 * z[:, 0] + 0.8 * z[:, 1])) > 240.0).mean()
    print("UP3", other, true)
    assert abs(other - true) < far() * math.sqrt(true * (1 - true) / 20000)


@pytest.mark.parametrize("seeds", [pytest.param(50, marks=pytest.mark.xfail(strict=True, reason=(
    "missed as registered by 0.001: -0.449 where -0.5 +- 0.05 was asked; fifty seeds leave the exponent open by about 0.04 (FD_V06)"))), 1000])
def test_up4_draws_and_seeds(seeds):
    space = ParameterSpace((Parameter.normal("a", 1.0, 0.2), Parameter.uniform("b", 2.0, 3.0)))
    n = np.array([25, 50, 100, 200, 400, 800, 1600])
    true = 1.0 * 2.5 + 0.04 + 1.0                                                                      # E[ab + a²]
    off = [np.sqrt(np.mean([(propagate(lambda p: p["a"] * p["b"] + p["a"] ** 2, space.sample(int(k), "mc", s)).values.mean() - true) ** 2
                            for s in range(seeds)])) for k in n]
    slope = np.polyfit(np.log(n), np.log(off), 1)[0]
    print("UP4", slope, off)
    assert abs(slope + 0.5) < 0.05


@pytest.mark.parametrize("n", [5, 12])
def test_up5_the_next_specimen(n):
    rng = np.random.default_rng(n)
    above, plain, m = 0, 0, 4000
    for _ in range(m):
        X = rng.normal(400.0, 15.0, (n, 1))
        s = Specimens(("a",), X, False, "x")
        top = np.quantile(s.draw(rng.standard_normal((4000, 1)), rng.uniform(1e-12, 1.0, 4000))[:, 0], 0.95)
        new = rng.normal(400.0, 15.0)
        above += new > top
        plain += new > X.mean() + stats.norm.ppf(0.95) * X.std(ddof=1)
    print("UP5", n, above / m, plain / m)
    assert abs(above / m - 0.05) < 0.01
    assert n > 5 or plain / m > 0.065


def test_up5_two_columns_that_belong_together(tmp_path):
    r = np.random.default_rng(1)
    z = r.standard_normal((400, 2)) @ np.linalg.cholesky([[1.0, 0.8], [0.8, 1.0]]).T
    rows = "\n".join(f"{200.0 + 4.0 * a};{300.0 + 12.0 * b}".replace(".", ",") for a, b in z)
    (tmp_path / "t.csv").write_text("E;Re\n" + rows)
    a = read_analysis(bar({"samples": 2000, "table": {"file": "t.csv", "columns": {"material.E": "E", "material.yield": "Re"}, "unit": {"material.E": "GPa", "material.yield": "MPa"}}}), tmp_path)
    X = a.spec["scatter"].draw()
    print("UP5", X.mean(axis=0), X.std(axis=0), np.corrcoef(X.T)[0, 1])
    assert np.abs(X.mean(axis=0) - [200.0, 300.0]).max() < 2.0 and np.abs(X.std(axis=0) / [4.0, 12.0] - 1.0).max() < 0.15
    assert abs(np.corrcoef(X.T)[0, 1] - 0.8) < 0.07


def test_up6_numbers_that_move_together():
    space = ParameterSpace((Parameter.normal("acts", 0.0, 1.0), Parameter.normal("goes along", 0.0, 1.0), Parameter.normal("noise", 0.0, 1.0)),
                           np.array([[1.0, 0.9, 0.0], [0.9, 1.0, 0.0], [0.0, 0.0, 1.0]]))
    X = space.sample(500, "mc", 2).values
    plain, part = partial_ranks(X, np.exp(X[:, 0] + 0.5 * X[:, 2]))
    print("UP6", plain, part)
    assert abs(part[1]) < 0.15 and plain[1] > 0.6 and part[0] > 0.7 and part[2] > 0.7
    assert partial_ranks(X, np.zeros(500))[0].tolist() == [0.0, 0.0, 0.0]


FIXED = {"E": 200000.0, "nu": 0.3, "saturation": 420.0, "rate": 40.0}
TRUE = {"yield": 300.0, "hardening": 1500.0}


def notched(p):
    """Force on a notched bar of revolution pulled by 0.12, and its derivative by yield stress and hardening."""
    m = rectangle(4, 6, 1.0, 1.0, "Q9")
    y = 6.0 * m.points[:, 1]
    mesh = replace(m, points=np.column_stack([m.points[:, 0] * (5.0 - 1.5 * np.exp(-(y / 1.5) ** 2)), y]))
    e = ElasticModel(mesh, Elastic(200000.0, 0.3), plane="axisymmetric").fix("bottom", "y").fix("top", "y", value=0.12, case="pull")
    part = PartHistory(e, PhysicalJ2(200000.0 / 1.2, 200000.0 / 2.6, p["yield"], p["hardening"], 420.0, 40.0))
    part.run({"pull": Course([0, 1], [0, 1])}, 0.1, {"end": 1.0})
    top = 2 * mesh.node_sets["top"] + 1
    v, (g,) = SolvedHistory.of_part(part).gradients([lambda view: view.reactions(-1)[top].sum()])
    return float(v[0]), np.array([g.parameters["yield_stress"], g.parameters["hardening"]])


def test_up7_from_tests_to_a_part():
    """Forty invented laboratories; the part itself is what none of them has tested."""
    law, strain = PhysicalJ2(200000.0 / 1.2, 200000.0 / 2.6, 300.0, 1500.0, 420.0, 40.0), np.linspace(0.0005, 0.06, 40)
    exact, force = answer(law, "bar", strain), notched(TRUE)[0]
    held, wide = 0, []
    for lab in range(40):
        r = np.random.default_rng(100 + lab)
        c = calibrate("j2", [SpecimenTest("bar", "bar", strain, exact + r.normal(0.0, 0.01 * exact), 0.01 * exact)], FIXED, starts=2, kind="synthetic")
        space = ParameterSpace.of_fit(c.names, c.values, c.std, c.correlation)
        f, g = notched(c.values)
        X = space.sample(2000, "mc", lab).values - [c.values[k] for k in c.names]
        order = [("yield", "hardening").index(k) for k in c.names]
        low, high = np.quantile(f + X @ g[order], [0.025, 0.975])
        held += low <= force <= high
        wide.append((high - low) / force)
    print("UP7", held / 40, np.mean(wide), force)
    assert 0.85 <= held / 40 <= 1.0


def test_up8_verdicts(tmp_path):
    def judged(sd, probability=0.05, samples=100, **more):
        return study_scatter(read_analysis(bar({"samples": samples, "seed": 1, "probability": probability, "values": {
            "loads.pull.0.force.0": {"normal": ["10 kN", f"{sd} kN"]}}, **more}), tmp_path))
    good, bad, open_, few = judged(0.5), judged(6.0), judged(1.2), judged(0.5, 0.01)
    print("UP8", [(t.told["limits"][0]["verdict"], t.told["limits"][0]["interval"], t.told["limits"][0]["why"]) for t in (good, bad, open_, few)])
    assert [t.told["limits"][0]["verdict"] for t in (good, bad, open_, few)] == ["PASS", "FAIL", "UNVERIFIED", "UNVERIFIED"]
    assert "368 without a miss" in few.told["limits"][0]["why"] and draws_needed(0.001) == 3688
    assert judged(0.5).told["digest"] == good.told["digest"] != open_.told["digest"]
    # a Poisson's ratio of 0.5 and more makes no solution: those draws are not left out
    v = {"material.nu": {"uniform": [0.3, 0.7]}}
    lost = study_scatter(read_analysis(bar({"samples": 60, "values": v}), tmp_path))
    print("UP8", lost.told["failed"], lost.told["first failure"], lost.told["limits"][0]["missed"])
    assert 15 <= lost.told["failed"] <= 45 and lost.told["limits"][0]["missed"] == pytest.approx(lost.told["failed"] / 60)


@pytest.mark.parametrize(("scatter", "place", "says"), [
    ({}, "scatter", "needs values, a table or both"),
    ({"values": {"material.EE": {"normal": [1, 1]}}}, "scatter.values.material.EE", "no number at this place"),
    ({"values": {"material": {"normal": [1, 1]}}}, "scatter.values.material", "no number at this place"),
    ({"values": {"material.E": {"normal": [200, 5]}}}, "scatter.values.material.E.normal", "needs the unit that the file has there, GPa"),
    ({"values": {"material.nu": {"weibull": [0.3, 1]}}}, "scatter.values.material.nu", "expected {normal"),
    ({"values": {"material.nu": {"normal": [0.3, 0]}}}, "scatter.values.material.nu.normal", "above zero"),
    ({"values": {"material.nu": {"uniform": [0.3, 0.2]}}}, "scatter.values.material.nu.uniform", "lower < upper"),
    ({"values": {"material.nu": {"uniform": [0.2, 0.3]}}, "samples": 5}, "scatter.samples", "from 20"),
    ({"values": {"material.nu": {"uniform": [0.2, 0.3]}}, "correlation": [{"between": ["material.nu", "material.E"], "value": 0.2}]}, "scatter.correlation.0.between", "'material.E' has no distribution"),
    ({"table": {"file": "none.csv", "columns": {"material.nu": "nu"}}}, "scatter.table.file", "none.csv"),
    ({"table": {"file": "few.csv", "columns": {"material.nu": "nu"}}}, "scatter.table", "3 specimens for 1 numbers"),
    ({"table": {"file": "few.csv", "columns": {"material.nu": "mu"}}}, "scatter.table.columns.material.nu", "no column 'mu'"),
    ({"table": {"file": "few.csv", "columns": {"material.E": "nu"}}}, "scatter.table.unit.material.E", "the file has GPa there")])
def test_up9_refused(tmp_path, scatter, place, says):
    (tmp_path / "few.csv").write_text("nu\n0.3\n0.31\n0.29\n")
    with pytest.raises(ConfigError) as e:
        read_analysis(bar(scatter), tmp_path)
    assert any(k == place and says in v for k, v in e.value.errors), e.value.errors


def test_up9_the_command(tmp_path, capsys):
    p = tmp_path / "bar.yaml"
    s = {"samples": 40, "values": {"loads.pull.0.force.0": {"normal": ["10 kN", "0.3 kN"]}, "material.nu": {"uniform": [0.25, 0.35]}}, "probability": 0.1}
    p.write_text(yaml.safe_dump(bar(s) | {"part": {"type": "rectangle", "size": [40, 10], "cells": [16, 4]}}))
    assert main(["analyse", str(p), "--out", str(tmp_path / "plain")]) == 0
    assert "scatter" not in json.loads((tmp_path / "plain" / "results.json").read_text())
    assert main(["analyse", str(p), "--scatter", "--meshes", "3", "--out", str(tmp_path / "out")]) == 0
    said = capsys.readouterr().out
    r = json.loads((tmp_path / "out" / "results.json").read_text())
    page = (tmp_path / "out" / "report.html").read_text(encoding="utf-8")
    share = next(v for v in r["mesh study"]["limits"][0]["shares"] if v["source"] == "input")
    print("UP9", share, r["scatter"]["limits"][0]["influence"])
    assert "Numbers that scatter" in page and "Which numbers matter" in page and "matters most for its reserve: loads.pull.0.force.0" in said
    assert share["known"] == "estimate" and 6.0 < share["size"] < 24.0                                 # 2 to 3 deviations of 6 MPa
    a = read_analysis(p)
    with pytest.raises(ConfigError, match=r"solve\.error"):
        study_scatter(read_analysis({**{k: v for k, v in a.raw.items() if k != "part"}, "solve": {"error": 0.05}, "mesh": {"size": 5, "element": "T6"},
                                     "part": {"type": "drawing", "outline": {"type": "rectangle", "lo": [0, 0], "hi": [40, 10]}}}, tmp_path))
    with pytest.raises(ConfigError, match="which of its numbers scatter"):
        study_scatter(read_analysis({k: v for k, v in a.raw.items() if k != "scatter"}, tmp_path))
    assert run_analysis(a).summary["limits"][0]["verdict"] == "PASS"
