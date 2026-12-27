"""Parts that deviate from their drawing: how much they carry.
Registered in docs/foundations/prereg/FD_T06_crooked_parts.md (PF1 to PF7)."""
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.stability import buckling, deviated

from _calculix import CCX, beside, run_history

E = 210e3
EVEN, STEEL = Elastic(E, 0.0), Elastic(E, 0.3)
needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]


def strip(L, h, cells, load, material=EVEN, element="Q9", size=0.0):
    """A strip that is clamped at the left and pushed at the right with ``load`` in all, and its first buckling factor;
    crooked by ``size`` at its free end in the form of its buckling shape."""
    mesh = rectangle(*cells, L, h, element)

    def model(m, drawn=None):
        return ElasticModel(m, material, drawn=drawn).fix("left").traction("right", [-load / h, 0.0], case="push")
    b = buckling(model(mesh).solve(), "push", 1)
    return (model(mesh) if size == 0.0 else model(deviated(mesh, [(b.shapes[:, :, 0], size)]), mesh)), float(b.factors[0])


def sideways(s, name, mesh, corner):
    return float(s.displacement(name)[int(np.argmin(np.linalg.norm(mesh.points - np.asarray(corner), axis=1))), 1])


# ------------------------------------------------------------------------------------------------------ PF1
@pytest.mark.parametrize("size", [0.4, -0.4])
def test_pf1_a_crooked_column_bends_more_and_more(size):
    """w = w0 q / (1 − q) at the part q of the buckling load."""
    L, h = 400.0, 10.0
    m, P = strip(L, h, (40, 2), 1.0, size=size)
    parts = {"half": 0.5, "eight": 0.8, "nine": 0.9}
    s = PartHistory(m, large=True).run({"push": Course([0, 1], [0, P])}, 0.1, parts)
    mesh = m.drawn
    for name, q in parts.items():
        w = sideways(s, name, mesh, [L, h / 2])
        print("PF1", size, q, w, size * q / (1 - q), w / (size * q / (1 - q)) - 1)
        assert abs(w / (size * q / (1 - q)) - 1) < 0.01
        assert s.state(name).negative == 0
    assert np.sign(m.mesh.points[int(np.argmax(mesh.points[:, 0])), 1] - mesh.points[int(np.argmax(mesh.points[:, 0])), 1]) == np.sign(size)


# ------------------------------------------------------------------------------------------------------ PF2
L, T = 200.0, 2.0
D, A = E * T ** 3 / 12, E * T


def arch(rise, size=0.0, cells=(40, 2)):
    """A flat sine arch that can turn about the middle of its ends, under a sine load with amplitude 1 (per length)."""
    mesh = rectangle(*cells, L, T, "Q9")
    x, y = mesh.points.T
    slope = np.arctan(rise * np.pi / L * np.cos(np.pi * x / L))
    curve = replace(mesh, points=np.column_stack([x - (y - T / 2) * np.sin(slope), rise * np.sin(np.pi * x / L) + (y - T / 2) * np.cos(slope)]))
    ends = [int(np.argmin(np.hypot(x - a, y - T / 2))) for a in (0.0, L)]

    def model(m, drawn=None):
        top = m.facet_sets["top"]
        return ElasticModel(m, EVEN, drawn=drawn).fix(ends, "xy").traction(top, lambda X: np.column_stack([0 * X[:, 0], -np.sin(np.pi * X[:, 0] / L)]), case="press")
    if size == 0.0:
        return model(curve)
    b = buckling(model(curve).solve(), "press", 1)
    way = b.shapes[:, 1, 0]
    left, right = way[np.argmin(np.hypot(x - L / 4, y - T / 2))], way[np.argmin(np.hypot(x - 3 * L / 4, y - T / 2))]
    assert abs(left + right) < 0.05 * abs(left)                                                  # it tips over to one side
    return model(deviated(curve, [(b.shapes[:, :, 0], size)]), curve)


def load_of(a, rise):
    """Load of the symmetric shape with the rise ``a``: two terms, bending and thrust (pinned, one half wave)."""
    return (np.pi / L) ** 4 * (D * (rise - a) + A / 4 * (rise * rise - a * a) * a)


def last_factor(m, expected, step=0.05, smallest=1e-5):
    s = PartHistory(m, large=True).run({"press": Course([0, 1.5], [0, 1.5 * expected])}, step, {"end": 1.5}, smallest=smallest)
    assert s.stopped and any("gives way" in f.text for f in _findings(s))
    return s.log[-1]["t"]


def _findings(s):
    from toporlogy.fem.mesh.findings import check_history
    return check_history(s)


def test_pf2_an_arch_that_snaps():
    """So flat that it goes down as it is: the largest load of its symmetric path."""
    rise = 1.3 * T
    a = np.sqrt((rise ** 2 - 4 * D / A) / 3)
    assert a > np.sqrt(rise ** 2 - 16 * D / A)                                               # it does not tip over before
    q = last_factor(arch(rise), load_of(a, rise))
    print("PF2 snaps at", q, "of the closed form")
    assert abs(q - 1) < 0.05


def test_pf2_an_arch_that_tips_over():
    """Higher: it tips over to one side when its thrust is the second Euler load, long before it would snap. How much
    of that a crooked one carries follows the power 2/3 of its deviation."""
    rise = 4 * T
    a = np.sqrt(rise ** 2 - 16 * D / A)
    tip, top = load_of(a, rise), load_of(np.sqrt((rise ** 2 - 4 * D / A) / 3), rise)
    q = [last_factor(arch(rise, size), tip) for size in (0.002 * T, 0.008 * T, 0.032 * T)]
    power = np.log((q[1] - q[2]) / (q[0] - q[1])) / np.log(4.0)
    print("PF2 tips over at", q, "of the closed form; snaps at", top / tip, "power", power)
    assert top / tip > 2 and 0.95 < q[0] < 1.01 and q[0] > q[1] > q[2] and abs(power / (2 / 3) - 1) < 0.1


# ------------------------------------------------------------------------------------------------------ PF3
def test_pf3_first_yield_after_perry():
    """A crooked column of a metal: it begins to yield where P/A + P w0 / (1 − P/P_E) / W is the yield stress, and
    carries a little more than that, less than the yield load and less than Euler's."""
    length, h, w0, sy = 200.0, 10.0, 0.4, 235.0
    m, P = strip(length, h, (40, 4), 1.0, size=w0)
    first = brentq(lambda p: p / h + p * w0 / (1 - p / P) * 6 / h ** 2 - sy, 1e-3 * P, 0.999999 * P)
    look = {f"at {t:g}": t for t in (0.96, 0.975, 0.99, 1.0, 1.01, 1.02, 1.035, 1.05, 1.4)}
    low = PartHistory(m, FiniteJ2Hencky(E / 3, E / 2, sy, 1.0), large=True).run({"push": Course([0, 1.4], [0, 1.4 * first])}, 0.32, look, smallest=2e-3)
    begins = next(q["t"] for q in low.log if q["plastic strain"] and q["plastic strain"] > 1e-7)
    end = low.log[-1]["t"]
    print("PF3 Perry", first, "Euler", P, "yield", sy * h, "begins at", begins, "carries", end)
    assert low.stopped and abs(begins - 1) < 0.05 and end > 1.0 and end * first < min(P, sy * h)


# ------------------------------------------------------------------------------------------------------ PF4
@pytest.mark.parametrize("element", [pytest.param(e, marks=needs) for e in ("T6", "Q4")])
def test_pf4_the_same_crooked_column_in_calculix(element, tmp_path):
    m, P = strip(200.0, 8.0, (30, 2) if element == "T6" else (60, 4), 1.0, material=STEEL, element=element, size=1.0)
    m = ElasticModel(m.mesh, STEEL, plane="strain", drawn=m.drawn).fix("left").traction("right", [-P / 8.0, 0.0], case="push")
    s = PartHistory(m, large=True).run({"push": Course([0, 1], [0, 1])}, 0.1, {"nearly": 0.9})
    there = run_history(m, tmp_path, "push", [0.9], 9, large=True)[0]
    r = beside(s, "nearly", there)
    print("PF4", element, {k: f"{v:.1e}" for k, v in r.items()}, "sideways", np.abs(s.displacement("nearly")[:, 1]).max())
    assert max(r["displacement"], r["force"], r["stress"]) < 1e-5 and np.abs(s.displacement("nearly")[:, 1]).max() > 2.0


# ------------------------------------------------------------------------------------------------------ PF5
FILE = {"name": "crooked", "part": {"type": "rectangle", "size": [300, 12], "cells": [30, 2]}, "mesh": {"element": "Q9"},
        "material": {"E": 210e3, "nu": 0.3, "yield": 355.0, "law": {"type": "j2", "hardening": 1000.0}},
        "supports": [{"type": "fixed", "where": {"x": "min"}}], "loads": {"push": [{"type": "traction", "where": {"x": "max"}, "value": [-60.0, 0.0]}]},
        "history": {"loads": {"push": {"table": [[0, 0], [2.0, 2.0]]}}, "step": 0.1, "smallest": 0.005, "report": {"half": 0.5, "end": 2.0}, "large": True}, "imperfection": [{"case": "push", "size": 0.6}]}


def test_pf5_a_file(tmp_path, capsys):
    o, folder, code = analyse({**FILE, "output": {"folder": str(tmp_path)}})
    text = capsys.readouterr().out
    r = json.loads((folder / "results.json").read_text(encoding="utf-8"))
    q = r["imperfection"][0]
    P = np.pi ** 2 * 210e3 / 12 * 12.0 ** 2 / (4 * 300.0 ** 2) / 60.0
    end = r["history"]["factors at the end"]["push"]
    print(q, end, r["findings"][0])
    assert abs(q["factor"] / P - 1) < 0.01 and q["shape"] == 1 and q["size"] == 0.6
    assert r["history"]["stopped"] and 0.7 * P < end < P and code == 1
    assert any("gives way" in f["text"] and f["level"] == "error" for f in r["findings"])
    assert "deviation from the drawing: 0.6 in the shape 1" in text
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "Deviation from the drawing" in page and "another shape can carry less" in page
    # the places of the file were found on the drawing: the pushed end lies elsewhere now
    m = o.model
    assert m.drawn is not None and np.abs(m.mesh.points - m.drawn.points).max() == pytest.approx(0.6, rel=1e-3)
    straight = run_analysis(read_analysis({**FILE, "imperfection": []})).summary
    assert not straight["history"]["stopped"] and "imperfection" not in straight                   # a straight one stays straight


def test_pf5_two_deviations_and_wrong_files():
    two = {**FILE, "history": {**FILE["history"], "report": {"half": 0.5}}, "imperfection": [{"case": "push", "size": 0.3}, {"case": "push", "shape": 2, "size": -0.1}]}
    way = []
    for some in (two["imperfection"], two["imperfection"][:1], two["imperfection"][1:]):
        m = run_analysis(read_analysis({**two, "imperfection": some})).model
        way.append(m.mesh.points - m.drawn.points)
    assert np.abs(way[0] - way[1] - way[2]).max() < 1e-9 and np.linalg.norm(way[1], axis=1).max() == pytest.approx(0.3) \
        and np.linalg.norm(way[2], axis=1).max() == pytest.approx(0.1)
    wrong = {
        "no history": ({"history": None, "material": {"E": 210e3, "nu": 0.3}}, "imperfection", "large: true"),
        "small": ({"history": {**FILE["history"], "large": False}}, "imperfection", "large: true"),
        "no such case": ({"imperfection": [{"case": "wind", "size": 1.0}]}, "imperfection.0.case", "no load case"),
        "no size": ({"imperfection": [{"case": "push"}]}, "imperfection.0.size", "is missing"),
        "zero": ({"imperfection": [{"case": "push", "size": 0.0}]}, "imperfection.0.size", "is zero"),
        "held is the case": ({"imperfection": [{"case": "push", "held": "push", "size": 1.0}]}, "imperfection.0.held", "grow and be held"),
        "unknown key": ({"imperfection": [{"case": "push", "amplitude": 1.0}]}, "imperfection.0.amplitude", "unknown key"),
    }
    for name, (change, place, words) in wrong.items():
        spec = {k: v for k, v in {**FILE, **change}.items() if v is not None}
        with pytest.raises(ConfigError) as e:
            read_analysis(spec)
        assert any(p.startswith(place) and words in t for p, t in e.value.errors), (name, e.value.errors)
    for change, words in (({"imperfection": [{"case": "push", "size": 2e4}]}, "inside out"), ({"loads": {"push": [{"type": "traction", "where": {"x": "max"}, "value": [60.0, 0.0]}]}}, "buckling shape(s)")):
        with pytest.raises(ConfigError) as e:
            run_analysis(read_analysis({**FILE, **change}))
        assert any(p.startswith("imperfection") and words in t for p, t in e.value.errors), e.value.errors


# ------------------------------------------------------------------------------------------------------ PF6
def test_pf6_moving_a_mesh():
    mesh = rectangle(4, 1, 40.0, 10.0, "Q4")
    shape = np.zeros((mesh.n_nodes, 2))
    shape[:, 1] = -np.sin(np.pi * mesh.points[:, 0] / 40.0)
    up, down = deviated(mesh, [(3.0 * shape, 0.5)]), deviated(mesh, [(shape, -0.5)])
    middle = np.abs(mesh.points[:, 0] - 20.0) < 1e-9
    assert np.allclose(up.points[middle, 1] - mesh.points[middle, 1], 0.5) and np.allclose(up.points + down.points, 2 * mesh.points)
    assert deviated(mesh, []).points is not mesh.points and np.array_equal(up.cells, mesh.cells) and up.facet_sets.keys() == mesh.facet_sets.keys()
    with pytest.raises(ModelError, match="does not move"):
        deviated(mesh, [(0 * shape, 1.0)])
    with pytest.raises(ModelError, match="same cells"):
        ElasticModel(mesh, STEEL, drawn=rectangle(5, 1, 40.0, 10.0, "Q4"))


def test_pf7_the_example():
    r = run_analysis(read_analysis(Path(__file__).parents[2] / "examples" / "analysis" / "crooked_strut.yaml")).summary
    print(r["history"]["factors at the end"], [(q["what"], q["value"], q["verdict"]) for q in r["limits"]])
    assert r["status"] == "ok" and r["history"]["stopped"] is None and all(q["verdict"] == "PASS" for q in r["limits"])
