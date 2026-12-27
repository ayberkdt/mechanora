"""Strengths and criteria of failure in an analysis file.
Registered in docs/foundations/prereg/FD_F01_failure_limits.md (FC1 to FC8)."""
import json
from pathlib import Path

import numpy as np
import pytest
import torch

from toporlogy.configuration.analysis import FAILURES, ONE_STRENGTH, read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.material import Strength
from toporlogy.execution.analyse import analyse, failure_index, run_analysis, stress_measure
from toporlogy.optimization.strength import Criterion

TENSION, COMPRESSION = 240.0, 820.0


def index(kind, s, t=TENSION, c=COMPRESSION):
    return failure_index(np.asarray(s, float), kind, "solid", 0.3, t, t if kind in ONE_STRENGTH else c)


def turned(s, rng):
    """The same stress in other axes, with the matrix of the turn written out."""
    q = rng.standard_normal(4)
    w, x, y, z = q / np.linalg.norm(q)
    R = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                  [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                  [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    T = R @ np.array([[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]]) @ R.T
    return np.array([T[0, 0], T[1, 1], T[2, 2], T[1, 2], T[0, 2], T[0, 1]])


# ------------------------------------------------------------------------------------------------------ FC1
def test_fc1_where_each_criterion_is_one():
    t, c = TENSION, COMPRESSION
    b, k = (c - t) / (c + t), 2 * t * c / (c + t)
    pull, push, shear = (lambda s: [s, 0, 0, 0, 0, 0]), (lambda s: [0, -s, 0, 0, 0, 0]), (lambda s: [0, 0, 0, 0, s, 0])
    both, all_ = (lambda s: [s, s, 0, 0, 0, 0]), (lambda s: [s, s, s, 0, 0, 0])
    r3 = np.sqrt(3.0)
    root = -(c - t) + np.sqrt((c - t) ** 2 + t * c)                                        # σ² + 2 (c − t) σ = t c
    wanted = {
        "von_mises": [(pull, t), (push, t), (shear, t / r3), (both, t)],
        "tresca": [(pull, t), (push, t), (shear, t / 2), (both, t)],
        "max_principal": [(pull, t), (push, c), (shear, t), (both, t), (all_, t)],
        "mohr_coulomb": [(pull, t), (push, c), (shear, t * c / (t + c)), (both, t), (all_, t)],
        "drucker_prager": [(pull, t), (push, c), (shear, k / r3), (both, k / (1 + 2 * b)), (all_, k / (3 * b))],
        "raghava": [(pull, t), (push, c), (shear, np.sqrt(t * c / 3)), (both, root), (all_, t * c / (3 * (c - t)))]}
    assert set(wanted) == set(FAILURES)
    for kind, states in wanted.items():
        for state, s in states:
            assert abs(index(kind, state(s)) - 1.0) < 1e-13, (kind, s)
            assert abs(index(kind, state(0.37 * s)) - 0.37) < 1e-13                                 # in proportion
    for kind in ONE_STRENGTH:
        assert index(kind, all_(1e3)) < 1e-12 and index(kind, all_(-1e3)) < 1e-12
    for kind in ("max_principal", "mohr_coulomb"):
        assert index(kind, [0.0] * 6) == 0.0
    assert index("mohr_coulomb", all_(-1e4)) == 0.0 and index("drucker_prager", all_(-1e4)) < 0.0


# ------------------------------------------------------------------------------------------------------ FC2
def principal(s):
    """Principal stresses by turning pairs of axes until nothing is left beside the diagonal (Jacobi), in the longest
    numbers of this machine."""
    A = np.array([[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]], np.longdouble)
    for _ in range(12):
        for p, q in ((0, 1), (0, 2), (1, 2)):
            if A[p, q] != 0:
                h = (A[q, q] - A[p, p]) / (2 * A[p, q])
                t = (1 if h >= 0 else -1) / (abs(h) + np.hypot(h, 1))
                c = 1 / np.sqrt(t * t + 1)
                J = np.eye(3, dtype=np.longdouble)
                J[p, p] = J[q, q] = c
                J[p, q], J[q, p] = t * c, -t * c
                A = J.T @ A @ J
    return np.sort(np.diag(A))[::-1]


def test_fc2_any_stress_in_any_axes():
    rng = np.random.default_rng(7)
    S = rng.uniform(-1.0, 1.0, (400, 6)) * 10.0 ** rng.uniform(0, 3, (400, 1))
    t, c = np.longdouble(TENSION), np.longdouble(COMPRESSION)
    b, k = (c - t) / (c + t), 2 * t * c / (c + t)
    worst = dict.fromkeys(FAILURES, 0.0)
    for s in S:
        p = principal(s)
        vm = np.sqrt(((p[0] - p[1]) ** 2 + (p[1] - p[2]) ** 2 + (p[2] - p[0]) ** 2) / 2)
        I1 = p.sum()
        by_hand = {"von_mises": vm / t, "tresca": (p[0] - p[2]) / t, "max_principal": max(p[0] / t, -p[2] / c, 0),
                   "mohr_coulomb": max(p[0] / t, p[0] / t - p[2] / c, 0), "drucker_prager": (vm + b * I1) / k,
                   "raghava": ((c - t) * I1 + np.sqrt(((c - t) * I1) ** 2 + 4 * vm ** 2 * t * c)) / (2 * t * c)}
        size = float(np.abs(s).max()) / TENSION
        for kind, v in by_hand.items():
            worst[kind] = max(worst[kind], abs(float(index(kind, s) - v)) / size, abs(float(index(kind, turned(s, rng)) - v)) / size)
        for what, v in (("tresca", p[0] - p[2]), ("mean", I1 / 3), ("max_principal", p[0]), ("min_principal", p[2]), ("von_mises", vm)):
            assert abs(float(stress_measure(s, what, "solid", 0.3) - v)) < 1e-13 * np.abs(s).max(), what
    print("FC2", worst)
    assert max(worst.values()) < 1e-13


def test_fc2_equal_strengths():
    """Two criteria that tell tension from compression become those that do not."""
    rng = np.random.default_rng(8)
    for s in rng.uniform(-300, 300, (100, 6)):
        v, t = index("von_mises", s), index("tresca", s)
        assert abs(index("drucker_prager", s, c=TENSION) - v) < 1e-13 and abs(index("raghava", s, c=TENSION) - v) < 1e-13
        assert abs(index("mohr_coulomb", s, c=TENSION) - max(t, stress_measure(s, "max_principal", "solid", 0.3) / TENSION)) < 1e-13
    # in the plane, a body of revolution, plane strain
    s4 = np.array([10.0, -40.0, 25.0, 30.0])
    assert index("tresca", s4) == index("tresca", [10.0, -40.0, 25.0, 0, 0, 30.0])
    assert failure_index(np.array([10.0, -40.0, 30.0]), "raghava", "strain", 0.3, 240.0, 820.0) == pytest.approx(float(index("raghava", [10, -40, -9, 0, 0, 30])), abs=1e-15)


# ------------------------------------------------------------------------------------------------------ FC3
@pytest.mark.parametrize("kind", ["max_principal", "mohr_coulomb"])
def test_fc3_gradients_of_the_new_ones(kind):
    c = Criterion(kind, Strength(TENSION, COMPRESSION))
    rng = np.random.default_rng(9)
    s = torch.tensor(rng.uniform(-200, 300, (20, 6)), dtype=torch.float64, requires_grad=True)
    g, = torch.autograd.grad(c.index(s).sum(), s)
    h = 1e-4
    for j in range(6):
        d = torch.zeros(6, dtype=torch.float64)
        d[j] = h
        with torch.no_grad():
            by_steps = (c.index(s + d) - c.index(s - d)) / (2 * h)
        assert (g[:, j] - by_steps).abs().max() < 1e-6 * g.abs().max()


# ------------------------------------------------------------------------------------------------------ FC4
def bar(force, **more):
    return {"name": "bar", "part": {"type": "rectangle", "size": [60, 10], "cells": [12, 4]}, "mesh": {"element": "Q9"},
            "material": {"E": 110e3, "nu": 0.0, "strength": {"tension": TENSION, "compression": COMPRESSION}},
            "supports": [{"type": "fixed", "where": "left"}], "loads": {"F": [{"type": "traction", "where": "right", "value": [force, 0.0]}]}, **more}


@pytest.mark.parametrize("kind", [k for k in FAILURES if k not in ONE_STRENGTH])
def test_fc4_a_bar_pulled_and_pushed(kind):
    """200 MPa: 1.2 times under the strength in tension, 4.1 times under that in compression. What is left of it, the
    reserve factor, brings the bar to its strength."""
    for sign, strength in ((1.0, TENSION), (-1.0, COMPRESSION)):
        def run(f, safety):
            return run_analysis(read_analysis(bar(sign * f, limits=[{"failure": kind, "safety": safety}], results=[{"failure": kind, "where": "right"}]))).summary
        r = run(200.0, 1.5)
        q = r["limits"][0]
        assert abs(q["value"] * strength / 200.0 - 1.0) < 1e-9 and abs(q["reserve"] * 1.5 * 200.0 / strength - 1.0) < 1e-9
        assert q["verdict"] == ("FAIL" if sign > 0 else "PASS") and r["status"] == ("check" if sign > 0 else "ok")
        assert abs(r["results"][0]["cases"]["F"]["value"] * strength / 200.0 - 1.0) < 1e-9
        again = run(200.0 * q["reserve"] * 1.5, 1.0)["limits"][0]
        assert abs(again["value"] - 1.0) < 1e-9 and again["verdict"] in ("UNVERIFIED", "PASS", "FAIL")


def test_fc4_the_old_limit_is_one_of_them():
    """von Mises against the yield stress: the same reserve, place, uncertainty and verdict as the limit on the stress."""
    m = {"E": 210e3, "nu": 0.3, "yield": 235.0}
    spec = bar(60.0, material=m, limits=[{"stress": "von_mises", "upper": 235.0, "safety": 1.3}, {"failure": "von_mises", "safety": 1.3}, {"stress": "tresca", "upper": 235.0, "safety": 1.3}, {"failure": "tresca", "safety": 1.3}])
    spec["loads"]["F"].append({"type": "traction", "where": "right", "value": [0.0, 5.0]})
    a, b, c, d = run_analysis(read_analysis(spec)).summary["limits"]
    for x, y in ((a, b), (c, d)):
        assert abs(x["reserve"] / y["reserve"] - 1.0) < 1e-12 and x["at"] == y["at"] and x["verdict"] == y["verdict"]
        assert abs(x["value"] / 235.0 - y["value"]) < 1e-12
    assert abs(a["uncertainty"] - b["uncertainty"]) < 1e-12 and c["value"] > a["value"]


# ------------------------------------------------------------------------------------------------------ FC5
def layers(**strengths):
    """Two materials side by side in a strip that is pulled along both: the stresses are as E, 300 and 100."""
    return {"name": "layers", "parts": {"part": {"type": "rectangle", "origin": [0, 10], "size": [60, 10], "cells": [12, 2]}, "core": {"type": "rectangle", "size": [60, 10], "cells": [12, 2]}},
            "connections": [{"type": "tie", "from": "part.bottom", "to": "core.top"}], "mesh": {"element": "Q9"}, "materials": {"part": {"E": 210e3, "nu": 0.0, **strengths.get("part", {})}, "core": {"E": 70e3, "nu": 0.0, **strengths.get("core", {})}},
            "supports": [{"type": "fixed", "where": ["part.left", "core.left"], "components": "x"}, {"type": "fixed", "where": "core.bottom", "components": "y"}],
            "loads": {"stretch": [{"type": "displacement", "where": ["part.right", "core.right"], "components": "x", "value": 60 * 300.0 / 210e3}]}}


def test_fc5_every_place_against_its_own_material():
    strong = {"strength": {"tension": 900.0, "compression": 900.0, "basis": "made up"}}
    weak = {"strength": {"tension": 120.0, "compression": 700.0}}
    spec = {**layers(part=strong, core=weak), "limits": [{"failure": "max_principal"}, {"failure": "max_principal", "region": "part"}, {"stress": "max_principal", "upper": 900.0}]}
    a, b, c = run_analysis(read_analysis(spec)).summary["limits"]
    print(a, b, c)
    assert abs(a["value"] * 1.2 - 1.0) < 1e-6 and a["at"][1] <= 10.0 + 1e-9                      # the weak one, not the one with more stress
    assert abs(b["value"] * 3.0 - 1.0) < 1e-6 and abs(c["value"] / 300.0 - 1.0) < 1e-6


def test_fc5_a_strength_that_is_missing():
    known = {"strength": {"tension": 900.0, "compression": 900.0}}
    one = {"strength": {"tension": 120.0}}
    kinds = [{"failure": k} for k in ("mohr_coulomb", "von_mises")]

    def verdicts(spec):
        return [(q["verdict"], q["why"], q["value"]) for q in run_analysis(read_analysis({**spec, "limits": kinds})).summary["limits"]]
    mc, vm = verdicts(layers(part=known, core=one))
    assert mc[0] == "UNVERIFIED" and "tension and compression for core" in mc[1] and abs(mc[2] * 3 - 1) < 1e-6 and vm[0] == "PASS" and vm[1] == ""
    mc, vm = verdicts(layers(part={"strength": {"tension": 200.0, "compression": 200.0}}))
    assert mc[0] == vm[0] == "FAIL" and "core" in mc[1]                                       # what fails fails, whatever the rest does
    mc, vm = verdicts(layers())
    assert mc[0] == vm[0] == "UNVERIFIED" and mc[2] is None and "part, core" in mc[1]
    mc, vm = verdicts(layers(part={"yield": 400.0}, core={"yield": 400.0}))
    assert mc[0] == "UNVERIFIED" and vm[0] == "PASS"                          # a yield stress says nothing about compression


# ------------------------------------------------------------------------------------------------------ FC6
def test_fc6_a_tube_and_a_strip_that_is_warm():
    """Tresca stress at the bore of a thick tube, 2 p b²/(b² − a²), and a strip in plane strain that gets warm: its
    only stress is across the plane, − E α ΔT."""
    tube = {"name": "tube", "plane": "strain", "part": {"type": "drawing", "outline": {"type": "circle", "centre": [0, 0], "radius": 20}, "holes": [{"type": "circle", "centre": [0, 0], "radius": 10, "name": "bore"}]},
            "mesh": {"size": 2.0, "element": "T6", "near": {"bore": 0.8}}, "material": {"E": 210e3, "nu": 0.3, "strength": {"tension": 300.0, "compression": 300.0}},
            "supports": [{"type": "springs", "where": "bore", "normal": 1e-3, "tangential": 1e-3}], "loads": {"p": [{"type": "pressure", "where": "bore", "value": 60.0}]},
            "limits": [{"stress": "tresca", "upper": 300.0, "where": "bore"}, {"failure": "tresca", "where": "bore"}]}
    a, b = run_analysis(read_analysis(tube)).summary["limits"]
    want = 2 * 60.0 * 400.0 / 300.0
    print("tube", a["value"], want)
    assert abs(a["value"] / want - 1.0) < 0.01 and abs(b["value"] * 300.0 / a["value"] - 1.0) < 1e-12
    warm = bar(0.0, plane="strain", material={"E": 200e3, "nu": 0.3, "alpha": 1e-5, "strength": {"tension": 100.0, "compression": 400.0}},
               supports=[{"type": "roller", "where": "left"}, {"type": "roller", "where": "bottom"}], loads={"warm": [{"type": "temperature", "change": 50.0}]},
               limits=[{"failure": "mohr_coulomb"}, {"failure": "max_principal"}])
    q = run_analysis(read_analysis(warm)).summary["limits"]
    assert all(abs(v["value"] - 0.25) < 1e-9 for v in q)


# ------------------------------------------------------------------------------------------------------ FC7
def test_fc7_what_a_user_sees(tmp_path, capsys):
    out = {"output": {"folder": str(tmp_path)}}
    o, folder, code = analyse({**layers(part={"strength": {"tension": 900.0, "compression": 900.0, "basis": "made up"}}), "limits": [{"failure": "raghava", "safety": 2}], **out})
    text, page = capsys.readouterr().out, (folder / "report.html").read_text(encoding="utf-8")
    assert code == 1 and "UNVERIFIED: index of failure (Raghava) [stretch] 0.33333 against 1 / 2, reserve factor 1.5 (the file has no strengths" in text
    assert "index of failure (Raghava)" in page and "made up" in page and "no strengths in tension and compression for core" in page and "yield not given" in page
    assert "stretch index of failure Raghava" in (folder / "fields.vtu").read_text(encoding="utf-8", errors="ignore")
    q = json.loads((folder / "results.json").read_text(encoding="utf-8"))["limits"][0]
    assert q["verdict"] == "UNVERIFIED" and q["limit"] == 1.0 and q["safety"] == 2.0


def test_fc7_wrong_files():
    base = bar(10.0)
    wrong = {
        "one strength for two": ({"limits": [{"failure": "von_mises"}]}, "limits.0.failure", "knows one strength"),
        "no such criterion": ({"limits": [{"failure": "tsai_wu"}]}, "limits.0.failure", ""),
        "negative": ({"material": {**base["material"], "strength": {"tension": 100.0, "compression": -300.0}}}, "material.strength.compression", ""),
        "unknown key": ({"material": {**base["material"], "strength": {"tensile": 100.0}}}, "material.strength.tensile", "unknown key"),
        "an upper value": ({"limits": [{"failure": "raghava", "upper": 1.0}]}, "limits.0.upper", "unknown key"),
        "no loads": ({"loads": {}, "modes": 1, "material": {**base["material"], "rho": 1e-9}, "limits": [{"failure": "raghava"}]}, "limits.0", "no loads"),
    }
    for name, (change, place, words) in wrong.items():
        with pytest.raises(ConfigError) as e:
            read_analysis({**base, **change})
        assert any(p.startswith(place) and words in t for p, t in e.value.errors), (name, e.value.errors)


def test_fc8_a_history_and_the_example():
    """A metal that yields: the index of its states, and none after the end of a history that stops."""
    spec = bar(0.0, material={"E": 200e3, "nu": 0.3, "yield": 200.0, "law": {"type": "j2", "hardening": 2000.0}}, loads={"F": [{"type": "traction", "where": "right", "value": [220.0, 0.0]}]},
               history={"loads": {"F": {"table": [[0, 0], [1, 1], [2, 0.5]]}}, "step": 0.25, "report": {"up": 1.0, "down": 2.0}}, limits=[{"failure": "von_mises", "cases": ["down"], "safety": 1.2}, {"failure": "von_mises"}])
    a, b = run_analysis(read_analysis(spec)).summary["limits"]
    print(a, b)
    assert a["verdict"] == "PASS" and a["case"] == "down" and b["verdict"] == "FAIL" and b["case"] == "up"
    r = run_analysis(read_analysis(Path(__file__).parents[2] / "examples" / "analysis" / "clamp.yaml")).summary
    q = r["limits"][0]
    v = max(r["cases"].values(), key=lambda c: c["largest von Mises stress"])
    print(q, v["stress at"])
    assert q["verdict"] == "PASS" and 1.0 < q["reserve"] < 1.6 and abs(q["at"][0] - 28.0) < 5.0
