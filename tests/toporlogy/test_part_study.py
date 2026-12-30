"""GP_G11c: the lightest part under limits (docs/foundations/prereg/GP_G11c_parts_by_dimensions.md). The five problems were
run by ``_part_problems.py``; the numbers are in ``docs/olcumler/GP_G11c_parcalar.json``."""
from __future__ import annotations

import json
import math
from dataclasses import replace
from typing import Any

import numpy as np
import pytest

from _cad_samples import cad_test, here
from _cad_templates import DESIGNS
from _part_problems import ALU, PROBLEMS, STEEL, STORE, by_ngsolve
from toporlogy.optimization.study import Evaluation
from toporlogy.workflow.part_study import PartStudy, PartValues, _lightest, _worth

SECOND = {"A": 7.486e-5, "B": 5.157e-5, "C": 6.1145e-4, "D": 3.8841e-4, "E": 4.076e-5}
"""Masses (t) of the second run, with ten rounds of GCMMA."""


def stored(name: str) -> dict[str, Any]:
    got: dict[str, Any] = json.loads(STORE.read_text())
    return got[name]


@pytest.mark.parametrize("name", PROBLEMS)
def test_ps1_ps2_limits_by_two_programs(name: str) -> None:
    s = stored(name)
    print("PS1", name, "mass", s["mass"], "from", s["start"]["mass"], s["values"], s["used"], s["why"], s["rounds"], "rounds")
    print("PS2", name, s["others"])
    assert all(v <= 1.001 for v in s["used"].values())
    assert set(s["used"]) == set(PROBLEMS[name].limits) and all(s["others"][k] <= 1.02 for k in s["used"])
    assert abs(s["others"]["mass"] / s["mass"] - 1.0) < 1e-3


@pytest.mark.parametrize("name", PROBLEMS)
def test_ps3_lighter_than_the_start_and_a_lottery(name: str) -> None:
    s = stored(name)
    first = s["history"][0]
    if max(v for k, v in first.items() if k.startswith("used ")) <= 1.001:
        assert s["mass"] < first["mass"]
    if "lottery" in s:
        print("PS3", name, s["mass"], s["lottery"])
        assert s["lottery"]["tried"] == 40 and (s["lottery"]["lightest"] is None or s["mass"] <= s["lottery"]["lightest"])


def test_ps4_the_column_against_statics() -> None:
    s = stored("C")
    v, F, L = s["values"], 60e3, 300.0
    bound = STEEL.rho * L * F / 235.0
    b, h, t, w = v["width"], v["depth"], v["flange"], v["web"]
    weak = min(2 * t * b ** 3 / 12 + (h - 2 * t) * w ** 3 / 12, b * h ** 3 / 12 - (b - w) * (h - 2 * t) ** 3 / 12)
    euler = math.pi ** 2 * STEEL.E * weak / (4 * L * L) / F
    print("PS4 mass over the bound", s["mass"] / bound, "Euler", euler, "solid", s["numbers"]["buckling"], v)
    assert 1.0 <= s["mass"] / bound < 1.05 and abs(s["numbers"]["buckling"] / euler - 1.0) < 0.06


@cad_test
@pytest.mark.parametrize("name", PROBLEMS)
def test_ps5_the_history_tells_it_again(name: str) -> None:
    s, q = stored(name), PROBLEMS[name]
    rows = s["history"]
    assert len(rows) == s["rounds"] + 1 and all(r["taken"] in ("True", "False") and (r["ok"] or r["why"]) for r in rows)
    best = [r for r in rows if r["taken"] == "True"][-1]
    assert best["values"] == s["values"] and abs(best["mass"] / s["mass"] - 1.0) < 1e-12
    part = q.design.make(s["values"]).part()
    rho = q.duty.material.rho if not isinstance(q.duty.material, dict) else None
    assert rho is None or abs(part.volume * rho / s["mass"] - 1.0) < 1e-3


@cad_test
def test_ps6_the_largest_stress_settles_or_says_why_not() -> None:
    here("gmsh")
    from toporlogy.workflow.meshing import mesh_part
    from toporlogy.workflow.reshape import Duty
    d = DESIGNS["hanger"]
    pull = Duty(("root",), {"pull": (("bore", (9000.0, 0.0, 0.0)),)}, ALU)
    part = d.make({"hole": 5.0, "thickness": 6.0, "width": 40.0}).part()
    fine = PartStudy(d, pull, 6.0, {"stress": 110.0}, resolve=0, mesh=lambda p, h, around: mesh_part(p, h, arc=7.0))
    seen, once, want = PartStudy(d, pull, 6.0, {"stress": 110.0}).judge(part), PartStudy(d, pull, 6.0, {"stress": 110.0}, resolve=0).judge(part), fine.judge(part)
    print("PS6 hole", seen.numbers, "one mesh", once.numbers, "cells of 7 degrees", want.numbers, [(len(p), h) for p, h in seen.around], seen.notes)
    assert abs(seen.numbers["stress"] / want.numbers["stress"] - 1.0) < 0.03 and not seen.notes
    assert once.numbers["stress"] < 0.85 * want.numbers["stress"]                                      # what the first run believed
    e = PROBLEMS["E"]
    sharp = PartStudy(e.design, e.duty, e.size, {"stress": 100.0}).judge(e.design.make().part())
    print("PS6 corner", sharp.numbers, sharp.notes)
    assert len(sharp.notes) == 1 and "sharp inner corner" in sharp.notes[0] and "(50," in sharp.notes[0]


@cad_test
@pytest.mark.slow
@pytest.mark.timeout(3600)
def test_ps1_again_from_the_start() -> None:
    """Problem C with six rounds, calculated now, and its end by the other program."""
    here("gmsh", "ngsolve")
    r = PROBLEMS["C"].study().run(rounds=6, inner=8)
    other = by_ngsolve("C", r.part, 2)
    print("PS1 again", r.values, r.checked.used, r.checked.mass, other)
    assert r.checked.worst <= 1.001 and other["stress"] <= 1.03 and other["buckling"] <= 1.02
    assert r.checked.mass < 0.8 * r.history.rows[0]["results"]["mass"]


@cad_test
def test_ps7_a_flat_cell_in_the_first_mesh() -> None:
    """A mesh that was good enough to be judged is good enough to start from. The mesh of demonstrator D1 had a cell with a mean ratio of
    0.0145, and the study stopped with an error before its first step."""
    here("gmsh")
    from toporlogy.fem.mesh.quality import cell_quality
    from toporlogy.workflow.meshing import PartMesh, mesh_part
    from toporlogy.workflow.reshape import Duty
    seen = []

    def flattened(p: Any, h: float, around: Any) -> PartMesh:
        pm = mesh_part(p, h, around=around)
        m, X = pm.mesh, pm.mesh.points
        corners, ends = m.cells[:, :4], np.array(m.ref._edges)
        for v in np.setdiff1d(corners, m.boundary_nodes()):
            for c in np.flatnonzero((corners == v).any(axis=1)):
                Y, g = X.copy(), X[np.setdiff1d(corners[c], v)].mean(axis=0)
                Y[v] = g + 1e-3 * (X[v] - g)
                on = m.cells[(corners == v).any(axis=1)]
                Y[on[:, 4:]] = 0.5 * (Y[on[:, ends[:, 0]]] + Y[on[:, ends[:, 1]]])
                q = cell_quality(replace(m, points=Y))
                if not len(q.inverted) and q.mean_ratio_min.min() > 1e-3:
                    seen.append(float(q.mean_ratio_min.min()))
                    return replace(pm, mesh=replace(m, points=Y))
        raise AssertionError("no cell could be made flat")
    d = DESIGNS["bracket"]
    s = PartStudy(d, Duty(("bolts",), {"down": (("bore", (0.0, 0.0, -300.0)),)}, ALU), 9.0, {"compliance": 1.0}, mesh=flattened)
    s = PartStudy(d, s.duty, 9.0, {"compliance": 1.2 * s.judge(d.make().part()).numbers["compliance"]}, mesh=flattened)
    r = s.run(rounds=2, inner=3)
    print("PS7", min(seen), r.values, r.checked.used, [(w["results"]["round"], w["results"]["taken"], w["results"]["reason"]) for w in r.history.rows])
    assert max(seen) < 0.02 and r.checked.worst <= 1.001 and r.checked.mass < r.history.rows[0]["results"]["mass"]


def test_ps8_one_step_where_the_approximations_are_exact() -> None:
    """The lightest bars, sum a p, under a limit of their softness, sum c / p <= 1: p = sqrt(c / a) sum sqrt(a c). The mass is linear and
    the limit linear in the reciprocals, so that one step from anywhere has to arrive."""
    rng = np.random.default_rng(3)
    for _ in range(200):
        n = int(rng.integers(2, 8))
        a, c = rng.uniform(0.2, 3.0, n), rng.uniform(0.2, 3.0, n)
        best = np.sqrt(c / a) * np.sqrt(a * c).sum()
        low = best * rng.uniform(0.3, 0.9, n)
        wide = best * rng.uniform(1.1, 3.0, n) - low
        x = rng.uniform(0.0, 1.0, n)
        p = low + x * wide
        e = Evaluation(float(a @ p), a * wide, np.array([(c / p).sum() - 1.0]), (-(c / p ** 2) * wide)[None], x, None, {})
        y, g = _lightest(e, x, p, wide)
        q = low + y * wide
        # the approximations of MMA carry a thousandth of the other kind
        assert abs(a @ q / (a @ best) - 1.0) < 3e-3 and abs((c / q).sum() - 1.0) < 3e-3 and abs(g[0] - ((c / q).sum() - 1.0)) < 1e-9
    e = Evaluation(1.0, np.ones(2), np.array([1.0]), np.array([[-0.2, -0.1]]), np.full(2, 0.5), None, {})                 # out of reach
    y, g = _lightest(e, np.full(2, 0.5), np.array([1.0, 1.0]), np.array([0.2, 0.2]))
    assert y == pytest.approx([1.0, 1.0]) and g[0] > 0.8


def test_ps10_what_a_round_is_worth() -> None:
    """Added with PS9: a design a little beyond its limit is gone on from when its mass is worth it; the way back always is."""
    def v(mass: float, used: float) -> PartValues:
        return PartValues(mass, {"stress": used}, {}, None)                                           # type: ignore[arg-type]
    assert _worth(v(100, 1.0), v(97, 1.01), 1.0, 97.0, 2.0, 1e-3) == (True, 1.0, 2.0)                  # 98.9: a third of what was promised
    assert _worth(v(100, 1.0), v(97, 1.0), 1.0, 97.0, 2.0, 1e-3) == (True, 1.6, 2.0)
    assert _worth(v(100, 1.0), v(97, 1.014), 1.0, 97.0, 2.0, 1e-3)[0] is False                         # 99.7: less than a tenth
    assert _worth(v(100, 1.0), None, 1.0, 97.0, 2.0, 1e-3) == (False, 1.0, 2.0)
    good, grow, price = _worth(v(100, 1.1), v(125, 1.0), 1.0, 125.0, 2.0, 1e-3)                        # a quarter more for ten per cent
    assert good and grow == 1.6 and price == pytest.approx(5.0)


PROMISED = pytest.mark.xfail(strict=True, reason="missed as registered: ten rounds of problem E end with 1.1 % that the derivatives still promise, "
                                               "where less than 1 % is asked for")


@pytest.mark.parametrize("name", [pytest.param(n, marks=PROMISED) if n == "E" else n for n in PROBLEMS])
def test_ps9_the_derivatives_promise_little_more(name: str) -> None:
    s = stored(name)
    print("PS9", name, "left", s["left"], "mass", s["mass"], "in the second run", SECOND[name], s["rounds"], "rounds,", s["why"])
    assert s["left"] < 0.01 and s["mass"] < SECOND[name] * (1.0 + 2e-3)


def test_ps_limits_are_checked() -> None:
    q = PROBLEMS["A"]
    with pytest.raises(ValueError, match="limits"):
        PartStudy(q.design, q.duty, 5.0, {"strength": 1.0})
    with pytest.raises(ValueError, match="finer"):
        PartStudy(q.design, q.duty, 5.0, {"stress": 1.0}, finer=2.0)
