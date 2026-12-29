"""GP_G11c: the lightest part under limits (docs/foundations/prereg/GP_G11c_parts_by_dimensions.md). The five problems were
run by ``_part_problems.py``; the numbers are in ``docs/olcumler/GP_G11c_parcalar.json``."""
from __future__ import annotations

import json
import math
from typing import Any

import pytest

from _cad_samples import cad_test
from _part_problems import PROBLEMS, STEEL, STORE, by_ngsolve
from toporlogy.workflow.part_study import PartStudy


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
@pytest.mark.slow
def test_ps1_again_from_the_start() -> None:
    """Problem C with six rounds, calculated now, and its end by the other program."""
    pytest.importorskip("gmsh")
    pytest.importorskip("ngsolve")
    r = PROBLEMS["C"].study().run(rounds=6, inner=8)
    other = by_ngsolve("C", r.part, 2)
    print("PS1 again", r.values, r.checked.used, r.checked.mass, other)
    assert r.checked.worst <= 1.001 and other["stress"] <= 1.03 and other["buckling"] <= 1.02
    assert r.checked.mass < 0.8 * r.history.rows[0]["results"]["mass"]


def test_ps_limits_are_checked() -> None:
    q = PROBLEMS["A"]
    with pytest.raises(ValueError, match="limits"):
        PartStudy(q.design, q.duty, 5.0, {"strength": 1.0})
    with pytest.raises(ValueError, match="finer"):
        PartStudy(q.design, q.duty, 5.0, {"stress": 1.0}, finer=2.0)
