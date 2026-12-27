"""A yield stress that depends on the direction, in the analysis of a part: ``docs/foundations/prereg/FD_M02_directional_yield.md``.

* DY1, DY2: r-values and yield stresses of strips cut at an angle, from the definition of Hill's law and in parts from a file.
* DY3, DY4: a material without a direction, a part and its material turned together.
* DY5: the limit load of a tube of an ideal metal that hardly gets thinner.
* DY6, DY7: the stress on a plane, mistakes in a file, the example."""
from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.cyclic_plasticity import Hill48, hill48_from_ratios, hill48_from_yields, hill_axes
from toporlogy.execution.analyse import Outcome, run_analysis, stress_measure
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.part_history import Course, PartHistory

ROOT = Path(__file__).resolve().parents[2]
E, NU, SY, H = 205e3, 0.3, 650.0, 2000.0
SHEET, PRINTED = (1.7, 1.2, 2.1), {"across": 745.0, "between": 720.0}


def hill(c: Any, s: np.ndarray) -> tuple[float, np.ndarray]:
    """q of Hill (1948) for a stress in the axes of the material, and the direction of the flow, written from the definition."""
    F, G, H_, L, M, N = c
    x, y, z, a, b, d = s[0, 0], s[1, 1], s[2, 2], s[1, 2], s[0, 2], s[0, 1]
    q = math.sqrt(F * (y - z) ** 2 + G * (z - x) ** 2 + H_ * (x - y) ** 2 + 2 * L * a * a + 2 * M * b * b + 2 * N * d * d)
    n = np.array([[-G * (z - x) + H_ * (x - y), N * d, M * b], [N * d, F * (y - z) - H_ * (x - y), L * a], [M * b, L * a, -F * (y - z) + G * (z - x)]])
    return q, n / q


def strip(c: Any, axes: np.ndarray, angle: float, thickness: np.ndarray) -> tuple[float, float, float]:
    """A strip that is pulled at ``angle`` degrees to x in the plane across ``thickness``: q for a stress of 1, plastic strain along it for p = 1,
    and the plastic strain across its width over that through its thickness."""
    t = math.radians(angle)
    pull = np.array([math.cos(t), math.sin(t), 0.0])
    q, n = hill(c, axes.T @ np.outer(pull, pull) @ axes)
    n = axes @ n @ axes.T
    width = np.cross(thickness, pull)
    return q, float(pull @ n @ pull), float((width @ n @ width) / (thickness @ n @ thickness))


Z = np.array([0.0, 0.0, 1.0])


# ------------------------------------------------------------------------------------------------- DY1: r-values
def test_dy1_r_values_and_axes() -> None:
    """The r-values that were given come back at 0, 45 and 90 degrees; in a file that is what ``r`` means. The law of the library agrees."""
    c = hill48_from_ratios(*SHEET)
    for angle, r in zip((0.0, 45.0, 90.0), SHEET, strict=True):
        q, _, got = strip(c, np.eye(3), angle, Z)
        assert abs(got / r - 1.0) <= 1e-13
    assert abs(strip(c, np.eye(3), 0.0, Z)[0] - 1.0) <= 1e-15 and np.allclose(hill48_from_ratios(1.0, 1.0, 1.0), (0.5, 0.5, 0.5, 1.5, 1.5, 1.5), atol=1e-15)
    rng = np.random.default_rng(1)
    for _ in range(20):
        a = rng.normal(size=3)
        n = np.cross(a, rng.normal(size=3))
        for R in (hill_axes(a), hill_axes(a, n)):
            assert np.abs(R.T @ R - np.eye(3)).max() <= 1e-14 and np.linalg.det(R) > 0.0
        s = rng.normal(size=(3, 3))
        s = s + s.T
        R = hill_axes(a, n)
        law = Hill48(E / 1.2, E / 2.6, SY, c, rotation=R)
        assert abs(float(law.yield_value(s[None])[0]) / hill(c, R.T @ s @ R)[0] - 1.0) <= 1e-13
        assert np.abs(hill_axes(a)[:, 2] - a / np.linalg.norm(a)).max() <= 1e-15
    y = hill48_from_yields(SY, PRINTED["between"], PRINTED["across"], 40.0)
    for angle, stress in ((0.0, SY), (40.0, PRINTED["between"]), (90.0, PRINTED["across"])):
        assert abs(SY / strip(y, hill_axes([1, 0, 0]), angle, Z)[0] / stress - 1.0) <= 1e-13


# ------------------------------------------------------------------------------------- DY2: strips cut at an angle
def part(law: dict[str, Any] | None, loads: list[Any], solid: bool = False, size: tuple[float, float] = (20.0, 10.0), cells: tuple[int, int] = (2, 1), **more: Any
         ) -> dict[str, Any]:
    return {"name": "strip", "units": {"length": "mm", "force": "N"}, **({} if solid else {"plane": "stress"}),
            "part": {"type": "box", "size": [*size, 2.0], "cells": [*cells, 1]} if solid else {"type": "rectangle", "size": [*size], "cells": [*cells]},
            "mesh": {"element": "H8" if solid else "Q9"}, "material": {"E": E, "nu": NU, "yield": SY, "law": law},
            "supports": [{"type": "fixed", "where": {"x": 0, "y": 0}, "components": "xy", "name": "one"},
                         {"type": "fixed", "where": {"x": 0, "y": size[1]}, "components": "x", "name": "two"},
                         *([{"type": "fixed", "where": "back", "components": "z", "name": "three"}] if solid else [])],
            "loads": {"pull": loads}, "history": {"loads": {"pull": {"table": [[0, 0], [1, 1]]}}, "step": 0.25, "report": {"end": 1}},
            "results": [{"strain": "plastic", "take": "mean"}], **more}


def run(content: dict[str, Any]) -> Outcome:
    return run_analysis(read_analysis(content), lambda _: None)


@pytest.mark.parametrize("kind", ["sheet", "printed"])
@pytest.mark.parametrize("solid", [False, True], ids=["plane", "space"])
@pytest.mark.parametrize("angle", [0.0, 25.0, 45.0, 70.0, 90.0])
def test_dy2_strips_at_an_angle(kind: str, solid: bool, angle: float) -> None:
    """A strip along x whose material is turned by ``angle``, 8 % above its yield stress: plastic strain, longer, thinner."""
    t = math.radians(angle)
    axis = [math.cos(t), math.sin(t), 0.0]
    if kind == "sheet":
        c, R, given = hill48_from_ratios(*SHEET), hill_axes(axis, Z), {"r": [*SHEET]}
    else:
        c, R, given = hill48_from_yields(SY, PRINTED["between"], PRINTED["across"]), hill_axes(axis), dict(PRINTED)
    q, along, r = strip(c, R, 0.0, Z)
    if solid and kind == "printed" and 0.0 < angle < 90.0:
        assert abs((R @ hill(c, R.T @ np.diag([1.0, 0, 0]) @ R)[1] @ R.T)[0, 2]) < 1e-15                      # no shear out of the plane: one layer is free
    stress = 1.08 * SY / q
    p = (stress * q - SY) / H
    o = run(part({"type": "hill", "hardening": H, "axis": axis, **given}, [{"type": "traction", "where": "right", "value": [stress, 0, 0][:3 if solid else 2]},
                                                                           {"type": "traction", "where": "left", "value": [-stress, 0, 0][:3 if solid else 2]}], solid))
    assert o.solution is not None
    u, X = o.solution.displacement("end"), o.model.mesh.points
    got_p = o.summary["results"][0]["cases"]["end"]["value"]
    right = X[:, 0] > 19.999
    longer = float(u[right, 0].mean() - u[X[:, 0] < 1e-9, 0].mean()) / 20.0
    top, low = (np.abs(X[:, 1] - y) < 1e-9 for y in (10.0, 0.0))
    wider = float(u[top & right, 1].mean() - u[low & right, 1].mean()) / 10.0
    plastic = np.array([longer - stress / E, wider + NU * stress / E])
    print(f"DY2 {kind}, {'space' if solid else 'plane'}, {angle:g}: p {got_p:.8f} and {p:.8f}, longer {plastic[0] / (p * along) - 1:.1e}, r {-plastic[1] / plastic.sum():.6f} and {r:.6f}")
    assert abs(got_p / p - 1.0) <= 1e-6 and abs(plastic[0] / (p * along) - 1.0) <= 1e-6
    assert abs(-plastic[1] / plastic.sum() / r - 1.0) <= 1e-6


# ------------------------------------------------------------------------- DY3, DY4: no direction, everything turned
def notched(law: dict[str, Any], **more: Any) -> dict[str, Any]:
    """A plate with a hole, one quarter of it, pulled until the hole flows."""
    content = part(law, [{"type": "traction", "where": "right", "value": [0.55 * SY, 0]}], **more)
    content["part"] = {"type": "drawing", "outline": {"type": "path", "start": [5, 0], "moves": [
        {"to": [20, 0], "name": "bottom"}, {"to": [20, 20], "name": "right"}, {"to": [0, 20], "name": "top"}, {"to": [0, 5], "name": "left"},
        {"to": "start", "centre": [0, 0], "clockwise": True, "name": "hole"}]}}
    content["mesh"] = {"size": 2.5}
    content["supports"] = [{"type": "fixed", "where": "left", "components": "x"}, {"type": "fixed", "where": "bottom", "components": "y"}]
    return content


def test_dy3_a_material_without_a_direction() -> None:
    """r = 1, 1, 1 and three equal yield stresses are J2, in a part with a hole."""
    j2 = run(notched({"type": "j2", "hardening": H, "saturation": 800.0, "rate": 30.0}))
    for given in ({"r": [1, 1, 1], "axis": [3, 1, 0]}, {"across": SY, "between": SY, "axis": [1, 2, 0]}, {"coefficients": [0.5, 0.5, 0.5, 1.5, 1.5, 1.5]}):
        o = run(notched({"type": "hill", "hardening": H, "saturation": 800.0, "rate": 30.0, **given}))
        assert o.solution is not None and j2.solution is not None
        u, v = o.solution.displacement("end"), j2.solution.displacement("end")
        a, b = (x.summary["results"][0]["cases"]["end"]["value"] for x in (o, j2))
        print(f"DY3 {list(given)[0]}: displacements {np.abs(u - v).max() / np.abs(v).max():.1e}, plastic strain {abs(a / b - 1):.1e} of {b:.2e}")
        assert np.abs(u - v).max() <= 1e-9 * np.abs(v).max() and abs(a / b - 1.0) <= 1e-8 and b > 1e-5


def test_dy4_a_part_that_is_turned_with_its_material() -> None:
    """The same strip lying and standing, loaded on a part of its edge, the material at 30 degrees in both; another direction gives another part."""
    def one(standing: bool, angle: float) -> Outcome:
        t = math.radians(angle + (90.0 if standing else 0.0))
        law = {"type": "hill", "hardening": H, "r": [2.5, 0.8, 1.4], "axis": [math.cos(t), math.sin(t), 0.0]}
        n = 6
        if standing:                                                                # x -> y, y -> -x: the box begins at x = -10
            content = part(law, [{"type": "traction", "where": {"set": "top", "x": [-10, 0]}, "value": [0, 500.0]}], size=(10.0, 20.0), cells=(n // 2, n))
            content["part"]["origin"] = [-10, 0]
            content["supports"] = [{"type": "fixed", "where": "bottom", "name": "one"}]
        else:
            content = part(law, [{"type": "traction", "where": {"set": "right", "y": [0, 10]}, "value": [500.0, 0]}], cells=(n, n // 2))
            content["supports"] = [{"type": "fixed", "where": "left", "name": "one"}]
        content["loads"]["pull"].append({"type": "traction", "where": "left" if standing else "top", "value": [-120.0, 0] if standing else [0, 120.0]})
        return run(content)
    lying, standing, other = one(False, 30.0), one(True, 30.0), one(False, 60.0)
    assert lying.solution is not None and standing.solution is not None and other.solution is not None
    Q = np.array([[0.0, -1.0], [1.0, 0.0]])
    X, u = lying.model.mesh.points, lying.solution.displacement("end")
    Y, v = standing.model.mesh.points, standing.solution.displacement("end")
    order = [int(np.argmin(np.linalg.norm(Y - Q @ x, axis=1))) for x in X]
    assert np.abs(Y[order] - X @ Q.T).max() <= 1e-12
    off = np.abs(v[order] - u @ Q.T).max() / np.abs(u).max()
    p = [o.summary["results"][0]["cases"]["end"]["value"] for o in (lying, standing, other)]
    print(f"DY4: {off:.1e}, plastic strain {p}")
    assert off <= 1e-9 and abs(p[1] / p[0] - 1.0) <= 1e-8 and p[0] > 1e-5 and abs(p[2] / p[0] - 1.0) > 0.01


# ------------------------------------------------------------------------------------------------ DY5: a limit load
@pytest.mark.parametrize("ratio", [0.4, 1.0, 4.0])
def test_dy5_a_tube_of_a_metal_with_its_own_way_through_the_thickness(ratio: float) -> None:
    """An ideal metal that is the same in all directions of the section and different along the tube, plane strain: the largest pressure is
    yield stress · sqrt(2 (1 + r)/(1 + 2 r)) · ln(b/a)."""
    F = 1.0 / (1.0 + ratio)
    law = Hill48(E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU)), SY, (F, F, 1.0 - F, 1.5, 1.5, F * (1.0 + 2.0 * ratio)))
    expected = SY * math.sqrt(2.0 * (1.0 + ratio) / (1.0 + 2.0 * ratio)) * math.log(2.0)
    m = rectangle(4, 4, 10.0, math.pi / 2, "Q9")
    r, w = m.points[:, 0] + 10.0, m.points[:, 1]
    X = np.column_stack([r * np.cos(w), r * np.sin(w)])
    X[np.abs(X) < 1e-12] = 0.0
    model = ElasticModel(replace(m, points=X), Elastic(E, NU), plane="strain").roller("bottom").roller("top").pressure("left", expected, case="p")
    s = PartHistory(model, law).run({"p": Course([0, 1.3], [0, 1.3])}, 0.05, {"end": 1.3}, 1e-3)
    print(f"DY5 r = {ratio}: {s.log[-1]['t']:.4f} of {expected:.2f} MPa")
    assert s.stopped and 0.99 <= s.log[-1]["t"] <= 1.01


# --------------------------------------------------------------------------- DY6: a plane; DY7: mistakes and the example
def test_dy6_the_stress_on_a_plane() -> None:
    """Against the definition for random stresses; in a file on a strip that is pulled."""
    rng = np.random.default_rng(4)
    v, n = rng.normal(size=(50, 6)), rng.normal(size=3)
    k = n / np.linalg.norm(n)
    for s, a, b in zip(v, stress_measure(v, "normal", "solid", 0.0, n.tolist()), stress_measure(v, "shear", "solid", 0.0, n.tolist()), strict=True):
        T = np.array([[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]])
        assert abs(a - k @ T @ k) <= 1e-13 and abs(b - math.sqrt(max((T @ k) @ (T @ k) - (k @ T @ k) ** 2, 0.0))) <= 1e-7
    three = rng.normal(size=(5, 3))
    assert np.allclose(stress_measure(three, "normal", "strain", 0.3, "z"), 0.3 * three[:, :2].sum(axis=1)) and np.allclose(stress_measure(three, "normal", "stress", 0.3, "x"), three[:, 0])
    pull = [{"type": "traction", "where": "right", "value": [100.0, 0]}, {"type": "traction", "where": "left", "value": [-100.0, 0]}]
    on = {"direction": [math.cos(0.5), math.sin(0.5), 0.0]}
    content = part(None, pull, results=[{"stress": "normal", **on}, {"stress": "shear", **on, "name": "in the layer"}], limits=[
        {"stress": "normal", **on, "upper": 70.0}, {"stress": "shear", **on, "upper": 45.0, "average": 2.0}])
    del content["material"]["law"], content["history"]
    o = run(content)
    first, second = (next(iter(q["cases"].values()))["value"] for q in o.summary["results"])
    assert abs(first - 100.0 * math.cos(0.5) ** 2) <= 1e-9 and abs(second - 100.0 * math.cos(0.5) * math.sin(0.5)) <= 1e-9
    assert [q["verdict"] for q in o.summary["limits"]] == ["FAIL", "PASS"] and "plane with the normal" in o.summary["limits"][0]["what"]


GOOD = {"type": "hill", "hardening": H, "r": [*SHEET]}
MISTAKES = [
    ({**GOOD, "across": 700.0}, "material.law"), ({"type": "hill"}, "material.law"), ({"type": "hill", "across": 700.0}, "material.law"),
    ({"type": "hill", **PRINTED, "normal": "z"}, "material.law.normal"), ({**GOOD, "r": [1.0, -1.0, 1.0]}, "material.law.r.1"), ({**GOOD, "r": [1.0, 1.0]}, "material.law.r"),
    ({"type": "hill", "coefficients": [0.5, 0.5, -0.4, 1.5, 1.5, 1.5]}, "material.law"), ({**GOOD, "axis": [1, 0, 1]}, "material.law"),
    ({**GOOD, "saturation": 800.0}, "material.law"), ({"type": "hill", "across": 200.0, "between": 900.0}, "material.law"), ({**GOOD, "axis": "w"}, "material.law.axis")]


@pytest.mark.parametrize("law,place", MISTAKES, ids=[f"{i}" for i in range(len(MISTAKES))])
def test_dy7_mistakes_have_a_place(law: dict[str, Any], place: str) -> None:
    with pytest.raises(ConfigError) as e:
        read_analysis(part(law, [{"type": "traction", "where": "right", "value": [1.0, 0]}]))
    assert place in [p for p, _ in e.value.errors]


def test_dy7_what_does_not_go_together() -> None:
    pull = [{"type": "traction", "where": "right", "value": [1.0, 0]}]
    large = part(GOOD, pull)
    large["history"]["large"] = True
    for content, place in ((large, "material.law"), (part(GOOD, pull, limits=[{"stress": "normal", "upper": 1.0}]), "limits.0.direction"),
                           (part(GOOD, pull, limits=[{"stress": "von_mises", "direction": "x", "upper": 1.0}]), "limits.0.direction")):
        with pytest.raises(ConfigError) as e:
            read_analysis(content)
        assert place in [p for p, _ in e.value.errors]


def test_dy7_the_example() -> None:
    """The lug of printed metal: built standing it flows where the one built lying does not, and the page repeats the direction."""
    f = ROOT / "examples" / "analysis" / "printed_lug.yaml"
    content = yaml.safe_load(f.read_text(encoding="utf-8"))
    lying, standing = run(content), run({**content, "material": {**content["material"], "law": {**content["material"]["law"], "axis": [1, 0, 0]}}})
    a, b = (o.summary["results"][0]["cases"]["at work"]["value"] for o in (lying, standing))
    print(f"DY7: plastic strain {a:.2e} built across the pull, {b:.2e} along it")
    assert 0.0 <= a < b and all(q["verdict"] in ("PASS", "FAIL", "UNVERIFIED") for q in lying.summary["limits"])
