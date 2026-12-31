"""LH — life from finished states (preregistration: docs/foundations/prereg/FD_T07_life_from_states.md)."""
from pathlib import Path

import numpy as np
import pytest

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.fatigue import LifeCurve, closed_cycles
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh.life import LoadProgramme, part_life, plane_signal

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "analysis"
BAR = """
name: bar
units: {length: mm, force: N}
part:
  type: drawing
  outline:
    type: path
    start: [0, 0]
    moves: [{to: [40, 0]}, {to: [40, 9]}, {to: [23, 9]}, {to: [17, 9], through: [20, 6], name: notch}, {to: [0, 9]}, {to: start}]
mesh: {size: 3, element: T6}
thickness: 5
material: {E: 200 GPa, nu: 0.3, yield: 300 MPa, LAWfatigue: {strength: 200 MPa, life: 1.0e6, k: 6, range: [1.0e3, 1.0e7], mean: swt}}
supports: [{type: roller, where: {x: 0}, name: left}, {type: roller, where: {y: 0}, name: middle}]
loads:
  pull: [{type: traction, where: {x: 40}, value: [100 MPa, 0]}]
  side: [{type: traction, where: {y: 9}, value: [0, 10 MPa]}]
MORE
limits: [{life: duty, lower: 100, safety: 2}]
"""


def file(law="", more=""):
    return BAR.replace("LAW", law).replace("MORE", more)


def run(tmp_path, text):
    p = tmp_path / "a.yaml"
    p.write_text(text)
    return run_analysis(read_analysis(p))


def test_lh1_a_linear_history(tmp_path):
    a = run(tmp_path, file("law: {type: j2, hardening: 1 GPa}, ", """
history:
  loads: {pull: {table: [[0, 0], [1, 0.8], [2, 0.1], [3, 1.0], [4, 0.8]]}, side: {table: [[0, 0], [1, 0], [2, 1], [3, -0.5], [4, 0]]}}
  step: 0.5
  report: {a: 1, b: 2, c: 3, d: 4}
fatigue: {duty: {blocks: [{cycles: 500, states: [a, b, c, d]}]}}""").replace("yield: 300 MPa", "yield: 9000 MPa"))
    b = run(tmp_path, file(more="fatigue: {duty: {blocks: [{cycles: 500, loads: {pull: [0.8, 0.1, 1.0, 0.8], side: [0, 1, -0.5, 0]}}]}}"))
    s, t = a.summary["fatigue"][0], b.summary["fatigue"][0]
    print("LH1", s["life"], t["life"], s["least"], t["least"], s["kind"], s["normal"], len(s["cycles"]))
    assert s["life"] == pytest.approx(t["life"], rel=1e-9)
    for k in ("least", "most"):                                 # the plane is known to 1e-8 only, and these follow it in the first power
        assert s[k] == pytest.approx(t[k], rel=1e-6)
    assert s["at"] == t["at"] and s["kind"] == t["kind"] and s["open"] == []
    np.testing.assert_allclose([[q["amplitude"], q["mean"], q["count"]] for q in s["cycles"]],
                               [[q["amplitude"], q["mean"], q["count"]] for q in t["cycles"]], rtol=1e-7, atol=1e-6)


ONCE = """
history:
  loads: {pull: {table: [[0, 0], [1, TOP], [2, 0.2], [3, 1.2], [4, 0.2]]}, side: {table: [[0, 0]]}}
  step: 0.1
  report: {over: 1, low: 2, high: 3, low again: 4}
fatigue: {duty: {blocks: [{states: [over]}, {cycles: 1000, states: [low, high, low again]}]}}"""


def test_lh2_yielded_once(tmp_path):
    o = run(tmp_path, file("law: {type: j2, hardening: 2 GPa}, ", ONCE.replace("TOP", "1.9")))
    t = o.summary["fatigue"][0]
    at = np.argmin(np.linalg.norm(o.model.mesh.points - t["at"], axis=1))
    c, a = np.argwhere(o.model.mesh.cells == at)[0]
    names = ["over", "low", "high", "low again"]
    six = o.six_of(names)[:, c, a]
    p = LoadProgramme.of([(1, {k: [1.0 * (k == v) for v in names[:1]] for k in names}), (1000, {k: [1.0 * (k == v) for v in names[1:]] for k in names})])
    x = plane_signal(six, p, t["kind"], np.array(t["normal"]), np.array(t["direction"]))
    curve = LifeCurve.line(200.0, 1e6, 6.0, (1e3, 1e7), mean="swt")

    mean = x if t["kind"] == "normal" else six[:, :3].sum(axis=1)                     # of a shear stress: that of the trace

    def damage(x, m):
        i, j = (k[0][k[0] >= 0] for k in closed_cycles(x))
        return sum(1.0 / float(curve.cycles(curve.equivalent(0.5 * abs(x[a] - x[b]), 0.5 * (m[a] + m[b])))) for a, b in zip(i, j, strict=True))
    total = 999.0 * damage(x[1:], mean[1:]) + damage(x, mean)
    o2 = run(tmp_path, file("law: {type: j2, hardening: 2 GPa}, ", ONCE.replace("TOP", "1.2")))
    plain = o2.summary["fatigue"][0]
    print("LH2", t["life"], 1.0 / total, "without the overload", plain["life"], t["open"], plain["open"], float(o.plastic("over").max()))
    assert t["life"] == pytest.approx(1.0 / total, rel=1e-9)
    assert t["life"] > 1.5 * plain["life"] and float(o.plastic("over").max()) > 1e-3
    assert t["open"] == [] and o.summary["limits"][0]["verdict"] in ("PASS", "FAIL")


@pytest.mark.parametrize(("change", "says"), [
    (("[low, high, low again]", "[low, high]"), "ends with other loads"),
    (("[3, 1.2], [4, 0.2]", "[3, 1.2], [3.5, 0.0], [3.8, 0.9], [4, 0.2]"), "loads turn at 3.5, 3.8"),
    (("[2, 0.2], [3, 1.2], [4, 0.2]", "[2, -2.2], [3, 2.6], [4, -2.2]"), "flows by"),
    (("[low, high, low again]", "[high, low]"), "does not follow the time")])
def test_lh3_the_verdict_stays_open(tmp_path, change, says):
    text = ONCE.replace("TOP", "1.9")
    assert change[0] in text
    o = run(tmp_path, file("law: {type: j2, hardening: 2 GPa}, ", text.replace(*change)))
    v = o.summary["limits"][0]
    print("LH3", v["verdict"], v["why"])
    assert v["verdict"] == "UNVERIFIED" and says in v["why"]
    assert any(f["code"] == "no_cycle" and says in f["text"] for f in o.summary["findings"])


def test_lh3_a_state_that_is_not_reached(tmp_path):
    o = run(tmp_path, file("law: {type: j2, hardening: 0 GPa}, ", ONCE.replace("TOP", "6.0")))
    v = o.summary["limits"][0]
    print("LH3", v["verdict"], v["why"])
    assert v["verdict"] == "UNVERIFIED" and "did not reach" in v["why"]


def test_lh4_the_same_states(tmp_path):
    o = run(tmp_path, file("law: {type: j2, hardening: 2 GPa}, ", ONCE.replace("TOP", "1.9")))
    used = o.summary["fatigue"][0]["states used"]
    assert used == {k: o.history.state(k).digest for k in ("over", "low", "high", "low again")}
    assert used == {k: o.summary["cases"][k]["state"] for k in used} and len(set(used.values())) == 4


def test_lh5_beyond_what_is_known(tmp_path):
    more = ONCE.replace("TOP", "1.9")
    o = run(tmp_path, file("law: {type: j2, hardening: 2 GPa}, ", more).replace("range: [1.0e3, 1.0e7]", "range: [9.0e5, 1.1e6]").replace(
        "lower: 100", "lower: 1.0e4"))
    v = o.summary["limits"][0]
    print("LH5", v["verdict"], v["why"], v["value"])
    assert v["verdict"] == "UNVERIFIED" and "outside the data of the curve" in v["why"]


def test_lh6_a_joint_with_contact(tmp_path):
    text = (EXAMPLES / "bolted_joint.yaml").read_text(encoding="utf-8")
    assert "materials:" in text or "material:" in text
    text = text.replace("yield: 640 MPa", "yield: 640 MPa, fatigue: {strength: 60 MPa, life: 2.0e6, k: 3, range: [1.0e4, 1.0e7], mean: none}")
    text = text.replace("limits:", "fatigue: {duty: {blocks: [{cycles: 1000, states: [tighten, service]}]}}\nlimits:\n  - {life: duty, lower: 10, region: bolt}")
    p = tmp_path / "a.yaml"
    p.write_text(text)
    o = run_analysis(read_analysis(p))
    t = o.life("duty", {"region": "bolt"})
    S = o.six_of(["tighten", "service"]).reshape(2, -1, 6)[:, (np.repeat(np.isin(np.arange(o.model.mesh.n_cells), o.model.mesh.region("bolt")), 6))]
    f = part_life(S, LoadProgramme.of([(1000, {"tighten": [1, 0], "service": [0, 1]})]), LifeCurve.line(60.0, 2e6, 3.0, (1e4, 1e7), mean="none"))
    print("LH6", t["life"], 1.0 / f.damage[1], t["at"], t["states used"])
    assert t["life"] == pytest.approx(1.0 / f.damage[1], rel=1e-9)


@pytest.mark.parametrize(("old", "new", "place", "says"), [
    ("states: [low, high, low again]", "states: [low, hihg, low again]", "fatigue.duty.blocks.1.states", 'did you mean "high"'),
    ("states: [over]", "states: []", "fatigue.duty.blocks.0.states", "has no state"),
    ("states: [over]", "loads: {pull: 1}", "fatigue.duty.blocks.0", "do not add"),
    ("states: [over]", "states: [over], loads: {pull: 1}", "fatigue.duty.blocks.0", "needs one of states, loads and file")])
def test_lh7_refused(tmp_path, old, new, place, says):
    text = file("law: {type: j2, hardening: 2 GPa}, ", ONCE.replace("TOP", "1.9"))
    assert old in text
    p = tmp_path / "a.yaml"
    p.write_text(text.replace(old, new))
    with pytest.raises(ConfigError) as e:
        read_analysis(p)
    assert any(k == place and says in v for k, v in e.value.errors), e.value.errors


def test_lh8_the_example(tmp_path):
    text = (EXAMPLES / "pressed_tube.yaml").read_text(encoding="utf-8")
    o = run(tmp_path, text)
    without = run(tmp_path, text.replace("[1, 5.5]", "[1, 3]"))
    a, b = (v.summary["limits"][0] for v in (o, without))
    print("LH8", a["verdict"], a["value"], b["verdict"], b["value"], a["why"], b["why"])
    assert a["verdict"] == "PASS" and b["verdict"] == "FAIL"
    assert 2.5 < a["value"] / b["value"] < 3.6
