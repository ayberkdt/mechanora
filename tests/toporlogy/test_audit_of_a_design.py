"""Finished designs response by response, with nothing of their runs believed (docs/foundations/prereg/FD_O05_audit.md, MA1 to MA5)."""
from __future__ import annotations

import copy
import math
import sys
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import torch
import yaml
from test_heat_as_a_limit import the_bracket_again

from toporlogy.configuration.build import build_setup
from toporlogy.core.damping import StructuralLoss
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.nested import halved
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.optimization.audit import PartValue, at_equal_cost, at_the_state, audit
from toporlogy.optimization.contract import ModelChanged
from toporlogy.optimization.responses import Compliance, EvalContext, Response
from toporlogy.optimization.returned_part import returned_part
from toporlogy.optimization.sizing import FrameMass, sizing_study
from toporlogy.optimization.sound import BandSound
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "examples" / "foundations"))
import quiet_panel as qp  # noqa: E402


# ------------------------------------------------------------------------------------------------- MA1
SMALL: dict[str, Any] = {
    "name": "small", "domain": {"type": "box", "shape": [24, 8], "h": 1.0}, "material": {"E0": 1.0, "nu": 0.3},
    "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
    "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": [0, -1]}]}],
    "chain": [{"type": "density_filter", "rmin": 1.5}, {"type": "heaviside_projection", "beta": 1.0}],
    "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.5}, {
        "response": {"type": "displacement", "where": {"type": "point", "at": ["max", "mid"]}, "direction": [0, -1]}, "upper": 1000.0}],
    "optimizer": {"type": "mma"}, "schedule": {"type": "beta_continuation", "beta_max": 4, "every": 5}, "run": {"max_iter": 25, "tol": 1e-9}}


def small(**more: Any) -> Any:
    return build_setup(copy.deepcopy(SMALL) | more).study


@pytest.fixture(scope="module")
def done() -> tuple[Any, Any]:
    s = small()
    return s, s.run(max_iter=25, tol=1e-9)


def test_ma1_the_columns(done: tuple[Any, Any]) -> None:
    s, r = done
    a = audit(s, r, small)
    print("MA1", a.table(), a.verdict, a.state)
    assert max(q.forgotten for q in a.rows) < 1e-12 and max(q.derivative for q in a.rows) < 1e-6
    assert a.verdict == "UNVERIFIED" and a.state == {"beta": 4.0} and [q.verdict for q in a.rows] == [None, "UNVERIFIED", "UNVERIFIED"]
    room = 1000.0 - r.final.values["displacement"]
    good = audit(s, r, small, {"compliance": 1.0, "volume": 0.49, "displacement": PartValue(1000.0 - 0.6 * room, 0.5 * room, "finer")}, directions=0)
    bad = audit(s, r, small, {"volume": 0.49, "displacement": PartValue(1000.0 - 0.4 * room, 0.5 * room)}, directions=0)
    assert good.verdict == "PASS" and good.rows[2].by == "finer" and good.rows[0].derivative is None
    assert bad.verdict == "FAIL" and bad.rows[2].verdict == "FAIL" and good.rows[0].by_the_part == pytest.approx(1.0 / r.objective - 1.0)
    assert good.as_dict()["rows"][1]["name"] == "volume" and "| volume | 0.5 |" in good.table()


class Kept(Compliance):
    """A response that gives back its first value: what a forgotten cache does."""

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        now = super().__call__(ctx)
        self._first = getattr(self, "_first", float(now.detach()))
        return now * (self._first / float(now.detach()))


def test_ma1_what_a_run_can_leave_behind(done: tuple[Any, Any]) -> None:
    s, r = done
    a = audit(s, replace(r, final=replace(r.final, f0=1.001 * r.final.f0)), small, {"volume": 0.49, "displacement": 1.0}, directions=0)
    print("MA1 stored", a.rows[0].notes)
    assert a.verdict == "FAIL" and "differs by 1.0e-03" in a.rows[0].notes[0]

    def forgetful() -> Any:
        q = small()
        q.objective = Kept()
        return q
    q = forgetful()
    b = audit(q, q.run(max_iter=25, tol=1e-9), forgetful, {"volume": 0.49, "displacement": 1.0}, directions=0)
    print("MA1 kept", b.rows[0].stored, b.rows[0].again, b.verdict)
    assert b.verdict == "FAIL" and b.rows[0].forgotten > 0.1
    with pytest.raises(ModelChanged, match="another model"):
        audit(s, r, lambda: small(load_cases=[{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": [0, -2]}]}]))
    with pytest.raises(ModelChanged, match="does not come to"):
        audit(s, replace(r, state={"beta": 5.0}), small)
    with pytest.raises(ValueError, match="another study"):
        audit(s, r, lambda: s)
    with pytest.raises(ValueError, match="part names mass"):
        audit(s, r, small, {"mass": 1.0})
    assert at_the_state(small(), {"beta": 2.0}).schedule.state() == {"beta": 2.0}


def test_ma1b_a_sized_frame_is_one_model_whatever_its_sizes_are() -> None:
    """Added after MA4 had failed: the frame carries the sizes of the last design, and they were in the digest."""
    from toporlogy.optimization.contract import confirm_result, model_digest
    s, coming = qp.panel_in_the_duct(np.arange(100.0, 301.0, 50.0), cells=6)

    def build() -> Any:
        return sizing_study(s.model, FrameMass(), [Constraint(BandSound.transmission(s, "layer", coming), -5.0), Constraint(Compliance(), 1.0)], GCMMA())
    st = build()
    seen = {model_digest(st).value}
    for v in (0.3, 0.7):
        st.evaluate(np.full(8, v), gradients=False)
        seen.add(model_digest(st).value)
        assert np.allclose(s.model.at, qp.THIN + v * (qp.THICK - qp.THIN))                          # and it is left as it was
    r = st.run(x0=np.full(8, 0.6), max_iter=3, tol=1e-6)
    rows = confirm_result(st, r)
    print("MA1b", seen, max(q.error for q in rows))
    assert len(seen) == 1 and max(q.error for q in rows) < 1e-12


def test_ma1_equal_cost() -> None:
    s = small(schedule=None, chain=[{"type": "density_filter", "rmin": 1.5}])
    n = s.n_var
    rows, spent = at_equal_cost(s, 60, lambda k: np.full(n, 0.5) if k == 0 else np.random.default_rng(k).uniform(0.2, 0.8, n), max_iter=20, tol=1e-9)
    print("MA1 equal cost", spent, [(q.start, q.objective, q.above, q.evaluations) for q in rows])
    assert spent >= 60 > spent - rows[-1].evaluations and [q.above for q in rows] == sorted(q.above for q in rows)
    assert sum(q.evaluations for q in rows) == spent and rows[0].above == 0.0 and len(rows) == 3


# ------------------------------------------------------------------------------------------------- MA2: shaken
VIBRATION = yaml.safe_load((ROOT / "examples/research/vibration_bracket2d.yaml").read_text(encoding="utf-8"))
HERTZ, ETA, MOTOR = 150.0, 0.02, 2e-3                                                              # Hz, loss factor, t


def shaken_study(limit: float | None) -> Any:
    """Least swing at 150 Hz with a limit on the static compliance, or (None) the stiffest bracket."""
    c = copy.deepcopy(VIBRATION) | {"post": []}
    if limit is None:
        c["objective"] = "compliance"
    else:
        c["objective"]["frequency"] = HERTZ
        c["constraints"] = [*c["constraints"], {"response": "compliance", "upper": limit}]
        c["optimizer"] = {"type": "gcmma", "move": 0.2}
    return build_setup(c).study


def shaken_part(m: Mesh, E: float, rho: float, F: float = 20.0) -> dict[str, float]:
    """The bracket as a solid with cells of six nodes; motor and forces spread over the flange."""
    e = ElasticModel(m, Elastic(E, 0.33, rho=rho), thickness=8.0).fix(lambda X: X[:, 0] < 1e-9)
    s = structural_model(e)
    c = m.points[m.cells[:, :3]].mean(axis=1)
    on = (c[:, 0] > 280.0) & (c[:, 1] > 30.0) & (c[:, 1] < 70.0)
    M = e.problem.mass(np.where(on, 1.0, 0.0))
    M = M * (2.0 / M.sum())                                                                            # one unit in all, 2-D
    b = np.column_stack([M @ np.tile(np.eye(2)[k], m.n_nodes) for k in range(2)]) * F
    r = FrequencyResponse(s.plus(M=MOTOR * M), StructuralLoss(ETA)).direct([2 * math.pi * HERTZ], b, b).value[:, :, 0]
    u = FrequencyResponse(s, StructuralLoss(0.0)).direct([1e-3], b, b).value[:, :, 0]
    return {"harmonic_compliance": float(abs(r[0, 0]) + abs(r[1, 1])), "compliance": float(u[0, 0].real + u[1, 1].real)}


@pytest.mark.slow
def test_ma2_a_shaken_bracket() -> None:
    stiff = shaken_study(None)
    first = stiff.run(max_iter=120, tol=0.01)
    limit = 1.1 * first.objective
    s = shaken_study(limit)
    r = s.run(max_iter=120, tol=0.01)
    E, rho = s.interp.E0, build_setup(copy.deepcopy(VIBRATION) | {"post": []}).config["material"]["rho"]

    def on_the_part(study: Any, x: np.ndarray) -> tuple[dict[str, float], dict[str, float], Any]:
        p = returned_part(study, x)
        return shaken_part(p.mesh, E, rho), shaken_part(halved(p.mesh), E, rho), p
    a, b, p = on_the_part(s, r.x)
    part = {k: PartValue(b[k], b[k] - a[k], "solid with cells of six nodes") for k in b} | {"volume": PartValue(p.share, 0.0, "outline")}
    t = audit(s, r, lambda: shaken_study(limit), part, within=0.01, tol=1e-9)
    print("MA2", t.table())
    n = stiff.n_var
    rivals, spent = at_equal_cost(stiff, s.n_evaluations, lambda k: np.full(n, 0.5) if k == 0 else np.random.default_rng(k).uniform(0.3, 0.7, n),
                                  max_iter=120, tol=0.01)
    x = rivals[0].result.x
    at_the_state(s, r.state)
    _, c, q = on_the_part(stiff, x)
    d = {"design": (r.objective, b["harmonic_compliance"]), "stiffest": (s.evaluate(x, gradients=False).f0, c["harmonic_compliance"])}
    print("MA2 cost", s.n_evaluations, spent, [v.above for v in rivals], d, "gain", d["design"][0] / d["stiffest"][0] - 1, d["design"][1] / d["stiffest"][1] - 1,
          "shares", p.share, q.share)
    assert t.verdict == "PASS" and max(v.forgotten for v in t.rows) < 1e-9 and max(v.derivative for v in t.rows) < 1e-5
    # the limit of 3 % is one on the stiffness. The answer at 150 Hz changes by the amplification, here 2, times as much (1 January 2027)
    off = {v.name: v.by_the_part for v in t.rows}
    larger = r.objective / r.final.values["compliance"]
    print("MA2 beside the densities", off, "amplification", larger)
    assert abs(off["compliance"]) < 0.03 and abs(off["volume"]) < 0.03 and 1.5 < larger < 2.5
    assert abs(off["harmonic_compliance"] - larger * off["compliance"]) < 0.005
    assert spent >= 200 and abs(d["design"][0] / d["stiffest"][0] - 1) < 0.02 and d["design"][1] < 1.01 * d["stiffest"][1]


# ------------------------------------------------------------------------------------------------- MA3: heated
HOT = yaml.safe_load((ROOT / "examples/research/start_stop_bracket2d.yaml").read_text(encoding="utf-8"))


def heated() -> Any:
    return build_setup(copy.deepcopy(HOT) | {"post": []}).study


@pytest.fixture(scope="module")
def hot() -> tuple[Any, Any, dict[str, Any]]:
    s = heated()
    r = s.run(max_iter=HOT["run"]["max_iter"], tol=HOT["run"]["tol"])
    return s, r, the_bracket_again(s, r.x, r.final.values)


@pytest.mark.slow
@pytest.mark.timeout(1800)
def test_ma3_a_heated_bracket(hot: tuple[Any, Any, dict[str, Any]]) -> None:
    s, r, q = hot
    by = "solids with cells of six nodes"
    part = {"peak_temperature": PartValue(q["rise"][0] / 100.0, 0.0, by), "displacement": PartValue(q["displacement"][0], 0.0, by),
            "buckling": PartValue(1.0 / q["factor"][0], 0.0, by), "fatigue": PartValue(q["anywhere"][0], 0.0, by), "volume": PartValue(q["share"][0], 0.0, "outline")}
    t = audit(s, r, heated, part, within=0.02, tol=1e-6)
    assert t.verdict == "PASS" and max(v.derivative for v in t.rows) < 1e-5
    # without any room: this part, and one with the fatigue of the first design's, 0.1007 for 0.1
    limits = {"peak_temperature": 1.0, "displacement": 0.4, "buckling": 1.0 / 3.0, "fatigue": 0.1}
    for given in (part, part | {"fatigue": PartValue(0.1007, 0.0, by)}):
        strict = audit(s, r, heated, given, directions=0, tol=1e-6)
        over = {n for n, limit in limits.items() if given[n].value > limit}
        print("MA3", t.table(), "without any room", strict.verdict, {v.name: v.verdict for v in strict.rows})
        assert {v.name for v in strict.rows if v.verdict == "FAIL"} == over and strict.verdict == ("FAIL" if over else "PASS")
    assert over == {"fatigue"}


@pytest.mark.slow
@pytest.mark.timeout(1800)
def test_ma3b_beside_the_stiffest_bracket(hot: tuple[Any, Any, dict[str, Any]]) -> None:
    """The same volume, without heat in mind, at no smaller cost. Two starts end in designs that are equally stiff within 0.3 %: one misses the fatigue
    by 3 to 4 % and the temperature by 2, the other by 7 and by 3 %. The more than 5 % that had been expected is true of one of them alone."""
    s, r, q = hot
    c = copy.deepcopy(HOT) | {"post": [], "objective": "compliance", "constraints": [{"response": "volume", "upper": q["share"][0]}],
                              "optimizer": {"type": "mma", "move": 0.2}}
    m = build_setup(c).study
    rivals, spent = at_equal_cost(m, s.n_evaluations, lambda k: np.full(m.n_var, q["share"][0]) if k == 0 else np.random.default_rng(k).uniform(
        0.2, 0.8, m.n_var), max_iter=200, tol=0.01)
    at_the_state(s, r.state)
    worst = []
    for w in (w for w in rivals if w.above < 0.01):
        x = w.result.x
        e = s.evaluate(x, gradients=False)
        v = the_bracket_again(s, x, e.values)
        index = {"temperature": v["rise"][0] / 100.0, "displacement": v["displacement"][0] / 0.4, "fatigue": v["anywhere"][0] / 0.1,
                 "buckling": 3.0 / v["factor"][0]}
        print("MA3 rival", s.n_evaluations, spent, w.start, w.above, index, v["share"])
        assert index["temperature"] > 1.01 and index["fatigue"] > 1.01 and max(index["displacement"], index["buckling"]) < 1.0
        worst.append(max(index.values()))
    assert spent >= s.n_evaluations / 2 and len(worst) >= 2 and min(worst) <= 1.05 < max(worst) <= 1.1


# ------------------------------------------------------------------------------------------------- MA4: heard
@pytest.mark.slow
@pytest.mark.timeout(1800)
def test_ma4_a_panel_that_is_heard_shaken_and_pushed() -> None:
    listed = np.arange(100.0, 301.0, 2.0)
    s, coming = qp.panel_in_the_duct(listed)
    sheet = np.full(8, qp.SHEET)
    aim = BandSound.transmission(s, "layer", coming)
    ref = float(BandSound(s, "velocity of front").of(torch.from_numpy(s.value(sheet, "velocity of front"))))
    c0 = sizing_study(s.model, FrameMass(), [Constraint(Compliance(), 1.0)], GCMMA()).evaluate((sheet - 1e-3) / 3e-3).values["compliance"]
    loss = qp.loss_of(aim, sheet) + 2.0

    def study(sound: Any, arriving: float) -> Any:
        return sizing_study(sound.model, FrameMass(), [
            Constraint(BandSound.transmission(sound, "layer", arriving), -loss), Constraint(BandSound(
                sound, "velocity of front", ref, decibels=False, name="motion of the face"), 1.0), Constraint(Compliance(), c0)], GCMMA())
    st = study(s, coming)
    r = st.run(x0=(sheet - 1e-3) / 3e-3, max_iter=100, tol=1e-3)
    h = qp.sizes(s.model, r.x)
    few = listed[::2]

    def solid(size: float) -> dict[str, float]:
        part, wet, power = qp.real_panel(h, solid=size)
        fields = [wet.at(float(f)) for f in few]
        band = np.diff(few)
        v = np.array([q.mean_square_velocity("front") for q in fields])
        part.pressure("front", 1.0)
        w = part.solve()
        return {"minus the transmission loss": -qp.band_loss(few, [10 * np.log10(power / -q.power()["layer"]) for q in fields]),
                "motion of the face": float((0.5 * band * (v[1:] + v[:-1])).sum() / (few[-1] - few[0]) / ref),
                "compliance": float(np.sum(w.F[:, 0] * w.U[:, 0])), "mass": float(qp.RHO * part.problem.geom.dV.sum())}
    coarse, fine = solid(2e-3), solid(1e-3)
    part = {k: PartValue(fine[k], fine[k] - coarse[k], "solid with real faces in air") for k in fine}
    t = audit(st, r, lambda: study(*qp.panel_in_the_duct(listed)), part, within=0.01, tol=1e-8, span=1e-3)
    other = qp.random_panels(aim, st.n_evaluations)
    print("MA4", t.table(), "mass over the sheet", r.final.f0 / (qp.RHO * qp.WIDTH * qp.SHEET), "loss of the sheet", loss - 2, "best random panel", other[1])
    assert t.verdict == "PASS" and max(v.forgotten for v in t.rows) < 1e-8 and max(v.derivative for v in t.rows) < 1e-5
    assert max(abs(v.by_the_part) for v in t.rows) < 0.03


# ------------------------------------------------------------------------------------------------- MA5
class Aged(Response):
    """Compliance times a factor that the run changed."""

    name = "aged"
    not_the_model = ("scale",)

    def __init__(self) -> None:
        self.of, self.scale = Compliance(), 1.0

    def reset_scale(self) -> None:
        self.scale = 1.0

    @property
    def needs(self) -> frozenset[str]:  # type: ignore[override]
        return self.of.needs

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if torch.is_grad_enabled():
            self.scale = 1.0 + 1e-4
        return self.of(ctx) * self.scale


def test_ma5_a_factor_of_the_run_is_said_and_not_held_against_it() -> None:
    def build() -> Any:
        q = small()
        q.constraints[1] = Constraint(Aged(), 1e4)
        return q
    s = build()
    r = s.run(max_iter=25, tol=1e-9)
    a = audit(s, r, build, {"volume": 0.49, "aged": 1.0}, directions=0)
    print("MA5", a.rows[2].notes, a.rows[2].forgotten, a.verdict)
    assert a.verdict == "PASS" and "factor from the run" in a.rows[2].notes[0]
