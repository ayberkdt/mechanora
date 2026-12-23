"""Continuation of the interpolation exponent. Preregistration: docs/foundations/prereg/TMD_T3b_continuation.md."""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _flow_reference import topflow

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.design.interp import RAMP, SIMP
from toporlogy.optimization.study import Result, Study
from toporlogy.optimizers.schedule import InterpolationContinuation

QS = [197.0, 98.5, 19.7, 9.85]                                      # Alexandersen (2022): q0, q0/2, q0/10, q0/20


def _long_double_pipe(**more: Any) -> dict[str, Any]:
    port = [(1 / 6, 1 / 3), (2 / 3, 5 / 6)]

    def at(x: float, lo: float, hi: float) -> dict[str, Any]:
        return {"type": "in_box", "lo": [x - 1e-6, lo - 1e-5], "hi": [x + 1e-6, hi + 1e-5]}
    return {"domain": {"type": "box", "shape": [90, 60], "h": 1 / 60},
            "physics": {"type": "flow", "viscosity": 1.0, "alpha_max": 25000.0,
                        "inlets": [{"where": at(0.0, *p), "velocity": [1.0, 0.0]} for p in port],
                        "outlets": [{"where": at(1.5, *p)} for p in port]},
            "chain": [{"type": "density_filter", "rmin": 1.0}],         # radius 1: every element only sees itself
            "interpolation": {"type": "ramp", "q": QS[-1], "emin_ratio": 1e-8},
            "objective": "flow_dissipation", "constraints": [{"response": "fluid_volume", "upper": 1 / 3}],
            "optimizer": {"type": "mma", "move": 0.2}, "run": {"max_iter": 200, "tol": 0.01}, **more}


def _mbb(**more: Any) -> dict[str, Any]:
    return {"domain": {"type": "box", "shape": [60, 20]}, "material": {"E0": 1.0, "nu": 0.3},
            "supports": [{"type": "fixed", "dofs": "x", "where": {"type": "plane", "axis": "x", "at": "min"}},
                         {"type": "fixed", "dofs": "y", "where": {"type": "point", "at": ["max", "min"]}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["min", "max"]},
                                       "force": [0, -1]}]}],
            "chain": [{"type": "density_filter", "rmin": 2.0}], "objective": "compliance",
            "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "oc",
            "run": {"max_iter": 120, "tol": 0.01}, **more}


def _run(cfg: dict[str, Any]) -> tuple[Study, Result]:
    """The study and its run with the limits of the config (``Study.run`` alone stops after 100 iterations)."""
    s = build_setup(cfg).study
    return s, s.run(**cfg["run"])


def test_ic1_rule() -> None:
    interp = SIMP(Domain((2, 2)), penal=3.0)
    s = InterpolationContinuation(interp, [1.0, 2.0, 3.0], every=3, tol=0.01)
    seen = [(interp.penal, s.finished)]
    for it, change in enumerate([0.2, 0.2, 0.2, 0.005, 0.2, 0.001, 0.2, 0.2, 0.2], 1):
        seen.append((s.update(it, change), interp.penal, s.finished))          # type: ignore[arg-type]
    F, T = False, True
    assert seen == [(1.0, F), (F, 1.0, F), (F, 1.0, F), (T, 2.0, F), (T, 3.0, T), *[(F, 3.0, T)] * 5]
    assert s.state() == {"penal": 3.0}
    s.reset()
    assert (interp.penal, s.finished, s.state()) == (1.0, F, {"penal": 1.0})


def test_ic2_one_value_changes_nothing() -> None:
    a = build_setup(_mbb()).study.run(max_iter=15)
    b = build_setup(_mbb(schedule={"type": "interpolation_continuation", "values": [3.0]})).study.run(max_iter=15)
    assert np.array_equal(a.xphys, b.xphys) and a.objective == b.objective


@pytest.mark.slow
def test_ic3_ic4_channels_merge() -> None:
    s, r = _run(_long_double_pipe(schedule={"type": "interpolation_continuation", "values": QS}))
    ref, its, g = topflow(s.physics.flow, 1 / 3, 2.5e4, 2.5e-4, 250.0)
    _, c = _run(_long_double_pipe())
    assert s.schedule.finished
    mid = (45, slice(24, 36))                                       # between the pipes, half way
    print(f"\nIC3 published loop {ref:.5g} ({its} iterations); Study {r.objective:.5g} ({r.iterations}), "
          f"{r.objective / ref - 1:+.2%}; IC4 constant q {c.objective:.5g} ({c.iterations}), x {c.objective / ref:.3f}\n"
          f"    solid between the pipes at half length: {1 - g.reshape(90, 60)[mid].mean():.2f}, "
          f"{r.xphys.reshape(90, 60)[mid].mean():.2f}, {c.xphys.reshape(90, 60)[mid].mean():.2f}")
    assert abs(r.objective / ref - 1) <= 0.02
    assert c.objective >= 1.2 * ref


def test_ic5_refusals() -> None:
    d = Domain((2, 2))
    for interp, values, every, text in [(SIMP(d), [], 5, "values"), (SIMP(d), [0.5, 3], 5, "penal"),
                                        (RAMP(d), [float("nan")], 5, "values"), (RAMP(d), [-1.0], 5, "values"),
                                        (RAMP(d), [10.0], 0, "every"), (object(), [1.0], 5, "SIMP or RAMP")]:
        with pytest.raises(ValueError, match=text):
            InterpolationContinuation(interp, values, every)            # type: ignore[arg-type]
    with pytest.raises(ConfigError, match="SIMP or RAMP"):
        build_setup(_mbb(interpolation="hashin_shtrikman",
                         schedule={"type": "interpolation_continuation", "values": [1, 3]}))


def test_ic6_recorded_mbb() -> None:
    _, a = _run(_mbb())
    _, b = _run(_mbb(schedule={"type": "interpolation_continuation", "values": [1, 2, 3], "every": 30}))
    print(f"\nIC6 half MBB beam: p = 3 {a.objective:.5g} ({a.iterations}), p = 1, 2, 3 {b.objective:.5g} ({b.iterations}), "
          f"{b.objective / a.objective - 1:+.2%}")
    assert b.iterations > 60


def test_ic7_resume_restores_the_exponent(tmp_path: Path) -> None:
    """Post hoc: a run continued from a checkpoint in the middle of a step is the uninterrupted run, bit for bit. The
    checkpoint did not hold the interpolation, so the resumed run went on with the first value."""
    cfg = _mbb(schedule={"type": "interpolation_continuation", "values": [1, 2, 3], "every": 6, "tol": 0.0})
    ck = str(tmp_path / "run.ckpt")
    full = build_setup(cfg).study.run(max_iter=16, tol=0.0)
    build_setup(cfg).study.run(max_iter=9, tol=0.0, checkpoint=ck, checkpoint_every=9)
    s = build_setup(cfg).study
    r = s.run(max_iter=16, tol=0.0, resume=ck)
    assert s.interp.penal == 3.0 and r.iterations == full.iterations
    assert np.array_equal(r.x, full.x) and r.history["f0"] == full.history["f0"]
