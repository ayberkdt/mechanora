"""``toporlogy validate`` and ``run`` work for every registered physics.

Regression test: before 22 Dec 2026 both commands stopped with ``AttributeError: ... has no attribute 'free'`` for the
physics without load cases or with a wrapped solver (``transient_heat``, ``plate``, ``thermoelastic``,
``dynamics_newmark``), although the same configs ran from Python and no test started them through the CLI."""
from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from test_compatibility import VOL, mod, physics_for

import toporlogy.configuration.build  # noqa: F401  (registers the built-in components)
from toporlogy.configuration.registry import REGISTRY
from toporlogy.execution.cli import main

OBJECTIVE = {"transient_heat": "transient_thermal_compliance", "dynamics_newmark": "dynamic_compliance",
             "nonlinear_elasticity": "end_compliance", "heat_conduction": "thermal_compliance",
             "flow": "flow_dissipation", "conjugate_heat": "thermal_compliance",
             "modal": {"type": "maximize", "response": {"type": "min_eigenvalue_ks"}}}


@pytest.mark.parametrize("physics", REGISTRY.names("physics"))
def test_validate_and_run_from_the_command_line(physics: str, tmp_path: Path, capsys) -> None:
    base, ph = physics_for(physics)
    cfg = mod(base, physics=ph, objective=OBJECTIVE.get(physics, "compliance"), constraints=[VOL], run={"max_iter": 2})
    if physics == "tensor_elasticity":
        cfg["material"] = {"E0": 1.0}
        cfg["interpolation"] = {"type": "tensor_phases", "phases": [{"name": "s", "isotropic": {"E": 1.0, "nu": 0.3}}]}
    if physics == "plate":                                    # held on all four edges, else it is a mechanism
        cfg["supports"] = [{"type": "fixed", "where": {"type": "union", "of": [
            {"type": "plane", "axis": a, "at": at} for a in "xy" for at in ("min", "max")]}}]
    path = tmp_path / "c.yaml"
    path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    assert main(["validate", str(path)]) == 0
    assert "free" in capsys.readouterr().out
    code = main(["run", str(path), "--out", str(tmp_path / "run")])
    out = capsys.readouterr().out
    assert code in (0, 1) and "RESULT" in out, out                 # 1: two iterations do not converge
