"""Unsupported combinations of the compatibility matrix fail closed (08 §3, ``toporlogy.configuration.catalog``).

Every ``UNSUPPORTED`` cell of ``RESPONSE_MATRIX`` and every ``UNSUPPORTED`` rule of ``RULES`` that the build is said to
enforce (``enforced`` = component or catalog) has a probe here: the build must raise with a message matching the
probe's pattern. A meta-test checks that no such cell or rule is left without a probe.

POST HOC (label of docs/vv_katalog.md §5): an exploratory probe run on 2026-11-26 (00:2x +0300, scratch script, not
pre-registered) built 44 combinations before these tests were written; it found two combinations that failed late
with unrelated errors (modal + a state response: ``AttributeError: 'Modal' object has no attribute 'solve'``;
buckling with oblique supports: ``ValueError: wrong M dimensions``) and the build now refuses them
(:func:`toporlogy.configuration.catalog.check_build`). The patterns below were written after that run.
"""
from __future__ import annotations

import copy
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import torch
import yaml

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.catalog import RESPONSE_MATRIX, RULES, UNSUPPORTED, check_build
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.material import Strength
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.update_derivative import DerivativeUnavailable
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.mesh import rectangle
from toporlogy.fem.shell import FlatShell, cylinder_surface
from toporlogy.optimization.history_adjoint import HistoryStep, SolvedHistory
from toporlogy.optimization.laminate_responses import LaminateMass
from toporlogy.optimization.mesh_responses import MeshBuckling, MeshFailureIndex, MeshModal
from toporlogy.optimization.mesh_study import MeshDomain
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.shell_study import ShellDomain, ShellPhysics
from toporlogy.optimization.strength import Criterion
from toporlogy.optimization.stress import VonMises

B2: dict[str, Any] = {
    "domain": {"type": "box", "shape": [12, 6], "h": 1.0},
    "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
    "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]}, "force": [0, -1]}]}],
    "chain": [{"type": "density_filter", "rmin": 1.5}],
    "constraints": [{"response": "volume", "upper": 0.5}],
    "optimizer": "mma",
}
B3 = copy.deepcopy(B2)
B3["domain"] = {"type": "box", "shape": [8, 4, 4], "h": 1.0}
B3["load_cases"][0]["loads"][0] = {"type": "force", "where": {"type": "point", "at": ["max", "min", "min"]},
                                   "force": [0, -1, 0]}
ORTHO = {"E1": 1.0, "E2": 0.5, "E3": 0.5, "G12": 0.3, "G13": 0.3, "G23": 0.2, "nu12": 0.3, "nu13": 0.3, "nu23": 0.3,
         "angle": 30.0}
PHASES = [{"name": "a", "E": 0.5, "density": 0.5, "cost": 1.0}, {"name": "b", "E": 1.0, "density": 1.0, "cost": 2.0}]
VOL = {"response": "volume", "upper": 0.5}
BUCK = {"response": {"type": "buckling", "load_factor": 0.02}}


def mod(base: dict[str, Any], **kw: Any) -> dict[str, Any]:
    c = copy.deepcopy(base)
    c.update(copy.deepcopy(kw))
    return c


def two_case_supports(base: dict[str, Any]) -> list[dict[str, Any]]:
    """Two load cases, the second with its own supports (per-case supports)."""
    case = base["load_cases"][0]
    own = [{"type": "fixed", "where": {"type": "plane", "axis": "y", "at": "min"}}]
    return [copy.deepcopy(case), dict(copy.deepcopy(case), supports=own)]


TRANSIENT = ("transient_heat", "dynamics_newmark")
OTHER_STATE = ("heat_conduction", "flow", "conjugate_heat")           # static state, but no displacement field
HEAT_BASE = {k: v for k, v in B2.items() if k != "load_cases"}        # heat: no load cases, supports are sinks
FLOW_BASE = {k: v for k, v in HEAT_BASE.items() if k != "supports"}   # flow: no supports either
FLOW = {"viscosity": 1.0, "alpha_max": 100.0,
        "inlets": [{"where": {"type": "plane", "axis": "x", "at": "min"}, "velocity": [1.0, 0.0]}],
        "outlets": [{"where": {"type": "plane", "axis": "x", "at": "max"}}]}


def physics_for(p: str) -> tuple[dict[str, Any], dict[str, Any]]:
    """(base config, physics spec) able to build physics ``p`` with a volume constraint."""
    if p == "transient_heat":
        return HEAT_BASE, {"type": p, "dt": 0.5, "n_steps": 3, "source_density": 1.0}
    if p == "heat_conduction":
        return HEAT_BASE, {"type": p, "source_density": 1.0}
    if p == "flow":
        return FLOW_BASE, {"type": p, **FLOW}
    if p == "conjugate_heat":
        return FLOW_BASE, {"type": p, **FLOW, "k_fluid": 1.0, "k_solid": 10.0, "heat_capacity": 1.0,
                           "source_density": 1.0}
    if p == "dynamics_newmark":
        return B2, {"type": p, "dt": 1.0, "n_steps": 3}
    if p == "thermoelastic":
        return B2, {"type": p, "alpha": 1e-2}
    if p == "thermomechanical":
        return B2, {"type": p, "alpha": 1e-2, "heat": {"source_density": 1.0, "sinks": [
            {"where": {"type": "plane", "axis": "x", "at": "min"}, "value": 0.0}]}}
    if p == "free_body":
        return {k: v for k, v in B2.items() if k != "supports"}, {"type": p}
    if p == "plate":
        return HEAT_BASE, {"type": p, "thickness": 0.1, "pressure": 1.0}         # own load, no load cases
    return (B3 if p == "elasticity_gmg" else B2), {"type": p}


STATE = {  # response spec (objective) for a state response
    "compliance": "compliance",
    "robust_compliance": "robust_compliance",
    "displacement": {"type": "displacement", "where": {"type": "point", "at": ["max", "min"]}, "direction": "y"},
    "stress": {"type": "stress", "sigma_lim": 1.0},
    "fatigue": {"type": "fatigue", "blocks": [{"amplitude": 1.0, "cycles": 1e4}], "strength": 1.0, "k": 5, "life": 1e6},
    "reliability": {"type": "reliability", "of": "compliance", "limit": 1.0, "probability": 0.01, "loads": {},
                    "modulus": {"normal": [1.0, 0.1]}},
    "stress_augmented_lagrangian": {"type": "stress_augmented_lagrangian", "objective": "volume",
                                    "sigma_lim": 1.0},
    "end_compliance": "end_compliance",
    "end_strain_energy": "end_strain_energy",
    "scenario_compliance": "scenario_compliance",
    "compliance_case": "compliance_case",
    "fail_safe_compliance": {"type": "fail_safe_compliance", "size": 1},
    "harmonic_compliance": {"type": "harmonic_compliance", "frequency": 0.1},
    "harmonic_displacement": {"type": "harmonic_displacement", "frequency": 0.1, "direction": "y",
                              "where": {"type": "point", "at": ["max", "min"]}},
    "band_peak": {"type": "band_peak", "band": [0.05, 0.1]}, "band_rms": {"type": "band_rms", "band": [0.05, 0.1]},
    "band_stress": {"type": "band_stress", "band": [0.05, 0.1]},
    "transient_thermal_compliance": "transient_thermal_compliance",
    "dynamic_compliance": "dynamic_compliance",
    "thermal_compliance": "thermal_compliance",
    "mean_temperature": "mean_temperature",
    "peak_temperature": {"type": "peak_temperature", "T_max": 10.0},
    "flow_dissipation": "flow_dissipation",
    "pressure_drop": {"type": "pressure_drop", "inlet": {"type": "plane", "axis": "x", "at": "min"},
                      "outlet": {"type": "plane", "axis": "x", "at": "max"}},
}
HEAT_RESPONSES = ("thermal_compliance", "mean_temperature", "peak_temperature")
FLOW_RESPONSES = ("flow_dissipation", "pressure_drop")
EIGEN = {"frequency": {"type": "maximize", "response": {"type": "frequency"}},
         "tracked_frequency": {"type": "maximize", "response": {"type": "tracked_frequency"}},
         "eigenvalue": {"type": "maximize", "response": {"type": "eigenvalue"}},
         "min_eigenvalue_ks": {"type": "maximize", "response": {"type": "min_eigenvalue_ks"}},
         "min_frequency": None, "excluded_band": None}           # constraints only (see below)


def cell_probe(response: str, physics: str) -> dict[str, Any]:
    base, ph = physics_for(physics)
    if response == "buckling":
        no_state = physics == "modal" or physics in TRANSIENT or physics in OTHER_STATE
        obj = "end_compliance" if physics == "nonlinear_elasticity" else "volume" if no_state else "compliance"
        cons = [BUCK] if no_state else [VOL, BUCK]
        return mod(base, physics=ph, objective=obj, constraints=cons)
    if response == "min_frequency":
        return mod(base, physics=ph, constraints=[VOL, {"response": {"type": "min_frequency", "f_min": 1.0}}])
    if response == "excluded_band":
        return mod(base, physics=ph, constraints=[VOL, {"response": {"type": response, "band": [0.05, 0.1]}}])
    if response in EIGEN:
        return mod(base, physics=ph, objective=EIGEN[response])
    spec = STATE[response]
    c = mod(base, physics=ph, objective=spec)
    if response == "robust_compliance":
        c["chain"] = [{"type": "density_filter", "rmin": 1.5}, {"type": "heaviside_projection", "beta": 1.0}]
    if response in ("displacement", "harmonic_displacement") and base is B3:
        c["objective"]["where"]["at"] = ["max", "min", "min"]
    return c


def cell_pattern(response: str, physics: str) -> str:
    if response in EIGEN:
        return r"needs physics modal"
    if response in ("end_compliance", "end_strain_energy"):
        return r"needs physics nonlinear_elasticity"
    if response in ("fail_safe_compliance", "harmonic_compliance", "harmonic_displacement", "band_peak", "band_rms",
                    "band_stress"):
        return r"needs physics elasticity"
    if response == "transient_thermal_compliance":
        return r"needs physics transient_heat"
    if response == "dynamic_compliance":
        return r"needs physics dynamics_newmark"
    if response in HEAT_RESPONSES:
        return r"needs physics heat_conduction, conjugate_heat or thermomechanical"
    if response in FLOW_RESPONSES:
        return r"needs physics flow or conjugate_heat"
    if physics in TRANSIENT or physics in OTHER_STATE:
        return rf"unsupported combination \(catalog\): response {response} with physics {physics}: needs the static " \
               r"state u"
    if physics == "modal":
        return rf"unsupported combination \(catalog\): response {response} with physics modal: needs the static state u"
    return rf"unsupported combination \(catalog\): response {response} with physics {physics}"


UNSUPPORTED_CELLS = [(r, p) for r, row in RESPONSE_MATRIX.items() for p, c in row.items()
                     if c.status == UNSUPPORTED and c.enforced in ("component", "catalog")]


@pytest.mark.parametrize(("response", "physics"), UNSUPPORTED_CELLS, ids=[f"{r}-x-{p}" for r, p in UNSUPPORTED_CELLS])
def test_unsupported_cell_fails_closed_at_build(response: str, physics: str) -> None:
    with pytest.raises(ConfigError, match=cell_pattern(response, physics)):
        build_setup(cell_probe(response, physics))


def _gmg_field() -> Any:
    from toporlogy.core.domain import Domain
    from toporlogy.fem.elastic_gmg import ElasticityGMG
    from toporlogy.fem.elements import D_iso
    d = Domain((4, 4, 4))
    return ElasticityGMG(d, np.arange(12), elasticity=np.repeat(D_iso(0.3)[None], d.n_active, axis=0))


def _cfg(c: dict[str, Any]) -> Callable[[], Any]:
    return lambda: build_setup(c)


def _example(name: str) -> dict[str, Any]:
    path = Path(__file__).resolve().parents[2] / "examples" / "research" / f"{name}.yaml"
    out: dict[str, Any] = yaml.safe_load(path.read_text(encoding="utf-8"))
    return out


def _history(law: Any) -> Any:
    m = rectangle(2, 1)
    return SolvedHistory(HistoryProblem(m, law), [HistoryStep(TimeStep(0.0, 1.0), np.zeros(2 * m.n_nodes), ([0], [0.0]))])


def _shell_responses() -> None:
    """All three refuse a shell with its name; the last refusal is the one that is checked."""
    d = ShellDomain(cylinder_surface(1.0, 1.0, 4, 3, angle=np.pi / 2))
    physics: Any = ShellPhysics(FlatShell(d.mesh, 0.05, 0.3, np.arange(6)))
    with pytest.raises(TypeError, match=r"MeshFailureIndex needs a MeshDomain, got ShellDomain"):
        MeshFailureIndex(d, Criterion("von_mises", Strength(tension=1.0)), np.eye(3))                # type: ignore[arg-type]
    with pytest.raises(TypeError, match=r"MeshBuckling needs a MeshElasticity .* got ShellPhysics"):
        MeshBuckling(physics)
    MeshModal(physics)


def _laminate_elsewhere() -> None:
    d = ShellDomain(cylinder_surface(1.0, 1.0, 4, 3, angle=np.pi / 2))
    physics: Any = ShellPhysics(FlatShell(d.mesh, 0.05, 0.3, np.arange(6)))
    x = torch.ones(d.mesh.ne, dtype=torch.float64)
    LaminateMass()(EvalContext(d, x, x, None, physics=physics))                                                # type: ignore[arg-type]


def _yaml_responses(name: str, *changes: dict[str, Any]) -> None:
    """Each change is refused by the path of the example; the last refusal goes out."""
    cfg = _example(name)
    for change in changes[:-1]:
        with pytest.raises(ConfigError, match=r"not supported by the (mesh|shell) path|not supported here"):
            build_setup({**cfg, **change})
    build_setup({**cfg, **changes[-1]})


OBLIQUE = {"type": "roller", "where": {"type": "plane", "axis": "x", "at": "max"}, "normal": [1, 1]}
OBLIQUE3 = {"type": "roller", "where": {"type": "plane", "axis": "x", "at": "max"}, "normal": [1, 1, 0]}
FIBRE = {"name": "f", "orthotropic": {"E1": 1.0, "E2": 0.1, "E3": 0.1, "G12": 0.05, "G13": 0.05, "G23": 0.04,
                                      "nu12": 0.3, "nu13": 0.3, "nu23": 0.3}}
TENSOR = mod(B2, interpolation={"type": "tensor_phases", "phases": [FIBRE]}, physics="tensor_elasticity")
ANGLE_CHAIN = [{"type": "embed", "angle": {"rmin": 1.5}}, {"type": "density_filter", "rmin": 1.5}]
RULE_PROBES: dict[str, tuple[Callable[[], Any], type[BaseException], str]] = {
    "gmg_2d": (_cfg(mod(B2, physics="elasticity_gmg")), ConfigError, r"3-D only"),
    "gmg_material_field": (_gmg_field, ValueError, r"per-element elasticity .* is not supported"),
    "gmg_per_case_supports": (_cfg(mod(B3, physics="elasticity_gmg", load_cases=two_case_supports(B3))), ConfigError,
                              r"elasticity_gmg needs one support set"),
    "gmg_oblique_supports": (_cfg(mod(B3, physics="elasticity_gmg", supports=B3["supports"] + [OBLIQUE3])),
                             ConfigError, r"elasticity_gmg supports zero displacements along x / y / z only"),
    "modal_per_case_supports": (_cfg(mod(B2, physics="modal", objective=EIGEN["frequency"],
                                         load_cases=two_case_supports(B2))), ConfigError,
                                r"modal physics needs one support set"),
    "nonlinear_per_case_supports": (_cfg(mod(B2, physics="nonlinear_elasticity", objective="end_compliance",
                                             load_cases=two_case_supports(B2))), ConfigError,
                                    r"nonlinear_elasticity needs one support set"),
    "buckling_oblique_supports": (_cfg(mod(B2, supports=B2["supports"] + [OBLIQUE], constraints=[VOL, BUCK])),
                                  ConfigError, r"buckling with oblique supports or springs"),
    "buckling_per_case_supports": (_cfg(mod(B2, load_cases=two_case_supports(B2), constraints=[VOL, BUCK])),
                                   ConfigError, r"buckling with per-case supports"),
    "plane_strain_3d": (_cfg(mod(B3, material={"plane": "strain"})), ConfigError, r"applies to 2-D domains only"),
    "hashin_shtrikman_orthotropic": (_cfg(mod(B2, interpolation="hashin_shtrikman", material={"orthotropic": ORTHO})),
                                     ConfigError, r"isotropic material only"),
    "phases_responses": (_cfg(mod(B2, material={"phases": PHASES}, interpolation="multiphase_simp")), ConfigError,
                         r"only Compliance, PhaseVolume, Mass, Cost"),
    "phases_oc": (_cfg(mod(B2, material={"phases": PHASES}, interpolation="multiphase_simp", optimizer="oc",
                           constraints=[{"response": "phase_volume", "upper": 0.5}])), ConfigError,
                  r"OC does not handle several phases"),
    "phases_links": (_cfg(mod(B2, material={"phases": PHASES}, interpolation="multiphase_simp",
                              chain=[{"type": "helmholtz_filter", "rmin": 1.5}],
                              constraints=[{"response": "phase_volume", "upper": 0.5}])), ConfigError,
                     r"chain may hold only"),
    "nonlinear_incompatible_modes": (_cfg(mod(B2, physics={"type": "nonlinear_elasticity", "element": "Q4IM"},
                                              objective="end_compliance")), ConfigError, r"Q4IM"),
    "finalize_2d": (_cfg(mod(B2, post=["finalize"])), ConfigError, r"finalize needs a 3-D domain"),
    # material design (docs/olcumler/malzeme_tasarimi.md)
    "tensor_responses": (_cfg(mod(TENSOR, objective=STATE["displacement"])), ConfigError,
                         r"with physics tensor_elasticity: only Compliance"),
    "tensor_interpolation": (_cfg(mod(TENSOR, interpolation="simp")), ConfigError,
                             r"physics tensor_elasticity with interpolation simp"),
    "tensor_phases_physics": (_cfg(mod(TENSOR, physics="elasticity")), ConfigError,
                              r"tensor_phases needs physics tensor_elasticity"),
    "tensor_incompatible_modes": (_cfg(mod(TENSOR, physics={"type": "tensor_elasticity", "element": "Q4IM"})),
                                  ConfigError, r"linear in D"),
    "tensor_per_case_supports": (_cfg(mod(TENSOR, load_cases=two_case_supports(B2))), ConfigError,
                                 r"tensor_elasticity needs one support set"),
    "tensor_oblique_supports": (_cfg(mod(TENSOR, supports=B2["supports"] + [OBLIQUE])), ConfigError,
                                r"tensor_elasticity supports zero displacements along x / y / z only"),
    "tensor_post": (_cfg(mod(TENSOR, post=["discrete_check"])), ConfigError, r"post step\(s\) \['discrete_check'\]"),
    "angle_3d_symmetry": (_cfg(mod(TENSOR, domain=B3["domain"], load_cases=B3["load_cases"], chain=ANGLE_CHAIN)),
                          ConfigError, r"needs a phase transversely isotropic about its axis 1"),
    "angle_phases_no_density": (_cfg(mod(TENSOR, chain=[{"type": "embed", "density": False, "angle": {"rmin": 1.5}}],
                                         interpolation=dict(TENSOR["interpolation"],
                                                            phases=[FIBRE, dict(FIBRE, name="g")]))),
                                ConfigError, r"density false and 2 phases is not supported"),
    "angle_interpolation": (_cfg(mod(B2, chain=ANGLE_CHAIN)), ConfigError, r"angle block needs interpolation "
                                                                          r"tensor_phases"),
    "angle_isotropic": (_cfg(mod(TENSOR, chain=ANGLE_CHAIN, interpolation=dict(
        TENSOR["interpolation"], phases=[{"name": "iso", "isotropic": {"E": 1.0, "nu": 0.3}}]))), ConfigError,
        r"does not depend on the in-plane angle"),
    "angle_oc": (_cfg(mod(TENSOR, chain=ANGLE_CHAIN, optimizer="oc")), ConfigError, r"angle block with optimizer oc"),
    # general meshes and load histories (docs/foundations/prereg/SC2 … SC4)
    "mesh_history_no_derivative": (lambda: _history(GTN(160e9, 80e9, 4e8, 1.5, 1.0, 2.25, 0.02)), DerivativeUnavailable,
                                   r"offers no exact derivative"),
    "mesh_history_finite_strain": (lambda: _history(FiniteJ2Hencky(160e9, 80e9, 4e8)), DerivativeUnavailable,
                                   r"written for small-strain laws"),
    "mesh_history_plane_stress": (lambda: HistoryProblem(rectangle(2, 1), PhysicalJ2(160e9, 80e9, 4e8), plane="stress"),
                                  ValueError, r"plane strain only"),
    "mesh_grid_stress": (lambda: VonMises(MeshDomain(rectangle(2, 1)), 1.0), ValueError, r"MeshFailureIndex"),
    "shell_responses": (_shell_responses, TypeError, r"MeshModal needs a MeshElasticity .* got ShellPhysics"),
    "mesh_yaml_responses": (lambda: _yaml_responses(
        "mesh_cantilever2d", {"objective": "harmonic_compliance"}, {"physics": "thermoelastic"}, {"optimizer": "oc"},
        {"constraints": [{"response": "displacement"}]}), ConfigError,
        r"response 'displacement' .* not supported by the mesh path"),
    "shell_yaml_responses": (lambda: _yaml_responses(
        "shell_cylinder", {"objective": {"type": "stress", "sigma_lim": 1.0}}, {"physics": "modal"}, {"optimizer": "gcmma"},
        {"constraints": [{"response": {"type": "buckling", "load_factor": 1.0}}]}), ConfigError,
        r"response 'buckling' .* not supported by the shell path"),
    "laminate_yaml_responses": (lambda: _yaml_responses(
        "laminate_panel", {"objective": "compliance"}, {"post": ["finalize"]}, {"constraints": [{"type": "volume", "upper": 0.5}]}),
        ConfigError, r"response 'volume' is not supported here .domain type laminate"),
    "laminate_responses_elsewhere": (_laminate_elsewhere, ValueError, r"LaminateMass needs the physics LaminatePhysics, got ShellPhysics"),
}
ENFORCED_RULES = [r.id for r in RULES if r.status == UNSUPPORTED and r.enforced in ("component", "catalog")]


@pytest.mark.parametrize("rule", ENFORCED_RULES)
def test_unsupported_rule_fails_closed(rule: str) -> None:
    action, exc, pattern = RULE_PROBES[rule]
    with pytest.raises(exc, match=pattern):
        action()


def test_every_enforced_rule_has_a_probe() -> None:
    assert sorted(RULE_PROBES) == sorted(ENFORCED_RULES)


@pytest.mark.parametrize("cfg", [
    pytest.param(mod(B2, constraints=[VOL, BUCK]), id="elasticity-buckling"),
    pytest.param(mod(B2, physics="modal", objective=EIGEN["frequency"]), id="modal-frequency"),
    pytest.param(mod(B2, physics="nonlinear_elasticity", objective="end_compliance"), id="nonlinear-end_compliance"),
    pytest.param(mod(B3, physics="elasticity_gmg"), id="gmg-compliance"),
    pytest.param(mod(HEAT_BASE, physics=physics_for("transient_heat")[1], objective="transient_thermal_compliance"),
                 id="transient_heat-transient_thermal_compliance"),
    pytest.param(mod(B2, physics=physics_for("dynamics_newmark")[1], objective="dynamic_compliance"),
                 id="dynamics_newmark-dynamic_compliance"),
])
def test_supported_combinations_still_build(cfg: dict[str, Any]) -> None:
    build_setup(cfg)


def test_check_build_reads_nested_responses() -> None:
    """A buckling response nested in a composite is found as well (maximize / weighted_sum specs)."""
    resolved = {"physics": {"type": "elasticity_gmg"},
                "objective": {"type": "weighted_sum", "responses": [{"type": "compliance"}, {"type": "buckling"}]},
                "constraints": []}
    with pytest.raises(ConfigError, match="buckling with physics elasticity_gmg"):
        check_build(resolved, object(), [])
