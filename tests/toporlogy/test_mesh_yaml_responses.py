"""Stress, buckling and frequency on a general mesh from YAML: the study of the configuration is the study written in
Python (docs/foundations/prereg/SC7_mesh_yaml.md, MY1-MY5)."""
from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml

from toporlogy.configuration.build import build_setup, read_config
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.material import Orthotropic, Strength, out_of_plane_rows
from toporlogy.design.chain import Chain, Embed, Passive
from toporlogy.design.interp import SIMP
from toporlogy.execution.cli import main
from toporlogy.fem.elements import D_iso, D_plane_strain, D_plane_stress
from toporlogy.fem.mesh import box, perturb, rectangle
from toporlogy.optimization.buckling import BucklingKS
from toporlogy.optimization.dynamics import FrequencyMargin, LinearMass, MinEigenvalueKS, Negated
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.mesh_responses import MeshFailureIndex, MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity, MeshFilterLink, MeshVolume
from toporlogy.optimization.responses import Compliance
from toporlogy.optimization.strength import make_criterion
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.optimizers.mma import MMA

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "research"
VOLUME = {"response": "volume", "upper": 0.5}
STRESS = {"type": "stress", "sigma_lim": 40.0}
BUCKLING = {"type": "buckling", "load_factor": 0.02, "n_modes": 3}
FREQUENCY = {"type": "min_frequency", "f_min": 0.01, "n_modes": 2}


def plane(element: str = "Q4", across: float = 0.05, **changes: Any) -> dict[str, Any]:
    """A cantilever of distorted cells with two loads: along the beam and ``across`` it."""
    return {"name": "t", "domain": {"type": "mesh", "generator": "rectangle", "n": [18, 6], "size": [3.0, 1.0],
                                    "element": element, "perturb": 0.02, "seed": 4},
            "supports": [{"set": "left", "fix": "all"}],
            "load_cases": [{"name": "along", "loads": [{"set": "right", "force": [-1.0, 0.0], "distribute": "traction"}]},
                           {"name": "across", "loads": [{"point": [3.0, 0.0], "force": [0.0, -across]}]}],
            "chain": [{"type": "density_filter", "rmin": 0.3}], "objective": "compliance", "constraints": [VOLUME],
            **copy.deepcopy(changes)}


def solid(**changes: Any) -> dict[str, Any]:
    return {"name": "t", "domain": {"type": "mesh", "generator": "box", "n": [6, 3, 3], "size": [2.0, 1.0, 1.0]},
            "supports": [{"set": "left", "fix": "all"}],
            "load_cases": [{"loads": [{"set": "right", "force": [0, 0, -1]}]}],
            "chain": [{"type": "density_filter", "rmin": 0.5}], "objective": "compliance", "constraints": [VOLUME],
            **copy.deepcopy(changes)}


CASES: dict[str, dict[str, Any]] = {
    "stress, Q4": plane(objective="volume", constraints=[{"response": STRESS}]),
    "stress, T3, plane strain": plane("T3", material={"plane": "strain"}, constraints=[VOLUME, {"response": STRESS}]),
    "stress, H8": solid(objective="volume", constraints=[{"response": STRESS, "upper": 0.8}]),
    "stress, Tresca, without the loaded end": plane(objective={
        **STRESS, "criterion": "tresca", "aggregate": "ks", "parameter": 20.0, "adaptive": None, "cases": [1],
        "exclude": [{"type": "ball", "center": [3.0, 0.0], "radius": 0.4}, {"type": "box", "lo": [0, 0], "hi": [0.2, 1.0]}]}),
    "buckling": plane(constraints=[VOLUME, {"response": BUCKLING}]),
    # run 1 held a load of 0.05, which buckles the beam by itself
    "buckling with a held load": plane(across=0.002, objective={"type": "buckling", "n_modes": 3, "case": 0,
                                                                "preload_case": 1}),
    "frequency": plane(physics={"type": "modal", "n_modes": 4}, material={"rho": 2.5},
                       constraints=[VOLUME, {"response": FREQUENCY}, {"response": BUCKLING, "name": "column"}]),
    "volume and compliance": plane(objective="volume", constraints=[{"response": "compliance", "upper": 300.0, "scale": 0.01}]),
    "largest lowest eigenvalue": solid(physics={"type": "modal", "rhomin_ratio": 1e-3},
                                       objective={"type": "maximize", "response": "min_eigenvalue_ks"}),
}


def python_study(name: str) -> Study:
    """The same nine studies without a configuration."""
    d3 = name in ("stress, H8", "largest lowest eigenvalue")
    if d3:
        m = box(6, 3, 3, 2.0, 1.0, 1.0, "H8")
    else:
        m = perturb(rectangle(18, 6, 3.0, 1.0, "T3" if "T3" in name else "Q4"), 0.02, seed=4)
    d = MeshDomain(m)
    strain = "plane strain" in name
    D = D_iso(0.3) if d3 else D_plane_strain(0.3) if strain else D_plane_stress(0.3)
    elastic = MeshElasticity(d, D, m.dofs(m.node_sets["left"]))
    F = np.zeros((d.ndof, 1 if d3 else 2))
    if d3:
        F[3 * m.node_sets["right"] + 2, 0] = -1.0 / len(m.node_sets["right"])
    else:
        end = m.facet_sets["right"]
        area = float(elastic.problem.facet_geometry(end)[0].dS.sum())                  # 1, up to its last bit (run 1)
        F[:, 0] = elastic.problem.traction(end, np.array([-1.0, 0.0]) / area)
        F[2 * int(np.argmin(np.linalg.norm(m.points - [3.0, 0.0], axis=1))) + 1, 1] = \
            -0.002 if "held" in name else -0.05
    chain = Chain([Embed(d), MeshFilterLink(d, 0.5 if d3 else 0.3), Passive(d)])                     # type: ignore[arg-type]
    physics: Any = elastic
    volume = Constraint(MeshVolume(d), 0.5)

    def stress(kind: str = "von_mises", exclude: Any = None, cases: Any = None) -> MeshFailureIndex:
        row = out_of_plane_rows(Orthotropic.isotropic(1.0, 0.3)) if strain else None
        return MeshFailureIndex(d, make_criterion(kind, Strength(40.0)), D, row, E0=1.0, exclude=exclude, cases=cases)
    peak = Aggregated(stress(), "pnorm", 8.0, 0.5, name="stress")
    b = BucklingKS(3, E0=1.0)
    objective: Any = Compliance()
    limits = [volume]
    if name == "stress, Q4":
        objective, limits = MeshVolume(d), [Constraint(peak, 1.0, 1.0)]
    elif strain:
        limits = [volume, Constraint(peak, 1.0, 1.0)]
    elif name == "stress, H8":
        objective, limits = MeshVolume(d), [Constraint(peak, 0.8, 1.0)]
    elif "Tresca" in name:
        c = d.centroids
        near = (np.linalg.norm(c - [3.0, 0.0], axis=1) <= 0.4) | (c[:, 0] <= 0.2)
        objective = Aggregated(stress("tresca", near, [1]), "ks", 20.0, None, name="stress")
    elif name == "buckling":
        limits = [volume, Constraint(b, 1.0 / 0.02, 0.02)]
    elif "held" in name:
        objective = BucklingKS(3, case=0, E0=1.0, preload_case=1)
    elif name == "frequency":
        physics = MeshModal(elastic, LinearMass(d, 2.5), n_modes=4)                                  # type: ignore[arg-type]
        b.name = "column"
        limits = [volume, Constraint(FrequencyMargin(0.01, 2), 0.0, 1.0), Constraint(b, 1.0 / 0.02, 0.02)]
    elif name == "volume and compliance":
        objective, limits = MeshVolume(d), [Constraint(Compliance(), 300.0, 0.01)]
    else:
        physics = MeshModal(elastic, LinearMass(d, 1.0, 1e-3))                                       # type: ignore[arg-type]
        objective = Negated(MinEigenvalueKS())
    return Study(d, physics, F, chain, SIMP(d), objective, limits, MMA())                            # type: ignore[arg-type]


def same(a: Study, b: Study) -> None:
    x = np.random.default_rng(8).uniform(0.3, 0.9, a.domain.n_design)
    p, q = a.evaluate(x), b.evaluate(x)
    assert np.isfinite(p.f0) and np.abs(p.df0).max() > 0 and np.abs(p.dg).max(axis=1).min() > 0
    assert p.f0 == q.f0 and np.array_equal(p.g, q.g)
    assert np.array_equal(p.df0, q.df0) and np.array_equal(p.dg, q.dg)
    assert [c.response.name for c in a.constraints] == [c.response.name for c in b.constraints]


# ---------------------------------------------------------------------------------------------- MY1, MY3
@pytest.mark.parametrize("name", list(CASES))
def test_my1_the_configuration_is_the_python_study(name: str) -> None:
    setup = build_setup(CASES[name])
    same(setup.study, python_study(name))
    same(build_setup(yaml.safe_load(yaml.safe_dump(setup.config))).study, python_study(name))        # MY3


# ---------------------------------------------------------------------------------------------- MY2
def test_my2_the_example_from_the_command_line(tmp_path: Path) -> None:
    code = main(["run", str(EXAMPLES / "mesh_column2d.yaml"), "--out", str(tmp_path / "run")])
    s = json.loads((tmp_path / "run" / "summary.json").read_text(encoding="utf-8"))
    print(f"MY2: exit code {code}, volume {s['objective']:.3f}, constraints {s['constraints']}, status {s.get('status')}")
    assert code == 0 and s["objective"] <= 0.45


# ---------------------------------------------------------------------------------------------- MY4
def one(response: Any, **changes: Any) -> dict[str, Any]:
    return plane(constraints=[{"response": response}], **changes)


OWN = [{"loads": [{"set": "right", "force": [-1.0, 0.0]}]},
       {"loads": [{"set": "right", "force": [0.0, -1.0]}], "supports": [{"set": "bottom", "fix": "all"}]}]
REFUSED: dict[str, tuple[dict[str, Any], str, str]] = {
    "regions": (one({**STRESS, "regions": 3}), "constraints.0.response.regions", "regions"),
    "realisations": (one({**STRESS, "realisations": ["eroded"]}), "constraints.0.response.realisations", "realisations"),
    "criterion": (one({**STRESS, "criterion": "drucker_prager"}), "constraints.0.response.criterion", "drucker_prager"),
    "no limit": (one("stress"), "constraints.0.response.sigma_lim", "required"),
    "bore": (one({**STRESS, "exclude": [{"type": "bore"}]}), "constraints.0.response.exclude.0", "bore"),
    "nothing left": (one({**STRESS, "exclude": [{"type": "box", "lo": [-1, -1], "hi": [4, 2]}]}), "constraints.0.response",
                     "everything excluded"),
    "3-D shape": (one({**STRESS, "exclude": [{"type": "ball", "center": [3.0, 0.0, 0.0], "radius": 0.4}]}),
                  "constraints.0.response", "shape is 3-D"),
    "modal element": (plane(physics={"type": "modal", "element": "Q4IM"}), "physics.element", "element"),
    "modal mass": (plane(physics={"type": "modal", "mass": "two_range"}), "physics.mass", "mass"),
    "modal added mass": (plane(physics={"type": "modal", "added_mass": 1.0}), "physics.added_mass", "added_mass"),
    "modal supports": (plane(physics="modal", load_cases=OWN), "physics", "one support set"),
    "buckling supports": (one(BUCKLING, load_cases=OWN), "supports", "one support set"),
    "frequency without modal": (one(FREQUENCY), "constraints.0.response", "needs physics modal"),
    "rho without modal": (plane(material={"rho": 2.0}), "material.rho", "without physics modal"),
    "negative rho": (plane(physics="modal", material={"rho": -2.0}), "material.rho", "> 0"),
    "objective": (plane(objective="fail_safe_compliance"), "objective", "fail_safe_compliance"),
    "constraint": (one("grey_level"), "constraints.0.response", "grey_level"),
    "maximize": (plane(objective={"type": "maximize", "response": "compliance"}), "objective.response", "maximize"),
    "no bound": (one("compliance", objective="volume"), "constraints.0.upper", "no default bound"),
}


@pytest.mark.parametrize("name", list(REFUSED))
def test_my4_refusals_name_the_key(name: str) -> None:
    cfg, path, what = REFUSED[name]
    with pytest.raises(ConfigError) as err:
        build_setup(cfg)
    hits = [m for p, m in err.value.errors if p == path]
    assert hits and any(what in m for m in hits) and all("mesh" in m for m in hits), err.value.errors


@pytest.mark.parametrize(("key", "value", "path"), [
    ("objective", "volume", "objective"), ("objective", STRESS, "objective"), ("physics", "modal", "physics"),
    ("optimizer", "gcmma", "optimizer"), ("constraints", [{"response": STRESS}], "constraints.0.response"),
    ("constraints", [{"response": BUCKLING}], "constraints.0.response"),
    ("constraints", [{"response": "compliance", "upper": 1.0}], "constraints.0.response")])
def test_my4_a_shell_takes_none_of_them(key: str, value: Any, path: str) -> None:
    with pytest.raises(ConfigError) as err:
        build_setup({**read_config(EXAMPLES / "shell_cylinder.yaml"), key: value})
    hits = [m for p, m in err.value.errors if p == path]
    assert hits and all("not supported by the shell path" in m for m in hits), err.value.errors


# ---------------------------------------------------------------------------------------------- MY5
def test_my5_gcmma_with_a_stress_limit() -> None:
    cfg = plane("T3", objective="volume", optimizer="gcmma", load_cases=[
        {"loads": [{"set": "right", "force": [0.0, -1.0], "distribute": "traction"}]}], constraints=[
            {"response": {**STRESS, "sigma_lim": 60.0}}])
    study = build_setup(cfg).study
    assert isinstance(study.optimizer, GCMMA)
    r = study.run(max_iter=90)                                                # run 1: 30, where it was 0.4 % over the limit
    print(f"MY5: volume {r.history['f0'][0]:.3f} to {r.objective:.3f}, stress {list(r.constraint_values.values())[0]:.4f}, "
          f"{r.iterations} iterations")
    assert r.feasible and r.objective < r.history["f0"][0]


@pytest.mark.parametrize("asked", [{"objective": "robust_compliance"}, {"constraints": [{"response": "dilated_volume", "upper": 0.5}]}])
def test_a_robust_design_needs_a_projection_on_a_mesh_too(asked: dict[str, Any]) -> None:
    """On the grid a file without one is refused when it is built; on a mesh only the first evaluation said so (found when the matrix
    of unsupported combinations was tested again at gate G6)."""
    raw = plane(**asked)
    with pytest.raises(ConfigError, match=r"robust realisations need a heaviside_projection link"):
        build_setup(raw)
    raw["chain"].append({"type": "heaviside_projection", "beta": 1.0})
    assert build_setup(raw).study.constraints
