"""Laminated shells from a configuration file (docs/foundations/prereg/SD8_laminate_yaml.md)."""
from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import torch
import yaml
from test_laminate_study import CFRP, _differences, _study, held

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.resolve import apply_overrides, read_config, resolve
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.material import OrthotropicStrength
from toporlogy.core.sandwich import CoreData
from toporlogy.core.vtu import read_vtu
from toporlogy.execution.cli import main
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import flat_rectangle, parametric_surface
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import LaminateModel, LaminatePhysics, DesignLayer, LayUp, PlyMaterial, laminate_study
from toporlogy.optimization.laminate_responses import (BucklingRatio, DelaminationIndex, DisplacementRatio, FrequencyRatio,
                                                       LaminateMass, ply_constraints)
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.sandwich_responses import sandwich_constraints
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "research" / "laminate_panel.yaml"


def small(**changes: Any) -> dict[str, Any]:
    """The example on 6 × 4 facets with other top-level keys, without the step ``plies`` (SD10), which came later and
    has demands of its own on the lay-up (test_whole_plies.py)."""
    cfg = read_config(EXAMPLE)
    cfg["domain"]["n"] = [6, 4]
    cfg["post"] = [p for p in cfg["post"] if p in ("design", "vtu")]
    return {**cfg, **changes}


def test_yl1_the_configuration_is_the_python_study() -> None:
    """The same study written in Python; every value and derivative at two designs."""
    a = build_setup(small(), []).study
    ply = PlyMaterial(ElasticTensor.orthotropic(171420, 9080, 9080, 5290, 5290, 3130, 0.32, 0.32, 0.45), 1.57e-9, (-5e-7, 2.6e-5),
                      OrthotropicStrength(2326.2, 1200.1, 62.3, 199.8, 92.3, S23=80), "ply")
    core = PlyMaterial(ElasticTensor.orthotropic(1, 1, 1000, 1, 310, 150, 0, 0, 0), 5e-11, (2.3e-5, 2.3e-5), None, "honeycomb",
                       CoreData(1.5, 0.85, 4.8))
    mesh = flat_rectangle(800, 500, 6, 4)
    s = mesh.node_sets
    v = [DesignVariable("t45", 0.05, 0.8), DesignVariable("t0", 0.05, 0.8), DesignVariable("t90", 0.05, 0.8), DesignVariable("core", 6, 40)]
    lay = LayUp((DesignLayer(ply, 45, "t45"), DesignLayer(ply, -45, "t45"), DesignLayer(ply, 0, "t0"), DesignLayer(ply, 90, "t90")), True, DesignLayer(core, 0, "core"))
    m = LaminateModel(mesh, lay, v, sorted({*held(mesh, {"left": (2,), "right": (2,), "top": (2,), "bottom": (1, 2)}), 0}))
    near = (np.abs(mesh.nodes[:, :2] - (400, 250)) <= 80 + 1e-9).all(axis=1)
    m.shell.add_point_mass(np.flatnonzero(near), 0.012)
    line = m.shell.line_load
    F = np.stack([line(s["top"], (0, -120000, 0)), line(s["top"], (48000, 0, 0)) + line(s["bottom"], (-48000, 0, 0)) +
                  line(s["right"], (0, 30000, 0)) + line(s["left"], (0, -30000, 0)), np.zeros(m.shell.ndof)], 1)
    c = [Constraint(FrequencyRatio(60.0, 6), 1.0), Constraint(BucklingRatio(1.5, 4, cases=[0, 1]), 1.0),
         *ply_constraints(m, "hashin", 1 / 1.5), *sandwich_constraints(m, {"wrinkling": 0.5, "dimpling": 0.5}, 1 / 1.5),
         Constraint(Aggregated(DelaminationIndex(0.2774), "pmean", 20.0, adaptive=0.5, name="delamination_index"), 1 / 1.5)]
    b = laminate_study(m, F, LaminateMass(), c, GCMMA(), [0, 0, -70], [0, 0, 0.5], [[0, 0, -196133], [0, 0, 196133], [0, 0, 0]])
    worst = 0.0
    assert [x.key for x in a.constraints] == [x.key for x in b.constraints] and len(a.constraints) == 23
    for x in (np.array([0.3, 0.2, 0.5, 0.6]), np.array([0.1, 0.4, 0.15, 0.35])):
        p, q = a.evaluate(x), b.evaluate(x)
        for one, two in ((np.r_[p.f0, p.g], np.r_[q.f0, q.g]), (np.vstack([p.df0, p.dg]), np.vstack([q.df0, q.dg]))):
            worst = max(worst, float(np.abs(one - two).max() / np.abs(two).max()))
    print("YL1", worst)
    assert worst <= 1e-12


def test_yl2_resolving_again_changes_nothing() -> None:
    r = resolve(small())
    again = resolve(yaml.safe_load(yaml.safe_dump(json.loads(json.dumps(r)))))
    assert again == r and r["variables"]["core"] == [6.0, 40.0, 26.0] and r["run"]["tol"] == 1e-5
    middle = resolve(small(variables={"t45": [0.1, 0.3], "t0": [0.1, 0.3], "t90": [0.1, 0.3], "core": [10, 20]}))
    assert middle["variables"]["core"] == [10.0, 20.0, 15.0]


def test_yl3_the_example_from_the_command_line(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """validate, run, show, compare and report; the design file gives the design back."""
    cfg, a, b = tmp_path / "panel.yaml", tmp_path / "a", tmp_path / "b"
    cfg.write_text(yaml.safe_dump(small(run={"max_iter": 30, "tol": 1e-4})), encoding="utf-8")
    assert main(["validate", str(cfg)]) == 0
    text = capsys.readouterr().out
    assert "ply 45" in text and "variables" in text and "gravity (0, 0, -196133)" in text
    assert main(["run", str(cfg), "--out", str(a), "--quiet"]) == 0
    out = capsys.readouterr().out
    assert "+19 more" in out and "t45" in out
    d, sm = json.loads((a / "design.json").read_text(encoding="utf-8")), json.loads((a / "summary.json").read_text(encoding="utf-8"))
    assert sm["grey_fraction"] is None and sm["objective"] == pytest.approx(d["mass"], rel=1e-9) and len(d["requirements"]) == 23
    st = build_setup(read_config(cfg), []).study
    x = np.load(a / "result.npz")["x"]
    assert np.allclose(st.interp(torch.from_numpy(x)).tolist(), list(d["variables"].values()), rtol=1e-12)
    assert sum(t for _, _, t in d["zones"][0]["layers"]) == pytest.approx(d["zones"][0]["thickness"], rel=1e-12)
    v = read_vtu(a / "result.vtu")
    assert {"displacement_0", "rotation_2"} <= set(v.point_data) and {"ply_index", "thickness", "zone"} == set(v.cell_data)
    assert v.cell_data["ply_index"].max() <= 1 / 1.5 * 1.001
    assert main(["run", str(cfg), "--out", str(b), "--quiet", "--set", "constraints.0.f_min=70"]) == 0
    assert main(["show", str(a)]) == 0 and main(["compare", str(a), str(b)]) == 0 and main(["report", str(a)]) == 0
    more = json.loads((b / "summary.json").read_text(encoding="utf-8"))["objective"]
    print("YL3 60 Hz", sm["objective"] * 1e3, "70 Hz", more * 1e3, "kg")
    assert more > sm["objective"]


def test_yl4_weight_of_the_present_design() -> None:
    """Load of a gravity field against the mass matrix, and its part in the derivatives; control: the same load held."""
    mesh = parametric_surface(lambda s, t: (100 * s, 60 * t, 12 * np.sin(np.pi * s)), 6, 5)
    v = [DesignVariable("a", -90, 90), DesignVariable("t", 0.05, 0.4), DesignVariable("u", 0.1, 0.3)]
    lay = [LayUp((DesignLayer(CFRP, "a", "t"), DesignLayer(CFRP, 90.0, 0.2))), LayUp((DesignLayer(CFRP, 0.0, "u"),))]
    zone = (np.arange(mesh.ne) % 3 == 0).astype(int)
    m = LaminateModel(mesh, lay, v, held(mesh, {"left": tuple(range(6))}), zone)
    m.shell.add_point_mass(mesh.node_sets["right"], 2e-6)
    q, g = torch.tensor([30.0, 0.2, 0.15], dtype=torch.float64), np.array([[1e3, 0.0, -5e3], [0.0, 300.0, 0.0]])
    w = m.weight(m.state(q), torch.from_numpy(g)).numpy()
    sh = LaminatedShell(mesh, m.sections(q.numpy()), m.shell.fixed, section_of=zone)
    sh.add_point_mass(mesh.node_sets["right"], 2e-6)
    err = max(float(np.abs(w[:, c] - sh.acceleration_load(g[c])).max() / np.abs(w[:, c]).max()) for c in (0, 1))
    total = np.abs(w[:, 0].reshape(-1, 6)[:, :3].sum(axis=0) - g[0] * (sh.mass + 2e-6)).max()
    tip = DisplacementRatio(6 * mesh.node_sets["right"] + 2, 1.0)
    x = np.array([0.6, 0.5, 0.4])
    st = _study(m, np.zeros((m.shell.ndof, 2)), [LaminateMass(), tip], gravity=g)
    ev, fd = st.evaluate(x), _differences(st, x, 3e-3)              # 1e-4 lies in the round-off region (SE12)
    d = float(np.abs(np.vstack([ev.df0, ev.dg]) - fd).max() / np.abs(fd).max())
    held_load = LaminatePhysics(m, gravity=g).total_load(st.interp(torch.from_numpy(x)), np.zeros((m.shell.ndof, 2))).numpy()
    control = _study(m, held_load, [LaminateMass(), tip]).evaluate(x)
    off = float(np.abs(control.dg - ev.dg).max() / np.abs(ev.dg).max())
    print("YL4 load", err, "resultant", total, "derivatives", d, "load held", off)
    assert err <= 1e-13 and total <= 1e-12 * abs(g).max() and d <= 1e-6 and off >= 0.1
    assert np.allclose(control.g, ev.g, rtol=1e-12)


def test_yl5_a_strip_under_its_own_weight() -> None:
    """Cantilever strip without Poisson's ratio, ρgL⁴·12/(8 E t²) and the shear part ρgL²/(2 k G): two thicknesses."""
    cfg = {"domain": {"type": "laminate", "surface": "rectangle", "size": [400, 20], "n": [40, 1]},
           "materials": {"al": {"E": 70000, "nu": 0.0, "rho": 2.7e-9}}, "variables": {"t": [1, 9, 2]},
           "layup": [["al", 0, "t"]], "supports": [{"set": "left"}], "load_cases": [{"gravity": [0, 0, -9810]}],
           "constraints": [{"type": "displacement", "box": [[400, 0, 0], [400, 20, 0]], "component": "w", "limit": 1.0}]}
    st, dev = build_setup(cfg, []).study, []
    for t in (2.0, 6.0):
        w = 2.7e-9 * 9810 * (400 ** 4 * 12 / (8 * 70000 * t ** 2) + 400 ** 2 / (2 * 5 / 6 * 35000))
        dev.append(float(st.evaluate(np.array([(t - 1) / 8])).g[0] + 1) / (w * 2 ** 0.125) - 1)            # p-norm of two nodes
    print("YL5", dev)
    assert np.abs(dev).max() <= 2e-3


def test_yl6_zones_boxes_and_all_responses() -> None:
    """The last zone wins; a load on a box; every response and objective of the module notes can be built."""
    lay = small()["layup"]
    thin = {**lay, "layers": [["ply", 0, 0.2], ["ply", 90, 0.2]]}
    cfg = small(zones=[{"box": [[0, 0, -1], [400, 500, 1]], "layup": thin}, {"box": [[0, 0, -1], [130, 500, 1]], "layup": lay}],
                load_cases=[{"name": "p", "loads": [{"box": [[400, 0, 0], [400, 500, 0]], "force": [0, 0, 500]}, {"pressure": 0.001},
                                                    {"set": "top", "force": [0, -100, 0], "distribute": "traction"}]}],
                constraints=[{"type": "mass", "upper": 0.002}, {"type": "interlaminar", "factor": 2.0, "part": "core"},
                             {"response": "frequency", "f_min": 20, "n_modes": 3}, {"type": "buckling"}, {"type": "strength", "criterion": "tsai_wu"},
                             {"type": "sandwich", "cases": "p"}, {"type": "delamination", "G": 0.3, "G_core": 0.5}],
                objective={"type": "displacement", "box": [[400, 250, 0], [400, 250, 0]], "component": "w", "limit": 1.0})
    s = build_setup(cfg, [])
    m = s.study.physics.model
    assert m.zone_of.reshape(4, 6).tolist() == [[2, 1, 1, 0, 0, 0]] * 4
    assert s.study.F[:, 0].reshape(-1, 6)[:, 2].sum() == pytest.approx(500 + 0.001 * 800 * 500, rel=1e-12)
    ev = s.study.evaluate(np.full(4, 0.4))
    assert np.isfinite(ev.g).all() and np.isfinite(ev.dg).all() and s.study.objective.name == "displacement_ratio"
    areas = np.array([[12, 8, 4]]) / 24 * 800 * 500                                                  # zones 0, 1, 2
    plies = 2 * 1.57e-9 * np.array([2 * 0.35 + 0.35 + 0.35, 0.4, 2 * 0.35 + 0.35 + 0.35]) + 5e-11 * 19.6
    assert (float(ev.g[0]) + 1) * 0.002 == pytest.approx(float((areas * plies).sum()), rel=1e-9)
    for obj in ("mass", {"type": "frequency", "f_min": 50}, {"type": "buckling", "load_factor": 2.0}):
        assert build_setup(small(objective=obj, constraints=[{"type": "strength", "factor": 1.5}]), []).study.objective is not None


BAD: list[tuple[str, dict[str, Any], str, str]] = [
    ("unknown material", {"layup": {"layers": [["pyl", 0, "t0"]]}}, "layup.layers.0", 'did you mean "ply"'),
    ("unknown variable", {"layup.layers": [["ply", "alpha", "t0"]]}, "layup.layers.0", "unknown variable 'alpha'"),
    ("variable not used", {"variables.extra": [0, 1]}, "variables", r"not used \['extra'\]"),
    ("limits the wrong way", {"variables.t0": [0.8, 0.05]}, "variables.t0", "lower < upper"),
    ("start outside", {"variables.t0": [0.1, 0.5, 0.9]}, "variables.t0", "the start must lie between"),
    ("zero thickness", {"variables.t0": [0.0, 0.5]}, "variables", "must be positive"),
    ("negative stiffness", {"materials.ply.E": [-1, 2, 3]}, "materials.ply.E.0", "must be > 0"),
    ("impossible Poisson ratio", {"materials.ply.nu": [6.0, 0.3, 0.3]}, "materials.ply", "not positive definite"),
    ("no G", {"materials.ply": {"E": [1, 1, 1], "nu": [0, 0, 0]}}, "materials.ply.G", r"\[G12, G13, G23\]"),
    ("strength incomplete", {"materials.ply.strength": {"Xt": 1.0}}, "materials.ply.strength.Yc", "missing"),
    ("no density", {"materials.ply.rho": None}, "materials", "density rho of every material: ply"),
    ("no expansion", {"materials.honeycomb.alpha": None}, "materials", "expansion alpha of every material: honeycomb"),
    ("two cores", {"layup.symmetric": False, "layup.middle": None,
                   "layup.layers": [["ply", 0, "t0"], ["honeycomb", 0, "core"], ["honeycomb", 0, "core"], ["ply", 90, "t90"], ["ply", 0, "t45"]]},
     "layup", "one core"),
    ("empty case", {"load_cases": [{"name": "nothing"}]}, "load_cases.0", "needs loads, gravity or a temperature"),
    ("same name", {"load_cases": [{"gravity": [0, 0, 1]}, {"name": "case1", "gravity": [0, 0, 1]}]}, "load_cases.1.name", "used twice"),
    ("unknown set", {"supports": [{"set": "lefft", "fix": "all"}]}, "supports.0.set", "left, right, bottom, top"),
    ("rigid motion", {"supports": [{"set": "left", "fix": "w"}]}, "supports", "rigid motion"),
    ("empty box", {"masses": [{"box": [[1, 1, 0], [2, 2, 0]], "mass": 1.0}]}, "masses.0.box", "no node lies in the box"),
    ("corners swapped", {"masses": [{"box": [[9, 1, 0], [2, 2, 0]], "mass": 1.0}]}, "masses.0.box", "smaller coordinates"),
    ("zone covers all", {"zones": [{"box": [[-1, -1, -1], [900, 900, 1]], "layup": [["ply", 0, 0.1]]}]}, "zones", "used nowhere"),
    ("unknown case", {"constraints": [{"type": "buckling", "cases": ["launch"]}]}, "constraints.0.cases", "launch_1, launch_2, cold"),
    ("limit on a ratio", {"constraints": [{"type": "frequency", "f_min": 60, "upper": 0.9}]}, "constraints.0.upper", "with the limit 1"),
    ("missing requirement", {"constraints": [{"type": "delamination"}]}, "constraints.0.G", "missing"),
    ("same response twice", {"constraints": [{"type": "frequency", "f_min": 60}, {"type": "frequency", "f_min": 70}]}, "constraints", "used twice"),
    ("other response", {"constraints": [{"type": "compliance", "upper": 1}]}, "constraints.0", "not supported here"),
    ("other optimizer", {"optimizer": "oc"}, "optimizer", r"mma \| gcmma"),
    ("no constraint", {"constraints": []}, "constraints", "at least one constraint"),
    ("other section", {"chain": [{"type": "density_filter", "rmin": 1.5}]}, "chain", "not supported by this path"),
    ("thickness of the domain", {"domain.thickness": 1.0}, "domain.thickness", "follows from the layup"),
    ("units", {"units": {"length": "mm", "force": "N"}}, "units", "not supported by this path"),
    ("start in run", {"run": {"start": {"type": "random", "amplitude": 0.1}}}, "run.start", "third number of a variable"),
    ("post step", {"post": ["export"]}, "post.0", r"design \| vtu"),
    ("wrong knockdown", {"constraints": [{"type": "sandwich", "knockdown": {"wrinkling": 1.5}}]}, "constraints.0", "knockdown"),
    ("no core", {"layup.middle": None, "layup.layers": [["ply", 0, "t0"], ["ply", 45, "t45"], ["ply", 90, "t90"], ["ply", 0, "core"]],
                 "constraints": [{"type": "interlaminar", "part": "core"}]}, "constraints.0", "no layup has a core"),
]


@pytest.mark.parametrize("what,change,path,message", BAD, ids=[b[0] for b in BAD])
def test_yl7_refusals(what: str, change: dict[str, Any], path: str, message: str) -> None:
    """Every fault is reported at its place before anything is solved."""
    cfg = small()
    for k, v in change.items():
        at, keys = cfg, k.split(".")
        for name in keys[:-1]:
            at = at[name]
        if v is None:
            at.pop(keys[-1])
        else:
            at[keys[-1]] = copy.deepcopy(v)
    with pytest.raises(ConfigError, match=message) as e:
        build_setup(cfg, [])
    assert path in [p for p, _ in e.value.errors], e.value.errors
    assert all("domain type laminate" in m for _, m in e.value.errors)


def test_yl8_stop_and_go_on(tmp_path: Path) -> None:
    """A run that was interrupted after four steps ends like one that was not; overrides of single keys."""
    cfg = tmp_path / "panel.yaml"
    cfg.write_text(yaml.safe_dump(small(run={"max_iter": 8, "tol": 0.0, "checkpoint_every": 4}, post=[])), encoding="utf-8")
    main(["run", str(cfg), "--out", str(tmp_path / "whole"), "--quiet"])
    main(["run", str(cfg), "--out", str(tmp_path / "part"), "--quiet", "--set", "run.max_iter=4"])
    (tmp_path / "part" / "summary.json").unlink()
    (tmp_path / "part" / "result.json").unlink()
    main(["run", str(cfg), "--out", str(tmp_path / "part"), "--quiet", "--resume"])
    a, b = (np.load(tmp_path / k / "result.npz")["x"] for k in ("whole", "part"))
    print("YL8", np.abs(a - b).max())
    assert np.abs(a - b).max() <= 1e-12
    assert resolve(apply_overrides(small(), ["variables.t0=[0.1, 0.2]", "constraints.0.f_min=45"]))["constraints"][0]["f_min"] == 45.0
