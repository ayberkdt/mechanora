"""What a response is, its derivative against its values, and the model that a number belongs to.

Registered in docs/foundations/prereg/FD_O01_responses.md (RC1 to RC11)."""
from __future__ import annotations

import copy
import glob
import importlib
import json
import math
import os
from pathlib import Path
import pkgutil
import re
import subprocess
import sys

import numpy as np
import pytest
from scipy.optimize import minimize
import torch

import toporlogy
from toporlogy.configuration.assumptions import ASSUMPTIONS
from toporlogy.configuration.build import build_setup, study_from_dict
from toporlogy.configuration.registry import REGISTRY
from toporlogy.configuration.resolve import read_config
from toporlogy.configuration.units import UnitSystem, kind_dimension
from toporlogy.design.chain import Chain, Embed
from toporlogy.execution.cli import main
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.mesh import rectangle
from toporlogy.optimization.compose import Functional, Ratio, WeightedSum
from toporlogy.optimization.contract import ModelChanged, check_responses, confirm_result, describe_responses, model_digest
from toporlogy.optimization.events import DerivativeRefused
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity, MeshVolume
from toporlogy.optimization.responses import Compliance, EvalContext, Meaning, Response
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.mma import MMA

from test_taylor_remainder import T1_CASES, _cantilever

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = sorted(glob.glob(str(ROOT / "examples" / "**" / "*.yaml"), recursive=True))
DESIGNS = [p for p in EXAMPLES if {"domain", "analysis"} & set(re.findall(r"^(\w+):", Path(p).read_text(encoding="utf-8"), re.M))
           == {"domain"}]


class Linear(torch.nn.Module):
    """E = floor + (1 - floor) x."""

    def __init__(self, floor: float = 0.0) -> None:
        super().__init__()
        self.floor = floor

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.floor + (1.0 - self.floor) * x


def sheet(nx, ny, lx, ly, element="Q9", floor=0.0, constraints=None, optimizer=None, load=1.0):
    """Cantilever sheet whose cells have the moduli x (1 for x = 1), a shear force on its end."""
    mesh = rectangle(nx, ny, lx, ly, element)
    d = MeshDomain(mesh)
    X = mesh.points
    left = np.flatnonzero(X[:, 0] < 1e-9 * lx)
    phys = MeshElasticity(d, D_plane_stress(0.3), np.concatenate([2 * left, 2 * left + 1]))
    F = np.zeros(d.ndof)
    right = np.flatnonzero(X[:, 0] > lx * (1 - 1e-9))
    order = right[np.argsort(X[right, 1])]
    n = (len(order) - 1) // 2                                                     # Simpson along the quadratic edge
    w = np.zeros(len(order))
    for k in range(n):
        w[2 * k:2 * k + 3] += np.array([1.0, 4.0, 1.0]) / 6.0 / n
    F[2 * order + 1] = -load * w
    return Study(d, phys, F, Chain([Embed(d)]), Linear(floor), Compliance(),
                 constraints if constraints is not None else [Constraint(MeshVolume(d), 0.5)], optimizer or MMA()), d


# ------------------------------------------------------------------------------------------------ RC1, RC2: closed forms
def test_rc1_a_beam_of_layers():
    L, h, F = 20.0, 1.0, 1.0
    st, d = sheet(80, 4, L, h)
    y = d.centroids[:, 1]
    outer = np.abs(y - h / 2) > h / 4
    E = {True: 0.9, False: 0.4}
    ev = st.evaluate(np.where(outer, E[True], E[False]))
    t = (np.arange(4000) + 0.5) * h / 4000 - h / 2                                              # from the middle line
    e = np.where(np.abs(t) > h / 4, E[True], E[False])
    EI = (e * t ** 2).sum() * h / 4000
    tau = -F / EI * np.cumsum(e * t) * h / 4000                                                 # equilibrium of a slice
    bend, shear = F ** 2 * L ** 3 / 3 / EI ** 2 * e * t ** 2, L * tau ** 2 * 2 * 1.3 / e            # of 2 x energy
    # the forces inside do not change in first order: E dc/dE of a layer is minus twice its energy
    want = {k: -(bend + shear)[(e == E[k])].sum() * h / 4000 / E[k] for k in E}
    got = {k: ev.df0[outer == k].sum() for k in E}
    c = (bend + shear).sum() * h / 4000
    no_shear = {k: -bend[e == E[k]].sum() * h / 4000 / E[k] for k in E}
    print("RC1", ev.f0 / c - 1, {k: got[k] / want[k] - 1 for k in E}, "without shear",
          {k: got[k] / no_shear[k] - 1 for k in E})
    assert abs(ev.f0 / c - 1) < 0.02 and all(abs(got[k] / want[k] - 1) < 0.02 for k in E)


def _energy(L):
    """How far the shares of the cells are from the work of the load, and how far they may be: with one rounding of every entry of K the
    solution has the rest eps |K| |u|, whose work on u is eps Σ |u_e| |K_e| |u_e|."""
    st, d = sheet(int(4 * L), 4, L, 1.0)
    x = np.where(np.abs(d.centroids[:, 1] - 0.5) > 0.25, 0.9, 0.4)
    ev = st.evaluate(x)
    e = abs(ev.df0 @ x + ev.f0) / ev.f0
    u = np.abs(st.context(torch.as_tensor(x), True).U.detach().numpy()[:, 0][np.asarray(st.physics.edof)])
    may = float(np.finfo(float).eps * np.einsum("e,ei,eij,ej->", x, u, np.abs(np.asarray(st.physics.ke)), u) / ev.f0)
    print("RC1 energy", L, e, "rounding", may)
    return e, may


@pytest.mark.parametrize("L", [4.0, 20.0, 50.0])
def test_rc1b_energy_of_a_cantilever(L):
    """1e-10 had been registered. It holds for L/h = 4 (2e-13); at 20 and 50 the solution itself is rounded by more, 1e-8 and 5e-7 at most, and 1e-10 to
    3e-10 and 8e-9 are measured."""
    e, may = _energy(L)
    assert e < max(1e-10, may) if L > 4.0 else e < 1e-10


def test_rc2_heat_through_a_wall():
    """Heat made evenly in a wall of three layers leaves on one side; in one dimension the temperatures of the nodes are
    exact, because linear cells hold the Green's function of a node."""
    n, each, h, q = 12, 4, 0.5, 0.7
    cfg = {"domain": {"type": "box", "shape": [n, 1], "h": h}, "material": {"E0": 1.0, "nu": 0.3},
           "physics": {"type": "heat_conduction", "conductivity": 2.0, "source_density": q, "sink_temperature": 0.0},
           "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
           "chain": [], "interpolation": {"type": "simp", "penal": 1.0, "emin_ratio": 1e-15},
           "objective": "thermal_compliance", "constraints": [{"response": "volume", "upper": 0.9}],
           "optimizer": "mma", "run": {"max_iter": 1}}
    st = study_from_dict(cfg)
    x = np.repeat([0.9, 0.2, 0.5], each)
    ev = st.evaluate(x)
    L, mid = n * h, (np.arange(n) + 0.5) * h
    drop = q * (L - mid) * h / (2.0 * x)                                                       # across every cell
    T = np.concatenate([[0.0], np.cumsum(drop)])
    Q = np.full(n + 1, q * h * h)                                                                  # the wall is h thick
    Q[[0, -1]] *= 0.5
    c = float(Q @ T)
    want = np.array([-(drop[k] / x[k]) * Q[k + 1:].sum() for k in range(n)])
    print("RC2", ev.f0 / c - 1, np.abs(ev.df0 / want - 1).max())
    assert abs(ev.f0 / c - 1) < 1e-9 and np.abs(ev.df0 / want - 1).max() < 1e-9


# ------------------------------------------------------------------------------------------------ RC3: the harness
@pytest.mark.parametrize("builder", T1_CASES)
def test_rc3_gradients_against_values(builder, tmp_path_factory):
    cfg, _, _ = builder(tmp_path_factory.mktemp("contract"))
    for c in check_responses(study_from_dict(cfg), directions=2, seed=5):
        print("RC3", c.name, c.meaning.quantity, c.error, c.order, c.label, c.verdict)
        assert c.verdict == "as described" and c.error < 1e-6
        assert math.isnan(c.order) or 1.8 < c.order < 2.2


@pytest.mark.parametrize("name,over", [
    ("hot_bracket2d", ["domain.shape=[24, 12]"]), ("cold_plate2d", ["domain.shape=[24, 16]"]),
    ("radiator_fin2d", ["domain.shape=[30, 12]"])])
def test_rc3_coupled_physics(name, over):
    raw = read_config(str(ROOT / "examples" / "research" / f"{name}.yaml"))
    try:
        st = build_setup(raw, over).study
    except Exception:                                                        # noqa: BLE001 - its parts fix its shape
        st = build_setup(raw, []).study
    st.schedule.reset()
    rng = np.random.default_rng(3)
    x = np.clip(st.default_start() + rng.uniform(-0.05, 0.05, st.n_var), 0.05, 0.95)
    for c in check_responses(st, x, directions=1, span=5e-3, tol=1e-5):
        print("RC3", name, c.name, c.error, c.order, c.label, c.verdict)
        assert c.passed and c.error < 1e-5


# ------------------------------------------------------------------------------------------------ RC4, RC5
def twin(meaning, wrong=1.0):
    """The larger compliance of two mirrored loads: at a mirrored design both are the same."""
    cfg = _cantilever((12, 6))
    at = [["max", "min"], ["max", "max"]]
    cfg["load_cases"] = [{"name": f"c{i}", "loads": [{"type": "force", "where": {"type": "point", "at": p},
                                                      "force": [0, s]}]} for i, (p, s) in enumerate(zip(at, (-1, 1), strict=True))]
    st = study_from_dict(cfg)

    def worst(ctx: EvalContext) -> torch.Tensor:
        c = Compliance().per_case(ctx)
        v = c.max()
        return v + (wrong - 1.0) * (v - v.detach())
    st.objective = Functional(worst, "worst", {"u"}, meaning)
    return st


def test_rc4_a_kink():
    st = twin(Meaning("energy", "kinks", "where two load cases are equally bad"))
    x = np.full(st.n_var, 0.5)
    c = check_responses(st, x, directions=1)[0]
    print("RC4", c)
    assert (c.label, c.verdict) == ("directional", "as described") and c.error < 1e-3
    bare = check_responses(twin(None), x, directions=1)[0]
    assert (bare.label, bare.verdict) == ("directional", "kink not announced") and not bare.passed
    y = np.random.default_rng(1).uniform(0.3, 0.7, st.n_var)                                         # away from it
    assert check_responses(st, y, directions=1)[0].label == "smooth"
    bad = check_responses(twin(Meaning("energy", "kinks", "x"), 1.01), y, directions=1)[0]
    assert bad.verdict == "wrong derivative" and bad.error > 1e-3


def test_rc5_no_derivative_is_not_zero():
    st = study_from_dict(_cantilever((8, 4)))
    x = st.default_start()
    st.objective = Functional(lambda c: (c.xphys.detach() ** 2).sum(), "lost")
    with pytest.raises(DerivativeRefused, match="lost: its value is not connected with the design"):
        st.evaluate(x)
    with pytest.raises(DerivativeRefused, match="lost"):
        st.run(max_iter=3)
    assert st.evaluate(x, gradients=False).f0 > 0
    st.objective = Functional(lambda c: (c.xphys ** 2).sum(), "coarse", (), Meaning("1", "none", "it counts whole cells"))
    with pytest.raises(DerivativeRefused, match=r"coarse offers no derivative \(it counts whole cells\)"):
        st.evaluate(x)
    row = check_responses(st, x)[0]
    assert row.verdict == "not offered" and row.passed
    st.objective = Functional(lambda c: torch.tensor(2.0, dtype=torch.float64), "fixed", (), Meaning("1", "constant"))
    assert not st.evaluate(x).df0.any()
    with pytest.raises(ValueError, match="say where"):
        Meaning("1", "kinks")


# ------------------------------------------------------------------------------------------------ RC6: the digest
OUTSIDE = ("run", "optimizer", "schedule", "output", "post", "schema_version")


def _numbers(x, at=()):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _numbers(v, (*at, k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _numbers(v, (*at, i))
    elif isinstance(x, float) and x != 0.0 and math.isfinite(x):
        yield at


def _changed(cfg, at, factor):
    out = copy.deepcopy(cfg)
    y = out
    for k in at[:-1]:
        y = y[k]
    y[at[-1]] *= factor
    return out


@pytest.mark.parametrize("path", DESIGNS, ids=lambda p: Path(p).stem)
def test_rc6_every_number_counts(path):
    raw = read_config(path)
    s = build_setup(raw, [])
    base = model_digest(s.study)
    assert model_digest(build_setup(raw, []).study) == base
    assert model_digest(build_setup(copy.deepcopy(s.config), []).study) == base                    # config.resolved.yaml
    names, blind, wrong = [], [], []
    first = s.study
    x = np.random.default_rng(0).uniform(0.0, 1.0, first.n_var)                              # nearly empty cells, too
    v0 = first.evaluate(x, gradients=False).values
    resolved = {k: v for k, v in s.config.items() if k not in OUTSIDE}
    for at in _numbers(resolved):
        text = ".".join(map(str, at))
        try:
            other = build_setup(_changed(s.config, at, 1.01), []).study
        except Exception:                                                     # noqa: BLE001 - 1 % more is no valid part
            continue
        names.append(text)
        if model_digest(other).value == base.value and other.schedule.state() == first.schedule.state():
            blind.append(text)
            v = other.evaluate(x, gradients=False).values if other.n_var == first.n_var else {}
            if any(abs(v.get(k, np.inf) - v0[k]) > 1e-9 * max(abs(v0[k]), 1e-300) for k in v0):
                wrong.append(text)
    print("RC6", Path(path).stem, base, len(names), "no value depends on:", blind, "WRONG:", wrong)
    assert names and not wrong


def test_rc6_what_does_not_count(tmp_path):
    cfg = _cantilever((12, 6), chain=[{"type": "density_filter", "rmin": 1.5}, {"type": "heaviside_projection", "beta": 1.0}],
                      schedule={"type": "beta_continuation", "beta_max": 4.0, "every": 2})
    st = study_from_dict(copy.deepcopy(cfg))
    d = model_digest(st)
    st.run(max_iter=7)
    assert st.schedule.state()["beta"] > 1.0 and model_digest(st) == d and st.model == d.value
    other = copy.deepcopy(cfg)
    other["optimizer"] = {"type": "gcmma"}
    assert model_digest(study_from_dict(other)) == d
    three = _cantilever((6, 3, 3), physics={"type": "elasticity_gmg", "tol": 1e-8, "direct_below": 0})
    again = _cantilever((6, 3, 3), physics={"type": "elasticity_gmg", "tol": 1e-10, "direct_below": 0})
    assert model_digest(study_from_dict(three)) == model_digest(study_from_dict(again))
    code = ("import json,sys; from toporlogy.configuration.build import study_from_dict; "
            "from toporlogy.optimization.contract import model_digest; "
            "print(model_digest(study_from_dict(json.load(open(sys.argv[1])))).value)")
    (tmp_path / "c.json").write_text(json.dumps(cfg))
    env = {**os.environ, "PYTHONHASHSEED": "7", "PYTHONPATH": str(ROOT / "src")}
    said = subprocess.run([sys.executable, "-c", code, str(tmp_path / "c.json")], capture_output=True, text=True, env=env,
                          check=True).stdout.strip()
    assert said == d.value


def test_rc6_a_checkpoint_knows_its_model(tmp_path):
    cfg = _cantilever((12, 6))
    ck = str(tmp_path / "run.ckpt")
    whole = study_from_dict(copy.deepcopy(cfg)).run(max_iter=6, tol=0.0)
    study_from_dict(copy.deepcopy(cfg)).run(max_iter=4, tol=0.0, checkpoint=ck, checkpoint_every=2)
    same = study_from_dict(copy.deepcopy(cfg)).run(max_iter=6, tol=0.0, resume=ck)
    assert np.array_equal(same.x, whole.x) and same.model == whole.model
    for change in (lambda c: c["load_cases"][0]["loads"][0].update(force=[3, 0]), lambda c: c["material"].update(nu=0.1),
                   lambda c: c["supports"][0]["where"].update(at="max"), lambda c: c["constraints"][0].update(upper=0.4)):
        other = copy.deepcopy(cfg)
        change(other)
        with pytest.raises(ValueError, match=r"belongs to another problem \(different .*model\)"):
            study_from_dict(other).run(max_iter=6, tol=0.0, resume=ck)


# ------------------------------------------------------------------------------------------------ RC7: dimensions
def in_units(units, what):
    """A bracket in millimetres and newtons, every number with its unit, read in another system."""
    cfg = {"units": units, "domain": {"type": "box", "shape": [16, 8], "h": "2.5 mm", "thickness": "5 mm"},
           "material": {"E0": "70 GPa", "nu": 0.33, "rho": "2700 kg/m^3"},
           "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
           "load_cases": [{"name": "tip", "loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]},
                                                     "force": ["-1 kN", "-2 kN"]}]}],
           "chain": [{"type": "density_filter", "rmin": 1.5}], "interpolation": {"type": "simp", "penal": 3.0},
           "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma",
           "run": {"max_iter": 1}}
    if what == "statics":
        cfg["constraints"] += [
            {"response": {"type": "displacement", "where": {"type": "point", "at": ["max", "max"]}, "direction": [0, 1]},
             "upper": 1.0},
            {"response": {"type": "stress", "sigma_lim": "200 MPa"}},
            {"response": {"type": "buckling", "load_factor": 1.5}},
            {"response": {"type": "centre_of_mass", "axis": "x"}, "upper": 1.0},
            {"response": {"type": "inertia", "i": "z"}, "upper": 1.0},
            {"response": "grey_level", "upper": 1.0}]
    elif what == "modes":
        cfg.pop("load_cases")
        cfg["physics"] = {"type": "modal", "n_modes": 4}
        cfg["interpolation"] = {"type": "two_range_simp", "penal": 3.0}
        cfg["objective"] = {"type": "maximize", "response": {"type": "eigenvalue", "k": 1}}
        cfg["constraints"] += [{"response": {"type": "frequency", "k": 2}, "upper": 1.0},
                               {"response": {"type": "min_frequency", "f_min": "100 Hz"}}]
    elif what == "phases":
        cfg["material"] = {"phases": [{"name": "a", "E": "70 GPa", "density": "2700 kg/m^3"},
                                      {"name": "b", "E": "200 GPa", "density": "7850 kg/m^3"}]}
        cfg["interpolation"] = "multiphase_simp"
        cfg["constraints"] = [{"response": {"type": "phase_volume", "phases": "a"}, "upper": 0.3},
                              {"response": "mass", "upper": 1.0}]
    elif what == "heat":
        cfg.pop("load_cases")
        cfg["physics"] = {"type": "heat_conduction", "conductivity": "150 W/(m*K)", "source_density": "1e6 W/m^3",
                          "sink_temperature": "300 K"}
        cfg["objective"] = "thermal_compliance"
        cfg["constraints"] += [{"response": {"type": "mean_temperature", "where": {"type": "plane", "axis": "x",
                                                                                   "at": "max"}}, "upper": 1.0}]
    return cfg


@pytest.mark.parametrize("what", ["statics", "modes", "phases", "heat"])
def test_rc7_dimensions_as_declared(what):
    systems = [{"length": "mm", "force": "N"}, {"length": "m", "force": "N"}, {"length": "mm", "force": "kN"}]
    rng = np.random.default_rng(4)
    seen, x = [], None
    for u in systems:
        st = study_from_dict(in_units(u, what))
        x = rng.uniform(0.4, 0.8, st.n_var) if x is None else x
        ev, s = st.evaluate(x, gradients=False), UnitSystem.from_config(u)
        si = {}
        for row in describe_responses(st):
            dim = kind_dimension(row.meaning.quantity)
            assert dim is not None, row
            si[row.name] = ev.values[row.name] / s.from_si(1.0, dim)
        seen.append(si)
    for name in seen[0]:
        v = np.array([q[name] for q in seen])
        print("RC7", what, name, v[0], v / v[0] - 1)
        assert v[0] != 0 and np.abs(v / v[0] - 1).max() < 1e-9


def test_rc7_quotients():
    c, m = Compliance(), Functional(lambda c: c.xphys.sum(), "m", (), Meaning("mass/length^3"))
    r = Ratio(c, m)
    assert kind_dimension(r.meaning.quantity) == (5, 0, -2, 0)
    assert Ratio(c, c).meaning.quantity == "1" and WeightedSum([c, m], references=[1.0, 2.0]).meaning.quantity == "1"
    assert WeightedSum([c, m]).meaning.quantity == "" and WeightedSum([c, c]).meaning.quantity == "energy"
    u = UnitSystem.from_config({"length": "mm", "force": "N"})
    assert [u.unit_of(k) for k in ("energy", "mass", "1/time", "force/length^2", "1", "cost")] == [
        "N*mm", "t", "1/s", "N/mm^2", "", ""]


# ------------------------------------------------------------------------------------------------ RC8: all of them
OWN = {"_BandResponse", "BandPeak", "BandMeanSquare", "BandStress", "Functional", "Shifted", "Ratio", "WeightedSum",
       "HarmonicResponse", "FrequencyRatio", "Aggregated", "ReliableResponse", "AugmentedLagrangian", "Robust", "RobustCompliance",
       "RealisationBound", "Negated", "HistoryResponse", "_ModalResponse", "_MassResponse", "BandSound"}


def test_rc8_every_response_says_what_it_is():
    for m in pkgutil.walk_packages(toporlogy.__path__, "toporlogy."):
        if not m.name.endswith(("cad_worker", "__main__", "cad._occ")):                         # the last is the kernel itself, an extra
            importlib.import_module(m.name)

    def all_of(c):
        for s in c.__subclasses__():
            yield s
            yield from all_of(s)
    found = [c for c in set(all_of(Response)) if c.__module__.startswith("toporlogy.")]
    mute = {c.__name__ for c in found if not c.meaning.quantity}
    print("RC8", len(found), "classes; from their parts or arguments:", sorted(mute))
    assert len(found) > 50 and mute <= OWN
    for c in found:
        assert set(c.meaning.assumes) <= set(ASSUMPTIONS), c
        q = c.meaning.quantity
        assert not q or q == "cost" or kind_dimension(q) is not None, (c, q)


def test_rc8_the_physics_of_the_files():
    seen = set()
    for path in DESIGNS:
        st = build_setup(read_config(path), []).study
        rows = describe_responses(st)
        assert rows[0].meaning.assumes and all(set(r.meaning.assumes) <= set(ASSUMPTIONS) for r in rows), path
        assert all(r.meaning.quantity for r in rows), (path, [r.name for r in rows if not r.meaning.quantity])
        seen.add(type(st.physics).__name__)
    print("RC8", sorted(seen))
    assert len(seen) >= 8
    for name in REGISTRY.names("physics"):
        assert name in {"conjugate_heat", "dynamics_newmark", "elasticity", "elasticity_gmg", "flow", "free_body",
                        "heat_conduction", "modal", "nonlinear_elasticity", "plate", "tensor_elasticity", "thermoelastic",
                        "thermomechanical", "transient_heat"}, name


# ------------------------------------------------------------------------------------------------ RC9 to RC11
def test_rc9_a_result_once_more():
    st = study_from_dict(_cantilever((12, 6)))
    r = st.run(max_iter=5)
    rows = confirm_result(st, r)
    print("RC9", rows)
    assert [q.name for q in rows] == ["compliance", "volume"] and max(q.error for q in rows) < 1e-12 and rows[1].holds
    other = _cantilever((12, 6))
    other["load_cases"][0]["loads"][0]["force"] = [0, -2]
    with pytest.raises(ModelChanged, match="the result belongs to the model"):
        confirm_result(study_from_dict(other), r)
    r.final.f0 *= 1 + 1e-6
    with pytest.raises(ModelChanged, match="compliance: .* calculated again"):
        confirm_result(st, r)


def test_rc10_against_another_optimizer():
    st, d = sheet(4, 2, 2.0, 1.0, floor=1e-3)
    st.constraints[0].upper = 0.5
    r = st.run(np.full(8, 0.5), max_iter=400, tol=1e-7)
    f = lambda x: st.evaluate(x, gradients=False).f0                                                   # noqa: E731
    w = d.cell_volume / d.cell_volume.sum()
    s = minimize(f, np.full(8, 0.5), method="SLSQP", bounds=[(0.0, 1.0)] * 8, options={"ftol": 1e-10, "maxiter": 500},
                 constraints=[{"type": "ineq", "fun": lambda x: 0.5 - w @ x}])
    print("RC10", r.objective, s.fun, r.objective / s.fun - 1, np.abs(r.x - s.x).max(), r.iterations, r.stationarity)
    assert s.success and abs(r.objective / s.fun - 1) < 1e-4 and r.feasible


def test_rc11_run_and_validate(tmp_path, capsys):
    path = str(ROOT / "examples" / "research" / "units_cantilever2d.yaml")
    assert main(["validate", path, "--derivatives", "--set", "domain.shape=[16, 6]"]) == 0
    said = capsys.readouterr().out
    assert "compliance" in said and "N*mm" in said and "as described" in said
    out = tmp_path / "r"
    main(["run", path, "--set", "domain.shape=[16, 6]", "--set", "run.max_iter=3", "--out", str(out), "-q"])
    s = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert len(s["model"]) == 16 and [q["unit"] for q in s["responses"]] == ["N*mm", ""]
    assert s["responses"][0]["assumes"] == ["linear_elastic", "small_displacements", "quasi_static", "grey_is_made_up"]
    assert main(["report", str(out)]) == 0
    page = (out / "report.html").read_text(encoding="utf-8")
    assert s["model"] in page and "N*mm" in page and "take for granted" in page
