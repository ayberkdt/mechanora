"""T02 of the foundation plan: a part along a history of its loads (``docs/foundations/prereg/FD_T02_nonlinear_parts.md``).

* NH1: a history with linear laws is the linear solution, with every support and connection.
* NH2: pressure that follows its face: closed surface, turned body, tangent.
* NH3: general conditions and selected displacements give the same history.
* NH4: plasticity with closed forms: bars, bending with springback, the limit load of a tube.
* NH5: a bar that is heated and cooled between two walls.
* NH6: large displacements: the elastica, a rubber tube, a rubber block.
* NH7: the same cells, laws and steps in CalculiX.
* NH8: work and energy, and how they and the displacement depend on the steps.
* NH9: a history that ends early says so, and nothing else takes its place.
* NH10: an unstable equilibrium is seen.
* NH11: a history in two halves, with a file between them.
* NH12: what is refused.
* NH13: the file: examples, results, limits, report, command.
"""
from __future__ import annotations

import copy
import csv
import json
import math
from dataclasses import replace

import numpy as np
import pytest
import yaml
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve
from scipy.special import ellipe, ellipeinc, ellipk, ellipkinc

from _calculix import CCX, beside, off, run_history
from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import MooneyRivlin
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.execution.analyse import run_analysis
from toporlogy.execution.cli import main
from toporlogy.execution.crosscheck import crosscheck
from toporlogy.fem.mesh.findings import check_history
from toporlogy.fem.mesh.history import HistoryProblem, follower_loads, follower_rule
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError, cut_open, interface_facets
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.sections import linearized, section_forces
from toporlogy.fem.mesh.solid import joined

E, NU = 210e3, 0.3
K, G = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
STEEL = Elastic(E, NU, rho=7.85e-9, alpha=1.2e-5)
RAMP = Course([0, 1], [0, 1])
UP_AND_DOWN = Course([0, 1, 2], [0, 1, 0])


def rubber(C10=0.4, C01=0.1, kappa=500.0):
    """The law, and the material of the model with its stiffness."""
    mu = 2 * (C10 + C01)
    return MooneyRivlin(C10, C01, kappa), Elastic(9 * kappa * mu / (3 * kappa + mu), (3 * kappa - 2 * mu) / (2 * (3 * kappa + mu)))


# ------------------------------------------------------------------------------------------------------ NH1
def flat(element, plane, origin=(0.0, 0.0)):
    m = ElasticModel(perturb(rectangle(6, 3, 60.0, 20.0, element, origin), 0.1, seed=3), STEEL, plane=plane, thickness=1.0 if plane == "axisymmetric" else 3.0)
    if plane == "axisymmetric":
        return m.fix("bottom", "y").springs("right", 100.0, 20.0).pressure("left", 10.0, case="p").temperature(lambda x: 2.0 * x[:, 0], case="hot").spin(300.0, "y", case="turn")
    m.fix("left").springs("right", 100.0, 50.0).pressure("top", 10.0, case="p").temperature(lambda x: x[:, 0] + x[:, 1], case="hot")
    return m.force("right", [1e3, 2e3], 1e4, case="F").gravity([0.0, -9.81e3], case="g")


def solid(element):
    m = ElasticModel(perturb(box(4, 2, 2, 60.0, 20.0, 20.0, element), 0.1, seed=3), STEEL).fix("left").springs("right", 100.0, 50.0)
    return m.pressure("top", 10.0, case="p").temperature(lambda x: x[:, 0] + x[:, 1], case="hot").force("right", [1e3, 0, 2e3], [0, 1e4, 0], case="F").spin(300.0, "x", case="turn")


def connected():
    """Two blocks that do not fit, glued; a point on the average of one face, a rigid one with a spring on another."""
    a, b = box(3, 2, 2, 30.0, 20.0, 20.0, "T10"), box(2, 3, 3, 20.0, 20.0, 20.0, "T10", (30.0, 0.0, 0.0))
    b = replace(b, facet_sets={f"b_{k}": v for k, v in b.facet_sets.items()}, node_sets={f"b_{k}": v for k, v in b.node_sets.items()})
    m = ElasticModel(joined(a, b, tol=0.0), STEEL).tie("right", "b_left").roller("left").roller("bottom")
    m.remote("mean", "b_right", rigid=False).load_remote("mean", [1e3, 0, 0], [0, 0, 5e4], case="M")
    m.remote("stiff", "b_top", at=[40.0, 20.0, 10.0]).spring_remote("stiff", {"uy": 1e4, "rx": 1e6, "uz": 1e3})
    return m.fix("front", "z").pressure("top", 2.0, case="p").temperature(30.0, case="hot")


def bolted():
    mesh = box(3, 3, 4, 10.0, 10.0, 20.0, "T10")
    mesh = replace(mesh, regions={"low": 1, "high": 2}, cell_tags=np.where(mesh.cell_centroids()[:, 2] < 10.0, 1, 2))
    m = ElasticModel(cut_open(mesh, interface_facets(mesh, "low", "high"), "bolt"), STEEL).fix("back").fix("front")
    return m.pretension("bolt", force=5e3, case="tight").pressure("right", 5.0, case="p")


def ring_sector():
    n = 45.0
    mesh = rectangle(3, 4, 1.0, math.radians(n), "T6")
    r, w = mesh.points[:, 0] + 1.0, mesh.points[:, 1]
    m = ElasticModel(replace(mesh, points=np.column_stack([r * np.cos(w), r * np.sin(w)])), STEEL).cyclic("bottom", "top", n)
    return m.fix("left", "x").pressure("right", 3.0, case="p").spin(100.0, case="turn")


MODELS = {**{f"{e} {p}": (lambda e=e, p=p: flat(e, p)) for e, p in (("T6", "stress"), ("Q9", "strain"), ("Q4", "strain"), ("T3", "stress"))},
          "Q9 around": lambda: flat("Q9", "axisymmetric", (30.0, 0.0)), "T6 around": lambda: flat("T6", "axisymmetric", (30.0, 0.0)),
          "H8": lambda: solid("H8"), "T10": lambda: solid("T10"), "tie and points": connected, "bolt": bolted, "sector": ring_sector}


@pytest.mark.parametrize("name", MODELS)
def test_nh1_a_linear_law_gives_the_linear_solution(name):
    m = MODELS[name]()
    w = {c: 0.7 - 0.45 * i for i, c in enumerate(m.cases)}
    linear = m.solve().combined({"all": w})
    # first the bolt is tightened, then it keeps its length while the other loads come (FD_T04)
    ways = {c: Course([0, 1], [0, f]) for c, f in w.items()} if name != "bolt" else {
        "tight": Course([0, 0.5, 1], [0, w["tight"], w["tight"]]), "p": Course([0, 0.5, 1], [0, 0, w["p"]])}
    s = PartHistory(m).run(ways, 0.5, {"half": 0.5, "end": 1.0})
    values = {"displacement": (s.U[:, 1], linear.U[:, -1]), "stress": (s.full_stress("end"), linear.full_stress("all")), "energy": (s.energy("end"), linear.energy("all")),
              "smooth": (s.full_stress("end", 1), linear.full_stress("all", 1)) if name != "Q9 strain" else (0.0, 0.0)}
    for k in m.supports():
        values[k] = s.reaction(k, "end")[0], linear.reaction(k, "all")[0]
    if name in ("T10", "H8", "Q9 strain"):
        n = [1.0, 0, 0][:m.dim]
        values["cut"] = section_forces(s, [31.0, 10.0, 10.0][:m.dim], n, "end").values, section_forces(linear, [31.0, 10.0, 10.0][:m.dim], n, "all").values
    found = {k: off(a, b) for k, (a, b) in values.items()}
    b = s.balance("end")
    print(name, {k: f"{v:.0e}" for k, v in found.items()}, "imbalance", f"{s.imbalance('end'):.0e}", "balance", f"{b['force error']:.0e} {b['moment error']:.0e}", s.log[-1]["iterations"])
    assert max(found.values()) < 1e-9, found
    assert s.imbalance("end") < 1e-9 and max(b["force error"], b["moment error"]) < 1e-10
    assert name == "bolt" or np.abs(s.U[:, 0] - 0.5 * s.U[:, 1]).max() < 1e-9 * np.abs(s.U).max()


# ------------------------------------------------------------------------------------------------------ NH2
@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_nh2_pressure_that_follows_its_face(element):
    rng = np.random.default_rng(5)
    dim = get(element).dim
    mesh = perturb(rectangle(3, 3, 3.0, 2.0, element) if dim == 2 else box(2, 2, 2, 3.0, 2.0, 2.0, element), 0.15, seed=2)
    law, soft = rubber()
    hp = HistoryProblem(mesh, law, thickness=2.0 if dim == 2 else 1.0)
    faces = np.concatenate([mesh.facet_sets[k] for k in ("left", "right", "bottom", "top", *(("back", "front") if dim == 3 else ()))])
    nq, t = len(follower_rule(mesh).weights), hp.thickness
    u = 0.1 * rng.standard_normal(hp.ndof)
    # the same pressure all around: no resultant, and a tangent that is symmetric
    f, L = follower_loads(mesh, u, [(faces, np.full((len(faces), nq), 3.0))], t)
    x = mesh.points + u.reshape(-1, dim)
    F = f.reshape(-1, dim)
    turn = np.cross(np.pad(x, ((0, 0), (0, 3 - dim))), np.pad(F, ((0, 0), (0, 3 - dim)))).sum(axis=0)
    assert np.abs(F.sum(axis=0)).max() < 1e-12 * np.abs(F).sum() and np.abs(turn).max() < 1e-12 * np.abs(F).sum() * 3.0
    assert abs(L - L.T).max() < 1e-12 * abs(L).max()
    # another pressure at every point of some faces: a turned body feels the turned force
    p = [(mesh.facet_sets["right"], rng.uniform(1.0, 5.0, (len(mesh.facet_sets["right"]), nq))), (mesh.facet_sets["top"], rng.uniform(1.0, 5.0, (len(mesh.facet_sets["top"]), nq)))]
    w = 0.7
    R = np.array([[np.cos(w), -np.sin(w), 0], [np.sin(w), np.cos(w), 0], [0, 0, 1.0]])[:dim, :dim]
    there = follower_loads(mesh, (x @ R.T - mesh.points).ravel(), p, t)[0].reshape(-1, dim)
    f, L = follower_loads(mesh, u, p, t)
    assert off(there, f.reshape(-1, dim) @ R.T) < 1e-12
    # its tangent
    h = 1e-6
    for _ in range(3):
        v = rng.standard_normal(hp.ndof)
        by_steps = (follower_loads(mesh, u + h * v, p, t)[0] - follower_loads(mesh, u - h * v, p, t)[0]) / (2 * h)
        assert off(L @ v, by_steps) < 1e-7
    # undeformed: the load of the linear calculation
    linear = ElasticModel(mesh, soft, plane="strain", thickness=2.0 if dim == 2 else 1.0).pressure("right", 3.0).cases["load"][0]
    assert off(follower_loads(mesh, 0.0 * u, [(mesh.facet_sets["right"], np.full((len(mesh.facet_sets["right"]), nq), 3.0))], t)[0], linear) < 1e-12


@pytest.mark.xfail(strict=True, reason="missed as registered: the first pair, 1.6e-4 to 1.8e-5, is above 30 a^1.7; the constant of the quadratic convergence grows with "
                   "the bulk over the shear modulus of the rubber (500), which the limit did not know")
def test_nh2_newton_converges_quadratically():
    law, soft = rubber()
    m = ElasticModel(rectangle(8, 4, 8.0, 2.0, "Q9"), soft, plane="strain").fix("left").pressure("top", 0.002, case="p")
    part = PartHistory(m, law, large=True)
    kept = []
    part.hp.advance(1.0, 0.25, lambda t: part._at([RAMP], t), keep="all", watch=lambda t, r: kept.append(r.record.residuals), start="tangent")
    for r in kept:
        fast = [(a, b) for a, b in zip(r, r[1:], strict=False) if 1e-6 < a < 1e-2]
        print([f"{v:.1e}" for v in r])
        assert len(r) <= 8 and all(b < 30.0 * a ** 1.7 for a, b in fast), r


@pytest.mark.parametrize("what", ["rubber in the plane", "metal in space"])
def test_nh2_the_tangent_of_a_step(what):
    """Added after the first run: residual and tangent of a whole step with pressure, springs and a tie, by central differences."""
    from toporlogy.fem.mesh.history import _StepProblem, _Through
    from toporlogy.solvers.diagnostics import StepCost
    if what == "rubber in the plane":
        law, soft = rubber()
        m = ElasticModel(perturb(rectangle(4, 3, 8.0, 2.0, "Q9"), 0.1, seed=1), soft, plane="strain").fix("left").springs("right", 0.1, 0.05).pressure("top", 0.05, case="p")
        size = 0.05
    else:
        law = FiniteJ2Hencky(K, G, 240.0, 2000.0)
        m = ElasticModel(perturb(box(3, 2, 2, 6.0, 2.0, 2.0, "H8"), 0.1, seed=1), STEEL).fix("left").pressure("top", 30.0, case="p")
        size = 0.01
    part = PartHistory(m, law, large=True)
    now = part._at([RAMP], 1.0)
    prob = _StepProblem(part.hp, TimeStep(0.0, 1.0), now["f_ext"], _Through(*now["conditions"]), False, StepCost(), 1e-10, now["followers"], None)
    rng = np.random.default_rng(3)
    z = size * np.sin(m.mesh.points[:, 0])[:, None] * np.ones((1, m.dim)) + 0.02 * size * rng.standard_normal((m.mesh.n_nodes, m.dim))
    z = z.ravel()[part.reduction.masters]
    A = prob.on.block(prob.assemble(prob.linearize(z)))
    for _ in range(3):
        v, h = rng.standard_normal(len(z)), 1e-6
        by_steps = (prob.linearize(z + h * v).residual - prob.linearize(z - h * v).residual) / (2 * h)
        print(what, off(A @ v, by_steps))
        assert off(A @ v, by_steps) < 1e-6


# ------------------------------------------------------------------------------------------------------ NH3
@pytest.mark.parametrize("plane", ["stress", "strain"])
def test_nh3_conditions_and_selected_displacements(plane):
    mesh = perturb(rectangle(8, 4, 60.0, 20.0, "T6"), 0.1, seed=1)
    law = Chaboche(K, G, 200.0, [2e4, 5e3], [100.0, 10.0], 50.0, 10.0)
    m = ElasticModel(mesh, STEEL, plane=plane).fix("left").fix("right", "y", 0.0).fix("right", "x", 0.12, case="pull").traction("top", [0.0, 5.0], case="side")
    course = {"pull": UP_AND_DOWN, "side": Course([0, 1, 2], [0, 1, 1])}
    s = PartHistory(m, law).run(course, 0.125, {"loaded": 1.0, "end": 2.0})
    hp = HistoryProblem(mesh, PlaneStress(law) if plane == "stress" else law, plane=plane, on_outside="ignore")
    left, right = 2 * mesh.node_sets["left"], 2 * mesh.node_sets["right"]
    dofs = np.concatenate([left, left + 1, right, right + 1])
    f = m.problem.traction(mesh.facet_sets["top"], [0.0, 5.0])
    path = hp.advance(2.0, 0.125, lambda t: (min(t, 1.0) * f, (dofs, np.where(np.isin(dofs, right), 0.12 * course["pull"](t), 0.0))))
    r = path.results[-1]
    stress = s.full_stress("end")
    stress = stress if plane == "stress" else stress[..., [0, 1, 3]]
    print(plane, off(s.U[:, 1], r.u), off(stress, r.stress), len(s.log), len(path.times), s.log[-1]["plastic strain"])
    assert path.ok and off(s.U[:, 1], r.u) < 1e-9 and off(stress, r.stress) < 1e-9 and s.log[-1]["plastic strain"] > 1e-3
    assert s.reaction("right (2)", "end")[0][0] == pytest.approx(r.reactions[np.isin(dofs, right)].sum(), rel=1e-8)
    assert s.reaction("right", "end")[0][1] == pytest.approx(r.reactions[np.isin(dofs, right + 1)].sum(), rel=1e-8)


# ------------------------------------------------------------------------------------------------------ NH4
@pytest.mark.parametrize(("element", "plane"), [("T6", "stress"), ("Q4", "stress"), ("Q9", "axisymmetric"), ("T10", ""), ("H8", "")])
@pytest.mark.parametrize("law", ["linear", "Voce"])
def test_nh4_a_bar_pulled_and_pushed(element, plane, law):
    """Turning points between the steps: 0.3 fits neither 1 nor 2.5. ε = σ/E + ε_p and the lateral strain -ν σ/E - ε_p/2."""
    L, sy, H = 30.0, 240.0, 2000.0
    m = PhysicalJ2(K, G, sy, H) if law == "linear" else PhysicalJ2(K, G, sy, 500.0, 400.0, 30.0)
    if plane == "axisymmetric":
        part = ElasticModel(rectangle(3, 4, 10.0, L, element), STEEL, plane=plane).fix("bottom", "y").traction("top", [0.0, 1.0], case="s")
    elif plane:
        part = ElasticModel(rectangle(4, 2, L, 10.0, element), STEEL, plane=plane).roller("left").roller("bottom").traction("right", [1.0, 0.0], case="s")
    else:
        part = ElasticModel(box(3, 2, 2, L, 10.0, 10.0, element), STEEL).roller("left").roller("bottom").roller("back").traction("right", [1.0, 0.0, 0.0], case="s")
    turns = {0.0: 0.0, 1.0: 300.0, 2.5: -330.0, 4.0: 0.0}
    s = PartHistory(part, m).run({"s": Course(list(turns), list(turns.values()))}, 0.3, {"pulled": 1.0, "pushed": 2.5, "end": 4.0})
    p, axial = 0.0, 0.0
    for name, sig in (("pulled", 300.0), ("pushed", -330.0), ("end", 0.0)):
        if abs(sig) > float(m.kappa(np.array(p))):
            new = brentq(lambda q, sig=sig: float(m.kappa(np.array(q))) - abs(sig), p, 1.0, xtol=1e-16)
            axial, p = axial + math.copysign(new - p, sig), new
        u, x = s.displacement(name), part.mesh.points
        along, across = (1, 0) if plane == "axisymmetric" else (0, 1)
        assert off(u[:, along], (sig / E + axial) * x[:, along]) < 1e-8, name
        assert off(u[:, across], (-NU * sig / E - axial / 2) * x[:, across]) < 1e-8, name
        assert off(s.plastic_strain(name), np.full((part.mesh.n_cells, s.part.hp.nq), p)) < 1e-8, name
    times = [q["t"] for q in s.log]
    assert {1.0, 2.5, 4.0} <= set(times) and max(np.diff(times)) < 0.3 + 1e-12


@pytest.mark.parametrize("element", ["Q9", "T6"])
def test_nh4_bending_and_springback(element):
    """Ideal plasticity: M/M_e = 3/2 - (y_e/c)²/2 at the curvature κ, straightened by M/(E I) when released."""
    L, c, sy = 20.0, 5.0, 240.0
    bend = 3.0 * sy / (E * c)                                                                           # three times the elastic limit
    y_e, inertia = sy / (E * bend), 2.0 * c ** 3 / 3.0
    M = sy * (c ** 2 - y_e ** 2 / 3.0)
    left = bend - M / (E * inertia)
    mesh = rectangle(4, 12, L, 2 * c, element, (0.0, -c))
    m = ElasticModel(mesh, STEEL).fix("left", "x").fix("right", "x", lambda x: -L * x[:, 1:2], case="bend")
    m.fix(np.array([int(np.argmin(np.linalg.norm(mesh.points, axis=1)))]), "y")
    s = PartHistory(m, PhysicalJ2(K, G, sy)).run({"bend": Course([0, 1, 2], [0, bend, left])}, 0.05, {"bent": 1.0, "released": 2.0})
    x = m.problem.geom.x
    moment = [float(s.reaction("right", k)[1][0]) for k in ("bent", "released")]
    fibre = -np.clip(E * bend * x[..., 1], -sy, sy)
    rest = fibre + M * x[..., 1] / inertia
    a, b = s.stress("bent")[..., 0], s.stress("released")[..., 0]
    print(element, "M", moment[0] / M - 1, "after release", moment[1] / M, "stress", np.abs(a - fibre).max() / sy, np.abs(b - rest).max() / sy, "largest left", np.abs(rest).max() / sy)
    assert abs(abs(moment[0]) / M - 1) < 5e-3 and abs(moment[1]) / M < 5e-3
    assert np.abs(a - fibre).max() < 0.01 * sy and np.abs(b - rest).max() < 0.01 * sy


def tube(element, n, law, course, plane="axisymmetric", a=10.0, b=20.0, **how):
    mesh = rectangle(n, 1, b - a, 1.0, element, (a, 0.0))
    m = ElasticModel(mesh, STEEL, plane=plane).fix("bottom", "y").fix("top", "y").pressure("left", 1.0, case="p")
    return m, PartHistory(m, law).run({"p": course}, **how)


@pytest.mark.parametrize(("element", "n"), [("Q9", 8), ("T6", 12)])
def test_nh4_the_limit_load_of_a_tube(element, n):
    """No equilibrium above p = 2/√3 σ_y ln(b/a), whatever ν is; and NH9: the history ends there."""
    sy = 240.0
    limit = 2.0 / math.sqrt(3.0) * sy * math.log(2.0)
    m, s = tube(element, n, PhysicalJ2(K, G, sy), Course([0, 1], [0, 1.2 * limit]), step=0.05, report={"early": 0.5, "end": 1.0}, smallest=1e-4)
    last = s.log[-1]["t"] * 1.2
    print(element, "last load over the limit load", last, s.stopped[:90], s.names)
    assert 0.99 < last < 1.01
    assert s.stopped and list(s.states)[0] == "early" and "end" not in s.names and len(s.names) == 2 and s.names[1].startswith("last state")
    assert [f.code for f in check_history(s) if f.level == "error"] == ["history"]


# ------------------------------------------------------------------------------------------------------ NH5
def test_nh5_heated_and_cooled_between_two_walls():
    """σ_y/E = e: heated to 2.3 e the bar has flowed 1.3 e in compression; cooled down it flows 0.3 e in tension and keeps +σ_y."""
    sy = 240.0
    e, T = sy / E, 2.3 * sy / (E * STEEL.alpha)
    for model in (ElasticModel(rectangle(4, 2, 30.0, 10.0, "T6"), STEEL, thickness=2.0).roller("left").roller("right").roller("bottom"),
                  ElasticModel(box(3, 2, 2, 30.0, 10.0, 2.0, "H8"), STEEL).roller("left").roller("right").roller("bottom").roller("back")):
        model.temperature(T, case="hot")
        out = []
        for step in (0.1, 0.05, 0.025):
            s = PartHistory(model, PhysicalJ2(K, G, sy)).run({"hot": UP_AND_DOWN}, step, {"hot": 1.0, "cold": 2.0})
            for name, sig, p in (("hot", -sy, 1.3 * e), ("cold", sy, 1.6 * e)):
                assert off(s.stress(name)[..., 0], np.full(s.stress(name).shape[:2], sig)) < 1e-8 and np.abs(s.stress(name)[..., 1:]).max() < 1e-8 * sy
                assert off(s.plastic_strain(name), np.full(s.stress(name).shape[:2], p)) < 1e-8
            w, V = s.state("cold").work, 30.0 * 10.0 * 2.0
            assert w["stored"] == pytest.approx(0.5 * sy * e * V, rel=1e-8) and w["dissipated"] == pytest.approx(1.6 * sy * e * V, rel=1e-8) and abs(w["loads"]) + abs(w["supports"]) < 1e-8 * sy * e * V
            out.append(s.imbalance("cold"))
        print("energies differ by", out)
        assert out[2] < 0.01 and out[2] < 0.5 * out[0]


# ------------------------------------------------------------------------------------------------------ NH6
def elastica(load):
    """(across, along) displacement of the tip over L for P L²/(E I) = load; elliptic integrals."""
    def angle(k):
        t = math.asin(1.0 / (k * math.sqrt(2.0)))
        return ellipk(k * k) - ellipkinc(t, k * k) - math.sqrt(load)
    k = brentq(angle, math.sqrt(0.5) + 1e-12, 1.0 - 1e-12, xtol=1e-15)
    t, tip = math.asin(1.0 / (k * math.sqrt(2.0))), math.asin(2.0 * k * k - 1.0)
    return 1.0 - 2.0 * (ellipe(k * k) - ellipeinc(t, k * k)) / math.sqrt(load), 1.0 - math.sqrt(2.0 * math.sin(tip) / load)


def test_nh6_the_elastica_two_ways():
    """The reference itself: the integrals against the differential equation θ'' = -load cos θ."""
    for load in (1.0, 5.0, 10.0):
        def end(m0, load=load):
            return solve_ivp(lambda s, y: [y[1], -load * math.cos(y[0]), math.cos(y[0]), math.sin(y[0])], (0, 1), [0.0, m0, 0, 0], rtol=1e-12, atol=1e-13).y[:, -1]
        y = end(brentq(lambda m0: end(m0)[1], 0.1, load, xtol=1e-13))
        assert (y[3], 1.0 - y[2]) == pytest.approx(elastica(load), abs=1e-9)


@pytest.mark.parametrize("element", ["Q9", "T6"])
def test_nh6_a_cantilever_that_bends_far(element):
    L, h, b = 100.0, 1.0, 3.0
    inertia = b * h ** 3 / 12.0
    mesh = rectangle(50, 1, L, h, element)
    m = ElasticModel(mesh, Elastic(E, 0.0), thickness=b).fix("left").traction("right", [0.0, 10.0 * E * inertia / (L ** 2 * h * b)], case="P")
    s = PartHistory(m, large=True).run({"P": RAMP}, 0.1, {"2": 0.2, "5": 0.5, "10": 1.0})
    tip = int(np.argmin(np.linalg.norm(mesh.points - [L, 0.5 * h], axis=1)))
    for name in ("2", "5", "10"):
        u = s.displacement(name)[tip] / L
        ref = elastica(float(name))
        print(element, name, u, ref, [abs(u[1] - ref[0]), abs(-u[0] - ref[1])])
        assert abs(u[1] - ref[0]) < 5e-3 and abs(-u[0] - ref[1]) < 5e-3
        b0 = s.balance(name)
        assert max(b0["force error"], b0["moment error"]) < 1e-8
        # the moment at the wall belongs to the lever of the bent beam
        M = s.reaction("left", name, about=[0.0, 0.5 * h])[1][0]
        assert abs(M) == pytest.approx(float(name) * E * inertia / L ** 2 * L * (1 + u[0]), rel=1e-3)


@pytest.mark.parametrize("element", ["Q9", "T6"])
def test_nh6_a_rubber_tube_blown_up(element):
    """Incompressible Mooney-Rivlin in plane strain: p = μ [ln(λ_a/λ_b) + (λ_b⁻² - λ_a⁻²)/2]. κ = 1 000 μ here."""
    A, B, C10, C01 = 1.0, 2.0, 0.4, 0.1
    mu, stretch = 2 * (C10 + C01), 1.5
    law, soft = rubber(C10, C01, 1000.0 * mu)
    c = A * A * (stretch ** 2 - 1.0)
    outer = math.sqrt(B * B + c) / B
    p = mu * (math.log(stretch / outer) + 0.5 * (outer ** -2 - stretch ** -2))
    mesh = rectangle(6, 8, B - A, math.pi / 2, element)
    r, w = mesh.points[:, 0] + A, mesh.points[:, 1]
    m = ElasticModel(replace(mesh, points=np.column_stack([r * np.cos(w), r * np.sin(w)])), soft, plane="strain").roller("bottom").roller("top").pressure("left", p, case="p")
    s = PartHistory(m, law, large=True).run({"p": RAMP}, 0.1, {"end": 1.0})
    u = np.linalg.norm(m.mesh.points + s.displacement("end"), axis=1)
    inside, out = u[m.mesh.node_sets["left"]] / A, u[m.mesh.node_sets["right"]] / B
    dead = PartHistory(m, law, large=True)                                                        # and with a pressure that keeps its direction
    dead.dead[:, 0] += m.cases["p"][0]
    dead.pressures = []
    d = dead.run({"p": RAMP}, 0.1, {"end": 1.0})
    wrong = (np.linalg.norm(m.mesh.points + d.displacement(d.names[-1]), axis=1)[m.mesh.node_sets["left"]] / A).mean()
    print(element, "stretch inside", inside.mean(), np.ptp(inside), "outside", out.mean() / outer - 1, "dead load", wrong, d.stopped[:60])
    assert abs(inside.mean() / stretch - 1) < 0.01 and np.ptp(inside) < 0.005 and abs(out.mean() / outer - 1) < 0.01
    assert abs(wrong / stretch - 1) > 0.05


@pytest.mark.parametrize("element", ["T10", "H8"])
def test_nh6_a_rubber_block_under_pressure(element):
    """Free sides: the true stress is -p, and the stretches follow from the law."""
    C10, kappa, p = 0.5, 20.0, 1.0
    law, soft = rubber(C10, 0.0, kappa)
    m = ElasticModel(perturb(box(2, 2, 2, 10.0, 8.0, 6.0, element), 0.1, seed=1), soft).roller("left").roller("bottom").roller("back").pressure("right", p, case="p")
    s = PartHistory(m, law, large=True).run({"p": RAMP}, 0.25, {"end": 1.0})

    def stress(q):
        a, t = q
        J, first = a * t * t, (a * a + 2 * t * t) * (a * t * t) ** (-2 / 3)
        dev = [2 * C10 / J * (v * v * J ** (-2 / 3) - first / 3) for v in (a, t)]
        return dev[0] + kappa * math.log(J) / J + p, dev[1] + kappa * math.log(J) / J
    a, t = fsolve(stress, (0.7, 1.2), xtol=1e-14)
    X = m.mesh.points
    assert off(s.displacement("end"), X * [a - 1, t - 1, t - 1]) < 1e-8
    assert off(s.stress("end"), np.broadcast_to([-p, 0, 0, 0, 0, 0], s.stress("end").shape)) < 1e-8
    assert s.reaction("left", "end")[0][0] == pytest.approx(p * 48.0 * t * t, rel=1e-8) and a < 0.8


# ------------------------------------------------------------------------------------------------------ NH7
needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]


@pytest.mark.parametrize("element", [pytest.param(e, marks=needs) for e in ("T10", "T4", "T6", "T3")])
def test_nh7_plasticity_in_calculix(element, tmp_path):
    """Loaded to about 1 % plastic strain and released, ten equal steps each way. Linear cells are stiffer and get three times the load."""
    F = 20.0 if element in ("T10", "T6") else 60.0
    if element in ("T10", "T4"):
        m = ElasticModel(perturb(box(6, 2, 2, 60.0, 20.0, 20.0, element), 0.1, seed=3), STEEL).fix("left").traction("right", [0.0, -F, 0.3 * F], case="F").pressure("top", 5.0, case="F")
    else:
        m = ElasticModel(perturb(rectangle(12, 4, 60.0, 20.0, element), 0.1, seed=3), STEEL, plane="strain").fix("left").traction("right", [0.0, -F], case="F").pressure("top", 5.0, case="F")
    s = PartHistory(m, PhysicalJ2(K, G, 240.0, 2000.0)).run({"F": UP_AND_DOWN}, 0.1, {"loaded": 1.0, "released": 2.0})
    there = run_history(m, tmp_path, "F", [1.0, 0.0], 10, plastic=[(240.0, 0.0), (2240.0, 1.0)])
    for k, name in enumerate(s.names):
        r = beside(s, name, there[k])
        print(element, name, {a: f"{v:.1e}" for a, v in r.items()}, "plastic strain", s.log[-1]["plastic strain"])
        assert max(r.values()) < 1e-5, r
    assert s.log[-1]["plastic strain"] > 0.005


@pytest.mark.parametrize("element", [pytest.param(e, marks=needs) for e in ("T10", "T6")])
def test_nh7_large_displacements_in_calculix(element, tmp_path):
    """Elastic, S = D E in both; a force that keeps its direction and a pressure that turns with the face."""
    if element == "T10":
        m = ElasticModel(box(10, 1, 2, 100.0, 5.0, 10.0, element), STEEL).fix("left").traction("right", [0.0, 0.0, 120.0], case="F").pressure("top", 1.0, case="F")
    else:
        m = ElasticModel(rectangle(20, 2, 100.0, 5.0, element), STEEL, plane="strain").fix("left").traction("right", [0.0, 60.0], case="F").pressure("top", 1.0, case="F")
    s = PartHistory(m, large=True).run({"F": RAMP}, 0.05, {"end": 1.0})
    r = beside(s, "end", run_history(m, tmp_path, "F", [1.0], 20, large=True)[0])
    print(element, {a: f"{v:.1e}" for a, v in r.items()}, "largest displacement", s.log[-1]["displacement"])
    assert max(r.values()) < 1e-5 and s.log[-1]["displacement"] > 20.0, r


@pytest.mark.parametrize("what", [pytest.param(e, marks=needs) for e in ("rubber", "metal")])
def test_nh7_large_strains_in_calculix(what, tmp_path):
    """Other laws there: the volume energy of the rubber is (J - 1)²/D1, that of the metal is neo-Hookean. Both differ in the second
    order of a small elastic strain. The limit is the 2 % of the plan."""
    n = 20
    if what == "rubber":
        C10, C01, kappa = 0.4, 0.1, 50.0
        law, soft = rubber(C10, C01, kappa)
        m = ElasticModel(box(6, 2, 2, 30.0, 10.0, 10.0, "T10"), soft).fix("left").traction("right", [0.3, 0.1, 0.0], case="F").pressure("top", 0.02, case="F")
        cards = {"hyper": f"*HYPERELASTIC, MOONEY-RIVLIN\n{C10}, {C01}, {2 / kappa}"}
    else:
        law, n = FiniteJ2Hencky(K, G, 240.0, 2000.0), 80
        m = ElasticModel(box(6, 2, 2, 30.0, 10.0, 10.0, "T10"), STEEL).fix("left").traction("right", [0.0, 46.0, 0.0], case="F").pressure("top", 5.0, case="F")
        cards = {"plastic": [(240.0, 0.0), (2240.0, 1.0)]}
    s = PartHistory(m, law, large=True).run({"F": RAMP}, 1.0 / n, {"end": 1.0})
    r = beside(s, "end", run_history(m, tmp_path, "F", [1.0], n, large=True, **cards)[0])
    print(what, {a: f"{v:.1e}" for a, v in r.items()}, "largest displacement", s.log[-1]["displacement"], s.log[-1]["plastic strain"])
    assert max(r["displacement"], r["force"]) < 0.02 and r["stress"] < 0.05, r
    assert what == "rubber" or s.log[-1]["plastic strain"] > 0.05


@pytest.mark.parametrize("n", [pytest.param(16, marks=needs)])
def test_nh7_a_tube_in_calculix(n, tmp_path):
    """Autofrettage: other integration points around the axis, so that only converged numbers agree."""
    law, course = PhysicalJ2(K, G, 240.0, 2000.0), Course([0, 1, 2], [0, 170.0, 0])
    m, s = tube("T6", n, law, course, step=0.1, report={"pressed": 1.0, "released": 2.0})
    there = run_history(m, tmp_path, "p", [170.0, 0.0], 10, plastic=[(240.0, 0.0), (2240.0, 1.0)])
    inner = np.flatnonzero(m.mesh.cell_centroids()[:, 0] < 10.0 + 1.5 * 10.0 / n)
    for k, name in enumerate(s.names):
        u, v = s.displacement(name)[:, 0], there[k]["displacement"][:, 0]
        a, b = s.full_stress(name).mean(axis=1)[inner, 2], there[k]["stress"][inner, 2]
        print(name, "radial displacement", off(u, v), "hoop stress inside", a.mean(), b.mean())
        assert off(u, v) < 0.01 and abs(a.mean() / b.mean() - 1) < 0.01


# ------------------------------------------------------------------------------------------------------ NH8
def slope(steps, values):
    return -float(np.polyfit(np.log(steps), np.log(values), 1)[0])


def test_nh8_work_energy_and_steps():
    mesh = rectangle(12, 4, 60.0, 20.0, "T6")
    n = np.array([8, 16, 32, 64])
    m = ElasticModel(mesh, STEEL).fix("left").traction("right", [0.0, -60.0], case="F")
    law, soft = rubber(kappa=50.0)
    r = ElasticModel(mesh, soft, plane="strain").fix("left").traction("right", [0.0, -0.03], case="F").pressure("top", 0.002, case="F")
    left, tip = {"metal": [], "rubber": []}, []
    for k in n.tolist():
        s = PartHistory(m, PhysicalJ2(K, G, 240.0, 2000.0)).run({"F": UP_AND_DOWN}, 1.0 / k, {"loaded": 1.0, "released": 2.0})
        w = s.state("released").work
        left["metal"].append(s.imbalance("released"))
        tip.append(s.log[-1]["displacement"])
        assert w["dissipated"] > 0.0 and w["stored"] > 0.0 and w["loads"] == pytest.approx(w["stored"] + w["dissipated"], rel=2 * left["metal"][-1] * max(abs(q["loads"]) for q in s.log) / w["loads"])
        left["rubber"].append(PartHistory(r, law, large=True).run({"F": RAMP}, 1.0 / k, {"end": 1.0}).imbalance("end"))
    orders = {k: slope(n, v) for k, v in left.items()}
    print("imbalance", left, "orders", orders, "displacement left", tip)
    assert left["metal"][-1] < 0.02 and orders["metal"] > 0.8
    assert left["rubber"][-1] < 1e-3 and orders["rubber"] > 1.8
    d = np.abs(np.diff(tip))
    assert d[2] < d[1] < d[0] and d[2] < 0.01 * tip[-1]


# ------------------------------------------------------------------------------------------------------ NH9
def test_nh9_the_first_step():
    """A load that is there at once and cannot be carried: there is no state to report."""
    with pytest.raises(ModelError, match="does not get beyond t = 0"):
        tube("Q9", 4, PhysicalJ2(K, G, 240.0), Course([0], [400.0]), step=0.5, report={"end": 1.0}, smallest=0.1)


# ------------------------------------------------------------------------------------------------------ NH10
def test_nh10_a_column_beyond_its_critical_load():
    L, h = 100.0, 2.0
    critical = math.pi ** 2 * E * h ** 3 / 12.0 / (4.0 * L ** 2) / h                             # as a pressure on the end
    m = ElasticModel(rectangle(40, 1, L, h, "Q9"), Elastic(E, 0.0)).fix("left").traction("right", [-1.0, 0.0], case="P")
    s = PartHistory(m, large=True).run({"P": Course([0, 1], [0, 1.1 * critical])}, 0.25, {"below": 0.98 / 1.1, "above": 1.02 / 1.1, "end": 1.0})
    print([(k, s.state(k).negative) for k in s.names], s.log[-1]["displacement"])
    assert [s.state(k).negative for k in s.names] == [0, 1, 1]
    assert [f.text.split(":")[0] for f in check_history(s) if f.code == "unstable"] == ["'above'", "'end'"]


# ------------------------------------------------------------------------------------------------------ NH11
@pytest.mark.parametrize("large", [False, True])
def test_nh11_a_history_in_two_halves(large, tmp_path):
    def part(sy=240.0):
        m = ElasticModel(rectangle(8, 3, 60.0, 20.0, "T6"), STEEL, plane="strain").fix("left").traction("right", [0.0, -50.0], case="F").pressure("top", 5.0, case="p")
        if not large:
            m.temperature(lambda x: x[:, 0], case="p")
        return PartHistory(m, (FiniteJ2Hencky if large else PhysicalJ2)(K, G, sy, 2000.0), large)
    course = {"F": UP_AND_DOWN, "p": RAMP}
    whole = part().run(course, 0.125, {"loaded": 1.0, "end": 2.0})
    first = part()
    first.run(course, 0.125, {"loaded": 1.0})
    np.savez(tmp_path / "state.npz", **first.checkpoint())
    with np.load(tmp_path / "state.npz") as f:
        second = part().restore(dict(f))
        with pytest.raises(ModelError, match="state of another part"):
            part(sy=250.0).restore(dict(f))
    assert second.t == 1.0
    s = second.run(course, 0.125, {"end": 2.0})
    assert np.array_equal(s.U[:, 0], whole.U[:, 1]) and s.state("end").digest == whole.state("end").digest
    assert all(s.state("end").work[k] == whole.state("end").work[k] for k in ("loads", "supports", "expansion", "stored", "dissipated"))
    with pytest.raises(ModelError, match="come after the present one"):
        second.run(course, 0.125, {"end": 2.0})
    again = second.reset().run(course, 0.125, {"loaded": 1.0, "end": 2.0})
    assert np.array_equal(again.U, whole.U) and again.digests() == whole.digests() and len(set(whole.digests().values())) == 2


# ------------------------------------------------------------------------------------------------------ NH12
def test_nh12_refusals():
    square, cube = rectangle(2, 2, 2.0, 2.0, "T6"), box(2, 2, 2, 2.0, 2.0, 2.0, "T10")
    j2, far = PhysicalJ2(K, G, 240.0), FiniteJ2Hencky(K, G, 240.0)
    law, soft = rubber()

    def plain(mesh=square, material=STEEL, **how):
        return ElasticModel(mesh, material, **how).fix("left").pressure("right", 1.0)
    round_ = rectangle(4, 4, 1.0, 1.0, "T6")
    round_ = replace(round_, points=np.column_stack([(1 + round_.points[:, 0]) * np.cos(round_.points[:, 1]), (1 + round_.points[:, 0]) * np.sin(round_.points[:, 1])]))
    for make, words in (
            (lambda: PartHistory(plain(), far), "is a law of finite strain"),
            (lambda: PartHistory(plain(), j2, large=True), "is a law of small strain"),
            (lambda: PartHistory(plain(material=Elastic(200e3, 0.3)), j2), "the law has E = 210000"),
            (lambda: PartHistory(plain(material=soft), rubber(0.5)[0], large=True), "the law has E"),
            (lambda: PartHistory(plain(plane="axisymmetric"), large=True), "body of revolution"),
            (lambda: PartHistory(plain(cube).remote("p", "top"), large=True), "reference point 'p' holds for small rotations"),
            (lambda: PartHistory(plain().spin(5.0), large=True), "moves outwards"),
            (lambda: PartHistory(ElasticModel(round_, STEEL).roller("left").pressure("right", 1.0), large=True), "roller on a curved face"),
            (lambda: PartHistory(plain(material=Elastic(D=np.eye(3))), large=True), "how the thickness changes"),
            (lambda: PartHistory(plain(material=Elastic(D=np.eye(3)), plane="strain")), "across the plane"),
            (lambda: PartHistory(plain()).run({"load": 1.0, "other": 1.0}, 0.1, {"end": 1.0}), "no load case 'other'"),
            (lambda: PartHistory(plain()).run({}, 0.1, {"end": 1.0}), "'load' has no course"),
            (lambda: PartHistory(plain()).run({"load": 1.0}, 0.0, {"end": 1.0}), "steps > 0"),
            (lambda: PartHistory(plain()).run({"load": 1.0}, 0.1, {}), "times to report"),
            (lambda: Course([0, 1], [0]), "as many factors as times"), (lambda: Course([0, 0], [0, 1]), "grow from 0"), (lambda: Course([-1, 0], [0, 1]), "grow from 0"),
            (lambda: PartHistory(plain()).run({"load": RAMP}, 0.5, {"end": 1.0}).combined({"x": {"end": 2.0}}), "do not add up"),
            (lambda: section_forces(PartHistory(plain(), large=True).run({"load": RAMP}, 0.5, {"end": 1.0}), [0.7, 1.0], "x"), "before the deformation"),
            (lambda: linearized(PartHistory(plain(), large=True).run({"load": RAMP}, 0.5, {"end": 1.0}), [0.7, 0.0], [0.7, 2.0]), "before the deformation")):
        with pytest.raises(ModelError, match=words):
            make()
    for bad, words in (({"followers": [(square.facet_sets["left"], np.ones((2, 4)))]}, "faces do not turn"), ({"conditions": (None, None, None), "prescribed": ([0], [0.0])}, "belong into the conditions")):
        with pytest.raises(ValueError, match=words):
            HistoryProblem(square, j2).step(TimeStep(0.0, 1.0), **bad)
    for wrong in ((8, 3), (24,), (24, 1)):                                    # 8 cells with 3 points; (8, 3) went through
        with pytest.raises(ValueError, match="free strains of 24 points"):
            HistoryProblem(square, law).step(TimeStep(0.0, 1.0), free_strain=np.zeros(wrong))
    # a roller on flat faces that meet, a tie and a cyclic face hold for large displacements
    PartHistory(ElasticModel(square, STEEL).roller(np.concatenate([square.facet_sets["left"], square.facet_sets["bottom"]])).pressure("right", 1.0), large=True)


# ------------------------------------------------------------------------------------------------------ NH13
BAR = """
name: bar
units: {length: mm, force: N}
part: {type: rectangle, size: [60, 20], cells: [6, 4]}
thickness: 2
material: {E: 210 GPa, nu: 0.3, yield: 240 MPa, law: {type: j2, hardening: 2 GPa}}
supports: [{type: roller, where: left, name: wall}, {type: fixed, where: {x: 0, y: 0}, components: y, name: pin}]
loads: {pull: [{type: traction, where: right, value: [1 MPa, 0]}], up: [{type: traction, where: top, value: [0, 1 MPa]}]}
history:
  loads: {pull: {table: [[0, 0], [1, 280], [2, 0]]}, up: {table: [[0, 0]]}}
  step: 0.1
  report: {loaded: 1, unloaded: 2}
results: [{strain: plastic}, {strain: plastic, take: min, at: [60, 20], name: corner}, {reaction: wall}, {displacement: x, where: right, take: mean}, {section: [31, 10], normal: x}]
limits: [{strain: plastic, upper: 0.03}, {stress: von_mises, upper: 200 MPa, cases: [unloaded]}, {strain: plastic, upper: 0.01, safety: 1.5}]
"""


def test_nh13_a_file(tmp_path, capsys):
    (tmp_path / "bar.yaml").write_text(BAR)
    assert main(["analyse", str(tmp_path / "bar.yaml"), "--out", str(tmp_path / "out")]) == 1                                         # the last limit fails
    said = capsys.readouterr().out
    r = json.loads((tmp_path / "out" / "results.json").read_text())
    assert set(r["cases"]) == {"loaded", "unloaded"} and [v["verdict"] for v in r["limits"]] == ["PASS", "PASS", "FAIL"]
    p = 40.0 / 2000.0
    got = {q["name"]: q["cases"] for q in r["results"]}
    assert got["max equivalent plastic strain"]["unloaded"]["value"] == pytest.approx(p, rel=1e-8) and got["corner"]["loaded"]["value"] == pytest.approx(p, rel=1e-8)
    assert got["reaction of wall"]["loaded"]["value"] == pytest.approx([-280.0 * 40.0, 0.0], abs=1e-6)
    assert got["mean displacement x at right"]["unloaded"]["value"] == pytest.approx(60.0 * p, rel=1e-8)
    assert got["cut at (31, 10)"]["loaded"]["value"] == pytest.approx([280.0 * 40.0, 0.0, 0.0], abs=1e-6)
    h = r["history"]
    assert h["steps"] == 20 and h["stopped"] is None and h["times"] == {"loaded": 1.0, "unloaded": 2.0} and h["log"][9]["t"] == 1.0
    assert r["cases"]["unloaded"]["energy error"] == 0.0 and r["cases"]["unloaded"]["work"]["dissipated"] == pytest.approx(240.0 * p * 2400.0 * 1.0, rel=0.1)
    rows = list(csv.reader((tmp_path / "out" / "history.csv").open()))
    assert len(rows) == 21 and {len(v) for v in rows} == {13 + 3 * 2} and rows[0][0] == "time" and float(rows[10][5]) == pytest.approx(h["log"][9]["displacement"])
    page = (tmp_path / "out" / "report.html").read_text()
    assert "Load history" in page and "All 20 steps" in page and "yield = 240, hardening = 2000" in page and "Linear elastic material" not in page
    assert "history: 20 steps" in said
    # the same as the calls in Python, and digests that know the course
    a = read_analysis(yaml.safe_load(BAR))
    s = a.part_history(a.setup(a.mesher())).run(a.courses(), 0.1, {"loaded": 1.0, "unloaded": 2.0})
    assert s.digests() == r["digests"]["cases"] and np.linalg.norm(s.displacement("loaded"), axis=1).max() == r["cases"]["loaded"]["largest displacement"]
    raw = yaml.safe_load(BAR)
    raw["history"]["loads"]["pull"]["table"][1][1] = 281
    assert set(run_analysis(read_analysis(raw)).summary["digests"]["cases"].values()).isdisjoint(s.digests().values())
    assert main(["analyse", str(tmp_path / "bar.yaml"), "--check"]) == 0 and "history: 2 time(s) to report, up to t = 2" in capsys.readouterr().out


def test_nh13_a_file_that_does_not_get_to_its_end(tmp_path, capsys):
    raw = yaml.safe_load(BAR)
    raw["material"]["law"]["hardening"] = 0
    raw["history"] |= {"report": {"early": 0.5, "loaded": 1, "unloaded": 2}, "smallest": 0.01}
    raw["limits"] = [{"strain": "plastic", "upper": 0.03}, {"stress": "von_mises", "upper": 200, "cases": ["unloaded"]}, {"stress": "von_mises", "upper": 100}]
    (tmp_path / "bar.yaml").write_text(yaml.safe_dump(raw))
    assert main(["analyse", str(tmp_path / "bar.yaml"), "--out", str(tmp_path / "out")]) == 1
    said = capsys.readouterr().out
    r = json.loads((tmp_path / "out" / "results.json").read_text())
    names = list(r["cases"])
    assert names[0] == "early" and len(names) == 2 and names[1].startswith("last state") and r["cases"][names[1]]["time"] * 280 < 240.0 + 1e-6 < (r["cases"][names[1]]["time"] + 0.02) * 280
    assert [v["verdict"] for v in r["limits"]] == ["UNVERIFIED", "UNVERIFIED", "FAIL"] and r["limits"][1]["value"] is None
    assert "not reached" in said and "before its last time" in said and any(f["code"] == "history" and f["level"] == "error" for f in r["findings"])


def change(raw, path, value):
    out = copy.deepcopy(raw)
    *way, last = path.split(".")
    d = out
    for k in way:
        d = d[int(k)] if isinstance(d, list) else d[k]
    if value is None:
        d.pop(last, None)
    else:
        d[last] = value
    return out


def test_nh13_wrong_files():
    raw = yaml.safe_load(BAR)
    gum = {"type": "mooney_rivlin", "C10": "1 MPa", "kappa": "50 MPa"}
    for edits, place, words in (
            ({"history": None}, "material.law", "needs a section history"), ({"material.yield": None}, "material.yield", "yields from there on"),
            ({"history.report": None}, "history.report", "missing"), ({"history.step": 0}, "history.step", "above 0"), ({"history.loads.up": None}, "history.loads.up", "course for this load case"),
            ({"history.loads.side": {"ramp": 1}}, "history.loads.side", "no load case"), ({"history.loads.up": {"ramp": 1, "hold": True}}, "history.loads.up", "one of ramp"),
            ({"history.loads.up": {"table": [[0, 0], [0, 1]]}}, "history.loads.up.table", "grow from 0"), ({"history.loads.up": {"table": [[0, 0, 1]]}}, "history.loads.up.table.0", "2 numbers"),
            ({"combinations": {"both": {"pull": 1}}}, "combinations", "do not add up"), ({"modes": 2}, "modes", "unloaded part"), ({"solve": {"method": "iterative"}}, "solve.method", "directly"),
            ({"solve": {"error": 0.1}}, "solve.error", "cannot be refined"), ({"limits.1.cases": ["pull"]}, "limits.1.cases", "no time in history.report"),
            ({"material.law": gum}, "material.law", "history.large"), ({"material.law": gum, "history.large": True}, "material.E", "own stiffness"),
            ({"material.law": {"type": "chaboche", "C": [1e4], "gamma": [100, 2]}}, "material.law", "one number for every backstress"),
            ({"material.law": {"type": "chaboche", "C": [1e4], "gamma": [100]}, "history.large": True}, "material.law", "small strains"),
            ({"material.law": {"type": "j2", "saturation": 300}}, "material.law", "belong together"), ({"material.law": {"type": "barlat"}}, "material.law.type", "unknown law"),
            ({"history.large": True}, "results.4", "not supported with history.large"), ({"history.large": True, "plane": "axisymmetric", "thickness": None}, "plane", "does not go"),
            ({"history.large": True, "points": {"p": {"where": "right"}}}, "points.p", "small rotations"),
            ({"material.law": None}, "limits.0", "needs a section history and a law that yields")):
        bad = raw
        for k, v in edits.items():
            bad = change(bad, k, v)
        with pytest.raises(ConfigError) as e:
            read_analysis(bad)
        assert any(p == place and words in t for p, t in e.value.errors), (edits, e.value.errors)
    with pytest.raises(ConfigError, match="not handed over"):
        crosscheck(raw)
    # what the model refuses is told at its place, too
    with pytest.raises(ConfigError, match="roller on a curved face"):
        far = change(change(change(raw, "history.large", True), "results", []), "part", {"type": "drawing", "outline": {"type": "circle", "centre": [0, 0], "radius": 10, "name": "rim"}})
        far |= {"mesh": {"size": 5}, "supports": [{"type": "roller", "where": "rim"}], "loads": {"pull": [{"type": "gravity", "acceleration": [1, 0]}]}, "limits": []}
        far["material"]["rho"], far["history"]["loads"] = 1e-9, {"pull": {"ramp": 1}}
        run_analysis(read_analysis(far))


@pytest.mark.parametrize("name", ["autofrettage", "rubber_bush"])
def test_nh13_the_examples(name):
    from pathlib import Path
    r = run_analysis(read_analysis(Path(__file__).parents[2] / "examples" / "analysis" / f"{name}.yaml")).summary
    assert r["history"]["stopped"] is None and all(v["verdict"] == "PASS" for v in r["limits"]) and max(c["balance error"] for c in r["cases"].values()) < 1e-8
    assert r["status"] == "ok"
