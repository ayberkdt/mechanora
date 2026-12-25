"""Lay-ups as designs of a Study: strength, stability, vibration (docs/foundations/prereg/SD2_laminate_study.md)."""
from __future__ import annotations

import functools
from typing import Any

import numpy as np
import pytest
import torch
from _laminate_closed_forms import angle_ply, cross_ply
from scipy.optimize import minimize

from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.material import OrthotropicStrength
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh, flat_rectangle, parametric_surface
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import (LaminateModel, LaminatePhysics, LayUp, DesignLayer, PlyMaterial,
                                                    laminate_study)
from toporlogy.optimization.laminate_failure import first_ply_failure
from toporlogy.optimization.laminate_responses import (BucklingRatio, DisplacementRatio, FrequencyRatio,
                                                       InterlaminarIndex, LaminateMass, PlyIndex, ply_constraints)
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import Compliance, EvalContext
from toporlogy.optimization.study import Constraint, Study
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.optimizers.mma import MMA

# IM7/8552: elastic constants and strengths of Camanho et al. 2007 (in situ values left out); S23, density and the
# expansions are round numbers for these tests, no data
STRENGTH = OrthotropicStrength(2326.2, 1200.1, 62.3, 199.8, 92.3, S23=80.0)
CFRP = PlyMaterial(ElasticTensor.orthotropic(171.42e3, 9.08e3, 9.08e3, 5.29e3, 5.29e3, 3.13e3, 0.32, 0.32, 0.45), 1.57e-9,
                   (-5.5e-6, 25.8e-6), STRENGTH, "IM7/8552")


def held(mesh: ShellMesh, where: dict[str, tuple[int, ...]]) -> list[int]:
    return sorted({6 * int(k) + c for name, comps in where.items() for k in mesh.node_sets[name] for c in comps})


def _two_zones() -> tuple[LaminateModel, np.ndarray]:
    """Slightly curved, skew cantilever; an outer zone symmetric and balanced in one angle, an inner one unsymmetric."""
    v = [DesignVariable("a", -90, 90), DesignVariable("b", -90, 90), DesignVariable("ta", 0.1, 1.0),
         DesignVariable("tb", 0.1, 1.0), DesignVariable("tc", 0.1, 1.0)]
    one = LayUp((DesignLayer(CFRP, "a", "ta"), DesignLayer(CFRP, "-a", "ta"), DesignLayer(CFRP, "b", "tb"), DesignLayer(CFRP, 90.0, "tc")), True)
    two = LayUp((DesignLayer(CFRP, "a", "ta"), DesignLayer(CFRP, "b", "tc"), DesignLayer(CFRP, 0.0, 0.3)))
    mesh = parametric_surface(lambda s, t: (300 * s + 50 * t, 200 * t, 20 * np.sin(np.pi * s) * t), 10, 6)
    zone = (mesh.nodes[mesh.facets].mean(axis=1)[:, 0] > 150).astype(int)
    m = LaminateModel(mesh, [one, two], v, held(mesh, {"left": tuple(range(6))}), zone)
    tip = mesh.node_sets["right"]
    return m, np.stack([m.shell.line_load(tip, (-800.0, 300.0, 10.0)), m.shell.line_load(tip, (0, 0, -5.0))], axis=1)


# ------------------------------------------------------------------------------------------------- ST1
@pytest.mark.parametrize("criterion", ["hashin", "tsai_wu"])
def test_st1_ply_index_of_constant_strains_is_that_of_laminate_theory(criterion: str) -> None:
    rng = np.random.default_rng(3)
    mesh = parametric_surface(lambda s, t: (30 * s + 5 * t * s, 20 * t + 3 * s * t, 0 * s), 3, 2)
    for _ in range(5):
        n = int(rng.integers(2, 6))
        lay = LayUp(tuple(DesignLayer(CFRP, float(a), float(t)) for a, t in zip(rng.uniform(-90, 90, n), rng.uniform(0.1, 0.4, n),
                                                                         strict=True)))
        lay = LayUp((*lay.layers, DesignLayer(CFRP, "x", 0.2)))
        model = LaminateModel(mesh, lay, [DesignVariable("x", -90, 90)])
        p = np.array([float(rng.uniform(-90, 90))])
        lam = model.laminates(p)[0]
        N, M, dT0, dT1 = rng.normal(size=3) * 60, rng.normal(size=3) * 8, float(rng.uniform(-100, 50)), float(rng.normal() * 20)
        st = lam.response(N, M, dT0, dT1)
        e = np.concatenate([st.eps0, st.kappa])
        x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
        phx, phy = e[3] * x + 0.5 * e[5] * y, e[4] * y + 0.5 * e[5] * x
        w = -0.5 * (e[3] * x ** 2 + e[4] * y ** 2 + e[5] * x * y)
        u = np.stack([e[0] * x + 0.5 * e[2] * y, e[1] * y + 0.5 * e[2] * x, w, -phy, phx, 0 * x], 1).ravel()
        ctx = EvalContext(None, None, torch.tensor(p), torch.tensor(u[:, None]),                       # type: ignore[arg-type]
                          physics=LaminatePhysics(model, [dT0], [dT1]))
        got = PlyIndex(criterion).per_zone(ctx)[0][0].numpy()                                         # (ne, plies, 2)
        ref = first_ply_failure(lam, STRENGTH, criterion, N, M, dT0, dT1).index
        assert np.abs(got - ref).max() <= 2e-6 * max(1.0, float(ref.max()))


# ------------------------------------------------------------------------------------------------- ST2, ST3 derivatives
def _study(model: LaminateModel, F: np.ndarray, responses: list[Any], **kw: Any) -> Study:
    return laminate_study(model, F, responses[0], [Constraint(r, 1.0) for r in responses[1:]], MMA(), **kw)


def _values(st: Study, x: np.ndarray) -> np.ndarray:
    e = st.evaluate(x, gradients=False)
    return np.concatenate([[e.f0], e.g])


def _differences(st: Study, x: np.ndarray, h: float) -> np.ndarray:
    return np.stack([(8 * (_values(st, x + h * d) - _values(st, x - h * d)) -
                      (_values(st, x + 2 * h * d) - _values(st, x - 2 * h * d))) / (12 * h) for d in np.eye(x.size)], axis=1)


def test_st2_derivatives_of_all_responses() -> None:
    model, F = _two_zones()
    tip = 6 * int(model.shell.mesh.node_sets["right"][0]) + 2
    r = [LaminateMass(), Aggregated(PlyIndex("hashin"), "pnorm", 10.0, name="hashin"),
         Aggregated(PlyIndex("tsai_wu"), "pnorm", 10.0, name="tsai_wu"), Aggregated(InterlaminarIndex(), "pnorm", 10.0),
         FrequencyRatio(5.0, 5), BucklingRatio(1.5, 4), DisplacementRatio([tip], 10.0), Compliance()]
    st = _study(model, F, r, dT0=[-60.0, 20.0], dT1=[0.0, 5.0])
    x = np.array([0.6, 0.8, 0.3, 0.45, 0.6])
    ev = st.evaluate(x)
    G, fd = np.vstack([ev.df0, ev.dg]), _differences(st, x, 1e-4)
    names = ["mass", *(c.key for c in st.constraints)]
    err = {k: float(np.abs(a - b).max() / np.abs(b).max()) for k, a, b in zip(names, G, fd, strict=True)}
    print("ST2", {k: f"{v:.1e}" for k, v in err.items()}, ev.values)
    assert all(v <= (1e-3 if k == "hashin" else 1e-6) for k, v in err.items())


def _square() -> LaminateModel:
    v = [DesignVariable("t0", 0.5, 1.5), DesignVariable("t90", 0.5, 1.5)]
    mesh = flat_rectangle(200.0, 200.0, 8, 8)
    return LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "t0"), DesignLayer(CFRP, 90.0, "t90"))), v,
                         held(mesh, {"left": (1, 2, 3), "right": (1, 2, 3), "bottom": (0, 2, 4), "top": (0, 2, 4)}))


def test_st3b_the_same_with_a_response_that_sees_the_pair() -> None:
    """Post hoc: p = 1, so that the pair has weight; the frequencies are read before the differences are taken."""
    model, x, out, f = _square(), np.array([0.5, 0.5]), {}, np.zeros(0)
    for n in (2, 3):
        st = _study(model, np.zeros(model.shell.ndof), [LaminateMass(), FrequencyRatio(700.0, n, 1.0)])
        ev = st.evaluate(x)
        f = st.constraints[0].response.last                                          # type: ignore[attr-defined]
        fd = _differences(st, x, 1e-4)
        out[n] = float(np.abs(ev.dg[0] - fd[1]).max() / np.abs(fd[1]).max())
    print("ST3b frequencies", f, "errors", out)
    assert abs(f[1] / f[2] - 1) <= 1e-9 and out[3] <= 1e-6 and out[2] >= 1e-2


@pytest.mark.xfail(strict=True, reason="pre-registered ST3 failed: the frequencies were read at a shifted design (1e-4 "
                                       "apart) and with p = 4 the pair has a share of 2e-4 in the response; see ST3b")
def test_st3_a_double_frequency_has_a_derivative_when_both_modes_are_taken() -> None:
    v = [DesignVariable("t0", 0.5, 1.5), DesignVariable("t90", 0.5, 1.5)]
    mesh = flat_rectangle(200.0, 200.0, 8, 8)
    model = LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "t0"), DesignLayer(CFRP, 90.0, "t90"))), v,
                          held(mesh, {"left": (1, 2, 3), "right": (1, 2, 3), "bottom": (0, 2, 4), "top": (0, 2, 4)}))
    x, out = np.array([0.5, 0.5]), {}
    for n in (2, 3):                                                                 # (1,1) | (1,2) and (2,1) coincide
        st = _study(model, np.zeros(model.shell.ndof), [LaminateMass(), FrequencyRatio(700.0, n, 4.0)])
        ev = st.evaluate(x)
        fd = _differences(st, x, 1e-4)
        out[n] = float(np.abs(ev.dg[0] - fd[1]).max() / np.abs(fd[1]).max())
        f = st.constraints[0].response.last                                          # type: ignore[attr-defined]
    print("ST3 frequencies", f, "errors", out)
    assert abs(f[1] / f[2] - 1) <= 1e-9 and out[3] <= 1e-6 and out[2] >= 1e-2


# ------------------------------------------------------------------------------------------------- ST4 to ST6 designs
def test_st4_the_angle_of_the_highest_frequency() -> None:
    mesh, h = flat_rectangle(200.0, 200.0, 16, 16), 2.0
    lay = LayUp(tuple(DesignLayer(CFRP, s, h / 8) for s in ("a", "-a") * 4))
    model = LaminateModel(mesh, lay, [DesignVariable("a", 0, 90)],
                          held(mesh, {"left": (0, 2, 3), "right": (0, 2, 3), "bottom": (1, 2, 4), "top": (1, 2, 4)}))
    fr = FrequencyRatio(1.0, 3)
    st = laminate_study(model, np.zeros(model.shell.ndof), fr, [Constraint(LaminateMass(), 1.0)], GCMMA())
    r = st.run(np.array([20.0 / 90.0]), 60, 1e-4)
    angle = float(st.interp(torch.tensor(r.x)))
    s = LaminateSection(model.laminates([45.0])[0])
    exact = float(angle_ply(s.matrix, 200.0, 200.0).frequencies(s.mass)[0]) / (2 * np.pi)            # type: ignore[arg-type]
    print("ST4", angle, r.iterations, r.termination, fr.last[0], exact)
    assert r.termination == "design_change" and abs(angle - 45.0) <= 0.1 and abs(fr.last[0] / exact - 1) <= 0.01


def _cross(t0: float, t90: float) -> Laminate:
    return Laminate(tuple(Ply(CFRP.stiffness, a, float(t), CFRP.alpha, CFRP.rho) for a, t in
                          ((0, t0), (90, t90), (90, t90), (0, t0))))


def test_st5_the_lightest_plate_that_does_not_buckle() -> None:
    a, b, N = 400.0, 200.0, 100.0
    v = [DesignVariable("t0", 0.05, 2.0), DesignVariable("t90", 0.05, 2.0)]

    def factor(t: np.ndarray, m: int) -> float:
        return cross_ply(LaminateSection(_cross(*t)).matrix, a, b, m, 1).buckling(N, 0.0)
    runs = [minimize(lambda t: t.sum(), s, bounds=[(0.05, 2.0)] * 2, method="SLSQP", options={"ftol": 1e-12},
                     constraints=[{"type": "ineq", "fun": lambda t, m=m: factor(t, m) - 1} for m in range(1, 7)])
            for s in ([1.0, 0.3], [0.3, 1.0], [0.6, 0.6])]
    best = min(q.fun for q in runs if q.success)
    mesh = flat_rectangle(a, b, 32, 16)
    middle = int(np.argmin(np.linalg.norm(mesh.nodes - [a / 2, 0, 0], axis=1)))
    fixed = [*held(mesh, {"left": (1, 2, 3), "right": (1, 2, 3), "bottom": (2, 4), "top": (2, 4)}), 6 * middle]
    model = LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "t0"), DesignLayer(CFRP, 90.0, "t90")), True), v, fixed)
    F = model.shell.line_load(mesh.node_sets["right"], (-N * b, 0, 0)) + \
        model.shell.line_load(mesh.node_sets["left"], (N * b, 0, 0))
    st = laminate_study(model, F, LaminateMass(), [Constraint(BucklingRatio(1.0, 4, 20.0), 1.0)], MMA(move=0.1))
    r = st.run(np.array([0.5, 0.5]), 80, 1e-4)
    t = st.interp(torch.tensor(r.x)).numpy()
    lam = min(factor(t, m) for m in range(1, 7))
    print("ST5", t, t.sum() / best - 1, "closed form factor", lam, r.termination)
    assert r.feasible and abs(t.sum() / best - 1) <= 0.005 and lam >= 0.99


MEMBRANE = (900.0, -250.0, 350.0)


def _index(t: np.ndarray) -> np.ndarray:
    """Hashin index of [0/45/−45/90]s with the thicknesses ``t`` under the membrane load, by laminate theory."""
    half = [(0.0, t[0]), (45.0, t[1]), (-45.0, t[2]), (90.0, t[3])]
    lam = Laminate(tuple(Ply(CFRP.stiffness, a, float(q)) for a, q in half + half[::-1]))
    return first_ply_failure(lam, STRENGTH, "hashin", MEMBRANE).index


@functools.lru_cache(maxsize=1)
def _best_thickness() -> float:
    runs = [minimize(lambda t: t.sum(), s, bounds=[(0.02, 3.0)] * 4, method="SLSQP", options={"ftol": 1e-12, "maxiter": 100},
                     constraints=[{"type": "ineq", "fun": lambda t: 1 - _index(t)[:4].ravel()}])
            for s in ([0.8] * 4, [0.3, 1.0, 1.0, 0.3], [1.0, 0.2, 0.2, 1.0])]
    return float(min(q.fun for q in runs if _index(q.x).max() <= 1 + 1e-6))


def _strong(cons: Any, x0: float, iterations: int, tol: float) -> tuple[float, float, Any]:
    """Mass over that of SLSQP on laminate theory, largest index of the design, result of the study."""
    N, best = MEMBRANE, _best_thickness()
    mesh = flat_rectangle(100.0, 100.0, 4, 4)
    model = LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "a"), DesignLayer(CFRP, 45.0, "b"), DesignLayer(CFRP, -45.0, "c"),
                                       DesignLayer(CFRP, 90.0, "d")), True),
                          [DesignVariable(k, 0.02, 3.0) for k in "abcd"],
                          [0, 1, 2, 3, 4, 6 * 4 + 1])                                 # statically determined
    F = sum(model.shell.line_load(mesh.node_sets[k], f) for k, f in
            (("right", (N[0] * 100, N[2] * 100, 0)), ("left", (-N[0] * 100, -N[2] * 100, 0)),
             ("top", (N[2] * 100, N[1] * 100, 0)), ("bottom", (-N[2] * 100, -N[1] * 100, 0))))
    st = laminate_study(model, F, LaminateMass(), *cons(model))
    r = st.run(np.full(4, x0), iterations, tol)
    t = st.interp(torch.tensor(r.x)).numpy()
    worst = float(_index(t).max())
    print("ST6", t, t.sum() / best - 1, worst, r.iterations, r.termination)
    return float(t.sum() / best), worst, r


@pytest.mark.xfail(strict=True, reason="pre-registered ST6 failed: with one aggregate over all plies and modes MMA swings "
                                       "around the corner of the feasible set, 7.6 % too heavy after 200 iterations; ST6b")
@pytest.mark.filterwarnings("ignore::toporlogy.optimizers.mma.MMASubproblemWarning")
def test_st6_the_lightest_laminate_that_holds() -> None:
    mass, index, _ = _strong(lambda m: ([Constraint(Aggregated(PlyIndex("hashin"), "pnorm", 20.0, adaptive=0.5), 1.0)],
                                        MMA(move=0.05)), 0.3, 200, 1e-5)
    assert abs(mass - 1) <= 0.005 and index <= 1.002


@pytest.mark.parametrize("start", [0.1, 0.6])
@pytest.mark.parametrize("optimizer", [MMA, GCMMA])
def test_st6b_one_constraint_for_every_ply_and_mode(optimizer: Any, start: float) -> None:
    """Post hoc: the problem and the limits of ST6 with ``ply_constraints``."""
    mass, index, r = _strong(lambda m: (ply_constraints(m), optimizer()), start, 80, 1e-6)
    assert abs(mass - 1) <= 0.005 and index <= 1.002 and r.termination == "design_change"


# ------------------------------------------------------------------------------------------------- ST7, ST8
@pytest.mark.parametrize("limit", [
    pytest.param(1e-11, marks=[pytest.mark.rounding_level, pytest.mark.xfail(
        strict=True, reason="pre-registered ST7 failed: 2.7e-11 > 1e-11; the rounding of a solution with a condition "
                            "number near 1e6")]), 1e-9], ids=["as registered", "post hoc"])
def test_st7_the_model_is_the_shell_of_its_laminates(limit: float) -> None:
    model, F = _two_zones()
    p = np.array([31.0, -12.0, 0.2, 0.35, 0.6])
    physics = LaminatePhysics(model, [-40.0, 15.0], [3.0, 0.0])
    U = physics.solve(torch.tensor(p), F).numpy()
    s = LaminatedShell(model.shell.mesh, model.sections(p), model.shell.fixed, section_of=model.zone_of)
    for c, (T0, T1) in enumerate(((-40.0, 3.0), (15.0, 0.0))):
        u = s.solve(1.0, F[:, c] + s.thermal_load(T0, T1)).numpy()
        assert np.abs(U[:, c] - u).max() <= limit * np.abs(u).max()
        ctx = EvalContext(None, None, torch.tensor(p), torch.tensor(U), physics=physics)               # type: ignore[arg-type]
        got = PlyIndex().stresses(ctx)
        for z, ref in enumerate(s.ply_stresses(u, T0, T1)):
            assert np.abs(got[z][c].numpy() - ref[:, 0]).max() <= 1e-8 * np.abs(ref).max()
    state = model.state(torch.tensor(p))
    assert np.abs(state.C.numpy() - s.matrices).max() <= 1e-13 * np.abs(s.matrices).max()
    assert state.I is not None
    m = LaminateMass()(EvalContext(None, None, torch.tensor(p), physics=physics))                      # type: ignore[arg-type]
    assert abs(float(m) / s.mass - 1) <= 1e-12
    w = s.modes(4)[0]
    C, I = model.elements(state.C).numpy(), model.elements(state.I).numpy()
    assert np.abs(model.shell.modes(4, C=C, I=I)[0] / w - 1).max() <= 1e-9


def test_st8_interlaminar_index_of_the_nafems_strip() -> None:
    ply = PlyMaterial(ElasticTensor.orthotropic(1e5, 5e3, 5e3, 3e3, 3e3, 2e3, 0.4, 0.4, 0.3))
    layers = [DesignLayer(ply, a, t) for a, t in zip([0.0, 90.0, 0.0, 90.0, 0.0, 90.0], [.1, .1, .1, .4, .1, .1], strict=True)]
    mesh = flat_rectangle(25.0, 5.0, 50, 10)
    X = mesh.nodes
    fixed = [6 * int(k) + 2 for k in np.flatnonzero(np.abs(X[:, 0] - 10) < 1e-9)] + \
        held(mesh, {"right": (0, 4, 5), "bottom": (1, 3, 5)})
    model = LaminateModel(mesh, LayUp((*layers, DesignLayer(ply, 0.0, "t"))), [DesignVariable("t", 0.05, 0.15)], fixed)
    F = model.shell.line_load(mesh.node_sets["right"], (0, 0, -25.0))
    physics = LaminatePhysics(model)
    p = torch.tensor([0.1], dtype=torch.float64)
    ctx = EvalContext(None, None, p, physics.solve(p, F), physics=physics)                            # type: ignore[arg-type]
    index = InterlaminarIndex(4.1, 4.1).per_zone(ctx)[0][0]                                           # (ne, plies, places)
    e = int(np.argmin(np.linalg.norm(X[mesh.facets].mean(axis=1) - [17.5, 0.25, 0], axis=1)))
    print("ST8", float(index[e, 0, 2]))
    assert abs(float(index[e, 0, 2]) - 1.0) <= 0.03


# ------------------------------------------------------------------------------------------------- ST9 refusals
def test_st9_refusals() -> None:
    mesh = flat_rectangle(1.0, 1.0, 1, 1)
    v = [DesignVariable("a", -90, 90)]
    with pytest.raises(ValueError, match="not declared"):
        LaminateModel(mesh, LayUp((DesignLayer(CFRP, "b", 0.1),)), v)
    with pytest.raises(ValueError, match="not used"):
        LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, 0.1),)), v)
    with pytest.raises(ValueError, match="only an angle"):
        LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "-a"),)), [DesignVariable("a", 0.1, 1)])
    with pytest.raises(ValueError, match="must be positive"):
        LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "a"),)), [DesignVariable("a", 0.0, 1)])
    with pytest.raises(ValueError, match="continuous"):
        LaminateModel(mesh, LayUp((DesignLayer(CFRP, "a", 0.1),)), [DesignVariable("a", 0, 90, "integer")])
    with pytest.raises(TypeError, match="ElasticTensor"):
        PlyMaterial("carbon")                                                         # type: ignore[arg-type]
    with pytest.raises(ValueError, match="at least one DesignLayer"):
        LayUp(())
    bare = PlyMaterial(CFRP.stiffness)
    model = LaminateModel(mesh, LayUp((DesignLayer(bare, "a", 0.1),)), v, held(mesh, {"left": tuple(range(6))}))
    p, U = torch.tensor([10.0], dtype=torch.float64), torch.zeros(model.shell.ndof, 1, dtype=torch.float64)
    ctx = EvalContext(None, None, p, U, physics=LaminatePhysics(model))                               # type: ignore[arg-type]
    for r, word in ((LaminateMass(), "density"), (FrequencyRatio(1.0), "density"), (PlyIndex(), "strength"),
                    (InterlaminarIndex(), "strength")):
        with pytest.raises(ValueError, match=word):
            r(ctx)
    with pytest.raises(ValueError, match="thermal expansion"):
        LaminatePhysics(model, [10.0]).solve(p, np.zeros(model.shell.ndof))
    with pytest.raises(ValueError, match="load case"):
        LaminatePhysics(model, [10.0, 20.0]).solve(p, np.zeros(model.shell.ndof))
    with pytest.raises(ValueError, match="LaminatePhysics"):
        LaminateMass()(EvalContext(None, None, p, U, physics=None))                                   # type: ignore[arg-type]
    with pytest.raises(ValueError, match="criterion"):
        PlyIndex("puck")
    with pytest.raises(ValueError, match="both S13"):
        InterlaminarIndex(S13=10.0)
