"""Work that becomes heat and heat that deforms the part, in one step.
Registered in docs/foundations/prereg/FD_H04_self_heating.md (TM1 to TM16)."""
import math
from pathlib import Path

import numpy as np
import pytest
import yaml
from scipy.optimize import brentq

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.creep import ArrheniusFactor, NortonCreep
from toporlogy.core.drawing import Outline, circle, polygon
from toporlogy.core.properties import CP_UNITS, Constant
from toporlogy.core.thermomechanics import AdiabaticPerzyna
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoplastic import Perzyna, PhysicalJ2
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.self_heating import SelfHeating
from toporlogy.solvers.fixed_point import RoundsDiverged, fixed_point

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "warm_coupon.yaml"
E, NU, T0 = 200e9, 0.3, 293.0
K, G = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
CAP, COND = 3.6e6, 45.0


def ramp(t=1.0):
    return Course([0.0, t], [0.0, 1.0])


def cube(alpha, element="H8", cells=1, held=True):
    """A cube of 1 that can be pulled along x and is free across."""
    m = ElasticModel(box(cells, cells, cells, element=element), Elastic(E, NU, alpha=alpha))
    for side, c in (("left", "x"), ("bottom", "y"), ("back", "z")):
        m.fix(side, c)
    return m


def worst(warm):
    return max(q["missing"] for q in warm.log)


def test_tm1_pulled_and_colder():
    alpha, s = 1.2e-5, 300e6
    far = []
    for n in (1, 4, 16):
        m = cube(alpha).traction("right", [s, 0, 0])
        solid, warm = SelfHeating(PartHistory(m), HeatModel(m.mesh, COND, capacity=CAP), T0, T0).run(
            {"load": Course([0, 1, 2], [0, 1, 0])}, 1.0 / n, {"pulled": 1.0, "free": 2.0}, check=False)
        x = alpha * s / CAP / n
        exact = T0 * ((1 - x / 2) / (1 + x / 2)) ** n
        T = warm.states["pulled"].T
        far.append(T.mean() - T0 * math.exp(-alpha * s / CAP))
        print("TM1", n, T.mean() - T0, np.abs(T - exact).max(), far[-1], np.abs(warm.states["free"].T - T0).max(), worst(warm))
        assert np.abs(T - exact).max() < 1e-9 and np.abs(warm.states["free"].T - T0).max() < 1e-9 and worst(warm) < 1e-9
        ux = solid.displacement("pulled")[m.mesh.points[:, 0] > 0.5, 0]
        assert np.abs(ux / (s / E + alpha * (exact - T0)) - 1).max() < 1e-9
    assert abs(T.mean() - T0 + T0 * alpha * s / CAP) < 1e-3 * T0 * alpha * s / CAP                         # Kelvin's formula
    assert abs(far[0] / far[1]) > 14


@pytest.mark.parametrize("way", ["in turns", "together"])
def test_tm2_stiffer_without_time_for_heat(way):
    alpha, eps = 5e-5, 1e-3                                                                                  # 9 K α² T / (ρ c) = 0.31
    m = cube(alpha)
    for side, c in (("top", "y"), ("front", "z")):
        m.fix(side, c)
    m.fix("right", "x", eps, "press")
    part = PartHistory(m)
    solid, warm = SelfHeating(part, HeatModel(m.mesh, COND, capacity=CAP), T0, T0, way=way).run({"press": ramp()}, 1.0, {"end": 1.0}, check=False)
    dT = brentq(lambda d: CAP * d + (T0 + d / 2) * alpha * 3 * K * (eps - 3 * alpha * d), -100, 0, xtol=1e-13)
    sxx = (K + 4 / 3 * G) * eps - 3 * K * alpha * dT
    R = solid.reaction("right", "end")[0][0]
    stiffer = sxx / ((K + 4 / 3 * G) * eps)
    print("TM2", way, dT, np.abs(warm.last.T - T0 - dT).max(), R / sxx - 1, stiffer, warm.log[-1]["iterations"], worst(warm))
    assert np.abs(warm.last.T - T0 - dT).max() < 1e-9 * T0 and abs(R / sxx - 1) < 1e-9 and stiffer > 1.1 and worst(warm) < 1e-9


@pytest.mark.parametrize("plane", ["solid", "stress"])
def test_tm3_plastic_work(plane):
    sy, H, pull = 250e6, 2e9, 0.01
    if plane == "solid":
        m = cube(0.0)
        m.fix("right", "x", pull, "pull")
    else:
        m = ElasticModel(rectangle(2, 2), Elastic(E, NU), plane="stress", thickness=0.01)
        m.fix("left", "x").fix("bottom", "y").fix("right", "x", pull, "pull")
    s = (sy + H * pull) / (1 + H / E)
    p = pull - s / E
    plastic = sy * p + H * p * p / 2
    for share, heat in ((0.9, 0.9 * plastic), (None, sy * p), (0.0, 0.0)):
        h = HeatModel(m.mesh, COND, thickness=m.thickness, capacity=CAP)
        solid, warm = SelfHeating(PartHistory(m, PhysicalJ2(K, G, sy, hardening=H)), h, T0, T0, share).run({"pull": ramp()}, 0.025, {"end": 1.0}, check=False)        # it yields at the end of a step
        rise, a = warm.last.T - T0, warm.log[-1]
        volume = 1.0 if plane == "solid" else 0.01
        print("TM3", plane, share, rise.mean(), np.abs(rise - heat / CAP).max(), a["sum of rest"] / volume / plastic, worst(warm))
        assert np.abs(rise - heat / CAP).max() < 1e-6 * plastic / CAP + 1e-10 and worst(warm) < 1e-9
        if share is not None:
            assert abs(a["sum of rest"] / volume - (1 - share) * plastic) < 1e-6 * plastic


def layer(steps):
    """Largest errors of the temperature at two times and of the thickness, with so many steps in the time L² / κ."""
    alpha, p, L = 6e-5, 50e6, 0.01
    c = CAP - 2 * E * alpha ** 2 * T0 / (1 - NU)
    kappa, first = COND / c, T0 * alpha * (1 + NU) / (1 - NU) * p / c
    tau = L * L / kappa

    def exact(x, t):
        k = (2 * np.arange(200) + 1) * np.pi / 2
        return first * (4 / np.pi) * (np.sin(np.outer(x / L, k)) * np.exp(-k * k * t / tau) / (2 * np.arange(200) + 1)).sum(axis=1)
    off, thick = [], []
    for n in steps:
        mesh = rectangle(12, 1, L, L / 12, "Q9")
        m = ElasticModel(mesh, Elastic(E, NU, alpha=alpha), plane="strain")
        m.fix("left", "x").fix("bottom", "y").fix("top", "y").traction("right", [-p, 0.0], "press")
        h = HeatModel(mesh, COND, capacity=CAP).held("left", T0)
        solid, warm = SelfHeating(PartHistory(m), h, T0, T0).run({"press": ramp(1e-6 * tau)}, tau / n, {"early": 0.1 * tau, "late": 0.5 * tau}, check=False)
        x = mesh.points[:, 0]
        e = [np.abs(warm.states[k].T - T0 - exact(x, t * tau)).max() / first for k, t in (("early", 0.1), ("late", 0.5))]
        off.append(e)
        u = solid.displacement("late")[x > L * (1 - 1e-9), 0].mean()
        mean = first * (8 / np.pi ** 2) * sum(math.exp(-((2 * k + 1) * np.pi / 2) ** 2 * 0.5) / (2 * k + 1) ** 2 for k in range(50))
        there = L * (-p * (1 + NU) * (1 - 2 * NU) / (E * (1 - NU)) + alpha * mean * (1 + NU) / (1 - NU))
        thick.append(u / there - 1)
        print("TM4", n, first, e, thick[-1], worst(warm), c / CAP)
        assert worst(warm) < 1e-9
    alone = np.exp(-(np.pi / 2) ** 2 * 0.5 * c / CAP) / np.exp(-(np.pi / 2) ** 2 * 0.5) - 1                 # without the coupling in time
    print("TM4 rates", [math.log2(a[1] / b[1]) for a, b in zip(off, off[1:], strict=False)], alone)
    return off, thick, alone


def test_tm4_layer_under_sudden_pressure():
    off, _, alone = layer((20, 40, 80))
    assert off[-1][1] < 0.01 and abs(math.log2(off[1][1] / off[2][1]) - 1) < 0.15 and alone > 0.1


@pytest.mark.xfail(strict=True, reason="missed as registered: with 80 steps the early temperature is 1.7 % off (limit 1 %) and the thickness 0.16 % (limit 0.1 %); the error is that of steps of first order, TM14")
def test_tm4_early_and_thickness():
    off, thick, _ = layer((80,))
    assert max(off[-1]) < 0.01 and abs(thick[-1]) < 1e-3


@pytest.mark.slow
def test_tm14_layer_with_shorter_steps():
    off, thick, _ = layer((160, 320))
    print("TM14", off, thick)
    assert max(off[-1]) < 0.01 and abs(thick[-1]) < 1e-3 and abs(math.log2(off[0][0] / off[1][0]) - 1) < 0.15


def test_tm5_viscous_heat_of_many_cycles():
    g1, tau, g0 = 80e6, 0.02, 0.01
    law = GeneralizedMaxwell(PronySeries(20e6, [g1], [tau]), PronySeries(1e9, [], []))
    e, n, cycles, w = 9 * 1e9 * 100e6 / (3e9 + 100e6), 60, 12, 2 * np.pi * 5.0
    m = ElasticModel(box(1, 1, 1), Elastic(e, (3e9 - 200e6) / (2 * (3e9 + 100e6)), alpha=2e-4))
    every = lambda x: np.ones(len(x), bool)
    m.fix(every, "all", lambda x: np.column_stack([g0 * x[:, 1], 0 * x[:, 0], 0 * x[:, 0]]), "shear")
    t = np.arange(n * cycles + 1) / (n * 5.0)
    s = SelfHeating(PartHistory(m, law), HeatModel(m.mesh, 0.2, capacity=2e6), T0, T0)
    _, warm = s.run({"shear": Course(t, np.sin(w * t))}, t[1], {"after 6": 6 / 5.0, "after 12": 12 / 5.0}, check=False)
    loss = g1 * w * tau / (1 + (w * tau) ** 2)
    each = np.pi * loss * g0 ** 2 / (2e6 - 9 * 1e9 * 2e-4 ** 2 * T0)                 # held on all sides: at constant volume
    got = (warm.states["after 12"].T - warm.states["after 6"].T).mean() / 6
    print("TM5", each, got / each - 1, worst(warm))
    assert abs(got / each - 1) < 0.01 and worst(warm) < 1e-9


def pulled_plate(way, alpha=1.7e-5, share=0.9, rtol=1e-10, element="T6", step=0.05, check=False, **more):
    """A plate with a hole, half of it, that yields, is cooled at one side and held at 293 K at its grip."""
    o = Outline(polygon([(0, 0), (0.05, 0), (0.05, 0.02), (0, 0.02)], names=["bottom", "right", "top", "left"])).hole(circle((0.02, 0.01), 0.004, name="hole"))
    mesh = mesh_outline(o, 0.004, element)
    m = ElasticModel(mesh, Elastic(E, NU, alpha=alpha), plane="stress", thickness=0.002)
    m.fix("left", "all").fix("right", "x", 4e-4, "pull")
    law = PhysicalJ2(K, G, 250e6, hardening=2e9)
    h = HeatModel(mesh, COND, thickness=0.002, capacity=CAP).held("left", T0).convection("top", 5e3, T0 + 20)
    return m, SelfHeating(PartHistory(m, law), h, T0, T0, share, way=way, rtol=rtol, **more).run({"pull": ramp(0.5)}, step, {"half": 0.25, "end": 0.5, "later": 1.0}, check=check)


def test_tm6_nothing_coupled():
    """No share, no effect of Kelvin: the heat is that of the heat model alone, the part that of a given temperature."""
    mesh = rectangle(6, 3, 0.06, 0.02, "Q9")

    def warming():
        return HeatModel(mesh, COND, capacity=CAP).held("left", 400.0).convection("top", 2e3, 350.0)
    m = ElasticModel(mesh, Elastic(E, NU, alpha=1.2e-5), plane="strain").fix("left", "all").traction("right", [50e6, 10e6])
    solid, warm = SelfHeating(PartHistory(m), warming(), T0, T0, elastic=False).run({"load": 1.0}, 0.25, {"end": 5.0})
    alone = warming().march(T0, 0.25, {"end": 5.0})
    still = ElasticModel(mesh, Elastic(E, NU, alpha=1.2e-5), plane="strain").fix("left", "all").traction("right", [50e6, 10e6])
    u = still.temperature(alone.last.T - T0).solve().displacement()
    print("TM6 heat", np.abs(warm.last.T - alone.last.T).max(), "part", np.abs(solid.displacement() - u).max() / np.abs(u).max(), warm.time_error["end"], alone.time_error["end"])
    assert np.abs(warm.last.T - alone.last.T).max() < 1e-8 and np.abs(solid.displacement() - u).max() < 1e-9 * np.abs(u).max()
    assert abs(warm.time_error["end"] / alone.time_error["end"] - 1) < 1e-6
    m = cube(0.0)
    m.fix("right", "x", 0.01, "pull")
    law = PhysicalJ2(K, G, 250e6, hardening=2e9)
    a = PartHistory(m, law).run({"pull": ramp()}, 0.1, {"end": 1.0})
    b, _ = SelfHeating(PartHistory(m, law), HeatModel(m.mesh, COND, capacity=CAP), T0, T0, 0.9).run({"pull": ramp()}, 0.1, {"end": 1.0}, check=False)
    print("TM6 stress", np.abs(a.full_stress("end") - b.full_stress("end")).max())
    assert np.abs(a.full_stress("end") - b.full_stress("end")).max() < 1e-9 * 250e6


def test_tm7_both_ways_agree():
    """Holes, yielding, a grip that is held, a cooled side: in turns, plain, together."""
    out = {way: pulled_plate(way)[1] for way in ("in turns", "plain", "together")}
    (sa, wa), (sb, wb), (sc, wc) = out.values()
    wide = np.ptp(wa.last.T)
    for name in ("half", "end", "later"):
        T = [np.abs(w.states[name].T - wa.states[name].T).max() / wide for w in (wb, wc)]
        u = [np.abs(s.displacement(name) - sa.displacement(name)).max() / np.abs(sa.displacement(name)).max() for s in (sb, sc)]
        print("TM7", name, T, u, [round(max(q["iterations"] for q in w.log), 1) for w in (wa, wb, wc)], [worst(w) for w in (wa, wb, wc)])
        assert max(T) < 1e-7 and max(u) < 1e-7
    print("TM7 temperatures", wa.states["end"].T.min() - T0, wa.states["end"].T.max() - T0, wa.log[-1])
    assert max(worst(w) for w in (wa, wb, wc)) < 1e-8 and max(q["apart"] for w in (wa, wb, wc) for q in w.log) < 1e-9
    assert wa.states["end"].T.max() - T0 > 5.0 and sa.plastic_strain("end").max() > 0.005


def test_tm8_strong_softening():
    """Creep at a given rate: the warmer, the less stress, the less heat. In a long step plain rounds overshoot more and
    more; put together, or solved at once, they do not."""
    law, CAP = NortonCreep(K, G, 1e-5, 100e6, 2.0, ArrheniusFactor(6.0e5, 700.0)), 1.0e6
    m = cube(0.0)
    m.fix("right", "x", 1.0, "pull")
    rate, dt, start = 2e-3, 40.0, 700.0
    m2 = {}
    for way in ("in turns", "together"):
        s = SelfHeating(PartHistory(m, law), HeatModel(m.mesh, COND, capacity=CAP), start, start, way=way)
        _, warm = s.run({"pull": Course([0, 400.0], [0, rate * 400.0])}, dt, {"end": 400.0}, check=False, smallest=dt)
        m2[way] = warm.last.T.mean(), max(q["iterations"] for q in warm.log), worst(warm)
    print("TM8", m2)
    assert abs(m2["in turns"][0] - m2["together"][0]) < 1e-6 and m2["in turns"][0] > start + 20
    s = SelfHeating(PartHistory(m, law), HeatModel(m.mesh, COND, capacity=CAP), start, start, way="plain")
    with pytest.raises(ModelError, match="does not get beyond"):
        s.run({"pull": Course([0, 400.0], [0, rate * 400.0])}, dt, {"end": 400.0}, check=False, smallest=dt)
    x, log = fixed_point(lambda x: np.array([1.0 - 3.0 * x[0], 2.0 * x[1] + 1.0]), np.zeros(2), lambda d: float(np.abs(d).max()))
    assert np.abs(x - [0.25, -1.0]).max() < 1e-9 and len(log) <= 5
    with pytest.raises(RoundsDiverged):
        fixed_point(lambda x: 1.0 - 3.0 * x, np.zeros(1), lambda d: float(np.abs(d).max()), memory=0)


def made_up(element, COND):
    """Orders of temperature and displacement for u = t h(x), T = T0 + t g(x) in plane strain, with the heat source and
    the body force that belong to them. In time both are linear, and the source is that of the steps, so what is left is
    the error of the mesh."""
    alpha, dt = 4e-5, 0.5
    lam, mu, L = K - 2 * G / 3, G, 1.0
    q = np.pi
    g = lambda x: 30.0 * np.cos(q * x[:, 0]) * np.sin(q * x[:, 1] + 0.3)
    dg = lambda x: 30.0 * np.column_stack([-q * np.sin(q * x[:, 0]) * np.sin(q * x[:, 1] + 0.3), q * np.cos(q * x[:, 0]) * np.cos(q * x[:, 1] + 0.3)])
    a = 1e-3
    h = lambda x: a * np.column_stack([np.sin(q * x[:, 0]) * np.cos(q * x[:, 1]), np.sin(q * x[:, 0] + 0.5) * np.sin(q * x[:, 1])])
    div = lambda x: a * q * (np.cos(q * x[:, 0]) * np.cos(q * x[:, 1]) + np.sin(q * x[:, 0] + 0.5) * np.cos(q * x[:, 1]))
    ddiv = lambda x: a * q * q * np.column_stack([-np.sin(q * x[:, 0]) * np.cos(q * x[:, 1]) + np.cos(q * x[:, 0] + 0.5) * np.cos(q * x[:, 1]),
                                                  -np.cos(q * x[:, 0]) * np.sin(q * x[:, 1]) - np.sin(q * x[:, 0] + 0.5) * np.sin(q * x[:, 1])])
    lap = lambda x: -2 * q * q * h(x)
    force = lambda x: -(mu * lap(x) + (lam + mu) * ddiv(x) - 3 * K * alpha * dg(x))                       # −div σ per time
    trace = lambda x: 3 * K * (div(x) - 3 * alpha * g(x))                                                 # tr σ per time
    errors = []
    for n in (4, 8, 16):
        mesh = perturb(rectangle(n, n, L, L, element), 0.1 / n, 7)
        m = ElasticModel(mesh, Elastic(E, NU, alpha=alpha), plane="strain")
        edge = np.unique(mesh.facet_nodes(mesh.boundary_facets()))
        m.fix(edge, "all", lambda x: h(x), "grow")
        m._put("body", "grow", m.problem.body_force(force, 8))
        heat = HeatModel(mesh, COND, capacity=CAP)
        s = SelfHeating(PartHistory(m), heat, T0, T0)
        go = s.begin

        def begin(go=go, s=s, heat=heat, edge=edge, mesh=mesh):
            go()
            s.core.add_dirichlet(edge, lambda t: T0 + t * g(mesh.points[edge]))
            s.core.set_source(lambda x, t: CAP * g(x) + (T0 + (t - dt / 2) * g(x)) * alpha * trace(x) + 2 * q * q * COND * t * g(x))
        s.begin = begin
        solid, warm = s.run({"grow": Course([0, 1], [0, 1])}, dt, {"end": 1.0}, check=False)
        geo = m.problem.at(m.problem.geom.rule)
        x = geo.x.reshape(-1, 2)
        eT = (warm.last.T[mesh.cells] @ geo.N.T).ravel() - T0 - g(x)
        eu = np.einsum("qn,eni->eqi", geo.N, solid.displacement("end")[mesh.cells]).reshape(-1, 2) - h(x)
        w = geo.dV.ravel()
        errors.append((math.sqrt(w @ eT ** 2 / (w @ g(x) ** 2)), math.sqrt(w @ (eu ** 2).sum(axis=1) / (w @ (h(x) ** 2).sum(axis=1)))))
    rates = [[math.log2(a[i] / b[i]) for a, b in zip(errors, errors[1:], strict=False)] for i in (0, 1)]
    print("TM9", element, COND, errors, rates)
    return [r[-1] for r in rates]


@pytest.mark.parametrize("element, order", [("Q4", 2), pytest.param("Q9", 3, marks=pytest.mark.xfail(strict=True, reason="missed as registered: the temperature of quadratic cells is of order 2, the order of the stress that heats it, where hardly any heat is conducted; TM15")),
                                            pytest.param("T6", 3, marks=pytest.mark.xfail(strict=True, reason="missed as registered: as for Q9; TM15"))])
def test_tm9_made_up_solution(element, order):
    assert min(made_up(element, 45.0)) > order - 0.25


@pytest.mark.parametrize("element", ["Q9", "T6"])
def test_tm15_orders_with_and_without_conduction(element):
    """Displacements of order 3 in both cases; temperatures of order 2 without conduction, 3 where it is strong."""
    plain, strong = made_up(element, 45.0), made_up(element, 4.5e8)
    print("TM15", element, plain, strong)
    assert plain[1] > 2.75 and plain[0] > 1.75 and min(strong) > 2.75


def test_tm10_strip_that_yields_and_cools():
    """A strip pulled at a constant rate, its ends held at the first temperature: the plastic work is the same
    everywhere, the heat goes to the ends, a sum of sines with sources that grow in time."""
    sy, H, L, rate, end = 250e6, 4e9, 0.1, 0.02, 1.0
    mesh = rectangle(20, 1, L, 0.005, "Q9")
    m = ElasticModel(mesh, Elastic(E, NU), plane="stress", thickness=0.001)
    m.fix("left", "x").fix("bottom", "y").fix("right", "x", rate * end * L, "pull")
    h = HeatModel(mesh, COND, thickness=0.001, capacity=CAP).held("left", T0).held("right", T0)
    first = sy / E / rate                                                                                  # it yields here
    slope = rate / (1 + H / E)                                                                              # plastic strain per time
    kappa, k = COND / CAP, (2 * np.arange(60) + 1) * np.pi / L

    def exact(x, t):
        """θ_t = κ θ_xx + S(t)/C with S = 0.9 (sy + H p) ṗ, p = slope (t − first)."""
        s = t - first
        a, b, c = 0.9 * sy * slope / CAP, 0.9 * H * slope ** 2 / CAP, kappa * k ** 2
        amount = a * (1 - np.exp(-c * s)) / c + b * (s / c - (1 - np.exp(-c * s)) / c ** 2)
        return (4 / (k * L) * amount * np.sin(np.outer(x, k))).sum(axis=1)
    off = []
    for n in (25, 50, 100):
        s = SelfHeating(PartHistory(m, PhysicalJ2(K, G, sy, hardening=H)), h, T0, T0, 0.9)
        _, warm = s.run({"pull": ramp(end)}, end / n, {"end": end})
        e = np.abs(warm.last.T - T0 - exact(mesh.points[:, 0], end)).max() / exact(np.array([L / 2]), end)[0]
        off.append(e)
        print("TM10", n, exact(np.array([L / 2]), end), e, warm.time_error["end"] / exact(np.array([L / 2]), end)[0], worst(warm))
        assert worst(warm) < 1e-9
    print("TM10 rates", [math.log2(a / b) for a, b in zip(off, off[1:], strict=False)])
    assert off[-1] < 0.01 and off[2] < 0.6 * off[1]


def test_tm11_steps_in_time():
    """The plate of TM7 with half and a quarter of the steps: first order, and the history says how far it is off."""
    runs = [pulled_plate("in turns", step=0.05 / 2 ** k, check=k == 1)[1] for k in range(4)]
    T = [w.states["end"].T for _, w in runs]
    d = [np.abs(a - b).max() for a, b in zip(T, T[1:], strict=False)]
    best = 2 * T[3] - T[2]
    true = np.abs(T[1] - best).max()
    print("TM11", d, [math.log2(a / b) for a, b in zip(d, d[1:], strict=False)], true, runs[1][1].time_error["end"])
    assert abs(math.log2(d[1] / d[2]) - 1) < 0.25 and 0.5 < runs[1][1].time_error["end"] / true < 2.0


def test_tm12_point_of_perzyna():
    """The same metal as :class:`AdiabaticPerzyna`, whose point heats itself, pulled along x."""
    sy, H, rho, cp, eps = 300e6, 1.5e9, 7800.0, 460.0, 0.02
    base = Perzyna(K, G, sy, hardening=H, tau0=1e-3, sigma_ref=100e6, m=2.0)
    law = AdiabaticPerzyna(K, G, Constant(sy, "Pa", "synthetic", positive=True), H, 1e-3, 100e6, 2.0, rho,
                           Constant(cp, CP_UNITS[0], "synthetic", positive=True), 1.0, T0)
    m = cube(0.0)
    m.fix("right", "x", eps, "pull")
    one = PartHistory(m, law).run({"pull": ramp()}, 0.005, {"end": 1.0})
    solid, warm = SelfHeating(PartHistory(m, base), HeatModel(m.mesh, COND, capacity=rho * cp), T0, T0).run({"pull": ramp()}, 0.005, {"end": 1.0}, check=False)
    own = float(np.mean(one.part.hp.store.committed["temperature"])) - T0
    print("TM12", own, warm.last.T.mean() - T0, (warm.last.T.mean() - T0) / own - 1)
    assert abs((warm.last.T.mean() - T0) / own - 1) < 1e-3


def test_tm13_refusals():
    m = cube(1e-5).traction("right", [1e6, 0, 0])
    law = PhysicalJ2(K, G, 250e6, hardening=2e9)
    heat = HeatModel(m.mesh, COND, capacity=CAP)
    for made, says in ((lambda: SelfHeating(PartHistory(m, law), HeatModel(box(2, 1, 1), COND, capacity=CAP), T0, T0), "same mesh"),
                       (lambda: SelfHeating(PartHistory(m, law), HeatModel(m.mesh, COND), T0, T0), "heat capacity"),
                       (lambda: SelfHeating(PartHistory(m, law), heat, T0, T0, 1.2), "0 … 1"),
                       (lambda: SelfHeating(PartHistory(m, law), heat, 20.0, -5.0), "absolute"),
                       (lambda: SelfHeating(PartHistory(m, law), heat, T0, T0, way="both"), "in turns"),
                       (lambda: SelfHeating(PartHistory(m, NortonCreep(K, G, 1e-5, 1e8, 4.0)), heat, T0, T0, 0.9), "no plastic strain"),
                       (lambda: SelfHeating(PartHistory(cube(1e-5).temperature(5.0)), heat, T0, T0), "take them out")):
        with pytest.raises(ModelError, match=says):
            made()
    assert TimeStep(0.0, 1.0, T0).temperature_prev == T0


def test_tm16_analysis_file(tmp_path):
    text = EXAMPLE.read_text(encoding="utf-8")
    out, _, _ = analyse(EXAMPLE, tmp_path, say=lambda s: None)
    h, log = out.summary["heat"], out.heat_history.log
    first = min(log, key=lambda q: q["coldest"])
    print("TM16", h["hottest"], h["at"], first["t"], first["coldest"], h["energy"], h["states"]["end"]["time error"], len(log))
    assert first["coldest"] < 19.5 and first["t"] < 0.4 and h["hottest"] > 25.0
    assert math.dist(h["at"], (30, 6)) < 6.0 and h["energy"]["missing"] < 1e-9 and h["energy"]["rest"] > 0
    names = {q["name"] for q in out.summary["assumptions"]}
    assert "fixed_share_of_the_work" in names and "work_warms_nothing" not in names
    page = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "energy since the start" in page and "from work" in page
    both = run_analysis(read_analysis(yaml.safe_load(text.replace("share: 0.9", "share: 0.9, together: true")), EXAMPLE.parent))
    off = np.abs(both.heat_history.last.T - out.heat_history.last.T).max()
    raw = yaml.safe_load(text)
    del raw["history"]["heating"], raw["heat"], raw["limits"]
    raw["results"] = raw["results"][1:]
    cold = run_analysis(read_analysis(raw, EXAMPLE.parent)).summary
    told = next(q for q in cold["assumptions"] if q["name"] == "work_warms_nothing")
    print("TM16 together", off, told)
    assert off < 1e-6 and told["state"] == "does not hold"
    raw["material"]["c"] = {"table": [[0, f"{raw['material']['c']}"], [500, "900 J/kg/K"]]}     # it may depend on the
    again = run_analysis(read_analysis(raw, EXAMPLE.parent)).summary["assumptions"]                       # temperature
    assert next(q for q in again if q["name"] == "work_warms_nothing")["looked at"] == told["looked at"]
    for change, place, says in (
            (lambda d: d["heat"].pop("start"), "heat.start", "is missing"),
            (lambda d: d["heat"].pop("reference"), "heat.reference", "is missing"),
            (lambda d: d["heat"].update(time={"step": 0.1, "report": {"end": 1.0}}), "heat.time", "leave it out"),
            (lambda d: d["material"].pop("c"), "material.c", "specific heat"),
            (lambda d: d["history"].update(large=True), "history.large", "heating"),
            (lambda d: d["history"].update(heating={"share": 1.5}), "history.heating.share", "from 0 to 1"),
            (lambda d: d.pop("heat"), "history.heating", "needs the section heat")):
        raw = yaml.safe_load(text)
        change(raw)
        with pytest.raises(ConfigError) as e:
            read_analysis(raw, EXAMPLE.parent)
        assert any(at == place and says in what for at, what in e.value.errors), (place, e.value.errors)
