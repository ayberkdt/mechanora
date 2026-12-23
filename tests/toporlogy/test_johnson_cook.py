"""Johnson-Cook strength and failure. Preregistration: docs/foundations/prereg/TMD_T9_materials.md (JC1-JC7)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from toporlogy.core.johnson_cook import JOHNSON_COOK_CARDS, JohnsonCook, JohnsonCookFailure, uniaxial_curve

# melting temperature, modulus, density and specific heat are NOT from the report: round numbers for the test only
TI = {**JOHNSON_COOK_CARDS["ti_6al_4v"], "T_room": 293.0, "T_melt": 1880.0, "E": 110e9, "nu": 0.34}
AL = {**JOHNSON_COOK_CARDS["al_2024_t3"], "T_room": 293.0, "T_melt": 775.0, "E": 73e9, "nu": 0.33}


def test_jc1_law_and_units_of_the_cards() -> None:
    m = JohnsonCook(**TI)
    assert math.isclose(m.A, 1097.96e6, rel_tol=1e-5) and math.isclose(m.B, 1091.96e6, rel_tol=1e-5)
    p, r, T = 0.1, 1e3, 700.0
    want = (m.A + m.B * p ** 0.93) * (1 + 0.014 * math.log(1e3)) * (1 - ((T - 293) / 1587) ** 1.1)
    assert math.isclose(float(m.flow_stress(p, r, T)), want, rel_tol=1e-14)
    assert float(m.flow_stress(0.0)) == m.A and float(m.flow_stress(0.0, 1e-6)) == m.A         # below ε̇₀: no change
    assert float(m.flow_stress(0.2, 1.0, 1880.0)) == 0.0 == float(m.flow_stress(0.2, 1.0, 2500.0))
    assert float(m.flow_stress(0.1, 1.0, 100.0)) == float(m.flow_stress(0.1, 1.0, 293.0))
    f = m.failure
    assert f is not None and math.isclose(float(f.strain(1 / 3)), -0.09 + 0.27 * math.exp(-0.48 / 3), rel_tol=1e-14)
    e = [float(f.strain(t)) for t in (-1 / 3, 0.0, 1 / 3, 1.0)]
    print(f"\nJC1 Ti-6Al-4V failure strain at triaxiality −1/3, 0, 1/3, 1: {', '.join(f'{v:.3f}' for v in e)}")
    assert e == sorted(e, reverse=True) and float(f.strain(0.0, 1.0, 0.5)) > e[1]


@pytest.mark.parametrize("card", [TI, AL])
def test_jc2_isothermal_tension_against_the_law(card: dict[str, Any]) -> None:
    """Proportional loading, isotropic hardening: the backward Euler path lies on σ = σ_y(ε − σ/E) for any step."""
    m = JohnsonCook(**{**card, "failure": None})
    err = []
    for rate in (0.5, 2000.0):
        c = uniaxial_curve(m, 0.12, rate, 40)
        # from the second plastic step on: in the first one only a part of the step is plastic, at a lower mean rate
        on = np.flatnonzero(c["ep"] > 0)[1:]
        assert np.abs(c["ep"] + c["stress"] / m.E - c["strain"]).max() <= 1e-12
        for e, s in zip(c["strain"][on], c["stress"][on], strict=True):
            want = brentq(lambda v, e=e: v - float(m.flow_stress(e - v / m.E, rate)), 0.5 * m.A, 5 * m.A, xtol=1e-3)
            err.append(abs(s / want - 1))
    print(f"\nJC2 largest difference {max(err):.1e}")
    # the rate of the law is the plastic one, 1 − (dσ/dε)/E of the total rate: C ln of it is below 1e-3
    assert max(err) <= 1e-3


@pytest.mark.parametrize("end", [0.25, pytest.param(0.8, id="post-hoc-large-strain")])
def test_jc3_adiabatic_tension_against_an_ode(end: float) -> None:
    m = JohnsonCook(**TI, heat_capacity=4430 * 560.0, taylor_quinney=0.9)
    rate = 1000.0

    def rhs(e: float, y: np.ndarray) -> list[float]:
        """σ and T over the total strain: consistency of σ = σ_y(ε_p, ε̇_p ≈ rate, T)."""
        s, T = y
        p, h = max(e - s / m.E, 0.0), 1e-6
        Y = float(m.flow_stress(p, rate, T))
        if s < Y * (1 - 1e-12) and e < m.A / m.E:
            return [m.E, 0.0]
        dp = (float(m.flow_stress(p + h, rate, T)) - Y) / h
        dT = (float(m.flow_stress(p, rate, T + 0.01)) - float(m.flow_stress(p, rate, T - 0.01))) / 0.02
        H = dp + dT * 0.9 * s / m.heat_capacity
        ep = m.E / (m.E + H)
        return [H * ep, 0.9 * s / m.heat_capacity * ep]
    Y0 = m.A * (1 + m.C * math.log(rate))
    e0 = Y0 / m.E
    s = solve_ivp(rhs, (e0, end), [Y0, 293.0], rtol=1e-10, atol=[1.0, 1e-8], max_step=1e-3, dense_output=True)
    err = []
    for n in (100, 200, 400):
        c = uniaxial_curve(JohnsonCook(**{**TI, "failure": None}, heat_capacity=m.heat_capacity, taylor_quinney=0.9), end, rate, n)
        err.append((abs(c["stress"][-1] / s.y[0][-1] - 1), abs((c["T"][-1] - 293) / (s.y[1][-1] - 293) - 1)))
    r = math.log2(err[0][1] / err[1][1])
    k = int(np.argmax(c["stress"]))
    top = s.t[int(np.argmax(s.y[0]))]
    print(f"\nJC3 stress {err[-1][0]:.1e}, heating {c['T'][-1] - 293:.1f} K ({err[-1][1]:.1e}, rate {r:.2f}); largest "
          f"stress at strain {c['strain'][k]:.3f} (ODE {top:.3f})")
    assert err[-1][0] <= 2e-3 and err[-1][1] <= 5e-3 and 0.8 <= r <= 1.3 and abs(c["strain"][k] - top) <= 0.01


def test_jc4_heat_is_the_plastic_work() -> None:
    m = JohnsonCook(**{**AL, "failure": None}, heat_capacity=2780 * 875.0, taylor_quinney=0.9)
    rng = np.random.default_rng(2)
    st, s, w = m.start(20), np.zeros((20, 6)), np.zeros(20)
    for _ in range(30):
        de = rng.normal(size=(20, 6)) * 2e-3
        s2, st2 = m.update(s, de, 1e-5, st)
        d = s2.copy()
        d[:, :3] -= d[:, :3].mean(1, keepdims=True)
        q = np.sqrt(1.5 * ((d[:, :3] ** 2).sum(1) + 2 * (d[:, 3:] ** 2).sum(1)))
        w += q * (st2.ep - st.ep)
        Y = m.flow_stress(st2.ep, (st2.ep - st.ep) / 1e-5, st2.T)
        act = st2.ep > st.ep
        assert np.abs(q[act] / Y[act] - 1).max(initial=0.0) <= 1e-10 and np.all(q[~act] <= Y[~act] * (1 + 1e-12))
        s, st = s2, st2
    e = np.abs(m.heat_capacity * (st.T - 293.0) / (0.9 * w) - 1).max()
    print(f"\nJC4 heat over 0.9 plastic work: {e:.1e}; warmest point {st.T.max() - 293:.0f} K up")
    assert e <= 1e-12 and np.all(st.ep > 0)


def test_jc5_rotation_changes_nothing() -> None:
    m = JohnsonCook(**TI, heat_capacity=4430 * 560.0, taylor_quinney=0.9)
    rng = np.random.default_rng(5)
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]

    def rot(v: np.ndarray, shear: float) -> np.ndarray:
        A = np.array([[v[0], v[5] * shear, v[4] * shear], [v[5] * shear, v[1], v[3] * shear], [v[4] * shear, v[3] * shear, v[2]]])
        B = Q @ A @ Q.T
        return np.array([B[0, 0], B[1, 1], B[2, 2], B[1, 2] / shear, B[0, 2] / shear, B[0, 1] / shear])
    a, b, sa, sb = m.start(1), m.start(1), np.zeros((1, 6)), np.zeros((1, 6))
    for _ in range(8):
        de = rng.normal(size=6) * 4e-3
        sa, a = m.update(sa, de[None], 1e-6, a)
        sb, b = m.update(sb, rot(de, 0.5)[None], 1e-6, b)
    e = np.abs(rot(sa[0], 1.0) - sb[0]).max() / np.abs(sa).max()
    print(f"\nJC5 rotated history: stress {e:.1e}, damage {abs(a.damage[0] / b.damage[0] - 1):.1e}")
    assert e <= 1e-10 and abs(a.damage[0] / b.damage[0] - 1) <= 1e-9 and abs(a.T[0] / b.T[0] - 1) <= 1e-12


def test_jc6_failure_strain_is_reached() -> None:
    """Uniaxial stress holds η = 1/3; isothermal at the reference rate, damage reaches 1 at ε_p = ε_f(1/3)."""
    m = JohnsonCook(**AL)
    c = uniaxial_curve(m, 0.4, 0.5, 2000)
    want = 0.112 + 0.123 * math.exp(-0.5)
    got = np.interp(1.0, c["damage"], c["ep"])
    print(f"\nJC6 2024-T3 fails at plastic strain {got:.5f}, law {want:.5f}")
    assert abs(got / want - 1) <= 1e-3 and c["strain"][-1] < 0.4


def test_jc7_refusals() -> None:
    for bad in ({"A": 0.0}, {"T_melt": 200.0}, {"nu": 0.5}, {"taylor_quinney": 1.5}, {"C": -1.0}, {"n": 0.0}):
        with pytest.raises(ValueError):
            JohnsonCook(**{**TI, **bad})
    m = JohnsonCook(**TI)
    for args in ((np.zeros((1, 6)), np.zeros((1, 5)), 1.0), (np.zeros((1, 6)), np.zeros((1, 6)), 0.0)):
        with pytest.raises(ValueError):
            m.update(*args, m.start(1))
    with pytest.raises(ValueError):
        uniaxial_curve(m, -0.1, 1.0)
    assert float(JohnsonCookFailure(-1.0, 0.0, 1.0).strain(0.0)) == 1e-6
