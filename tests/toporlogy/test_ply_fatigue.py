"""PF — plies under repeated loads (preregistration: docs/foundations/prereg/FD_L05_ply_fatigue.md). All numbers are invented."""
import math
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from test_laminated_shell import CROSS, cross_ply, held, surface
from toporlogy.core.fatigue import LifeCurve
from toporlogy.core.ply_fatigue import Block, ConstantLife, LaminateFatigue, PlyFatigue, RatioCurve, WearLaw, life_of
from toporlogy.fem.laminated_shell import LaminatedShell

N = (1e3, 1e6)


def law(scale=1.0, k=1.0, q=1.0, nu=0.32, fibre_left=0.95, matrix_left=0.7):
    def c(ratio, *peak):
        return RatioCurve(ratio, N, tuple(scale * p for p in peak))
    fibre = ConstantLife(2300 * scale, 1500 * scale, [c(0.1, 1900, 1500), c(-1, 1200, 800), c(10, 1300, 1000)])
    across = ConstantLife(60 * scale, 200 * scale, [c(0.1, 45, 30), c(-1, 40, 26), c(10, 160, 130)])
    shear = ConstantLife(90 * scale, 90 * scale, [c(0.1, 65, 45), c(-1, 50, 33)], shear=True)
    return PlyFatigue(160e3 * scale, 9e3 * scale, nu, 5e3 * scale, fibre, across, shear, WearLaw(k, fibre_left, q), WearLaw(k, matrix_left, q))


PLY = law()


def test_pf1_the_diagram():
    d = PLY.transverse
    for R, peaks in ((0.1, (45, 30)), (-1, (40, 26)), (10, (160, 130))):
        for n, s in zip(N, peaks, strict=True):
            top, low = (s, R * s) if R <= 1 else (-s / R, -s)
            assert d.life(0.5 * (top - low), 0.5 * (top + low)) == pytest.approx(n, rel=1e-9)
    assert d.life(0.0, 60.0) == 1.0 and d.life(0.0, -200.0) == 1.0 and d.life(60.0, 0.0) == 1.0 and d.life(1.0, 0.0) == math.inf
    # half way between two points of the same life on the straight line that joins them
    (a, b), (c, e) = d.curves[0].point(1e5, 60.0), d.curves[1].point(1e5, 60.0)
    assert d.life(0.5 * (b + e), 0.5 * (a + c)) == pytest.approx(1e5, rel=1e-9)
    x = np.linspace(0.0, math.log(1e6), 1_000_001)
    for part in ([(d, 17.0, 18.0)], [(d, 14.0, 16.0), (PLY.shear, 20.0, 9.0)], [(PLY.fibre, 800.0, 500.0)]):
        own, near = life_of(part), []
        assert 1e3 < own < 1e6
        for lo in range(0, len(x), 50_000):                                                    # the first that is too long
            s = sum((a / q.amplitude(math.exp(x[lo]), m)) ** 2 for q, a, m in part)
            near.append(s)
        i = 50_000 * (int(np.argmax(np.array(near) >= 1.0)) - 1)
        s = np.array([sum((a / q.amplitude(math.exp(v), m)) ** 2 for q, a, m in part) for v in x[i:i + 50_001:10]])
        j = int(np.argmax(s >= 1.0))
        t = (1.0 - s[j - 1]) / (s[j] - s[j - 1])
        assert own == pytest.approx(math.exp(x[i + 10 * (j - 1)] + t * 10 * (x[1] - x[0])), rel=1e-5)
    with pytest.raises(ValueError, match="contradict"):
        ConstantLife(60, 200, [RatioCurve(0.1, N, (45, 30)), RatioCurve(-1, N, (40, 26)), RatioCurve(0.5, N, (20, 15))])
    with pytest.raises(ValueError, match="one strength"):
        ConstantLife(60, 90, [RatioCurve(-1, N, (40, 26))], shear=True)
    with pytest.raises(ValueError, match="above the static"):
        ConstantLife(40, 90, [RatioCurve(-1, N, (45, 26))])
    with pytest.raises((TypeError, AttributeError, ValueError)):
        replace(PLY, shear=LifeCurve((1e3, 1e6), (200.0, 100.0)))


@pytest.mark.parametrize("angle", [0, 90, 45, 30])
def test_pf2_one_ply_keeps_its_stress(angle):
    r = {0: 1700.0, 90: 38.0, 45: 60.0, 30: 90.0}[angle]
    L = LaminateFatigue(PLY, [angle], 1.0)
    s = L.stresses(np.ones((1, 2)), np.array([r, 0, 0, 0, 0, 0]))[0]
    want = float(min(PLY.lives(s[0], 0.1 * s[0])))
    h = L.run([Block(100, [r], ratio=0.1)], end=0.5)
    print("PF2", angle, want, h.life, h.events)
    assert 1.0 < want < 1e6 and h.events[0][0] == pytest.approx(want, rel=1e-9)
    assert h.life == pytest.approx(want, rel=1e-9)


@pytest.mark.parametrize("k", [0.5, 1.0, 2.5])
def test_pf3_two_levels(k):
    """rho1 = 1 - (1 - e1) (n1/N1)^k, then n2/N2 = 1 - ((1 - rho1)/(1 - e2))^(1/k)."""
    p = law(k=k)
    L = LaminateFatigue(p, [90], 1.0)
    used = {}
    for a, b in ((40.0, 33.0), (33.0, 40.0)):
        N1, N2 = (p.transverse.life(0.45 * s, 0.55 * s) for s in (a, b))
        e1, e2, n1 = a / 60.0, b / 60.0, 0.4 * N1
        left = 1.0 - ((1.0 - e1) * 0.4 ** k / (1.0 - e2)) ** (1.0 / k)
        h = L.run([Block(n1, [a], ratio=0.1), Block(1e9, [b], ratio=0.1)], end=0.5, most=1e9)
        got = (h.life - n1) / N2
        used[a > b] = 0.4 + got
        print("PF3", k, a, b, left, got)
        assert (left <= 0.0 and got == pytest.approx(0.0, abs=1e-8)) or got == pytest.approx(left, rel=1e-8)
    if k == 1.0:
        assert used[True] > 1.0 > used[False]


def test_pf4_a_cross_ply_as_one_equation():
    p, T, r = law(nu=0.0), 0.125, 260.0
    E1, E2 = p.E1, p.E2

    def stress(m):
        return m * E2 * r / (2 * T * (E1 + m * E2))

    def rate(n, y):
        """y: used life for the stiffness, strength of the 90 degree plies."""
        x, rho = y
        s = stress(1.0 - 0.3 * min(x, 1.0))
        life, e = p.transverse.life(0.45 * s, 0.55 * s), s / 60.0
        return [1.0 / life, -(1.0 - e) / life]

    def fails(n, y):
        return y[1] - stress(1.0 - 0.3 * min(y[0], 1.0)) / 60.0
    fails.terminal = True
    ref = solve_ivp(rate, (0.0, 1e7), [0.0, 1.0], rtol=1e-11, atol=1e-13, events=fails, dense_output=True)
    n = float(ref.t_events[0][0])
    early = brentq(lambda v: ref.sol(v)[0] - 0.5, 0.0, n, xtol=1e-9 * n)                         # half of the stiffness curve
    off, late, half = [], [], (E1 + 0.85 * E2) / 2
    L, load = LaminateFatigue(p, [0, 90, 90, 0], T), [Block(1000, [r], ratio=0.1)]
    for share in (0.08, 0.04, 0.02):
        h = L.run(load, share=share, most=1.5 * n)
        late.append(abs(h.events[0][0] / n - 1.0))
        off.append(abs(L.run(load, share=share, most=early).stiffness[-1, 0] / half - 1.0))
        assert h.events[0][2] == "matrix"
    on = h.cycles < 0.98 * n
    x = np.minimum(ref.sol(h.cycles[on])[0], 1.0)
    E = (E1 + (1.0 - 0.3 * x) * E2) / 2
    curve = np.abs(h.stiffness[on, 0] / E - 1.0).max()
    print("PF4", n, late, off, curve, stress(1.0), stress(0.7))
    assert late[-1] < 1e-4 and curve < 1e-4
    assert abs(np.log2(off[0] / off[2]) / 2 - 2.0) < 0.3


def test_pf5_nothing_comes_back():
    rng = np.random.default_rng(5)
    for _ in range(20):
        n = int(rng.integers(1, 7))
        p = law(k=float(rng.uniform(0.5, 3)), q=float(rng.uniform(0.5, 3)))
        L = LaminateFatigue(p, rng.uniform(-90, 90, n), rng.uniform(0.1, 0.3, n))
        r = np.concatenate([rng.normal(size=3), 0.05 * rng.normal(size=3)])
        s = L.stresses(np.ones((n, 2)), r)
        r *= rng.uniform(0.4, 0.9) / p.efforts(s).max()
        h = L.run([Block(float(rng.uniform(10, 1e4)), r, ratio=float(rng.uniform(-1, 0.5))) for _ in range(int(rng.integers(1, 3)))],
                  most=2e4, share=0.05)
        size = max(float(h.dissipated[-1]), 1e-300)
        assert (np.diff(h.stiffness_left, axis=0) <= 0.0).all() and (np.diff(h.strength_left, axis=0) <= 0.0).all()
        assert (np.diff(h.along) <= 1e-12).all()
        assert (np.diff(h.dissipated) >= -1e-12 * size).all() and (np.diff(h.dissipated_in_plies) >= -1e-12 * size).all()
        assert np.abs(h.dissipated - h.dissipated_in_plies).max() <= 1e-10 * size


def test_pf6_the_same_laminate_seen_otherwise():
    angles, r = np.array([0, 45, -45, 90, 20]), np.array([900.0, 100.0, 0.0])
    load = [Block(500, r, ratio=0.1)]
    a = LaminateFatigue(PLY, np.concatenate([angles, angles[::-1]]), 0.125).run(load, most=1e7)
    b = LaminateFatigue(PLY, -np.concatenate([angles, angles[::-1]]), 0.125).run(load, most=1e7)
    other = angles[[3, 0, 4, 2, 1]]
    c = LaminateFatigue(PLY, np.concatenate([other, other[::-1]]), 0.125).run(load, most=1e7)
    d = LaminateFatigue(law(1e6), np.concatenate([angles, angles[::-1]]), 0.125e-3).run([Block(500, r * 1e3, ratio=0.1)], most=1e7)
    print("PF6", a.life, a.events[:4])
    assert a.life is not None
    for h in (b, c, d):
        assert h.life == pytest.approx(a.life, rel=1e-9)
        assert [e[2] for e in h.events] == [e[2] for e in a.events]
        np.testing.assert_allclose([e[0] for e in h.events], [e[0] for e in a.events], rtol=1e-9)


def test_pf7_a_plate_that_has_softened():
    A, B, t = 100.0, 200.0, 0.4
    L = LaminateFatigue(PLY, [90, 90, 0, 90, 90], t, rho=1.6e-9)
    # bending to and fro about the long side: the outer plies lie across and wear
    one, whole = np.array([0, 0, 0, 1.0, 0, 0]), np.ones((5, 2))
    M = 0.6 / PLY.efforts(L.stresses(whole, one))[..., 1].max()                                # 0.6 of the static strength
    h = L.run([Block(1000, M * one, ratio=-1)])
    k = int(np.argmin(np.abs(h.cycles - 0.5 * h.events[0][0])))
    new, old = L.section(whole), h.section(k)
    f = []
    for s in (new, old):
        ref = np.sort(np.concatenate([cross_ply(s.matrix, A, B, m, n).frequencies(s.mass) for m in range(4) for n in range(5) if m or n]))[:3]
        mesh = surface(A, B, 32, 64)
        w, _ = LaminatedShell(mesh, s, held(mesh, CROSS)).modes(3)
        f.append(w)
        assert np.abs(w / ref - 1.0).max() < 0.015
    print("PF7", h.cycles[k], h.stiffness_left[k].tolist(), f[1] / f[0])
    assert f[1][0] < 0.97 * f[0][0]
    broken = L.run([Block(1000, 0.97 / PLY.efforts(L.stresses(whole, one))[..., 1].max() * one, ratio=-1)], end=0.5)
    assert broken.life is not None
    with pytest.raises(ValueError, match="broken"):
        broken.section(-1)
    with pytest.raises(IndexError):
        broken.section(10 ** 6)


def test_pf8_the_edges_of_the_data():
    L = LaminateFatigue(PLY, [0, 90, 90, 0], 0.125)
    h = L.run([Block(10, [700.0], ratio=0.1)])
    assert h.life == 0.0 and h.told()["life"] == 0.0 and h.events
    h = L.run([Block(10, [1.0], ratio=0.1)], most=1e9)
    assert h.life is None and h.cycles[-1] == pytest.approx(1e9) and any("harmless" in v for v in h.beyond)
    assert h.validated is False and h.told()["validated"] is False
    # coupons "measured" with a law that bears three times as many cycles
    tests = []
    for r in (430.0, 400.0):
        life = L.run([Block(1000, [r], ratio=0.1)], most=1e9).life
        tests.append({"peak": [r], "ratio": 0.1, "life": 3.0 * life})
    table = L.against(tests)
    print("PF8", [(v["life"], v["calculated"], v["log ratio"], v["outside the data"]) for v in table])
    assert all(v["log ratio"] == pytest.approx(-math.log10(3.0), abs=0.02) for v in table)
    with pytest.raises(ValueError, match="one of ratio and valley"):
        L.run([Block(10, [1.0])])
