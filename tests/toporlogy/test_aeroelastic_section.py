"""An airfoil on two springs in a stream: divergence, flutter, gusts (docs/foundations/prereg/FD_E01_section.md)."""
from __future__ import annotations

import math
from functools import cache

import numpy as np
import pytest
import scipy.linalg as sla
from _aero_references import growing, neutral_points, plate
from scipy.special import hankel2

from toporlogy.core.unsteady_airfoil import (dryden, kussner, kussner_lags, one_minus_cosine, sears, theodorsen, von_karman, wagner,
                                             wagner_lags)
from toporlogy.fem.aeroelastic import Aeroelastic, RationalAir, TypicalSection

USUAL = dict(mass_ratio=20.0, x=0.1, r2=0.24, a=-0.2, omega_h=0.4, omega_theta=1.0)


@cache
def plate_twice(k: float, a: float) -> np.ndarray:
    """The integral equation with 200 and 400 points; its error falls as 1/n, so the two give a better value."""
    return 2 * plate(k, a, 400) - plate(k, a, 200)


def quadratic(s: TypicalSection, U: float, rho: float) -> np.ndarray:
    """p^2 of an airfoil in steady flow, from the determinant written out."""
    g = 0.5 * rho * U * U * 2 * s.b * s.slope
    e = s.b * (0.5 + s.a)
    return np.roots([s.m * s.I - s.S ** 2, s.m * (s.K_theta - g * e) + s.K_h * s.I - s.S * g, s.K_h * (s.K_theta - g * e)])


# ------------------------------------------------------------------------------------------------- SE1, SE2
def test_se1_divergence() -> None:
    rng = np.random.default_rng(5)
    worst = 0.0
    for _ in range(50):
        a, x = rng.uniform(-0.45, 0.4), rng.uniform(-0.1, 0.3)
        s = TypicalSection.of(rng.uniform(5, 100), x, rng.uniform(0.2, 0.5), a, rng.uniform(0.2, 2), 1.0, b=0.7, rho=1.2)
        U, X = s.in_stream("steady").divergence(1.2)
        V, _ = s.in_stream().divergence(1.2)
        exact = math.sqrt(2 * s.K_theta / (1.2 * 1.4 * 2 * math.pi * 0.7 * (0.5 + a)))
        worst = max(worst, abs(U[0] / exact - 1), abs(V[0] / exact - 1), abs(s.divergence_speed(1.2) / exact - 1))
        assert len(U) == len(V) == 1
        # the plunge that goes with the turn: K_h h = -lift
        assert X[0, 0] / X[1, 0] == pytest.approx(-0.6 * exact ** 2 * 1.4 * 2 * math.pi / s.K_h, rel=1e-9)
    print("SE1", worst)
    assert worst <= 1e-9
    front = TypicalSection.of(**{**USUAL, "a": -0.6})
    assert front.divergence_speed(1.0) == math.inf and len(front.in_stream().divergence(1.0)[0]) == 0


def test_se2_steady_flow_no_air_and_no_speed() -> None:
    s = TypicalSection.of(**USUAL)
    worst = 0.0
    for U in (0.5, 1.0, 1.5, 2.0, 2.5):
        got = s.in_stream("steady").roots(U, 1.0).p
        exact = np.sqrt(quadratic(s, U, 1.0) + 0j)
        exact = np.where(exact.imag < 0, -exact, exact)
        worst = max(worst, max(float(np.abs(exact - p).min() / abs(p)) for p in got))
    M, K = np.array([[s.m, s.S], [s.S, s.I]]), np.diag([s.K_h, s.K_theta])
    alone = np.sqrt(np.sort(sla.eigvalsh(K, M)))
    thin = s.in_stream().roots(1.0, 1e-13).p
    # in still air the mass of the air that moves along stays
    air = math.pi * np.array([[1.0, 0.2], [0.2, 0.125 + 0.04]])
    still = np.sqrt(np.sort(sla.eigvalsh(K, M + air)))
    slow = s.in_stream().roots(1e-7, 1.0).p
    print("SE2", worst, thin.imag / alone - 1, slow.imag / still - 1)
    assert worst <= 1e-9 and np.abs(thin.imag / alone - 1).max() <= 1e-10 and np.abs(slow.imag / still - 1).max() <= 1e-6


# ------------------------------------------------------------------------------------------------- SE3, SE4
def test_se3_the_functions() -> None:
    k = np.geomspace(1e-4, 50, 60)
    h1, h0 = hankel2(1, k), hankel2(0, k)
    C = h1 / (h1 + 1j * h0)
    from scipy.special import jv
    S = (jv(0, k) - 1j * jv(1, k)) * C + 1j * jv(1, k)
    e1, e2 = np.abs(theodorsen(1j * k) / C - 1).max(), np.abs(sears(1j * k) / S - 1).max()
    # Wagner and Kussner by the inverse transform along the imaginary axis, with the slow end taken off in closed form
    q = np.linspace(1e-7, 400.0, 4_000_001)
    F, G = theodorsen(1j * q), np.exp(-1j * q) * sears(1j * q)
    dq = np.full(len(q), q[1] - q[0])
    dq[[0, -1]] *= 0.5                                                                                   # trapezoidal rule
    tau = np.array([0.5, 2.0, 5.0, 20.0])
    # f(t) = (2/pi) int Re F sin(q t)/q dq; the part of F that stays, 1/2, has the integral 1/2
    got = np.array([0.5 + 2 / np.pi * np.sum(dq * (F.real - 0.5) * np.sinc(q * t / np.pi) * t) for t in tau])
    gust = np.array([2 / np.pi * np.sum(dq * G.real * np.sinc(q * t / np.pi) * t) for t in tau])
    print("SE3", e1, e2, "Wagner", wagner(tau), wagner(tau) - got, "Kussner", kussner(tau), kussner(tau) - gust)
    assert max(e1, e2) <= 1e-12 and np.abs(wagner(tau) - got).max() <= 1e-4 and np.abs(kussner(tau) - gust).max() <= 2e-3
    assert float(wagner(0.0)) == pytest.approx(0.5, abs=1e-9) and float(kussner(1e-12)) <= 1e-5
    assert abs(theodorsen(0.0) - 1) == 0 and abs(theodorsen(1e6j) - 0.5) <= 1e-6 and float(wagner(1e4)) == pytest.approx(1.0, abs=2e-4)
    with pytest.raises(ValueError, match="cut"):
        theodorsen(-0.1)


def test_se4_sums_of_decays() -> None:
    k = 1j * np.geomspace(1e-5, 1e3, 3000)
    F, G = theodorsen(k), np.exp(-k) * sears(k)
    out = {}
    for n in (2, 4, 8, 16):
        w, g = wagner_lags(n), kussner_lags(n)
        out[n] = float(np.abs(w(k) - F).max()), float(np.abs(g(k) - G).max())
        assert (w.weights > 0).all() and (w.rates > 0).all() and (g.weights > 0).all() and (g.rates > 0).all()
        assert w.weights.sum() == pytest.approx(0.5, abs=1e-12) and g.weights.sum() == pytest.approx(1.0, abs=1e-12)
        assert out[n][0] == pytest.approx(w.error, rel=0.02) and out[n][1] == pytest.approx(g.error, rel=0.05)
    jones = float(np.abs(1 - 0.165 * k / (k + 0.0455) - 0.335 * k / (k + 0.3) - F).max())
    tau = np.linspace(0.1, 40, 50)
    print("SE4", out, "Jones", jones, "in time", np.abs(wagner_lags(8).after(tau) - wagner(tau)).max())
    assert out[2][0] <= jones and out[8][0] <= 1e-3 and out[16][0] <= 1e-4 and out[16][1] <= 1e-3
    assert np.abs(wagner_lags(8).after(tau) - wagner(tau)).max() <= 1e-3


# ------------------------------------------------------------------------------------------------- SE5
def test_se5_forces_from_the_vorticity_on_the_plate() -> None:
    worst = 0.0
    for a in (-0.5, -0.2, 0.3):
        s = TypicalSection.of(**{**USUAL, "a": a})
        for k in (0.03, 0.3, 1.0, 2.5):
            A = plate_twice(k, a)
            worst = max(worst, float(np.abs(s.air(1j * k) - A).max() / np.abs(A).max()))
    print("SE5", worst)
    assert worst <= 1e-4


# ------------------------------------------------------------------------------------------------- SE6
@pytest.mark.parametrize("which", [0, 1, 2])
def test_se6_flutter_against_the_plate(which: int) -> None:
    """Speed and frequency at which nothing grows or falls, by the reduced frequency and the integral equation."""
    given = [USUAL, dict(mass_ratio=60.0, x=0.2, r2=0.25, a=-0.3, omega_h=0.7, omega_theta=1.0),
             dict(mass_ratio=8.0, x=0.3, r2=0.35, a=-0.35, omega_h=0.6, omega_theta=1.0)][which]
    s = TypicalSection.of(**given)
    points = neutral_points(given["mass_ratio"], given["x"], given["r2"], given["a"], given["omega_h"], 1.0, np.linspace(0.05, 1.5, 30),
                            plate_twice)
    m = s.in_stream()
    top = 1.2 * points[0][0]
    r = m.flutter(1.0, np.linspace(0.05, 1.0, 12) * top)
    c = r.first
    assert c is not None
    below, above = m.roots(0.98 * c.speed, 1.0), m.roots(1.02 * c.speed, 1.0)
    print("SE6", which, c.speed, points, c.speed / points[0][0] - 1, c.omega / points[0][1] - 1, "residual", c.residual, c.bracket, c.counts,
          below.damping, above.damping, "margin", below.margin, r.text())
    assert c.kind == "flutter" and c.begins and c.counts == (0, 2) and c.residual <= 1e-12
    assert abs(c.speed / points[0][0] - 1) <= 1e-4 and abs(c.omega / points[0][1] - 1) <= 1e-4
    assert below.damping.min() > 0 > above.damping.min() and below.certain and below.residual.max() <= 1e-12
    if which == 0:                                       # Hodges and Pierce print 2.165 and 0.6545 with an approximation of C (memory)
        assert abs(c.speed / 2.165 - 1) <= 0.03 and abs(c.omega / 0.6545 - 1) <= 0.03


def test_se7_the_sum_of_decays_and_the_exact_function() -> None:
    """The flutter speed of the states alone moves with the number of decays; the reported one does not."""
    s, exact, alone = TypicalSection.of(**USUAL), {}, {}
    for n in (2, 4, 8, 16):
        m = s.in_stream(terms=n)
        exact[n] = m.flutter(1.0, [1.5, 2.0, 2.5]).first.speed
        alone[n] = Aeroelastic(m.M, m.K, m.lags, m.lags, m.b).flutter(1.0, [1.5, 2.0, 2.5]).first.speed / exact[n] - 1
    print("SE7", exact, alone)
    assert np.ptp(list(exact.values())) <= 1e-9 * exact[8] and abs(alone[8]) <= 1e-3 and abs(alone[16]) <= 1e-4


# ------------------------------------------------------------------------------------------------- SE8
def test_se8_the_number_that_grows() -> None:
    """Counted by the states and by the turn of the exact determinant, for 40 sections at three speeds each."""
    rng, wrong, unsure, seen = np.random.default_rng(11), 0, 0, []
    for _ in range(40):
        a, x = rng.uniform(-0.45, 0.4), rng.uniform(-0.2, 0.4)
        s = TypicalSection.of(rng.uniform(4, 100), x, rng.uniform(0.2, 0.5), a, rng.uniform(0.2, 2), 1.0)
        m = s.in_stream()
        for f in (0.5, 0.95, 1.3):
            U = f * s.divergence_speed(1.0)
            r = m.roots(U, 1.0)
            n = growing(lambda p, U=U, m=m: complex(np.linalg.det(m.matrix(p, U, 1.0))), 1e4 * max(1.0, U))
            seen.append(n)
            unsure += not r.certain
            wrong += r.certain and n != r.grow
    print("SE8", "wrong", wrong, "not claimed", unsure, "numbers", np.bincount(seen))
    assert wrong == 0 and unsure <= 6 and len(set(seen)) >= 3


# ------------------------------------------------------------------------------------------------- SE9
def test_se9_flutter_that_begins_and_ends() -> None:
    """Steady flow: two motions meet, grow and part again; the speeds from the discriminant of the quadratic equation."""
    s = TypicalSection.of(22.3, 0.141, 0.463, -0.162, 1.066, 1.0)

    def gap(U: float) -> float:
        z = quadratic(s, U, 1.0)
        return float(((z[0] - z[1]) ** 2).real)
    from scipy.optimize import brentq
    U = [brentq(gap, 1.0, 2.0, xtol=1e-14), brentq(gap, 2.5, 3.6, xtol=1e-14)]
    r = s.in_stream("steady").flutter(1.0, np.linspace(0.5, 4.5, 21))
    print("SE9", U, r.text())
    assert [(c.kind, c.begins) for c in r.points] == [("flutter", True), ("flutter", False), ("divergence", True)]
    assert abs(r.points[0].speed / U[0] - 1) <= 1e-6 and abs(r.points[1].speed / U[1] - 1) <= 1e-6
    assert r.points[2].speed == pytest.approx(s.divergence_speed(1.0), rel=1e-12)
    none = s.in_stream("steady").flutter(1.0, [0.5, 1.0])
    assert none.first is None and "no motion grows at any of them" in none.text() and "2 speeds from 0.5 to 1" in none.text()


def test_se10_motions_keep_their_names() -> None:
    """The frequencies of plunge and pitch cross; each branch stays the same motion."""
    s = TypicalSection.of(40.0, 0.0, 0.25, -0.4, 0.8, 1.0)
    m, U = s.in_stream(), np.linspace(0.1, 5.0, 50)
    b = m.follow(1.0, U)
    f = np.abs(b.p.imag)
    crossed = f[0, 0] < f[0, 1] and np.nanmax(f[:, 0] - f[:, 1]) > 0
    step = np.nanmax(np.abs(np.diff(b.p, axis=0)), axis=0)
    apart = max(float(np.abs(m.roots(float(u), 1.0).p - q).min()) for u, q in zip(U, b.p[:, 1], strict=True) if np.isfinite(q))
    pitch, far = m.follow(1.0, U), m.follow(1.0, [0.1, 7.0])
    print("SE10", b.p[[0, -1]], "crossed", crossed, "largest step", step, "from the list", apart, b.ends, far.ends)
    assert crossed and step.max() <= 0.1 and apart <= 1e-9 and np.array_equal(pitch.p, b.p, equal_nan=True)


# ------------------------------------------------------------------------------------------------- SE11
def test_se11_lift_after_a_sudden_change() -> None:
    """An airfoil that is held: its angle changes at once (Wagner), it enters a gust with a sharp edge (Kussner)."""
    s = TypicalSection(0.5, -0.1, 1.0, 0.0, 1.0, 1e12, 1e12, 2e6, 2e6)                               # springs that hardly give way
    m = s.in_stream(terms=16, gust_terms=16)
    U, rho = 30.0, 1.2
    t = np.linspace(0.0, 0.5, 5001)
    tau = U * t / s.b
    turn = 0.01
    r = m.response(U, rho, t, force=lambda t: np.outer(np.ones(len(t)), [0.0, s.K_theta * turn]), start=([0.0, turn], [0.0, 0.0]))
    lift = -r.air[:, 0] / (0.5 * rho * U * U * 2 * s.b * 2 * math.pi * turn)
    g = m.response(U, rho, t, gust=lambda t: np.where(t > 0, 1.0, 0.0) + (t == 0))
    push = -g.air[:, 0] / (0.5 * rho * U * 2 * s.b * 2 * math.pi)
    i = tau >= 0.2
    moment = g.air[i, 1] / -g.air[i, 0]
    print("SE11", np.abs(lift - wagner(tau))[i].max(), np.abs(push - kussner(tau))[i].max(), moment.min(), moment.max())
    assert np.abs(lift - wagner(tau))[i].max() <= 1e-3 and np.abs(push - kussner(tau))[i].max() <= 3e-3
    assert np.abs(moment / (0.5 * 0.4) - 1).max() <= 1e-6                                    # it acts at the quarter of the chord


# ------------------------------------------------------------------------------------------------- SE12
def test_se12_a_gust_in_time_and_in_frequency() -> None:
    """A single gust on a section below its flutter speed: states in time, and the exact functions over all frequencies."""
    s = TypicalSection.of(**USUAL)
    m = s.in_stream(terms=16, gust_terms=16)
    U, w = 1.4, one_minus_cosine(0.05, 20.0, 1.4)
    n, T = 2 ** 15, 1200.0
    t = np.arange(n) * T / n
    r = m.response(U, 1.0, t, w)
    W = np.fft.rfft(w(t)) * T / n
    om = 2 * np.pi * np.arange(len(W)) / T
    H = np.zeros((len(om), 2), complex)
    H[0] = np.real(np.linalg.solve(m.matrix(0.0, U, 1.0), 0.5 * U * 2 * 2 * math.pi * np.array([-1.0, 0.3])))
    keep = om < 40.0
    H[1:][keep[1:]] = m.gain(om[1:][keep[1:]], U, 1.0)
    q = np.fft.irfft(H * W[:, None], n, axis=0) * n / T
    err = np.abs(r.q - q).max(axis=0) / np.abs(q).max(axis=0)
    # half the step, half the number of decays
    fine = m.response(U, 1.0, np.arange(2 * n) * T / (2 * n), w).q[::2]
    few = s.in_stream(terms=4, gust_terms=4).response(U, 1.0, t, w)
    print("SE12", err, "step", np.abs(fine - r.q).max() / np.abs(r.q).max(), "four decays", np.abs(few.q - r.q).max(axis=0) / np.abs(r.q).max(axis=0),
          "energy", np.abs(r.energy[:, 0] - r.energy[:, 1] + r.energy[:, 2]).max() / r.energy.max(), "left", np.abs(r.q[-1]).max())
    assert err.max() <= 0.005 and np.abs(fine - r.q).max() <= 1e-4 * np.abs(r.q).max()
    assert np.abs(r.energy[:, 0] - r.energy[:, 1] + r.energy[:, 2]).max() <= 1e-3 * r.energy.max()


def test_se13_no_air_keeps_the_energy() -> None:
    s = TypicalSection.of(**USUAL)
    r = s.in_stream().response(1.0, 0.0, np.linspace(0, 200, 4001), start=([0.1, -0.05], [0.0, 0.02]))
    d = TypicalSection(s.b, s.a, s.m, s.S, s.I, s.K_h, s.K_theta, 0.4, 0.1).in_stream().response(1.0, 0.0, np.linspace(0, 200, 40001),
                                                                                                    start=([0.1, -0.05], [0.0, 0.02]))
    gap = np.abs(d.energy[:, 0] + d.energy[:, 2] - d.energy[0, 0]).max() / d.energy[0, 0]
    print("SE13", np.ptp(r.energy[:, 0]) / r.energy[0, 0], gap)
    assert np.ptp(r.energy[:, 0]) <= 1e-10 * r.energy[0, 0] and gap <= 1e-4


# ------------------------------------------------------------------------------------------------- SE14, SE15
def test_se14_the_load_of_a_gust_on_an_airfoil_that_may_rise() -> None:
    """Largest acceleration over that of a sudden full lift, for a gust of 25 chords, beside the rule 0.88 mu/(5.3 + mu)."""
    out = {}
    for mu in (10.0, 30.0, 100.0):
        b, slope, U, rho = 1.0, 2 * math.pi, 50.0, 1.0
        m = mu * rho * (2 * b) ** 2 * slope / 2                                                       # mu = 2 m/(rho c^2 slope)
        s = TypicalSection(b, 0.0, m, 0.0, m, 0.0, m * 1e6)
        r = s.in_stream(terms=8, gust_terms=16).response(U, rho, np.linspace(0, 3.0, 12001), one_minus_cosine(1.0, 50.0 * b, U))
        out[mu] = float(np.max(-r.acceleration[:, 0]) / (0.5 * rho * U * 2 * b * slope / m)), 0.88 * mu / (5.3 + mu)
    print("SE14", out)
    assert all(abs(a / rule - 1) <= 0.05 for a, rule in out.values())


def test_se15_turbulence() -> None:
    w = np.geomspace(1e-6, 1e6, 400001)
    for shape in (dryden, von_karman):
        P = shape(w, 1.5, 300.0, 100.0)
        total = float(np.sum(0.5 * np.diff(w) * (P[1:] + P[:-1])))
        print("SE15", shape.__name__, total / 2.25)
        assert total == pytest.approx(2.25, rel=2e-3)
    # Dryden's gust is white noise through a filter: covariance from Lyapunov's equation
    s = TypicalSection.of(**USUAL)
    m = s.in_stream(terms=8, gust_terms=16)
    U, sigma, L = 1.4, 0.05, 30.0
    A = m.states(U, 1.0)
    G, lag = m.gust
    n, N, g = 2, len(A), len(lag.rates)
    T = L / U
    F = np.array([[0.0, 1.0], [-1 / T ** 2, -2 / T]])                                # w = sigma sqrt(L/(pi U)) (1 + sqrt3 T p)/(1 + T p)^2 n
    out = sigma * math.sqrt(T / math.pi) / T ** 2 * np.array([1.0, math.sqrt(3) * T])
    mass = np.linalg.inv(m.M - 0.5 * U * U / U ** 2 * m.lags.A2)
    Z = np.zeros((N + g + 2, N + g + 2))
    Z[:N, :N], Z[N:N + g, N:N + g], Z[N + g:, N + g:] = A, -U * np.diag(lag.rates), F
    Z[n:2 * n, N:N + g] = 0.5 * U * np.outer(mass @ G, lag.weights * lag.rates)
    Z[N:N + g, N + g:] = U * out
    B = np.zeros((N + g + 2, 1))
    B[-1] = 1.0
    P = sla.solve_continuous_lyapunov(Z, -math.pi * B @ B.T)                          # one-sided spectrum 1 of the noise over omega
    exact = np.sqrt(np.diag(P)[:4])
    w = np.linspace(1e-4, 20.0, 40001)
    got = np.concatenate([m.rms(lambda x: dryden(x, sigma, L, U), U, 1.0, w, k) for k in (0, 1)])
    print("SE15", got, exact, got / exact - 1)
    assert np.abs(got / exact - 1).max() <= 0.01


# ------------------------------------------------------------------------------------------------- SE16
def test_se16_refusals() -> None:
    with pytest.raises(ValueError, match="no body has"):
        TypicalSection(1.0, 0.0, 1.0, 2.0, 1.0, 1.0, 1.0)
    with pytest.raises(ValueError, match="must be > 0"):
        TypicalSection(1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
    s = TypicalSection.of(**USUAL)
    m = s.in_stream()
    with pytest.raises(ValueError, match="steady or unsteady"):
        s.in_stream("fast")
    with pytest.raises(ValueError, match="no forces of a gust"):
        s.in_stream("steady").gain(1.0, 1.0, 1.0)
    with pytest.raises(ValueError, match="at least two speeds"):
        m.flutter(1.0, [1.0])
    with pytest.raises(ValueError, match="even, growing"):
        m.response(1.0, 1.0, np.array([0.0, 1.0, 3.0]))
    with pytest.raises(ValueError, match="terms"):
        s.in_stream(terms=5)
    with pytest.raises(ValueError, match="not positive"):
        Aeroelastic(-np.eye(2), np.eye(2), s.air, s.air.lags(), 1.0)
    with pytest.raises(ValueError, match="frequency 0 is required"):
        RationalAir.fit([0.1, 0.2], np.zeros((2, 2, 2)), [0.1])


@pytest.mark.xfail(strict=True, reason="pre-registered SE16 FAILED on the first run: a fit with three decays misses the forces by 0.38 "
                   "(limit 0.05 of forces of about 10); six decays are met in SE17")
def test_se16_a_fit_with_three_decays() -> None:
    s, k = TypicalSection.of(**USUAL), np.array([0.0, 0.1, 0.3, 0.6, 1.0, 1.5])
    fit = RationalAir.fit(k, np.array([s.air(1j * q) for q in k]), [0.1, 0.4, 0.8])
    err = max(float(np.abs(fit(1j * q) - s.air(1j * q)).max()) for q in (0.05, 0.2, 0.8, 1.2))
    print("SE16 fit with common decays", err)
    assert err <= 0.05


def test_se17_a_fit_with_six_decays() -> None:
    s, k = TypicalSection.of(**USUAL), np.array([0.0, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5])
    fit = RationalAir.fit(k, np.array([s.air(1j * q) for q in k]), wagner_lags(6).rates)
    q = np.linspace(0, 1.5, 151)
    off = fit.off(q, np.array([s.air(1j * x) for x in q]))
    speed = Aeroelastic(np.array([[s.m, s.S], [s.S, s.I]]), np.diag([s.K_h, s.K_theta]), s.air, fit, 1.0).flutter(1.0, [1.5, 2.0, 2.5]).first.speed
    alone = Aeroelastic(np.array([[s.m, s.S], [s.S, s.I]]), np.diag([s.K_h, s.K_theta]), fit, fit, 1.0).flutter(1.0, [1.5, 2.0, 2.5]).first.speed
    print("SE17", off, speed, alone / speed - 1)
    assert off <= 0.005 and abs(alone / speed - 1) <= 0.005 and np.allclose(fit(0.0), s.air(0.0))
