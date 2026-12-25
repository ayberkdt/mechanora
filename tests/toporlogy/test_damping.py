"""DY10: damping models in the frequency, pole and time domain (prereg DY10_damping.md)."""
from __future__ import annotations

import math
from typing import Any

import mpmath as mp
import numpy as np
import pytest
import scipy.integrate as sint
import scipy.linalg as sla
import scipy.optimize as sopt

from toporlogy.core.damping import (
    ConstantLoss,
    FractionalZener,
    KelvinVoigt,
    Relaxation,
    StructuralLoss,
    active_bands,
    caughey,
    energy_loss,
    internal_variables,
    loss_factor,
    oscillator_poles,
    relaxation_fit,
    relaxation_spread,
    structural_precursor,
)
from toporlogy.core.fractional import fractional_zener_modulus
from toporlogy.core.viscoelastic import PronySeries
from toporlogy.solvers.polynomial_eigen import quadratic_modes

RNG = np.random.default_rng
SERIES = PronySeries(2.0, np.array([1.0, 3.0, 0.5]), np.array([1e-2, 0.7, 40.0]))


def from_loss(loss: Any, w: float) -> float:
    """E'(ω) − E'(0) from E'' alone (Kramers and Kronig), by quadrature with the principal value."""
    def f(x: float) -> float:
        return -float(loss(x)) / (x * (x + w))
    near = sint.quad(f, w / 2, 2 * w, weight="cauchy", wvar=w, epsabs=0, epsrel=1e-11, limit=400)[0]

    def outside(u: float) -> float:                                                             # x = e^u
        x = math.exp(u)
        return float(loss(x)) / (w * w - x * x)
    low = sint.quad(outside, math.log(w) - 200, math.log(w / 2), epsabs=0, epsrel=1e-11, limit=2000)[0]
    high = sint.quad(outside, math.log(2 * w), math.log(w) + 40, epsabs=0, epsrel=1e-11, limit=2000)[0]
    return 2 * w * w / math.pi * (near + low + high)


def test_dm1_models_and_causality() -> None:
    """Values against the formulas of the material modules, derivatives, constant loss factor; stiffness from loss alone."""
    w = np.logspace(-6, 6, 60)
    r = Relaxation(SERIES)
    z = FractionalZener(1.0, 4.0, 0.3, 0.45)
    a = np.abs(r(1j * w) * 2.0 / SERIES.complex_modulus(w) - 1).max()
    b = np.abs(z(1j * w) / fractional_zener_modulus(w, 1.0, 4.0, 0.3, 0.45) - 1).max()
    c = ConstantLoss(0.2, 3.0)
    flat = np.abs(loss_factor(c, w) / 0.2 - 1).max()
    rng = RNG(0)
    slope = []
    for m in (r, z, c, KelvinVoigt(0.3)):
        for _ in range(8):
            s = complex(rng.normal(), rng.normal()) * 10 ** rng.uniform(-2, 2)
            if s.real < 0 and abs(s.imag) < 0.3 * abs(s):                                       # keep off the cut and the poles
                s = complex(-s.real, s.imag)
            h = 1e-3 * abs(s)
            fd = (8 * (m(s + h) - m(s - h)) - (m(s + 2 * h) - m(s - 2 * h))) / (12 * h)
            slope.append(abs(m.rate(s) / fd - 1))
    kk = []
    for m, rest in ((r, r.terms[0]), (z, 1.0), (c, 0.0)):
        for x in (0.1, 1.3, 20.0):
            kk.append(abs((rest + from_loss(lambda y, m=m: m(1j * y).imag, x)) / m(1j * x).real - 1))
    decade = c(30j).real / c(3j).real
    shift = np.abs(r.shifted(7.0)(1j * w) / r(7j * w) - 1).max(), np.abs(z.shifted(7.0)(1j * w) / z(7j * w) - 1).max(), \
        np.abs(c.shifted(7.0)(1j * w) / c(7j * w) - 1).max()
    print("DM1", a, b, "loss factor", flat, "rates", max(slope), "stiffness from loss", max(kk), "per decade", decade, "shift", shift)
    assert max(a, b, flat, *shift) <= 1e-12 and max(slope) <= 1e-9 and max(kk) <= 1e-6
    assert abs(decade - 10 ** (2 * math.atan(0.2) / math.pi)) <= 1e-12 and StructuralLoss(0.2)(30j).real == 1.0


def step_response(t: float, lam: float, series: PronySeries) -> float:
    """Displacement of the oscillator under a unit step, by numerical inversion of its Laplace transform (mpmath)."""
    with mp.workdps(30):
        def X(s: Any) -> Any:
            g = series.inf + sum(m * s * u / (1 + s * u) for m, u in zip(map(mp.mpf, series.amplitudes), map(mp.mpf, series.taus), strict=True))
            return 1 / (s * (s * s + lam * g))
        return float(mp.invertlaplace(X, t, method="talbot", degree=60))


def test_dm2_time_from_poles() -> None:
    """The step response is the sum over the poles; the same system with its branches as unknowns gives the same history and
    the same transfer function."""
    lam, m = 5.0, Relaxation(SERIES, 1.0)
    s = oscillator_poles(m, lam)
    res = 1.0 / (s * (2 * s + lam * m.rate(s)))
    t = np.array([0.05, 0.3, 1.0, 2.5, 7.0])
    x = np.array([(res * np.exp(s * u)).sum().real for u in t]) + 1.0 / (lam * m(0.0).real)
    ref = np.array([step_response(u, lam, SERIES) for u in t])
    M, C, K = internal_variables(np.eye(1), None, [(np.array([[math.sqrt(lam)]]), m)])
    M, C, K = M.toarray(), C.toarray(), K.toarray()
    n = len(K) - 1

    def rhs(_: float, y: np.ndarray) -> np.ndarray:
        u, v, z = y[0], y[1], y[2:]
        return np.concatenate([[v, 1.0 - K[0, 0] * u - K[0, 1:] @ z], -(K[1:, 1:] @ z + K[1:, 0] * u) / np.diag(C)[1:]])
    sol = sint.solve_ivp(rhs, (0, 7), np.zeros(n + 2), t_eval=t, method="DOP853", rtol=1e-12, atol=1e-14).y[0]
    w = np.logspace(-3, 3, 13)
    H = [np.linalg.solve(-q * q * M + 1j * q * C + K, np.eye(len(K))[:, 0])[0] * (lam * m(1j * q) - q * q) - 1 for q in w]
    print("DM2 poles", s, "inversion", np.abs(x / ref - 1).max(), "ODE", np.abs(sol / ref - 1).max(), "transfer function", np.abs(H).max())
    assert np.abs(x / ref - 1).max() <= 1e-10 and np.abs(sol / ref - 1).max() <= 1e-9 and np.abs(H).max() <= 1e-11


def test_dm3_poles_of_structures() -> None:
    """All poles of a body of one material from its undamped modes; two materials: the estimate from energies is of first
    order in the loss factor."""
    rng = RNG(1)
    A = rng.normal(size=(6, 6))
    K = A @ A.T + np.eye(6)
    L, m = np.linalg.cholesky(K), Relaxation(PronySeries(1.0, np.array([0.4, 0.9]), np.array([0.05, 0.6])))
    q = quadratic_modes(*(x.toarray() for x in internal_variables(np.eye(6), None, [(L, m)])))
    mine = np.concatenate([oscillator_poles(m, x) for x in np.linalg.eigvalsh(K)])
    got = q.eigenvalue[np.isfinite(q.eigenvalue)]
    cost = np.abs(got[:, None] - mine[None, :])
    err = float((cost.min(0) / np.abs(mine)).max()), len(got), len(mine)
    n = 12                                                                                   # a chain, the upper third is soft and lossy
    D = np.diag(np.ones(n)) - np.diag(np.ones(n - 1), -1)
    soft = np.r_[np.zeros(8), np.ones(4)]
    L1, L2 = D.T @ np.diag(1 - soft)[:, :8], D.T @ np.diag(np.sqrt(0.3 * soft))[:, 8:]
    K1 = L1 @ L1.T
    lam, Phi = sla.eigh(K1 + L2 @ L2.T)
    U = np.array([Phi[:, 0] @ K1 @ Phi[:, 0], ((L2.T @ Phi[:, 0]) ** 2).sum()])
    errs = []
    etas = np.array([0.03, 0.1, 0.3])
    for e in etas:
        w = math.sqrt(lam[0])
        part = Relaxation(PronySeries(1.0 - e / 2, np.array([e]), np.array([1 / w])), 1.0)       # loss ~ e/2, stiffness 1 at w
        eta, k = energy_loss(U, [KelvinVoigt(0.0), part], w)
        s = quadratic_modes(*(x.toarray() for x in internal_variables(np.eye(n), None, [(L1, None), (L2, part)])),
                            left=False).eigenvalue
        p = s[np.isfinite(s) & (s.imag > 0)][np.argmin(np.abs(s[np.isfinite(s) & (s.imag > 0)] - 1j * w))]
        errs.append(abs(-2 * p.real / abs(p) / eta - 1))
    order = np.polyfit(np.log(etas), np.log(errs), 1)[0]
    print("DM3 all poles", err, "stable", got.real.max(), "energies: errors", errs, "order", order)
    assert err[0] <= 1e-9 and err[1] == err[2] == 24 and got.real.max() < 0 and 0.8 <= order <= 2.3 and errs[0] <= 0.02


def bands_by_roots(A: np.ndarray, tau: np.ndarray) -> list[tuple[float, float]]:
    """The same bands from the roots of the numerator in x = ω² with 80 digits."""
    with mp.workdps(80):
        a, t = [mp.mpf(float(v)) for v in A], [mp.mpf(float(v)) for v in tau]
        P = [mp.mpf(0)] * len(a)
        for i in range(len(a)):
            q = [mp.mpf(1)]
            for j in range(len(a)):
                if j != i:
                    q = [(q[k] if k < len(q) else 0) + (q[k - 1] * t[j] ** 2 if k else 0) for k in range(len(q) + 1)]
            P = [p + a[i] * t[i] * c for p, c in zip(P, q, strict=True)]
        r = mp.polyroots(P[::-1], maxsteps=2000, extraprec=2000)
        x = sorted(mp.re(z) for z in r if abs(mp.im(z)) < mp.mpf(10) ** -40 * abs(z) and mp.re(z) > 0)
        e = [mp.mpf(0), *x]
        f = [sum(ai * ti / (1 + y * ti ** 2) for ai, ti in zip(a, t, strict=True)) for y in [(p + q) / 2 for p, q in zip(e[:-1], e[1:], strict=True)] + [e[-1] * 2 + 1]]
        ends = [float(mp.sqrt(v)) for v in e] + [math.inf]
    return [(ends[i], ends[i + 1]) for i in range(len(f)) if f[i] < 0]


def test_dm4_passive_or_not() -> None:
    """Bands of negative damping against the roots of a polynomial with 80 digits; one that a grid does not see; the work of a
    cycle in such a band."""
    rng = RNG(2)
    worst, bands = 0.0, 0
    for _ in range(200):
        n = int(rng.integers(2, 7))
        tau, A = 10 ** rng.uniform(-3, 3, n), rng.normal(size=n)
        mine, ref = active_bands(A, tau), bands_by_roots(A, tau)
        assert len(mine) == len(ref), (A, tau, mine, ref)
        bands += len(ref)
        for p, q in zip(mine, ref, strict=True):
            for x, y in zip(p, q, strict=True):
                worst = max(worst, 0.0 if x == y else abs(x / y - 1))
    tau = 1.01 * np.array([0.5, 1.0, 2.0])                                                     # the middle term just wins at ω = 1/1.01
    middle = -1.6
    narrow = active_bands([1.0, middle - 1e-7, 1.0], tau)
    grid = np.logspace(-2, 2, 401)
    seen = (np.imag(1j * grid[:, None] * tau / (1 + 1j * grid[:, None] * tau)) @ np.array([1.0, middle - 1e-7, 1.0]) < 0).sum()
    A = np.array([1.0, -1.8, 1.0])
    (lo, hi), = active_bands(A, tau)
    w = math.sqrt(lo * hi)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:                                             # branch stresses and work
        rate = w * math.cos(w * t)
        return np.append(A * rate - y[:3] / tau, (y[:3].sum() + 5 * math.sin(w * t)) * rate)
    T = 2 * math.pi / w
    y = sint.solve_ivp(rhs, (0, 13 * T), np.zeros(4), t_eval=[12 * T, 13 * T], method="DOP853", rtol=1e-11, atol=1e-12).y[3]
    work, want = y[1] - y[0], math.pi * float((A * w * tau / (1 + (w * tau) ** 2)).sum())
    print("DM4 worst end", worst, "bands", bands, "narrow", narrow, "seen by 401 points", seen, "work", work, want)
    assert worst <= 1e-8 and bands >= 100 and len(narrow) == 1 and seen == 0 and abs(work / want - 1) <= 1e-6 and work < 0
    assert active_bands([1.0, 0.0], [1.0, 2.0]) == [] and active_bands([-1.0], [1.0]) == [(0.0, math.inf)]


def impulse(model: Any, t: float) -> float:
    """h(t) of m = k = 1 by the Fourier integral over the positive axis, turned into the quadrant where it decays."""
    def f(y: float) -> float:                                                                   # t < 0: ω = −iy; t > 0: ω = iy
        w = -1j * y if t < 0 else 1j * y
        g = model(w)
        return float(((-1j if t < 0 else 1j) * np.exp(1j * w * t) / (g - w * w)).real) / math.pi
    return float(sint.quad(f, 0, np.inf, epsabs=1e-13, epsrel=1e-11, limit=500)[0])


def test_dm5_before_the_impulse() -> None:
    """The closed form of the precursor against the Fourier integral; the causal model with the same loss factor has none."""
    rows = []
    for eta in (0.01, 0.1, 0.5):
        num = impulse(lambda w, e=eta: 1 + 1j * e, -1e-9)
        c = ConstantLoss(eta, 1.0)
        before = impulse(lambda w, c=c: c(1j * w), -0.3)                                        # ω = −iy: s = iω = y > 0
        rows.append((eta, structural_precursor(eta), num / structural_precursor(eta) - 1, structural_precursor(eta) / (-eta / 4) - 1, before))
    print("DM5", rows)
    assert max(abs(r[2]) for r in rows) <= 1e-7 and max(abs(r[4]) for r in rows) <= 1e-12 and abs(rows[0][3]) <= 1e-3


def test_dm6_data() -> None:
    """A series is recovered; data with structural damping cannot be fitted by any relaxing solid; the bound of the spread
    against repeated fits; two close times are not identified."""
    w = np.logspace(-3, 3, 61)
    fit, miss = relaxation_fit(w, SERIES.complex_modulus(w), np.concatenate([SERIES.taus, np.logspace(-2.7, 3.2, 7)]))
    f4 = np.logspace(-2, 2, 41)
    stay = [relaxation_fit(f4, StructuralLoss(0.3)(1j * f4), np.logspace(-6, 6, 12 * n + 1))[1].max() for n in (2, 4, 8)]
    good = [relaxation_fit(f4, ConstantLoss(0.3, 1.0)(1j * f4), np.logspace(-6, 6, 12 * n + 1))[1].max() for n in (1, 2, 4)]
    s = PronySeries(1.0, np.array([0.5, 0.8]), np.array([0.05, 2.0]))
    v = np.logspace(-2, 3, 40)
    b = relaxation_spread(s, v, 0.01)
    G, rng = s.complex_modulus(v), RNG(3)
    x0 = np.log([1.0, 0.5, 0.8, 0.05, 2.0])

    def model(x: np.ndarray) -> np.ndarray:
        q = np.exp(x)
        z = 1j * v[:, None] * q[3:]
        return np.asarray(q[0] + (q[1:3] * z / (1 + z)).sum(1))
    out = []
    for _ in range(300):
        d = G + 0.01 * np.abs(G) * (rng.normal(size=v.size) + 1j * rng.normal(size=v.size))

        def misfit(x: np.ndarray, d: np.ndarray = d) -> np.ndarray:
            e = (model(x) - d) / (0.01 * np.abs(G))
            return np.concatenate([e.real, e.imag])
        out.append(sopt.least_squares(misfit, x0, method="lm").x)
    ratio = np.std(out, axis=0, ddof=1) / np.concatenate([[b.inf], b.amplitudes, b.taus])
    close = relaxation_spread(PronySeries(1.0, np.array([0.5, 0.5]), np.array([1.0, 1.5])), v, 0.01)
    print("DM6 misfit", miss.max(), "structural", stay, "constant loss", good, "spread / bound", ratio, "bound", b, "close times", close)
    assert miss.max() <= 1e-7 and min(stay) >= 0.05 and good[-1] <= 1e-3 and np.abs(ratio - 1).max() <= 0.15
    assert np.abs(fit.complex_modulus(w) / SERIES.complex_modulus(w) - 1).max() <= 1e-7 and b.known == 5
    assert min(close.amplitudes.min(), close.taus.min()) >= 0.3 and close.known <= 3


def test_dm7_prescribed_ratios() -> None:
    """Caughey: prescribed values, Rayleigh, the matrix, the band of negative damping in closed form, and growth there."""
    rng = RNG(4)
    w = np.sort(rng.uniform(1, 30, 5))
    z = rng.uniform(0.005, 0.05, 5)
    c = caughey(w, z)
    hit = np.abs(c.ratio(w) / z - 1).max() / c.condition
    r = caughey([2.0, 5.0], [0.02, 0.03])
    al, be = r.coefficients
    ray = abs((al / 2 + be * 2) / 2 / 0.02 - 1), abs((al / 5 + be * 5) / 2 / 0.03 - 1)
    t = caughey([1.0, 2.0, 3.0], [0.05] * 3)
    (lo, hi), = t.negative()
    edge = lo / math.sqrt((25 + math.sqrt(769)) / 2) - 1
    A = rng.normal(size=(5, 5))
    M = A @ A.T + np.eye(5)
    Q = sla.eigh(np.diag(rng.uniform(1, 2, 5)), M)[1]
    lam = np.array([1.0, 2.0, 3.0, 5.0, 6.0]) ** 2
    K = M @ Q @ np.diag(lam) @ Q.T @ M
    C = sum(a * M @ np.linalg.matrix_power(np.linalg.solve(M, K), b) for b, a in enumerate(t.coefficients))
    q = quadratic_modes(M, C, K, left=False)
    p = q.eigenvalue[q.eigenvalue.imag > 0]
    p = p[np.argsort(np.abs(p))]
    ratio = np.abs(-p.real / np.abs(p) - t.ratio(np.sqrt(lam))).max()
    print("DM7 prescribed", hit, "condition", c.condition, "Rayleigh", ray, "edge", edge, hi, "poles", p, ratio)
    assert hit <= 1e-14 and max(ray) <= 1e-14 and abs(edge) <= 1e-12 and hi == math.inf and r.negative() == []
    assert ratio <= 1e-10 and (p.real[:4] < 0).all() and p.real[4] > 0


def test_dm8_refusals() -> None:
    """What has no meaning is refused."""
    with pytest.raises(ValueError, match="harmonic motion only"):
        StructuralLoss(0.1)(1.0 + 1j)
    with pytest.raises(ValueError, match="harmonic motion only"):
        oscillator_poles(StructuralLoss(0.1), 1.0)
    for bad in (lambda: KelvinVoigt(-1.0), lambda: StructuralLoss(-0.1), lambda: ConstantLoss(0.1, 0.0), lambda: FractionalZener(1, 1, 1, 1.5),
                lambda: Relaxation(SERIES, 0.0), lambda: active_bands([1.0], [0.0]), lambda: caughey([1.0, 1.0], [0.1, 0.1]),
                lambda: energy_loss([0.0], [KelvinVoigt(0.1)], 1.0), lambda: oscillator_poles(KelvinVoigt(0.1), 0.0),
                lambda: relaxation_fit([1.0], [0.0], [1.0]), lambda: relaxation_spread(SERIES, [1.0], 0.0)):
        with pytest.raises(ValueError):
            bad()
    with pytest.raises(ValueError, match="relaxation series only"):
        internal_variables(np.eye(1), None, [(np.eye(1), ConstantLoss(0.1, 1.0))])
