"""DY16: random vibration under several inputs that belong together (prereg DY16_multi_axis_random.md)."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
import pytest
import scipy.integrate as sint
import scipy.linalg as sla
import scipy.special as ssp
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.cross_spectra import (CrossSpectra, autocorrelation, combine_correlated, cqc_correlation, largest_of, nearest_coherence,
                                          pseudo_velocity)
from toporlogy.core.damping import KelvinVoigt, StructuralLoss
from toporlogy.core.domain import Domain
from toporlogy.core.irregular_noise import blow_kurtosis, modulated_covariance
from toporlogy.core.random_vibration import PSD, von_mises_form
from toporlogy.core.shock import combine_modes, half_sine, largest_displacement
from toporlogy.core.stress_peaks import StressProcess, quadratic_exceedance
from toporlogy.fem.base_motion import base_motion
from toporlogy.fem.body_motion import rigid_motions
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import StructuralModel, structural_model
from toporlogy.fem.multi_axis_random import MultiAxisRandom, separate_supports
from toporlogy.fem.random_response import random_response
from toporlogy.fem.transient import TransientResponse
from toporlogy.optimization.stress import centroid_stress

RNG = np.random.default_rng
WORKMANSHIP = [[20, 0.01], [80, 0.04], [500, 0.04], [2000, 0.01]]                      # NASA-STD-7001C, table 2


def held(shape: tuple[int, ...], h: float = 1.0, nu: float = 0.3, E: Any = 1.0, rho: Any = 1.0) -> tuple[Modal, StructuralModel]:
    d = Domain(shape, h=h)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=nu)
    return m, structural_model(m, E, rho)


def coherence(rng: np.random.Generator, m: int, rank: int, real: bool = False) -> np.ndarray:
    a = rng.normal(size=(m, rank)) + (0 if real else 1j) * rng.normal(size=(m, rank))
    a /= np.linalg.norm(a, axis=1)[:, None]
    C = a @ a.conj().T
    np.fill_diagonal(C, 1.0)
    return np.asarray(C.real if real else C)


def flat(level: float, lo: float, hi: float) -> PSD:
    return PSD((lo, hi), (level, level))


def field_of(m: Modal, nu: float = 0.3) -> Any:
    return lambda u: centroid_stress(m.domain, torch.as_tensor(np.ascontiguousarray(u))[:, None], nu, 1.0)[:, :, 0].numpy()


def test_rv1_spectra_that_can_exist() -> None:
    """Tables of matrices are met at their rows and stay physical between them, where a table read entry by entry does not; impossible
    ones are refused with the frequency; other axes; the closest possible matrix in closed form; the level of a standard's spectrum."""
    rng, met, worst, bad = RNG(0), 0.0, 0.0, 0
    f = np.array([20.0, 60.0, 150.0, 400.0, 900.0, 2000.0])
    q = np.geomspace(20, 2000, 4000)
    for _ in range(50):
        d = 10 ** rng.uniform(-3, 0, (6, 3))
        C = np.stack([coherence(rng, 3, int(rng.integers(1, 4))) for _ in f])
        S = np.sqrt(d[:, :, None] * d[:, None, :]) * C
        x = CrossSpectra.from_table(f, S)
        met = max(met, float(np.abs(x(f) / np.sqrt(d[:, :, None] * d[:, None, :]) - C).max()))
        A = x(q)
        worst = min(worst, float((np.linalg.eigvalsh(A)[:, 0] / np.einsum("fjj->f", A).real).min()))
        j = np.clip(np.searchsorted(f, q, side="right") - 1, 0, 4)
        s = ((q - f[j]) / (f[j + 1] - f[j]))[:, None, None]
        plain = (1 - s) * S[j] + s * S[j + 1]
        for i in range(3):
            plain[:, i, i] = x.psd[i](q)
        bad += bool((np.linalg.eigvalsh(plain)[:, 0] < -1e-9 * np.einsum("fjj->f", plain).real).any())
    with pytest.raises(ValueError, match="smallest eigenvalue") as e:
        CrossSpectra([flat(1, 1, 2)] * 3, [(1.0, np.eye(3)), (2.0, np.array([[1, .9, .9], [.9, 1, -.9], [.9, -.9, 1.0]]))])
    with pytest.raises(ValueError, match="Hermitian"):
        CrossSpectra([flat(1, 1, 2)] * 2, np.array([[1, 0.5j], [0.5j, 1]]))
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    turned = float(np.abs(x.turned(Q)(q) - Q @ x(q) @ Q.T).max() / np.abs(x(q)).max())
    a = float(np.roots([4, 0, -1, -1])[np.isreal(np.roots([4, 0, -1, -1]))].real[0])                 # b = 2a² − 1, 4a³ − a − 1 = 0
    near, far = nearest_coherence([[1, 1, 0], [1, 1, 1], [0, 1, 1]])
    want = np.array([[1, a, 2 * a * a - 1], [a, 1, a], [2 * a * a - 1, a, 1]])
    level = PSD.from_table(WORKMANSHIP).rms()
    print("RV1 rows met", met, "smallest eigenvalue over the trace", worst, "tables that fail entry by entry", bad, "of 50;", str(e.value)[:90], "; other axes", turned,
          "closest", float(np.abs(near - want).max()), "distance", far, "level of the standard", level)
    assert met <= 1e-13 and worst >= -1e-14 and bad >= 25 and "2 Hz" in str(e.value) and turned <= 1e-14
    assert np.abs(near - want).max() <= 1e-6 and abs(far - math.sqrt(4 * (1 - a) ** 2 + 2 * (2 * a * a - 1) ** 2)) <= 1e-6 and abs(level - 6.8) <= 0.05


def test_rv2_histories_that_belong_together() -> None:
    """Two inputs of which one is the other 0.04 s later, and a third that shares half of it: covariance, coherence and the lag, from
    64 records, against the spectra in units of their own scatter."""
    tau, f = 0.04, np.linspace(5, 100, 2000)
    g = np.exp(2j * np.pi * f * tau)
    c = 0.6
    C = np.zeros((f.size, 3, 3), complex) + np.eye(3)
    C[:, 0, 1], C[:, 1, 0], C[:, 0, 2], C[:, 2, 0], C[:, 1, 2], C[:, 2, 1] = g, g.conj(), c, c, c * g.conj(), c * g
    x = CrossSpectra([PSD((5, 30, 100), (1, 4, 1)), PSD((5, 30, 100), (1, 4, 1)), flat(0.5, 5, 100)], list(zip(f, C, strict=True)))
    dt, each, lagged, band = 1 / 1000, [], [], []
    for seed in range(64):
        t, y = x.histories(16.384, dt, seed)
        each.append(y @ y.T / t.size)
        lagged.append([float((y[0] * np.roll(y[1], -k)).mean()) for k in range(30, 51)])
        band.append(np.fft.rfft(y, axis=1))
    each_, want = np.array(each), x.mean_square()
    off = np.abs(each_.mean(0) - want) / (each_.std(0, ddof=1) / 8)
    lag = 30 + int(np.argmax(np.mean(lagged, 0)))
    F = np.array(band)
    q = np.fft.rfftfreq(16384, dt)
    on = (q > 30) & (q < 90)
    P = [(F[:, i][:, on] * F[:, j][:, on].conj()).mean(0) for i, j in ((0, 2), (0, 0), (2, 2), (1, 2))]
    coh = np.abs(P[0]) ** 2 / (P[1] * P[2]).real
    bias = c * c + (1 - c * c) ** 2 / 64                                                                        # of an estimate from 64 records
    error = float(abs(coh.mean() - bias) / (coh.std() / math.sqrt(on.sum())))
    print("RV2 covariance in standard errors", off.max(), "lag in samples", lag, "coherence", float(coh.mean()), "expected", bias, "in standard errors", error)
    assert off.max() <= 4.5 and lag == 40 and error <= 4.5 and abs(np.mean(lagged, 0)[10] - want[0, 0]) <= 0.02 * want[0, 0]


def test_rv3_white_noise_against_lyapunov() -> None:
    """A cantilever with viscous damping under three correlated white forces: covariances of displacements and velocities against the
    Lyapunov equation of the whole structure; three modes against all with the bound."""
    _, s = held((4, 2))
    dofs = [s.ndof - 1, s.ndof - 2, s.ndof // 2 + 1]
    C = coherence(RNG(3), 3, 2, real=True)
    damping, alpha = KelvinVoigt(0.02), 0.01
    fr = FrequencyResponse(s, damping, alpha=alpha)
    w = np.sqrt(sla.eigh(s.K.toarray(), s.M.toarray(), eigvals_only=True))
    lo, hi = w[0] / (2 * np.pi) * 1e-7, w[-1] / (2 * np.pi) * 1e6
    levels = (1.0, 0.3, 2.0)
    x = CrossSpectra([flat(v, lo, hi) for v in levels], C)
    r = MultiAxisRandom(fr, x, forces=dofs, k=s.free.size - 2)
    K, M = s.K.toarray(), s.M.toarray()
    n = len(K)
    Mi = np.linalg.inv(M)
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-Mi @ K, -Mi @ (0.02 * K + alpha * M)]])
    B = np.vstack([np.zeros((n, 3)), Mi @ fr.pattern(dofs)])
    S0 = np.sqrt(np.outer(levels, levels)) * C
    P = sla.solve_continuous_lyapunov(A, -0.5 * B @ S0 @ B.T)
    F = r.shapes[s.free]
    got = [F @ r.covariance(of) @ F.T for of in ("displacement", "velocity")]
    err = [float(np.abs(a - b).max() / np.abs(b).max()) for a, b in zip(got, (P[:n, :n], P[n:, n:]), strict=True)]
    band = CrossSpectra([PSD((0.2 * w[0] / 6.28, w[2] / 6.28), (v, v)) for v in levels], C)
    few, all_ = (MultiAxisRandom(FrequencyResponse(s, damping, alpha=alpha), band, forces=dofs, k=k) for k in (3, s.free.size - 2))      # modes are kept
    share = []
    for of in ("displacement", "velocity", "acceleration"):
        a, b = few.at(np.arange(s.ndof)[s.free], of), all_.at(np.arange(s.ndof)[s.free], of)
        e = np.abs(a.rms - b.rms)
        share.append((float((e / a.bound).max()), float((e / b.rms.max()).max()), float((a.bound / b.rms.max()).max())))
        assert (e <= a.bound * (1 + 1e-9)).all()
        assert np.abs(few.rms(of)[s.free] - a.rms).max() <= 1e-10 * a.rms.max()
    print("RV3 against Lyapunov (displacement, velocity)", err, "three modes: error over bound, error, bound over the largest", share)
    assert err[0] <= 1e-6 and err[1] <= 1e-5


def test_rv4_a_base_with_three_motions() -> None:
    """Two translations and a rotation with complex coherences, a loss factor that is the same everywhere: RMS accelerations and von
    Mises stresses of every element against solutions of the whole system at the points of the integral; one axis alone against
    fem.random_response."""
    m, s = held((8, 3))
    loss = StructuralLoss(0.06)
    fr = FrequencyResponse(s, loss)
    w = np.sqrt(sla.eigh(s.K.toarray(), s.M.toarray(), eigvals_only=True, subset_by_index=(0, 7))) / (2 * np.pi)
    f = np.geomspace(0.3 * w[0], w[4], 5)
    x = CrossSpectra([PSD(tuple(f), tuple(v)) for v in ((1, 2, 1, 3, 1), (2, 1, 1, 1, 2), (.02, .01, .02, .05, .01))],
                     [(v, coherence(RNG(i), 3, 2)) for i, v in enumerate(f)])
    R = rigid_motions(s.nodes, [4.0, 1.5])
    r = MultiAxisRandom(fr, x, motion=R, k=s.free.size - 2)
    K, M = s.K.toarray(), s.M.toarray()
    om = 2 * np.pi * r.frequency
    load = -np.column_stack([np.asarray(s.whole @ v).reshape(-1) for v in R.T])[s.free]
    U = np.concatenate([np.linalg.solve(np.asarray(loss(1j * q))[:, None, None] * K - q[:, None, None] ** 2 * M, np.broadcast_to(load, (q.size, *load.shape)))
                        for q in np.array_split(om, 40)])
    X = U @ x.factor(r.frequency)
    acc = R[s.free] @ x.factor(r.frequency) - om[:, None, None] ** 2 * X
    a = np.sqrt(np.einsum("f,fns,fns->n", r.weight, acc, acc.conj()).real)
    field = field_of(m)
    S = np.stack([field(np.eye(s.ndof)[i]) for i in s.free], axis=2)                                             # (elements, 3, free)
    V = von_mises_form(3)
    Z = np.einsum("ecn,fns->fecs", S, X)
    vm = np.sqrt(np.einsum("f,fecs,cd,feds->e", r.weight, Z.conj(), V, Z, optimize=True).real)
    err = float(np.abs(r.rms()[s.free] - a).max() / a.max()), float(np.abs(r.stress(field).rms - vm).max() / vm.max())
    few = MultiAxisRandom(FrequencyResponse(s, loss), x, motion=R, k=4)
    p = few.at(np.arange(s.ndof), "acceleration")
    e = np.abs(p.rms[s.free] - a)
    one = PSD(tuple(f), (1, 2, 1, 3, 1))
    old = random_response(m, np.ones(m.n_elements), np.ones(m.n_elements), one, [0.0, 1.0], zeta=0.03, n_modes=8, n_grid=2000)
    new = MultiAxisRandom(FrequencyResponse(s, ratios=0.03), CrossSpectra([one]), motion=R[:, 1], k=8)
    same = float(np.abs(new.stress(field).rms - old.von_mises_rms).max() / old.von_mises_rms.max()), float(np.abs(new.rms() - old.acceleration_rms).max() / old.acceleration_rms.max())
    print("RV4 accelerations and stresses", err, "four modes: error over bound", float((e / p.bound[s.free]).max()), "error", float(e.max() / a.max()), "one axis, against the module there is (stress, acceleration)", same)
    assert max(err) <= 1e-9 and (e <= p.bound[s.free] * (1 + 1e-9)).all() and same[0] <= 1e-3 and same[1] <= 1e-2


def test_rv5_supports_that_move_apart() -> None:
    """A beam on two supports: the motion of each against solutions with driven supports; both alike are a rigid base; independent
    supports strain the beam at low frequencies like a slow relative motion does."""
    d = Domain((12, 2), h=1.0)
    m = Modal(d, [], nu=0.3, sigma=-0.01)
    whole = structural_model(m)
    X = np.asarray(d.node_coords())
    left, right = (np.flatnonzero(X[:, 0] == v) for v in (0, 12))
    dofs = np.concatenate([d.dofs(left), d.dofs(right)])
    G = np.zeros((dofs.size, 2))
    G[1:2 * left.size:2, 0], G[2 * left.size + 1::2, 1] = 1.0, 1.0
    s, R = separate_supports(whole, dofs, G)
    loss = StructuralLoss(0.04)
    fr = FrequencyResponse(s, loss)
    w1 = math.sqrt(sla.eigh(s.K.toarray(), s.M.toarray(), eigvals_only=True, subset_by_index=(0, 0))[0]) / (2 * np.pi)
    psd = PSD((0.02 * w1, 3 * w1), (1.0, 1.0))
    apart = MultiAxisRandom(fr, CrossSpectra([psd, psd]), motion=R, strained=True, k=s.free.size - 2)
    field = field_of(m)
    S = apart.stress(field)
    pick = np.linspace(0, apart.frequency.size - 1, 7).astype(int)
    big, H = FrequencyResponse(whole, loss), apart.at(np.arange(s.ndof), "acceleration").value
    err = [0.0, 0.0]
    for j in pick:
        om = 2 * np.pi * apart.frequency[j]
        U, _ = big.driven(om, dofs, -G / om ** 2)
        err[0] = max(err[0], float(np.abs(-om ** 2 * U - H[:, :, j]).max() / np.abs(H[:, :, j]).max()))
        sig = np.stack([field(u.real) + 1j * field(u.imag) for u in U.T], axis=2)
        q = np.einsum("ecr,rj->ecj", S.shapes, apart.coordinates(apart.frequency[j:j + 1])[:, :, 0])
        err[1] = max(err[1], float(np.abs(sig - q).max() / np.abs(sig).max()))
    both = MultiAxisRandom(fr, CrossSpectra([psd, psd], np.ones((2, 2))), motion=R, strained=True, k=s.free.size - 2)
    base = MultiAxisRandom(fr, CrossSpectra([psd]), motion=rigid_motions(s.nodes)[:, 1], k=s.free.size - 2)
    alike = float(np.abs(both.rms() - base.rms()).max() / base.rms().max()), float(np.abs(both.stress(field).rms - base.stress(field).rms).max() / base.stress(field).rms.max())
    low = float(S.rms.max() / base.stress(field).rms.max())
    print("RV5 driven supports (acceleration, stress)", err, "both alike", alike, "independent over alike, largest stress", low)
    assert max(err) <= 1e-8 and max(alike) <= 1e-7 and low > 1.0


def test_rv6_von_mises_peaks_in_closed_form() -> None:
    """One component: Rice; three alike: Maxwell; a stress that turns: the envelope of a narrow band; shares of time of mixtures against
    Imhof's integral; the largest value of a scalar against its own formula."""
    s = np.array([0.5, 1.0, 2.0, 4.0])
    one = StressProcess(np.diag([2.0, 0, 0]), np.diag([50.0, 0, 0]))
    err = [float(np.abs(one.exceedance(s) / ssp.erfc(s / 2.0) - 1).max()), float(np.abs(one.crossing_rate(s) / (2 * 5 / (2 * np.pi) * np.exp(-s * s / 4)) - 1).max())]
    three = StressProcess(np.eye(3) * 1.5, np.eye(3) * 7.0, form=np.eye(3))
    x = s / math.sqrt(1.5)
    err += [float(np.abs(three.exceedance(s) / ssp.gammaincc(1.5, x * x / 2) - 1).max()),
            float(np.abs(three.crossing_rate(s) / (math.sqrt(7 / (2 * np.pi)) * 4 * np.pi * s * s * (2 * np.pi * 1.5) ** -1.5 * np.exp(-x * x / 2)) - 1).max())]
    l0, l1, l2 = 1.3, 1.3 * 10.0, 1.3 * 103.0
    turn = StressProcess(np.eye(2) * l0, np.eye(2) * l2, np.array([[0, l1], [-l1, 0]]), form=np.eye(2))
    err += [float(np.abs(turn.crossing_rate(s) / (math.sqrt((l2 - l1 * l1 / l0) / (2 * np.pi)) * s / l0 * np.exp(-s * s / (2 * l0))) - 1).max())]

    def imhof(v: np.ndarray, q: float) -> float:
        def g(u: float) -> float:
            return math.sin(0.5 * float(np.arctan(v * u).sum()) - 0.5 * q * u) / (u * float(np.prod((1 + (v * u) ** 2) ** 0.25)))
        return 0.5 + sint.quad(g, 0, 3000, limit=20000, epsabs=1e-11)[0] / math.pi
    mix = []
    for v in ([1.0, 0.4, 0.05], [1.0, 0.7, 0.3, 0.2, 0.01]):
        a = np.array(v)
        mix.append(max(abs(float(quadratic_exceedance(a, q)) - imhof(a, q * q)) for q in (0.8, 1.5, 2.5)))
    scalar = max(abs(StressProcess(np.diag([2.0, 0, 0]), np.diag([50.0, 0, 0])).largest(T, p) / largest_of(2.0, 50.0 / (4 * np.pi ** 2), T, p) - 1) for T in (0.0, 0.1, 10.0, 1e5) for p in (0.1, 0.5, 0.99))
    many = largest_of(1.0, 1.0, 1e6) / math.sqrt(2 * math.log(2e6 / math.log(2)))
    print("RV6 one component (share, rate), three (share, rate), turning", err, "mixtures against Imhof", mix, "largest value, tensor against scalar", scalar, "against the short formula", many - 1)
    assert max(err) <= 1e-9 and max(mix) <= 1e-5 and scalar <= 1e-9 and abs(many - 1) <= 1e-4


def test_rv7_against_histories_in_time() -> None:
    """A cantilever shaken along two axes that belong together, 400 000 steps in time: covariance of accelerations and stresses, number
    of times the von Mises stress passes levels, largest value in 50 stretches."""
    m, s = held((8, 2))
    ratio = 0.02
    fr = FrequencyResponse(s, ratios=ratio)
    lam = sla.eigh(s.K.toarray(), s.M.toarray(), eigvals_only=True, subset_by_index=(0, 5))
    f1, hi = math.sqrt(lam[0]) / (2 * np.pi), 1.3 * math.sqrt(lam[1]) / (2 * np.pi)
    x = CrossSpectra([flat(1.0, 0.3 * f1, hi), flat(0.05, 0.3 * f1, hi)], np.array([[1, 0.7], [0.7, 1]]))
    R = rigid_motions(s.nodes)[:, :2]
    k = 6
    r = MultiAxisRandom(fr, x, motion=R, k=k)
    field = field_of(m)
    stress = r.stress(field)
    hot = int(np.argmax(stress.rms))
    row = np.stack([field(np.eye(s.ndof)[i])[hot] for i in range(s.ndof)])                                        # (ndof, 3)
    dt, n = 1 / (20 * hi), 400_000
    _, a = x.histories(n * dt, dt, 5)
    load = np.zeros((s.ndof, 2))
    load[s.free] = r.load
    tip = [s.ndof - 1, s.ndof - 2]
    h = TransientResponse(s).modal(load, a, dt, np.column_stack([row, np.eye(s.ndof)[tip].T]), k=k, ratios=ratio)
    skip = int(60 / (f1 * dt))
    sig, acc = h.u[:3, skip:], h.a[3:, skip:] + (R[tip] @ a)[:, skip:]
    y = np.vstack([sig, acc])
    y = y[:, :y.shape[1] // 50 * 50]
    parts = y.reshape(5, 50, -1)
    each = np.einsum("apt,bpt->pab", parts, parts) / parts.shape[2]
    want = np.zeros((5, 5))
    q = r.at(np.column_stack([row, np.eye(s.ndof)[tip].T]), "displacement")
    z = r.at(tip, "acceleration")
    want[:3, :3], want[3:, 3:] = q.covariance()[:3, :3], z.covariance()
    e = np.abs(each.mean(0) - want) / (each.std(0, ddof=1) / math.sqrt(50))
    e = np.concatenate([e[:3, :3].ravel(), e[3:, 3:].ravel()])
    p = stress.process(hot)
    vm = np.sqrt(np.einsum("at,ab,bt->t", y[:3], von_mises_form(3), y[:3]))
    T = y.shape[1] * dt
    rate = []
    for c in (1.0, 2.0, 2.5, 3.0):
        up = (vm[:-1] < c * p.rms) & (vm[1:] >= c * p.rms)
        cells = np.append(up, False).reshape(50, -1).sum(1) * 50 / T
        rate.append((c, float(up.sum() / T), float(p.crossing_rate(c * p.rms)), float((cells.mean() - p.crossing_rate(c * p.rms)) / (cells.std(ddof=1) / math.sqrt(50))),
                     float((vm > c * p.rms).mean()), float(p.exceedance(c * p.rms))))
    tops = vm.reshape(50, -1).max(1)
    guess = p.largest(T / 50, 0.5)
    print("RV7 covariance in standard errors", float(e.max()), "levels (rms, counted, exact, in standard errors, share, exact share)", rate, "largest in a stretch: median", float(np.median(tops) / p.rms),
          "estimate", guess / p.rms, "cycles", T / 50 * f1, "values above the 90 % estimate", float((tops > p.largest(T / 50, 0.9)).mean()))
    assert e.max() <= 4.5 and all(abs(v[3]) <= 4.5 for v in rate)
    assert 0.85 <= np.median(tops) / guess <= 1.04 and (tops > p.largest(T / 50, 0.9)).mean() <= 0.24


def test_rv8_modes_that_lie_close_together() -> None:
    """The correlation of two oscillators against integrals; a square column with nearly equal frequencies shaken along one side: RMS from
    modal RMS values with the correlation, and what the root of the sum of squares makes of it; a shock."""
    w, z = np.array([1.0, 1.03, 1.5, 4.0]), np.array([0.02, 0.03, 0.05, 0.02])
    rho = cqc_correlation(w, z)
    grid = np.unique(np.concatenate([np.geomspace(1e-6, 1e6, 4000)] + [a + a * b * np.sinh(np.linspace(-9, 9, 4001)) for a, b in zip(w, z, strict=True)]))
    grid = grid[grid > 0]
    mid, half = 0.5 * (grid[1:] + grid[:-1]), 0.5 * np.diff(grid)
    t, q = np.polynomial.legendre.leggauss(4)
    p, wt = (mid[:, None] + half[:, None] * t).ravel(), (half[:, None] * q).ravel()
    h = 1 / (w[:, None] ** 2 - p ** 2 + 2j * z[:, None] * w[:, None] * p)
    c = ((h * wt) @ h.conj().T).real
    exact = float(np.abs(c / np.sqrt(np.outer(np.diag(c), np.diag(c))) - rho).max())
    d = Domain((10, 2, 2), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3)
    E = 1.0 + 0.02 * ((d.element_ijk()[:, 1] + d.element_ijk()[:, 2]) % 2)                                         # stiffer along one diagonal
    s = structural_model(m, E)
    ratio = 0.02
    fr = FrequencyResponse(s, ratios=ratio)
    modes = fr.modes(6)
    f = np.sqrt(modes.lam) / (2 * np.pi)
    r = rigid_motions(s.nodes)[:, 1]
    white = MultiAxisRandom(fr, CrossSpectra([flat(1.0, 1e-3 * f[0], 100 * f[5])]), motion=r, k=6)
    truth = white.rms("displacement")
    P = white.shapes[:, :6] * white._part[:, 0]
    single = P * np.sqrt(np.pi / (4 * ratio * (2 * np.pi * f) ** 3) / (2 * np.pi))                                  # ∫|h|²df = π/(4ζω³)/2π
    tip = 3 * d.nn - 3 + np.array([1, 2])
    cqc, srss = combine_correlated(single.T, cqc_correlation(2 * np.pi * f, ratio)), combine_modes(single.T)
    b = base_motion(lambda v: np.linalg.solve(s.K.toarray(), v), s.whole, r, s.free, modes.lam, modes.Phi, ratio)
    dt = 1 / (40 * f[0])
    pulse = np.concatenate([half_sine(1.0, 0.8 / f[0], dt), np.zeros(4000)])
    hist = np.abs(b.history(pulse, dt, tip, "displacement")).max(1)
    est = {k: b.shock(pulse, dt, k)[0][tip] for k in ("cqc", "srss", "abs")}
    print("RV8 correlation", exact, "two frequencies apart by", float(f[1] / f[0] - 1), "RMS along and across: exact", truth[tip], "with correlation", cqc[tip], "root of squares", srss[tip],
          "shock: history", hist, est)
    assert exact <= 1e-6 and np.abs(cqc[tip] / truth[tip] - 1).max() <= 1e-2
    assert srss[tip][1] / truth[tip][1] > 1.5 and (est["abs"] >= hist * (1 - 1e-9)).all()


def test_rv9_bursts_and_blows() -> None:
    """A level that rises, stays and falls: the covariance against an ODE solver for the Lyapunov equation, the long run against the closed
    form; a structure; blows: kurtosis against integrals, the rule of thumb and a simulation."""
    w, z = np.array([1.0, 1.1, 3.0]), np.array([0.02, 0.05, 0.03])
    P, S = RNG(1).normal(size=(3, 2)), np.array([[1.0, 0.6], [0.6, 2.0]])
    env = [[0, 0], [15, 1], [60, 0.8], [61, 0.0], [120, 0.0]]
    t = np.array([0.0, 4.0, 15.0, 40.0, 60.5, 61.0, 90.0, 120.0])
    got = modulated_covariance(w, z, P, S, env, t)
    A = np.block([[np.zeros((3, 3)), np.eye(3)], [-np.diag(w * w), -np.diag(2 * z * w)]])
    B = np.vstack([np.zeros((3, 2)), P])
    Q = 0.5 * B @ S @ B.T

    def rhs(x: float, y: np.ndarray) -> np.ndarray:
        G = y.reshape(6, 6)
        return np.asarray(A @ G + G @ A.T + Q * np.interp(x, *np.array(env).T)).ravel()
    ref, y = [np.zeros((6, 6))], np.zeros(36)
    knots = np.unique(np.concatenate([t, np.array(env)[:, 0]]))
    for a, b in zip(knots[:-1], knots[1:], strict=True):
        y = sint.solve_ivp(rhs, (a, b), y, method="DOP853", rtol=1e-12, atol=1e-14).y[:, -1]
        if (t == b).any():
            ref.append(y.reshape(6, 6))
    err = float(np.abs(got - np.array(ref)).max() / np.abs(ref).max())
    long = modulated_covariance(w, z, P, S, [[0, 1], [2000, 1]], [2000.0])[0]
    still = float(np.abs(long - sla.solve_continuous_lyapunov(A, -Q)).max() / np.abs(long).max())
    _, s = held((6, 2))
    fr = FrequencyResponse(s, ratios=0.01)
    f = np.sqrt(fr.modes(4).lam) / (2 * np.pi)
    r = MultiAxisRandom(fr, CrossSpectra([flat(1.0, 0.05 * f[0], 1.4 * f[1])]), motion=rigid_motions(s.nodes)[:, 1], k=4)
    T = 1 / f[0]
    rise = r.modulated([[0, 1], [2000 * T, 1]], [5 * T, 20 * T, 2000 * T])[:, -1] / r.rms("displacement")[-1]
    # blows
    k1 = blow_kurtosis([2.0], [0.02], [1.0], 0.3)
    x = np.linspace(0, 400, 400001)
    wd = 2.0 * math.sqrt(1 - 0.02 ** 2)
    h = np.exp(-0.04 * x) * np.sin(wd * x) / wd + 0.3 * np.exp(-0.15 * x) * np.sin(math.sqrt(25 - 0.15 ** 2) * x) / math.sqrt(25 - 0.15 ** 2)
    two = blow_kurtosis([2.0, 5.0], [0.02, 0.03], [1.0, 0.3], 0.3, 3.0)
    direct = 3.0 * float(sint.simpson(h ** 4, x=x)) / (0.3 * float(sint.simpson(h ** 2, x=x)) ** 2)
    rng, kurt = RNG(7), []
    for _ in range(40):
        n = rng.poisson(0.3 * 40000)
        times = np.sort(rng.uniform(0, 40000, n))
        size = rng.choice([-1.0, 1.0], n)
        at = np.arange(200, 40000, 0.7)
        xi, out, j, now = 0j, np.empty(at.size), 0, 0.0
        pole = -0.04 + 1j * wd
        for i, v in enumerate(at):
            while j < n and times[j] <= v:
                xi, now, j = xi * np.exp(pole * (times[j] - now)) + size[j], times[j], j + 1
            out[i] = (xi * np.exp(pole * (v - now))).imag / wd
        kurt.append(float((out ** 4).mean() / (out ** 2).mean() ** 2 - 3))
    sim = float(np.mean(kurt)), float(np.std(kurt, ddof=1) / math.sqrt(40))
    print("RV9 against the ODE", err, "long run", still, "structure after 5, 20, 2000 periods over the stationary value", rise, "expected", np.sqrt(1 - np.exp(-4 * np.pi * 0.01 * np.array([5, 20, 2000]))),
          "kurtosis", k1, "rule", 1.5 * 0.04 / 0.3, "two modes", two, "integral", direct, "simulated", sim)
    assert err <= 1e-9 and still <= 1e-10 and abs(rise[2] - 1) <= 0.03 and np.abs(rise[:2] - np.sqrt(1 - np.exp(-4 * np.pi * 0.01 * np.array([5, 20])))).max() <= 0.03
    assert abs(k1 / (1.5 * 0.04 / 0.3) - 1) <= 0.01 and abs(two / direct - 1) <= 1e-6 and abs(sim[0] - k1) <= 4.5 * sim[1]


def test_rv10_velocity_and_stress() -> None:
    """The largest stress of a rod in a mode is ρc times its largest velocity, that of a rectangular beam √3 times that; the pseudo-velocity
    of a pulse at low frequencies is its change of velocity; autocorrelation of an oscillator and of a flat band."""
    ratio = []
    for shape, axis in (((200, 1), 0), ((400, 10), 1)):
        d = Domain(shape, h=1.0)
        left = d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0))
        m = Modal(d, left if axis else np.unique(np.concatenate([left, 2 * np.arange(d.nn) + 1])), nu=0.0)               # the rod: no motion across
        s, j = structural_model(m), 0
        modes = FrequencyResponse(s).modes(2)
        P = np.zeros((s.ndof, modes.lam.size))
        P[s.free] = modes.Phi
        S = field_of(m, 0.0)(P[:, j])[:, 0].reshape(shape)
        top = np.abs(S[0]).max() if axis == 0 else np.abs(np.polyval(np.polyfit(np.arange(10) + 0.5, S[4], 1), 0.0)) / (1 - 4.5 / 400 * 1.3765)
        ratio.append(float(top / (math.sqrt(modes.lam[j]) * np.abs(P[axis::2, j]).max())))
    dt = 1e-5
    a = np.concatenate([half_sine(1.0, 0.01, dt), np.zeros(100)])
    f = np.array([0.5, 1.0, 2.0])
    pv = pseudo_velocity(f, largest_displacement(a, dt, f, math.inf))
    q = np.geomspace(0.01, 100, 40001)
    z, fn = 0.02, 1.0
    r = q / fn
    S1 = 1 / ((1 - r * r) ** 2 + (2 * z * r) ** 2)
    lag = np.array([0.0, 0.3, 2.0, 11.0])
    got = autocorrelation(q, S1, lag)
    b = 2 * np.pi * fn * math.sqrt(1 - z * z)
    exact = np.pi * fn / (4 * z) * np.exp(-z * 2 * np.pi * fn * lag) * (np.cos(b * lag) + z / math.sqrt(1 - z * z) * np.sin(b * lag))
    band = autocorrelation([3.0, 8.0], [2.0, 2.0], [0.0, 0.17])
    closed = 2.0 * (np.sin(2 * np.pi * 8 * 0.17) - np.sin(2 * np.pi * 3 * 0.17)) / (2 * np.pi * 0.17)
    print("RV10 stress over rho c v: rod, beam", ratio, "pulse", pv / (2 * 0.01 / np.pi), "autocorrelation", np.abs(got - exact) / exact[0], "band", abs(band[1] - closed))
    assert abs(ratio[0] - 1) <= 1e-3 and abs(ratio[1] / math.sqrt(3) - 1) <= 0.03 and np.abs(pv / (2 * 0.01 / np.pi) - 1).max() <= 2e-3
    assert (np.abs(got - exact) / exact[0]).max() <= 1e-3 and abs(band[1] - closed) <= 1e-13 and abs(band[0] - 10) <= 1e-13


def test_rv11_a_finished_design(tmp_path: Any) -> None:
    """The step of a study file: one input gives what random_vibration gives; three at once; the same in millimetres; refusals."""
    psd = [[20, 0.01], [80, 0.04], [500, 0.04], [2000, 0.01]]
    out = {}
    for unit in ("m", "mm"):
        size = 1.0 if unit == "m" else 1000.0
        inputs = [{"axis": "x", "psd": psd}, {"axis": "y", "psd": psd}, {"axis": "z", "psd": [[20, 100.0], [2000, 100.0]], "about": [0.05 * size, 0.02 * size]}]
        c: dict[str, Any] = {
            "units": {"length": unit, "force": "N"}, "material": {"catalog": "al_6061_t6"}, "domain": {"type": "box", "shape": [20, 8], "h": "5 mm", "thickness": "3 mm"},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": ["0 N", "-10 N"]}]}],
            "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.6}], "run": {"max_iter": 8},
            "post": [{"type": "random_vibration", "axis": "y", "psd": psd, "allowable": "@al_6061_t6.Fty"},
                     {"type": "multi_axis_random", "inputs": inputs[1:2], "allowable": "@al_6061_t6.Fty"},
                     {"type": "multi_axis_random", "inputs": inputs, "duration": 120.0, "coherence": [[1, 0.5, 0], [0.5, 1, 0.3], [0, 0.3, 1]]}]}
        st = build_setup(c)
        res = st.study.run(max_iter=8)
        out[unit] = [fn(res, st.study, tmp_path) for _, fn in st.post]
        with pytest.raises(ConfigError, match="no process has"):
            build_setup({**c, "post": [{"type": "multi_axis_random", "inputs": inputs[:2], "coherence": [[1, 1.2], [1.2, 1]]}]})
    old, one, three = out["m"]
    units = max(abs(out["m"][i][k] / size / out["mm"][i][k] - 1) for i in (1, 2) for k, size in (("stress_rms", 1e6), ("stress_largest", 1e6), ("peak_grms", 1.0)))
    saved = json.loads((tmp_path / "multi_axis_random.json").read_text(encoding="utf-8"))
    print("RV11 one input: stress", one["stress_rms"] / old["stress_rms"] - 1, "acceleration", one["peak_grms"] / old["peak_grms"] - 1, "largest over rms", one["largest_over_rms"], three["largest_over_rms"],
          "three at once over the worst alone", three["stress_rms"] / max(three["stress_rms_alone"]), "units", units, three["summary"])
    assert abs(one["stress_rms"] / old["stress_rms"] - 1) <= 0.01 and abs(one["peak_grms"] / old["peak_grms"] - 1) <= 0.02 and units <= 1e-7
    assert saved["stress_rms"] == out["mm"][2]["stress_rms"] and three["stress_rms"] >= 0.99 * max(three["stress_rms_alone"]) and one["largest_over_rms"] > 3.0
