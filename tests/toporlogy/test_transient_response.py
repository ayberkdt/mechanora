"""DY15: linear vibration in time (prereg DY15_transient.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import scipy.integrate as sint
import scipy.linalg as sla
import scipy.sparse as sp

from toporlogy.core.damping import KelvinVoigt, Relaxation, StructuralLoss, internal_variables
from toporlogy.core.domain import Domain
from toporlogy.core.viscoelastic import PronySeries
from toporlogy.fem.body_motion import BodyMotion
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import StructuralModel, lumped_mass, structural_model
from toporlogy.fem.transient import TransientResponse
from toporlogy.solvers.time_schemes import Branches, Scheme, TimeStepper, largest_eigenvalue

RNG = np.random.default_rng
SCHEMES = {"average acceleration": Scheme.newmark(), "HHT -0.1": Scheme.hht(-0.1), "HHT -0.3": Scheme.hht(-0.3), "rho 0": Scheme.generalized_alpha(0.0),
           "rho 0.5": Scheme.generalized_alpha(0.5), "rho 0.8": Scheme.generalized_alpha(0.8), "rho 1": Scheme.generalized_alpha(1.0)}
RUBBER = Relaxation(PronySeries(1.0, np.array([0.8, 0.5]), np.array([3.0, 0.5])))


def held(shape: tuple[int, ...], h: float = 1.0, nu: float = 0.3, element: str | None = None) -> tuple[Modal, StructuralModel]:
    d = Domain(shape, h=h)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=nu, element=element)
    return m, structural_model(m)


def test_ti1_what_the_schemes_do() -> None:
    """The stepper is the matrix of the oscillator; damping of the fastest vibration as asked for; stable for every step; period
    of the average acceleration and of central differences in closed form; orders two and three."""
    x = np.logspace(-2, 4, 200)
    out = {}
    for name, s in SCHEMES.items():
        dt, z, w = 0.3, 0.04, 2.1
        one = sp.csr_matrix(np.eye(1))
        ts = TimeStepper(s, one, 2 * z * w * one, Branches([(w * w * one, (1.0, np.zeros(0), np.zeros(0)))]), np.array([0]), np.array([1]))
        u, v, a = np.array([1.0]), np.array([-0.4]), np.array([0.0])
        a = ts.begin(u, v, np.zeros(1), dt)
        y = np.array([u[0], dt * v[0], dt * dt * a[0]])
        A = s.step_matrix(w * dt, z)
        for _ in range(50):
            u, v, a = ts.step(u, v, a, np.zeros(1), dt)
            y = A @ y
        same = float(np.abs(np.array([u[0], dt * v[0], dt * dt * a[0]]) - y).max())
        small = s.oscillator([0.02, 0.04])
        out[name] = (same, float(max(s.oscillator(x).radius.max(), s.oscillator(x, 0.1).radius.max()) - 1), float(s.oscillator([1e6]).radius[0]), float(np.log2(small.period[1] / small.period[0])),
                     float(np.log2(small.ratio[1] / small.ratio[0])) if small.ratio[0] > 1e-10 else math.inf, s.second_order, s.unconditional)
    q = np.array([0.1, 1.0, 1.9])
    closed = np.abs(SCHEMES["average acceleration"].oscillator(q).period - (q / (2 * np.arctan(q / 2)) - 1)).max(), \
        np.abs(Scheme.newmark(0.0).oscillator(q).period - (q / (2 * np.arcsin(q / 2)) - 1)).max()
    twenty = float(SCHEMES["average acceleration"].oscillator([2 * np.pi / 20]).period[0])
    unstable = Scheme.newmark(0.0).oscillator([2.01]).radius[0], Scheme.newmark(0.0).unconditional
    print("TI1 (stepper, radius - 1, left of the fastest, order of the period, of the damping)", out, "closed forms", closed, "20 steps", twenty, "central differences beyond 2", unstable)
    assert max(v[0] for v in out.values()) <= 1e-12 and max(v[1] for v in out.values()) <= 1e-12 and max(closed) <= 1e-12 and all(v[5] and v[6] for v in out.values())
    for name, want in (("average acceleration", 1.0), ("rho 0", 0.0), ("rho 0.5", 0.5), ("rho 0.8", 0.8), ("rho 1", 1.0)):
        assert abs(out[name][2] - want) <= 2e-3
    assert all(abs(v[3] - 2) <= 0.02 for v in out.values()) and all(abs(v[4] - 3) <= 0.02 for v in out.values() if v[4] < 9)
    assert abs(twenty - 0.0082) <= 1e-4 and unstable[0] > 1.05 and not unstable[1]


def test_ti2_order_against_the_exact_answer() -> None:
    """A cantilever with viscous damping under two smooth loads: error of displacement, velocity and acceleration against all
    modes integrated exactly, three step lengths."""
    m, s = held((6, 2))
    r = TransientResponse(s, KelvinVoigt(0.3), alpha=0.01)
    tip, end = [s.ndof - 1, s.ndof - 2], 60.0

    def load(t: Any) -> np.ndarray:
        return np.array([np.sin(0.11 * np.asarray(t)) ** 3, 0.5 * np.sin(0.23 * np.asarray(t)) ** 4])
    fine = np.linspace(0, end, 24001)
    ref = r.modal(tip, load(fine), fine[1], tip, k=m.n_free - 2)
    out = {}
    for name in ("average acceleration", "HHT -0.1", "rho 0", "rho 0.8"):
        q = TransientResponse(s, KelvinVoigt(0.3), alpha=0.01, scheme=SCHEMES[name])
        err = []
        for n in (120, 240, 480):
            h = q.run(tip, load, end / n, end, tip)
            k = 24000 // n
            err.append([float(np.abs(a - b[:, ::k]).max() / np.abs(b).max()) for a, b in ((h.u, ref.u), (h.v, ref.v), (h.a, ref.a))])
        e = np.array(err)
        out[name] = (e[-1], np.log2(e[:-1] / e[1:])[-1])
    print("TI2 (errors of u, v, a at 480 steps, orders)", out)
    assert all(v[1].min() >= 1.9 for v in out.values()) and out["average acceleration"][0].max() <= 2e-2


def test_ti3_energy_and_momentum() -> None:
    """Average acceleration: work of the forces equals the energy to rounding, for 2000 steps; the family only takes energy; a
    free body keeps its linear and angular momentum with every scheme."""
    m, s = held((6, 2))
    tip = [s.ndof - 1]
    h = TransientResponse(s, scheme=Scheme.newmark()).run(tip, lambda t: math.sin(0.2 * t) * (t < 40), 0.5, 1000.0, tip)
    E = h.energy["kinetic"] + h.energy["stored"]
    keep = float(np.abs(h.energy["lost"]).max() / E.max())
    d = TransientResponse(s, scheme=Scheme.generalized_alpha(0.5)).run(tip, lambda t: math.sin(0.2 * t) * (t < 40), 0.5, 1000.0, tip)
    after = (d.energy["kinetic"] + d.energy["stored"])[90:]
    dom = Domain((5, 3, 2), h=1.0)
    free = structural_model(Modal(dom, [], nu=0.3, sigma=-0.01), 1.0, RNG(1).uniform(0.4, 1, dom.ne))
    rng = RNG(0)
    u0, v0 = 0.1 * rng.normal(size=free.ndof), rng.normal(size=free.ndof)
    b = BodyMotion(free.whole, free.nodes, free.per_node)
    p0 = b.MR.T @ v0
    drift = {}
    for name, sch in SCHEMES.items():
        r = TransientResponse(free, scheme=sch)
        r.run([0], lambda t: 0.0, 0.7, 700.0, [0], u0=u0, v0=v0)
        drift[name] = float(np.abs(b.MR.T @ r.last[1] - p0).max() / np.abs(p0).max())
    print("TI3 work and energy", keep, "energy after the load, last over first", after[-1] / after[0], "largest rise", float(np.diff(after).max() / after[0]), "momentum", drift)
    assert keep <= 1e-10 and after[-1] < after[0] and np.diff(after).max() <= 0.02 * after[0] and max(drift.values()) <= 1e-10


def test_ti4_explicit() -> None:
    """A rod hit at its end with a step of one element per step: central differences give the exact wave at every node, through
    five reflections; bounds of the largest frequency; a step beyond it is refused, and would grow."""
    n = 24
    m, s = held((n, 1), nu=0.0, element="Q4")
    X = np.asarray(m.domain.node_coords())
    end = np.flatnonzero(X[:, 0] == n)
    F = np.zeros(s.ndof)
    F[2 * end] = 0.5
    M = lumped_mass(m)
    r = TransientResponse(s)
    probe = [2 * int(np.flatnonzero((X[:, 0] == x) & (X[:, 1] == 0))[0]) for x in (n, n // 2, 1)]
    h = r.explicit(M, F, lambda t: 1.0, 5.0 * 2 * n, probe, dt=1.0)

    def exact(x: np.ndarray, t: np.ndarray) -> np.ndarray:                                       # force 1, E = ρ = A = 1, by images
        u = np.zeros(np.broadcast_shapes(x.shape, t.shape))
        for j in range(12):
            for sign, y in ((1.0, n - x), (-1.0, n + x)):
                u += (-1) ** j * sign * np.maximum(t - (y + 2 * j * n), 0.0)
        return u
    err = float(np.abs(h.u - exact(X[np.array(probe) // 2, 0][:, None], h.t[None, :])).max() / np.abs(h.u).max())
    m2, s2 = held((10, 4))
    rho = RNG(2).uniform(0.3, 1, m2.n_elements)
    E = RNG(3).uniform(0.1, 1, m2.n_elements)
    s2 = structural_model(m2, E, rho)
    d = lumped_mass(m2, rho).diagonal()
    lam = float(sla.eigh(s2.K.toarray(), np.diag(d), eigvals_only=True)[-1])
    ke = E[:, None, None] * m2.geom * m2.KE
    me = np.repeat((rho * m2.mgeom / 4)[:, None], 8, axis=1)
    rows, elements = largest_eigenvalue(s2.K, d), largest_eigenvalue(s2.K, d, (ke, me))
    q = TransientResponse(s2)
    dt = 2 / math.sqrt(lam)
    tip = [s2.ndof - 1]
    good = q.explicit(d, tip, lambda t: 1.0 if t < 3 else 0.0, 2000 * dt, tip, dt=0.999 * dt)
    with pytest.raises(ValueError, match="not stable"):
        q.explicit(d, tip, lambda t: 1.0, 10.0, tip, dt=1.01 * dt)
    auto = q.explicit(d, tip, lambda t: 1.0 if t < 3 else 0.0, 100.0, tip, elements=(ke, me))
    ref = TransientResponse(s2, scheme=Scheme.newmark()).run(tip, lambda t: 1.0 if t < 3 else 0.0, 0.01, 100.0, tip)
    print("TI4 wave", err, "largest eigenvalue over the exact one: rows", (rows[0] / lam, rows[1] / lam), "elements", elements[1] / lam, "stays below", np.abs(good.u).max(), "steps", auto.steps,
          "consistent and lumped mass", np.abs(np.interp(ref.t, auto.t, auto.u[0]) - ref.u[0]).max() / np.abs(ref.u).max())
    assert err <= 1e-11 and rows[0] <= lam * (1 + 1e-9) and rows[1] >= lam and lam <= elements[1] * (1 + 1e-12) <= 1.5 * lam and np.abs(good.u).max() < 1e4


def test_ti5_relaxing_materials() -> None:
    """Two materials, one relaxing: the stepper against an ODE solver with internal variables, order two; one material: the exact
    modes against it; a relaxation time of a thousandth of a step."""
    rng = RNG(4)
    n = 6
    A, Q = rng.normal(size=(n, n)), rng.normal(size=(n, 3))
    L1, L2 = np.linalg.cholesky(A @ A.T + np.eye(n)), Q
    b = np.eye(n)[:, [0]]

    def reference(parts: list[tuple[np.ndarray, Any]], t: np.ndarray) -> np.ndarray:
        M, C, K = (x.toarray() for x in internal_variables(np.eye(n), None, parts))
        z = len(K) - n
        c = np.diag(C)[n:]

        def f(q: float, y: np.ndarray) -> np.ndarray:
            u, v, w = y[:n], y[n:2 * n], y[2 * n:]
            return np.concatenate([v, b[:, 0] * math.sin(1.3 * q) - K[:n, :n] @ u - K[:n, n:] @ w, -(K[n:, :n] @ u + K[n:, n:] @ w) / c])
        return np.asarray(sint.solve_ivp(f, (0, t[-1]), np.zeros(2 * n + z), method="DOP853", rtol=1e-11, atol=1e-13, t_eval=t).y[0])

    def bare(K: np.ndarray) -> StructuralModel:
        return StructuralModel(sp.csr_matrix(K), sp.identity(n, format="csr"), sp.identity(n, format="csr"), np.arange(n), np.zeros((n, 1)), 1)
    t = np.linspace(0, 12, 13)
    ref = reference([(L1, None), (L2, RUBBER)], t)
    r = TransientResponse(bare(L1 @ L1.T + L2 @ L2.T), parts=[(L1 @ L1.T, None), (L2 @ L2.T, RUBBER)], scheme=Scheme.generalized_alpha(0.9))
    err = []
    for k in (384, 768, 1536):
        h = r.run([0], lambda q: math.sin(1.3 * q), 12 / k, 12.0, [0])
        err.append(float(np.abs(h.u[0, ::k // 12] - ref).max() / np.abs(ref).max()))
    order = math.log2(err[1] / err[2])
    one = TransientResponse(bare(L1 @ L1.T), RUBBER)
    fine = np.linspace(0, 12, 24001)
    exact = one.modal([0], np.sin(1.3 * fine), fine[1], [0], k=n - 2)
    whole = reference([(L1, RUBBER)], t)
    m, s = held((5, 2))
    full = TransientResponse(s, RUBBER)
    every = full.modal([s.ndof - 1], np.sin(0.1 * np.linspace(0, 80, 8001)), 0.01, [s.ndof - 1], k=m.n_free - 2)
    step = full.run([s.ndof - 1], lambda q: math.sin(0.1 * q), 0.02, 80.0, [s.ndof - 1])
    quick = Relaxation(PronySeries(1.0, np.array([5.0]), np.array([1e-5])))
    stiff = TransientResponse(s, quick).run([s.ndof - 1], lambda q: 1.0, 0.5, 200.0, [s.ndof - 1])
    plain = TransientResponse(s).run([s.ndof - 1], lambda q: 1.0, 0.5, 200.0, [s.ndof - 1])
    print("TI5 two materials", err, "order", order, "four of six modes", np.abs(exact.u[0, ::2000] - whole).max() / np.abs(whole).max(), "all modes against steps", np.abs(every.u[0, ::2] - step.u[0]).max() / np.abs(step.u).max(),
          "very fast relaxation", np.abs(stiff.u - plain.u).max() / np.abs(plain.u).max())
    assert order >= 1.9 and err[-1] <= 1e-3 and np.abs(every.u[0, ::2] - step.u[0]).max() <= 1e-4 * np.abs(step.u).max()
    assert np.abs(stiff.u - plain.u).max() <= 1e-3 * np.abs(plain.u).max() and np.abs(exact.u[0, ::2000] - whole).max() <= 1e-2 * np.abs(whole).max()


def test_ti6_time_and_frequency() -> None:
    """After the start has died out, a sine gives the amplitude and phase of the frequency response, for a relaxing and a viscous
    material."""
    m, s = held((6, 2))
    tip = [s.ndof - 1]
    lam = np.sort(sla.eigh(s.K.toarray(), s.M.toarray(), eigvals_only=True))
    out = {}
    for name, g in (("relaxing", RUBBER), ("viscous", KelvinVoigt(2.0))):
        w = 1.1 * math.sqrt(lam[0])
        T = 2 * math.pi / w
        t = np.linspace(0, 60 * T, 60 * 200 + 1)
        h = TransientResponse(s, g, alpha=0.002).modal(tip, np.cos(w * t), t[1], tip, k=20)
        last = slice(50 * 200, 60 * 200)
        got = 2 * np.mean(h.u[0, last] * np.exp(-1j * w * t[last]))
        out[name] = abs(got / FrequencyResponse(s, g, alpha=0.002).direct(w, tip, tip).value[0, 0, 0] - 1)
    print("TI6", out)
    assert max(out.values()) <= 1e-3


def test_ti7_modes_left_out() -> None:
    """Few modes against all of them under a step, a ramp and noise: the error of the displacement stays below its bound."""
    m, s = held((8, 2, 2))
    r = TransientResponse(s, KelvinVoigt(0.05))
    rng = RNG(5)
    dt, n = 0.1, 3000
    out = {}
    walk = np.cumsum(rng.normal(size=n + 1)) * 0.02
    slow = np.minimum(np.arange(n + 1) * dt / 150, 1)
    for name, p, second in (("step", np.ones(n + 1), 1.0), ("ramp", slow, slow[::-1]), ("ramps from rest", slow, slow), ("noise", walk, walk[::-1])):
        two = np.stack([p, -0.5 * p * second if name == "step" else -0.5 * second])
        f = [s.ndof - 1, s.ndof - 3]
        every = r.modal(f, two, dt, f, k=m.n_free - 2)
        for k in (4, 12):
            h = TransientResponse(s, KelvinVoigt(0.05)).modal(f, two, dt, f, k=k)
            assert h.bound is not None
            err = np.abs(h.u - every.u).max(axis=1)
            out[name, k] = (float((err / h.bound).max()), float((err / np.abs(every.u).max(axis=1)).max()))
    print("TI7 (error/bound, error over the largest)", out)
    assert max(v[0] for v in out.values()) <= 1.0 and out["ramps from rest", 12][1] <= 1e-2 and max(v[0] for v in out.values()) >= 0.02


def test_ti8_steps_that_follow_and_refusals() -> None:
    """A short pulse and a long, slow load after it: the same error with fewer steps than equal ones; what is refused."""
    m, s = held((8, 2))
    tip = [s.ndof - 1]
    lam = np.sort(sla.eigh(s.K.toarray(), s.M.toarray(), eigvals_only=True))
    T1 = 2 * math.pi / math.sqrt(lam[0])

    def load(t: Any) -> Any:
        x = np.asarray(t, float)
        return np.where(x < 0.05 * T1, 20 * np.sin(math.pi * x / (0.05 * T1)), 0.0) + 0.5 * (1 - np.cos(2 * math.pi * np.clip(x - 10 * T1, 0, None) / (30 * T1)))
    end = 40 * T1
    g = KelvinVoigt(0.02 * T1)
    fine = np.linspace(0, end, 80001)
    ref = TransientResponse(s, g).modal(tip, load(fine), fine[1], tip, k=m.n_free - 2)
    r = TransientResponse(s, g)
    a = r.run(tip, load, T1 / 200, end, tip, tol=1e-4)
    ea = float(np.abs(a.u[0] - np.interp(a.t, fine, ref.u[0])).max() / np.abs(ref.u).max())
    eq = r.run(tip, load, end / a.steps, end, tip)
    ee = float(np.abs(eq.u[0] - np.interp(eq.t, fine, ref.u[0])).max() / np.abs(ref.u).max())
    print("TI8 following", ea, "steps", a.steps, "rejected", a.rejected, "factors", a.factorisations, "longest over shortest", np.diff(a.t).max() / np.diff(a.t)[:-1].min(), "equal steps", ee)
    assert ea <= 2e-2 and a.factorisations <= 14 and np.diff(a.t).max() >= 8 * np.diff(a.t)[:-1].min() and ee >= 10 * ea
    with pytest.raises(ValueError, match="no finite memory"):
        TransientResponse(s, StructuralLoss(0.02))
    for bad in (lambda: Scheme.hht(0.1), lambda: Scheme.generalized_alpha(1.5), lambda: Scheme(1.0, 0.0, 0.25, 0.5), lambda: r.run(tip, load, 0.0, 1.0, tip),
                lambda: r.explicit(np.ones(m.n_free), tip, load, 1.0, tip), lambda: r.modal(tip, np.ones((2, 5)), 0.1, tip),
                lambda: largest_eigenvalue(np.eye(2), np.array([1.0, 0.0])), lambda: Scheme.newmark().oscillator([0.0])):
        with pytest.raises(ValueError):
            bad()
    d = Domain((4, 2))
    with pytest.raises(ValueError, match="structure that is held"):
        TransientResponse(structural_model(Modal(d, [], sigma=-1.0))).modal([0], np.ones((1, 3)), 0.1, [0], k=5)
