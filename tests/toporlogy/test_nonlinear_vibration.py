"""DY18: vibrations whose frequency depends on their size (prereg DY18_nonlinear_vibration.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import scipy.integrate as sint
import scipy.linalg as sla
import scipy.special as ssp
from scipy.optimize import brentq

from toporlogy.core.domain import Domain
from toporlogy.fem.cubic_model import StVKSolid
from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.modal import Modal
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.solvers.periodic import HarmonicBalance, NonlinearSystem, PeriodicMotion, multipliers, shoot
from toporlogy.solvers.sudden_load import energy_limit, motion_from_rest, sudden_load_limit

RNG = np.random.default_rng


def oscillator(alpha: float = 1.0, beta: float = 1.0, zeta: float = 0.0, square: float = 0.0) -> NonlinearSystem:
    """q̈ + 2ζq̇ + αq + s q² + βq³."""
    return NonlinearSystem(np.eye(1), np.eye(1) * 2 * zeta, np.eye(1) * alpha, lambda q, v, t: square * q ** 2 + beta * q ** 3,
                           lambda q, v, t: ((2 * square * q + 3 * beta * q ** 2)[None], None))


def elliptic(alpha: float, beta: float, A: float) -> float:
    """Exact frequency of the free motion of amplitude A."""
    s = alpha + beta * A * A
    return 2 * math.pi / (4 * float(ssp.ellipk(beta * A * A / (2 * s))) / math.sqrt(s))


def beam(L: float, n: int, clamped: bool = True, rise: float = 0.0, layers: int = 1) -> MeshModal:
    """Plane beam of depth 1 between fixed ends, Q9 elements; ``rise``: parabolic arch."""
    r = rectangle(n, layers, L, 1.0, "Q9")
    P = r.points.copy()
    x = P[:, 0]
    P[:, 1] += 4 * rise * x * (L - x) / L ** 2
    end = np.flatnonzero((x < 1e-9) | (x > L - 1e-9))
    return MeshModal(MeshElasticity(MeshDomain(Mesh(P, r.cells, "Q9")), D_plane_stress(0.0), np.sort(np.concatenate([2 * end, 2 * end + 1]))))


def kirchhoff_beam(L: float, k: int) -> tuple[NonlinearSystem, np.ndarray]:
    """The same clamped beam in the theory of von Kármán (tension from the stretch alone), on ``k`` symmetric modes: system, and the
    deflection in the middle of each mode."""
    P = np.polynomial.polynomial.Polynomial
    base = [P([1, 0, -1]) ** 2 * np.polynomial.legendre.Legendre.basis(2 * j).convert(kind=P) for j in range(10)]
    t, w = np.polynomial.legendre.leggauss(60)
    v, d, dd = (np.array([(f.deriv(i) if i else f)(t) for f in base]) * (2 / L) ** i for i in range(3))
    q = w * L / 2
    M, K, S = (v * q) @ v.T, (dd * q) @ dd.T / 12, (d * q) @ d.T
    _, X = sla.eigh(K, M, subset_by_index=(0, k - 1))
    M, K, S = (X.T @ A @ X for A in (M, K, S))

    def force(Q: np.ndarray, V: Any, tau: Any) -> np.ndarray:
        return np.einsum("at,ab,bt->t", Q, S, Q) / (2 * L) * (S @ Q)

    def tangent(Q: np.ndarray, V: Any, tau: Any) -> tuple[np.ndarray, None]:
        s = S @ Q
        return (np.einsum("at,ab,bt->t", Q, S, Q)[None, None] * S[:, :, None] + 2 * s[:, None] * s[None]) / (2 * L), None
    return NonlinearSystem(M, np.zeros_like(M), K, force, tangent), np.array([f(0.0) for f in base]) @ X


def test_nv1_free_motions_against_the_elliptic_integral() -> None:
    """Frequency over amplitude of a hardening and a softening spring; the error falls exponentially with the harmonics, and the share
    that is left out says so."""
    out = {}
    for name, beta, top in (("hardening", 1.0, 3.0), ("softening", -1.0, 0.9)):
        err = []
        for H in (1, 3, 5, 9, 15) + ((21,) if beta < 0 else ()):
            hb = HarmonicBalance(oscillator(1.0, beta), harmonics=H, even=True)
            b = hb.follow(hb.family([1.0], 1.0, 0.05), 0.0, 9.0, largest=lambda m: float(m([0.0])[0, 0]) > top, stability=False, step=0.1)
            e = max(abs(m.omega / elliptic(1.0, beta, float(m([0.0])[0, 0])) - 1) for m in b.motions)
            err.append((H, e, b.motions[-1].beyond, len(b.motions)))
        out[name] = err
    print("NV1 (harmonics, largest error, share left out, points)", out)
    assert all(v[-1][1] <= 1e-9 and v[0][1] > v[1][1] > v[2][1] > v[3][1] for v in out.values()) and out["hardening"][0][1] < 0.03


def test_nv2_resonance_with_folds() -> None:
    """The driven spring with damping: motions and multipliers of the branch against shooting; the two folds are where the stability
    changes; beyond the upper one the motion falls to the lower branch, in time."""
    F, zeta = 0.3, 0.05
    s = oscillator(1.0, 1.0, zeta)
    hb = HarmonicBalance(s, {1: ([F], None)}, harmonics=15)
    b = hb.follow(hb.solve(0.4), 0.3, 3.0, step=0.1)
    kinds = [k for _, k in b.events]
    folds = [i for i, k in b.events if k == "fold"]
    flips = [i for i in range(len(b.motions) - 1) if b.motions[i].stable != b.motions[i + 1].stable]
    err = [0.0, 0.0]
    for i in np.linspace(3, len(b.motions) - 3, 12).astype(int):
        m = b.motions[i]
        start = np.concatenate([m([0.0])[:, 0], m.velocity([0.0])[:, 0]])
        y, X = shoot(s, lambda t, w=m.omega: np.array([F * math.cos(w * t)]), m.period, start * 1.001)
        mu = np.linalg.eigvals(X)
        assert m.multipliers is not None
        err = [max(err[0], float(np.abs(y - start).max())), max(err[1], float(max(np.abs(m.multipliers - v).min() for v in mu)))]
    up = b.motions[max(folds, key=lambda i: b.motions[i].omega)]
    w = 1.02 * up.omega
    t = 2 * math.pi / w * np.concatenate([[0.0], np.linspace(398, 400, 1441)])
    r = sint.solve_ivp(lambda x, y: [y[1], F * math.cos(w * x) - 2 * zeta * y[1] - y[0] - y[0] ** 3], (0, t[-1]), [up([0.0])[0, 0], up.velocity([0.0])[0, 0]], t_eval=t, rtol=1e-10, atol=1e-12, method="DOP853")
    after, low = float(np.abs(r.y[0, 1:]).max()), float(hb.follow(hb.solve(3.0), 0.9 * w, 3.1, up=False, step=0.1).motions[-1].largest([1.0]))
    lower = hb.solve(w, min((m for m in b.motions if m.omega > w), key=lambda m: m.omega))
    print("NV2 points", len(b.motions), "events", b.events, "folds", folds, "changes of stability", flips, "against shooting (state, multipliers)", err, "upper fold", up.omega, up.largest([1.0]),
          "2 % beyond it, in time", after, "lower branch", lower.largest([1.0]), low, "left out", max(m.beyond for m in b.motions))
    assert kinds == ["fold", "fold"] and folds == flips and err[0] <= 1e-7 and err[1] <= 1e-6 and abs(after / lower.largest([1.0]) - 1) <= 1e-5 and up.largest([1.0]) > 3 * after


def test_nv3_other_resonances() -> None:
    """A spring without symmetry where the second harmonic is largest, a symmetric one where the third is, a drive at three times the
    frequency of a large motion, and the ordinary resonance, against the motion in time after the start has died out: all harmonics;
    period doubling is announced where the motion of twice the period begins."""
    out = []
    for name, beta, square, zeta, F, order in (("second", 0.6, 0.5, 0.03, 0.25, 1), ("third", 1.0, 0.0, 0.03, 1.0, 1), ("one third", 1.0, 0.0, 0.005, 1.0, 3), ("first", 0.6, 0.5, 0.03, 0.05, 1)):
        s = oscillator(1.0, beta, zeta, square)
        hb = HarmonicBalance(s, {order: ([F], None)}, harmonics=24)
        if name == "one third":
            A = brentq(lambda x: elliptic(1.0, 1.0, x) - 1.4, 1e-6, 5)
            m = hb.solve(1.4, PeriodicMotion(1.4, np.array([[0.0, A]]), np.zeros((1, 2)), 0.0))
        else:
            b = hb.follow(hb.solve(0.15 if name != "first" else 0.7), 0.14, 0.75 if name != "first" else 0.9, step=0.05)
            k = {"second": 2, "third": 3, "first": 1}[name]
            m = max((v for v in b.motions if v.stable), key=lambda v, k=k: math.hypot(v.a[0, k], v.b[0, k]))
            m = hb.solve(m.omega, m)
        N, T = 128, m.period
        t = np.concatenate([[0.0], (200 if zeta > 0.01 else 900) * T + T * np.arange(N) / N])
        y0 = [m([0.0])[0, 0] * 1.001, m.velocity([0.0])[0, 0]]
        r = sint.solve_ivp(lambda x, y, w=m.omega, F=F, o=order, z=zeta, sq=square, be=beta: [y[1], F * math.cos(o * w * x) - 2 * z * y[1] - y[0] - sq * y[0] ** 2 - be * y[0] ** 3], (0, t[-1]), y0, t_eval=t, rtol=1e-11, atol=1e-13, method="DOP853")
        c = np.fft.rfft(r.y[0, 1:]) / N
        got = np.concatenate([[m.a[0, 0]], 0.5 * (m.a[0, 1:] - 1j * m.b[0, 1:])])
        out.append((name, m.omega, float(np.abs(c[:25] - got).max() / np.abs(c).max()), [round(float(2 * abs(v)), 4) for v in got[:4]], m.stable))
    two = NonlinearSystem(np.eye(1), np.eye(1) * 0.2, -np.eye(1), lambda q, v, t: q ** 3, lambda q, v, t: ((3 * q ** 2)[None], None))        # two wells
    hb = HarmonicBalance(two, {1: ([0.2], None)}, harmonics=14)
    b = hb.follow(hb.solve(2.6, PeriodicMotion(2.6, np.array([[1.0]]), np.zeros((1, 1)), 0.0)), 1.0, 2.7, up=False, step=0.01)
    i, kind = b.events[0]
    mu, repeats = complex(np.asarray(b.motions[i + 1].multipliers)[0]), []
    for f in (1.01, 0.985):
        w = f * b.motions[i].omega
        T = 2 * math.pi / w
        r = sint.solve_ivp(lambda x, y, w=w: [y[1], 0.2 * math.cos(w * x) - 0.2 * y[1] + y[0] - y[0] ** 3], (0, 602 * T), [1.0, 0.0], t_eval=T * np.array([600, 601, 602]), rtol=1e-11, atol=1e-13, method="DOP853")
        repeats.append((f, abs(float(r.y[0, 1] - r.y[0, 0])), abs(float(r.y[0, 2] - r.y[0, 0]))))
    print("NV3 (largest harmonic, frequency, largest difference of a harmonic, amplitudes 0 to 3, stable)", out, "two wells:", kind, "at", b.motions[i].omega, "multiplier", mu, "(frequency over it, change after one period, after two)", repeats)
    assert all(v[2] <= 1e-6 and v[4] for v in out) and out[0][3][2] > 0.3 * out[0][3][1] and out[1][3][3] > 0.3 * out[1][3][1] and out[2][3][1] > 5 * out[2][3][3]
    assert kind == "period doubling" and mu.real < -1 and abs(mu.imag) < 1e-9
    assert repeats[0][1] <= 1e-6 and repeats[1][1] >= 0.01 and repeats[1][2] <= 1e-6


def test_nv4_a_stiffness_that_pulsates() -> None:
    """Stability limits of Mathieu's equation against its characteristic values; losses move them as they should."""
    err = []
    zero = PeriodicMotion(1.0, np.zeros((1, 2)), np.zeros((1, 2)), 0.0)

    def growth(a: float, q: float, zeta: float = 0.0) -> float:
        s = NonlinearSystem(np.eye(1), np.eye(1) * 2 * zeta, np.eye(1) * a, lambda x, v, t: -2 * q * np.cos(2 * t) * x, lambda x, v, t: ((-2 * q * np.cos(2 * t))[None, None] * np.ones((1, 1, x.shape[1])), None), None, 0)
        return float(np.abs(multipliers(s, zero, 256)).max())
    for q in (0.3, 1.0, 3.0):
        for n in (1, 2):
            lo, hi = float(ssp.mathieu_b(n, q)), float(ssp.mathieu_a(n, q))
            inside, d = growth(0.5 * (lo + hi), q), 1e-3 * (hi - lo) if n == 2 and q < 1 else 1e-5
            sides = [growth(v, q) > 1 + 1e-7 for v in (lo - d, lo + d, hi - d, hi + d)]
            err.append((q, n, inside, sides))
    q = 0.3
    lossy = growth(1.0, q, 0.2) <= 1.0, growth(1.0, q, 0.1) > 1.0                                              # threshold q = 2ζ at a = 1, first order
    print("NV4 (q, tongue, growth inside, unstable below, inside, inside, above)", err, "with losses (stable, unstable)", lossy)
    assert all(v[2] > 1.0005 and v[3] == [False, True, True, False] for v in err) and all(lossy)


def test_nv5_the_polynomial_is_exact() -> None:
    """Force, stiffness and energy of the small model against the whole mesh for large motions on its shapes, plane and solid, grid and
    mesh; a large rotation costs nothing."""
    out = {}
    d = Domain((5, 3), h=0.5, thickness=0.2)
    e = Domain((3, 2, 2), h=1.0)
    m3 = box(2, 2, 1, 2.0, 1.5, 1.0, "T10")
    models = {"Q4 grid": Modal(d, d.dofs(np.arange(4)), nu=0.3, element="Q4"), "H8 grid": Modal(e, e.dofs(np.arange(9)), nu=0.3, element="H8"), "Q9 mesh": beam(6.0, 5, rise=0.7),
              "T10 mesh": MeshModal(MeshElasticity(MeshDomain(m3), D_iso(0.3), np.flatnonzero(np.repeat(m3.points[:, 0] < 1e-9, 3))))}
    for name, m in models.items():
        rng = RNG(1)
        E = rng.uniform(0.5, 2, m.n_elements)
        s = StVKSolid(m, E, 1.0)
        V = np.zeros((s.ndof, 4))
        V[s.free] = rng.normal(size=(s.free.size, 4))
        c = s.on(V)
        q = 0.4 * rng.normal(size=(4, 3))
        f = np.column_stack([V.T @ s.force(V @ x) for x in q.T])
        k = np.stack([V[s.free].T @ (s.tangent(V @ x) @ V[s.free]) for x in q.T], axis=2)
        u = V @ q[:, 0]
        w, h = rng.normal(size=s.ndof), 1e-5
        w[np.setdiff1d(np.arange(s.ndof), s.free)] = 0.0
        diff = (s.force(u + h * w) - s.force(u - h * w))[s.free] / (2 * h)
        X = np.asarray(m.domain.node_coords() if hasattr(m.domain, "node_coords") else m.elastic.problem.mesh.points)
        R = sla.expm(1.3 * (np.array([[0, -1.0], [1, 0]]) if s.dim == 2 else np.array([[0, -0.6, 0.4], [0.6, 0, -0.7], [-0.4, 0.7, 0]])))
        turned = s.force((X @ R.T - X).ravel())
        out[name] = (float(np.abs(c.K @ q + c.force(q) - f).max() / np.abs(f).max()), float(np.abs(c.K[:, :, None] + c.tangent(q)[0] - k).max() / np.abs(k).max()),
                     abs(float(c.energy(q)[0]) / s.energy(u) - 1), float(np.abs(diff - s.tangent(u) @ w[s.free]).max() / np.abs(diff).max()), float(np.abs(turned).max() / np.abs(f).max()),
                     float(abs(s.tangent(np.zeros(s.ndof)) - s.K).max() / abs(s.K).max()))
    with pytest.raises(ValueError, match="added modes"):
        StVKSolid(Modal(d, d.dofs(np.arange(4)), nu=0.3, element="Q4IM"))
    print("NV5 (force, stiffness, energy, stiffness against differences, rotation, stiffness at rest)", out)
    assert all(max(v[0], v[1], v[2], v[4], v[5]) <= 1e-11 and v[3] <= 1e-7 for v in out.values())


def test_nv6_a_beam_between_walls() -> None:
    """Frequency of a thin beam over its amplitude: von Kármán's beam against the elliptic integral for hinged ends [woinowsky_krieger_1950], then the solid
    (three modes and their static derivatives) against that beam for clamped ends; without the derivatives it is far too stiff."""
    hinged = []
    for A in (1.0, 2.0, 3.0):
        # one sine: q̈ + q + (A/r)²/4 q³ in units of the amplitude
        hb = HarmonicBalance(oscillator(1.0, A * A / 4), harmonics=9, even=True)
        m = hb.family([1.0], 1.0, 1.0)
        m = hb.follow(hb.family([1.0], 1.0, 0.05), 0, 9, largest=lambda v: float(v([0.0])[0, 0]) > 1.0, stability=False).motions[-1]
        hinged.append((A, elliptic(1.0, A * A / 4, 1.0), m.omega / elliptic(1.0, A * A / 4, float(m([0.0])[0, 0])) - 1))
    L = 60.0
    theory, middle = kirchhoff_beam(L, 4)
    w0 = math.sqrt(float(sla.eigh(theory.K, theory.M, eigvals_only=True)[0]))
    ht = HarmonicBalance(theory, harmonics=7, even=True)
    model = beam(L, 30)
    s = StVKSolid(model)
    lam, Phi = sla.eigh(s.K.toarray(), s.M.toarray(), subset_by_index=(0, 7))
    full = np.zeros((s.ndof, 8))
    full[s.free] = Phi
    X = model.elastic.problem.mesh.points
    mid = 2 * int(np.argmin(np.abs(X[:, 0] - L / 2) + np.abs(X[:, 1] - 0.5))) + 1
    odd = [j for j in range(8) if abs(full[mid, j]) > 0.1 * np.abs(full[1::2, j]).max()][:3]                          # symmetric bending
    solve = lambda b: np.linalg.solve(s.K.toarray(), b)                                                          # noqa: E731
    out = []
    for name, V in (("with", s.shapes(full[:, odd], solve)), ("without", full[:, odd])):
        c = s.on(V)
        y = c.system()
        hb = HarmonicBalance(y, harmonics=7, even=True)
        mu, Y = sla.eigh(y.K, y.M)
        for target in (0.25, 0.5, 1.0):
            pts = hb.follow(hb.family(Y[:, 0], math.sqrt(mu[0]), 0.02), 0, 10, largest=lambda m, V=V, a=target: m.largest(V[mid]) > a, stability=False).motions
            m = pts[-1]
            A = float(m.largest(V[mid]))
            q = ht.follow(ht.family(np.eye(4)[0], w0, 0.02), 0, 10, largest=lambda v, a=A: v.largest(middle) > a, stability=False, step=0.02).motions
            a0, a1 = (float(v.largest(middle)) for v in q[-2:])
            o0, o1 = (v.omega / w0 for v in q[-2:])
            ref = o0 + (o1 - o0) * (A - a0) / (a1 - a0)
            out.append((name, V.shape[1], A, m.omega / math.sqrt(mu[0]), ref, (m.omega / math.sqrt(mu[0]) - 1) / (ref - 1)))
    print("NV6 hinged (amplitude over radius, exact, difference)", hinged, "first frequency, solid over theory", math.sqrt(lam[0]) / w0, "clamped (shapes, amplitude over depth, solid, theory, ratio of the shifts)", out)
    assert max(abs(v[2]) for v in hinged) <= 1e-8 and abs(math.sqrt(lam[0]) / w0 - 1) <= 5e-3
    assert all(abs(v[5] - 1) <= 0.01 for v in out if v[0] == "with") and all(v[5] > 1.2 for v in out if v[0] == "without")


def test_nv7_an_arch_that_softens() -> None:
    """A shallow arch: backbone of the small model against all degrees of freedom of the mesh."""
    model = beam(24.0, 8, rise=1.2)
    s = StVKSolid(model)
    lam, Phi = sla.eigh(s.K.toarray(), s.M.toarray(), subset_by_index=(0, 5))
    full = np.zeros((s.ndof, 6))
    full[s.free] = Phi
    X = model.elastic.problem.mesh.points
    mid = 2 * int(np.argmin(np.abs(X[:, 0] - 12.0) + np.abs(X[:, 1] - 1.7))) + 1
    sym = [j for j in range(6) if abs(full[mid, j]) > 0.1 * np.abs(full[1::2, j]).max()][:3]
    c = s.on(s.shapes(full[:, sym], lambda b: np.linalg.solve(s.K.toarray(), b)))
    small, big = HarmonicBalance(c.system(), harmonics=4, even=True), HarmonicBalance(s.system(), harmonics=4, samples=32, even=True)
    j = sym[0]
    w = math.sqrt(lam[j])
    shape = c.shapes[s.free].T @ (s.M @ Phi[:, j])
    a = 1.0 / abs(full[mid, j])
    out, was = [], None
    for size in 0.05 * np.arange(1, 12):
        p = was = small.family(shape, w, size * a, was)
        if round(20 * size) not in (3, 7, 11):
            continue
        q = big.family(Phi[:, j], w, size * a, PeriodicMotion(p.omega, c.shapes[s.free] @ p.a, c.shapes[s.free] @ p.b, 0.0), tol=1e-10)
        out.append((size, p.omega / w, q.omega / w, (p.omega - q.omega) / (q.omega - w), p.beyond))
    print("NV7 unknowns", c.r, s.free.size, "(amplitude over depth, small, all, difference over the shift, left out)", out)
    assert all(v[2] < 1 for v in out) and all(abs(v[3]) <= 0.02 for v in out) and out[2][2] < 0.97


def test_nv8_energy_that_moves_between_modes() -> None:
    """Two modes with the frequencies 1 and close to 3 that a cubic term couples: branch against shooting; the third harmonic of the
    second mode grows where they meet."""
    eps, zeta, F = 0.2, 0.01, 0.02

    def system(w2: float) -> NonlinearSystem:
        def force(q: np.ndarray, v: Any, t: Any) -> np.ndarray:
            return np.stack([eps * (q[0] ** 3 + 3 * q[0] ** 2 * q[1]), eps * (q[0] ** 3 + q[1] ** 3)])

        def tangent(q: np.ndarray, v: Any, t: Any) -> tuple[np.ndarray, None]:
            return eps * np.array([[3 * q[0] ** 2 + 6 * q[0] * q[1], 3 * q[0] ** 2], [3 * q[0] ** 2, 3 * q[1] ** 2]]), None
        return NonlinearSystem(np.eye(2), np.diag([2 * zeta, 2 * zeta * w2]), np.diag([1.0, w2 * w2]), force, tangent)
    out = {}
    for w2 in (3.15, 4.2):
        s = system(w2)
        hb = HarmonicBalance(s, {1: ([F, 0.0], None)}, harmonics=11)
        b = hb.follow(hb.solve(0.9), 0.85, 1.25, step=0.05)
        top = max(b.motions, key=lambda m: float(np.hypot(m.a[1, 3], m.b[1, 3])))
        err = 0.0
        for i in np.linspace(2, len(b.motions) - 2, 6).astype(int):
            m = b.motions[i]
            y0 = np.concatenate([m([0.0])[:, 0], m.velocity([0.0])[:, 0]])
            y, _ = shoot(s, lambda t, w=m.omega: np.array([F * math.cos(w * t), 0.0]), m.period, y0)
            err = max(err, float(np.abs(y - y0).max()))
        out[w2] = (float(np.hypot(top.a[1, 3], top.b[1, 3])), float(top.largest([1.0, 0.0])), top.omega, err, b.events, len(b.motions))
    print("NV8 (third harmonic of the second mode, first mode, frequency, against shooting, events, points)", out)
    assert all(v[3] <= 1e-7 for v in out.values()) and out[3.15][0] / out[3.15][1] ** 3 > 3 * out[4.2][0] / out[4.2][1] ** 3


def test_nv9_what_a_linear_calculation_says() -> None:
    """The clamped beam under a load over its length, damping 1 %: largest answer and its frequency against the linear ones for loads that
    give 0.1, 0.3 and 1 depths in the linear calculation."""
    L = 60.0
    model = beam(L, 24)
    s = StVKSolid(model)
    _, Phi = sla.eigh(s.K.toarray(), s.M.toarray(), subset_by_index=(0, 5))
    full = np.zeros((s.ndof, 6))
    full[s.free] = Phi
    X = model.elastic.problem.mesh.points
    mid = 2 * int(np.argmin(np.abs(X[:, 0] - L / 2) + np.abs(X[:, 1] - 0.5))) + 1
    sym = [j for j in range(6) if abs(full[mid, j]) > 0.1 * np.abs(full[1::2, j]).max()][:2]
    c = s.on(s.shapes(full[:, sym], lambda b: np.linalg.solve(s.K.toarray(), b)))
    y = c.system(0.01)
    w = math.sqrt(sla.eigh(y.K, y.M, eigvals_only=True)[0])
    up = np.zeros(s.ndof)
    up[1::2] = 1.0
    p = c.load(np.where(np.isin(np.arange(s.ndof), s.free), 1.0, 0.0) * np.asarray(model.whole_mass(np.ones(model.n_elements)) @ up))
    unit = np.linalg.solve(y.K - w * w * y.M + 1j * w * y.C, p)
    linear = abs(c.shapes[mid] @ unit)
    out = []
    for A in (0.1, 0.3, 1.0):
        hb = HarmonicBalance(y, {1: (p * A / linear, None)}, harmonics=5)
        b = hb.follow(hb.solve(0.9 * w), 0.85 * w, 1.6 * w, step=0.08)
        i = int(np.argmax(b.largest(c.shapes[mid])))
        top = b.motions[i]
        fold = [b.motions[k].omega / w for k, v in b.events if v == "fold"]
        out.append((A, float(top.largest(c.shapes[mid])), top.omega / w, fold, len(b.motions)))
    print("NV9 (linear peak over depth, peak, frequency over the linear one, folds)", out)
    assert abs(out[0][1] / 0.1 - 1) <= 0.01 and out[2][2] > 1.05 and len(out[2][3]) == 2 and abs((out[1][2] - 1) / (out[0][2] - 1) / 9 - 1) <= 0.15


def test_nv10_a_load_that_comes_suddenly() -> None:
    """One degree of freedom: the limit from the energy against motions in time. An arch: the sudden load against the static limit of the
    same model; the energy of the motion is kept."""
    W = [0.0, 0.0, 0.5, -0.55, 0.16]                                                                                # q²/2 − 0.55q³ + 0.16q⁴
    one = NonlinearSystem(np.eye(1), np.zeros((1, 1)), np.eye(1), lambda q, v, t: 3 * W[3] * q ** 2 + 4 * W[4] * q ** 3, lambda q, v, t: ((6 * W[3] * q + 12 * W[4] * q ** 2)[None], None))
    static, sudden = energy_limit(np.array(W))
    r = sudden_load_limit(one, [1.0], [1.0], 2.0, 200.0, 0.5 * sudden, static, 1e-6)
    model = beam(24.0, 8, rise=2.0)
    s = StVKSolid(model)
    _, Phi = sla.eigh(s.K.toarray(), s.M.toarray(), subset_by_index=(0, 5))
    full = np.zeros((s.ndof, 6))
    full[s.free] = Phi
    X = model.elastic.problem.mesh.points
    mid = 2 * int(np.argmin(np.abs(X[:, 0] - 12.0) + np.abs(X[:, 1] - 2.5))) + 1
    sym = [j for j in range(6) if abs(full[mid, j]) > 0.1 * np.abs(full[1::2, j]).max()][:3]
    c = s.on(s.shapes(full[:, sym], lambda b: np.linalg.solve(s.K.toarray(), b)))
    y = c.system()
    f = np.zeros(s.ndof)
    f[1::2] = -1.0
    p = c.load(np.asarray(model.whole_mass(np.ones(model.n_elements)) @ f))
    m = -c.shapes[mid]
    # static limit: largest load along the path, with the deflection of the middle given
    def equilibrium(d: float, start: np.ndarray) -> np.ndarray:
        x = start.copy()
        for _ in range(60):
            g = np.append(y.K @ x[:-1] + c.force(x[:-1, None])[:, 0] - x[-1] * p, m @ x[:-1] - d)
            if np.abs(g).max() <= 1e-13:
                break
            J = np.block([[y.K + c.tangent(x[:-1, None])[0][:, :, 0], -p[:, None]], [m[None, :], np.zeros((1, 1))]])
            x = x - np.linalg.solve(J, g)
        return x
    x, path = np.zeros(c.r + 1), []
    for d in np.linspace(0.02, 2.2, 110):
        x = equilibrium(float(d), x)
        path.append((float(d), float(x[-1])))
    peak = max(range(1, 109), key=lambda i: path[i][1] if path[i][1] > path[i - 1][1] and path[i][1] > path[i + 1][1] else -1)
    limit = path[peak][1]
    w = math.sqrt(sla.eigh(y.K, y.M, eigvals_only=True)[0])
    snap = sudden_load_limit(y, p * limit, m, 2.5, 25 * 2 * math.pi / w, 0.5, 1.05, 5e-3)
    t, q, _ = motion_from_rest(y, 0.6 * limit * p, 40 / w)
    v = np.gradient(q, t, axis=1, edge_order=2)
    e = 0.5 * np.einsum("at,ab,bt->t", v, y.M, v) + c.energy(q) - 0.6 * limit * p @ q
    print("NV10 one degree of freedom: static", static, "sudden", sudden, "in time", (r.survived, r.failed), "arch: static limit", limit, "at", path[peak][0], "sudden over static", (snap.survived, snap.failed), "largest deflection", snap.largest,
          "energy", float(np.abs(e[3:-3]).max() / c.energy(q).max()))
    assert r.survived <= sudden * (1 + 1e-6) and r.failed >= sudden * (1 - 1e-6) and r.failed / r.survived - 1 <= 1.1e-6
    assert 0.5 < snap.survived < 1.0 and np.abs(e[3:-3]).max() / c.energy(q).max() <= 0.02


def test_nv11_refusals() -> None:
    """What cannot be asked."""
    s = oscillator(1.0, 1.0, 0.1)
    with pytest.raises(ValueError, match="no damping"):
        HarmonicBalance(s, even=True).family([1.0], 1.0, 0.1)
    with pytest.raises(ValueError, match="harmonic 9"):
        HarmonicBalance(s, {9: ([1.0], None)}, harmonics=5)
    with pytest.raises(ValueError, match="no hill"):
        energy_limit(np.array([0, 0, 1.0, 0, 1.0]))
    with pytest.raises(ValueError, match="does not lie between"):
        sudden_load_limit(oscillator(), [1.0], [1.0], 50.0, 10.0, 0.1, 0.2)
    assert HarmonicBalance(s, {1: ([1.0], None)}).solve(0.2).stable and brentq(lambda x: elliptic(1, 1, x) - 1.1, 0, 3) > 0


def test_nv12_post_hoc_damping_that_grows_with_the_motion() -> None:
    """Added after the preregistration: drag c|q̇|q̇ beside viscous damping. Motions against shooting; the peak against the damping ratio
    ζ + 4cωA/3π of the same loss in a cycle."""
    zeta, c = 0.005, 0.2
    s = NonlinearSystem(np.eye(1), np.eye(1) * 2 * zeta, np.eye(1), lambda q, v, t: c * np.abs(v) * v, lambda q, v, t: (np.zeros((1, 1, q.shape[1])), (2 * c * np.abs(v))[None]), None, 0)
    out = []
    for F in (0.002, 0.02, 0.2):
        hb = HarmonicBalance(s, {1: ([F], None)}, harmonics=15, samples=512)
        m = hb.solve(1.0)
        A = float(m.largest([1.0]))
        y0 = np.array([m([0.0])[0, 0], m.velocity([0.0])[0, 0]])
        y, X = shoot(s, lambda t, F=F: np.array([F * math.cos(t)]), m.period, y0 * 1.01)
        assert m.multipliers is not None
        same = brentq(lambda a, F=F: F / (2 * (zeta + 4 * c * a / (3 * math.pi))) - a, 1e-9, 1e3)
        out.append((F, A, F / (2 * zeta), A / same - 1, float(np.abs(y - y0).max() / A), float(np.abs(np.sort(np.abs(m.multipliers)) - np.sort(np.abs(np.linalg.eigvals(X)))).max()), m.beyond))
    print("NV12 (load, peak, peak without drag, against the same loss in a cycle, against shooting, multipliers, left out)", out)
    assert all(abs(v[3]) <= 0.01 and v[4] <= 1e-4 and v[5] <= 1e-4 for v in out) and out[2][1] < 0.1 * out[2][2]
