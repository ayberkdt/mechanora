"""DY17: structures that turn (prereg DY17_rotating.md)."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
import pytest
import scipy.integrate as sint
import scipy.linalg as sla
from scipy.optimize import brentq

from toporlogy.core.domain import Domain
from toporlogy.fem.body_motion import BodyMotion, rigid_motions
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.mesh.mesh import Mesh, rectangle
from toporlogy.fem.modal import Modal
from toporlogy.fem.rotating import Bearing, RotatingStructure
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.solvers.gyroscopic import whirl_count
from toporlogy.solvers.polynomial_eigen import quadratic_modes

RNG = np.random.default_rng


def nodes_of(d: Domain, **at: float) -> np.ndarray:
    X = np.asarray(d.node_coords())
    on = np.ones(len(X), bool)
    for k, v in at.items():
        on &= np.abs(X[:, "xyz".index(k)] - v) < 1e-9
    return np.flatnonzero(on)


def rotor(length: int, disc: tuple[int, int], side: int = 6, shaft: tuple[int, int] = (2, 2), both: bool = False, element: str = "H8IM", stiff: float = 1e5,
          light: float = 1e-8) -> tuple[Modal, np.ndarray, np.ndarray, np.ndarray]:
    """A stiff heavy square disc between the layers ``disc`` of a light shaft along z, held at z = 0 (and at the other end): model,
    moduli, densities, nodes of the disc."""
    n = (side, side, length)
    f = np.zeros(n)
    lo = [(side - s) // 2 for s in shaft]
    f[lo[0]:lo[0] + shaft[0], lo[1]:lo[1] + shaft[1], :] = 1
    f[:, :, disc[0]:disc[1]] = 1
    d = Domain(n, h=1.0, frac=f)
    used = np.unique(d.edof[d.active_elements] // 3)
    hold = np.intersect1d(np.concatenate([nodes_of(d, z=0), nodes_of(d, z=length)]) if both else nodes_of(d, z=0), used)
    m = Modal(d, d.dofs(hold), nu=0.3, element=element)
    in_disc = np.zeros(n, bool)
    in_disc[:, :, disc[0]:disc[1]] = True
    on = in_disc.ravel()[d.active_elements]
    return m, np.where(on, stiff, 1.0), np.where(on, 1.0, light), np.unique(d.edof[d.active_elements[on]] // 3)


def two_dof(m: Modal, E: np.ndarray, rho: np.ndarray, s: RotatingStructure) -> tuple[np.ndarray, float, float, float]:
    """(stiffness (2, 2) of the shaft against deflection and slope of the disc, its mass, moments across and about the axis)."""
    b = BodyMotion(m.whole_mass(np.where(rho > 0.5, rho, 0.0)), s.nodes)
    dist = b.distribution
    R = rigid_motions(s.nodes, dist.centre)
    M = m.whole_mass(np.where(rho > 0.5, rho, 0.0))
    G = np.column_stack([np.asarray(M @ R[:, i]) for i in (0, 4)])
    G = G[s.free] / np.array([dist.mass, dist.inertia[1, 1]])
    return np.linalg.inv(G.T @ np.linalg.solve(s.K.toarray(), G)), dist.mass, float(dist.inertia[1, 1]), float(dist.inertia[2, 2])


def test_ro1_matrices_balance_and_neutral_motions() -> None:
    """Resultants of the load of the spin against mass, centre and inertia; symmetry; a body with a random density: tilting it with its
    axis is a motion with λ = iΩ, turning it about the axis one with λ = 0; an axis that is not a principal one is refused."""
    d = Domain((5, 4, 3), h=0.7, origin=(4.0, -7.0, 3.0))
    rho = RNG(0).uniform(0.2, 1, d.ne)
    held = Modal(d, d.dofs(nodes_of(d, x=4.0)), nu=0.3)
    e, p = np.array([0.3, -0.5, 0.8]) / math.sqrt(0.98), np.array([3.0, -5.0, 4.0])
    s = RotatingStructure(held, 50.0, rho, e, p)
    dist = BodyMotion(held.whole_mass(rho), s.nodes).distribution
    F = s.load.reshape(-1, 3)
    r = dist.centre - p
    J = dist.inertia_about(p)
    res = float(np.abs(F.sum(0) - dist.mass * (r - e * (r @ e))).max() / dist.mass), float(np.abs(np.cross(s.nodes - p, F).sum(0) + np.cross(e, J @ e)).max() / np.abs(J).max())
    sym = float(abs(s.G + s.G.T).max() / abs(s.G).max()), float(abs(s.S - s.S.T).max() / abs(s.S).max()), float(abs(s.KS - s.KS.T).max() / abs(s.KS).max())
    free = Modal(d, [], nu=0.3, sigma=-1e-3)
    axes = BodyMotion(free.whole_mass(rho), s.nodes).distribution.principal
    out = {}
    for i in range(3):
        b = RotatingStructure(free, 50.0, rho, axes.direction(i))
        O = 0.7
        M, C, K = b.matrices(O)
        R = rigid_motions(b.nodes, b.point)[:, 3:]
        a, c, ax = b.frame
        x = (R @ (a + 1j * c))[b.free]
        T = -O * O * (M @ x) + 1j * O * (C @ x) + K @ x
        y = (R @ ax)[b.free]
        size = float(np.linalg.norm(O * O * (M @ x)))
        out[i] = float(np.linalg.norm(T) / size), float(np.linalg.norm(K @ y) / size), float(np.linalg.norm(b.K @ (b.steady[b.free]) - b.load[b.free]) / np.linalg.norm(b.load))
    with pytest.raises(ValueError, match="principal axis"):
        RotatingStructure(free, 50.0, rho, (0.0, 0.0, 1.0))
    with pytest.raises(ValueError, match="principal axis"):
        RotatingStructure(free, 50.0, rho, axes.direction(2), dist.centre + 0.1)
    print("RO1 resultants (force, moment)", res, "symmetry (G, S, K stress)", sym, "neutral motions (tilt, turn), equilibrium", out)
    assert max(res) <= 1e-12 and max(sym) <= 1e-12 and max(max(v) for v in out.values()) <= 1e-10


def test_ro2_a_nearly_rigid_body_in_space() -> None:
    """Nutation about all three principal axes against the rigid body; the difference falls with the stiffness."""
    d = Domain((6, 4, 2), h=1.0)
    rho = RNG(3).uniform(0.3, 1, d.ne)
    m = Modal(d, [], nu=0.3, sigma=-1e-3)
    X = np.asarray(d.node_coords())
    ax = BodyMotion(m.whole_mass(rho), X).distribution.principal
    J = np.asarray(ax.moments)
    out = {}
    for i in range(3):
        a, b = (J[j] for j in range(3) if j != i)
        q = (J[i] - a) * (J[i] - b) / (a * b)
        want = 1j * math.sqrt(q) if q > 0 else math.sqrt(-q)
        err = []
        for E in (1e4, 1e5):
            z = RotatingStructure(m, E, rho, ax.direction(i)).modes(1.0, 5)
            tilt = float(np.abs(z.lam - 1j).min())
            err.append((z.lam[np.argmin(np.abs(z.lam - want))] - want, tilt, float(np.sort(np.abs(z.lam))[0])))
        limit = (10 * err[1][0] - err[0][0]) / 9
        out[i] = (want, abs(err[0][0]), abs(err[1][0]), abs(err[0][0]) / abs(err[1][0]), abs(limit), max(err[0][1], err[1][1]), max(err[0][2], err[1][2]))
    print("RO2 (rigid value, error at 1e4, 1e5, ratio, extrapolated, tilt, turn)", out)
    assert all(9.9 <= v[3] <= 10.1 and v[4] <= 1e-6 and v[5] <= 1e-7 and v[6] <= 1e-4 for v in out.values())


def beam_reference(eta: float, n: int = 14) -> float:
    """First frequency ω√(ρAL⁴/EI) of a turning clamped beam that vibrates along the axis: Ritz method with polynomials."""
    t, w = np.polynomial.legendre.leggauss(60)
    x, w = 0.5 * (t + 1), 0.5 * w
    P = [np.polynomial.legendre.Legendre.basis(j, domain=[0, 1]) for j in range(n)]
    x2 = np.polynomial.Polynomial([0, 0, 1])
    phi = [np.polynomial.Polynomial(p.convert(kind=np.polynomial.Polynomial).coef) * x2 for p in P]
    v, dv, ddv = (np.array([f.deriv(k)(x) if k else f(x) for f in phi]) for k in (0, 1, 2))
    K = (ddv * w) @ ddv.T + eta ** 2 * (dv * w * 0.5 * (1 - x ** 2)) @ dv.T
    return math.sqrt(float(sla.eigh(K, (v * w) @ v.T, eigvals_only=True)[0]))


def test_ro3_a_blade() -> None:
    """A slender beam that turns: motion along the axis against the beam theory with tension; motion in the plane of the turn has
    ω² less by Ω²; the straight line of ω² over Ω²."""
    L = 60
    d = Domain((L, 1, 1), h=1.0)
    m = Modal(d, d.dofs(nodes_of(d, x=0.0)), nu=0.0, element="H8IM")
    s = RotatingStructure(m, 1.0, 1.0, (0, 0, 1), (0.0, 0.5, 0.5))
    unit = math.sqrt(1 / 12) / L ** 2
    rest = s.modes(0.0, 2)
    f0 = float(rest.lam[0].imag / unit)
    out, B = [], None
    for eta in (3.0, 6.0, 12.0):
        z = s.modes(eta * unit, 4)
        amp = np.abs(z.X.reshape(-1, 3, 4)).max(0)                                                                # largest per direction
        flap, lag = (int(next(j for j in range(4) if amp[c, j] > 0.9 * amp[:, j].max())) for c in (2, 1))
        w, v = float(z.lam[flap].imag / unit), float(z.lam[lag].imag / unit)
        out.append((eta, w, beam_reference(eta), (w / f0) / (beam_reference(eta) / beam_reference(0.0)) - 1, (w * w - v * v) / eta ** 2 - 1))
    P = rest.X[:, :2].real
    flap0 = P[:, 0] if np.abs(P[2::3, 0]).max() > np.abs(P[1::3, 0]).max() else P[:, 1]
    B = s.southwell(flap0 * (np.arange(s.ndof) % 3 == 2))
    slope = (beam_reference(0.5) ** 2 - beam_reference(0.0) ** 2) / 0.25
    print("RO3 at rest", f0, "theory", beam_reference(0.0), "(rate, flapping, theory, difference, plane relation)", out, "Southwell", B, "theory", slope)
    assert abs(f0 / beam_reference(0.0) - 1) <= 5e-3 and all(abs(v[3]) <= 3e-3 and abs(v[4]) <= 5e-3 for v in out) and abs(B[0] / slope - 1) <= 0.02


def test_ro4_none_is_missing() -> None:
    """The count of whirl frequencies against all eigenvalues of a small structure; the few lowest against the same; the count refuses
    damping and a stiffness that is not positive definite."""
    d = Domain((4, 3, 2), h=1.0)
    m = Modal(d, d.dofs(nodes_of(d, x=0.0)), nu=0.3)
    rho = RNG(5).uniform(0.3, 1, d.ne)
    s = RotatingStructure(m, 1.0, rho, (0.2, 0.4, 1.0), (0.5, 1.0, 0.0))
    wrong, off, seen = 0, 0.0, 0
    for O in (0.0, 0.02, 0.05):
        M, C, K = s.matrices(O)
        w = np.sort(quadratic_modes(M, C, K, left=False).lam.imag)
        w = w[w > 0]
        for x in np.concatenate([RNG(1).uniform(0.5 * w[0], w[40], 12), [w[-1] * 1.01]]):
            wrong += whirl_count(M, C, K, float(x)) != int((w < x).sum())
            seen += 1
        z = s.modes(O, 8, count=True)
        off = max(off, float(np.abs(np.sort(z.lam.imag) - w[:8]).max() / w[7]))
        assert w.size == M.shape[0] and z.counted is not None and z.counted <= 8
    c = s.critical_speeds(1)[0][0]
    with pytest.raises(ValueError, match="positive definite"):
        M, C, K = s.matrices(1.2 * c)
        whirl_count(M, C, K, 0.1)
    with pytest.raises(ValueError, match="skew"):
        M, C, K = RotatingStructure(m, 1.0, rho, (0, 0, 1), (0, 1, 1), internal=0.1).matrices(0.01)
        whirl_count(M, C, K, 0.1)
    print("RO4 wrong counts", wrong, "of", seen, "lowest eight against all", off, "critical", c)
    assert wrong == 0 and off <= 1e-9


def test_ro5_a_disc_at_the_end_of_a_shaft() -> None:
    """Whirl speeds of an overhung disc against the two-degree-of-freedom rotor with its gyroscopic moment, seen from outside; without
    the stress stiffness of the disc they are wrong; critical speed and the answer to a load that turns along."""
    m, E, rho, _ = rotor(14, (12, 14))
    s = RotatingStructure(m, E, rho, (0, 0, 1), (3.0, 3.0, 0.0))
    k, mass, It, Ip = two_dof(m, E, rho, s)
    w0 = math.sqrt(sla.eigh(k, np.diag([mass, It]), eigvals_only=True)[0])

    def theory(O: float) -> np.ndarray:
        q = quadratic_modes(np.diag([mass, It]).astype(complex), np.diag([0, -1j * O * Ip]), k.astype(complex), left=False)
        return np.sort(q.lam.imag)
    plain = RotatingStructure(m, E, rho, (0, 0, 1), (3.0, 3.0, 0.0), stress=False)
    out = []
    for f in (0.3, 1.0, 2.5):
        O = f * w0
        z, p = s.modes(O, 6), plain.modes(O, 6)
        on, op = (np.abs(v.whirl) > 0.5 for v in (z, p))                                                            # twisting does not whirl
        seen, wrong = (np.sort(O + np.sign(v.whirl[q]) * v.lam.imag[q])[-3:] for v, q in ((z, on), (p, op)))
        out.append((f, seen / w0, theory(O)[-3:] / w0, float(np.abs(seen / theory(O)[-3:] - 1).max()), float(np.abs(np.abs(z.whirl[on]) - 1).max()), float(np.abs(wrong / theory(O)[-3:] - 1).max())))
    want = brentq(lambda x: np.linalg.det((k - x * x * np.diag([mass, It - Ip])) / np.diag(k)), 0.5 * w0, 1.8 * w0)
    c, X = s.critical_speeds(3)
    low = float(np.abs(s.modes(c[0], 2).lam).min() / c[0])
    b = np.zeros(s.ndof)
    R = rigid_motions(s.nodes, BodyMotion(m.whole_mass(np.where(rho > 0.5, 1.0, 0.0)), s.nodes).centre)
    b[:] = np.asarray(m.whole_mass(np.where(rho > 0.5, 1.0, 0.0)) @ R[:, 0]) / mass                                    # a unit force on the disc
    ans = []
    for f in (0.5, 0.9, 1.5):
        O = f * want
        u = s.response(O, b) - s.response(O)
        ans.append(float((b @ u) / np.linalg.solve(k - O * O * np.diag([mass, It - Ip]), [1.0, 0.0])[0] - 1))
    print("RO5 (rate, seen from outside, theory, difference, whirl - 1, difference without stress)", out, "critical", c / w0, "theory", want / w0, "lowest frequency there", low, "turning load", ans)
    assert all(v[3] <= 2e-3 and v[4] <= 1e-3 for v in out) and out[2][5] >= 0.05
    assert abs(c[0] / want - 1) <= 1e-3 and abs(c[1] / c[0] - 1) <= 1e-6 and low <= 1e-3 and np.abs(ans).max() <= 1e-2


def test_ro6_losses_in_the_shaft() -> None:
    """A disc in the middle of a shaft that loses energy: the forward whirl grows beyond ω₀(1 + c/(βk)), c the damping from outside; below
    it everything dies out; losses that stand still never do harm [smith_1933]."""
    m, E, rho, disc = rotor(14, (6, 8), both=True)
    beta = 0.5
    s0 = RotatingStructure(m, E, rho, (0, 0, 1), (3.0, 3.0, 0.0))
    k, mass, *_ = two_dof(m, E, rho, s0)
    k = 1.0 / np.linalg.inv(k)[0, 0]
    w0, out = math.sqrt(k / mass), []

    def grow(O: float, s: RotatingStructure) -> float:
        z = s.modes(O, 4)
        return float(z.lam.real[np.abs(z.whirl) > 0.5].max() / w0)                                                  # bending; the damper does not feel twisting
    for ratio in (0.0, 0.5, 2.0):
        s = RotatingStructure(m, E, rho, (0, 0, 1), (3.0, 3.0, 0.0), [Bearing(disc, 0.0, ratio * beta * k)], internal=beta)
        want = w0 * (1 + ratio)
        lo, hi = 0.9 * want, 1.1 * want
        out.append((ratio, brentq(lambda x, s=s: grow(x, s), lo, hi, xtol=1e-6 * w0) / want - 1, grow(0.5 * want, s), grow(1.5 * want, s)))
    outer = RotatingStructure(m, E, rho, (0, 0, 1), (3.0, 3.0, 0.0), [Bearing(disc, 0.0, 0.1 * mass * w0)])
    still = [grow(f * w0, outer) for f in (0.5, 1.5, 4.0)]
    felt = [float(outer.modes(f * w0, 4).lam.real.min() / w0) for f in (0.5, 1.5, 4.0)]
    print("RO6 (outside over inside damping, threshold against theory, growth below, above)", out, "damping that stands still", still, felt)
    # modes with a node at the disc do not feel this damper: their growth is a zero, whose sign is rounding
    assert all(abs(v[1]) <= 2e-3 and v[2] < 0 < v[3] for v in out) and max(still) <= 1e-9 and max(felt) <= -1e-3


def test_ro7_bearings_that_differ_by_direction() -> None:
    """A round rotor on such bearings: Floquet exponents against the two oscillators seen from outside; an unround one: against the
    monodromy matrix of the same few modes integrated in time; the number of harmonics."""
    m, E, rho, disc = rotor(12, (5, 7), both=True)
    c = (3.0, 3.0, 0.0)
    s0 = RotatingStructure(m, E, rho, (0, 0, 1), c)
    k, mass, *_ = two_dof(m, E, rho, s0)
    k = 1.0 / np.linalg.inv(k)[0, 0]
    w0 = math.sqrt(k / mass)
    kb, cb = np.array([[0.6 * k, 0.2 * k], [0.2 * k, 0.1 * k]]), 0.02 * mass * w0 * np.array([[2.0, 0.3], [0.3, 1.0]])
    s = RotatingStructure(m, E, rho, (0, 0, 1), c, [Bearing(disc, kb, cb)])
    O = 0.37 * w0

    def fold(z: np.ndarray) -> np.ndarray:
        z = np.asarray(z, complex)
        return z.real + 1j * (np.mod(z.imag + O, 2 * O) - O)
    fixed = quadratic_modes(mass * np.eye(2), cb, k * np.eye(2) + kb, left=False).lam
    want = fold(np.concatenate([fixed + 1j * O, fixed - 1j * O]))
    lam, share = s.floquet(O, 40, modes=10)
    off = float(max(np.abs(fold(lam) - v).min() for v in want) / w0)
    with pytest.raises(ValueError, match="floquet"):
        s.modes(O)
    # a flat shaft
    m2, E2, r2, disc2 = rotor(12, (5, 7), shaft=(4, 2), both=True)
    w1 = float(RotatingStructure(m2, E2, r2, (0, 0, 1), c).modes(0.0, 2).lam.imag.min())
    s2 = RotatingStructure(m2, E2, r2, (0, 0, 1), c, [Bearing(disc2, kb, cb)])
    V, err, growth = s2.reduced(4), [], []
    for f in (0.37, 1.5):
        O = f * w1
        M, C0, K0, Cp, Kp = s2.small(O, V)
        n = len(M)
        Mi = np.linalg.inv(M)

        def rhs(t: float, y: np.ndarray, O: float = O, Mi: np.ndarray = Mi, n: int = n, C0: Any = C0, K0: Any = K0, Cp: Any = Cp, Kp: Any = Kp) -> np.ndarray:
            u, v = y.reshape(2 * n, -1)[:n], y.reshape(2 * n, -1)[n:]
            q = np.exp(2j * O * t)
            return np.concatenate([v, -Mi @ ((C0 + 2 * (Cp * q).real) @ v + (K0 + 2 * (Kp * q).real) @ u)]).ravel()
        top = math.sqrt(float(np.abs(sla.eigvals(K0, M)).max()))
        mono = sint.solve_ivp(rhs, (0, math.pi / O), np.eye(2 * n).ravel(), method="DOP853", rtol=1e-11, atol=1e-14, max_step=1.0 / top).y[:, -1].reshape(2 * n, 2 * n)
        mult = np.log(np.linalg.eigvals(mono).astype(complex)) * O / math.pi
        mult = mult[np.abs(mult.real) > 1e-3 * w1]                                                                # those that feel the bearing
        growth.append((f, float(mult.real.max() / w1), mult.size))
        for h in (1, 2, 3, 5):
            z, _ = s2.floquet(O, 400, modes=4, harmonics=h)
            err.append(float(max(np.abs(fold(z) - v).min() for v in fold(mult)) / w1))
    print("RO7 round rotor", off, "unround rotor against the monodromy matrix with 1, 2, 3, 5 harmonics, at two rates", err, "rate, largest real part, exponents compared", growth)
    assert off <= 2e-3 and max(err[2], err[6]) <= 1e-6 and max(err[3], err[7]) <= 1e-7 and growth[0][1] < 0 < growth[1][1]


def test_ro8_a_satellite_that_loses_energy() -> None:
    """A free body with losses inside: it is stable about the axis of the largest moment and unstable about that of the smallest, and the
    rate agrees with the energy that its small strain loses, computed from one static solution."""
    d = Domain((6, 4, 2), h=1.0)
    m = Modal(d, [], nu=0.3, sigma=-1e-3)
    X, rho = np.asarray(d.node_coords()), np.ones(d.ne)
    J = np.asarray(BodyMotion(m.whole_mass(rho), X).distribution.principal.moments)
    out = {}
    for i, name in ((0, "smallest"), (2, "largest")):
        got = []
        for E, beta in ((1e4, 1e-3), (1e4, 2e-3), (1e5, 1e-3)):
            s = RotatingStructure(m, E, rho, np.eye(3)[[0, 1, 2][i]] if i else (1, 0, 0), internal=beta)
            O = 1.0
            z = s.modes(O, 5)
            a, b = (J[j] for j in range(3) if j != i)
            wn = math.sqrt((J[i] - a) * (J[i] - b) / (a * b))
            lam = z.lam[np.argmin(np.abs(z.lam - 1j * wn))]
            R = rigid_motions(s.nodes, s.point)[s.free][:, 3:] @ s.frame.T
            T0 = lambda v, x, s=s, O=O: v * v * (s.M @ x) + 2 * v * O * (s.G @ x) + O * O * ((s.KS + s.S) @ x)       # noqa: E731
            small = R.T @ T0(1j * wn, R + 0j)
            r = R @ np.linalg.svd(small)[2][-1].conj()
            q = T0(1j * wn, r)
            free, pins = np.arange(s.free.size), s._pins
            keep = np.setdiff1d(free, pins)
            u = np.zeros(s.free.size, complex)
            u[keep] = np.linalg.solve(s.K.toarray()[np.ix_(keep, keep)], q[keep])
            delta = (q.conj() @ u) / (1 + 1j * wn * beta) / (r.conj() @ (2j * wn * (s.M @ r) + 2 * O * (s.G @ r)))
            got.append((lam.real, delta.real, lam.real / delta.real - 1, abs(lam - 1j * wn - delta) / abs(delta)))
        out[name] = got
    print("RO8 (growth, from the lost energy, difference, difference with the shift of the frequency)", out)
    for name, sign in (("smallest", 1), ("largest", -1)):
        g = out[name]
        assert all(sign * v[0] > 0 for v in g) and g[2][3] <= 1e-3 and abs(g[1][0] / g[0][0] - 2) <= 0.01 and abs(g[0][0] / g[2][0] - 100 / 10) <= 0.05 * 10


def ring(n: int, R: float, t: float) -> Mesh:
    r = rectangle(n, 1, 1.0, 1.0, "Q9")
    a, q = -2 * np.pi * r.points[:, 0], R + t * (r.points[:, 1] - 0.5)
    P = np.column_stack([q * np.cos(a), q * np.sin(a)])
    _, first, back = np.unique(np.round(P, 9), axis=0, return_index=True, return_inverse=True)
    return Mesh(P[first], np.asarray(back).reshape(-1)[r.cells], "Q9")


def test_ro9_waves_on_a_ring() -> None:
    """A thin ring that turns in its plane: the two waves with n periods around are split by 4nΩ/(n² + 1) (Bryan), as the drum of a
    vibrating gyroscope; curved elements on a general mesh."""
    R, t = 1.0, 0.02
    mesh = ring(160, R, t)                                                                                      # 48 elements are 3 % too stiff
    model = MeshModal(MeshElasticity(MeshDomain(mesh), D_plane_stress(0.3), []), sigma=-1e-3)
    s = RotatingStructure(model, 1.0, 1.0)
    rest = np.sort(s.modes(0.0, 10).lam.imag)
    rest = rest[rest > 1e-6]
    out = []
    for n in (2, 3, 4):
        thin = math.sqrt(t * t / 12) * n * (n * n - 1) / math.sqrt(n * n + 1)
        w = float(rest[2 * (n - 2)])
        O = 1e-3 * w
        lam = s.modes(O, 14).lam.imag
        near = np.sort(lam[np.argsort(np.abs(lam - w))[:2]])
        out.append((n, w / thin - 1, float((near[1] - near[0]) / O), 4 * n / (n * n + 1)))
    print("RO9 (waves around, frequency against the thin ring, split over the rate, Bryan)", out)
    assert all(abs(v[1]) <= 5e-3 and abs(v[2] / v[3] - 1) <= 5e-3 for v in out)


def test_ro10_a_finished_design(tmp_path: Any) -> None:
    """The step of a study file: a plate that turns about an edge; frequencies, stress of the spin, growth; units; refusals."""
    from toporlogy.configuration.build import build_setup
    from toporlogy.configuration.registry import ConfigError
    out = {}
    for unit in ("m", "mm"):
        size = 1.0 if unit == "m" else 1000.0
        c: dict[str, Any] = {
            "units": {"length": unit, "force": "N"}, "material": {"catalog": "al_6061_t6"}, "domain": {"type": "box", "shape": [20, 8], "h": "5 mm", "thickness": "3 mm"},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": ["0 N", "-10 N"]}]}],
            "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.6}], "run": {"max_iter": 8},
            "post": [{"type": "campbell", "rates": [0.0, 100.0, 300.0], "point": [-0.05 * size, 0.02 * size], "n_modes": 4, "allowable": "@al_6061_t6.Fty"}]}
        st = build_setup(c)
        res = st.study.run(max_iter=8)
        out[unit] = st.post[0][1](res, st.study, tmp_path)
        with pytest.raises(ConfigError, match="rates"):
            build_setup({**c, "post": [{"type": "campbell", "rates": [3.0, 1.0]}]})
    a, b = out["m"], out["mm"]
    f = np.array(a["frequencies_hz"])
    units = float(np.abs(f / np.array(b["frequencies_hz"]) - 1).max()), a["stress_at_top_rate"] / 1e6 / b["stress_at_top_rate"] - 1
    saved = json.loads((tmp_path / "campbell.json").read_text(encoding="utf-8"))
    rows = np.loadtxt(tmp_path / "campbell.csv", delimiter=",", skiprows=1)
    print("RO10", a["summary"], "frequencies", f[:, 0], "units", units, "rows", rows.shape)
    assert max(map(abs, units)) <= 1e-7 and saved["summary"] == b["summary"] and rows.shape == (12, 5) and a["stable"] and a["margin"] > 0


def test_ro11_a_bearing_does_not_feel_the_turning() -> None:
    """Found by demonstrator D (docs/foundations/prereg/FD_V08_demonstrators.md): in an irregular mesh the plain mean of the nodes of a bearing lies
    beside the axis; it held the turning a little, or its rounding was taken for a support."""
    d = Domain((4, 4, 16), h=1.0)
    m = Modal(d, np.zeros(0, np.int64), nu=0.3, element="H8IM", sigma=-1.0)
    E, rho, c = np.ones(m.n_elements), np.ones(m.n_elements), (2.0, 2.0, 0.0)
    ends = [nodes_of(d, z=z) for z in (0, 16)]
    some = [np.delete(n, [0, 1, 7]) for n in ends]
    out = {}
    for name, nodes in (("all", ends), ("some", some)):
        s = RotatingStructure(m, E, rho, (0, 0, 1), c, [Bearing(n, 50.0) for n in nodes])
        spin = np.zeros(d.ndof)
        X = d.node_coords() - np.array(c)
        spin[0::3], spin[1::3] = -X[:, 1], X[:, 0]
        felt = max(float(np.abs(P @ spin[s.free]).max()) for P in s.feels)
        out[name] = (felt, s._loose.shape[1], float(s.critical_speeds(1)[0][0]))
    beside = float(np.abs((d.node_coords()[some[0]] - np.array(c))[:, :2].mean(axis=0)).max())
    print("RO11", out, "plain mean beside the axis", beside)
    assert beside > 0.1 and all(v[0] < 1e-13 and v[1] == 2 for v in out.values())
    assert out["some"][2] == pytest.approx(out["all"][2], rel=0.02)


def test_ro12_the_place_of_a_bearing_along_the_axis() -> None:
    """Found by demonstrator D6 (docs/foundations/prereg/GP_G17_demonstrators.md): a journal whose mesh has more nodes on one half was held 3 mm
    beside its middle, and the critical speed followed the mesh."""
    d = Domain((4, 4, 16), h=1.0)
    m = Modal(d, np.zeros(0, np.int64), nu=0.3, element="H8IM", sigma=-1.0)
    E, rho, c = np.ones(m.n_elements), np.ones(m.n_elements), (2.0, 2.0, 0.0)
    X = d.node_coords()
    sides = np.isin(X[:, 0], (0.0, 4.0)) | np.isin(X[:, 1], (0.0, 4.0))
    low, high = (np.flatnonzero(sides & np.isin(X[:, 2], z)) for z in ((0.0, 1.0, 2.0, 6.0), (10.0, 14.0, 15.0, 16.0)))
    plain = X[low, 2].mean()

    def structure(a: float | None, b: float | None) -> RotatingStructure:
        return RotatingStructure(m, E, rho, (0, 0, 1), c, [Bearing(low, 50.0, at=a), Bearing(high, 50.0, at=b)])
    out = {}
    for name, (a, b) in {"mean": (None, None), "given": (3.0, 13.0), "where the mean lies": (plain, 16.0 - plain)}.items():
        s = structure(a, b)
        tilt = np.zeros(d.ndof)
        tilt[0::3] = X[:, 2] - (plain if a is None else a)
        out[name] = (float(np.abs(s.feels[0] @ tilt[s.free]).max()), float(s.critical_speeds(1)[0][0]))
    print("RO12", out, "mean at", plain)
    assert abs(plain - 3.0) > 0.5 and all(v[0] < 1e-13 for v in out.values())
    assert out["where the mean lies"][1] == pytest.approx(out["mean"][1], rel=1e-12)
    assert out["given"][1] < 0.97 * out["mean"][1] or out["given"][1] > 1.03 * out["mean"][1]
    with pytest.raises(ValueError, match="cannot have their centre at 3 along the axis"):
        structure(3.0, 13.0) and RotatingStructure(m, E, rho, (0, 0, 1), c, [Bearing(nodes_of(d, z=0), 50.0, at=3.0)])
