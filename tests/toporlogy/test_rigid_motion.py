"""Rotation of rigid bodies (docs/foundations/prereg/DY2_rigid_motion.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from toporlogy.core.mass_properties import point_masses
from toporlogy.core.rigid_motion import (FreeRotation, gravity_gradient_torque, integrate_rotation, libration_eigenvalues,
                                         spin_verdict)
from toporlogy.core.tensor import random_rotations, rotvec_from_rotation

RNG = np.random.default_rng
CASES = {                                                                                  # moments, rates
    "about the largest": ([1.0, 2.0, 2.7], [0.3, 0.2, 1.0]), "about the smallest": ([1.0, 2.0, 2.7], [1.1, 0.4, -0.2]),
    "backwards": ([1.0, 2.0, 2.7], [0.3, -0.5, -1.0]), "close to the separatrix": ([1.0, 2.0, 2.7], [1e-3, 1.0, 1e-3 * 1.0005 / np.sqrt(1.89)]),
    "oblate": ([1.0, 1.0, 1.7], [0.3, -0.2, 1.0]), "prolate": ([1.0, 2.5, 2.5], [1.0, 0.4, 0.3]),
    "almost steady": ([1.0, 2.0, 2.7], [1e-9, 2e-9, 1.0]), "slender": ([1e-3, 1.0, 1.0005], [5.0, 0.4, 0.3])}


def body(name: str, seed: int = 0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Inertia tensor and rates turned into skew axes, and an attitude."""
    J, w = (np.array(v) for v in CASES[name])
    A, R0 = random_rotations(2, RNG(seed))
    return A @ np.diag(J) @ A.T, A @ w, R0


def reference(J: np.ndarray, w0: np.ndarray, R0: np.ndarray, t: np.ndarray, torque: Any = None) -> tuple[np.ndarray, np.ndarray]:
    """Rates and attitudes from SciPy's DOP853 at 1e-13."""
    inv = np.linalg.inv(J)

    def f(s: float, y: np.ndarray) -> np.ndarray:
        R, H = y[:9].reshape(3, 3), y[9:]
        w = inv @ H
        W = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
        load = np.cross(H, w) + (0.0 if torque is None else torque(s, R, w))
        return np.r_[(R @ W).ravel(), load]
    s = solve_ivp(f, (0.0, t[-1]), np.r_[R0.ravel(), J @ w0], "DOP853", t, rtol=1e-13, atol=1e-14)
    return (inv @ s.y[9:]).T, s.y[:9].T.reshape(-1, 3, 3)


@pytest.mark.parametrize("name", CASES)
def test_dr1_free_motion_in_closed_form(name: str) -> None:
    """Euler's equations and Ṙ = R ω̂ by differences, constants of the motion, and DOP853 over ten turns."""
    J, w0, R0 = body(name)
    m = FreeRotation(J, w0, R0)
    t, h = np.linspace(0.0, 60.0, 121), 1e-3
    w, R = m.rates(t), m.attitude(t)
    dw = (m.rates(t - 2 * h) - 8 * m.rates(t - h) + 8 * m.rates(t + h) - m.rates(t + 2 * h)) / (12 * h)
    dR = (m.attitude(t - 2 * h) - 8 * m.attitude(t - h) + 8 * m.attitude(t + h) - m.attitude(t + 2 * h)) / (12 * h)
    H = w @ J
    size = np.linalg.norm(w0)
    W = np.zeros((t.size, 3, 3))
    W[:, 2, 1], W[:, 0, 2], W[:, 1, 0] = w.T
    W -= np.swapaxes(W, 1, 2)
    rw, rR = reference(J, w0, R0, t)
    err = {"start": max(np.abs(w[0] - w0).max(), np.abs(R[0] - R0).max()), "Euler": np.abs(dw @ J - np.cross(H, w)).max() / size ** 2,
           "attitude": np.abs(dR - R @ W).max() / size, "H in space": np.abs(np.einsum("tij,tj->ti", R, H) - R0 @ J @ w0).max() / m.momentum,
           "energy": np.abs(0.5 * np.einsum("ti,ti->t", H, w) / m.energy - 1).max(), "DOP853": max(np.abs(rw - w).max() / size, np.abs(rR - R).max())}
    print("DR1", name, "1 - m", None if m.steady else m.m1, {k: float(f"{v:.1e}") for k, v in err.items()})
    assert err["start"] <= 1e-13 and err["H in space"] <= 1e-12 and err["energy"] <= 1e-12
    limit = 1e-9
    if err["DOP853"] > limit:                              # how far the reference itself moves with the last digit of its start
        for sign in ([1, 1, -1], [1, -1, 1], [-1, 1, 1]):
            aw, aR = reference(J, w0 * (1 + 2.2e-16 * np.array(sign)), R0, t)
            limit = max(limit, 5 * np.abs(aw - rw).max() / size, 5 * np.abs(aR - rR).max())
        print("DR1", name, "limit from the scatter of the reference", limit)
    assert err["Euler"] <= 1e-8 and err["attitude"] <= 1e-8 and err["DOP853"] <= limit <= 1e-7


def test_dr2_steady_spins_and_period() -> None:
    for J, w in (([1, 2, 3.0], [0, 0, 2.0]), ([1, 2, 3.0], [0, 1.5, 0]), ([2, 2, 2.0], [0.3, 0.2, 0.7]), ([1, 2, 2.0], [0, 0.6, 0.8])):
        m = FreeRotation(np.diag(J), w)
        assert m.steady and m.period == 0.0 and np.abs(m.rates([5.0])[0] - w).max() == 0.0
        assert np.abs(rotvec_from_rotation(m.attitude([1.0])[0]) - w).max() <= 1e-14
    for name in ("about the largest", "about the smallest", "slender"):
        J, w0, R0 = body(name)
        m = FreeRotation(J, w0, R0)
        assert np.abs(m.rates([m.period, 3 * m.period]) - w0).max() <= 1e-12 * np.linalg.norm(w0)
        half = m.rates([0.5 * m.period])[0]
        assert np.abs(half - w0).max() >= 0.05 * np.linalg.norm(w0)
    s = FreeRotation(np.diag([1.0, 2.0, 2.25]), [0.75, 1.0, 1.0])                               # J₃(J₃−J₂)ω₃² = J₁(J₂−J₁)ω₁², exact in binary
    print("DR2 separatrix 1 - m", s.m1, "far away", s.rates([200.0])[0])
    assert s.period == np.inf and np.abs(np.abs(s.rates([200.0])[0]) - [0, s.momentum / 2, 0]).max() <= 1e-12


@pytest.mark.parametrize("name", ["about the largest", "about the smallest", "backwards"])
def test_dr3_montgomery_angle(name: str) -> None:
    """Turn about the angular momentum in one period: twice the energy times the period over H less the solid angle that H
    encloses in the body [montgomery_1991]; control: without the solid angle."""
    J, w0, R0 = body(name, 3)
    m = FreeRotation(J, w0, R0)
    T = m.period
    turned = m.attitude([T])[0] @ R0.T
    axis = R0 @ J @ w0 / m.momentum
    v = rotvec_from_rotation(turned)
    t = np.arange(400) * T / 400
    w = m.rates(t)
    h = w @ J / m.momentum
    d = np.cross(h, w)
    a, b, c = (np.linalg.eigh(J)[1][:, i] for i in ((0, 1, 2) if name != "about the smallest" else (2, 1, 0)))
    c = c * np.sign(np.mean(h @ c))
    b = b * np.sign(np.dot(np.cross(a, b), c))
    x, y, z = h @ a, h @ b, h @ c
    solid = np.mean((1 - z) * (x * (d @ b) - y * (d @ a)) / (x * x + y * y)) * T
    angle = 2 * m.energy * T / m.momentum - solid
    off = (float(v @ axis) - angle + np.pi) % (2 * np.pi) - np.pi
    control = (float(v @ axis) - 2 * m.energy * T / m.momentum + np.pi) % (2 * np.pi) - np.pi
    print("DR3", name, "angle", angle, "solid angle", solid, "difference", off, "without it", control)
    assert np.linalg.norm(np.cross(v, axis)) <= 1e-11 and abs(off) <= 1e-10 and abs(control) >= 0.05


def test_dr4_integrators_order_and_constants() -> None:
    J, w0, R0 = body("about the largest", 1)
    exact = FreeRotation(J, w0, R0)
    orders: dict[str, Any] = {}
    for order, n in ((2, (200, 400, 800)), (4, (100, 200, 400)), (6, (60, 120, 240))):
        e = []
        for k in n:
            r = integrate_rotation(J, w0, 20.0 / k, k, R0, order=order, keep=k)
            e.append(np.abs(r.R[-1] - exact.attitude([20.0])[0]).max())
        orders[f"splitting {order}"] = (np.log2(np.array(e[:-1]) / e[1:]), e[-1])
    e = []
    for k in (200, 400, 800):
        r = integrate_rotation(J, w0, 20.0 / k, k, R0, method="rkmk", keep=k)
        e.append(np.abs(r.R[-1] - exact.attitude([20.0])[0]).max())
    orders["rkmk"] = (np.log2(np.array(e[:-1]) / e[1:]), e[-1])
    print("DR4", orders)
    for k, p in (("splitting 2", 2), ("splitting 4", 4), ("splitting 6", 6), ("rkmk", 4)):
        assert np.abs(orders[k][0] - p).max() <= (0.1 if p == 2 else 0.35)
    long, drift = {}, {}
    for how, kw in (("splitting", {"order": 4}), ("rkmk", {"method": "rkmk"})):
        r = integrate_rotation(J, w0, 0.2, 20000, R0, keep=10, **kw)                                         # type: ignore[arg-type]
        dE = np.abs(r.energy / exact.energy - 1)
        long[how] = (dE[1:201].max(), dE[-200:].max())
        drift[how] = float(np.abs(r.momentum_in_space / exact.momentum - R0 @ J @ w0 / exact.momentum).max())
    orth = float(np.abs(np.swapaxes(r.R[-1:], 1, 2) @ r.R[-1:] - np.eye(3)).max())
    print("DR4 energy error early and late", long, "momentum in space", drift, "orthogonality of rkmk", orth)
    assert long["splitting"][1] <= 1.5 * long["splitting"][0] and drift["splitting"] <= 1e-11 and orth <= 1e-11
    assert long["rkmk"][1] >= 5 * long["rkmk"][0]                                    # control: a method that drifts (ten times the time)


def test_dr5_torques_against_dop853() -> None:
    """A torque in time and attitude for the splitting, one with ω for the other method."""
    J, w0, R0 = body("about the smallest", 2)
    t = np.array([0.0, 4.0, 8.0])
    pull = lambda s, R: 0.2 * np.sin(1.3 * s) * R[2] + np.cross([0.1, 0.3, 0.0], R.T @ [0.0, 0.0, -1.0])     # noqa: E731
    want = reference(J, w0, R0, t, lambda s, R, w: pull(s, R))
    e = []
    for n in (400, 800, 1600):
        r = integrate_rotation(J, w0, 8.0 / n, n, R0, torque=pull, order=4, keep=n // 2)
        e.append(max(np.abs(r.R - want[1]).max(), np.abs(r.rates - want[0]).max()))
    drag = lambda s, R, w: -0.05 * w * np.linalg.norm(w) + 0.1 * R[0]                                        # noqa: E731
    want = reference(J, w0, R0, t, drag)
    f = []
    for n in (400, 800, 1600):
        r = integrate_rotation(J, w0, 8.0 / n, n, R0, torque=drag, method="rkmk", keep=n // 2)
        f.append(max(np.abs(r.R - want[1]).max(), np.abs(r.rates - want[0]).max()))
    o1, o2 = (np.log2(np.array(v[:-1]) / v[1:]) for v in (e, f))
    print("DR5 splitting", e, o1, "rkmk", f, o2)
    assert np.abs(o1 - 4).max() <= 0.35 and np.abs(o2 - 4).max() <= 0.35 and e[-1] <= 1e-8 and f[-1] <= 1e-8


def test_dr6_stability_of_the_three_axes() -> None:
    """Growth and nutation from the exact motion next to each axis; with internal losses only the largest moment is left."""
    J, spin, out = np.diag([1.0, 2.0, 2.7]), 1.7, {}
    mid = FreeRotation(J, [1e-9, spin, 1e-9])
    a = np.linalg.norm(mid.rates([12.0, 13.0])[:, [0, 2]], axis=1)                              # the decaying solution is gone, e^{−21}
    out["growth"] = float(np.log(a[1] / a[0]) / (spin_verdict(J, 1).growth * spin) - 1)
    for i in (0, 2):
        w = np.full(3, 1e-5)
        w[i] = spin
        out[f"nutation {i}"] = float(2 * np.pi / FreeRotation(J, w).period / (spin_verdict(J, i).nutation * spin) - 1)
    print("DR6", out, [spin_verdict(J, i) for i in range(3)])
    assert abs(out["growth"]) <= 1e-4 and max(abs(out["nutation 0"]), abs(out["nutation 2"])) <= 1e-8
    assert [spin_verdict(J, i).stable for i in range(3)] == [True, False, True]
    assert [spin_verdict(J, i).survives_losses for i in range(3)] == [False, False, True]
    neutral = spin_verdict(np.diag([1.0, 2.0, 2.0]), 1)
    assert neutral.stable and neutral.nutation == 0.0 and not neutral.survives_losses
    H0 = float(np.linalg.norm(J @ [spin, 0.02, 0.03]))
    loss = lambda s, R, w: 0.1 * np.cross(J @ w, np.cross(J @ w, w)) / H0                                    # noqa: E731
    r = integrate_rotation(J, [spin, 0.02, 0.03], 0.02, 10000, torque=loss, method="rkmk", keep=50)
    H = np.linalg.norm(r.momentum, axis=1)
    end = r.momentum[-1] / H[-1]
    print("DR6 with losses: final direction", end, "H", np.abs(H / H0 - 1).max(), "energy", r.energy[0], r.energy[-1], H0 ** 2 / 5.4)
    assert abs(end[2]) >= 1 - 1e-6 and np.abs(H / H0 - 1).max() <= 1e-6 and (np.diff(r.energy) <= 1e-12).all()
    assert r.energy[-1] == pytest.approx(H0 ** 2 / 5.4, rel=1e-6)


def test_dr7_gravity_gradient() -> None:
    """Torque on a cloud of masses, small rotations on an orbit against the full motion, and the known stability bounds."""
    rng = RNG(7)
    m, x = rng.uniform(0.5, 1.0, 60), rng.normal(size=(60, 3)) * [1.0, 0.6, 0.3]
    b = point_masses(m, x)
    y = x - b.centre
    e = []
    for far in (1e3, 1e4):
        r = far * np.array([0.6, -0.48, 0.64])
        p = r + y
        exact = (m[:, None] * np.cross(y, -p / np.linalg.norm(p, axis=1)[:, None] ** 3)).sum(0)
        e.append(np.abs(gravity_gradient_torque(b.inertia, r, 1.0) / exact - 1).max())
    J1, J2, J3 = 2.0, 2.4, 1.1                                                                               # roll, pitch, yaw: stable
    J = np.diag([J1, J2, J3])

    def frame(s: float) -> np.ndarray:                                                                       # columns: flight, −normal, down
        return np.array([[-np.sin(s), 0, -np.cos(s)], [np.cos(s), 0, -np.sin(s)], [0, -1.0, 0]])
    a0, v0 = 1e-5 * np.array([1.0, -0.7, 0.5]), 1e-5 * np.array([0.3, 0.8, -0.6])
    small = lambda v: np.eye(3) + np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])            # noqa: E731
    Q, _ = np.linalg.qr(frame(0.0) @ small(a0))
    R0 = Q * np.sign(np.einsum("ij,ij->j", Q, frame(0.0) @ small(a0)))
    w0 = v0 + R0.T @ np.array([0.0, 0.0, 1.0])
    torque = lambda s, R: gravity_gradient_torque(J, R.T @ [np.cos(s), np.sin(s), 0.0], 1.0)                 # noqa: E731
    h = integrate_rotation(J, w0, 0.01, 1900, R0, torque=torque, keep=100)
    got = np.array([rotvec_from_rotation(frame(s).T @ R) for s, R in zip(h.t, h.R, strict=True)])
    g = J1 - J2 + J3
    A = np.zeros((6, 6))
    A[:3, 3:] = np.eye(3)
    A[3, 0], A[3, 5], A[4, 1], A[5, 2], A[5, 3] = -4 * (J2 - J3) / J1, g / J1, -3 * (J1 - J3) / J2, -(J2 - J1) / J3, -g / J3
    want = np.array([(expm(A * s) @ np.r_[a0, v0])[:3] for s in h.t])
    lib = float(np.abs(got - want).max() / np.abs(want).max())
    s = libration_eigenvalues(J1, J2, J3)
    same = float(np.abs(np.sort_complex(np.round(s, 12)) - np.sort_complex(np.round(np.linalg.eigvals(A), 12))).max())
    agree, stable = 0, 0
    for _ in range(3000):
        q = rng.uniform(0.05, 1.0, 3)                                                                       # second moments: a body that exists
        r_, p_, y_ = q[1] + q[2], q[0] + q[2], q[0] + q[1]
        kr, ky = (p_ - y_) / r_, (p_ - r_) / y_
        known = r_ > y_ and kr * ky > 0 and 1 + 3 * kr + kr * ky > 4 * np.sqrt(kr * ky)
        verdict = bool(np.abs(libration_eigenvalues(r_, p_, y_).real).max() <= 1e-7)
        agree += known == verdict
        stable += known
    print("DR7 torque", e, "small rotations", lib, "eigenvalues", same, "agree", agree, "stable", stable)
    assert e[1] <= 1e-3 and 8 <= e[0] / e[1] <= 12 and lib <= 1e-3 and same <= 1e-10 and agree >= 2997 and 300 <= stable <= 2700


def test_dr8_refusals() -> None:
    with pytest.raises(ValueError, match="positive definite"):
        FreeRotation(np.diag([0.0, 1.0, 1.0]), [1, 0, 0])
    with pytest.raises(ValueError, match="splitting | rkmk"):
        integrate_rotation(np.eye(3), [1, 0, 0], 0.1, 10, method="euler")
    with pytest.raises(ValueError, match="order: one of"):
        integrate_rotation(np.eye(3), [1, 0, 0], 0.1, 10, order=3)
    with pytest.raises(ValueError, match="axis 0, 1 or 2"):
        spin_verdict(np.eye(3), 3)
    with pytest.raises(ValueError, match="must not be zero"):
        gravity_gradient_torque(np.eye(3), [0, 0, 0], 1.0)
    with pytest.raises(ValueError, match="positive moments"):
        libration_eigenvalues(1.0, 0.0, 1.0)
