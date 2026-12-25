"""Identity of modes: comparisons, crossing and veering, following, a frequency that belongs to a motion
(docs/foundations/prereg/DY9_mode_identity.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.core.domain import Domain
from toporlogy.fem.modal import Modal
from toporlogy.optimization.benchmark import binarize
from toporlogy.optimization.dynamics import Frequency, TrackedFrequency
from toporlogy.optimization.mode_tracking import subspace_angle
from toporlogy.optimization.responses import EvalContext
from toporlogy.solvers.eigen import mac
from toporlogy.solvers.mode_identity import coordinate_mac, follow_modes, interaction, subspace_mac
from toporlogy.solvers.polynomial_eigen import quadratic_modes

RNG = np.random.default_rng


def test_di1_comparisons() -> None:
    """Invariance to scale, sign and phase, to a turn inside a span; a local change found by its coordinates; finding F2: an
    angle of 1e-12 is resolved."""
    rng = RNG(1)
    n = 30
    B = rng.normal(size=(n, n))
    M = B @ B.T + n * np.eye(n)
    A = rng.normal(size=(n, 3)) + 1j * rng.normal(size=(n, 3))
    phase = np.exp(1j * rng.uniform(0, 6, 3)) * rng.uniform(0.1, 9, 3)
    e1 = np.abs(np.diag(mac(A, A * phase, M)) - 1).max() + np.abs(mac(A, A * phase, M) - mac(A, A, M)).max()
    R = A.real
    T = rng.normal(size=(3, 3))
    e2 = abs(subspace_mac(R, R @ T, M) - 1)
    single = np.diag(mac(R, R @ np.linalg.qr(T)[0], M)).min()
    nested = subspace_mac(R[:, :1], R, M), subspace_mac(R, R[:, :1], M)
    Q = np.linalg.qr(rng.normal(size=(n, 4)))[0]
    t = 1e-12
    tilted = np.column_stack([np.cos(t) * Q[:, 0] + np.sin(t) * Q[:, 2], Q[:, 1]])
    angle = subspace_angle(Q[:, :2], tilted)
    d = Domain((20, 2), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)))
    E = np.ones(d.ne)
    E2 = E.copy()
    x = d.element_centers()[:, 0]
    E2[(x > 12) & (x < 14)] = 0.1                                                                # a soft spot
    P, S = (m.modes_numpy(e, E, 4)[1] for e in (E, E2))
    S = S * np.sign(np.einsum("ij,ij->j", P, S))
    X = np.asarray(d.node_coords())
    low = np.flatnonzero(X[:, 1] == 0)[np.argsort(X[X[:, 1] == 0, 0])]
    bend = [np.diff(V[2 * low + 1], 2, axis=0) for V in (P, S)]                                   # curvature along the lower side
    c = coordinate_mac(*bend)
    where = X[low[1:-1], 0][np.argsort(c)[:3]]
    Z = R.copy()
    Z[7] = Z[7, ::-1] * [1, -1, 1]                                                               # one coordinate disagrees
    one = coordinate_mac(R, Z)
    print("DI1 phase", e1, "turned span", e2, "worst single MAC", single, "nested", nested, "angle", angle, "lowest coordinate MAC at", np.sort(where), c.min(),
          "median", np.median(c))
    assert e1 <= 1e-12 and e2 <= 1e-12 and single <= 0.9 and abs(nested[0] - 1) <= 1e-12 and abs(nested[1] - 1 / 3) <= 1e-12
    assert abs(angle / t - 1) <= 1e-3 and c.min() <= 0.9 and (np.abs(where - 13) <= 3).all()
    assert one[7] <= 0.9 and np.abs(np.delete(one, 7) - 1).max() <= 1e-12


def masses(m2: float, s: float) -> tuple[np.ndarray, np.ndarray]:
    return np.array([[3.0 + s, -s], [-s, 3.0 + s]]), np.diag([2.0, m2])


def test_di2_crossing_and_veering() -> None:
    """Two masses on springs of 3, coupled by s = 0.0625, m₁ = 2 (du Bois et al.): the index is 1 where the masses are equal,
    falls on both sides, and is zero without the coupling. Closed form at m₂ = m₁: κ₁₂² = λ₁λ₂... of the pencil."""
    dK, dM = np.zeros((2, 2)), np.diag([0.0, 1.0])
    vi, gap = [], []
    grid = np.linspace(1.0, 3.0, 201)
    for m2 in grid:
        lam, V = sla.eigh(*masses(float(m2), 0.0625))
        vi.append(interaction(lam, V, dK, dM).veering[0, 1])
        gap.append(lam[1] - lam[0])
    at = float(grid[int(np.argmax(vi))])
    lam, V = sla.eigh(*masses(2.0, 0.0625))
    x = interaction(lam, V, dK, dM)
    kappa = -lam * np.array([0.25, 0.25])                                                 # φ = [1, ±1]/2: φ₁₂φ₂₂ = ∓1/4
    crossed = [float(interaction(*sla.eigh(*masses(m2, 0.0)), dK, dM).veering.max()) for m2 in (1.5, 1.999, 2.5)]
    free = sla.eigh(*masses(1.999, 0.0))[0], sla.eigh(*masses(2.001, 0.0))[0]
    print("DI2 largest index", max(vi), "at m₂ =", at, "smallest gap at", grid[int(np.argmin(gap))], "ends", vi[0], vi[-1], "κ", x.kappa, kappa, "without coupling", crossed)
    assert max(vi) >= 0.99 and abs(at - 2.0) <= 0.03 and vi[0] <= 0.05 and vi[-1] <= 0.05 and max(crossed) == 0.0
    assert np.abs(np.abs(np.array([x.kappa[0, 1], x.kappa[1, 0]])) - np.abs(kappa)).max() <= 1e-12 and free[0][0] < 1.501 < free[1][1] + 1


def test_di3_following() -> None:
    """Six modes whose curves cross many times, hidden by a rotation: every curve is found, with every crossing; two that
    veer keep their places; an exchange within less than the smallest step is reported."""
    rng = RNG(3)
    n = 9
    Q = np.linalg.qr(rng.normal(size=(n, n)))[0]
    a, b = rng.uniform(1, 5, n), rng.uniform(-3, 3, n)
    a[6:] += 40.0
    true = lambda p: a + b * p + np.sin(3 * p + np.arange(n))                                               # noqa: E731
    calls = [0]

    def modes(p: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        calls[0] += 1
        lam, V = sla.eigh((Q * true(p)) @ Q.T)
        return lam, V, np.eye(n)
    grid = np.linspace(0, 2, 9)
    f = follow_modes(modes, grid, 6)
    first = np.argsort(true(0.0))[:6]
    err = max(float(np.abs(f.lam[s] - true(float(p))[first]).max()) for s, p in enumerate(f.p))
    fine = np.linspace(0, 2, 20001)
    curves = np.array([true(float(p))[first] for p in fine])
    want = sum(int((np.diff(np.sign(curves[:, i] - curves[:, j])) != 0).sum()) for i in range(6) for j in range(i))
    close = follow_modes(modes, np.linspace(0, 2, 101), 6)
    naive = np.abs(np.array([np.sort(true(float(p)))[:6] for p in grid]) - np.array([true(float(p))[first] for p in grid])).max()

    def pair(s: float) -> Any:
        def at(p: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            K = np.array([[1 + p, s, 0], [s, 2 - p, 0], [0, 0, 9.0]])
            lam, V = np.linalg.eigh(K)
            return lam, V, np.eye(3)
        return at
    veer = follow_modes(pair(0.05), [0.0, 0.25, 0.5, 0.75, 1.0], 2)
    sharp = follow_modes(pair(1e-7), [0.0, 0.3, 0.7, 1.0], 2)
    print("DI3 error", err, "crossings", len(close.crossings), "of", want, "with nine values", len(f.crossings), "calls", calls[0], "by number", naive, "veering: order", veer.order[-1],
          "values", len(veer.p), "sharp", sharp.order[-1], len(sharp.p), sharp.unclear)
    assert err <= 1e-9 and len(close.crossings) == want >= 5 and naive >= 0.5
    assert veer.order[-1].tolist() == [0, 1] and not veer.unclear and len(veer.p) > 5
    assert sharp.order[-1].tolist() == [1, 0]                                      # 1e-7: a crossing for every practical purpose


def test_di4_a_frequency_through_a_crossing() -> None:
    """A bar with two equal bending frequencies, whose stiffness changes so that they part: the response follows one motion
    through the crossing, its derivative agrees with differences on both sides and at the point itself; the frequency by its
    number has a kink there. Then a general direction, where the two modes veer, in all densities and moduli."""
    d = Domain((10, 2, 3), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), n_modes=6)
    c = d.element_centers()
    out = np.abs(c[:, 2] - 1.5) > 0.6                                                        # outer layers in z
    one = np.ones(d.ne)

    def lam(q: float, k: int = 4) -> np.ndarray:
        return np.asarray(m.solve_numpy(one - q * out, one, k)[0])
    lo, hi = 0.0, 0.95
    P0 = m.solve_numpy(one, one, 2)[1]
    M = m.mass_matrix(one)
    same = lambda q: abs(float(P0[:, 0] @ (M @ m.solve_numpy(one - q * out, one, 2)[1][:, 0]))) > 0.5       # noqa: E731
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if same(mid) else (lo, mid)
    q0 = 0.5 * (lo + hi)
    r = TrackedFrequency(1)

    def value(E: np.ndarray, rho: np.ndarray, resp: Any, grad: bool = False) -> Any:
        Et, x = torch.tensor(E, requires_grad=grad), torch.tensor(rho, requires_grad=grad)
        ctx = EvalContext(d, x.reshape(d.shape), Et.reshape(d.shape), physics=m)
        f = resp(ctx)
        if not grad:
            return float(f)
        f.backward()
        return Et.grad.numpy(), x.grad.numpy()                                                             # type: ignore[union-attr]
    value(one, one, r)
    rows = []
    for q in (0.3 * q0, q0 - 1e-3, q0, q0 + 1e-3, min(0.95, 1.3 * q0)):
        gE, _ = value(one - q * out, one, r, True)
        h = 1e-4
        fd = (value(one - (q - 2 * h) * out, one, r) - 8 * value(one - (q - h) * out, one, r) + 8 * value(one - (q + h) * out, one, r)
              - value(one - (q + 2 * h) * out, one, r)) / (12 * h)
        l_, m_ = r.shares(m, one - q * out, one, 3)
        rows.append((float(-gE @ out) / fd - 1, int(np.argmax(m_)) + 1, round(float(m_.max()), 4),
                     round(value(one - q * out, one, r) * 2 * np.pi / np.sqrt(l_[np.argmax(m_)]) - 1, 5)))
    f1 = Frequency(1)
    h = 1e-5
    left, right = ((value(one - (q0 + s * h) * out, one, f1) - value(one - (q0 + 2 * s * h) * out, one, f1)) / (-s * h) for s in (-1.0, 1.0))
    rng = RNG(4)
    E, rho, v, w = one - q0 * out + 0.05 * rng.uniform(size=d.ne), rng.uniform(0.9, 1, d.ne), rng.normal(size=d.ne), rng.normal(size=d.ne)
    gE, gr = value(E, rho, r, True)
    h = 2e-4
    g = lambda t: value(E + t * v, rho + t * w, r)                                                          # noqa: E731
    fd = (g(-2 * h) - 8 * g(-h) + 8 * g(h) - g(2 * h)) / (12 * h)
    mixed = float(gE @ v + gr @ w) / fd - 1
    print("DI4 crossing at", q0, "eigenvalues", lam(q0, 3), "(error, place, MAC, over its mode)", rows, "slopes by number", left, right,
          "general direction", mixed)
    assert max(abs(x[0]) for x in rows) <= 1e-6 and rows[0][1] == 1 and rows[-1][1] == 2 and abs(right / left - 1) >= 0.3 and abs(mixed) <= 1e-6
    assert min(rows[i][2] for i in (0, 1, 3, 4)) >= 0.95 and max(abs(x[3]) for x in rows) <= 0.02
    lam_, mac_ = r.shares(m, E, rho, m.n_free - 1)                                                          # the harmonic mean over all modes
    assert abs(mac_.sum() - 1) <= 1e-3 and abs(1 / (mac_ / lam_).sum() / (2 * np.pi * value(E, rho, r)) ** 2 - 1) <= 1e-3


def test_di5_in_a_study() -> None:
    """Measurement for finding F6: a bar in space is optimised for the lowest frequency, by number, with an aggregate of
    four, and for its first bending motion; the designs are compared as they are and as 0/1 designs of the same volume."""
    base: dict[str, Any] = {
        "domain": {"type": "box", "shape": [12, 3, 4]}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0}, "physics": {"type": "modal", "n_modes": 6},
        "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
        "chain": [{"type": "density_filter", "rmin": 1.5}], "interpolation": {"type": "two_range_simp"},
        "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 60}}
    out = {}
    for name, spec in (("by number", {"type": "frequency", "k": 1}), ("aggregate", {"type": "min_eigenvalue_ks", "n_modes": 4}),
                       ("motion", {"type": "tracked_frequency", "mode": 1})):
        s = build_setup({**base, "objective": {"type": "maximize", "response": spec}}).study
        res = s.run(max_iter=60)
        h, m, first = -np.array(res.history["f0"]), s.physics, []
        for x in (res.xphys, np.asarray(binarize(res.xphys, s.domain, 0.5), float)):
            t = torch.tensor(x)
            E, rho = (f(t).numpy().ravel()[m.elements] for f in (s.interp, m.density))
            first.append(float(np.sqrt(m.solve_numpy(E, rho, 2)[0][0]) / 2 / np.pi))
        late = h[len(h) // 2:]
        out[name] = {"iterations": len(h), "f1": round(first[0], 5), "f1 as 0/1": round(first[1], 5), "swing of the second half": round(float(np.ptp(late) / late.max()), 3)}
    print("DI5", out)
    assert out["motion"]["f1 as 0/1"] >= 0.98 * max(v["f1 as 0/1"] for v in out.values()) and \
        out["motion"]["swing of the second half"] <= 0.5 * out["by number"]["swing of the second half"]


def test_di6_complex_modes_and_refusals() -> None:
    """Complex modes of a damped system are followed through a change of the damper; refusals."""
    n = 6
    K = np.diag(np.arange(1.0, n + 1)) + 0.1 * np.ones((n, n))
    D = np.zeros((n, n))
    D[0, 0] = 1.0

    def modes(c: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        m = quadratic_modes(np.eye(n), c * D, K, left=False)
        up = m.lam.imag > 0
        return m.lam.imag[up], m.X[:, up], np.eye(n)
    f = follow_modes(modes, [0.0, 0.1, 0.2, 0.3], 4)
    print("DI6 complex", f.lam[-1], f.mac.min())
    assert f.mac.min() >= 0.9 and not f.unclear
    with pytest.raises(ValueError, match="more modes than are followed"):
        follow_modes(modes, [0.0, 0.1], 6)
    with pytest.raises(ValueError, match="ascending"):
        follow_modes(modes, [0.1, 0.0], 2)
    with pytest.raises(ValueError, match="dependent"):
        subspace_mac(np.ones((4, 2)), np.eye(4)[:, :2])
    with pytest.raises(ValueError, match="paired modes"):
        coordinate_mac(np.ones((4, 2)), np.ones((4, 1)))
    with pytest.raises(ValueError, match="mode >= 1"):
        TrackedFrequency(0)
    d = Domain((3, 2), h=1.0)
    one = torch.ones(d.shape, dtype=torch.float64)
    with pytest.raises(ValueError, match="must be held"):
        TrackedFrequency(1)(EvalContext(d, one, one, physics=Modal(d, [], sigma=-1.0)))
