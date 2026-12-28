"""Quadratic eigenproblems (docs/foundations/prereg/DY5_quadratic_eigen.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.domain import Domain
from toporlogy.fem.modal import Modal
from toporlogy.solvers.eigen import ShiftError
from toporlogy.solvers.polynomial_eigen import QuadraticModes, polynomial_residual, quadratic_modes, quadratic_modes_near

RNG = np.random.default_rng
EPS = float(np.finfo(float).eps)

# --- the bicycle of Meijaard, Papadopoulos, Ruina & Schwab [meijaard_2007], read in the paper: matrices and table 2 -------------------
BIKE_M = np.array([[80.81722, 2.31941332208709], [2.31941332208709, 0.29784188199686]])
BIKE_K0 = np.array([[-80.95, -2.59951685249872], [-2.59951685249872, -0.80329488458618]])
BIKE_K2 = np.array([[0.0, 76.59734589573222], [0.0, 2.65431523794604]])
BIKE_C1 = np.array([[0.0, 33.86641391492494], [-0.85035641456978, 1.68540397397560]])
WEAVE = {1: (3.52696170990070, 0.80774027519930), 2: (2.68234517512745, 1.68066296590675), 3: (1.70675605663975, 2.31582447384325),
         4: (0.41325331521125, 3.07910818603206), 5: (-0.77534188219585, 4.46486771378823), 6: (-1.52644486584142, 5.87673060598709),
         7: (-2.13875644258362, 7.19525913329805), 8: (-2.69348683581097, 8.46037971396931), 9: (-3.21675402252485, 9.69377351531791),
         10: (-3.72016840437287, 10.90681139476287)}
REAL = {1: (-3.13423125066578, -7.11008014637442), 2: (-3.07158645641514, -8.67387984831735), 3: (-2.63366137253667, -10.35101467245920),
        4: (-1.42944427361326, -12.15861426576447), 5: (-0.32286642900409, -14.07838969279822), 6: (-0.00406690076970, -16.08537123098026),
        7: (0.10268170574766, -18.15788466125262), 8: (0.14327879765713, -20.27940894394569), 9: (0.15790184030917, -22.43788559040858),
        10: (0.16105338653172, -24.62459635017404)}


def bicycle(v: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return BIKE_M, v * BIKE_C1, 9.81 * BIKE_K0 + v * v * BIKE_K2


def matched(got: np.ndarray, want: np.ndarray) -> np.ndarray:
    """|got − want| after the best pairing."""
    from scipy.optimize import linear_sum_assignment
    d = np.abs(np.asarray(got)[:, None] - np.asarray(want)[None, :])
    i, j = linear_sum_assignment(d)
    return np.asarray(d[i, j][np.argsort(i)])


def test_dq1_the_bicycle_benchmark() -> None:
    worst = 0.0
    for v in range(1, 11):
        re, im = WEAVE[v]
        m = quadratic_modes(*bicycle(float(v)))
        worst = max(worst, float(matched(m.lam, np.array([re + 1j * im, re - 1j * im, *REAL[v]])).max()))
    still = quadratic_modes(*bicycle(0.0))
    worst = max(worst, float(matched(still.lam, np.array([3.13164324790656, 5.53094371765393, -3.13164324790656, -5.53094371765393])).max()))
    weave = quadratic_modes(*bicycle(4.29238253634111))
    capsize = quadratic_modes(*bicycle(6.02426201538837))
    double = quadratic_modes(*bicycle(0.68428307889246))
    at = np.argsort(np.abs(double.lam - 3.78290405129320))[:2]
    far = quadratic_modes(*bicycle(5.0))
    print("DQ1", worst, "weave", np.abs(weave.lam.real).min(), "capsize", np.abs(capsize.lam.real).min(), "double root", double.lam[at],
          "condition there", double.condition[at], "at 5 m/s", far.condition.max(), "stable at 5", far.stable, "at 3", quadratic_modes(*bicycle(3.0)).stable)
    assert worst <= 2e-12 and np.abs(weave.lam.real).min() <= 1e-12 and np.abs(capsize.lam.real).min() <= 1e-12
    assert np.abs(double.lam[at] - 3.78290405129320).max() <= 1e-5 and double.condition[at].min() >= 1e5 and \
        far.condition.max() <= 1e4
    assert far.stable and not quadratic_modes(*bicycle(3.0)).stable and not quadratic_modes(*bicycle(8.0)).stable


def test_dq2_singular_leading_matrix() -> None:
    """The example of Tisseur & Meerbergen with one infinite eigenvalue; a free body: six zeros and their partners."""
    M = np.array([[0.0, 6, 0], [0, 6, 0], [0, 0, 1]])
    C = np.array([[1.0, -6, 0], [2, -7, 0], [0, 0, 0]])
    m = quadratic_modes(M, C, np.eye(3))
    err = matched(m.lam[np.isfinite(m.lam)], np.array([1 / 3, 1 / 2, 1.0, 1j, -1j])).max()
    d = Domain((2, 2, 2), h=1.0)
    f = Modal(d, [], sigma=-1.0)
    one = np.ones(d.ne)
    K, Mf = f.stiffness(one).toarray(), f.mass_matrix(one).toarray()
    free = quadratic_modes(Mf, 0.02 * K, K)
    w2 = sla.eigh(K, Mf, eigvals_only=True)[6:]
    want = np.concatenate([-0.01 * w2 + 1j * np.sqrt(w2 - 1e-4 * w2 ** 2 + 0j), -0.01 * w2 - 1j * np.sqrt(w2 - 1e-4 * w2 ** 2 + 0j)])
    small = np.abs(free.lam) < 1e-3
    print("DQ2", err, "infinite", m.infinite, "free body: split off", free.zero, "zeros", small.sum(), np.abs(free.lam[small]).max(),
          "others", matched(free.lam[~small], want).max(), "backward", free.backward.max())
    assert err <= 1e-13 and m.infinite == 1 and np.isinf(m.lam).sum() == 1 and m.backward.max() <= 1e-14
    assert free.zero == 6 and small.sum() == 12 and np.abs(free.lam[small]).max() <= 1e-10 and matched(free.lam[~small], want).max() <= 1e-10


def constructed(rng: np.random.Generator, n: int) -> tuple[Any, Any, Any, np.ndarray, int, int]:
    """S diag(a λ² + b λ + c) T with known roots, some at zero and at infinity."""
    a, b, c = rng.uniform(0.5, 2, n) * rng.choice([-1, 1], n), rng.normal(size=n), rng.uniform(0.5, 2, n) * rng.choice([-1, 1], n)
    ninf, nzero = int(rng.integers(0, 3)), int(rng.integers(0, 3))
    a[:ninf], c[n - nzero:] = 0.0, 0.0
    b[:ninf], b[n - nzero:] = rng.uniform(0.5, 2, ninf), rng.uniform(0.5, 2, nzero)
    roots = [np.inf] * ninf + [0.0] * nzero
    for i in range(n):
        if i < ninf:
            roots.append(-c[i] / b[i])
        elif i >= n - nzero:
            roots.append(-b[i] / a[i])
        else:
            q = -0.5 * (b[i] + np.copysign(1.0, b[i]) * np.sqrt(b[i] ** 2 - 4 * a[i] * c[i] + 0j))
            roots += [q / a[i], c[i] / q]
    S, T = (np.linalg.qr(rng.normal(size=(n, n)))[0] @ np.diag(rng.uniform(0.5, 2, n)) @ np.linalg.qr(rng.normal(size=(n, n)))[0]
            for _ in range(2))
    return S @ np.diag(a) @ T, S @ np.diag(b) @ T, S @ np.diag(c) @ T, np.array(roots), nzero, ninf


def test_dq3_constructed_problems() -> None:
    """Roots known in closed form: numbers of zero and infinite ones, errors against the condition times the backward error."""
    rng, ratio, eta, counts = RNG(3), [], [], 0
    for _ in range(150):
        n = int(rng.integers(5, 25))
        M, C, K, roots, nz, ni = constructed(rng, n)
        m = quadratic_modes(M, C, K)
        fin = np.isfinite(m.lam) & (m.lam != 0)
        true = roots[np.isfinite(roots) & (roots != 0)]
        counts += m.zero == nz and m.infinite == ni and fin.sum() == len(true)
        e = matched(m.lam[fin], true)
        ratio.append(float((e / (np.abs(m.lam[fin]) * m.condition[fin] * EPS)).max()))
        eta.append(float(m.backward.max()))
        left = polynomial_residual(M, C, K, m.lam, m.Y, left=True).max()                                    # type: ignore[arg-type]
        assert left <= 1e-13
    print("DQ3 numbers right", counts, "of 150; error over κ eps", max(ratio), "backward error", max(eta))
    assert counts == 150 and max(eta) <= 1e-14 and max(ratio) <= 50


def test_dq4_units_and_strong_damping() -> None:
    """Matrices of very different size, weak and strong damping; control: the pencil without scaling."""
    rng, rows, worst, plain = RNG(4), [], 0.0, 0.0
    n = 30
    K0, M0 = (np.diag(rng.uniform(0.1, 10, n)) for _ in range(2))
    L = np.diff(np.eye(n), axis=0)
    K0, M0 = K0 + 5 * L.T @ L, M0
    C0 = np.zeros((n, n))
    C0[4, 4], C0[20, 20] = 1.0, 2.0
    C0 += 0.05 * K0
    for sm, sc, sk in ((1, 1, 1), (1e-3, 1e2, 1e11), (1e6, 1.0, 1e-3), (1.0, 1e5, 1.0), (1e-3, 1e8, 1e9)):
        M, C, K = sm * M0, sc * C0, sk * K0
        m = quadratic_modes(M, C, K)
        N, Z = np.eye(n), np.zeros((n, n))
        lam, V = sla.eig(np.block([[Z, N], [-K, -C]]), np.block([[N, Z], [Z, M]]))
        p = float(np.nanmax(polynomial_residual(M, C, K, lam, V[:n])))
        rows.append((sm, sc, sk, float(m.backward.max()), p))
        worst, plain = max(worst, float(m.backward.max())), max(plain, p)
    print("DQ4 (sizes of M, C, K, backward error, without scaling)", rows)
    assert worst <= 1e-14 and plain >= 1e-10


def cantilever(shape: tuple[int, ...] = (24, 6)) -> tuple[Modal, Any, Any]:
    d = Domain(shape, h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)))
    one = np.ones(d.ne)
    return m, m.stiffness(one), m.mass_matrix(one)


def test_dq5_closed_forms() -> None:
    """Proportional damping: λ = −ζω ± iω√(1 − ζ²), below and above critical damping. A mass on a round shaft, seen from the
    turning frame: ±i(ω ± Ω), unstable above ω with damping in the shaft."""
    _, K, M = cantilever((8, 3))
    K, M = K.toarray(), M.toarray()
    w2 = sla.eigh(K, M, eigvals_only=True)
    out = []
    for a, b in ((1e-3, 0.02), (0.5, 3.0)):
        z = 0.5 * (a + b * w2)
        want = np.concatenate([-z + np.sqrt(z * z - w2 + 0j), -z - np.sqrt(z * z - w2 + 0j)])
        m = quadratic_modes(M, a * M + b * K, K)
        order = matched(m.lam, want) / (np.abs(m.lam) * m.condition * EPS)
        out.append((float(order.max()), int((np.abs(want.imag) < 1e-12).sum()), m.stable))
    w, W, mass = 3.0, 1.2, 2.0
    turn = np.array([[0.0, -1.0], [1.0, 0.0]])
    g = quadratic_modes(mass * np.eye(2), 2 * mass * W * turn, mass * (w * w - W * W) * np.eye(2))
    e = matched(g.lam, 1j * np.array([w + W, w - W, -w - W, W - w])).max()
    c = 0.1
    speeds = {}
    for W in (0.5 * w, 0.95 * w, 1.05 * w, 2.0 * w):                                                       # internal damping c ẋ in the shaft
        speeds[round(W / w, 2)] = quadratic_modes(mass * np.eye(2), 2 * mass * W * turn + c * np.eye(2), mass * (w * w - W * W) * np.eye(2)).stable
    print("DQ5 error over κ eps, real eigenvalues, stable", out, "shaft", e, "stable by speed", speeds)
    assert max(v[0] for v in out) <= 50 and out[1][1] > 0 and all(v[2] for v in out) and e <= 1e-13
    assert speeds == {0.5: True, 0.95: True, 1.05: False, 2.0: False}


def sparse_problem() -> tuple[Any, Any, Any]:
    """Cantilever with two dashpots, a gyroscopic coupling and a term without symmetry."""
    m, K, M = cantilever()
    n = K.shape[0]
    C = sp.lil_matrix((n, n))
    C[n - 1, n - 1], C[n // 2, n // 2] = 0.8, 0.3
    G = sp.random(n, n, 2e-4, random_state=1)
    G = 0.2 * (G - G.T)
    H = sp.lil_matrix((n, n))
    H[n - 1, n - 2] = 0.01
    return M, sp.csr_matrix(C + G + 0.01 * M), sp.csr_matrix(K + H)


def test_dq6_sparse_against_dense() -> None:
    M, C, K = sparse_problem()
    every = quadratic_modes(M, C, K)
    out: list[Any] = []
    for sigma, k in ((0.0, 8), (0.3j, 6), (-0.05 + 0.8j, 10), (0.2, 5)):
        m = quadratic_modes_near(M, C, K, sigma, k, left=True)
        near = every.lam[np.argsort(np.abs(every.lam - sigma), kind="stable")[:len(m.lam)]]
        assert isinstance(m, QuadraticModes) and m.Y is not None
        ly = polynomial_residual(M, C, K, m.lam, m.Y, left=True).max()
        out.append((sigma, len(m.lam), float(matched(m.lam, near).max()), float(m.backward.max()), float(ly), m.missed))
        i = [int(np.argmin(np.abs(every.lam - v))) for v in m.lam]
        assert np.abs(m.condition / every.condition[i] - 1).max() <= 0.5                                    # norms of sparse matrices
    print("DQ6 (shift, number, error, backward, left, missed)", out)
    assert max(v[2] for v in out) <= 1e-11 and max(v[3] for v in out) <= 1e-13 and max(v[4] for v in out) <= 1e-13


def test_dq6b_repeated_eigenvalues() -> None:
    """Four equal damped structures side by side: every eigenvalue four times; control: one run of the library."""
    M1, C1, K1 = (A.toarray() for A in sparse_problem())
    keep = np.arange(0, M1.shape[0], 5)
    M1, C1, K1 = M1[np.ix_(keep, keep)], C1[np.ix_(keep, keep)] + 0.02 * K1[np.ix_(keep, keep)], K1[np.ix_(keep, keep)]
    one = quadratic_modes(M1, C1, K1)
    M, C, K = (sp.csr_matrix(sp.block_diag([A] * 4)) for A in (M1, C1, K1))
    ref = np.repeat(one.lam, 4)
    before, now, missed = 0, 0, 0
    for k in range(2, 25, 2):
        m = quadratic_modes_near(M, C, K, 0.0, k, left=True)
        near = ref[np.argsort(np.abs(ref), kind="stable")]
        size = np.abs(near[:len(m.lam)])
        now += np.abs(np.sort(np.abs(m.lam)) - size).max() > 1e-8 * size[-1]
        missed += m.missed
        n = M.shape[0]
        lu = spla.splu(sp.csc_matrix(K))
        op = spla.LinearOperator((2 * n, 2 * n), matvec=lambda z, n=n: np.concatenate([-lu.solve(M @ z[n:] + C @ z[:n]), z[:n]]), dtype=float)  # noqa: B023
        th = spla.eigs(op, k=k, which="LM", v0=RNG(0).standard_normal(2 * n), return_eigenvectors=False)
        before += np.abs(np.sort(1 / np.abs(th)) - np.abs(near[:k])).max() > 1e-8 * size[-1]
        assert m.backward.max() <= 1e-12 and np.isfinite(m.condition).all()
    print("DQ6b incomplete with one run", before, "now", now, "of 12, taken in", missed)
    assert now == 0 and before >= 3


def test_dq7_left_vectors_give_the_derivative() -> None:
    """dλ = −yᴴ(λ²dM + λdC + dK)x / yᴴ(2λM + C)x against differences."""
    rng, err = RNG(7), 0.0
    for _ in range(20):
        n = 8
        M, C, K = np.eye(n) + 0.2 * rng.normal(size=(n, n)), rng.normal(size=(n, n)), rng.normal(size=(n, n))
        dM, dC, dK = rng.normal(size=(3, n, n))
        m, h = quadratic_modes(M, C, K), 2e-5
        assert m.Y is not None
        up, dn = (quadratic_modes(M + t * dM, C + t * dC, K + t * dK).lam for t in (h, -h))
        ok = m.condition < 30
        for i in np.flatnonzero(ok):
            x, y, s = m.X[:, i], m.Y[:, i], m.lam[i]
            d = -(y.conj() @ (s * s * dM + s * dC + dK) @ x) / (y.conj() @ (2 * s * M + C) @ x)
            fd = (up[np.argmin(np.abs(up - s - h * d))] - dn[np.argmin(np.abs(dn - s + h * d))]) / (2 * h)
            err = max(err, abs(d - fd) / (1 + abs(d)))
    print("DQ7", err)
    assert err <= 1e-4


def test_dq8_refusals() -> None:
    I = np.eye(3)
    with pytest.raises(ValueError, match="square matrix"):
        quadratic_modes(I[:2], I, I)
    with pytest.raises(ValueError, match="one size"):
        quadratic_modes(np.eye(2), I, I)
    with pytest.raises(ValueError, match="no eigenvalue"):
        quadratic_modes(0 * I, 0 * I, I)
    with pytest.raises(ValueError, match="k must lie"):
        quadratic_modes_near(I, I, I, 0.0, 5)
    with pytest.raises(ShiftError):
        n = 10
        quadratic_modes_near(np.eye(n), np.zeros((n, n)), -np.eye(n), 1.0, 2)
