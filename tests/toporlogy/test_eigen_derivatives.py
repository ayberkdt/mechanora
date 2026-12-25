"""Derivatives of eigenvalues and eigenvectors (docs/foundations/prereg/DY6_eigen_derivatives.md)."""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla

from toporlogy.core.domain import Domain
from toporlogy.fem.modal import Modal
from toporlogy.solvers.eigen_derivatives import (complement_solve, eigenvalue_hessian, group_rates, mode_adjoint,
                                                 mode_derivatives, quadratic_rates)
from toporlogy.solvers.polynomial_eigen import quadratic_modes

RNG = np.random.default_rng


def fd4(f: Callable[[float], Any], h: float) -> Any:
    return (f(-2 * h) - 8 * f(-h) + 8 * f(h) - f(2 * h)) / (12 * h)


def smooth(rng: np.random.Generator, n: int) -> tuple[Callable[[float], np.ndarray], ...]:
    """K(p) and M(p) with nonlinear dependence, and their derivatives at p = 0."""
    A, B, C, D = (rng.normal(size=(n, n)) for _ in range(4))
    A, B, C = A @ A.T + np.diag(np.arange(n) * 2.0), 0.3 * (B + B.T), 0.1 * (C + C.T)
    M0, M1 = np.eye(n) + 0.05 * D @ D.T, 0.02 * (D + D.T)
    return (lambda p: A + p * B + np.sin(p) * p * C, lambda p: M0 + (np.exp(p) - 1) * M1, lambda: B, lambda: M1)           # type: ignore[return-value]


def structure(square: bool = False) -> tuple[Modal, np.ndarray, np.ndarray]:
    """Plate in its plane: a cantilever with random moduli, or a clamped square with the symmetry of the square."""
    if square:
        d = Domain((10, 10), h=1.0)
        X = np.asarray(d.node_coords())
        m = Modal(d, d.dofs(np.flatnonzero((X == 0).any(1) | (X == 10).any(1))))
        return m, np.ones(d.ne), np.ones(d.ne)
    d = Domain((20, 7), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)))
    rng = RNG(2)
    return m, rng.uniform(0.3, 1, d.ne), rng.uniform(0.3, 1, d.ne)


def test_dv1_vector_of_a_single_eigenvalue() -> None:
    """Random pencils against fourth order differences and against the bordered system; a structure with its factorisation
    of the statics; number of iterations."""
    rng, e1, e2 = RNG(1), 0.0, 0.0
    for _ in range(10):
        n = 25
        K, M, dK, dM = smooth(rng, n)
        lam, V = sla.eigh(K(0), M(0))
        inv = np.linalg.inv(K(0))
        for i in (0, 3, 7):
            B, d = mode_derivatives(K(0), M(0), lambda b, inv=inv: inv @ b, lam[:10], V[:, :10], [i], dK(), dM())      # type: ignore[call-arg]

            def vec(p: float, i: int = i, K: Any = K, M: Any = M, V: np.ndarray = V) -> np.ndarray:
                s, W = sla.eigh(K(p), M(p))
                return np.append(W[:, i] * np.sign(W[:, i] @ V[:, i]), s[i])
            f = fd4(vec, 2e-3)
            e1 = max(e1, np.abs(d[:, 0] - f[:-1]).max() / np.abs(f[:-1]).max(), abs(B[0, 0] / f[-1] - 1))
            x = V[:, i]
            J = np.block([[K(0) - lam[i] * M(0), -(M(0) @ x)[:, None]], [-(M(0) @ x)[None], np.zeros((1, 1))]])
            s = np.linalg.solve(J, np.append(-(dK() - lam[i] * dM()) @ x, 0.5 * x @ dM() @ x))                      # type: ignore[call-arg]
            e2 = max(e2, np.abs(d[:, 0] - s[:-1]).max() / np.abs(s[:-1]).max(), abs(B[0, 0] / s[-1] - 1))
    m, E, r = structure()
    K, M = m.stiffness(E), m.mass_matrix(r)
    lam, P = m.solve_numpy(E, r, 8)
    v, w = rng.normal(size=E.size), rng.normal(size=E.size)
    dK, dM = m.stiffness(v), m.mass_matrix(w)
    e3, its = 0.0, []
    for i in range(6):
        d = mode_derivatives(K, M, m.solver.solve, lam, P, [i], dK, dM)[1][:, 0]
        x = P[:, i]
        A = (K - lam[i] * M).toarray()
        Mx = M @ x
        s = np.linalg.solve(np.block([[A, Mx[:, None]], [Mx[None], np.zeros((1, 1))]]), np.append(-(dK @ x - lam[i] * (dM @ x)), -0.5 * x @ (dM @ x)))[:-1]
        e3 = max(e3, np.abs(d - s).max() / np.abs(s).max())
        its.append(complement_solve(K, M, m.solver.solve, lam, P, float(lam[i]), rng.normal(size=len(x)), [i])[1])
    print("DV1 differences", e1, "bordered system", e2, "structure", e3, "iterations", its)
    assert e1 <= 1e-7 and e2 <= 1e-10 and e3 <= 1e-9 and max(its) <= 80


def projector(K: np.ndarray, M: np.ndarray, g: list[int]) -> np.ndarray:
    V = sla.eigh(K, M)[1][:, g]
    return np.asarray(V @ V.T)


def test_dv2_repeated_eigenvalues() -> None:
    """The double modes of a square: rates against the change of the sorted eigenvalues, the derivative of the span against
    differences of the projector ΦΦᵀ; two values that are only close."""
    m, E, r = structure(True)
    K, M = m.stiffness(E), m.mass_matrix(r)
    lam, P = m.solve_numpy(E, r, 12)
    pair = next([i, i + 1] for i in range(10) if lam[i + 1] - lam[i] < 1e-10 * lam[i])
    rng = RNG(3)
    v, w = 0.3 * rng.normal(size=E.size), 0.3 * rng.normal(size=E.size)
    dK, dM = m.stiffness(v), m.mass_matrix(w)
    g = group_rates(lam[pair], P[:, pair], dK, dM)
    h = 1e-5
    up = sla.eigh((K + h * dK).toarray(), (M + h * dM).toarray(), eigvals_only=True)[pair]
    dn = sla.eigh((K - h * dK).toarray(), (M - h * dM).toarray(), eigvals_only=True)[pair]
    e1 = max(np.abs((up - lam[pair]) / h - g.rates).max(), np.abs((lam[pair] - dn)[::-1] / h - g.rates).max()) / np.abs(g.rates).max()
    _, d = mode_derivatives(K, M, m.solver.solve, lam, P, pair, dK, dM)
    span = d @ P[:, pair].T + P[:, pair] @ d.T
    f = fd4(lambda p: projector((K + p * dK).toarray(), (M + p * dM).toarray(), pair), 1e-3)
    e2 = np.abs(span - f).max() / np.abs(f).max()
    odd = rng.uniform(0, 1e-3, E.size)                                                                        # the pair splits a little
    K2, r2 = m.stiffness(E + odd), M
    l2, P2 = sla.eigh(K2.toarray(), r2.toarray())
    m.solve_numpy(E + odd, r, 2)
    _, d2 = mode_derivatives(K2, r2, m.solver.solve, l2[:12], P2[:, :12], pair, dK, dM)
    s2 = d2 @ P2[:, pair].T + P2[:, pair] @ d2.T
    f2 = fd4(lambda p: projector((K2 + p * dK).toarray(), (r2 + p * dM).toarray(), pair), 1e-3)
    e3 = np.abs(s2 - f2).max() / np.abs(f2).max()
    print("DV2 pair", pair, "rates", g.rates, e1, "span", e2, "split by", l2[pair[1]] / l2[pair[0]] - 1, "span", e3)
    assert e1 <= 1e-3 and e2 <= 1e-7 and e3 <= 1e-7
    with pytest.raises(ValueError, match="must be complete"):
        mode_derivatives(K, M, m.solver.solve, lam, P, pair[:1], dK, dM)


def test_dv3_adjoint_in_all_elements() -> None:
    """Functions of vectors and eigenvalues in the moduli and densities of all elements against differences: agreement with a
    target shape, share of the kinetic energy in a region; and an invariant of a double pair."""
    rng, out = RNG(4), {}
    m, E, r = structure()
    lam, P = m.solve_numpy(E, r, 8)
    K, M = m.stiffness(E), m.mass_matrix(r)
    t = rng.normal(size=P.shape[0])
    half = np.zeros(E.size)
    half[E.size // 2:] = 1.0
    W = m.mass_matrix(half)
    v, w = rng.normal(size=E.size), rng.normal(size=E.size)

    def value(p: float, i: int) -> float:
        s, V = sla.eigh(m.stiffness(E + p * v).toarray(), m.mass_matrix(r + p * w).toarray(), subset_by_index=[0, 7])
        x = V[:, i]
        return float((t @ x) ** 2 * 1e-3 + 3.0 * (x @ (W @ x)) + s[i] * 7.0)
    for i in (0, 2, 5):
        x = P[:, i]
        a = mode_adjoint(K, M, m.solver.solve, lam, P, [i], 7.0, 2e-3 * (t @ x) * t + 6.0 * (W @ x))
        A, R = m.full_modes(a.left), m.full_modes(a.right)
        kq = np.einsum("eak,ab,ebk->ek", A[m.edof], m.KE * m.geom, R[m.edof]).sum(1)                          # per element, one pass
        mq = -np.einsum("eak,ab,ebk,k->e", A[m.edof], m.ME * m.mgeom, R[m.edof], a.lam) - 0.5 * np.einsum(
            "eak,ab,ebk,k->e", R[m.edof], m.ME * m.mgeom, R[m.edof], a.share)
        want = fd4(lambda p, i=i: value(p, i), 1e-3)                                                       # type: ignore[misc]
        got = float(kq @ v + mq @ w)
        out[i] = (got / want - 1, a.rate(m.stiffness(v), m.mass_matrix(w)) / got - 1, a.iterations)
    m, E, r = structure(True)
    lam, P = m.solve_numpy(E, r, 12)
    K, M = m.stiffness(E), m.mass_matrix(r)
    pair = next([i, i + 1] for i in range(10) if lam[i + 1] - lam[i] < 1e-10 * lam[i])
    half = np.zeros(E.size)
    half[E.size // 2:] = 1.0
    W, v, w = m.mass_matrix(half), rng.normal(size=E.size), rng.normal(size=E.size)

    def both(p: float) -> float:
        s, V = sla.eigh(m.stiffness(E + p * v).toarray(), m.mass_matrix(r + p * w).toarray(), subset_by_index=[0, 11])
        return float(np.einsum("ij,ij->", V[:, pair], W @ V[:, pair]) + 2.0 * s[pair].sum())
    a = mode_adjoint(K, M, m.solver.solve, lam, P, pair, 2.0, 2.0 * (W @ P[:, pair]))
    e = a.rate(m.stiffness(v), m.mass_matrix(w)) / fd4(both, 1e-3) - 1
    print("DV3 single (error, elements against matrices, iterations)", out, "double pair", e)
    assert max(abs(x[0]) for x in out.values()) <= 1e-6 and max(abs(x[1]) for x in out.values()) <= 1e-10 and abs(e) <= 1e-6
    with pytest.raises(ValueError, match="are turned"):
        mode_adjoint(K, M, m.solver.solve, lam, P, pair, 2.0, np.column_stack([np.ones(len(P)), 0 * P[:, 0]]) * rng.normal(size=(len(P), 1)))


def test_dv4_second_derivatives() -> None:
    """The two mass system of du Bois et al. in closed form, across its veering, and random pencils against differences."""
    k, s, m1 = 3.0, 0.0625, 2.0
    K = np.array([[k + s, -s], [-s, k + s]])
    worst = 0.0
    for m2 in (1.2, 1.9, 2.0, 2.05, 2.8):
        M, dM = np.diag([m1, m2]), np.diag([0.0, 1.0])
        lam, V = sla.eigh(K, M)
        inv = np.linalg.inv(K)
        # λ solves λ² m₁m₂ − λ(k + s)(m₁ + m₂) + (k + s)² − s² = 0
        for i in (0, 1):
            g, H = eigenvalue_hessian(K, M, lambda b, inv=inv: inv @ b, lam, V, i, [(0 * K, dM)])
            a, b, x = m1 * m2, -(k + s) * (m1 + m2), lam[i]
            Fx, Fm = 2 * a * x + b, m1 * x * x - (k + s) * x
            d1 = -Fm / Fx
            d2 = -((2 * a) * d1 ** 2 + 2 * (2 * m1 * x - (k + s)) * d1) / Fx
            worst = max(worst, abs(g[0] / d1 - 1), abs(H[0, 0] / d2 - 1))
    rng, e = RNG(5), 0.0
    for _ in range(6):
        n = 20
        A, B1, B2, D1, D2, Q = (0.5 * (Z + Z.T) for Z in rng.normal(size=(6, n, n)))
        K0, M0 = A @ A + np.diag(np.arange(n) + 1.0), np.eye(n)
        Kf = lambda a, b: K0 + a * B1 + b * B2 + a * b * Q                                                # noqa: B023, E731
        Mf = lambda a, b: M0 + 0.05 * (a * D1 + b * D2)                                                   # noqa: B023, E731
        lam, V = sla.eigh(K0, M0)
        inv = np.linalg.inv(K0)
        g, H = eigenvalue_hessian(K0, M0, lambda b, inv=inv: inv @ b, lam, V, 2, [(B1, 0.05 * D1), (B2, 0.05 * D2)],
                                  lambda a, b, Q=Q: (Q, 0 * Q) if a != b else None)                        # type: ignore[misc]
        f = lambda a, b: sla.eigh(Kf(a, b), Mf(a, b), eigvals_only=True)[2]                               # noqa: B023, E731
        h = 2e-3
        cross = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h)
        cross2 = (f(2 * h, 2 * h) - f(2 * h, -2 * h) - f(-2 * h, 2 * h) + f(-2 * h, -2 * h)) / (16 * h * h)
        own = (-f(2 * h, 0) + 16 * f(h, 0) - 30 * f(0, 0) + 16 * f(-h, 0) - f(-2 * h, 0)) / (12 * h * h)
        size = np.abs(H).max()
        e = max(e, abs(H[0, 1] - (4 * cross - cross2) / 3) / size, abs(H[0, 0] - own) / size)
    print("DV4 closed form", worst, "differences", e)
    assert worst <= 1e-11 and e <= 1e-5


def test_dv5_quadratic_problems() -> None:
    rng, e = RNG(6), 0.0
    for _ in range(10):
        n = 8
        M, C, K = np.eye(n) + 0.1 * rng.normal(size=(n, n)), 0.3 * rng.normal(size=(n, n)), np.diag(np.arange(1.0, n + 1)) + 0.1 * rng.normal(size=(n, n))
        d = rng.normal(size=(3, n, n))
        m = quadratic_modes(M, C, K)
        assert m.Y is not None
        rate = quadratic_rates(M, C, m.lam, m.X, m.Y, *d)
        ok = m.condition < 20

        def at(p: float, i: int, m: Any = m, A: Any = (M, C, K), d: Any = d, rate: Any = rate) -> complex:
            s = quadratic_modes(*(a + p * b for a, b in zip(A, d, strict=True)), left=False).lam
            return complex(s[np.argmin(np.abs(s - m.lam[i] - p * rate[i]))])
        for i in np.flatnonzero(ok)[:4]:
            e = max(e, abs(rate[i] - fd4(lambda p, i=i: at(p, i), 2e-4)) / abs(rate[i]))                    # type: ignore[misc]
    print("DV5", e)
    assert e <= 1e-7


def test_dv6_refusals() -> None:
    K, M = np.diag([1.0, 2.0, 3.0, 4.0]), np.eye(4)
    inv = lambda b: b / np.diag(K)                                                                          # noqa: E731
    lam, V = np.array([1.0, 3.0]), np.eye(4)[:, [0, 2]]
    with pytest.raises(ValueError, match="below the group is not among"):
        complement_solve(K, M, inv, lam, V, 3.0, np.ones(4), [1])
    with pytest.raises(ValueError, match="consecutive"):
        mode_derivatives(K, M, inv, np.arange(1.0, 4), np.eye(4)[:, :3], [0, 2], K, M)
    near = np.diag([1.0, 1.0 + 1e-13, 2.0, 3.0])
    with pytest.raises(RuntimeError, match="does not converge"):
        complement_solve(near, M, lambda b: b / np.diag(near), np.array([1.0]), np.eye(4)[:, :1], 1.0, np.ones(4), [0], maxit=0)
