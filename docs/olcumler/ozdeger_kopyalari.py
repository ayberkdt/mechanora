"""Repeated eigenvalues: the 900 cases of finding F1 and the 210 of F7 against dense algebra, and the time of an
eigenvalue solution before and after the repair (docs/foundations/prereg/DY4_eigen_count.md).

    PYTHONPATH=src OMP_NUM_THREADS=1 python docs/olcumler/ozdeger_kopyalari.py"""
from __future__ import annotations

import time
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.domain import Domain
from toporlogy.fem.buckling import LinearBuckling
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.modal import Modal, lowest_modes


def one_run(K: Any, M: Any, solve: Any, k: int, sigma: float) -> np.ndarray:
    """The function before the repair."""
    n = K.shape[0]
    op = spla.LinearOperator((n, n), matvec=solve, dtype=float)
    _, V = spla.eigsh(K, k=k, M=M, sigma=sigma, which="LM", OPinv=op, tol=0.0, ncv=min(n, max(2 * k + 1, k + 16)),
                      v0=np.random.default_rng(0).standard_normal(n))
    return np.asarray(sla.eigh(V.T @ (K @ V), V.T @ (M @ V), eigvals_only=True))


def f1() -> None:
    before = after = total = 0

    def check(d: Domain, fixed: Any, ks: range, sigma: float = 0.0) -> None:
        nonlocal before, after, total
        m = Modal(d, fixed, sigma=sigma)
        one = np.ones(m.n_elements)
        K, M = m.stiffness(one), m.mass_matrix(one)
        ref = sla.eigh(K.toarray(), M.toarray(), eigvals_only=True, subset_by_index=[0, min(59, K.shape[0] - 1)])
        for k in ks:
            if k < m.n_free - 1 and k <= len(ref):
                total += 1
                lam = m.solve_numpy(one, one, k)[0]
                after += np.abs(lam - ref[:k]).max() > 1e-8 * ref[-1]
                before += np.abs(one_run(K, M, m.solver.solve, k, sigma) - ref[:k]).max() > 1e-8 * ref[-1]
    for n in range(5, 21):
        d = Domain((n, n), 1.0)
        X = d.node_coords()
        check(d, d.dofs(np.flatnonzero((X == 0).any(1) | (n == X).any(1))), range(1, 31))
    for n in (4, 5, 6, 7):
        d = Domain((n, n, n), 1.0)
        X = d.node_coords()
        check(d, d.dofs(np.flatnonzero((X == 0).any(1) | (n == X).any(1))), range(1, 41))
    for n in (3, 4, 5, 6):
        check(Domain((n, n, n), 1.0), [], range(6, 41), -1e-3)
    for n, L in ((2, 12), (2, 20), (3, 20)):
        d = Domain((L, n, n), 1.0)
        check(d, d.dofs(np.flatnonzero(d.node_coords()[:, 0] == 0)), range(1, 41))
    print(f"F1: {total} cases, incomplete before {before}, after {after}")


def f7() -> None:
    bad = total = 0

    def check(d: Domain, fixed: Any, F: np.ndarray, ks: range) -> None:
        nonlocal bad, total
        m = Elasticity(d, fixed)
        E = np.ones(m.n_elements)
        U = m.solve_numpy(E, F)
        b = LinearBuckling(m)
        Ku = m.matrix(E)
        K = (Ku + sp.triu(Ku, 1).T).toarray()
        mu = np.sort(sla.eigh(-b.geometric_matrix(E, U[:, 0]).toarray(), K, eigvals_only=True))[::-1]
        for k in ks:
            total += 1
            bad += np.abs(b.modes(E, E, U[:, 0], k)[0] - mu[:k]).max() > 1e-8 * mu[0]
    for n, L in ((2, 8), (2, 12), (3, 9), (3, 12), (4, 12)):
        d = Domain((n, n, L), 1.0)
        X, F = np.asarray(d.node_coords()), np.zeros(d.ndof)
        top = np.flatnonzero(X[:, 2] == L)
        w = np.ones(len(top))
        for a in (0, 1):
            w[(X[top, a] == 0) | (X[top, a] == n)] *= 0.5
        F[3 * top + 2] = -w / w.sum() * 1e-3
        check(d, d.dofs(np.flatnonzero(X[:, 2] == 0)), F, range(1, 25))
    for n in (6, 8, 10):
        d = Domain((n, n, 1), 1.0)
        X, F = np.asarray(d.node_coords()), np.zeros(d.ndof)
        for a in (0, 1):
            for v, s in ((0, 1.0), (n, -1.0)):
                on = np.flatnonzero(X[:, a] == v)
                w = np.where((X[on, 1 - a] == 0) | (X[on, 1 - a] == n), 0.5, 1.0)
                F[3 * on + a] += s * w / w.sum() * 1e-3
        low, mid = X[:, 2] == 0, n / 2
        edge = np.flatnonzero((((X[:, :2] == 0) | (X[:, :2] == n)).any(1)) & low)
        c = np.flatnonzero((X[:, 0] == mid) & (X[:, 1] == mid) & low)
        side = np.flatnonzero((X[:, 0] == mid) & (X[:, 1] == 0) & low)
        check(d, np.r_[3 * edge + 2, 3 * c, 3 * c + 1, 3 * side], F, range(1, 31))
    print(f"F7: {total} cases, incomplete now {bad} (11 before the repair)")


def cost() -> None:
    for shape, k in (((160, 40), 6), ((40, 12, 12), 6), ((40, 12, 12), 20), ((60, 20, 20), 6)):
        d = Domain(shape, 1.0)
        m = Modal(d, d.dofs(np.flatnonzero(d.node_coords()[:, 0] == 0)))
        rng = np.random.default_rng(0)
        x = rng.uniform(0.3, 1.0, d.ne)
        E = x ** 3
        t0 = time.perf_counter()
        m.solve_numpy(E, x, k)
        whole = time.perf_counter() - t0
        K, M, count = m.stiffness(E), m.mass_matrix(x), [0]

        def solve(b: np.ndarray, m: Modal = m, count: list[int] = count) -> np.ndarray:
            count[0] += 1
            return np.asarray(m.solver.solve(b))
        times = []
        for run in (lambda: one_run(K, M, solve, k, 0.0), lambda: lowest_modes(K, M, solve, k)):  # noqa: B023
            best, n = np.inf, 0
            for _ in range(3):
                count[0], t0 = 0, time.perf_counter()
                run()
                best, n = min(best, time.perf_counter() - t0), count[0]
            times.append((best, n))
        (a, na), (b, nb) = times
        print(f"{shape} {m.n_free} unknowns, k = {k}: iteration {a:.2f} s ({na} solutions) -> {b:.2f} s ({nb}); with "
              f"the factorisation {whole - b + a:.2f} -> {whole:.2f} s, {(b - a) / (whole - b + a):+.0%}")


if __name__ == "__main__":
    f1()
    f7()
    cost()
