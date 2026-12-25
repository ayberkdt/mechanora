"""Counting, completing and bounding eigenvalues (docs/foundations/prereg/DY4_eigen_count.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest
import scipy
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.domain import Domain
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.fem.buckling import LinearBuckling, largest_inverse_factors
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.mesh import perturb, rectangle
from toporlogy.fem.modal import Modal, lowest_modes
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity
from toporlogy.solvers.eigen import ShiftError, subspace_angles
from toporlogy.solvers.eigen_count import SpectrumCounter, enclosures, modes_in_band

RNG = np.random.default_rng


def one_run(K: Any, M: Any, solve: Any, k: int, sigma: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """The production function as it was before this slice: one Lanczos run."""
    nf = K.shape[0]
    op = spla.LinearOperator((nf, nf), matvec=solve, dtype=float)
    _, V = spla.eigsh(K, k=k, M=M, sigma=sigma, which="LM", OPinv=op, tol=0.0, ncv=min(nf, max(2 * k + 1, k + 16)),
                      v0=RNG(0).standard_normal(nf))
    Kr, Mr = V.T @ (K @ V), V.T @ (M @ V)
    lam, Q = sla.eigh(0.5 * (Kr + Kr.T), 0.5 * (Mr + Mr.T))
    return lam, V @ Q


def cube(n: int, free: bool = False) -> Modal:
    d = Domain((n, n, n), h=1.0)
    X = np.asarray(d.node_coords())
    walls = np.flatnonzero((X == 0).any(1) | (n == X).any(1))
    return Modal(d, [] if free else d.dofs(walls), sigma=-1e-3 if free else 0.0)


def matrices(m: Any) -> tuple[Any, Any]:
    one = np.ones(m.n_elements)
    return m.stiffness(one), m.mass_matrix(one)


def test_de1_counts() -> None:
    """Against dense algebra: random pencils, and finite element matrices with the order of the grid, of a mesh and an order
    found here; right next to eigenvalues; refused at one."""
    rng, wrong, refused, total = RNG(0), 0, 0, 0
    for i in range(40):
        n = int(rng.integers(5, 60))
        A, B = rng.normal(size=(2, n, n))
        K, M = A + A.T, B @ B.T + 0.1 * np.eye(n)
        lam = sla.eigh(K, M, eigvals_only=True)
        c = SpectrumCounter(K, M)
        for s in rng.uniform(1.1 * lam[0], 1.1 * lam[-1], 12):
            total += 1
            try:
                wrong += c.below(float(s)) != int((lam < s).sum())
            except ShiftError:
                refused += 1
    print("DE1 random pencils", total, "wrong", wrong, "refused", refused)
    assert wrong == 0 and refused <= 0.02 * total
    d2 = Domain((24, 12), h=1.0)
    g2 = Modal(d2, d2.dofs(np.flatnonzero(np.asarray(d2.node_coords())[:, 0] == 0)))
    g3 = cube(5, True)
    mesh = perturb(rectangle(14, 9, 3.0, 2.0, "T6"), 0.05, seed=1)
    mm = MeshModal(MeshElasticity(MeshDomain(mesh), D_plane_stress(0.3), []), sigma=-1.0)
    plate = flat_rectangle(1.0, 0.7, 9, 6)                                       # no mass on the rotations about the normal
    edge = np.flatnonzero(plate.nodes[:, 0] == 0)
    sh = LaminatedShell(plate, LaminateSection.isotropic(70.0, 0.3, 0.02, rho=3.0), (6 * edge[:, None] + np.arange(6)).ravel())
    Ks = sp.csr_matrix(sh.factorized(1.0)[0])
    pm = mm.elastic.problem.order.pattern(sp.csr_matrix(matrices(mm)[0]), mm.free)
    models = {"grid 2-D": (*matrices(g2), g2.elastic.elimination_order(), g2.elastic.elimination_blocks()),
              "grid 3-D, free": (*matrices(g3), g3.elastic.elimination_order(), g3.elastic.elimination_blocks()),
              "mesh": (*matrices(mm), pm.order, pm.blocks), "mesh, own order": (*matrices(mm), None, None),
              "shell": (Ks, sp.csr_matrix(sh.mass_matrix()[sh.free][:, sh.free]), None, None)}
    for name, (K, M, order, blocks) in models.items():
        if name == "shell":
            nu = sla.eigh(M.toarray(), K.toarray(), eigvals_only=True)[::-1]
            lam = 1.0 / nu[nu > 1e-14 * nu[0]]
        else:
            lam = sla.eigh(K.toarray(), M.toarray(), eigvals_only=True)
        c = SpectrumCounter(K, M, order, blocks)
        s = np.r_[rng.uniform(0, 0.2 * lam[-1], 15), rng.uniform(0, 30 * lam[7], 15)]
        near = lam[rng.integers(8, 120, 10)]
        s = np.r_[s, near * (1 + 1e-6), near * (1 - 1e-6)]
        want = (lam[:, None] < s).sum(0)
        got = [c.below(float(v)) for v in s]
        at = 0
        for v in lam[10:20]:
            try:
                c.below(float(v))
            except ShiftError:
                at += 1
        print("DE1", name, K.shape[0], "wrong", int((np.array(got) != want).sum()), "of", len(s), "refused at eigenvalues", at, "of 10")
        assert got == want.tolist() and at == 10


def test_de2_repeated_eigenvalues_are_complete() -> None:
    """Finding F1: cubes, squares and square bars for many k against dense algebra; where one run was complete, the same bits."""
    models: list[tuple[str, Modal]] = [("clamped cube 5", cube(5)), ("clamped cube 6", cube(6)), ("free cube 3", cube(3, True))]
    for n in (9, 12):
        d = Domain((n, n), h=1.0)
        X = np.asarray(d.node_coords())
        models.append((f"clamped square {n}", Modal(d, d.dofs(np.flatnonzero((X == 0).any(1) | (n == X).any(1))))))
    d = Domain((12, 3, 3), h=1.0)
    models.append(("square bar", Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)))))
    before, now, total, same, further = 0, 0, 0, 0, []
    for _name, m in models:
        K, M = matrices(m)
        lam = sla.eigh(K.toarray(), M.toarray(), eigvals_only=True)
        one = np.ones(m.n_elements)
        m.solve_numpy(one, one, 1)
        count = [0]

        def solve(b: np.ndarray, m: Modal = m, count: list[int] = count) -> np.ndarray:
            count[0] += 1
            return np.asarray(m.solver.solve(b))
        for k in range(1, 31):
            count[0] = 0
            old, V = one_run(K, M, solve, k, m.sigma)
            first = count[0]
            new, Phi = lowest_modes(K, M, solve, k, m.sigma)
            further.append(count[0] - 2 * first)
            total += 1
            room = 1e-8 * max(lam[k], lam[6])                                    # six zeros of a free body come first
            missed = np.abs(old - lam[:k]).max() > room
            before += missed
            now += np.abs(new - lam[:k]).max() > room
            same += (not missed) and np.array_equal(old, new) and np.array_equal(V, Phi)
            assert np.abs(Phi.T @ (M @ Phi) - np.eye(k)).max() <= 1e-11
    print("DE2 cases", total, "incomplete before", before, "now", now, "same bits", same, "further solutions", np.mean(further), max(further))
    assert now == 0 and same == total - before
    # the control: one run misses copies with the ARPACK of the SciPy that the record was made with, none with 1.12
    assert before >= 2 or tuple(int(v) for v in scipy.__version__.split(".")[:2]) < (1, 18)


def test_de3_repeated_load_factors_are_complete() -> None:
    """Finding F7: square columns under axial compression."""
    before, now, total = 0, 0, 0
    for n, L in ((3, 9), (3, 12), (4, 12)):
        d = Domain((n, n, L), h=1.0)
        X = np.asarray(d.node_coords())
        top = np.flatnonzero(X[:, 2] == L)
        w = np.where((X[top, 0] == 0) | (X[top, 0] == n), 0.5, 1.0) * np.where((X[top, 1] == 0) | (X[top, 1] == n), 0.5, 1.0)
        F = np.zeros(d.ndof)
        F[3 * top + 2] = -1e-3 * w / w.sum()
        m = Elasticity(d, d.dofs(np.flatnonzero(X[:, 2] == 0)))
        E = np.ones(d.ne)
        U = m.solve_numpy(E, F)
        KG = LinearBuckling(m).geometric_matrix(E, U[:, 0])
        Ku = m.matrix(E)
        K = (Ku + sp.triu(Ku, 1).T).tocsr()
        mu = np.sort(sla.eigh(-KG.toarray(), K.toarray(), eigvals_only=True))[::-1]
        nf = K.shape[0]
        solve = lambda b, m=m: np.asarray(m.solver.solve(b))                                               # noqa: E731
        for k in range(1, 25):
            op = spla.LinearOperator((nf, nf), matvec=solve, dtype=float)
            old = np.sort(spla.eigsh(-KG, k=k, M=K, Minv=op, which="LA", tol=1e-10, v0=RNG(0).standard_normal(nf),
                                     ncv=min(nf - 1, max(2 * k + 2, 24)), return_eigenvectors=False))[::-1]
            new, Phi = largest_inverse_factors(K, KG, solve, k)
            total += 1
            before += np.abs(old - mu[:k]).max() > 1e-8 * mu[0]
            now += np.abs(new - mu[:k]).max() > 1e-8 * mu[0]
            assert np.abs(Phi.T @ (K @ Phi) - np.eye(k)).max() <= 1e-9
    print("DE3 cases", total, "incomplete before", before, "now", now)
    assert now == 0 and before >= 5


def test_de4_any_multiplicity() -> None:
    """Six equal and separate structures: every eigenvalue six times (and the double ones of a square twelve times)."""
    d = Domain((5, 5), h=1.0)
    X = np.asarray(d.node_coords())
    m = Modal(d, d.dofs(np.flatnonzero((X == 0).any(1) | (X == 5).any(1))))
    K1, M1 = matrices(m)
    K, M = sp.csr_matrix(sp.block_diag([K1] * 6)), sp.csr_matrix(sp.block_diag([M1] * 6))
    lam = np.sort(np.repeat(sla.eigh(K1.toarray(), M1.toarray(), eigvals_only=True), 6))
    lu = spla.splu(K.tocsc())
    before, now = 0, 0
    for k in range(1, 41):
        before += np.abs(one_run(K, M, lu.solve, k)[0] - lam[:k]).max() > 1e-8 * lam[k]
        now += np.abs(lowest_modes(K, M, lu.solve, k)[0] - lam[:k]).max() > 1e-8 * lam[k]
    cut = int(np.flatnonzero(np.diff(lam[:60]) > 1e-3 * lam[60])[-1]) + 1                               # between two groups
    b = modes_in_band(K, M, 0.5 * (lam[cut - 1] + lam[cut]))
    print("DE4 incomplete before", before, "now", now, "of 40; band", b.counted, "missed by the first run", b.missed)
    assert now == 0 and before >= 5 and b.counted == cut and np.abs(b.lam - lam[:cut]).max() <= 1e-9 * lam[cut]


@pytest.mark.parametrize("largest", [40, 5])
def test_de5_every_mode_of_a_band(largest: int) -> None:
    rng, out = RNG(5), []
    for m in (cube(6), cube(4, True)):
        K, M = matrices(m)
        lam, V = sla.eigh(K.toarray(), M.toarray())
        order, blocks = m.elastic.elimination_order(), m.elastic.elimination_blocks()
        for lo, hi in ((None, float(lam[25] * 1.001)), (float(lam[10] * 1.001), float(lam[60] * 1.001)), (1.0001 * lam[7], 1.0002 * lam[7]),
                       (*np.sort(rng.uniform(0, lam[90], 2)),)):
            b = modes_in_band(K, M, hi, lo, order, blocks, largest)
            on = (lam >= (-np.inf if lo is None else lo)) & (lam < hi)
            err = np.abs(b.lam - lam[on]).max(initial=0.0) / hi
            ang = subspace_angles(b.Phi, V[:, on], M).max() if on.any() else 0.0
            orth = np.abs(b.Phi.T @ (M @ b.Phi) - np.eye(b.lam.size)).max(initial=0.0)
            out.append((int(on.sum()), b.n_factor, b.missed, float(f"{err:.1e}"), float(f"{ang:.1e}")))
            assert b.counted == on.sum() == b.lam.size and b.below == (lam < (-np.inf if lo is None else lo)).sum()
            assert err <= 1e-11 and orth <= 1e-10 and ang <= 1e-6
    print("DE5 largest", largest, "(modes, factorisations, missed, error, angle)", out)


def test_de6_bounds_hold() -> None:
    """Disturbed vectors of pencils with single and repeated eigenvalues: every bound holds; a two by two pencil shows that
    the quadratic bound is sharp; control: with a gap that is claimed too large it fails."""
    rng, ratio, sines, tried = RNG(6), [], [], 0
    for _ in range(60):
        n, k = 40, 6
        lam = np.sort(rng.uniform(1, 10, n))
        if rng.random() < 0.5:
            lam[2:4] = lam[2]                                                                              # a double one
        L = np.tril(rng.normal(size=(n, n)), -1) * 0.1 + np.diag(rng.uniform(0.5, 2, n))
        Q = np.linalg.qr(rng.normal(size=(n, n)))[0]
        M, K = L @ L.T, L @ (Q * lam) @ Q.T @ L.T
        Phi = sla.solve_triangular(L.T, Q, lower=False)                                                    # exact vectors
        for eps in (1e-2, 1e-4, 1e-6):
            V = Phi[:, :k] + eps * rng.normal(size=(n, k))
            H, G = V.T @ K @ V, V.T @ M @ V
            th, R = sla.eigh(0.5 * (H + H.T), 0.5 * (G + G.T))
            e = enclosures(K, M, th, V @ R, others_above=float(lam[k]))
            tried += k
            room = 1e-13 * lam[-1]
            assert (e.lower <= lam[:k] + room).all() and (lam[:k] <= e.upper + room).all()
            half = 0.5 * (e.upper - e.lower)
            ok = (half < 0.1) & (np.abs(th - lam[:k]) > 1e-12)
            ratio += (np.abs(th - lam[:k]) / half)[ok].tolist()
            for g in e.groups:
                if e.sine[g[0]] < 0.5:
                    a = float(np.sin(subspace_angles((V @ R)[:, g], Phi[:, g], M).max()))
                    sines.append(a / e.sine[g[0]])
                    assert a <= e.sine[g[0]] * (1 + 1e-9) + 1e-13
    g_, r = 1.0, 0.05
    K2 = np.array([[0.0, r], [r, g_]])
    true = float(np.linalg.eigvalsh(K2)[0])
    honest = enclosures(K2, np.eye(2), np.zeros(1), np.eye(2)[:, :1], others_above=g_)
    lie = enclosures(K2, np.eye(2), np.zeros(1), np.eye(2)[:, :1], others_above=10 * g_)
    print("DE6 values", tried, "largest error over bound", max(ratio), "sine over bound", max(sines), "two by two", true / honest.lower[0],
          "claimed gap", lie.lower[0], true)
    assert max(ratio) <= 1 + 1e-6 and true / honest.lower[0] >= 0.9 and lie.lower[0] > true
    m = cube(6)
    K, M = matrices(m)
    lam = sla.eigh(K.toarray(), M.toarray(), eigvals_only=True)
    one = np.ones(m.n_elements)
    th, V = m.solve_numpy(one, one, 12)
    cut = int(np.flatnonzero(np.diff(th) > 1e-3 * th[-1])[-1]) + 1                                       # a gap seen in the values
    s = 0.5 * float(th[cut - 1] + th[cut])
    n = SpectrumCounter(K, M, m.elastic.elimination_order(), m.elastic.elimination_blocks()).below(s)
    assert n == cut
    e = enclosures(K, M, th[:n], V[:, :n], others_above=s)
    print("DE6 cube: modes below", s, n, "widest bound", float((e.upper / e.lower - 1).max()), "groups", [len(g) for g in e.groups])
    assert (np.abs(th[:n] - lam[:n]) <= 0.5 * (e.upper - e.lower) + 1e-12 * lam[n]).all() and (e.upper / e.lower - 1).max() <= 1e-10


def test_de6b_bounds_with_massless_unknowns() -> None:
    """The inverse form: a shell whose rotations about the normal have no mass, and disturbed vectors of pencils with a
    singular mass matrix (post hoc, DY8)."""
    rng, worst, tried = RNG(8), 0.0, 0
    for _ in range(40):
        n, k = 30, 5
        A, B = rng.normal(size=(2, n, n))
        K, M = A @ A.T + np.diag(np.arange(n) + 1.0), B[:, :20] @ B[:, :20].T
        nu, V = sla.eigh(M, K)
        lam, V = 1.0 / nu[::-1][:20], V[:, ::-1][:, :20] / np.sqrt(nu[::-1][:20])                          # M-orthonormal
        for eps in (1e-2, 1e-4, 1e-6):
            Z = V[:, :k] + eps * rng.normal(size=(n, k))
            th, R = sla.eigh(Z.T @ K @ Z, Z.T @ M @ Z)
            p = SpectrumCounter(K, M).at(0.0)
            e = enclosures(K, M, th, Z @ R, others_above=float(lam[k]), pencil=p)
            tried += k
            assert (e.lower <= lam[:k]).all() and (lam[:k] <= e.upper).all()
            ok = e.upper - e.lower < 0.1 * lam[:k]
            worst = max(worst, float((np.abs(th - lam[:k]) / (0.5 * (e.upper - e.lower)))[ok].max(initial=0.0)))
    print("DE6b values", tried, "largest error over half width", worst)
    assert worst <= 1.0


def test_de7_refusals() -> None:
    K = np.diag([1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="must be symmetric"):
        SpectrumCounter(K + np.triu(np.ones((3, 3)), 1), np.eye(3))
    with pytest.raises(ValueError, match="one size"):
        SpectrumCounter(K, np.eye(4))
    with pytest.raises(ValueError, match="together with its blocks"):
        SpectrumCounter(K, np.eye(3), np.arange(3))
    with pytest.raises(ShiftError):
        SpectrumCounter(K, np.eye(3)).below(2.0)
    with pytest.raises(ShiftError, match="finite"):
        SpectrumCounter(K, np.eye(3)).below(np.nan)
    with pytest.raises(ValueError, match="lo < hi"):
        modes_in_band(K, np.eye(3), 1.0, 2.0)
    with pytest.raises(ValueError, match="M-orthonormal"):
        enclosures(K, np.eye(3), np.array([1.0]), 2 * np.eye(3)[:, :1])
    with pytest.raises(ValueError, match="mass on every unknown"):
        enclosures(K, np.diag([1.0, 1.0, 0.0]), np.array([1.0]), np.eye(3)[:, :1])
