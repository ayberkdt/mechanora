"""S01 and S02 of the foundation plan: one front for linear systems (``docs/foundations/prereg/FD_S01_solvers.md``).

Matrices of every class come from problems of the library: plane elasticity on distorted cells (spd), a periodic cell at a wave
vector (Hermitian spd), the mixed form of a nearly incompressible block (symmetric, both signs), a structure with damping at a
frequency (complex symmetric), a metal that flows without following its yield surface (no symmetry).

* S01-1: every method on every class it may be used for, against a known solution.
* S01-2: loads that are zero.
* S01-3: bodies that can move, with and without their motions given.
* S01-4: other units and badly scaled unknowns.
* S01-5: a declared class that is not true; methods that do not fit; bad input.
* S01-6: definiteness against the eigenvalues, 300 random matrices and the one of L2c.
* S01-7: no false success: wrong factors, wrong products, too few iterations.
* S01-8: the five older reports as one.
* S01-9: the common structure and the part model hand out the report.
* S02-1: flexible GMRES has the smallest residual of its space; against SciPy.
* S02-2: a preconditioner that changes from step to step.
* S02-3: restarts, memory and standstill are reported.
* S02-4: which method ``auto`` takes.
* S02-5: a quantity of interest from iterations against elimination.
* S02-6: iterations and size of the problem.
"""
from __future__ import annotations

import functools

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.core.constitutive import Kinematics, MaterialRequest, StateStore
from toporlogy.core.domain import Domain
from toporlogy.core.linear_elastic import isotropic_plane_strain, isotropic_stiffness
from toporlogy.core.viscoplastic import DruckerPrager
from toporlogy.fem.bloch import PeriodicCell
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.mixed import MixedKG
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.problem import ElasticProblem, HeatProblem, rigid_modes
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.structure import static_solution
from toporlogy.solvers import linear_system as ls
from toporlogy.solvers.amg import SmoothedAggregation, conjugate_gradients
from toporlogy.solvers.diagnostics import krylov_solve, solve_report, symmetric_pivots
from toporlogy.solvers.linear_system import (CLASSES, ROUTES, LinearSolver, NotSolved, common_report, equilibrated,
                                             flexible_gmres, solve_linear)
from toporlogy.solvers.saddle import (SaddleOperator, block_diagonal_preconditioner, factorised_solver,
                                      saddle_solve)

RNG = np.random.default_rng


# ----------------------------------------------------------------------------------------------- matrices from problems
@functools.cache
def elastic(n: int = 10, dim: int = 2):
    """(K, M, free nodes' coordinates) of a plate or block that is held at one side."""
    m = perturb(rectangle(2 * n, n, 2.0, 1.0) if dim == 2 else box(2 * n, n, n, 2.0, 1.0, 1.0), 0.2 / n, seed=3)
    p = ElasticProblem(m, isotropic_plane_strain(1.0, 0.3) if dim == 2 else isotropic_stiffness(1.0, 0.3))
    keep = np.setdiff1d(np.arange(p.ndof), m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9)))
    return p.K[keep][:, keep].tocsr(), p.mass(1.0)[keep][:, keep].tocsr(), m, keep


@functools.cache
def matrices() -> dict[str, tuple[str, sp.csr_matrix]]:
    K, M, _, _ = elastic()
    cell = PeriodicCell.from_grid(Domain((8, 8), h=0.125), 1.0 + (np.arange(64) % 5), 1.0)
    H, Mb = cell.matrices(np.array([0.7, 0.4]))
    m = rectangle(6, 6, element="Q9")
    mx = MixedKG(m, 1.0, 5000.0)
    free = np.setdiff1d(mx.disp.active, m.dofs(m.boundary_nodes()))
    B = mx.B[:, free]
    S = sp.bmat([[mx.A[free][:, free], B.T], [B, -mx.M / 5000.0]], format="csr")
    w2 = 0.8                                                                             # between two natural frequencies
    return {"elastic": ("spd", K), "periodic": ("spd", sp.csr_matrix(H + 0.1 * Mb)), "mixed": ("symmetric_indefinite", sp.csr_matrix(0.5 * (S + S.T))),
            "vibrating": ("symmetric_indefinite", sp.csr_matrix(K - w2 * M)),
            "damped": ("complex_symmetric", sp.csr_matrix((1 + 0.03j) * K - w2 * M + 0.02j * M)), "flowing": ("general", flowing())}


def flowing() -> sp.csr_matrix:
    """Tangent of a block whose material yields under pressure and flows without dilating: no symmetry."""
    m = perturb(box(4, 3, 3), 0.03, seed=1)
    g = kn.geometry(m.ref, m.cell_points(), rule("hex", 2))
    law = DruckerPrager(1.6e5, 0.8e5, 0.3, 400.0, hardening=2e3, a_flow=0.02)
    u = m.points @ np.diag([6e-3, -2e-3, -1.5e-3]) + 2e-3 * np.sin(3 * m.points[:, [1, 2, 0]])
    G = np.einsum("eni,eqnj->eqij", u[m.cells], g.dNdx).reshape(-1, 3, 3)
    r = law.evaluate(Kinematics(G, "small"), None, StateStore(law, len(G)).committed, MaterialRequest())
    Ke = kn.btcb(kn.strain_matrix(g.dNdx), r.tangent.reshape(m.n_cells, -1, 6, 6), g.dV)
    d = m.cell_dofs(3)
    K = sp.csr_matrix((Ke.ravel(), (np.repeat(d, 24, axis=1).ravel(), np.tile(d, (1, 24)).ravel())), shape=(3 * m.n_nodes,) * 2)
    keep = np.setdiff1d(np.arange(3 * m.n_nodes), m.dofs(m.nodes_where(lambda X: X[:, 0] < 1e-9)))
    K = sp.csr_matrix(K[keep][:, keep])
    assert abs(K - K.T).max() > 1e-3 * abs(K).max()
    return K


def known(A, k: int = 3, seed: int = 0):
    """(x, A x) with numbers of the size of one."""
    r = RNG(seed)
    x = r.normal(size=(A.shape[0], k))
    if np.iscomplexobj(A):
        x = x + 1j * r.normal(size=x.shape)
    return x, np.asarray(A @ x)


# ------------------------------------------------------------------------------------------------------------- the front
@pytest.mark.parametrize("name", ["elastic", "periodic", "mixed", "vibrating", "damped", "flowing"])
def test_s01_1_every_method_that_fits(name):
    kind, A = matrices()[name]
    x, b = known(A)
    cond = np.linalg.cond(A.toarray())
    for method in ("auto", *ROUTES[kind]):
        if method in ("cg", "minres") and np.iscomplexobj(A):
            with pytest.raises(ValueError, match="real matrices"):
                LinearSolver(A, kind, method)
            continue
        more = {}
        if method == "fgmres":
            more = {"preconditioner": factorised_solver_of(A), "restart": 60}
        elif method == "minres":
            more = {"preconditioner": "jacobi", "max_iterations": 60000}
        elif method == "cg":
            more = {"preconditioner": "jacobi", "max_iterations": 20000}
        r = solve_linear(A, b, kind, method, **more)
        rep = r.report
        print(f"{name:10s} {method:7s} {rep.status} eta {rep.backward_error:.1e} rel {rep.residual:.1e} iterations {rep.iterations} "
              f"condition {rep.condition and f'{rep.condition:.1e}'} true condition {cond:.1e}")
        limit = 1e-10 if method in ("auto", "direct") else 1e-8
        assert rep.ok and rep.tolerance == limit and rep.backward_error <= limit
        assert np.abs(r.x - x).max() <= 20 * cond * max(rep.backward_error, 1e-16) * np.abs(x).max()
        assert rep.numbers == ("complex" if np.iscomplexobj(A) else "real") and rep.kind == kind and rep.cases == 3
        if method == "direct":
            assert rep.iterations <= 1 and rep.factor_nnz > A.nnz / 2 and 1.0 < rep.condition < 20 * A.shape[0] * cond
        one = LinearSolver(A, kind, method, **more).solve(b[:, 0])
        assert one.x.shape == (A.shape[0],) and one.report.cases == 1


def factorised_solver_of(A):
    """Incomplete factors, real or complex."""
    f = spla.spilu(sp.csc_matrix(A), drop_tol=1e-3, fill_factor=5)
    return f.solve


def test_s01_1_adjoint_and_complex_loads():
    for name in ("elastic", "damped", "flowing", "periodic"):
        kind, A = matrices()[name]
        x, _ = known(A, 2, 5)
        s = LinearSolver(A, kind)
        r = s.adjoint(np.asarray(A.conj().T @ x))
        assert r.report.ok and np.abs(r.x - x).max() <= 1e-9 * np.abs(x).max(), name
    kind, A = matrices()["elastic"]
    z = RNG(1).normal(size=(A.shape[0], 2)) + 1j * RNG(2).normal(size=(A.shape[0], 2))
    r = solve_linear(A, A @ z, "spd")
    assert np.abs(r.x - z).max() <= 1e-10 and r.report.numbers == "complex"
    with pytest.raises(ValueError, match="solver of its own"):
        LinearSolver(matrices()["flowing"][1], "general", "fgmres").adjoint(np.ones(A.shape[0]))


def test_s01_2_loads_that_are_zero():
    for kind, A in matrices().values():
        for method in ROUTES[kind]:
            if method in ("cg", "minres") and np.iscomplexobj(A):
                continue
            s = LinearSolver(A, kind, method, max_iterations=20000)
            r = s.solve(np.zeros((A.shape[0], 2)))
            assert r.report.status == "zero load" and r.report.ok and r.report.iterations == 0 and not r.x.any() and r.report.backward_error == 0.0
            if method in ("direct", "cg"):
                b = np.zeros((A.shape[0], 3))
                b[:, 1] = 1.0
                x = s.solve(b).x
                assert not x[:, [0, 2]].any() and np.abs(A @ x[:, 1] - 1.0).max() < 1e-4
    assert LinearSolver(np.zeros((3, 3)), "spd").solve(np.zeros(3)).report.ok                        # nothing asked, nothing wrong


# --------------------------------------------------------------------------------------------------- bodies that can move
def test_s01_3_bodies_that_can_move():
    m = perturb(rectangle(12, 8), 0.015, seed=2)
    p = ElasticProblem(m, isotropic_plane_strain(1.0, 0.3))
    K, N = p.K, rigid_modes(m.points, 2)
    balanced = p.body_force(lambda X: np.stack([np.cos(2 * np.pi * X[:, 0]), 0 * X[:, 0]], axis=1))
    balanced -= N @ np.linalg.lstsq(N, balanced, rcond=None)[0]
    for kind in ("spd", "symmetric_indefinite", "general"):
        r = solve_linear(K, balanced, kind)
        assert r.report.status == "singular" and not r.report.ok and np.isnan(r.raw).all(), (kind, r.report)
        with pytest.raises(NotSolved, match="singular"):
            _ = r.x
    print("condition of a free body", solve_linear(K, balanced, "spd").report.condition)
    x = {}
    for method, more in (("direct", {}), ("cg", {"preconditioner": "jacobi"}), ("minres", {})):
        r = solve_linear(K, balanced, "spd", method, null=N, max_iterations=5000, tolerance=1e-11, **more)
        assert r.report.ok and r.report.null_space == 3, (method, r.report)
        assert np.abs(N.T @ r.x).max() <= 1e-10 * np.abs(r.x).max() * np.abs(N).sum(axis=0).max()
        x[method] = r.x
    exact = np.linalg.pinv(K.toarray(), rcond=1e-12) @ balanced
    for method, v in x.items():
        assert np.abs(v - exact).max() <= 1e-7 * np.abs(exact).max(), method
    push = p.body_force(np.array([1.0, 0.0]))
    r = solve_linear(K, push, "spd", null=N)
    assert r.report.status == "incompatible load" and "no solution" in r.report.reason
    with pytest.raises(NotSolved, match="incompatible"):
        _ = r.x
    with pytest.raises(ValueError, match="does not send"):
        LinearSolver(K, "spd", null=m.points.reshape(-1, 1))
    with pytest.raises(ValueError, match="depend on each other"):
        LinearSolver(K, "spd", null=np.hstack([N, N[:, :1]]))
    with pytest.raises(ValueError, match="symmetric and Hermitian"):
        LinearSolver(K, "general", null=N)
    # a chain with one spring missing, and one with a spring of 1e-17
    A = np.diag([2.0, 2.0, 2.0, 1.0]) - np.diag([1.0, 0.0, 1.0], 1) - np.diag([1.0, 0.0, 1.0], -1)
    A[2, 2] = 1.0
    assert solve_linear(A, np.array([0.0, 0, 1, -1]), "spd").report.status == "singular"
    A[2, 2] += 1e-17
    assert solve_linear(A, np.array([0.0, 0, 1, -1]), "spd").report.status == "singular"
    A[2, 2] = 1.0 + 1e-6
    assert solve_linear(A, np.array([0.0, 0, 1, -1]), "spd").report.ok


# -------------------------------------------------------------------------------------------------------------- the scale
def test_s01_4_units_and_scales():
    for name in ("elastic", "mixed", "damped", "flowing"):
        kind, A = matrices()[name]
        x, b = known(A, 1, 7)
        for factor in (1e-12, 1e12):
            r = solve_linear(factor * A, factor * b, kind)
            assert np.abs(r.x - x).max() <= 1e-9 * np.abs(x).max(), (name, factor)
        d = 10.0 ** RNG(8).uniform(-6, 6, A.shape[0])
        e = d if kind != "general" else 10.0 ** RNG(9).uniform(-6, 6, A.shape[0])
        S = sp.csr_matrix(sp.diags(d) @ A @ sp.diags(e))                                   # other units for every unknown
        if kind != "general":
            T = S.conj().T if kind != "complex_symmetric" else S.T
            S = sp.csr_matrix(0.5 * (S + T))
        r = solve_linear(S, d[:, None] * b, kind)
        far = np.abs(e[:, None] * r.x - x).max() / np.abs(x).max()
        print(f"{name}: twelve decades of units, error {far:.1e}, condition of the scaled matrix {r.report.condition:.1e}, plain "
              f"{solve_linear(A, b, kind).report.condition:.1e}")
        assert r.report.ok and far <= 1e-8, (name, far)
        E, r1, c1 = equilibrated(S, kind != "general")
        top = np.asarray(abs(E).max(axis=1).todense()).ravel(), np.asarray(abs(E).max(axis=0).todense()).ravel()
        assert min(t.min() for t in top) >= 0.35 and max(t.max() for t in top) <= 2.9
        assert np.array_equal(np.log2(r1), np.round(np.log2(r1)))                                  # powers of two: nothing is rounded
        assert abs(sp.csr_matrix(sp.diags(r1) @ S @ sp.diags(c1)) - E).max() == 0.0


# ----------------------------------------------------------------------------------------------------- what is not accepted
def test_s01_5_wrong_classes_and_methods():
    K, S, C, F = (matrices()[n][1] for n in ("elastic", "vibrating", "damped", "flowing"))
    b = np.ones(K.shape[0])
    for A, kind in ((F, "spd"), (F, "symmetric_indefinite"), (F, "complex_symmetric"), (C, "spd"), (C, "symmetric_indefinite")):
        with pytest.raises(ValueError, match="differs from its"):
            LinearSolver(A, kind)
        with pytest.raises(ValueError, match="differs from its"):
            LinearSolver(spla.aslinearoperator(A), kind, "fgmres")
    H = matrices()["periodic"][1]
    with pytest.raises(ValueError, match="differs from its transpose"):
        LinearSolver(H, "complex_symmetric")
    assert LinearSolver(spla.aslinearoperator(H), "spd", "fgmres").complex
    for method in ("direct", "cg"):
        r = solve_linear(S, b, "spd", method, preconditioner=None, max_iterations=5000)
        assert r.report.status == "not definite", (method, r.report)
        with pytest.raises(NotSolved, match="not definite"):
            _ = r.x
    for kind, method in (("symmetric_indefinite", "cg"), ("general", "cg"), ("general", "minres"), ("complex_symmetric", "minres"), ("spd", "bicgstab")):
        with pytest.raises(ValueError, match="does not fit a matrix of the class"):
            LinearSolver(K, kind, method)
    with pytest.raises(ValueError, match="positive definite preconditioner"):
        LinearSolver(S, "symmetric_indefinite", "minres", preconditioner=factorised_solver(S, "ilu", 1e-2))
    with pytest.raises(ValueError, match="positive definite preconditioner"):
        LinearSolver(K, "spd", "cg", preconditioner=lambda r: -r)
    with pytest.raises(ValueError, match="no entries to eliminate"):
        LinearSolver(spla.aslinearoperator(K), "spd", "direct")
    with pytest.raises(ValueError, match="does not show its diagonal"):
        LinearSolver(spla.aslinearoperator(K), "spd", "cg", preconditioner="jacobi")
    for bad, words in ((dict(kind="positive"), "kind of a matrix"), (dict(kind="spd", tolerance=0.0), "tolerance"), (dict(kind="spd", method="cg", preconditioner="ssor"), "jacobi")):
        with pytest.raises(ValueError, match=words):
            LinearSolver(K, **bad)
    with pytest.raises(ValueError, match="square"):
        LinearSolver(K[:, :5], "general")
    broken = K.copy()
    broken.data[3] = np.nan
    with pytest.raises(ValueError, match="NaN"):
        LinearSolver(broken, "general")
    with pytest.raises(ValueError, match="NaN"):
        LinearSolver(K, "spd").solve(np.full(K.shape[0], np.inf))


def test_s01_6_definite_or_not():
    """The answer of the pivots against the eigenvalues; the block matrix of L2c, which the old path solves in silence."""
    rng, seen = RNG(6), {True: 0, False: 0}
    for i in range(300):
        n = int(rng.integers(2, 25))
        Q = np.linalg.qr(rng.normal(size=(n, n)) + (1j * rng.normal(size=(n, n)) if i % 3 == 0 else 0))[0]
        w = 10.0 ** rng.uniform(-3, 3, n)
        if i % 2:
            w[: int(rng.integers(1, n + 1))] *= -1
        A = Q @ np.diag(w) @ Q.conj().T
        A = 0.5 * (A + A.conj().T)
        want = bool(np.linalg.eigvalsh(A)[0] > 0)
        r = solve_linear(A, np.ones(n), "spd").report
        assert (r.status == "converged") is want and (want or r.status == "not definite"), (i, r.status, r.reason, np.linalg.eigvalsh(A)[:2])
        seen[want] += 1
        if i % 3:
            assert bool(symmetric_pivots(A).min() > 0) is want
    assert min(seen.values()) > 100, seen
    A, B = np.diag([4.0, 3.0, 5.0, 2.0]), np.array([[1.0, 0, 2, 1], [0, 1, 1, 0]])
    block = np.block([[A, B.T], [B, np.zeros((2, 2))]])
    r = solve_linear(block, np.arange(1.0, 7.0), "spd")
    assert r.report.status == "not definite" and solve_linear(block, np.arange(1.0, 7.0), "symmetric_indefinite").report.ok
    swap = np.array([[0.0, 1.0], [1.0, 0.0]])
    assert solve_linear(swap, np.ones(2), "spd").report.status == "not definite" and np.allclose(solve_linear(swap, [1.0, 2.0], "symmetric_indefinite").x, [2, 1])


# ------------------------------------------------------------------------------------------------------- no false success
class Spoiled:
    """A factor whose answers are off by a relative ``size``."""

    def __init__(self, lu, size):
        self.lu, self.size, self.L, self.U, self.calls = lu, size, lu.L, lu.U, 0

    def solve(self, b, trans="N"):
        self.calls += 1
        x = self.lu.solve(b, trans)
        return x * (1 + self.size * RNG(self.calls).normal(size=x.shape))


def test_s01_7_no_false_success():
    kind, A = matrices()["elastic"]
    x, b = known(A, 1, 3)
    s = LinearSolver(A, kind)
    s._lu = Spoiled(s._lu, 1e-5)                                                     # repaired by a few corrections
    r = s.solve(b)
    assert r.report.ok and r.report.iterations >= 1 and r.report.backward_error <= 1e-10 and np.abs(r.x - x).max() < 1e-6
    s._lu.size = 0.7                                                                 # beyond repair
    r = s.solve(b)
    assert r.report.status == "inaccurate" and "wanted was 1e-10" in r.report.reason
    with pytest.raises(NotSolved):
        _ = r.x
    # an operator whose products are off by 1e-5 of themselves
    noise = RNG(1)
    wrong = spla.LinearOperator(A.shape, matvec=lambda v: (A @ v.reshape(-1)) * (1 + 1e-5 * noise.normal(size=A.shape[0])), dtype=float)
    with pytest.raises(ValueError, match="differs"):
        LinearSolver(wrong, "spd", "fgmres")
    s = LinearSolver(wrong, "general", "fgmres", tolerance=1e-12, max_iterations=400)
    r = s.solve(b[:, 0])
    assert not r.report.ok and r.report.status == "max_iterations" and "backward error" in r.report.reason
    for method in ("cg", "minres", "fgmres"):
        r = solve_linear(A, b, kind, method, max_iterations=5)
        assert r.report.status == "max_iterations" and not r.report.ok and r.report.iterations <= 6, (method, r.report)
        with pytest.raises(NotSolved, match="max_iterations"):
            _ = r.x
        assert np.isfinite(r.raw).all()
    big = solve_linear(A, b, kind, "fgmres", preconditioner=lambda v: v * 1e308, max_iterations=5)
    assert big.report.status == "not_finite" and not big.report.ok


def test_s01_8_five_reports_as_one():
    K, S = matrices()["elastic"][1], matrices()["mixed"][1]
    x, b = known(K, 1, 4)
    b = b[:, 0]
    k = krylov_solve(K, b, "cg", "spd", sp.diags(1 / K.diagonal()), 1e-9)
    y, it = conjugate_gradients(K, b, lambda r: r / K.diagonal()[:, None], 1e-9, 5000)
    f = Factorization(K, "spd")
    z = f.solve(b)
    mx, free = _mixed()
    op = SaddleOperator(mx["A"], mx["B"], mx["C"])
    sad = saddle_solve(op, mx["f"], mx["g"], S_hat=mx["S"], rtol=1e-9)
    sb = np.concatenate([mx["f"], mx["g"]])
    rows = {"krylov": (common_report(k, K, b, kind="spd"), K, b, k.x), "multigrid": (common_report(it, K, b, y, "spd"), K, b, y),
            "factor": (common_report(f, K, b, z), K, b, z), "old report": (common_report(solve_report(K, z, b), K, b, z), K, b, z),
            "saddle": (common_report(sad, op.matrix(), sb, kind="symmetric_indefinite"), op.matrix(), sb, np.concatenate([sad.u, sad.p]))}
    for name, (r, A, rhs, v) in rows.items():
        res = rhs - A @ v
        eta = np.abs(res).max() / (abs(A).sum(axis=1).max() * np.abs(v).max() + np.abs(rhs).max())
        print(name, r.method, r.status, r.iterations, r.preconditioner, f"{r.backward_error:.1e}")
        assert r.ok and r.backward_error == pytest.approx(eta, rel=1e-12) and r.n == A.shape[0]
        assert r.residual == pytest.approx(np.linalg.norm(res) / np.linalg.norm(rhs), rel=1e-12)
    assert rows["krylov"][0].iterations == k.iterations and rows["multigrid"][0].iterations == it.iterations and rows["saddle"][0].preconditioner == "diagonal"
    assert rows["factor"][0].method.startswith("direct") and rows["factor"][0].kind == "spd" and rows["old report"][0].condition > 1
    poor = krylov_solve(K, b, "cg", "spd", None, 1e-9, maxiter=3)
    assert common_report(poor, K, b, kind="spd").status == "max_iterations"
    assert common_report(solve_report(K, 1.01 * z, b), K, b, 1.01 * z).status == "inaccurate"
    with pytest.raises(TypeError, match="no common report"):
        common_report(object(), K, b, z)
    with pytest.raises(ValueError, match="give x"):
        common_report(it, K, b)
    assert S.shape[0] == op.shape[0]


@functools.cache
def _mixed():
    m = rectangle(6, 6, element="Q9")
    mx = MixedKG(m, 1.0, 5000.0)
    free = np.setdiff1d(mx.disp.active, m.dofs(m.boundary_nodes()))
    r = RNG(2)
    f = r.normal(size=len(free))
    B = sp.csr_matrix(mx.B[:, free])
    return {"A": sp.csr_matrix(mx.A[free][:, free]), "B": B, "C": sp.csr_matrix(mx.M / 5000.0), "S": sp.csr_matrix(mx.M * (1 + 1 / 5000.0)),
            "f": f, "g": B @ r.normal(size=len(free))}, free


def test_s01_9_reports_reach_the_user():
    m = rectangle(16, 8, 2.0, 1.0)
    part = ElasticModel(m, Elastic(200e3, 0.3)).fix("left").force("right", [0.0, -10.0]).force("top", [5.0, 0.0], case="other")
    s = static_solution(part)
    r = s.info["solve"]
    assert r.ok and r.method == "direct" and r.kind == "spd" and r.cases == 2 and r.backward_error <= 1e-15 and r.condition > 1e2
    it = static_solution(part, "cg")
    assert it.info["solve"].method == "cg" and np.abs(it.U - s.U).max() <= 1e-5 * np.abs(s.U).max()
    sol = part.solve()
    assert np.abs(sol.U - s.U).max() <= 1e-10 * np.abs(s.U).max()
    assert sol.info["solve"].ok and sol.info["solve"].backward_error <= 1e-13 and sol.info["solve"].method.startswith("direct")
    assert part.solve("iterative").info["solve"].preconditioner == "multigrid"


# --------------------------------------------------------------------------------------------------------- flexible GMRES
@pytest.mark.parametrize("numbers", ["real", "complex"])
def test_s02_1_smallest_residual(numbers):
    """The residual after j steps is the smallest of the space {b, A b, …}: against dense least squares, and against SciPy."""
    rng = RNG(11)
    n = 40
    A = rng.normal(size=(n, n)) + 8 * np.eye(n)
    b = rng.normal(size=n)
    if numbers == "complex":
        A, b = A + 1j * rng.normal(size=(n, n)), b + 1j * rng.normal(size=n)
    x, status, its, again, history = flexible_gmres(A, b, None, 1e-13, n, 200)
    assert status == "converged" and np.linalg.norm(A @ x - b) <= 1e-12 * np.linalg.norm(b)
    V = np.zeros((n, n), A.dtype)
    V[:, 0] = b / np.linalg.norm(b)
    for j in range(1, 12):                                                               # an orthonormal basis, made densely
        w = A @ V[:, j - 1]
        V[:, j] = w
        V[:, : j + 1] = np.linalg.qr(V[:, : j + 1])[0]
        best = np.linalg.norm(b - A @ V[:, :j] @ np.linalg.lstsq(A @ V[:, :j], b, rcond=None)[0]) / np.linalg.norm(b)
        assert history[j] == pytest.approx(best, rel=1e-9), j
    seen = []
    spla.gmres(A, b, rtol=1e-13, atol=0.0, restart=n, callback=lambda r: seen.append(float(r)), callback_type="pr_norm")
    k = min(len(seen), its, 25)
    assert np.allclose(np.array(seen[:k]), np.array(history[1:k + 1]), rtol=1e-6, atol=1e-12)


def test_s02_2_a_preconditioner_that_changes():
    """An iteration as the preconditioner is another matrix in every step: the flexible method does not mind, the plain one is
    fooled by its own estimate."""
    A = matrices()["flowing"][1]
    x, b = known(A, 1, 1)
    b = b[:, 0]

    count = [0]

    def changing(v):
        count[0] += 1
        steps = 3 + 5 * (count[0] % 4)                                                     # 3, 8, 13 or 18 steps of GMRES
        return flexible_gmres(A, v, lambda r: r / A.diagonal(), 1e-14, steps, steps)[0]
    y, status, its, again, history = flexible_gmres(A, b, changing, 1e-10, 40, 400)
    true = np.linalg.norm(b - A @ y) / np.linalg.norm(b)
    print("flexible", status, its, f"{true:.1e}")
    assert status == "converged" and true <= 1e-10 and abs(history[-1] - true) <= 1e-12
    count[0], told = 0, []
    z, info = spla.gmres(A, b, rtol=1e-10, atol=0.0, restart=its, maxiter=1, M=spla.LinearOperator(A.shape, matvec=changing), callback=lambda r: told.append(float(r)), callback_type="pr_norm")
    plain = np.linalg.norm(b - A @ z) / np.linalg.norm(b)
    print("plain", info, f"told {told[-1]:.1e}, true {plain:.1e}")
    assert plain > 100 * true


def test_s02_3_restarts_memory_and_standstill():
    kind, A = matrices()["damped"]
    n = A.shape[0]
    _, b = known(A, 1, 2)
    M = factorised_solver_of(A)
    short, long = (solve_linear(A, b, kind, "fgmres", preconditioner=M, restart=m).report for m in (4, 60))
    print("restart 4:", short.iterations, short.restarts, "restart 60:", long.iterations, long.restarts)
    assert short.ok and long.ok and short.restarts > long.restarts and short.iterations >= long.iterations
    assert short.work_bytes == 2 * 5 * n * 16 and long.work_bytes == 2 * 61 * n * 16 and len(short.history) >= short.iterations
    s = LinearSolver(A, kind, "fgmres", restart=200, memory=2 * 21 * n * 16)
    assert s.restart == 20 and s.solve(b).report.work_bytes <= 2 * 21 * n * 16
    # the shift of a circle: nothing happens before step n
    k = 30
    P = sp.csr_matrix(np.roll(np.eye(k), 1, axis=0))
    e = np.zeros(k)
    e[0] = 1.0
    r = solve_linear(P, e, "general", "fgmres", restart=10)
    assert r.report.status == "max_iterations" and "stagnated" in r.report.reason and r.report.iterations <= 10
    r = solve_linear(P, e, "general", "fgmres", restart=k)
    assert r.report.ok and np.array_equal(np.round(r.x, 12), np.roll(e, -1))
    z = solve_linear(sp.diags([1.0, 1.0, 0.0]), np.array([1.0, 1.0, 1.0]), "general", "fgmres").report
    assert not z.ok and z.status in ("breakdown", "max_iterations"), z


def test_s02_4_which_method(monkeypatch):
    first = {"spd": "cg", "symmetric_indefinite": "minres", "complex_symmetric": "fgmres", "general": "fgmres"}
    of = {"spd": "elastic", "symmetric_indefinite": "vibrating", "complex_symmetric": "damped", "general": "flowing"}
    for kind in CLASSES:
        A = matrices()[of[kind]][1]
        assert LinearSolver(A, kind).method == "direct"
        assert LinearSolver(spla.aslinearoperator(A), kind).method == first[kind] == ROUTES[kind][1]
    monkeypatch.setattr(ls, "DIRECT_MAX", 10)
    for kind in CLASSES:
        assert LinearSolver(matrices()[of[kind]][1], kind).method == first[kind]
    assert LinearSolver(matrices()["periodic"][1], "spd", "fgmres").method == "fgmres"


# --------------------------------------------------------------------------------------------- what the numbers are used for
def test_s02_5_quantity_of_interest():
    """Tip displacement, mean temperature, largest pressure, amplitude: iterations against elimination."""
    rows = []
    K, _, m, keep = elastic(12)
    tip = np.flatnonzero(keep == 2 * int(np.argmin(np.linalg.norm(m.points - [2.0, 1.0], axis=1))) + 1)[0]
    f = np.zeros(len(keep))
    f[tip] = -1.0
    for method, more in (("cg", {"preconditioner": "jacobi"}), ("minres", {"preconditioner": "jacobi"}), ("fgmres", {"preconditioner": factorised_solver_of(K)})):
        a, b = (solve_linear(K, f, "spd", *w, max_iterations=20000, **o).x[tip] for w, o in ((("direct",), {}), ((method,), {**more, "tolerance": 1e-10})))
        rows.append(("tip", method, abs(b / a - 1)))
    q = rectangle(24, 24)
    h = HeatProblem(q)
    inner = np.setdiff1d(np.arange(h.ndof), q.boundary_nodes())
    A, load = h.K[inner][:, inner].tocsr(), h.body_force([1.0])[inner]
    a, b = (solve_linear(A, load, "spd", *w).x.mean() for w in (("direct",), ("cg", )))
    rows.append(("mean temperature", "cg", abs(b / a - 1)))
    mx, free = _mixed()
    S = matrices()["mixed"][1]
    rhs = np.concatenate([mx["f"], mx["g"]])
    P = block_diagonal_preconditioner(mx["A"], mx["S"], len(free), mx["B"].shape[0])
    a = solve_linear(S, rhs, "symmetric_indefinite").x
    r = solve_linear(S, rhs, "symmetric_indefinite", "minres", preconditioner=P, tolerance=1e-10)
    n = len(free)
    rows.append(("pressure", "minres", np.abs(r.x[n:] - a[n:]).max() / np.abs(a[n:]).max()))
    assert r.report.iterations < 80 and r.report.preconditioner
    for name in ("damped", "flowing", "vibrating"):
        kind, A = matrices()[name]
        b = np.ones(A.shape[0])
        a = solve_linear(A, b, kind).x
        c = solve_linear(A, b, kind, "fgmres", preconditioner=factorised_solver_of(A), tolerance=1e-10).x
        rows.append((name, "fgmres", np.abs(c - a).max() / np.abs(a).max()))
    print(*(f"{q:18s} {m:7s} {e:.1e}" for q, m, e in rows), sep="\n")
    assert max(e for *_, e in rows) <= 1e-6, rows


def test_s02_6_iterations_and_size():
    """Conjugate gradients on a heat problem: with the diagonal the number grows like the cells along a side, with multigrid it
    hardly grows."""
    rows = []
    for n in (16, 32, 64):
        q = rectangle(n, n)
        h = HeatProblem(q)
        inner = np.setdiff1d(np.arange(h.ndof), q.boundary_nodes())
        A, load = sp.csr_matrix(h.K[inner][:, inner]), h.body_force([1.0])[inner]
        M = SmoothedAggregation(A, np.ones((len(inner), 1)), 1, points=q.points[inner])
        rows.append([solve_linear(A, load, "spd", "cg", preconditioner=p, tolerance=1e-9).report.iterations for p in ("jacobi", M)])
    rows = np.array(rows)
    print("cells 16, 32, 64: jacobi", rows[:, 0].tolist(), "multigrid", rows[:, 1].tolist())
    assert rows[2, 0] / rows[0, 0] > 2.5 and rows[2, 1] / rows[0, 1] < 1.6 and rows[2, 1] < 0.4 * rows[2, 0]


def test_s02_6b_with_more_than_one_level():
    """Written after the first run: up to 64 cells multigrid has one level, which is a direct solution, so the check above says
    nothing about it. Here every size has at least two."""
    rows = []
    for n in (96, 192, 384):
        q = rectangle(n, n)
        h = HeatProblem(q)
        inner = np.setdiff1d(np.arange(h.ndof), q.boundary_nodes())
        A, load = sp.csr_matrix(h.K[inner][:, inner]), h.body_force([1.0])[inner]
        M = SmoothedAggregation(A, np.ones((len(inner), 1)), 1, points=q.points[inner])
        assert len(M.sizes) >= 2, (n, M.sizes)
        rows.append([solve_linear(A, load, "spd", "cg", preconditioner=p, tolerance=1e-9).report.iterations for p in ("jacobi", M)])
    rows = np.array(rows)
    print("cells 96, 192, 384: jacobi", rows[:, 0].tolist(), "multigrid", rows[:, 1].tolist())
    assert rows[2, 0] / rows[0, 0] > 2.5 and rows[2, 1] / rows[0, 1] < 1.6 and rows[2, 1] < 0.1 * rows[2, 0]
