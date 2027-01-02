"""Linear solves of the general mesh: solver eligibility by matrix structure, factor reuse, conditioning.

* ``"spd"``: :class:`toporlogy.solvers.direct.DirectSolver` (PARDISO when loadable, else SuperLU in symmetric mode
  with diagonal pivots — valid for SPD matrices only);
* ``"symmetric_indefinite"`` / ``"general"``: SciPy SuperLU with threshold partial pivoting (saddle-point systems of
  the mixed u-p formulation); never the SPD path;
* :func:`jacobi_pcg`: Jacobi-preconditioned conjugate gradients, refused for anything but ``"spd"``.

A :class:`Factorization` is bound to one matrix; solving many right-hand sides reuses it, and a different matrix
needs a new object (no silent reuse of a stale factor). Every solve is checked with
:func:`toporlogy.fem.elastic.checked_residual` (the residual / backward-error rule of the grid physics).

Large systems (``docs/foundations/prereg/SE2_mesh_factorization.md``): with the elimination order of the mesh
(``order``, a :class:`~toporlogy.solvers.ordering.MeshOrder`, and the global numbers ``unknowns`` of the rows) a system
of at least ``min_size`` unknowns goes through dense blocks of a geometric nested dissection. The method follows from
the matrix, not from the declared structure alone: symmetric values are tried with Cholesky; a matrix that is not
positive definite (nor declared so) is factorised as L D Lᵀ, which also counts its negative eigenvalues; values that
are not symmetric are factorised as L U and are never symmetrised. The solution must reach a backward error of
:data:`ORDERED_TOL`, after at most two corrections; if it does not, or a pivot block is singular, SuperLU with full row
pivoting takes over. Each step down is recorded with its reason in ``report``
(:class:`~toporlogy.solvers.diagnostics.FactorReport`). A ``"spd"`` system stays with PARDISO where that is loaded.

A matrix declared ``"spd"`` that has a negative pivot is refused on every path (ValueError): such a stiffness comes
from a wrong model (a cell inside out, a load beyond the buckling load), and its solution is no equilibrium anybody
asked for. Pivots of the size of rounding errors are left to the check of the residual, which names the mechanism.

A matrix that is declared symmetric is checked to be so on every path, since the solvers of such a system read one
triangle only (:func:`asymmetry_probe`, ``docs/foundations/prereg/SE9_pardiso.md``). Sums and products of sparse
matrices do not store an entry that cancels to zero, and its mirror may have kept a rounding error; such a place counts
as a zero and not as a matrix of another structure.
"""
from __future__ import annotations

import sys
import time
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg.blas import dasum

from toporlogy.fem.elastic import checked_residual, matrix_norm1
from toporlogy.fem.mechanisms import SolveResidualError
from toporlogy.references import cite
from toporlogy.solvers import pardiso
from toporlogy.solvers.diagnostics import SYMMETRY_TOL, FactorReport
from toporlogy.solvers.direct import DirectSolver
from toporlogy.solvers.ordering import MeshOrder
from toporlogy.solvers.supernodal import (CholeskyPivotError, PivotError, SupernodalCholesky, SupernodalLDL,
                                          SupernodalLU)

__all__ = ["STRUCTURES", "ORDER_MIN", "ORDERED_TOL", "PROBE_TOL", "SOLVERS", "asymmetry_probe", "smallest_ordered",
           "Factorization", "jacobi_pcg", "condition_1norm", "jacobi_scaled"]

STRUCTURES = ("spd", "symmetric_indefinite", "general")
ORDER_MIN = 2000
"""Systems with fewer unknowns keep the solver of their structure (bit for bit as before) unless ``min_size`` says
otherwise: below about this size the dense blocks gain nothing over SuperLU."""
ORDERED_TOL = 1e-13
"""Largest normwise backward error ‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞) accepted from the supernodal factorisations."""
PROBE_TOL = 1e-13
"""Largest :func:`asymmetry_probe` of a matrix that is taken for symmetric."""
_PIVOT = 100.0 * float(np.finfo(float).eps)
"""Times the number of unknowns: the size a pivot of a singular matrix can have by rounding, over the largest."""
SOLVERS = ("auto", "dissection", "own")
"""Choices of the mesh problems: the nested dissection from :data:`ORDER_MIN` unknowns, always, never."""


def smallest_ordered(solver: str) -> int:
    """``min_size`` of :class:`Factorization` for a choice of :data:`SOLVERS`."""
    if solver not in SOLVERS:
        raise ValueError(f"solver: {' | '.join(SOLVERS)}, got {solver!r}")
    return {"auto": ORDER_MIN, "dissection": 1, "own": sys.maxsize}[solver]


def asymmetry_probe(A: sp.csr_matrix) -> float:
    """|v·(A w) − w·(A v)| over the sum of all |a_ij|, for two fixed random vectors: zero up to rounding when A is
    symmetric. One entry that differs from its mirror by d shows as about d over that sum. Costs three passes over the
    entries and no copy of the matrix."""
    rng = np.random.default_rng(20261224)
    v, w = (rng.uniform(0.5, 1.5, A.shape[0]) * rng.choice((-1.0, 1.0), A.shape[0]) for _ in range(2))
    size = float(dasum(A.data)) if A.nnz else 0.0
    return abs(float(v @ (A @ w)) - float(w @ (A @ v))) / size if size > 0.0 else 0.0


def _with_mirrors(A: sp.csr_matrix) -> sp.csr_matrix:
    """A with a stored zero wherever only the mirror of an entry is stored."""
    i, j = np.repeat(np.arange(A.shape[0], dtype=A.indices.dtype), np.diff(A.indptr)), A.indices
    both = (np.concatenate([i, j]), np.concatenate([j, i]))
    B = sp.csr_matrix((np.concatenate([A.data, np.zeros(A.nnz)]), both), shape=A.shape)
    B.sort_indices()
    return B


class Factorization:
    """Direct factorisation of a square sparse matrix A (full storage) of a declared structure.

    ``order``, ``unknowns``, ``min_size``: the path for large systems of a mesh (module notes)."""

    def __init__(self, A: sp.spmatrix, structure: str = "spd", solver: Any = None, order: MeshOrder | None = None,
                 unknowns: np.ndarray | None = None, min_size: int = ORDER_MIN) -> None:
        if structure not in STRUCTURES:
            raise ValueError(f"structure: {' | '.join(STRUCTURES)}, got {structure!r}")
        A = sp.csr_matrix(A)
        if A.shape[0] != A.shape[1]:
            raise ValueError("square matrix required")
        self.structure = structure
        self.A = A
        self.n = A.shape[0]
        self.n_solves = 0
        self.solver: Any = None
        self._ordered = (order is not None and solver is None and self.n >= max(1, min_size)
                         and not (structure == "spd" and pardiso.load() is not None))
        if self._ordered:
            assert order is not None
            self._factor_ordered(order, np.arange(self.n) if unknowns is None else unknowns)
            return
        t0 = time.perf_counter()
        if structure != "general":
            off = asymmetry_probe(A)
            if not off <= PROBE_TOL:
                raise ValueError(f"the matrix is declared {structure!r} but it is not symmetric: v.(A w) and w.(A v) "
                                 f"differ by {off:.1e} of the sum of its entries")
        self._upper = sp.triu(A, format="csr")
        if structure == "spd":
            self.solver = solver if solver is not None else DirectSolver()
            self.solver.factor(self._upper)
            self.method = getattr(self.solver, "name", "direct")
            if isinstance(self.solver, DirectSolver):
                self._definite(self.solver.lowest_pivot())
        else:
            if solver is not None:
                raise ValueError("a custom solver is accepted for the SPD path only")
            self.solver = spla.splu(A.tocsc(), permc_spec="COLAMD")
            self.method = "splu-pivoting"
        self._norm1 = matrix_norm1(self._upper) if structure != "general" else float(abs(A).sum(axis=0).max())
        self.report = FactorReport(self.n, int(A.nnz), "direct" if structure == "spd" else "superlu", "own",
                                   factor_s=time.perf_counter() - t0)

    def _definite(self, lowest: float, count: int = 0) -> None:
        if lowest < -_PIVOT * self.n:
            many = f"{count} negative eigenvalue(s)" if count else "it has a negative eigenvalue"
            raise ValueError(f"the matrix is declared 'spd' but it is not positive definite: {many}, lowest pivot "
                             f"{lowest:.1e} of its diagonal; declare 'symmetric_indefinite' if that is meant")

    # ------------------------------------------------------------------ large systems of a mesh
    def _factor_ordered(self, order: MeshOrder, unknowns: np.ndarray) -> None:
        if not self.A.has_sorted_indices:
            self.A = self.A.sorted_indices()
        A = self.A
        t0 = time.perf_counter()
        before = order.n_analyses
        p = order.pattern(A, unknowns)
        if not p.symmetric and self.structure != "general":
            A = self.A = _with_mirrors(A)
            p = order.pattern(A, unknowns)
        rep = self.report = FactorReport(self.n, int(A.nnz), "", "nested dissection", asymmetry=p.asymmetry(A.data),
                                         reused=order.n_analyses == before)
        assert rep.asymmetry is not None
        symmetric = rep.asymmetry <= SYMMETRY_TOL
        if self.structure != "general" and not symmetric:
            raise ValueError(f"the matrix is declared {self.structure!r} but the largest |A - A^T| is "
                             f"{rep.asymmetry:.1e} of the largest entry")
        size = np.abs(A.data)
        rows = np.add.reduceat(size, A.indptr[:-1][np.diff(A.indptr) > 0]) if A.nnz else np.zeros(1)
        self._norms = (float(rows.max()), float(np.bincount(A.indices, weights=size).max(initial=0.0)))   # A and Aᵀ
        del size
        if not p.symmetric:
            self._to_superlu("the pattern of the matrix is not symmetric", t0)
            return
        U = p.upper_triangle(A.data)
        if p.analysis is None:
            p.analysis = SupernodalCholesky(p.order, p.blocks)
            p.analysis._values(U)                              # the symbolic analysis only
        t1 = time.perf_counter()
        rep.analysis_s = 0.0 if rep.reused else t1 - t0
        half = 1
        try:
            if symmetric:
                try:
                    self.solver = SupernodalCholesky(p.order, p.blocks)
                    self.solver.share(p.analysis)
                    self.solver.factor(U)
                    rep.method, rep.negative = "cholesky", 0
                except CholeskyPivotError:
                    self.solver = SupernodalLDL(p.order, p.blocks)
                    self.solver.share(p.analysis)
                    self.solver.factor(U)
                    if self.structure == "spd":
                        self._definite(self.solver.lowest / float(np.abs(A.diagonal()).max(initial=0.0) or 1.0),
                                       self.solver.negative)
                    rep.method, rep.negative = "ldl", self.solver.negative
                    rep.reason = f"not positive definite: {self.solver.negative} negative eigenvalue(s)"
            else:
                half = 2
                rep.reason = f"not symmetric: |A - A^T| up to {rep.asymmetry:.1e} of the largest entry"
                self.solver = SupernodalLU(p.order, p.blocks)
                self.solver.share(p.analysis)
                self.solver.factor(U, A.data[p.mirror[p.upper]])
                rep.method = "lu"
        except PivotError as e:
            self._to_superlu(f"{rep.reason + '; ' if rep.reason else ''}{e}", t1)
            return
        self.method = f"supernodal-{rep.method}"
        self._pivot_ratio(self.solver.pivots())
        if rep.method == "cholesky" and rep.pivot_ratio:
            rep.condition_lower = 1.0 / rep.pivot_ratio
        rep.factor_nnz = half * int(p.analysis.factor_nnz)
        rep.fill = rep.factor_nnz / max(1, half * U.nnz)
        rep.factor_s = time.perf_counter() - t1

    def _pivot_ratio(self, d: np.ndarray) -> None:
        top = float(d.max(initial=0.0))
        self.report.pivot_ratio = float(d.min(initial=top)) / top if top > 0.0 else 0.0

    def _to_superlu(self, reason: str, t0: float) -> None:
        """The last resort: SuperLU with full row pivoting (raises RuntimeError for a singular matrix)."""
        rep = self.report
        rep.reason = reason
        self.solver = spla.splu(self.A.tocsc(), permc_spec="COLAMD")
        self.method, rep.method, rep.order = "splu-pivoting", "superlu", "own"
        rep.negative, rep.condition_lower = None, None
        self._pivot_ratio(np.abs(self.solver.U.diagonal()))
        rep.factor_nnz = int(self.solver.L.nnz + self.solver.U.nnz)
        rep.fill = rep.factor_nnz / max(1, self.A.nnz)
        rep.factor_s += time.perf_counter() - t0

    def raw_solve(self, B: np.ndarray, transpose: bool = False) -> np.ndarray:
        """Back-substitution without a check, B (n,) or (n, k); ``transpose``: Aᵀ X = B."""
        B = np.ascontiguousarray(B, dtype=float)
        if transpose and self.structure == "general" and self.report.method not in ("cholesky", "ldl"):
            return np.asarray(self.solver.solve(B, transpose=True) if self.report.method == "lu"
                              else self.solver.solve(B, trans="T")).reshape(B.shape)
        return np.asarray(self.solver.solve(B)).reshape(B.shape)

    def _solve_ordered(self, Bm: np.ndarray, transpose: bool) -> np.ndarray:
        A = self.A.T if transpose else self.A
        nb = np.abs(Bm).max(axis=0, initial=0.0)

        def error(X: np.ndarray) -> tuple[np.ndarray, float]:
            if not np.isfinite(X).all():
                return X, float("inf")
            R = Bm - A @ X
            den = self._norms[transpose] * np.abs(X).max(axis=0, initial=0.0) + nb
            r = np.abs(R).max(axis=0, initial=0.0)
            return R, float(np.max(np.divide(r, den, out=np.zeros_like(r), where=den > 0), initial=0.0))
        X = self.raw_solve(Bm, transpose)
        for refinement in range(3):
            R, eta = error(X)
            if eta <= ORDERED_TOL:
                self.report.refinements += refinement > 0
                return X
            if refinement < 2 and np.isfinite(eta):
                X = X + self.raw_solve(R, transpose)
        if self.report.method != "superlu":
            rep = self.report
            self._to_superlu(f"{rep.reason + '; ' if rep.reason else ''}backward error {eta:.1e} of the "
                             f"{rep.method} factorisation", time.perf_counter())
            return self._solve_ordered(Bm, transpose)
        raise SolveResidualError(f"the backward error of the solution is {eta:.1e} > {ORDERED_TOL:g} even with full "
                                 "pivoting: the matrix is numerically singular")

    @property
    def fill_nnz(self) -> int | None:
        """Stored entries of the factors, None for PARDISO."""
        if self._ordered:
            return self.report.factor_nnz
        if self.structure == "spd":
            return getattr(self.solver, "fill_nnz", None)
        return int(self.solver.L.nnz + self.solver.U.nnz)

    def solve(self, B: np.ndarray) -> np.ndarray:
        """X with A X = B, B (n,) or (n, k); residual-checked."""
        B = np.asarray(B, float)
        Bm = B.reshape(self.n, -1)
        top = np.abs(Bm).max(axis=0, initial=0.0)
        low = (top > 0.0) & (top < 1e-200)
        if low.any():
            # next to the smallest number a machine can write (the weight of a load case that does not count in a soft
            # maximum, say) digits are lost on the way, and the check would call the matrix singular
            size = np.where(low, top, 1.0)
            return np.asarray((self.solve(Bm / size) * size).reshape(B.shape))
        if self._ordered:
            self.n_solves += 1
            return self._solve_ordered(Bm, False).reshape(B.shape)
        X = np.asarray(self.solver.solve(np.ascontiguousarray(Bm))).reshape(Bm.shape)
        self.n_solves += 1
        if self.structure == "general":
            if not np.isfinite(X).all():
                raise SolveResidualError("the solution is not finite")
        else:
            checked_residual(self._upper, X, Bm, self._norm1)
        return X.reshape(B.shape)

    def solve_transpose(self, B: np.ndarray) -> np.ndarray:
        """X with Aᵀ X = B (the adjoint solve), B (n,) or (n, k). For the symmetric structures this is :meth:`solve`;
        for ``"general"`` the transposed SuperLU solve of the same factors, finiteness-checked."""
        if self.structure != "general":
            return self.solve(B)
        B = np.asarray(B, float)
        Bm = B.reshape(self.n, -1)
        if self._ordered:
            self.n_solves += 1
            return self._solve_ordered(Bm, True).reshape(B.shape)
        slv: Any = self.solver                            # SuperLU (the general path), not DirectSolver
        X = np.asarray(slv.solve(np.ascontiguousarray(Bm), trans="T")).reshape(Bm.shape)
        self.n_solves += 1
        if not np.isfinite(X).all():
            raise SolveResidualError("the solution is not finite")
        return X.reshape(B.shape)


def jacobi_pcg(A: sp.spmatrix, b: np.ndarray, structure: str = "spd", rtol: float = 1e-10,
        maxiter: int | None = None) -> tuple[np.ndarray, int, bool]:
    """Jacobi-preconditioned CG: (x, iterations, converged). Refused unless ``structure == "spd"``."""
    if structure != "spd":
        raise ValueError(f"PCG needs a symmetric positive definite matrix, the system is {structure!r}")
    A = sp.csr_matrix(A)
    d = A.diagonal()
    if (d <= 0).any():
        raise ValueError("PCG: a non-positive diagonal entry, the matrix is not SPD")
    M = sp.diags(1.0 / d)
    it = [0]

    def cb(_: np.ndarray) -> None:
        it[0] += 1
    x, info = spla.cg(A, b, rtol=rtol, maxiter=maxiter or 20 * A.shape[0], M=M, callback=cb)
    return x, it[0], info == 0


def jacobi_scaled(A: sp.spmatrix) -> tuple[sp.csr_matrix, np.ndarray]:
    """(S A S, s) with S = diag(s), s = 1 / sqrt(diag A) (symmetric Jacobi scaling)."""
    d = sp.csr_matrix(A).diagonal()
    if (d <= 0).any():
        raise ValueError("Jacobi scaling needs a positive diagonal")
    s = 1.0 / np.sqrt(d)
    S = sp.diags(s)
    return sp.csr_matrix(S @ A @ S), s


@cite("higham_tisseur_2000", note="the estimator inside SciPy")
def condition_1norm(A: sp.spmatrix, factor: Factorization | None = None) -> float:
    """Estimate of κ₁(A) = ‖A‖₁ ‖A⁻¹‖₁ (Higham–Tisseur block estimator, :func:`scipy.sparse.linalg.onenormest`)."""
    A = sp.csr_matrix(A)
    f = factor if factor is not None else Factorization(A, "general")
    n = A.shape[0]
    inv = spla.LinearOperator((n, n), matvec=lambda v: f.raw_solve(np.asarray(v, float)),
                              rmatvec=lambda v: f.raw_solve(np.asarray(v, float), transpose=True))
    return float(spla.onenormest(A) * spla.onenormest(inv))
