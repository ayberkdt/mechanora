"""One front for A x = b: what is known about A decides which solver may be used, and every solver answers with the same
report (``docs/foundations/SOLVER_CONTRACT.md``, ``docs/foundations/prereg/FD_S01_solvers.md``).

**Classes of matrices** (:data:`CLASSES`). ``spd``: symmetric, or Hermitian, and positive definite;
``symmetric_indefinite``: symmetric or Hermitian with any signs; ``complex_symmetric``: A = Aᵀ with complex entries, as
a structure with damping has; ``general``. What is declared is checked: symmetry on the entries (on two products when A
is an operator), definiteness by the pivots of the factor or by the curvature that the iteration meets.

**Methods** (:data:`ROUTES`). ``direct``: elimination without exchanges for ``spd``, with exchanges for the others.
``cg`` needs ``spd``, ``minres`` a real symmetric matrix and a positive definite preconditioner; ``fgmres``
(:func:`flexible_gmres`) takes everything, also a preconditioner that changes from call to call. ``auto``: direct for a
matrix with at most :data:`DIRECT_MAX` rows, otherwise the iterative method of the class.

**Scale.** For the elimination, rows and columns are scaled by square roots of their largest entries until all of
these are near one (:func:`equilibrated`), so that a system in other units is solved the same way.

**When a solution counts.** ``tolerance`` bounds the backward error η = ‖b − A x‖∞ / (‖A‖∞ ‖x‖∞ + ‖b‖∞) of the system
as it was given: x is the exact solution of a system whose numbers differ by that much. It is worked out from x at the
end, whatever the method believed. A direct solution that is not good enough is corrected (at most :data:`CORRECTIONS`
times), an iterative one is continued. A matrix whose condition is beyond the arithmetic is reported as singular even
when the residual is small: the residual of a body that can move is small, and its displacement is any number.

**No half answers.** :attr:`LinearSolution.x` raises :class:`NotSolved` unless the status is ``converged`` or ``zero
load``. The raw vector stays in ``raw``.

A small backward error is no statement about the error of x, which is about η times the condition number, and none about
the error of the mesh.
"""
from __future__ import annotations

import contextlib
import math
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.references import cite
from toporlogy.solvers.amg import IterationError, IterationReport, conjugate_gradients
from toporlogy.solvers.diagnostics import KrylovResult, SolveReport, krylov_solve, symmetric_factor

__all__ = ["CLASSES", "CORRECTIONS", "DIRECT_MAX", "DIRECT_TOL", "ITERATIVE_TOL", "ROUTES", "STATUSES",
           "LinearReport", "LinearSolution", "LinearSolver", "NotSolved", "common_report", "equilibrated",
           "flexible_gmres", "solve_linear"]

CLASSES = ("spd", "symmetric_indefinite", "complex_symmetric", "general")
ROUTES = {"spd": ("direct", "cg", "minres", "fgmres"), "symmetric_indefinite": ("direct", "minres", "fgmres"),
          "complex_symmetric": ("direct", "fgmres"), "general": ("direct", "fgmres")}
"""Class → methods that may be used; the second is the iterative one that ``auto`` takes."""
STATUSES = ("converged", "zero load", "max_iterations", "breakdown", "not_finite", "singular", "not definite",
            "incompatible load", "inaccurate")
DIRECT_TOL, ITERATIVE_TOL = 1e-10, 1e-8
DIRECT_MAX = 100_000
"""Rows up to which ``auto`` eliminates (``docs/foundations/prereg/GA6_multigrid.md``, solids; more for plane parts)."""
CORRECTIONS = 3
_EPS = float(np.finfo(float).eps)


class NotSolved(RuntimeError):
    """The system was not solved; ``report`` says why."""

    def __init__(self, report: LinearReport) -> None:
        super().__init__(f"{report.status}: {report.reason}" if report.reason else report.status)
        self.report = report


@dataclass
class LinearReport:
    """What a solve of A x = b did, the same for every method.

    ``kind``: class of A; ``numbers``: real | complex; ``n`` rows, ``cases`` right-hand sides; ``status``: one of
    :data:`STATUSES` with its ``reason``; ``backward_error`` η of the worst case and the ``tolerance`` for it;
    ``residual``: ‖b − A x‖₂ / ‖b‖₂ of the worst case; ``iterations`` and ``restarts`` over all cases, ``history`` of
    the relative residual (of the energy error for ``cg``); ``condition``: estimate for the scaled matrix (direct);
    ``null_space``: its given dimension; ``factor_nnz``, ``work_bytes``: stored numbers of the factors, or the basis of
    the iteration; seconds for setup and solution."""

    kind: str
    numbers: str
    n: int
    cases: int
    method: str
    status: str
    reason: str = ""
    backward_error: float = math.nan
    residual: float = math.nan
    tolerance: float = math.nan
    iterations: int = 0
    restarts: int = 0
    history: list[float] = field(default_factory=list)
    preconditioner: str = ""
    condition: float | None = None
    null_space: int = 0
    factor_nnz: int | None = None
    work_bytes: int | None = None
    setup_s: float = 0.0
    solve_s: float = 0.0

    @property
    def ok(self) -> bool:
        return self.status in ("converged", "zero load")


@dataclass
class LinearSolution:
    """``x`` where the system was solved, else :class:`NotSolved`; ``raw``: the last vector whatever it is worth."""

    raw: np.ndarray
    report: LinearReport

    @property
    def x(self) -> np.ndarray:
        if not self.report.ok:
            raise NotSolved(self.report)
        return self.raw


# ---------------------------------------------------------------------------------------------------- scale and errors
@cite("ruiz_2001", note="square roots of the largest entries of rows and columns, repeated")
def equilibrated(A: sp.csr_matrix, symmetric: bool, rounds: int = 12) -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    """(R A C, r, c): the matrix with largest entries near one in every row and column; r = c for a ``symmetric`` one.
    The factors are powers of two, so nothing is rounded."""
    B = sp.csr_matrix(A).copy()
    r, c = np.ones(B.shape[0]), np.ones(B.shape[1])
    for _ in range(rounds):
        a = abs(B)
        top = np.asarray(a.max(axis=1).todense()).ravel()
        side = top if symmetric else np.asarray(a.max(axis=0).todense()).ravel()
        dr, dc = (np.exp2(-np.round(0.5 * np.log2(np.where(t > 0.0, t, 1.0)))) for t in (top, side))
        if (dr == 1.0).all() and (dc == 1.0).all():
            break
        B = sp.csr_matrix(sp.diags(dr) @ B @ sp.diags(dc))
        r, c = r * dr, c * dc
    return B, r, c


def _size(A: Any, n: int, dtype: Any) -> float:
    """‖A‖∞; for an operator the largest ‖A v‖∞ / ‖v‖∞ of eight vectors of signs, which is never more than ‖A‖∞."""
    if sp.issparse(A):
        return float(abs(A).sum(axis=1).max())
    V = np.random.default_rng(0).choice((-1.0, 1.0), (n, 8)).astype(dtype)
    return max(float(np.abs(np.asarray(A @ v)).max()) for v in V.T)


def _errors(A: Any, size: float, x: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """(η, ‖r‖₂/‖b‖₂) of the worst column."""
    if not np.isfinite(x).all():
        return math.inf, math.inf
    r = b - np.asarray(A @ x)
    den = size * np.abs(x).max(axis=0) + np.abs(b).max(axis=0)
    top = np.abs(r).max(axis=0)
    eta = np.divide(top, den, out=np.zeros_like(top), where=den > 0.0)
    nb = np.linalg.norm(b, axis=0)
    rel = np.divide(np.linalg.norm(r, axis=0), nb, out=np.zeros_like(nb), where=nb > 0.0)
    return float(eta.max()), float(rel.max())


# ------------------------------------------------------------------------------------------------------ flexible GMRES
@cite("saad_2003", note="flexible GMRES with restarts, written from its definition; the book was not opened for it")
def flexible_gmres(A: Any, b: np.ndarray, M: Callable[[np.ndarray], np.ndarray] | None = None, rtol: float = 1e-8,
                   restart: int = 50, max_iterations: int = 2000, x0: np.ndarray | None = None
                   ) -> tuple[np.ndarray, str, int, int, list[float]]:
    """(x, status, iterations, restarts, history of ‖b − A x‖₂ / ‖b‖₂) for one right-hand side, real or complex.

    x minimises the residual over the space of the preconditioned vectors z_j = M(v_j) of each cycle. The z_j are kept,
    so ``M`` may be another one in every step (an iteration itself, for instance), and the residual is the true one.
    ``status``: converged | max_iterations | stagnated (a whole cycle took off less than a thousandth) | breakdown |
    not_finite. The two bases take 2 (``restart`` + 1) n numbers."""
    b = np.asarray(b).reshape(-1)
    dtype = np.result_type(b.dtype, getattr(A, "dtype", float), float)
    n, nb = b.size, float(np.linalg.norm(b))
    x = np.zeros(n, dtype) if x0 is None else np.array(x0, dtype).reshape(-1)
    if nb == 0.0:
        return np.zeros(n, dtype), "converged", 0, 0, [0.0]
    m = max(1, min(int(restart), n))
    history: list[float] = []
    done = cycles = 0
    while True:
        r = b - np.asarray(A @ x).reshape(-1)
        beta = float(np.linalg.norm(r))
        if not math.isfinite(beta):
            return x, "not_finite", done, max(0, cycles - 1), history
        history.append(beta / nb)
        if beta <= rtol * nb:
            return x, "converged", done, max(0, cycles - 1), history
        if done >= max_iterations:
            return x, "max_iterations", done, max(0, cycles - 1), history
        V, Z = np.zeros((m + 1, n), dtype), np.zeros((m, n), dtype)
        H = np.zeros((m + 1, m), dtype)
        g = np.zeros(m + 1, dtype)
        V[0], g[0] = r / beta, beta
        turns: list[tuple[complex, complex]] = []
        used = 0
        exact = lost = False
        for j in range(m):
            z = V[j] if M is None else np.asarray(M(V[j])).reshape(-1)
            w = np.asarray(A @ z).reshape(-1).astype(dtype)
            if not (np.isfinite(z).all() and np.isfinite(w).all()):
                return x, "not_finite", done, cycles, history
            Z[j] = z
            with np.errstate(over="ignore", invalid="ignore"):                            # looked at below
                size = float(np.linalg.norm(w))
                for _ in range(2):                                                        # twice is enough
                    h = V[:j + 1].conj() @ w
                    w = w - h @ V[:j + 1]
                    H[:j + 1, j] += h
                H[j + 1, j] = np.linalg.norm(w)
            if not np.isfinite(H[:j + 2, j]).all():
                return x, "not_finite", done, cycles, history
            exact = bool(abs(H[j + 1, j]) <= 1e-14 * size)
            if not exact:
                V[j + 1] = w / H[j + 1, j]
            for i, (cs, sn) in enumerate(turns):
                a, d = H[i, j], H[i + 1, j]
                H[i, j], H[i + 1, j] = cs * a + sn * d, -np.conj(sn) * a + cs * d
            a, d = H[j, j], H[j + 1, j]
            t = math.hypot(abs(a), abs(d))
            if t <= 1e-14 * max(size, 1e-300):                                       # A z brings nothing new: singular
                lost = True
                break
            cs, sn = (abs(a) / t, (a / abs(a) if abs(a) > 0.0 else 1.0) * np.conj(d) / t)
            turns.append((cs, sn))
            H[j, j], H[j + 1, j] = cs * a + sn * d, 0.0
            g[j], g[j + 1] = cs * g[j], -np.conj(sn) * g[j]
            done, used = done + 1, j + 1
            history.append(float(abs(g[j + 1])) / nb)
            if history[-1] <= rtol or exact or done >= max_iterations:
                break
        if used:
            x = x + np.linalg.solve(np.triu(H[:used, :used]), g[:used]) @ Z[:used]
        cycles += 1
        if lost:
            return x, "breakdown", done, cycles - 1, history
        if not exact and history[-1] > rtol and history[-1] > 0.999 * beta / nb and used == m:
            return x, "stagnated", done, cycles - 1, history


# ----------------------------------------------------------------------------------------------------------- the solver
class LinearSolver:
    """The solver of one matrix for many right-hand sides (module notes).

    ``A``: sparse or dense matrix, or a :class:`~scipy.sparse.linalg.LinearOperator` (iterative methods only);
    ``kind``: one of :data:`CLASSES`; ``method``: ``auto`` or one of :data:`ROUTES`; ``preconditioner``: None,
    ``"jacobi"`` or a function r → M⁻¹ r for (n,) and (n, k); ``null``: (n, k) motions with A N = 0 of a symmetric
    matrix: the load has to be orthogonal to them, and so is the answer; ``tolerance`` for the backward error (default
    :data:`DIRECT_TOL`, :data:`ITERATIVE_TOL`); ``restart``: length of a cycle of ``fgmres``, cut to what ``memory``
    (bytes) allows."""

    def __init__(self, A: Any, kind: str, method: str = "auto", preconditioner: Any = None, null: Any = None,
                 tolerance: float | None = None, restart: int = 50, max_iterations: int = 2000,
                 memory: float | None = None) -> None:
        if kind not in CLASSES:
            raise ValueError(f"kind of a matrix: {' | '.join(CLASSES)}, got {kind!r}")
        self.assembled = sp.issparse(A) or isinstance(A, np.ndarray)
        self.A: Any = sp.csr_matrix(A) if self.assembled else spla.aslinearoperator(A)
        if self.A.shape[0] != self.A.shape[1]:
            raise ValueError(f"a square matrix is needed, got {self.A.shape}")
        self.n, self.kind = int(self.A.shape[0]), kind
        self.dtype = np.result_type(self.A.dtype, float)
        self.complex = bool(np.issubdtype(self.dtype, np.complexfloating))
        if self.assembled and not np.isfinite(self.A.data).all():
            raise ValueError("the matrix contains NaN or infinite numbers")
        if method == "auto":
            method = "direct" if self.assembled and self.n <= DIRECT_MAX else ROUTES[kind][1]
            if method == "minres" and self.complex:
                method = "fgmres"
        if method not in ROUTES[kind]:
            raise ValueError(f"method {method!r} does not fit a matrix of the class {kind!r}: "
                             f"{', '.join(ROUTES[kind])}")
        if method == "direct" and not self.assembled:
            raise ValueError("an operator has no entries to eliminate: use an iterative method")
        if method in ("cg", "minres") and self.complex:
            raise ValueError(f"{method} is written for real matrices here: use fgmres or direct")
        self.method = method
        self.tolerance = float(tolerance if tolerance is not None else DIRECT_TOL if method == "direct"
                               else ITERATIVE_TOL)
        if not self.tolerance > 0.0:
            raise ValueError("a tolerance must be positive")
        self._check_symmetry()
        self.size = _size(self.A, self.n, self.dtype)
        self.null = self._null(null)
        self.max_iterations = int(max_iterations)
        self.restart = max(1, min(int(restart), self.n))
        if memory is not None:
            self.restart = max(1, min(self.restart, int(memory / (2 * self.n * self.dtype.itemsize)) - 1))
        self._scale: tuple[np.ndarray, np.ndarray] = (np.ones(self.n), np.ones(self.n))
        self._lu: Any = None
        self._failed: tuple[str, str] | None = None
        self.condition: float | None = None
        t0 = time.perf_counter()
        if method == "direct":
            self._eliminate()
        self.preconditioner, self._M = self._precondition(preconditioner)
        self.setup_s = time.perf_counter() - t0
        self.n_solves = 0

    # ------------------------------------------------------------------------------------------- what is declared
    def _check_symmetry(self) -> None:
        if self.kind == "general":
            return
        hermitian = self.kind != "complex_symmetric"
        if self.assembled:
            T = self.A.conj().T if hermitian else self.A.T
            off = float(abs(self.A - T).max()) / max(float(abs(self.A).max()), 1e-300) if self.A.nnz else 0.0
        else:
            rng = np.random.default_rng(20261226)
            v, w = (rng.normal(size=self.n) + (1j * rng.normal(size=self.n) if self.complex else 0.0) for _ in "vw")
            Av, Aw = (np.asarray(self.A @ u).reshape(-1) for u in (v, w))
            a, b = (np.vdot(w, Av), np.conj(np.vdot(v, Aw))) if hermitian else (w @ Av, v @ Aw)
            off = float(abs(a - b)) / max(float(np.linalg.norm(w) * np.linalg.norm(Av)), 1e-300)
        if not off <= 1e-12:
            raise ValueError(f"the matrix is declared {self.kind!r}, but it differs from its "
                             f"{'conjugate ' if hermitian and self.complex else ''}transpose by {off:.1e}")

    def _null(self, null: Any) -> np.ndarray:
        if null is None:
            return np.zeros((self.n, 0), self.dtype)
        if self.kind not in ("spd", "symmetric_indefinite"):
            raise ValueError("a null space is taken for symmetric and Hermitian matrices only")
        N = np.asarray(null, self.dtype).reshape(self.n, -1)
        Q, R = np.linalg.qr(N)
        d = np.abs(np.diag(R))
        if not d.size or d.min() <= 1e-12 * d.max():
            raise ValueError("the motions of the null space depend on each other")
        if float(np.abs(np.asarray(self.A @ Q)).max()) > 1e-10 * self.size:
            raise ValueError("the matrix does not send the given motions to zero")
        return np.asarray(Q)

    # ------------------------------------------------------------------------------------------------ elimination
    def _eliminate(self) -> None:
        B, r, c = equilibrated(self.A, self.kind != "general")
        self._scale = (r, c)
        k = self.null.shape[1]
        if k:                                                              # [[A, Q], [Qᴴ, 0]]: definite on the rest
            Q = sp.csr_matrix(np.linalg.qr(self.null / c[:, None])[0])
            B = sp.csr_matrix(sp.bmat([[B, Q], [Q.conj().T, None]]))
        n = B.shape[0]
        try:
            if self.kind == "spd" and not k:
                self._lu = symmetric_factor(B)
                p = np.real(self._lu.U.diagonal())
                if (p < -100.0 * n * _EPS).any():                      # what is left of a singular matrix has any sign
                    self._failed = ("not definite", f"declared spd, but {int((p < 0).sum())} pivot(s) of the scaled "
                                    f"matrix are negative, down to {p.min():.1e}")
                    return
            else:
                self._lu = spla.splu(sp.csc_matrix(B), permc_spec="COLAMD")
        except RuntimeError as e:
            self._failed = ("singular", f"the elimination met a pivot that is zero ({e})")
            if self.kind == "spd" and not k:                               # or a matrix of mixed sign, [[0, 1], [1, 0]]
                with contextlib.suppress(RuntimeError):
                    lu = spla.splu(sp.csc_matrix(B), permc_spec="COLAMD")
                    d = np.abs(lu.U.diagonal())
                    if d.min() > n * _EPS * d.max():
                        self._failed = ("not definite", "declared spd, but a pivot is zero and the matrix has an "
                                        "inverse")
            return
        lu, dtype = self._lu, self.dtype
        inverse = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(np.asarray(v, dtype).reshape(-1)),
                                      rmatvec=lambda v: lu.solve(np.asarray(v, dtype).reshape(-1), "H"), dtype=dtype)
        self.condition = float(spla.onenormest(sp.csc_matrix(B)) * spla.onenormest(inverse))
        if not self.condition * _EPS * 10.0 < 1.0:
            self._failed = ("singular", f"the condition of the scaled matrix is about {self.condition:.0e}: something "
                            "can move, or the null space has to be given")

    def _eliminated(self, b: np.ndarray, trans: str = "N") -> np.ndarray:
        """A⁻¹ b, A⁻ᵀ b ("T") or A⁻ᴴ b ("H") with the factor, (n, k)."""
        r, c = self._scale if trans == "N" else self._scale[::-1]
        rhs = np.zeros((self.n + self.null.shape[1], b.shape[1]), self.dtype)
        rhs[:self.n] = r[:, None] * b
        return np.asarray(c[:, None] * self._lu.solve(rhs, trans)[:self.n])

    def _precondition(self, M: Any) -> tuple[str, Callable[[np.ndarray], np.ndarray] | None]:
        if M is None or self.method == "direct":
            return "", None
        if isinstance(M, str):
            if M != "jacobi":
                raise ValueError(f'preconditioner: "jacobi" or a function r -> M^-1 r, got {M!r}')
            if not self.assembled:
                raise ValueError("an operator does not show its diagonal: give a function r -> M^-1 r")
            d = self.A.diagonal()
            if (d == 0.0).any():
                raise ValueError("jacobi: a zero on the diagonal")
            if self.method == "minres":
                d = np.abs(d)
            return "jacobi", lambda v: np.asarray(v / (d if v.ndim == 1 else d[:, None]))
        name = str(getattr(M, "kind", "") or type(M).__name__)
        if not callable(M) or isinstance(M, spla.LinearOperator):
            op = spla.aslinearoperator(M)

            def M(v: np.ndarray) -> np.ndarray:
                return np.asarray(op @ v)
        if self.method in ("cg", "minres"):                                    # these need a positive definite one
            rng = np.random.default_rng(7)
            v, w = rng.normal(size=self.n), rng.normal(size=self.n)
            Mv, Mw = (np.asarray(M(u[:, None])).reshape(-1) for u in (v, w))
            off = abs(float(w @ Mv) - float(v @ Mw)) / max(float(np.linalg.norm(w) * np.linalg.norm(Mv)), 1e-300)
            if not (float(v @ Mv) > 0.0 and float(w @ Mw) > 0.0 and off <= 1e-8):
                raise ValueError(f"{self.method} needs a symmetric positive definite preconditioner; this one is not "
                                 f"(asymmetry {off:.1e}, r.Mr {float(v @ Mv):.1e} and {float(w @ Mw):.1e}): use fgmres")
        return name, M

    # --------------------------------------------------------------------------------------------------- solutions
    def _report(self, cases: int, status: str, reason: str = "", **more: Any) -> LinearReport:
        basis = 2 * (self.restart + 1) * self.n * self.dtype.itemsize if self.method == "fgmres" else None
        nnz = int(self._lu.L.nnz + self._lu.U.nnz) if self._lu is not None else None
        return LinearReport(self.kind, "complex" if self.complex else "real", self.n, cases, self.method, status,
                            reason, tolerance=self.tolerance, preconditioner=self.preconditioner,
                            condition=self.condition, null_space=self.null.shape[1], factor_nnz=nnz, work_bytes=basis,
                            setup_s=self.setup_s, **more)

    def solve(self, b: Any, x0: np.ndarray | None = None) -> LinearSolution:
        """x with A x = b for b (n,) or (n, k). Loads that are zero have the answer zero."""
        B = np.asarray(b)
        shape = B.shape
        F = B.reshape(self.n, -1).astype(np.result_type(self.dtype, B.dtype))
        self.n_solves += 1
        t0 = time.perf_counter()
        if not np.isfinite(F).all():
            raise ValueError("the right-hand side contains NaN or infinite numbers")
        if np.iscomplexobj(F) and not self.complex:                                        # A is real: two real systems
            a, c = self.solve(F.real), self.solve(F.imag)
            worst = max((a.report, c.report), key=lambda r: (not r.ok, r.backward_error))
            worst.numbers = "complex"
            return LinearSolution((a.raw + 1j * c.raw).reshape(shape), worst)
        zero = np.zeros_like(F)
        if not F.any():
            return LinearSolution(zero.reshape(shape), self._report(F.shape[1], "zero load", backward_error=0.0,
                                                                    residual=0.0))
        if self._failed is not None:
            return LinearSolution(np.full_like(F, np.nan).reshape(shape), self._report(F.shape[1], *self._failed))
        if self.null.shape[1]:
            off = np.linalg.norm(self.null.conj().T @ F, axis=0) / np.maximum(np.linalg.norm(F, axis=0), 1e-300)
            if float(off.max()) > 1e-9:
                return LinearSolution(np.full_like(F, np.nan).reshape(shape), self._report(
                    F.shape[1], "incompatible load", f"{float(off.max()):.1e} of the load works on a motion that "
                    "nothing resists: there is no solution"))
            F = F - self.null @ (self.null.conj().T @ F)
        X, more, status, reason = self._direct(F) if self.method == "direct" else self._iterate(F, x0)
        if self.null.shape[1] and np.isfinite(X).all():
            X = X - self.null @ (self.null.conj().T @ X)
        eta, rel = _errors(self.A, self.size, X, F)
        if status == "converged" and not eta <= self.tolerance:
            status, reason = "inaccurate", f"the backward error is {eta:.1e}, wanted was {self.tolerance:.0e}"
        rep = self._report(F.shape[1], status, reason, backward_error=eta, residual=rel, **more)
        rep.solve_s = time.perf_counter() - t0
        return LinearSolution(X.reshape(shape), rep)

    def adjoint(self, b: Any) -> LinearSolution:
        """x with Aᴴ x = b (real: Aᵀ x = b), from the same factor."""
        if self.kind in ("spd", "symmetric_indefinite"):
            return self.solve(b)
        if self.kind == "complex_symmetric":                                                       # Aᴴ = conj(A)
            s = self.solve(np.conj(b))
            return LinearSolution(np.conj(s.raw), s.report)
        if self.method != "direct":
            raise ValueError("the adjoint of a general matrix takes a direct solver, or a solver of its own")
        F = np.asarray(b).reshape(self.n, -1).astype(self.dtype)
        shape, H = np.shape(b), sp.csr_matrix(self.A.conj().T)
        if self._failed is not None:
            return LinearSolution(np.full_like(F, np.nan).reshape(shape), self._report(F.shape[1], *self._failed))
        X = self._eliminated(F, "H")
        size = float(abs(H).sum(axis=1).max())
        for _ in range(CORRECTIONS):
            eta, rel = _errors(H, size, X, F)
            if eta <= 0.01 * self.tolerance:
                break
            X = X + self._eliminated(F - H @ X, "H")
        eta, rel = _errors(H, size, X, F)
        ok = eta <= self.tolerance
        return LinearSolution(X.reshape(shape), self._report(
            F.shape[1], "converged" if ok else "inaccurate", "" if ok else f"the backward error is {eta:.1e}",
            backward_error=eta, residual=rel))

    def _direct(self, F: np.ndarray) -> tuple[np.ndarray, dict[str, Any], str, str]:
        X, steps = self._eliminated(F), 0
        eta, _ = _errors(self.A, self.size, X, F)
        while eta > 0.01 * self.tolerance and steps < CORRECTIONS:
            better = X + self._eliminated(F - np.asarray(self.A @ X))
            now, _ = _errors(self.A, self.size, better, F)
            if not now < eta:
                break
            X, eta, steps = better, now, steps + 1
        return X, {"iterations": steps}, "converged", ""

    def _iterate(self, F: np.ndarray, x0: np.ndarray | None) -> tuple[np.ndarray, dict[str, Any], str, str]:
        X = np.zeros_like(F) if x0 is None else np.asarray(x0, F.dtype).reshape(F.shape).copy()
        its = restarts = 0
        history: list[float] = []
        status, reason = "converged", ""
        if self.method == "cg":
            return self._cg(F, X)
        for j in range(F.shape[1]):
            f = F[:, j]
            if not f.any():
                X[:, j] = 0.0
                continue
            tol, runs = self.tolerance, 0
            while True:
                left = self.max_iterations - its
                if self.method == "fgmres":
                    x, st, k, again, h = flexible_gmres(self.A, f, self._M, tol, self.restart, max(left, 0), X[:, j])
                    restarts += again
                else:
                    op = None if self._M is None else spla.LinearOperator((self.n, self.n), matvec=self._M, dtype=float)
                    r = krylov_solve(self.A, f, "minres", self.kind, op, tol, max(left, 1), X[:, j])
                    x, st, k, h = r.x, r.status, r.iterations, r.history
                X[:, j] = x
                its += k
                history += h
                eta, _ = _errors(self.A, self.size, X[:, j:j + 1], F[:, j:j + 1])
                if eta <= self.tolerance:
                    break
                runs += 1
                if st in ("not_finite", "breakdown") or its >= self.max_iterations or runs > CORRECTIONS or \
                        st == "stagnated":
                    status = {"not_finite": "not_finite", "breakdown": "breakdown"}.get(st, "max_iterations")
                    reason = (f"right-hand side {j + 1}: {st} after {its} iterations and {restarts + runs - 1} "
                              f"restarts at the backward error {eta:.1e}")
                    return X, {"iterations": its, "restarts": restarts, "history": history}, status, reason
                restarts, tol = restarts + 1, 0.1 * tol                    # it stopped on an estimate that was too kind
        return X, {"iterations": its, "restarts": restarts, "history": history}, status, reason

    def _cg(self, F: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, dict[str, Any], str, str]:
        M = self._M if self._M is not None else (lambda v: v.copy())
        its = runs = 0
        history: list[float] = []

        def done(status: str, reason: str) -> tuple[np.ndarray, dict[str, Any], str, str]:
            return X, {"iterations": its, "restarts": max(0, runs - 1), "history": history}, status, reason
        while True:
            R = F - np.asarray(self.A @ X)
            eta, _ = _errors(self.A, self.size, X, F)
            if eta <= self.tolerance:
                return done("converged", "")
            if its >= self.max_iterations or runs > CORRECTIONS:
                return done("max_iterations", f"{its} iterations in {runs} runs, backward error {eta:.1e}")
            try:
                D, r = conjugate_gradients(self.A, R, M, 0.1 * self.tolerance, self.max_iterations - its)
            except IterationError as e:
                words = str(e)
                kind = "not definite" if "not positive definite" in words else "max_iterations"
                return done(kind, words)
            X = X + D
            its, runs = its + r.iterations, runs + 1
            history += r.history


def solve_linear(A: Any, b: Any, kind: str, method: str = "auto", **options: Any) -> LinearSolution:
    """One system, solved once: :class:`LinearSolver` with its ``options``."""
    return LinearSolver(A, kind, method, **options).solve(b)


# ----------------------------------------------------------------------------------- the reports that were there before
def common_report(result: Any, A: Any, b: Any, x: Any = None, kind: str = "general", tolerance: float | None = None
                  ) -> LinearReport:
    """The report of another solver of the library as a :class:`LinearReport`: a
    :class:`~toporlogy.solvers.diagnostics.KrylovResult`, a :class:`~toporlogy.solvers.saddle.SaddleResult`, a
    :class:`~toporlogy.solvers.diagnostics.SolveReport`, the :class:`~toporlogy.solvers.amg.IterationReport` of a
    solution ``x``, or a factorisation with a ``report``. The errors are worked out again from A, b and x."""
    M: Any = A if sp.issparse(A) else sp.csr_matrix(A) if isinstance(A, np.ndarray) else spla.aslinearoperator(A)
    n = int(M.shape[0])
    F = np.asarray(b).reshape(n, -1)
    if x is None:
        x = np.concatenate([result.u, result.p]) if hasattr(result, "u") and hasattr(result, "p") else getattr(
            result, "x", None)
    if x is None:
        raise ValueError(f"{type(result).__name__} does not hold the solution: give x")
    X = np.asarray(x).reshape(n, -1)
    eta, rel = _errors(M, _size(M, n, np.result_type(X.dtype, float)), X, F)
    out = LinearReport(kind, "complex" if np.iscomplexobj(X) else "real", n, F.shape[1], "", "converged", "", eta,
                       rel)
    limit = ITERATIVE_TOL
    if isinstance(result, KrylovResult) or hasattr(result, "n_S_solves"):
        out.method, out.status, out.iterations = result.method, result.status, result.iterations
        out.restarts, out.history = getattr(result, "restarts", 0), list(result.history)
        out.preconditioner = str(getattr(result, "preconditioner", ""))
        out.null_space = int(bool(getattr(result, "gauge", False)))
    elif isinstance(result, IterationReport):
        out.method, out.iterations, out.history = "cg", result.iterations, list(result.history)
        out.preconditioner = "multigrid" if result.levels else ""
        out.setup_s, out.solve_s = result.setup_s, result.solve_s
    elif isinstance(result, SolveReport):
        out.method, out.condition, limit = "", result.condition, DIRECT_TOL
    elif hasattr(result, "report") and hasattr(result, "raw_solve"):
        f, limit = result.report, DIRECT_TOL
        out.method, out.reason, out.factor_nnz = f"direct ({result.method})", f.reason, f.factor_nnz
        out.setup_s, out.iterations, out.kind = f.analysis_s + f.factor_s, f.refinements, result.structure
        out.condition = f.condition_lower
    else:
        raise TypeError(f"no common report for {type(result).__name__}")
    out.tolerance = limit if tolerance is None else float(tolerance)
    if out.status == "converged" and not eta <= out.tolerance:
        out.status, out.reason = "inaccurate", f"the backward error is {eta:.1e}, wanted was {out.tolerance:.0e}"
    return out
