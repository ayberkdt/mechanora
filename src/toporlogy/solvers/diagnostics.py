"""Linear-solve diagnostics (WP05; ``docs/foundations/SOLVER_CONTRACT.md``, preregistration
``docs/foundations/prereg/L_solver.md``).

The production solves (:class:`toporlogy.solvers.direct.DirectSolver`, :class:`toporlogy.fem.mesh.linear.Factorization`)
check their residual. This module reports what a residual does and does not say about a solution, and adds the solves
the general-mesh and mixed paths need:

* :func:`solve_report`: residual on the original A, normwise backward error η_N = ‖r‖∞ / (‖A‖∞‖x‖∞ + ‖b‖∞),
  componentwise (Oettli–Prager) ω = maxᵢ |rᵢ| / (|A||x| + |b|)ᵢ, a condition estimate (labelled an estimate,
  :func:`condition_1norm_estimate`) and
  ``forward_established`` = κ η_N ≤ :data:`FORWARD_TOL`. A small residual with κ η_N above that is reported as
  "forward accuracy not established", never as accurate.
* :func:`inertia`: (n₊, n₋, n₀) of a small dense symmetric matrix from the Bunch–Kaufman LDLᵀ (1×1 and 2×2 pivots).
* :func:`krylov_solve`: CG / MINRES / GMRES / BiCGSTAB with their structural requirements enforced (a claimed
  symmetry is checked numerically), explicit residual recomputation and a status.
* :func:`check_compatible` / :func:`solve_with_gauge`: singular systems with a known null space — compatibility of
  the load and the bordered (gauge-fixed) solve. No diagonal shift.
* :func:`iterative_refinement`: iterative refinement with the residual on the original matrix, stopping at convergence,
  stagnation or an iteration cap.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from toporlogy.references import cite

__all__ = ["FORWARD_TOL", "SYMMETRY_TOL", "SolveReport", "solve_report", "FactorReport", "StepCost", "TangentCheck",
           "tangent_check", "condition_1norm_estimate", "inertia", "symmetric_factor", "symmetric_pivots",
           "KrylovResult", "KRYLOV", "krylov_solve", "check_compatible", "solve_with_gauge", "RefinementResult",
           "iterative_refinement"]

#: κ · η_N at or below which the forward error is reported as established (first-order bound κ η_N)
FORWARD_TOL = 1e-8
#: ‖A − Aᵀ‖_F ≤ SYMMETRY_TOL ‖A‖_F for a matrix declared symmetric
SYMMETRY_TOL = 1e-12

KRYLOV = {"cg": ("spd",), "minres": ("spd", "symmetric_indefinite"),
          "gmres": ("spd", "symmetric_indefinite", "general"), "bicgstab": ("spd", "symmetric_indefinite", "general")}


def _mat(A: Any) -> Any:
    return A if sp.issparse(A) or isinstance(A, spla.LinearOperator) else np.asarray(A, float)


def _norm_inf(A: Any) -> float:
    return float(abs(A).sum(axis=1).max()) if sp.issparse(A) else float(np.abs(A).sum(axis=1).max())


@dataclass
class SolveReport:
    """Residual diagnostics of one solve A x = b (module notes)."""

    residual_norm: float
    backward_normwise: float
    backward_componentwise: float
    condition: float | None
    condition_kind: str
    forward_established: bool
    forward_error: float | None = None

    @property
    def forward_bound(self) -> float | None:
        """First-order forward error bound κ η_N (None without a condition number)."""
        return None if self.condition is None else self.condition * self.backward_normwise


def solve_report(A: Any, x: np.ndarray, b: np.ndarray, condition: float | None = None,
                 reference: np.ndarray | None = None) -> SolveReport:
    """Diagnostics of x for A x = b (one right-hand side). ``condition``: a known κ∞ (kind "given"); else
    :func:`condition_1norm_estimate` (kind "1-norm estimate"). ``reference``: a solution
    of independent accuracy for the forward error."""
    A = _mat(A)
    x = np.asarray(x, float).reshape(-1)
    b = np.asarray(b, float).reshape(-1)
    r = b - A @ x
    nA = _norm_inf(A)
    den = nA * float(np.abs(x).max()) + float(np.abs(b).max())
    eta = float(np.abs(r).max()) / den if den > 0 else (0.0 if not np.any(r) else np.inf)
    cden = np.asarray(abs(A) @ np.abs(x)).reshape(-1) + np.abs(b)
    ar = np.abs(r)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(cden > 0, ar / np.where(cden > 0, cden, 1.0), np.where(ar > 0, np.inf, 0.0))
    omega = float(ratio.max()) if len(ratio) else 0.0
    if condition is not None:
        kappa, kind = float(condition), "given"
    else:
        kappa, kind = condition_1norm_estimate(A), "1-norm estimate"
    fe = None
    if reference is not None:
        ref = np.asarray(reference, float).reshape(-1)
        fe = float(np.abs(x - ref).max() / np.abs(ref).max())
    return SolveReport(float(np.linalg.norm(r)), eta, omega, kappa, kind,
                       bool(np.isfinite(kappa) and kappa * eta <= FORWARD_TOL), fe)


@dataclass
class FactorReport:
    """How one matrix was factorised (:class:`toporlogy.fem.mesh.linear.Factorization`).

    ``method``: cholesky | ldl | lu (supernodal, in the ``order`` "nested dissection"), superlu | direct (the solver's
    own order); ``reason``: why a method further to the right than Cholesky was used, "" when the first choice held;
    ``asymmetry``: largest |A − Aᵀ| over the largest |A| (None: not measured); ``factor_nnz``: stored entries of the
    factors; ``fill``: those over the entries of the matrix they represent (one triangle for a symmetric
    factorisation); ``negative``: number of negative eigenvalues (Cholesky: 0, LDL: Sylvester's law, else None);
    ``pivot_ratio``: smallest over largest pivot in magnitude; near the unit roundoff (2e-16) the matrix is numerically
    singular although the solve goes through (a body that can move, a limit point); ``condition_lower``: its inverse
    for the Cholesky factor, a lower bound of the 2-norm condition number (None otherwise); times in seconds,
    ``analysis_s`` = 0 when the order and the analysis were taken over
    (``reused``); ``refinements``: solves that needed a correction to reach the backward error."""

    n: int
    nnz: int
    method: str
    order: str
    reason: str = ""
    asymmetry: float | None = None
    factor_nnz: int | None = None
    fill: float | None = None
    negative: int | None = None
    pivot_ratio: float | None = None
    condition_lower: float | None = None
    analysis_s: float = 0.0
    factor_s: float = 0.0
    reused: bool = False
    refinements: int = 0


@dataclass
class StepCost:
    """What a non-linear step (or a sequence of steps) took: seconds in the material, the element products, the sparse
    assembly, order and symbolic analysis, numeric factorisation and back-substitution; evaluations of the material on
    all points; factorisations by method, and the reasons given for a method other than the first choice."""

    material_s: float = 0.0
    element_s: float = 0.0
    assembly_s: float = 0.0
    analysis_s: float = 0.0
    factor_s: float = 0.0
    solve_s: float = 0.0
    evaluations: int = 0
    factorizations: int = 0
    methods: dict[str, int] = field(default_factory=dict)
    reasons: dict[str, int] = field(default_factory=dict)

    def factorized(self, r: FactorReport, factor_s: float) -> None:
        self.factorizations += 1
        self.analysis_s += r.analysis_s
        self.factor_s += factor_s - r.analysis_s
        self.methods[r.method] = self.methods.get(r.method, 0) + 1
        if r.reason:
            self.reasons[r.reason] = self.reasons.get(r.reason, 0) + 1

    def add(self, other: StepCost) -> None:
        for name in ("material_s", "element_s", "assembly_s", "analysis_s", "factor_s", "solve_s", "evaluations",
                     "factorizations"):
            setattr(self, name, getattr(self, name) + getattr(other, name))
        for mine, theirs in ((self.methods, other.methods), (self.reasons, other.reasons)):
            for k, v in theirs.items():
                mine[k] = mine.get(k, 0) + v


@dataclass
class TangentCheck:
    """Differences between K v and central differences of the force in random directions v: for each relative step
    ``steps`` the worst ``errors`` (largest entry, relative to K v), and the ``asymmetry`` of K (largest |K − Kᵀ| over
    the largest |K|). A consistent tangent reaches a small ``best`` error at some step; where the force has a kink (a
    point that changes between elastic and plastic within the step) it does not."""

    steps: list[float]
    errors: list[float]
    asymmetry: float

    @property
    def best(self) -> float:
        return min(self.errors)


def tangent_check(force: Callable[[np.ndarray], np.ndarray], K: Any, x: np.ndarray, directions: int = 3,
                  steps: tuple[float, ...] = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7), size: float | None = None,
                  seed: int = 0) -> TangentCheck:
    """Compare the matrix ``K`` with the derivative of ``force`` at ``x``. The step is ``h · size`` in the largest
    entry, ``size`` = the largest |x| by default."""
    x = np.asarray(x, float)
    s = float(np.abs(x).max(initial=0.0)) if size is None else float(size)
    if not s > 0.0:
        raise ValueError("tangent_check: give a positive size for a zero state")
    rng = np.random.default_rng(seed)
    errors = np.zeros(len(steps))
    for _ in range(int(directions)):
        v = rng.standard_normal(len(x))
        v *= s / float(np.abs(v).max())
        Kv = np.asarray(K @ v)
        top = max(float(np.abs(Kv).max()), 1e-300)
        for i, h in enumerate(steps):
            d = (np.asarray(force(x + h * v)) - np.asarray(force(x - h * v))) / (2.0 * h)
            errors[i] = max(errors[i], float(np.abs(d - Kv).max()) / top)
    D = abs(K - K.T)
    top = float(abs(K).max())
    return TangentCheck(list(steps), errors.tolist(), float(D.max()) / top if top > 0.0 else 0.0)


@cite("higham_tisseur_2000", note="the estimator inside SciPy")
def condition_1norm_estimate(A: Any) -> float:
    """Estimate of κ₁(A) = ‖A‖₁ ‖A⁻¹‖₁ (Higham–Tisseur block estimator :func:`scipy.sparse.linalg.onenormest` on
    A and on a pivoted sparse LU of A; an estimate, not a bound)."""
    As = sp.csc_matrix(A)
    lu = spla.splu(As, permc_spec="COLAMD")
    n = As.shape[0]
    inv = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(np.asarray(v, float)),
                              rmatvec=lambda v: lu.solve(np.asarray(v, float), trans="T"))
    return float(spla.onenormest(As) * spla.onenormest(inv))


def inertia(A: Any, zero_tol: float | None = None) -> tuple[int, int, int]:
    """(positive, negative, zero) eigenvalue counts of a small dense symmetric A by Sylvester's law of inertia on the
    Bunch–Kaufman factorisation A = L D Lᵀ (``scipy.linalg.ldl``; D has 1×1 and 2×2 blocks, each block's eigenvalues
    counted). ``zero_tol`` (default n · eps · ‖A‖₂ estimate) separates zero from nonzero."""
    A = np.asarray(A.toarray() if sp.issparse(A) else A, float)
    n = A.shape[0]
    if A.shape != (n, n) or float(np.linalg.norm(A - A.T)) > SYMMETRY_TOL * max(float(np.linalg.norm(A)), 1e-300):
        raise ValueError("inertia needs a square symmetric matrix")
    _L, D, _p = sla.ldl(A, lower=True)
    tol = n * np.finfo(float).eps * max(np.abs(A).sum(axis=1).max(), 1e-300) if zero_tol is None else float(zero_tol)
    pos = neg = zer = 0
    i = 0
    while i < n:
        if i + 1 < n and D[i + 1, i] != 0.0:
            ev = np.linalg.eigvalsh(D[i:i + 2, i:i + 2])
            i += 2
        else:
            ev = np.array([D[i, i]])
            i += 1
        pos += int((ev > tol).sum())
        neg += int((ev < -tol).sum())
        zer += int((np.abs(ev) <= tol).sum())
    return pos, neg, zer


def symmetric_factor(A: Any) -> Any:
    """SuperLU factor of a symmetric or Hermitian matrix, eliminated without exchanging rows; its pivots
    ``.U.diagonal()`` are all positive if and only if the matrix is positive definite. RuntimeError at a pivot that is
    exactly zero."""
    f = spla.splu(sp.csc_matrix(A), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    if not np.array_equal(f.perm_r, f.perm_c):                          # it exchanges rows only where a pivot is zero
        raise RuntimeError("a zero on the diagonal during the elimination")
    return f


def symmetric_pivots(A: Any) -> np.ndarray:
    """Pivots of a symmetric matrix that is scaled to a unit diagonal, eliminated without exchanging rows: all positive
    if and only if it is positive definite; the smallest one tells how near it is to being singular."""
    A = sp.csr_matrix(A)
    d = A.diagonal()
    if not (d > 0.0).all():
        return np.asarray(np.minimum(d, 0.0))
    S = sp.diags(1.0 / np.sqrt(d))
    try:
        return np.asarray(symmetric_factor(S @ A @ S).U.diagonal())
    except RuntimeError:                                                                        # an exact zero pivot
        return np.zeros(1)


@dataclass
class KrylovResult:
    x: np.ndarray
    status: str                     # converged | max_iterations | breakdown | not_finite
    iterations: int
    residual: float                 # ‖b − A x‖₂ / ‖b‖₂, recomputed from x
    method: str
    history: list[float] = field(default_factory=list)

    @property
    def converged(self) -> bool:
        return self.status == "converged"


def _check_symmetric(A: Any, structure: str) -> None:
    if structure in ("spd", "symmetric_indefinite") and not isinstance(A, spla.LinearOperator):
        d = A - A.T
        nd = float(sp.linalg.norm(d)) if sp.issparse(d) else float(np.linalg.norm(d))
        na = float(sp.linalg.norm(A)) if sp.issparse(A) else float(np.linalg.norm(A))
        if nd > SYMMETRY_TOL * na:
            raise ValueError(f"the matrix is declared {structure!r} but ‖A − Aᵀ‖/‖A‖ = {nd / na:.2e}: not symmetric")


class _Reached(Exception):
    """Leaves a SciPy iteration from its callback once the residual itself is small enough."""


def krylov_solve(A: Any, b: np.ndarray, method: str, structure: str, M: Any = None, rtol: float = 1e-10,
                 maxiter: int | None = None, x0: np.ndarray | None = None, explicit: bool = False) -> KrylovResult:
    """Solve A x = b by ``method`` (cg | minres | gmres | bicgstab) for a matrix of the declared ``structure``
    (spd | symmetric_indefinite | general). CG needs spd, MINRES a symmetric matrix (and an SPD preconditioner);
    a declared symmetry is checked numerically (not that of a LinearOperator, whose entries are not known; see
    :class:`~toporlogy.solvers.linear_system.LinearSolver`). ``rtol``: relative residual target; the reported residual
    is recomputed from the returned x. The methods stop by a recursive estimate in the norm of the preconditioner, which
    can be far from ‖b − A x‖/‖b‖; ``explicit`` (cg, minres, bicgstab) stops by the latter, recomputed in every
    iteration, and the result has converged only when it is ≤ ``rtol``."""
    if method not in KRYLOV:
        raise ValueError(f"method: {' | '.join(KRYLOV)}, got {method!r}")
    if structure not in ("spd", "symmetric_indefinite", "general"):
        raise ValueError(f"structure: spd | symmetric_indefinite | general, got {structure!r}")
    if structure not in KRYLOV[method]:
        raise ValueError(f"{method} needs a matrix of structure {' or '.join(KRYLOV[method])}, the system is "
                         f"{structure!r}")
    if explicit and method == "gmres":
        raise ValueError("explicit: gmres does not form its iterate in every step")
    A = _mat(A)
    _check_symmetric(A, structure)
    b = np.asarray(b, float).reshape(-1)
    nb = float(np.linalg.norm(b))
    hist: list[float] = []
    its = [0]
    found: list[np.ndarray] = []

    def cb(arg: Any) -> None:
        its[0] += 1
        if np.ndim(arg) == 0:                        # gmres legacy callback gives the residual norm
            hist.append(float(arg))
        else:
            hist.append(float(np.linalg.norm(b - A @ arg)) / (nb if nb > 0 else 1.0))
            if explicit and hist[-1] <= rtol:
                found.append(np.array(arg, float))
                raise _Reached
    mi = maxiter if maxiter is not None else 10 * len(b)
    kw: dict[str, Any] = {"M": M, "maxiter": mi, "x0": x0, "callback": cb}
    inner = 1e-15 if explicit else rtol
    try:
        if method == "cg":
            x, info = spla.cg(A, b, rtol=inner, **kw)
        elif method == "minres":
            x, info = spla.minres(A, b, rtol=inner, **kw)
        elif method == "gmres":
            x, info = spla.gmres(A, b, rtol=rtol, atol=0.0, callback_type="x", **kw)
        else:
            x, info = spla.bicgstab(A, b, rtol=inner, atol=0.0, **kw)
    except _Reached:
        x, info = found[0], 0
    x = np.asarray(x, float)
    if not np.all(np.isfinite(x)):
        return KrylovResult(x, "not_finite", its[0], np.inf, method, hist)
    res = float(np.linalg.norm(b - A @ x)) / (nb if nb > 0 else 1.0)
    if info == 0 and res <= (1.0 if explicit else 10.0) * rtol:
        status = "converged"
    elif info > 0 or info == 0:
        status = "max_iterations"
    else:
        status = "breakdown"
    return KrylovResult(x, status, its[0], res, method, hist)


def _orth(N: np.ndarray) -> np.ndarray:
    N = np.asarray(N, float)
    N = N[:, None] if N.ndim == 1 else N
    q, r = np.linalg.qr(N)
    if np.abs(np.diag(r)).min() <= 1e-12 * np.abs(np.diag(r)).max():
        raise ValueError("the null-space basis is rank deficient")
    return q


def check_compatible(A: Any, b: np.ndarray, N: np.ndarray, rtol: float = 1e-12) -> bool:
    """Whether b is orthogonal to the null space spanned by the columns of N (for symmetric A: b in range(A)):
    ‖Qᵀ b‖ ≤ rtol ‖b‖ with Q an orthonormal basis of N. Also checks that N is a null space of A
    (‖A Q‖ ≤ rtol ‖A‖), raising otherwise."""
    A = _mat(A)
    Q = _orth(N)
    nA = _norm_inf(A)
    if float(np.abs(A @ Q).max()) > rtol * max(nA, 1e-300):
        raise ValueError("N is not a null space of A")
    b = np.asarray(b, float).reshape(-1)
    return bool(float(np.linalg.norm(Q.T @ b)) <= rtol * max(float(np.linalg.norm(b)), 1e-300))


def solve_with_gauge(A: Any, b: np.ndarray, N: np.ndarray, rtol: float = 1e-12) -> np.ndarray:
    """x with A x = b and the gauge Qᵀ x = 0 (Q orthonormal basis of the null space N of a symmetric A), from the
    bordered system [[A, Q], [Qᵀ, 0]] [x; μ] = [b; 0] (sparse LU). Refused when b is incompatible."""
    if not check_compatible(A, b, N, rtol):
        raise ValueError("incompatible load: b has a component in the null space of A (no solution exists)")
    A = sp.csr_matrix(_mat(A))
    Q = _orth(N)
    k = Q.shape[1]
    Kb = sp.bmat([[A, sp.csr_matrix(Q)], [sp.csr_matrix(Q.T), None]], format="csc")
    rhs = np.concatenate([np.asarray(b, float).reshape(-1), np.zeros(k)])
    sol = spla.splu(Kb, permc_spec="COLAMD").solve(rhs)
    return np.asarray(sol[:A.shape[0]])


@dataclass
class RefinementResult:
    x: np.ndarray
    omega: list[float]              # componentwise backward error after each iterate (index 0: the start)
    stop: str                       # converged | stagnated | max_iter
    iterations: int


def iterative_refinement(A: Any, b: np.ndarray, solve: Callable[[np.ndarray], np.ndarray], x0: np.ndarray,
           max_iter: int = 10) -> RefinementResult:
    """Iterative refinement x ← x + solve(b − A x) with the residual in float64 on the original A. Stops when the
    componentwise backward error ω ≤ eps (converged), when ω is not at least halved (stagnated; the better iterate is
    kept) or after ``max_iter`` corrections."""
    A = _mat(A)
    b = np.asarray(b, float).reshape(-1)
    x = np.asarray(x0, float).reshape(-1).copy()

    def om(v: np.ndarray) -> float:
        r = np.abs(b - A @ v)
        den = np.asarray(abs(A) @ np.abs(v)).reshape(-1) + np.abs(b)
        with np.errstate(divide="ignore", invalid="ignore"):
            q = np.where(den > 0, r / np.where(den > 0, den, 1.0), np.where(r > 0, np.inf, 0.0))
        return float(q.max())
    hist = [om(x)]
    eps = np.finfo(float).eps
    for k in range(int(max_iter)):
        if hist[-1] <= eps:
            return RefinementResult(x, hist, "converged", k)
        xn = x + np.asarray(solve(b - A @ x), float).reshape(-1)
        w = om(xn)
        if not w <= 0.5 * hist[-1]:
            if w < hist[-1]:
                x = xn
                hist.append(w)
            return RefinementResult(x, hist, "stagnated", k + 1)
        x = xn
        hist.append(w)
    return RefinementResult(x, hist, "converged" if hist[-1] <= eps else "max_iter", int(max_iter))
