"""Multi-objective optimisation: dominance, weighted-sum and ε-constraint scalarisations (all objectives minimised).

* :func:`dominates` / :func:`nondominated`: a dominates b when a ≤ b in every objective and a < b in one.
* :func:`weighted_sum`: min Σ w_i (f_i − o_i) / s_i. It reaches only points on the convex hull of the front: on a
  non-convex part no weight returns an interior point, however fine the weights are. With a zero weight the other
  objective is left free: the solution may be only weakly efficient (dominated); filter with :func:`nondominated`.
* :func:`epsilon_constraint`: min f_k s.t. f_i ≤ ε_i. It also reaches non-convex parts; a point is reported
  feasible only when every bound holds.

Both continuous solvers here are SciPy SLSQP from several starts (local method: the result is the best local solution
found, not a proof of global optimality). For structural problems the same two scalarisations are a
:class:`~toporlogy.optimization.study.Study` with ``Compliance(weights=...)`` as objective, or with
:class:`CaseCompliance` as objective and constraint; :func:`study_front` runs such a study over a list of limits and
says of every point what is known about it: the limit held or not, the first-order residual, what it cost, dominated or
not.

Verification: ``tests/toporlogy/test_pareto.py`` (records P1-P5 of ``docs/olcumler/laminat_uq_onkayit.md``).
"""
from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import torch
from scipy.optimize import minimize

from toporlogy.optimization.responses import Compliance, EvalContext, Meaning, Response
from toporlogy.references import cite

__all__ = ["dominates", "nondominated", "normalise_weights", "ParetoPoint", "weighted_sum", "epsilon_constraint",
           "CaseCompliance", "FrontPoint", "study_front"]


def dominates(a: Any, b: Any, tol: float = 0.0) -> bool:
    """a ≤ b + tol everywhere and a < b − tol somewhere."""
    x, y = np.asarray(a, float), np.asarray(b, float)
    if x.shape != y.shape:
        raise ValueError("objective vectors of different length")
    return bool(np.all(x <= y + tol) and np.any(x < y - tol))


@cite("deb_2002", note="the first front of its sorting")
def nondominated(F: Any, tol: float = 0.0) -> np.ndarray:
    """Mask (n,) of the rows of F (n, m) not dominated by any other row. Equal rows are all kept."""
    V = np.asarray(F, float)
    if V.ndim != 2 or not np.isfinite(V).all():
        raise ValueError("F must be a finite (n, m) array")
    return np.array([not any(dominates(V[j], V[i], tol) for j in range(len(V)) if j != i) for i in range(len(V))])


def normalise_weights(weights: Any) -> np.ndarray:
    """Non-negative weights with a positive sum, scaled to sum 1."""
    w = np.asarray(weights, float).reshape(-1)
    if not np.isfinite(w).all() or (w < 0).any() or not w.sum() > 0:
        raise ValueError(f"weights must be non-negative with a positive sum, got {w.tolist()}")
    return w / w.sum()


@dataclass(frozen=True)
class ParetoPoint:
    """One solution: its objective values, variables, the scalarisation parameter and whether its bounds hold."""

    objectives: np.ndarray
    x: np.ndarray
    parameter: np.ndarray
    feasible: bool
    success: bool
    message: str = ""


def _solve(fun: Callable[[np.ndarray], float], bounds: Sequence[tuple[float, float]], starts: np.ndarray,
           constraints: list[dict[str, Any]], tol: float) -> tuple[np.ndarray, float, float, bool, str]:
    """Best SLSQP solution over the starts: (x, value, violation, success, message); feasible solutions first."""
    best: tuple[tuple[bool, float], np.ndarray, float, float, bool, str] | None = None
    for x0 in starts:
        r = minimize(fun, x0, method="SLSQP", bounds=bounds, constraints=constraints,
                     options={"ftol": 1e-14, "maxiter": 500})
        x = np.clip(r.x, [b[0] for b in bounds], [b[1] for b in bounds])
        viol = max([0.0] + [-float(c["fun"](x)) for c in constraints])
        value = float(fun(x))
        if not math.isfinite(value):
            continue
        key = (viol > tol, value if viol <= tol else viol)
        if best is None or key < best[0]:
            best = (key, x, value, viol, bool(r.success), str(r.message))
    if best is None:
        raise RuntimeError("no start gave a finite objective value")
    return best[1:]


def _starts(bounds: Sequence[tuple[float, float]], n_starts: int, seed: int) -> np.ndarray:
    lo = np.array([b[0] for b in bounds], float)
    hi = np.array([b[1] for b in bounds], float)
    if not (np.isfinite(lo).all() and np.isfinite(hi).all() and (lo < hi).all()):
        raise ValueError("finite bounds with low < high are required")
    if n_starts < 1:
        raise ValueError("n_starts >= 1")
    return lo + (hi - lo) * np.random.default_rng(seed).random((n_starts, lo.size))


def weighted_sum(objectives: Sequence[Callable[[np.ndarray], float]], weights: Any,
                 bounds: Sequence[tuple[float, float]], ideal: Any = None, scale: Any = None, n_starts: int = 8,
                 seed: int = 0) -> ParetoPoint:
    """min Σ w_i (f_i(x) − ideal_i) / scale_i inside the box ``bounds`` (module notes)."""
    w = normalise_weights(weights)
    m = len(objectives)
    if w.size != m:
        raise ValueError(f"{w.size} weights for {m} objectives")
    o = np.zeros(m) if ideal is None else np.asarray(ideal, float).reshape(m)
    s = np.ones(m) if scale is None else np.asarray(scale, float).reshape(m)
    if not (s > 0).all():
        raise ValueError("scales must be positive")

    def fun(x: np.ndarray) -> float:
        return float(sum(w[i] * (f(x) - o[i]) / s[i] for i, f in enumerate(objectives) if w[i] > 0))

    x, _, _, ok, msg = _solve(fun, bounds, _starts(bounds, n_starts, seed), [], 0.0)
    return ParetoPoint(np.array([f(x) for f in objectives], float), x, w, True, ok, msg)


def epsilon_constraint(objectives: Sequence[Callable[[np.ndarray], float]], primary: int,
                       epsilon: dict[int, float], bounds: Sequence[tuple[float, float]], n_starts: int = 8,
                       seed: int = 0, tol: float = 1e-8) -> ParetoPoint:
    """min f_primary(x) s.t. f_i(x) ≤ epsilon[i] inside the box. ``feasible`` False when no start satisfies every
    bound to ``tol`` (the returned point then is the least violating one and is not a Pareto point)."""
    m = len(objectives)
    if not 0 <= primary < m:
        raise ValueError("primary objective index out of range")
    if not epsilon or primary in epsilon or not all(0 <= i < m for i in epsilon):
        raise ValueError("epsilon: {objective index: bound} for objectives other than the primary one")
    cons = [{"type": "ineq", "fun": (lambda x, i=i, e=float(e): e - objectives[i](x))} for i, e in epsilon.items()]
    x, _, viol, ok, msg = _solve(objectives[primary], bounds, _starts(bounds, n_starts, seed), cons, tol)
    return ParetoPoint(np.array([f(x) for f in objectives], float), x,
                       np.array([epsilon.get(i, math.nan) for i in range(m)]), viol <= tol, ok, msg)


class CaseCompliance(Response):
    """Compliance F_cᵀ U_c of one load case (objective or ε-constraint of a structural trade-off)."""

    needs = frozenset({"u"})
    meaning = Meaning("energy")

    def __init__(self, case: int) -> None:
        if case < 0:
            raise ValueError("case >= 0")
        self.case = int(case)
        self.name = f"compliance_case{self.case}"

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        c = Compliance().per_case(ctx)
        if self.case >= c.numel():
            raise ValueError(f"load case {self.case} of {c.numel()}")
        return c[self.case]


@dataclass(frozen=True)
class FrontPoint:
    """One run of :func:`study_front`. ``objectives``: the objective and the value of the limited response.
    ``residual``: first-order residual. ``lower``: no design within the limits is better, if the problem is convex
    (:func:`~toporlogy.optimization.diagnostics.convex_bounds`). ``dominated``: by another point of the front, or
    outside its limits."""

    limit: float
    objectives: tuple[float, float]
    feasible: bool
    residual: float | None
    lower: float
    termination: str
    evaluations: int
    dominated: bool
    result: Any


def study_front(study: Any, constraint: str, limits: Sequence[float], tol: float = 0.0,
                starts: Sequence[np.ndarray] = (), neighbours: int = 0, **run: Any) -> list[FrontPoint]:
    """The front of a study between its objective and the response of its ``constraint`` (by name): one run per limit,
    every one from the start design of the study. ``tol``: absolute difference below which a point does not dominate
    another. A run that did not reach its limit or its residual is in the list with what it reached; it is never taken
    for a point of the front that is known to be optimal. The limit of the study is as before afterwards.

    A penalised problem has many local optima, and a front of single runs may lie a tenth above what the same optimizer
    finds from a better start. ``starts``: designs to begin with besides that of the study, for the limit that each of
    them comes closest to; a design of the weighted sum of both responses is a good one. ``neighbours``: how often the
    front is then gone through again, up and down, with every point started from the design of the point before it. A
    run that ends better, or meets its limit where the one before did not, takes its place, and a round that changes
    nothing is the last."""
    from toporlogy.optimization.diagnostics import convex_bounds
    c = next((q for q in study.constraints if q.key == constraint), None)
    if c is None:
        raise ValueError(f"{constraint!r} is none of the constraints {[q.key for q in study.constraints]}")
    if neighbours < 0:
        raise ValueError("neighbours: a number of rounds, or 0")
    given: float = c.upper
    rows: list[list[Any]] = []

    def one(limit: float, x0: Any = None) -> tuple[Any, float, int]:
        c.upper = limit
        before = study.n_evaluations
        r = study.run(**run) if x0 is None else study.run(x0, **run)
        return r, convex_bounds(r.x, r.final.f0, r.final.df0, r.final.g, r.final.dg).lower, study.n_evaluations - before

    def rank(r: Any) -> tuple[bool, float]:
        return not r.feasible, float(r.final.f0) if r.feasible else float(r.max_violation)

    def again(k: int, x0: np.ndarray) -> bool:
        """Point ``k`` once more from ``x0``; whether that was better."""
        new, low, n = one(rows[k][0], x0)
        rows[k][3] += n
        a, b = rank(new), rank(rows[k][1])
        if a >= b or (a[0] == b[0] and b[1] - a[1] <= 1e-6 * abs(b[1])):
            return False
        rows[k][1:3] = [new, low]
        return True
    try:
        rows = [[float(e), *one(float(e))] for e in limits]
        at = np.array([q[0] for q in rows])
        for x0 in starts:
            value = float(study.evaluate(np.asarray(x0, float), gradients=False).values[constraint])
            again(int(np.argmin(np.abs(at - value))), np.asarray(x0, float))
        order = list(np.argsort(at, kind="stable"))
        for _ in range(neighbours):
            if not any([again(here, rows[before][1].x) for way in (order, order[::-1])
                        for before, here in zip(way, way[1:], strict=False)]):
                break
    finally:
        c.upper = given
    F = np.array([(float(r.final.f0), float(r.final.values[constraint])) for _, r, _, _ in rows])
    ok = np.array([bool(r.feasible) for _, r, _, _ in rows])
    best = np.zeros(len(rows), bool)
    if ok.any():
        best[ok] = nondominated(F[ok], tol)
    return [FrontPoint(e, (float(f[0]), float(f[1])), bool(r.feasible), r.stationarity, float(low), r.termination, n,
                       not b, r) for (e, r, low, n), f, b in zip(rows, F, best, strict=True)]
