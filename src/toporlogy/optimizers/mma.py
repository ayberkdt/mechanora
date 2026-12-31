"""Method of moving asymptotes for ``min f0`` s.t. ``g_i ≤ 0`` (i = 1…m, any m ≥ 1), ``0 ≤ x ≤ 1``.

No new derivation: the two validated pieces of the repository are reused unchanged,

* :func:`toporlogy.optimizers._mma_core.mma_asymptote` — asymptote update (k ≤ 2: x ± asyinit; then ×asyincr /
  ×asydecr on (non-)oscillation, clipped to [asymin, asymax] from x);
* :func:`toporlogy.optimizers._mma_core.mma_multi` — convex subproblem with m constraints, dual maximised by
  L-BFGS-B (artificial variables y_i with c = 1000, d = 1; albefa = 0.1, raa0 = 1e-5).

Defaults and why
----------------
``move = 0.2``
    the move limit of the legacy 2-D driver's MMA path (the oracle in tests/toporlogy) and of the OC
    update of the legacy voxel driver. Stress-constrained problems typically use 0.05-0.1 (and shrink it as 2/β
    at high projection sharpness); ``move`` is a plain attribute, so a schedule may change it during a run.
``asyinit, asydecr, asyincr = 0.5, 0.7, 1.2``
    the values every MMA call in the repository passes (``topopt``, ``topo3d.optimize_stress``, ``stress3d``),
    which are the coefficients of Svanberg's 2007 code as ported in mmapy (see the ``svanberg_1987`` reference note).
``normalise = "first"``
    the objective is divided by |f0| of the first step after each :meth:`MMA.reset` (``topopt`` divides by c0 of the
    first iteration; here the scale restarts at every β step, when the problem changes). ``"current"`` divides by
    max(|f0|, 1e-9) at every step (the convention of ``topo3d.optimize_stress``); ``None`` uses f0 as given.
    MMA is not scale-invariant (raa0 and the y penalty c are absolute), so f0 = O(1) keeps the defaults meaningful.
    A first value close to zero (an output displacement, a difference) makes the objective so heavy that constraints
    are given up; the weight is then reduced (:class:`~toporlogy.optimizers.base.ObjectiveWeight`,
    ``docs/foundations/prereg/SC5_objective_weight.md``). Not with ``None``.

Constraints are passed through as the study gives them (``Constraint.g`` is already a relative violation for a
volume bound), so their scale is the caller's choice.

``settle = 4``
    A variable whose optimum lies inside its bounds and is touched by no active constraint has a derivative that goes to
    zero there. The approximation has no curvature of its own then: its minimum lies at the move limit
    ``albefa`` from the asymptote, 0.9 times the distance of the asymptote away, however small the derivative is. With
    the asymptotes held at ``asymin`` = 0.01 from x the variable swings around its optimum for ever, on
    ``min (x − 0.2)²`` with the amplitude 0.0043. A variable that has turned round this many times in a row therefore
    may have its asymptotes closer: the least distance shrinks by ``asydecr`` with every further turn and grows back by
    ``asyincr`` when the variable goes on. Its approximations also get at least the second derivative that the gradients
    of the last two steps show, so its next step is that of a secant. Variables that do not swing, or whose asymptotes
    are not yet at ``asymin``, keep the rule of the 2007 code; ``settle = 0`` keeps it for all.

Limitation: MMA is not globally convergent, with or without this. A step may raise the objective, and only GCMMA checks
its approximations.

:meth:`MMA.reset` forgets the asymptotes, the two previous iterates, the iteration counter and the objective scale;
:class:`toporlogy.optimization.study.Study` calls it at every β step (the old drivers do the same, ``stress3d``: "the
MMA asymptotes are reset at every change").
"""
from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np

from toporlogy.optimizers._mma_core import mma_asymptote, mma_multi
from toporlogy.references import cite
from toporlogy.optimizers.base import ObjectiveWeight, Optimizer

__all__ = ["MMA", "MMASubproblemWarning"]

_NORMALISE = ("first", "current", None)
_NEAREST = 1e-10                                       # of the range of a variable: the asymptotes come no nearer


@cite("svanberg_1987", note="asymptotes (topology.mma_asymptote) and m-constraint subproblem "
                            "(stress_topo.mma_multi, dual by L-BFGS-B); coefficients of Svanberg's 2007 code via mmapy")
class MMASubproblemWarning(RuntimeWarning):
    """The dual of an MMA subproblem did not converge (L-BFGS-B stopped early AND the dual's projected gradient is
    above ``MMA.dual_tol`` · (1 + max|g|)); the step uses the last multipliers."""


class MMA(Optimizer):
    """MMA with any number of constraints.

    Parameters
    ----------
    move : float
        Subproblem move limit (fraction of xmax − xmin = 1), 0 < move ≤ 1.
    asyinit, asydecr, asyincr, asymin, asymax : float
        Asymptote coefficients (:func:`toporlogy.optimizers._mma_core.mma_asymptote`).
    albefa, raa0, c, d : float
        Subproblem constants (:func:`toporlogy.optimizers._mma_core.mma_multi`).
    normalise : {"first", "current", None}
        Objective scaling (module notes).

    Attributes
    ----------
    k : int
        Steps since the last reset.
    last_lambda : numpy.ndarray
        Subproblem multipliers of the last step (m,).
    weight : ObjectiveWeight
        ``weight.value`` is 1 unless the objective outweighed a constraint since the last reset (module notes).
    """

    name = "MMA"
    max_constraints = None

    def __init__(self, move: float = 0.2, asyinit: float = 0.5, asydecr: float = 0.7, asyincr: float = 1.2,
                 asymin: float = 0.01, asymax: float = 10.0, albefa: float = 0.1, raa0: float = 1e-5,
                 c: float = 1000.0, d: float = 1.0, normalise: str | None = "first", settle: int = 4) -> None:
        if not 0 < move <= 1:
            raise ValueError("0 < move ≤ 1 is required")
        if settle < 0:
            raise ValueError("settle: a number of turns, or 0")
        if normalise not in _NORMALISE:
            raise ValueError(f"normalise: one of {_NORMALISE}")
        if not (0 < asydecr < 1 < asyincr and 0 < asymin < asyinit < asymax):
            raise ValueError("need 0 < asydecr < 1 < asyincr and 0 < asymin < asyinit < asymax")
        self.move = float(move)
        self.asyinit, self.asydecr, self.asyincr = float(asyinit), float(asydecr), float(asyincr)
        self.asymin, self.asymax = float(asymin), float(asymax)
        self.albefa, self.raa0, self.c, self.d = float(albefa), float(raa0), float(c), float(d)
        self.normalise, self.settle = normalise, int(settle)
        self.n_resets = -1                                  # counts reset() calls after construction
        self.subproblem_failures = 0                        # dual solves that did not converge (this run)
        # residual test of the dual (MMASubproblemWarning), in units of g: 25 × the worst successful solve measured
        # (4.06e-8, _mma_core.mma_multi) and 1e-3 × the default run.feasibility_tol
        self.dual_tol = 1e-6
        self.last_subproblem: dict = {}
        self.weight = ObjectiveWeight()
        self.reset()

    def kkt_multipliers(self) -> np.ndarray | None:
        """Dual solution of the last subproblem (normalised objective, constraints as passed)."""
        return self.last_lambda.copy() if self.last_lambda.size else None

    def objective_scale(self, f0: float) -> float:
        first = float(self.f0_scale) if self.f0_scale is not None else 1.0
        return self.weight.value * (1.0 / max(abs(f0), 1e-9) if self.normalise == "current" else first)

    def restart(self) -> None:
        """New run: ``reset()`` and count the resets of this run only (n_resets = β steps of the run)."""
        self.reset()
        self.n_resets = 0
        self.subproblem_failures = 0

    def reset(self) -> None:
        """Forget asymptotes, previous iterates, the step counter and the objective scale."""
        self.k = 0
        self.xold1: np.ndarray | None = None
        self.xold2: np.ndarray | None = None
        self.low: np.ndarray | None = None
        self.upp: np.ndarray | None = None
        self.turns: np.ndarray | None = None                       # how often in a row each variable has turned round
        self.near: np.ndarray | None = None                          # least distance of its asymptotes
        self.before: np.ndarray | None = None                        # gradients of the last step, (1 + m, n)
        self.f0_scale: float | None = None
        self.weight.reset()
        self.last_lambda: np.ndarray = np.zeros(0)
        self.n_resets += 1

    def _scale(self, f0: float) -> float:
        if self.normalise is None:
            return 1.0
        if self.normalise == "current":
            return 1.0 / max(abs(f0), 1e-9)
        if self.f0_scale is None:
            self.f0_scale = 1.0 / abs(f0) if abs(f0) > 1e-300 else 1.0
        return self.f0_scale

    def _least(self, x: np.ndarray, xold1: np.ndarray, xold2: np.ndarray) -> np.ndarray | float:
        """Least distance of the asymptotes of every variable (module notes, ``settle``)."""
        if not self.settle:
            return self.asymin
        if self.turns is None or self.near is None:
            self.turns, self.near = np.zeros(x.size, np.int64), np.full(x.size, self.asymin)
        way = (x - xold1) * (xold1 - xold2)
        self.turns = np.where(way < 0, self.turns + 1, 0)
        self.near = np.where(self.turns >= self.settle, np.maximum(self.near * self.asydecr, _NEAREST),
                             np.minimum(self.near * self.asyincr, self.asymin))
        return self.near

    def _curvature(self, x: np.ndarray, xold1: np.ndarray, now: np.ndarray) -> np.ndarray | None:
        """Second derivatives of objective and constraints along the last step, for the variables that swing with
        asymptotes as near as the plain rule lets them come."""
        if self.turns is None or self.before is None or self.before.shape != now.shape or self.low is None:
            return None
        on = (self.turns >= self.settle) & (x - self.low <= self.asymin * (1.0 + 1e-9)) & (np.abs(x - xold1) > 0.0)
        if not on.any():
            return None
        out = np.zeros_like(now)
        out[:, on] = np.maximum((now[:, on] - self.before[:, on]) / (x - xold1)[on], 0.0)
        return out

    def step(self, x: np.ndarray, f0: float, df0: np.ndarray, g: np.ndarray, dg: np.ndarray,
             constraint_fn: Callable[[np.ndarray], np.ndarray] | None = None) -> np.ndarray:
        x = np.asarray(x, float)
        n = x.size
        df0 = np.asarray(df0, float).reshape(n)
        g = np.atleast_1d(np.asarray(g, float)).reshape(-1)
        dg = np.atleast_2d(np.asarray(dg, float))
        if g.size < 1:
            raise ValueError("MMA needs at least one constraint (pass e.g. a volume bound)")
        if dg.shape != (g.size, n):
            raise ValueError(f"dg has shape {dg.shape}, expected ({g.size}, {n})")
        if self.xold1 is not None and self.xold1.shape != x.shape:
            raise ValueError("design size changed without reset()")
        self.k += 1
        if self.xold1 is None or self.xold2 is None:
            self.xold1, self.xold2 = x.copy(), x.copy()
        xmin, xmax = np.zeros(n), np.ones(n)
        self.low, self.upp = mma_asymptote(self.k, x, self.xold1, self.xold2, self.low, self.upp, xmin, xmax,
                                           self.asyinit, self.asydecr, self.asyincr,
                                           self._least(x, self.xold1, self.xold2), self.asymax)
        info: dict = {}
        df = df0 * self._scale(f0) * self.weight.value
        now = np.vstack([df0, dg])
        bent = self._curvature(x, self.xold1, now)

        def solve(weight: float) -> tuple[np.ndarray, np.ndarray]:
            more = None if bent is None else bent * np.r_[self._scale(f0) * self.weight.value * weight,
                                                          np.ones(g.size)][:, None]
            return mma_multi(x, xmin, xmax, self.low, self.upp, df * weight, g, dg, move=self.move,  # type: ignore[arg-type]
                             albefa=self.albefa, raa0=self.raa0, c=self.c, d=self.d, info=info, curvature=more)
        xnew, lam = solve(1.0)
        if self.normalise is not None:
            first = dict(info)
            lighter = self.weight.check(solve, lam, g, g + dg @ (xnew - x), self.c, "MMA")
            if lighter is None:
                info = first
            else:
                xnew, lam = lighter[1:]
        self.last_subproblem = info
        tol = self.dual_tol * (1.0 + float(np.max(np.abs(g))))
        if not info.get("success", True) and info.get("residual", np.inf) > tol:
            self.subproblem_failures += 1
            warnings.warn(f"MMA step {self.k}: the subproblem dual did not converge ({info.get('message')}, "
                          f"{info.get('nit')} L-BFGS-B iterations, residual {info.get('residual'):.2e} > {tol:.1e}); "
                          f"the step uses the last multipliers", MMASubproblemWarning, stacklevel=2)
        self.xold2, self.xold1, self.before = self.xold1, x.copy(), now
        self.last_lambda = np.asarray(lam, float)
        return np.clip(xnew, 0.0, 1.0)
