"""Optimizer interface (docs/mimari_plan.md §2).

Problem form: ``min f0(x)`` s.t. ``g_i(x) ≤ 0`` (i = 1…m), ``0 ≤ x ≤ 1``. The study passes plain NumPy arrays.
"""
from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np

__all__ = ["ObjectiveWeight", "ObjectiveWeightWarning", "Optimizer"]


class ObjectiveWeightWarning(RuntimeWarning):
    """The objective outweighed a constraint that can be met; its weight was reduced (:class:`ObjectiveWeight`)."""


class ObjectiveWeight:
    """Keeps the objective of MMA and GCMMA from outweighing the constraints.

    Both let a constraint be violated at the price ``c`` per unit, so that a subproblem always has a solution. If the
    objective is scaled too large, its gradient outweighs that price, and a constraint that could be met is given up,
    in the final design as well. The multiplier of the constraint is then at ``c`` or above.

    That also happens when a constraint cannot be met yet (an infeasible start) or only just, and when the design has
    no influence on it. So the weight changes only if the new design violates the linearised constraint, if the
    constraints could be met in this step, which one more solution without the objective tells, and if either the
    present design meets the constraint or this is the third such step in a row. It then falls by tens until every
    multiplier is below c / 2."""

    def __init__(self) -> None:
        self.reset()

    def reset(self) -> None:
        self.value, self.given_up = 1.0, 0

    def check(self, solve: Callable[[float], tuple[np.ndarray, np.ndarray]], lam: np.ndarray, g: np.ndarray,
              after: np.ndarray, c: float, name: str) -> tuple[float, np.ndarray, np.ndarray] | None:
        """``solve(w)`` solves the subproblem with the objective times w and returns (design, multipliers); ``lam``
        are the multipliers for w = 1, ``g`` the constraints of the present design, ``after`` their linearisation at
        the new one. Returns the factor, the new design and its multipliers, or None if nothing has to change."""
        hit = (lam >= c) & (after > 1e-6)
        if not hit.any() or np.any(solve(0.0)[1] >= c):
            self.given_up = 0
            return None
        self.given_up += 1
        if np.all(g[hit] > 1e-9) and self.given_up < 3:
            return None
        w, x = 1.0, np.zeros(0)
        while np.any(lam >= 0.5 * c) and w > 1e-15:
            w *= 0.1
            x, lam = solve(w)
        self.value, self.given_up = self.value * w, 0
        warnings.warn(f"{name}: the multiplier of a constraint that can be met reached the penalty c = {c:g}; the "
                      f"weight of the objective was reduced by {w:.0e}. Its first value, by which it is divided, was "
                      "probably close to zero", ObjectiveWeightWarning, stacklevel=4)
        return w, x, lam


class Optimizer:
    """Base class.

    ``step(x, f0, df0, g, dg, constraint_fn)`` returns the next design. ``x`` (n,), ``df0`` (n,), ``g`` (m,),
    ``dg`` (m, n). ``constraint_fn(x_new) -> g(x_new)`` (m,) evaluates the constraints without gradients (OC uses it
    in its bisection, SiMPL in its shift search; MMA and GCMMA ignore it). ``reset()`` is called when the problem
    changes discontinuously (a β step).
    """

    name = "optimizer"
    max_constraints: int | None = None
    needs_constraint_fn = False             # True: step() evaluates g(x_new) itself, so constraints must not need U
    # True: step() tests candidates with ``value_fn(x) -> (f0, g)`` (objective and constraints as passed to step, no
    # gradients; one state solve per call). Study.run sets ``value_fn`` before the loop and clears it afterwards.
    needs_value_fn = False
    value_fn: Callable[[np.ndarray], tuple[float, np.ndarray]] | None = None

    def step(self, x: np.ndarray, f0: float, df0: np.ndarray, g: np.ndarray, dg: np.ndarray,
             constraint_fn: Callable[[np.ndarray], np.ndarray] | None = None) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError

    def reset(self) -> None:
        """Forget history (asymptotes, previous iterates)."""

    def kkt_multipliers(self) -> np.ndarray | None:
        """Lagrange multipliers of the last step for ``objective_scale(f0) * f0 + mu^T g`` (g as passed to ``step``),
        or None when the optimizer does not provide them. Used for ``Result.kkt_residual``."""
        return None

    def objective_scale(self, f0: float) -> float:
        """Factor the optimizer applies to the objective in the problem its multipliers refer to."""
        return 1.0

    def restart(self) -> None:
        """Start of a new run (Study.run): forget everything a previous run left. Default: ``reset()``."""
        self.reset()
