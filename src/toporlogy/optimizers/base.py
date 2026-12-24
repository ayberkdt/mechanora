"""Optimizer interface (docs/mimari_plan.md §2).

Problem form: ``min f0(x)`` s.t. ``g_i(x) ≤ 0`` (i = 1…m), ``0 ≤ x ≤ 1``. The study passes plain NumPy arrays.
"""
from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np

__all__ = ["ObjectiveWeightWarning", "Optimizer", "lighter_objective"]


class ObjectiveWeightWarning(RuntimeWarning):
    """The objective outweighed a constraint that can be met; its weight was reduced (:func:`lighter_objective`)."""


def lighter_objective(solve: Callable[[float], tuple[np.ndarray, np.ndarray]], lam: np.ndarray, c: float,
                      name: str) -> tuple[float, np.ndarray, np.ndarray] | None:
    """Repairs a subproblem in which a multiplier has reached the penalty ``c`` of the artificial variables.

    MMA and GCMMA let a constraint be violated at the price ``c`` per unit, so that a subproblem always has a
    solution. If the objective is scaled too large, its gradient outweighs that price, and a constraint that could be
    met is given up, in the final design as well. ``solve(weight)`` solves the subproblem with the objective times
    ``weight`` and returns (design, multipliers). With the weight 0 it tells whether the constraints can be met at all
    from here: if not (an infeasible start, contradictory constraints), None is returned and nothing changes.
    Otherwise the weight falls by tens until every multiplier is below c / 2."""
    if not np.any(lam >= c) or np.any(solve(0.0)[1] >= c):
        return None
    weight = 1.0
    x = np.zeros(0)
    while np.any(lam >= 0.5 * c) and weight > 1e-15:
        weight *= 0.1
        x, lam = solve(weight)
    warnings.warn(f"{name}: the multiplier of a constraint that can be met reached the penalty c = {c:g}; the weight "
                  f"of the objective was reduced by {weight:.0e}. Its first value, by which it is divided, was probably "
                  "close to zero", ObjectiveWeightWarning, stacklevel=4)
    return weight, x, lam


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
