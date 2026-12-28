"""Continuation schedules: β of the projection, exponent of the interpolation."""
from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import torch

from toporlogy.design.chain import Chain, HeavisideProjection
from toporlogy.design.interp import RAMP, SIMP

__all__ = ["Schedule", "BetaContinuation", "InterpolationContinuation"]


class Schedule:
    """Called after every design update. ``update(iteration, change) -> bool``: True when the problem changed
    (the study then skips its convergence test and resets the optimizer). ``finished`` = continuation done."""

    finished = True

    def update(self, iteration: int, change: float) -> bool:
        return False

    def reset(self) -> None:
        """Back to the initial continuation state; Study.run calls it before the loop."""

    def state(self) -> dict[str, float]:
        return {}

    def limit_of(self, constraint: Any) -> float:
        """The limit that was given for ``constraint``: a schedule may move ``constraint.upper`` during a run."""
        return float(constraint.upper)


class BetaContinuation(Schedule):
    """β ← min(2β, β_max) every ``every`` iterations or when the design change falls to ``tol`` (topo3d rule).

    The counter restarts at every β step. Without a projection link in the chain this schedule does nothing.
    """

    def __init__(self, chain: Chain, beta0: float = 1.0, beta_max: float = 16.0, every: int = 25,
                 tol: float = 0.01) -> None:
        link = chain.find(HeavisideProjection)
        self.proj: HeavisideProjection | None = link if isinstance(link, HeavisideProjection) else None
        self.beta_max, self.every, self.tol = float(beta_max), int(every), float(tol)
        self.beta0 = float(beta0)
        self.reset()

    def reset(self) -> None:
        if self.proj is not None:
            self.proj.beta = self.beta0
        self._count = 0

    @property
    def beta(self) -> float:
        return self.proj.beta if self.proj is not None else float("nan")

    @property
    def finished(self) -> bool:  # type: ignore[override]
        return self.proj is None or self.proj.beta >= self.beta_max

    def update(self, iteration: int, change: float) -> bool:
        if self.proj is None:
            return False
        self._count += 1
        if self.proj.beta < self.beta_max and (self._count >= self.every or change <= self.tol):
            self.proj.beta = min(2.0 * self.proj.beta, self.beta_max)
            self._count = 0
            return True
        return False

    def state(self) -> dict[str, float]:
        # no projection: no β to report (a NaN column would reach history.jsonl as a non-standard NaN token)
        return {"beta": self.beta} if self.proj is not None else {}


class InterpolationContinuation(Schedule):
    """The exponent ``p`` of SIMP or ``q`` of RAMP through ``values``: the next one every ``every`` iterations or when
    the design change falls to ``tol``.

    A minimum of the final interpolation reached from the uniform start is often a poor local one; the first values make
    the problem easier (p = 1 for stiffness: convex; a large q for channel flow: grey material is almost as open as the
    fluid) and lead to a better one. Which optimum is found still depends on the values: it is a heuristic, not a
    guarantee. Check: docs/foundations/prereg/TMD_T3b_continuation.md.
    """

    def __init__(self, interp: torch.nn.Module, values: Sequence[float], every: int = 50, tol: float = 0.01) -> None:
        if not isinstance(interp, (SIMP, RAMP)):
            raise ValueError(f"interpolation continuation: SIMP or RAMP interpolation only, got "
                             f"{type(interp).__name__}")
        self.interp, self.name = interp, "penal" if isinstance(interp, SIMP) else "q"
        self.values = [float(v) for v in values]
        low = 1.0 if self.name == "penal" else 0.0
        if not self.values or not all(math.isfinite(v) and v >= low for v in self.values):
            raise ValueError(f"interpolation continuation: values must be finite numbers >= {low:g} ({self.name}), got "
                             f"{list(values)}")
        if every < 1:
            raise ValueError(f"interpolation continuation: every must be >= 1, got {every}")
        self.every, self.tol = int(every), float(tol)
        self.reset()

    def _set(self, step: int) -> None:
        self._step, self._count = step, 0
        setattr(self.interp, self.name, self.values[step])

    def reset(self) -> None:
        self._set(0)

    @property
    def finished(self) -> bool:  # type: ignore[override]
        return self._step == len(self.values) - 1

    def update(self, iteration: int, change: float) -> bool:
        self._count += 1
        if self.finished or (self._count < self.every and change > self.tol):
            return False
        self._set(self._step + 1)
        return True

    def state(self) -> dict[str, float]:
        return {self.name: self.values[self._step]}
