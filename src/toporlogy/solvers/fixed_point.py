"""x = G(x) by rounds: two solvers that know only their own half pass their answers to and fro.

Plain rounds shrink the error by the size of G' and grow it where that is larger than one. The rounds can be put together
instead: of all combinations of the last few answers (weights that add up to one) the one with the smallest rest
G(x) − x is taken, and the next round begins at its G (Anderson 1965). For a linear G that is GMRES in another form, and
it converges where plain rounds do not.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np

from toporlogy.references import cite

__all__ = ["RoundsDiverged", "fixed_point"]


class RoundsDiverged(ArithmeticError):
    """The rounds did not reach their tolerance. ``rounds``: the size of the rest after each."""

    def __init__(self, message: str, rounds: Sequence[float]) -> None:
        super().__init__(message)
        self.rounds = list(rounds)


@cite("anderson_1965", note="the rounds put together; written from memory")
def fixed_point(once: Callable[[np.ndarray], np.ndarray], x: np.ndarray, size: Callable[[np.ndarray], float],
                rtol: float = 1e-10, most: int = 50, memory: int = 6) -> tuple[np.ndarray, list[float]]:
    """The ``x`` with ``size(once(x) − x) <= rtol``, and that size after each round. ``memory``: how many answers are put
    together; 0: plain rounds. :class:`RoundsDiverged` after ``most`` rounds or when they grow without a bound."""
    x = np.array(x, float)
    rests: list[np.ndarray] = []
    answers: list[np.ndarray] = []
    log: list[float] = []
    for _ in range(most):
        g = np.asarray(once(x), float)
        f = g - x
        log.append(float(size(f)))
        if log[-1] <= rtol:
            return x, log
        if not np.isfinite(log[-1]) or log[-1] > 1e6 * max(log[0], rtol):
            break
        rests, answers = [*rests, f][-(memory + 1):], [*answers, g][-(memory + 1):]
        if memory and len(rests) > 1:
            dF = np.stack([b - a for a, b in zip(rests, rests[1:], strict=False)], axis=1)
            dG = np.stack([b - a for a, b in zip(answers, answers[1:], strict=False)], axis=1)
            x = g - dG @ np.linalg.lstsq(dF, f, rcond=1e-12)[0]
        else:
            x = g
    raise RoundsDiverged(f"the rounds left a rest of {log[-1]:.1e} after {len(log)}, asked are {rtol:.0e}", log)
