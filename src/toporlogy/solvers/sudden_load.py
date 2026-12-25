"""The largest load that an elastic system survives when it comes suddenly and stays.

A shallow arch or a thin shell under a slowly growing load snaps at the limit point of its equilibrium path. When the
same load is there at once, the structure swings beyond its new position, and it can snap at a smaller load, for one
degree of freedom and no damping where the energy that it has reaches the top of the hill between the two positions
(:func:`energy_limit`). For more degrees of freedom the energy may go elsewhere and the load is higher; it is found by
following the motion for a while under loads that are bisected (:func:`sudden_load_limit`). The answer belongs to the
time that was followed: a longer one can only lower it.
"""
from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.integrate as sint

from toporlogy.solvers.periodic import NonlinearSystem

__all__ = ["SuddenLoad", "energy_limit", "motion_from_rest", "sudden_load_limit"]


@dataclass(frozen=True)
class SuddenLoad:
    """``survived`` and ``failed``: factors of the load that enclose the limit; ``largest`` value of the measure under
    the first; ``runs``: motions that were followed."""

    survived: float
    failed: float
    largest: float
    runs: int


def motion_from_rest(system: NonlinearSystem, load: Any, end: float,
                     stop: Callable[[np.ndarray], bool] | None = None, rtol: float = 1e-9,
                     history: Callable[[float], float] | None = None) -> tuple[np.ndarray, np.ndarray, bool]:
    """(times, q (n, nt), whether it stopped early) of the motion from rest under ``load`` (n,) times ``history(t)``
    (None: 1 from the start), until ``end`` or until ``stop(q)``."""
    n, p, Mi = system.n, np.asarray(load, float), np.linalg.inv(system.M)

    def rhs(t: float, y: np.ndarray) -> np.ndarray:
        q, v = y[:n], y[n:]
        f = system.C @ v + system.K @ q
        if system.force is not None:
            f = f + system.force(q[:, None], v[:, None], np.zeros(1))[:, 0]
        return np.concatenate([v, Mi @ ((p if history is None else p * history(t)) - f)])

    def leave(t: float, y: np.ndarray) -> float:
        return -1.0 if stop is not None and stop(y[:n]) else 1.0
    leave.terminal = True                                                                   # type: ignore[attr-defined]
    top = math.sqrt(max(float(np.linalg.eigvals(Mi @ system.K).real.max()), 1e-300))
    s = sint.solve_ivp(rhs, (0.0, float(end)), np.zeros(2 * n), method="DOP853", rtol=rtol, atol=1e-12, events=leave,
                       max_step=1.5 / top)
    if s.status < 0:
        raise RuntimeError(f"the motion could not be followed: {s.message}")
    return s.t, s.y[:n], s.status == 1


def sudden_load_limit(system: NonlinearSystem, load: Any, measure: Any, level: float, end: float, lo: float, hi: float,
                      tol: float = 1e-3) -> SuddenLoad:
    """Bisects the factor of the sudden ``load`` (n,) between ``lo``, which the system survives, and ``hi``, which it
    does not: failure means that ``measure`` · q passes ``level`` within the time ``end``."""
    m, p = np.asarray(measure, float), np.asarray(load, float)
    runs = 0

    def fails(f: float) -> tuple[bool, float]:
        nonlocal runs
        runs += 1
        _, q, left = motion_from_rest(system, f * p, end, lambda x: float(m @ x) > level)
        return left, float((m @ q).max())
    (one, a), (two, _) = fails(lo), fails(hi)
    if one or not two:
        raise ValueError(f"the limit does not lie between {lo:.6g} and {hi:.6g}: the measure "
                         + (f"passes {level:.4g} at the first" if one else f"stays below {level:.4g} at the second"))
    while hi - lo > tol * hi:
        c = 0.5 * (lo + hi)
        left, x = fails(c)
        if left:
            hi = c
        else:
            lo, a = c, x
    return SuddenLoad(lo, hi, a, runs)


def energy_limit(energy: np.ndarray, load: float = 1.0) -> tuple[float, float]:
    """(static, sudden) limits of the factor p of the ``load`` for one degree of freedom with the strain energy
    Σ_j ``energy``[j] q^j: the load at the first maximum of the force, and the load at which Σ e_j q^j − p q comes back
    to zero at a maximum of the potential."""
    W = np.polynomial.Polynomial(np.asarray(energy, float))
    first = [float(r.real) for r in np.asarray(W.deriv(2).roots(), complex) if abs(r.imag) < 1e-10 and r.real > 0.0]
    # sudden: W(q) = p q and W'(q) = p, so that q W' − W = 0
    back = np.polynomial.Polynomial([0.0, 1.0]) * W.deriv() - W
    second = [float(r.real) for r in np.asarray(back.roots(), complex) if abs(r.imag) < 1e-8 and r.real > 1e-9]
    if not first or not second:
        raise ValueError("this energy has no hill to climb over: the force grows all the way")
    return float(W.deriv()(min(first))) / load, float(W.deriv()(min(second))) / load
