"""An analysis with numbers that scatter: how often its limits are missed, and which numbers matter.

``python -m toporlogy analyse FILE --scatter`` draws the numbers of the section ``scatter``
(:mod:`toporlogy.configuration.scatter_section`), runs the whole file with each draw, and says for every limit

* the share of the draws that miss it, with the Clopper-Pearson interval of 95 %. A limit is missed when its reserve
  factor is below 1. A draw that fails, or has no number, counts as missed; nothing is left out;
* the verdict against ``probability``: PASS if the upper end of the interval is not above it, FAIL if the lower end is,
  UNVERIFIED in between, and then how many draws would be needed if none of them missed;
* mean, standard deviation and quantiles of its value, the quantiles with intervals from order statistics; a quantile
  with fewer than ten draws beyond it is marked as not reliable;
* the rank correlation of its reserve with every number, and the *partial* one, with the linear effect of the other
  numbers (in ranks) taken out of both. Numbers that are correlated share their plain correlations; the partial ones
  tell them apart. Shares of the variance (Sobol) are not given: they have no meaning for numbers that move together.

This is the scatter of the input. The error of the mesh is in every draw the same way, and what the model leaves out is
in none of them. ``digest`` is that of the draws and the values, so that a result can be told from another one.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import stats

from toporlogy.configuration.analysis import Analysis, read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.scatter_section import Scatter, put
from toporlogy.core.digest import digest
from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED
from toporlogy.execution.analyse import run_analysis
from toporlogy.optimization.uq import exceedance_probability, quantile_estimate

__all__ = ["ScatterStudy", "describe_scatter", "draws_needed", "partial_ranks", "shares_of_the_input",
           "study_scatter"]

QUANTILES = (0.05, 0.5, 0.95)


def draws_needed(probability: float, level: float = 0.95) -> int:
    """Draws of which none may miss a limit for the upper end of the Clopper-Pearson interval to reach
    ``probability``."""
    return math.ceil(math.log(0.5 * (1.0 - level)) / math.log1p(-probability))


def partial_ranks(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rank correlations of ``y`` (n,) with the columns of ``X`` (n, d), and the partial ones (module notes)."""
    R = np.column_stack([stats.rankdata(X[:, j]) for j in range(X.shape[1])])
    R, r = R - R.mean(axis=0), stats.rankdata(y) - (len(y) + 1) / 2.0
    size = np.linalg.norm(r)
    if not size > 0.0:
        return np.zeros(X.shape[1]), np.zeros(X.shape[1])
    plain = R.T @ r / (np.linalg.norm(R, axis=0) * size)
    part = np.zeros(X.shape[1])
    for j in range(X.shape[1]):
        others = np.delete(R, j, axis=1)
        a, b = (v - others @ np.linalg.lstsq(others, v, rcond=None)[0] if others.shape[1] else v for v in (R[:, j], r))
        s = np.linalg.norm(a) * np.linalg.norm(b)
        part[j] = float(a @ b / s) if s > 1e-12 * size * np.linalg.norm(R[:, j]) else 0.0
    return plain, part


@dataclass
class ScatterStudy:
    """``draws`` (n, places), ``values`` and ``reserves`` (n, limits), what ``failed``, and what is ``told`` of it."""

    scatter: Scatter
    draws: np.ndarray
    values: np.ndarray
    reserves: np.ndarray
    failed: dict[int, str]
    told: dict[str, Any]


def study_scatter(a: Analysis, say: Callable[[str], None] = lambda s: None) -> ScatterStudy:
    """See the module notes."""
    s = a.spec["scatter"]
    if s is None:
        raise ConfigError("the file does not say which of its numbers scatter", "scatter")
    if not a.spec["limits"]:
        raise ConfigError("a study of the scatter is about limits; the file has none", "limits")
    if a.spec["solve"]["error"] is not None:
        raise ConfigError("would make another mesh for every draw; give mesh.size and leave it out", "solve.error")
    X = s.draw()
    n, m = len(X), len(a.spec["limits"])
    values, reserves, failed, names = np.full((n, m), np.nan), np.zeros((n, m)), dict[int, str](), list[str]()
    for i, row in enumerate(X):
        raw = {k: copy.deepcopy(v) for k, v in a.raw.items() if k != "scatter"}
        for place, v in zip(s.places, row, strict=True):
            put(raw, place, float(v))
        try:
            limits = run_analysis(read_analysis(raw, a.folder)).summary["limits"]
        except (ConfigError, ValueError, ArithmeticError, RuntimeError) as e:          # a draw that fails is a miss
            failed[i] = f"{type(e).__name__}: {e}"
            continue
        names = [q["what"] for q in limits]
        for j, q in enumerate(limits):
            values[i, j] = math.nan if q["value"] is None else float(q["value"])
            # no reserve: nothing pushes towards the limit, or there is no number
            none = math.inf if q["verdict"] == PASS else 0.0
            reserves[i, j] = none if q["reserve"] is None else float(q["reserve"])
        if (i + 1) % max(1, n // 10) == 0:
            say(f"{i + 1} of {n} draws")
    told = {"samples": n, "seed": s.seed, "probability": s.probability, "places": list(s.places),
            "specimens": None if s.specimens is None else len(s.specimens.X), "failed": len(failed),
            "first failure": next(iter(failed.values()), None),
            "digest": digest({"places": list(s.places), "draws": X, "values": np.nan_to_num(values, nan=-1e300)}),
            "limits": [_judged(names[j] if names else f"limit {j + 1}", values[:, j], reserves[:, j], X, s)
                       for j in range(m)]}
    return ScatterStudy(s, X, values, reserves, failed, told)


def _judged(what: str, v: np.ndarray, reserve: np.ndarray, X: np.ndarray, s: Scatter) -> dict[str, Any]:
    miss = exceedance_probability(-reserve, -1.0)
    verdict = PASS if miss.ci_high <= s.probability else FAIL if miss.ci_low > s.probability else UNVERIFIED
    need = draws_needed(s.probability)
    why = "" if verdict != UNVERIFIED else f"{len(v)} draws leave {miss.ci_low:.2g} to {miss.ci_high:.2g}" + (
        f"; {need} without a miss would do" if miss.value == 0.0 else "")
    there = v[np.isfinite(v)]
    q = [quantile_estimate(there, a) for a in QUANTILES] if len(there) == len(v) else []
    finite = np.isfinite(reserve)
    plain, part = partial_ranks(X[finite], reserve[finite]) if finite.sum() > X.shape[1] + 3 else (
        np.zeros(X.shape[1]),) * 2
    return {"what": what, "missed": miss.value, "interval": [miss.ci_low, miss.ci_high], "verdict": verdict, "why": why,
            "mean": float(there.mean()) if len(there) else None,
            "deviation": float(there.std(ddof=1)) if len(there) > 1 else None,
            "quantiles": [{"at": a, "value": e.value, "from": _end(e.ci_low), "to": _end(e.ci_high), "reliable":
                           e.reliable} for a, e in zip(QUANTILES, q, strict=False)],
            "reserve": {"least": float(reserve.min()), "median": _end(float(np.median(reserve)))},
            "influence": [{"place": p, "rank": float(a), "partial": float(b)}
                          for p, a, b in zip(s.places, plain, part, strict=True)]}


def _end(v: float) -> float | None:
    return v if math.isfinite(v) else None


def shares_of_the_input(s: ScatterStudy, fine: list[dict[str, Any]]) -> list[float | None]:
    """For every limit the largest distance of the 2.5 and 97.5 % quantiles of its value from that of the run ``fine``
    without scatter: a share of an error budget. None if a draw has no number."""
    out: list[float | None] = []
    for j, q in enumerate(fine):
        v = s.values[:, j]
        out.append(None if q["value"] is None or not np.isfinite(v).all() else float(
            np.abs(np.quantile(v, [0.025, 0.975]) - q["value"]).max()))
    return out


def describe_scatter(t: Mapping[str, Any]) -> list[str]:
    """The study as text for the terminal."""
    more = f", {t['failed']} failed ({t['first failure']})" if t["failed"] else ""
    out = [f"scatter: {t['samples']} draws of {', '.join(t['places'])}{more}"]
    for q in t["limits"]:
        a, b = q["interval"]
        out.append(f"{q['verdict']}: {q['what']} missed in {100 * q['missed']:.3g} % of the draws ({100 * a:.2g} to "
                   f"{100 * b:.2g} %), allowed {100 * t['probability']:.3g} %" + (f"; {q['why']}" if q["why"] else ""))
        most = sorted(q["influence"], key=lambda v: -abs(v["partial"]))[:3]
        out.append("  matters most for its reserve: " + ", ".join(f"{v['place']} ({v['partial']:+.2f})" for v in most))
    return out
