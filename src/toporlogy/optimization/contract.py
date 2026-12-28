"""What holds for every response of a :class:`~toporlogy.optimization.study.Study`, whatever the physics
(``docs/foundations/prereg/FD_O01_responses.md``).

**A response says what it is** (:class:`~toporlogy.optimization.responses.Meaning`): its dimension, where it has no
derivative or two, and what it takes for granted. :func:`describe_responses` lists that for a study.

**A derivative is held to the values.** :func:`check_responses` evaluates a study along random directions, on both sides
of a design, and compares every gradient with what the values do. It reads the same values for the kind of the design
(:func:`toporlogy.optimization.events.classify`): the gradient at a kink is that of one side, and a kink that a response
did not announce is an error of its description. A response that lost its connection to the design would hand an
optimizer the gradient zero, which looks like an optimum; the study raises
:class:`~toporlogy.optimization.events.DerivativeRefused` instead.

**A number belongs to a model.** :func:`model_digest` is one short name for everything that a value depends on beside
the design: the part, its supports, loads, materials, filters, interpolation, limits, the parameters of the responses. A
result carries the digest of its study, a checkpoint too; :func:`confirm_result` calculates the returned design again
and refuses a result of another model (:class:`ModelChanged`). What a run changes itself (counters, scales taken at a
first evaluation, the present sharpness of a projection) does not count, nor do the solver and the optimizer: they
decide how exact a value is and which design is found, not what the numbers mean. A class names such attributes in
``not_the_model``; private ones (with a leading underscore) never count. A physics whose objects carry the present
design, such as the sections of a frame that is sized, has a context ``at_rest()`` that puts one fixed design there
while the digest is taken. A function has no digest; the names of those met are given with it (``left_out``). """
from __future__ import annotations

import contextlib
import functools
import math
import types
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import scipy.sparse as sp
import torch

from toporlogy.core.digest import digest
from toporlogy.optimization.events import classify
from toporlogy.optimization.responses import Meaning
from toporlogy.references import cite

__all__ = ["Confirmed", "ModelChanged", "ModelDigest", "ResponseCheck", "ResponseRow", "check_responses",
           "confirm_result", "describe_responses", "model_digest"]


class ModelChanged(ValueError):
    """A number of one model was used with another."""


# ------------------------------------------------------------------------------------------------- what the study says
@dataclass(frozen=True)
class ResponseRow:
    """One response of a study: its ``name`` in the results, its ``role`` (objective, constraint), the limit."""

    name: str
    role: str
    meaning: Meaning
    upper: float | None = None


def describe_responses(study: Any) -> list[ResponseRow]:
    """The responses of a study and what they are; the assumptions of the physics come first in every row."""
    own = tuple(getattr(study.physics, "assumes", ())) + tuple(getattr(study.interp, "assumes", ()))
    rows = [(study.objective.name, "objective", study.objective, None)] + [
        (c.key, "constraint", c.response, float(c.upper)) for c in study.constraints]
    out = []
    for name, role, r, upper in rows:
        m = getattr(r, "meaning", Meaning())
        out.append(ResponseRow(name, role, Meaning(m.quantity, m.derivative, m.where, tuple(dict.fromkeys(
            own + m.assumes))), upper))
    return out


# ------------------------------------------------------------------------------------------------- one name for a model
@dataclass(frozen=True)
class ModelDigest:
    """``value``: the digest; ``left_out``: functions and other objects without one, by their place in the study."""

    value: str
    left_out: tuple[str, ...] = ()

    def __str__(self) -> str:
        return self.value


# what a run writes into the objects of a study, and what does not change a value
_OF_A_RUN = frozenset({
    "solver", "recorder", "torch_threads", "checkpoint_every", "last_values", "last_max", "last_aggregate",
    "last_solid_ratio", "last_paths", "last", "found", "correction", "model_epoch", "history", "n_evaluations"})
_COUNTED = ("n_solves", "n_factorizations", "n_factor", "n_eigen_solves", "n_adjoint_solves", "n_updates",
            "n_published")


def _skip(name: str) -> bool:
    return name.startswith(("_", "last_")) or name in _OF_A_RUN or name.endswith(_COUNTED)


def _content(x: Any, at: str, seen: dict[int, str], left_out: list[str], state: frozenset[str]) -> Any:
    """``x`` as numbers, texts, lists and tables; an object is its type and its public attributes."""
    if x is None or isinstance(x, str | bytes | bool | int | np.integer | np.bool_):
        return x
    if isinstance(x, float | complex | np.number):
        return x if np.isfinite(x) else repr(x)
    if isinstance(x, torch.Tensor):
        x = x.detach().cpu().numpy()
    if isinstance(x, np.ndarray):
        if x.dtype == object:
            return [_content(v, at, seen, left_out, state) for v in x.ravel()]
        return x if x.dtype.kind not in "fc" or np.isfinite(x).all() else [np.nan_to_num(x), np.isnan(x), np.isinf(x)]
    if sp.issparse(x):
        return x
    if isinstance(x, torch.dtype | torch.device | type | range):
        return str(x)
    if id(x) in seen:
        return f"as {seen[id(x)]}"
    seen[id(x)] = at
    if isinstance(x, Mapping):
        return {str(k): _content(v, f"{at}.{k}", seen, left_out, state) for k, v in x.items()}
    if isinstance(x, set | frozenset):
        return sorted(str(v) for v in x)
    if isinstance(x, Sequence):
        return [_content(v, f"{at}.{i}", seen, left_out, state) for i, v in enumerate(x)]
    kind = f"{type(x).__module__}.{type(x).__qualname__}"
    if isinstance(x, torch.nn.Module):
        own = {k: v for k, v in vars(x).items() if k not in ("training", "forward", "call_super_init", "dump_patches")}
        own |= {**x._parameters, **x._buffers, **x._modules}
    elif isinstance(x, types.FunctionType | types.MethodType | types.BuiltinFunctionType | functools.partial):
        left_out.append(at)
        return f"function {getattr(x, '__qualname__', kind)}"
    elif hasattr(x, "__dict__"):
        own = dict(vars(x))
    else:
        own = {k: getattr(x, k) for k in getattr(type(x), "__slots__", ()) if hasattr(x, k)}
        if not own:
            left_out.append(at)
    run = {*getattr(x, "not_the_model", ()), "not_the_model"} | state
    out = {k: _content(v, f"{at}.{k}", seen, left_out, state) for k, v in sorted(own.items())
           if not (_skip(k) or k in run or isinstance(getattr(type(x), k, None), functools.cached_property))}
    return {"kind": kind, "with": out}


def model_digest(study: Any) -> ModelDigest:
    """The digest of everything that a value of ``study`` depends on beside the design (module notes)."""
    state = frozenset(study.schedule.state())
    seen: dict[int, str] = {}
    left_out: list[str] = []
    parts = {"part": study.domain, "physics": study.physics, "loads": study.F, "chain": list(study.chain.links),
             "interpolation": study.interp, "objective": study.objective,
             "constraints": [{"constraint": c, "upper": study.schedule.limit_of(c)} for c in study.constraints],
             "schedule": study.schedule}
    moves = ("chain", "interpolation", "schedule")
    with getattr(study.physics, "at_rest", contextlib.nullcontext)():
        table = {k: _content(v, k, seen, left_out, state if k in moves else frozenset()) for k, v in parts.items()}
    return ModelDigest(digest(table), tuple(left_out))


# ------------------------------------------------------------------------------------------------- a result, once more
@dataclass(frozen=True)
class Confirmed:
    """A value of a result and the same calculated anew. ``holds``: within its limit (None for the objective)."""

    name: str
    stored: float
    again: float
    upper: float | None = None
    holds: bool | None = None

    @property
    def error(self) -> float:
        """Relative difference of the two."""
        return abs(self.again - self.stored) / max(abs(self.stored), abs(self.again), 1e-300)


def confirm_result(study: Any, result: Any, tol: float = 1e-8) -> list[Confirmed]:
    """Calculate the returned design of ``result`` again and compare all its values. :class:`ModelChanged` when the
    result belongs to another model or to another state of the continuation, or when a value differs by more than
    ``tol`` (relative; an iterative solver needs more than the default)."""
    now = model_digest(study).value
    if getattr(result, "model", "") and result.model != now:
        raise ModelChanged(f"the result belongs to the model {result.model}, the study is {now}")
    state = {k: float(v) for k, v in study.schedule.state().items()}
    if getattr(result, "state", None) and result.state != state:
        raise ModelChanged(f"the result belongs to {result.state}, the continuation stands at {state}")
    ev = study.evaluate(result.x, gradients=False)
    rows = [Confirmed(study.objective.name, float(result.objective), ev.f0)]
    for c in study.constraints:
        v, room = ev.values[c.key], (result.feasibility_tol or 0.0) * max(abs(c.upper), 1e-12)
        rows.append(Confirmed(c.key, float(result.constraint_values[c.key]), v, float(c.upper), v <= c.upper + room))
    bad = [r for r in rows if r.error > tol and abs(r.again - r.stored) > 1e-300]
    if bad:
        raise ModelChanged("; ".join(f"{r.name}: {r.stored:.10g} in the result, {r.again:.10g} calculated again"
                                     for r in bad))
    return rows


# ------------------------------------------------------------------------------------------------- derivatives
@dataclass(frozen=True)
class ResponseCheck:
    """What the values of a response say about its gradient at one design.

    ``error``: largest difference between the gradient along a direction and the slope of the values, over the larger of
    the slope and the usual size of Σ gᵢ dᵢ for random signs; at a kink the difference to the nearer side. ``order``: of
    the remainder |f(h) − f(0) − h g·d|, 2 for a right gradient, 1 for a wrong one, nan where rounding covers it.
    ``label``: the worst class of :mod:`~toporlogy.optimization.events` over the directions. ``verdict``: ``as
    described``, ``wrong derivative``, ``kink not announced``, ``no derivative here``, ``not offered``."""

    name: str
    value: float
    meaning: Meaning
    error: float
    order: float
    label: str
    verdict: str

    @property
    def passed(self) -> bool:
        return self.verdict in ("as described", "not offered")


def _slope(h: np.ndarray, up: np.ndarray, down: np.ndarray) -> float:
    """df/dh at 0 from values at ±h, h halved again and again: Ridders' table of central differences, the entry with
    the smallest estimated error."""
    row = (up - down) / (2.0 * h)
    best, err = float(row[0]), math.inf
    table = [row]
    for m in range(1, len(h)):
        f = 4.0 ** m
        new = (f * table[-1][1:] - table[-1][:-1]) / (f - 1.0)
        e = np.maximum(np.abs(new - table[-1][1:]), np.abs(new - table[-1][:-1]))
        i = int(np.argmin(e))
        if e[i] < err:
            best, err = float(new[i]), float(e[i])
        table.append(new)
    return best


def _order(h: np.ndarray, r: np.ndarray, noise: float) -> float:
    """Order of the remainder ``r`` over the steps where it is above rounding (nan with fewer than two)."""
    ok = r > 20.0 * noise
    n = int(np.argmin(ok)) if not ok.all() else len(r)
    return float(np.log2(r[n - 2] / r[n - 1])) if n >= 2 else math.nan


@cite("ridders_1982", note="slope of the values")
def check_responses(study: Any, x: np.ndarray | None = None, directions: int = 2, span: float = 1e-2, tol: float = 1e-6,
                    seed: int = 0, levels: int = 8) -> list[ResponseCheck]:
    """Hold the gradients of all responses of ``study`` at the design ``x`` to their values (module notes).

    ``x``: default a random design between 0.3 and 0.7. Every direction has entries between −1 and 1 and costs
    2 · ``levels`` evaluations at the steps ``span`` · 2⁻ᵏ; ``tol``: largest allowed ``error``."""
    rng = np.random.default_rng(seed)
    x0 = rng.uniform(0.3, 0.7, study.n_var) if x is None else np.asarray(x, float).copy()
    offered = [r.meaning.derivative != "none" for r in describe_responses(study)]
    ev = study.evaluate(x0, gradients=all(offered))
    names = [study.objective.name, *[c.key for c in study.constraints]]
    G = np.vstack([ev.df0, *(dg / c.factor for c, dg in zip(study.constraints, ev.dg, strict=True))])
    f0 = np.array([ev.values[n] for n in names])
    h = float(span) * 2.0 ** -np.arange(levels)
    worst: list[tuple[float, float, str]] = [(0.0, math.nan, "smooth") for _ in names]
    rank = ("smooth", "piecewise smooth", "directional", "discontinuous", "undefined")
    for _ in range(int(directions)):
        d = rng.uniform(-1.0, 1.0, x0.size)
        d = np.where((x0 + span * np.abs(d) > 1.0) | (x0 - span * np.abs(d) < 0.0), 0.0, d)        # stays in the box
        V = {s: np.array([[study.evaluate(x0 + s * t * d, gradients=False).values[n] for n in names] for t in h])
             for s in (1.0, -1.0)}
        for i in range(len(names)):
            up, down = V[1.0][:, i], V[-1.0][:, i]
            at = {0.0: f0[i], **dict(zip(h, up, strict=True)), **dict(zip(-h, down, strict=True))}
            noise = 1e-13 * max(np.abs(up).max(), np.abs(down).max(), abs(f0[i]), 1e-300)
            c = classify(lambda t, at=at: float(at[t]), span, levels, noise=noise)                  # type: ignore[misc]
            g = float(G[i] @ d)
            size = float(np.sqrt(np.sum((G[i] * d) ** 2)))
            if c.label in ("discontinuous", "undefined"):
                err, order = math.inf, math.nan
            elif c.label == "directional":
                err = min(abs(c.left - g), abs(c.right - g)) / max(abs(c.left), abs(c.right), size, 1e-300)
                order = math.nan
            else:
                s = _slope(h, up, down)
                err = abs(s - g) / max(abs(s), size, 1e-300)
                order = _order(h, np.abs(up - f0[i] - h * g), noise)
            old = worst[i]
            worst[i] = (max(old[0], err), order if math.isnan(old[1]) else old[1] if math.isnan(order) else
                        min(old[1], order), max(old[2], c.label, key=rank.index))
    out = []
    for i, row in enumerate(describe_responses(study)):
        err, order, label = worst[i]
        kind = row.meaning.derivative
        if not offered[i]:
            verdict = "not offered"
        elif label in ("discontinuous", "undefined"):
            verdict = "no derivative here"
        elif err > (tol if label != "directional" else max(tol, 1e-3)):
            verdict = "wrong derivative"
        elif label == "directional" and kind != "kinks":
            verdict = "kink not announced"
        else:
            verdict = "as described"
        out.append(ResponseCheck(row.name, float(f0[i]), row.meaning, float(err), order, label, verdict))
    return out
