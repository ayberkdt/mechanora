"""A finished design, response by response, with nothing of its run believed
(``docs/foundations/prereg/FD_O05_audit.md``).

A design with several kinds of physics has many numbers, and each of them can be wrong in its own way. :func:`audit`
asks every response the same questions and gives every answer a column of its own:

* ``stored``: the value in the result. It is compared and used for nothing.
* ``again``: the value of a study that is built anew (``fresh``), so that no matrix, field, factor or scale of the run
  is in it. A stored value that belongs to another design, another load or another state of a continuation differs here.
  An adaptive aggregate carries a factor from the iterations before; its stored value differs a little, and that is
  said and not held against it.
* ``part`` and ``error``: the value on the geometry that is returned, calculated by another model, and what that model
  misses by its own mesh. The caller gives them, because only the caller knows what the part is made of.
* ``derivative``: the largest difference between the gradient and the values of this response at this design.

These are errors of different kinds: forgotten states, grey cells and staircases, the mesh of the part, the adjoint.
They are not added up. Only the value on the part with its error decides about a limit; without one a limit is
UNVERIFIED, whatever the densities say.

:func:`at_equal_cost`: a design is better than another one only if both had the same means. It runs a rival study from
one start after the other until at least as many evaluations are spent as the design had.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from toporlogy.core.verdict import FAIL, PASS, UNVERIFIED, combine
from toporlogy.optimization.benchmark import StartRow, compare_starts
from toporlogy.optimization.contract import ModelChanged, check_responses, describe_responses, model_digest

__all__ = ["Audit", "AuditRow", "PartValue", "at_equal_cost", "at_the_state", "audit"]


@dataclass(frozen=True)
class PartValue:
    """A value on the returned geometry. ``error``: what its model misses itself, for instance the change with cells of
    half the size; ``by``: the model."""

    value: float
    error: float = 0.0
    by: str = ""


@dataclass(frozen=True)
class AuditRow:
    """One response (module notes). ``limit``: None for the objective, which has no ``verdict`` either."""

    name: str
    role: str
    quantity: str
    limit: float | None
    stored: float
    again: float
    part: float | None
    error: float | None
    by: str
    derivative: float | None
    verdict: str | None
    notes: tuple[str, ...]

    @property
    def forgotten(self) -> float:
        """Relative difference between the stored value and the one calculated anew."""
        return abs(self.stored - self.again) / max(abs(self.stored), abs(self.again), 1e-300)

    @property
    def by_the_part(self) -> float | None:
        """What drawing the part changed, relative to the value of the densities or sizes."""
        return None if self.part is None or not self.again else self.part / self.again - 1.0


@dataclass(frozen=True)
class Audit:
    """The rows, the digest of the model, the state of the continuation, evaluations that the audit itself took."""

    rows: list[AuditRow]
    model: str
    state: dict[str, float]
    evaluations: int

    @property
    def verdict(self) -> str:
        """FAIL if one limit fails or a stored value is not that of the design, UNVERIFIED if one is not known."""
        return combine(r.verdict for r in self.rows if r.verdict is not None)

    def as_dict(self) -> dict[str, Any]:
        return {"verdict": self.verdict, "model": self.model, "state": self.state, "evaluations": self.evaluations,
                "rows": [asdict(r) | {"forgotten": r.forgotten, "by_the_part": r.by_the_part} for r in self.rows]}

    def table(self) -> str:
        """The rows as a table for a report."""
        def f(v: float | None, how: str = ".6g") -> str:
            return "" if v is None else format(v, how)
        out = ["| response | limit | stored | calculated anew | on the part | error of that | derivative | verdict |",
               "|---|---|---|---|---|---|---|---|"]
        for r in self.rows:
            out.append(f"| {r.name} | {f(r.limit)} | {f(r.stored)} | {f(r.again)} | {f(r.part)} | {f(r.error, '.1e')} "
                       f"| {f(r.derivative, '.1e')} | {r.verdict or ''} |")
        said = [f"- {r.name}: {n}" for r in self.rows for n in r.notes]
        return "\n".join(out + (["", *said] if said else []))


def at_the_state(study: Any, state: Mapping[str, float]) -> Any:
    """``study`` with its continuation moved on to ``state`` (that of a result)."""
    study.schedule.reset()
    for _ in range(1000):
        now = study.schedule.state()
        if all(k in now and abs(float(now[k]) - float(v)) <= 1e-12 * max(abs(float(v)), 1.0)
               for k, v in state.items()):
            return study
        if not study.schedule.update(0, 0.0):
            break
    raise ModelChanged(f"the continuation of this study does not come to {dict(state)}")


def _scaled_by_the_run(response: Any) -> bool:
    return getattr(response, "scale", None) is not None and hasattr(response, "reset_scale")


def audit(study: Any, result: Any, fresh: Callable[[], Any], part: Mapping[str, PartValue | float] | None = None,
          within: float = 0.0, tol: float = 1e-8, derivative: float = 1e-5, directions: int = 1,
          span: float = 1e-2) -> Audit:
    """The questions of the module notes to every response of ``study`` at the design of ``result``.

    ``fresh``: builds the same study once more, from its file or its numbers; one of another model is refused.
    ``part``: values on the returned geometry by the names of the responses. ``within``: how far a limit may be missed,
    relative; ``tol``: how far a stored value may differ from the one calculated anew; ``derivative``: largest error of
    a gradient, found along random ``directions`` of the size ``span`` (0 directions: not looked at). A gradient that is
    worse makes no limit fail; it is said, because the design was found with it."""
    new = fresh()
    if new is study:
        raise ValueError("fresh has to build another study, not give the same one back")
    a, b = model_digest(study).value, model_digest(new).value
    if a != b:
        raise ModelChanged(f"the study that was built anew is another model ({b}, the design belongs to {a})")
    state = {k: float(v) for k, v in (getattr(result, "state", None) or {}).items()}
    at_the_state(new, state)
    x = np.asarray(result.x, float)
    ev = new.evaluate(x, gradients=False)
    again = {new.objective.name: ev.f0, **ev.values}
    stored = {study.objective.name: float(result.objective), **result.constraint_values}
    checks = {}
    if directions:
        checks = {c.name: c for c in check_responses(new, x, directions=directions, span=span)}
    given = dict(part or {})
    unknown = sorted(set(given) - set(again))
    if unknown:
        raise ValueError(f"part names {', '.join(unknown)}; the study has {', '.join(again)}")
    responses = {new.objective.name: new.objective, **{c.key: c.response for c in new.constraints}}
    rows = []
    for d in describe_responses(new):
        n, notes = d.name, []
        s, v = float(stored[n]), float(again[n])
        p = given.get(n)
        q = PartValue(float(p)) if isinstance(p, int | float) else p
        off = abs(s - v) / max(abs(s), abs(v), 1e-300)
        stale = off > tol and abs(s - v) > 1e-300
        if stale:
            notes.append(f"the stored value differs by {off:.1e}" + (
                ": its aggregate carries a factor from the run" if _scaled_by_the_run(responses[n])
                else " from that of the design"))
            stale = not _scaled_by_the_run(responses[n])
        c = checks.get(n)
        if c is not None and not (c.verdict == "not offered" or c.error <= derivative):
            notes.append(f"its derivative is off by {c.error:.1e} ({c.verdict})")
        verdict = None
        if d.upper is not None:
            limit = d.upper + within * max(abs(d.upper), 1e-12)
            verdict = UNVERIFIED if q is None else PASS if q.value + abs(q.error) <= limit else FAIL
            if q is None:
                notes.append("no value on the part was given")
        if stale:
            verdict = FAIL
        rows.append(AuditRow(n, d.role, d.meaning.quantity, d.upper, s, v, None if q is None else q.value,
                             None if q is None else abs(q.error), "" if q is None else q.by,
                             None if c is None or c.verdict == "not offered" else c.error, verdict, tuple(notes)))
    return Audit(rows, a, state, int(new.n_evaluations))


def at_equal_cost(study: Any, evaluations: int, start: Callable[[int], np.ndarray], **run: Any
                  ) -> tuple[list[StartRow], int]:
    """(:func:`~toporlogy.optimization.benchmark.compare_starts` over ``start(0)``, ``start(1)``, …, the evaluations
    that were spent): as many starts as it takes to spend at least ``evaluations``, those of a design that ``study``
    shall be compared with."""
    if evaluations < 1:
        raise ValueError("evaluations >= 1")
    rows: list[StartRow] = []
    spent = 0
    while spent < evaluations:
        one = compare_starts(study, [np.asarray(start(len(rows)), float)], **run)[0]
        rows.append(StartRow(len(rows), one.objective, 0.0, one.feasible, one.residual, one.termination,
                             one.evaluations, one.result))
        spent += one.evaluations
    rows.sort(key=lambda r: (not r.feasible, r.objective if r.feasible else r.result.max_violation, r.start))
    best = rows[0].objective
    return [StartRow(r.start, r.objective, r.objective / best - 1.0 if best else 0.0, r.feasible, r.residual,
                     r.termination, r.evaluations, r.result) for r in rows], spent
