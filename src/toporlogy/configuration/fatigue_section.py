"""The life curve of a material and the programmes of loads in an analysis file::

    material:
      E: 205 GPa
      nu: 0.3
      fatigue: {strength: 210 MPa, life: 2.0e6, k: 6, range: [1.0e4, 1.0e7], mean: goodman, ultimate: 620 MPa}
    loads:
      pull: [{type: force, where: right, force: [20 kN, 0]}]
      bend: [{type: force, where: right, force: [0, 1 kN]}]
    fatigue:
      duty:
        blocks:
          - {cycles: 5000, loads: {pull: [0.1, 1.0], bend: 1}}       # bend stands still, pull goes to and fro
          - {loads: {pull: [0, 1.4, 0], bend: [0, -1, 0]}}
    limits: [{life: duty, lower: 400, safety: 4}]

**Curve.** ``strength`` is the amplitude of a fully reversed stress that is borne ``life`` cycles, ``k`` the exponent of
N = life (strength/amplitude)^k and ``range`` the cycles between which that is known; or measured points, ``cycles``
(growing) and ``amplitude`` (falling). ``mean`` says what a mean stress does and has no default: ``goodman`` and
``gerber`` need the ``ultimate`` strength, ``swt`` does not, ``none`` leaves the mean out. ``endurance``: an amplitude
without damage, as long as no cycle is above it. σ'f and b of a handbook are k = −1/b and strength = σ'f (2 life)^b.

**Programme.** Blocks one after the other. A block goes ``cycles`` times through its states, each a factor for every
load case or combination; one number stands for all states, and a case that is not named is not there. ``file:
record.csv`` in place of ``loads`` reads the states from a table whose first line names the cases. The whole programme
comes again until the part fails; a limit asks for ``lower`` programmes, ``safety`` times as many with a scatter factor.
``stress: normal`` or ``shear`` looks at one kind of stress only (:mod:`toporlogy.fem.mesh.life`).

**States.** Where stresses do not add, of a part that yields, moves far or touches another one, a block goes through
finished ``states`` in place of ``loads``: times of the ``report`` of a ``history``, or load cases and combinations as
they were calculated::

    history: {loads: {p: {table: [[0, 0], [1, 5.5], [2, 0], [3, 3], [4, 0], [5, 3]]}}, step: 0.1,
              report: {off: 2, on: 3, off again: 4, on again: 5}}
    fatigue: {duty: {blocks: [{cycles: 1e5, states: [on, off again, on again]}]}}

A block of several states has to come back to the loads that it began with, and the material must not flow on the way;
otherwise the life of a stress is not the life of the part, and the verdict stays open
(:mod:`toporlogy.execution.part_fatigue`).
"""
from __future__ import annotations

import csv
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.drawings import POSITIVE, read_mapping
from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.registry import ConfigError, join, suggest
from toporlogy.configuration.values import Name, Number, Numbers, Word
from toporlogy.core.fatigue import MEANS, LifeCurve
from toporlogy.fem.mesh.life import KINDS, LoadProgramme

__all__ = ["BLOCK", "LIFE_CURVE", "PROGRAMME", "life_curve", "programme", "read_columns", "read_curve",
           "read_programmes"]

_P, _CYCLES, _TEXT = "force/length^2", Number(least=1.0), Name()
LIFE_CURVE = _table(_p("strength", None, POSITIVE, _P), _p("life", None, _CYCLES), _p("k", None, POSITIVE),
                    _p("range", None, Numbers(2, _CYCLES)), _p("cycles", None, Numbers(None, _CYCLES)),
                    _p("amplitude", None, Numbers(None, POSITIVE), _P), _p("mean", ..., Word(MEANS)),
                    _p("ultimate", None, POSITIVE, _P), _p("endurance", None, POSITIVE, _P), _p("source", None, _TEXT))
PROGRAMME = _table(_p("blocks", ..., list), _p("stress", "worst", Word(("worst", *KINDS))))
BLOCK = _table(_p("cycles", 1.0, _CYCLES), _p("loads", None), _p("file", None, _TEXT), _p("states", None, list))
_LINE, _POINTS = ("strength", "life", "k", "range"), ("cycles", "amplitude")


def read_curve(value: Any, path: str, errors: list[tuple[str, str]]) -> dict[str, Any] | None:
    """The mapping ``fatigue`` of a material, checked."""
    before = len(errors)
    q = read_mapping(value, LIFE_CURVE, path, errors)
    if len(errors) > before:
        return None
    line, points = ([k for k in keys if q[k] is not None] for keys in (_LINE, _POINTS))
    if bool(line) == bool(points):
        errors.append((path, "needs strength, life, k and range, or the measured points cycles and amplitude"))
        return None
    errors += [(join(path, k), "is missing") for k in (_LINE if line else _POINTS) if q[k] is None]
    if len(errors) > before:
        return None
    try:
        life_curve(q)
    except ValueError as e:
        errors.append((path, str(e)))
        return None
    return q


def life_curve(q: Mapping[str, Any]) -> LifeCurve:
    """The curve of a mapping that :func:`read_curve` has checked."""
    more = {"mean": q["mean"], "ultimate": q["ultimate"], "endurance": q["endurance"], "source": q["source"] or ""}
    if q["strength"] is not None:
        return LifeCurve.line(q["strength"], q["life"], q["k"], (q["range"][0], q["range"][1]), **more)
    return LifeCurve(tuple(q["cycles"]), tuple(q["amplitude"]), **more)


def read_programmes(raw: Any, cases: Sequence[str], folder: Path, errors: list[tuple[str, str]],
                    adds: str = "") -> dict[str, dict[str, Any]]:
    """The section ``fatigue``: name → its blocks as (cycles, {case: factors}) and the kind of stress. ``cases``: the
    names of finished states, which are factors of 1; ``adds``: why their stresses do not add, if so."""
    if raw is None:
        return {}
    if not isinstance(raw, Mapping):
        errors.append(("fatigue", f"expected a mapping name → {{blocks: …}}, got {raw!r}"))
        return {}
    out: dict[str, dict[str, Any]] = {}
    for name, v in raw.items():
        path, before = f"fatigue.{name}", len(errors)
        q = read_mapping(v, PROGRAMME, path, errors)
        blocks = []
        for i, b in enumerate(q.get("blocks") or []):
            at, known = f"{path}.blocks.{i}", len(errors)
            one = read_mapping(b, BLOCK, at, errors)
            if len(errors) == known:
                blocks.append((one["cycles"], _loads(one, cases, folder, at, errors, adds)))
        if q and not q.get("blocks") and len(errors) == before:
            errors.append((join(path, "blocks"), "has no block"))
        if len(errors) == before:
            q["blocks"] = blocks
            try:
                programme(q)
            except ValueError as e:
                errors.append((path, str(e)))
        out[str(name)] = q
    return out


def programme(q: Mapping[str, Any]) -> LoadProgramme:
    """The programme of an entry that :func:`read_programmes` has checked."""
    return LoadProgramme.of(q["blocks"])


def _loads(b: Mapping[str, Any], cases: Sequence[str], folder: Path, path: str, errors: list[tuple[str, str]],
           adds: str = "") -> dict[str, Any]:
    """{case: factor or row of factors} of a block, from the file or from a table beside it."""
    if sum(b[k] is not None for k in ("loads", "file", "states")) != 1:
        errors.append((path, "needs one of states, loads and file"))
        return {}
    if b["states"] is not None:
        names = [str(v) for v in b["states"]]
        wrong = [v for v in names if v not in cases]
        errors += [(join(path, "states"), f'no state "{v}"{suggest(v, list(cases))}') for v in dict.fromkeys(wrong)]
        if not names:
            errors.append((join(path, "states"), "has no state"))
        if wrong or not names:
            return {}
        return {c: np.array([1.0 * (v == c) for v in names]) for c in dict.fromkeys(names)}
    if adds:
        errors.append((path, f"needs states: {adds}"))
        return {}
    if b["file"] is not None:
        try:
            given: Any = read_columns(folder / b["file"])
        except (OSError, ValueError) as e:
            errors.append((join(path, "file"), f"{b['file']}: {e}"))
            return {}
        path = join(path, "file")
    else:
        given, path = b["loads"], join(path, "loads")
    if not isinstance(given, Mapping) or not given:
        errors.append((path, f"expected a mapping load case → factor or list of factors, got {given!r}"))
        return {}
    out: dict[str, Any] = {}
    for case, v in given.items():
        if str(case) not in cases:
            errors.append((path, f'no load case "{case}"{suggest(str(case), list(cases))}'))
            continue
        try:
            out[str(case)] = v if isinstance(v, np.ndarray) else Numbers()(v, join(path, str(case))) \
                if isinstance(v, list) else Number()(v, join(path, str(case)))
        except ConfigError as e:
            errors.extend(e.errors)
    return out


def read_columns(path: Path) -> dict[str, np.ndarray]:
    """Columns of a table with a line of names. Commas separate the columns; where the names are separated by semicolons
    or tabs, as spreadsheets of many countries write them, a comma inside a number is its decimal point."""
    with path.open(encoding="utf-8-sig", newline="") as f:
        lines = f.read().splitlines()
    first = next((line for line in lines if line.strip()), "")
    mark = next((m for m in (";", "\t") if m in first), ",")
    rows = [r for r in csv.reader(lines, delimiter=mark) if any(c.strip() for c in r)]
    if mark != ",":
        rows[1:] = [[c.replace(",", ".") for c in r] for r in rows[1:]]
    if len(rows) < 2:
        raise ValueError("needs a line with the names of the columns and one line for every state")
    names = [c.strip() for c in rows[0]]
    if len(set(names)) != len(names) or not all(names):
        raise ValueError("every column needs a name of its own")
    for k, r in enumerate(rows[1:], 1):
        if len(r) != len(names):
            raise ValueError(f"line {k} below the names has {len(r)} values for {len(names)} names")
    X = np.array([[float(c) for c in r] for r in rows[1:]], float)
    if not np.all(np.isfinite(X)):
        raise ValueError("a value is not a finite number")
    return {n: X[:, i] for i, n in enumerate(names)}
