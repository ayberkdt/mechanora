"""The section ``scatter`` of an analysis file: which of its numbers scatter, how, and how often a limit may be missed::

    scatter:
      samples: 400
      seed: 1
      probability: 0.01                                  # a limit may be missed by one part in a hundred
      values:
        material.E: {normal: [210 GPa, 6 GPa]}                          # mean, standard deviation
        thickness: {uniform: [5.8 mm, 6.2 mm]}
        loads.pull.0.value.0: {lognormal: [100 MPa, 12 MPa]}            # mean, standard deviation
      correlation: [{between: [material.E, thickness], value: 0.3}]
      table: {file: specimens.csv, columns: {material.yield: Rp02}, unit: {material.yield: MPa}, like: lognormal}

A place is written as in a message about a mistake: the keys and the numbers of the entries (from 0) with dots between
them. The file has to hold a number there, and that number is what a run without scatter uses.

**Correlation** is that of the normal scores: the numbers are drawn as normal numbers with this correlation and then
given their own distributions (Gaussian copula). A normal distribution of a positive number is cut off at zero and at
six standard deviations.

**From specimens.** ``table`` reads one line for every specimen; numbers of one line belong together, so their
correlation is that of the table. A few specimens do not give a mean and a scatter that are known: every draw is one
from what the *next* specimen may be like, with the mean and the covariance as uncertain as the table leaves them (the
predictive distribution for normal numbers, or normal logarithms, without other knowledge: a multivariate t with n − d
degrees of freedom and the scatter of the table times 1 + 1/n). With many specimens it is the normal distribution of
the table.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.drawings import read_mapping
from toporlogy.configuration.fatigue_section import read_columns
from toporlogy.configuration.registry import join, suggest
from toporlogy.configuration.values import Name, Number, Word
from toporlogy.optimization.uq import Parameter, ParameterSpace

__all__ = ["SCATTER", "SCATTER_TABLE", "Scatter", "Specimens", "factor_space", "put", "read_scatter"]

DISTRIBUTIONS = ("normal", "lognormal", "uniform")
SCATTER = _table(_p("samples", 200, Number(least=20, most=100_000, whole=True)),
                 _p("seed", 0, Number(least=0, most=2 ** 31, whole=True)),
                 _p("probability", 0.05, Number(above=0.0, below=1.0)), _p("values", None),
                 _p("correlation", None, list), _p("table", None))
SCATTER_TABLE = _table(_p("file", ..., Name()), _p("columns", ...), _p("unit", None),
                       _p("like", "normal", Word(DISTRIBUTIONS[:2])))
_FAR = 6.0


def _at(raw: Any, place: str) -> Any:
    """What the content of a file has at a place; a KeyError if there is nothing."""
    v = raw
    for k in place.split("."):
        if isinstance(v, Mapping):
            v = v[k]
        elif isinstance(v, list | tuple):
            v = v[int(k)]
        else:
            raise KeyError(place)
    return v


def _number(v: Any) -> tuple[float, str]:
    """A number and its unit, of ``210e3`` or ``"210 GPa"``."""
    if isinstance(v, bool) or not isinstance(v, int | float | str):
        raise ValueError(f"expected a number, got {v!r}")
    if not isinstance(v, str):
        return float(v), ""
    head, *unit = v.split(maxsplit=1)
    return float(head), "".join(unit)


def put(raw: Any, place: str, value: float) -> None:
    """Write a number into the content of a file, with the unit that stands there."""
    *way, last = place.split(".")
    v = raw
    for k in way:
        v = v[k] if isinstance(v, Mapping) else v[int(k)]
    key: Any = last if isinstance(v, Mapping) else int(last)
    unit = _number(v[key])[1]
    v[key] = f"{value!r} {unit}" if unit else float(value)


@dataclass(frozen=True)
class Specimens:
    """The numbers of a table of specimens: ``places``, rows ``X`` (n, d) (logarithms if ``logs``), the ``file``."""

    places: tuple[str, ...]
    X: np.ndarray
    logs: bool
    file: str

    def draw(self, z: np.ndarray, u: np.ndarray) -> np.ndarray:
        """The next specimen (module notes) for normal numbers ``z`` (m, d) and uniform ones ``u`` (m,)."""
        from scipy import stats
        n, d = self.X.shape
        nu = n - d
        S = np.atleast_2d(np.cov(self.X, rowvar=False)) * (n - 1) / nu * (1.0 + 1.0 / n)
        L = np.linalg.cholesky(S)
        x = self.X.mean(axis=0) + (z @ L.T) / np.sqrt(stats.chi2.ppf(u, nu) / nu)[:, None]
        return np.exp(x) if self.logs else np.asarray(x)


@dataclass(frozen=True)
class Scatter:
    """The section, checked. ``space``: the numbers with a distribution of their own, ``specimens``: those of a table.
    """

    samples: int
    seed: int
    probability: float
    space: ParameterSpace | None
    specimens: Specimens | None = None
    units: Mapping[str, str] = field(default_factory=dict)

    @property
    def places(self) -> tuple[str, ...]:
        return (() if self.space is None else self.space.names) + (() if self.specimens is None else
                                                                   self.specimens.places)

    def draw(self) -> np.ndarray:
        """(samples, places) independent draws."""
        out = []
        if self.space is not None:
            out.append(self.space.sample(self.samples, "mc", self.seed).values)
        if self.specimens is not None:
            rng = np.random.default_rng([self.seed, 1])
            z = rng.standard_normal((self.samples, len(self.specimens.places)))
            out.append(self.specimens.draw(z, rng.uniform(1e-12, 1.0, self.samples)))
        return np.hstack(out)


def _distribution(place: str, v: Any, raw: Mapping[str, Any], path: str, errors: list[tuple[str, str]]
                  ) -> tuple[Parameter, str] | None:
    """The distribution of the number at a place of the file, and the unit that stands there."""
    try:
        nominal, unit = _number(_at(raw, place))
    except (KeyError, IndexError, ValueError, TypeError):
        errors.append((path, "the file has no number at this place"))
        return None
    if not isinstance(v, Mapping) or len(v) != 1 or next(iter(v)) not in DISTRIBUTIONS:
        errors.append((path, "expected {normal: [mean, standard deviation]}, {lognormal: [mean, standard deviation]} "
                             f"or {{uniform: [low, high]}}, got {v!r}"))
        return None
    kind, two = next(iter(v.items()))
    try:
        (a, ua), (b, ub) = (_number(x) for x in two)
    except (ValueError, TypeError):
        errors.append((join(path, kind), f"needs two numbers, got {two!r}"))
        return None
    if {ua, ub} != {unit}:
        errors.append((join(path, kind), f"needs the unit that the file has there, {unit or 'none'}, got "
                                         f"{ua or 'none'} and {ub or 'none'}"))
        return None
    meta: dict[str, Any] = {"unit": unit, "source": "the file"}
    try:
        if kind == "uniform":
            return Parameter.uniform(place, a, b, min(max(nominal, a), b), **meta), unit
        if not b > 0.0:
            raise ValueError("the standard deviation has to be above zero")
        if kind == "lognormal":
            if not a > 0.0:
                raise ValueError("the mean has to be above zero")
            s = math.sqrt(math.log1p((b / a) ** 2))
            return Parameter.lognormal(place, a * math.exp(-0.5 * s * s), s, **meta), unit
        lo = a - _FAR * b
        ends = (max(lo, 1e-9 * a) if a > 0.0 else lo, a + _FAR * b)
        return Parameter.normal(place, a, b, ends, **meta), unit
    except ValueError as e:
        errors.append((join(path, kind), str(e)))
        return None


def factor_space(factors: Mapping[str, Any], correlation: Sequence[Any] | None = None) -> ParameterSpace:
    """Random factors without a unit, in the words of this section (``{normal: [1.0, 0.1]}``), for the reliability of a
    design (:mod:`toporlogy.optimization.reliability`). Every mistake is in the message."""
    errors: list[tuple[str, str]] = []
    found = []
    for name, v in factors.items():
        q = _distribution(name, v, {name: 1.0}, name, errors)
        if q is not None:
            p = q[0]
            middle = p.loc if p.kind == "normal" else math.exp(p.loc) if p.kind == "lognormal" else 0.5 * (
                p.lower + p.upper)
            found.append(replace(p, nominal=float(min(max(middle, p.lower), p.upper))))
    C = _matrix(correlation or [], [p.name for p in found], errors) if not errors else np.eye(1)
    if errors:
        raise ValueError("; ".join(f"{at}: {what}" for at, what in errors))
    try:
        return ParameterSpace(tuple(found), None if not correlation else C)
    except ValueError as e:
        raise ValueError(f"correlation: {e}") from None


def _matrix(rows: Sequence[Any], names: Sequence[str], errors: list[tuple[str, str]]) -> np.ndarray:
    C = np.eye(len(names))
    for i, r in enumerate(rows):
        at = f"scatter.correlation.{i}"
        if not isinstance(r, Mapping) or set(r) != {"between", "value"} or len(r["between"] or ()) != 2:
            errors.append((at, "expected {between: [place, place], value: from -1 to 1}"))
            continue
        lost = [p for p in r["between"] if p not in names]
        if lost:
            errors.append((join(at, "between"), f"{lost[0]!r} has no distribution under scatter.values"
                                                f"{suggest(str(lost[0]), list(names))}"))
            continue
        a, b = (names.index(p) for p in r["between"])
        if a == b or isinstance(r["value"], bool) or not isinstance(r["value"], int | float) or abs(r["value"]) >= 1.0:
            errors.append((join(at, "value"), "two different places and a number between -1 and 1"))
            continue
        C[a, b] = C[b, a] = float(r["value"])
    return C


def _specimens(q: Mapping[str, Any], raw: Mapping[str, Any], folder: Path, errors: list[tuple[str, str]]
               ) -> tuple[Specimens, dict[str, str]] | None:
    at = "scatter.table"
    if not isinstance(q["columns"], Mapping) or not q["columns"]:
        errors.append((join(at, "columns"), "expected place: name of the column"))
        return None
    try:
        table = read_columns(folder / q["file"])
    except (OSError, ValueError) as e:
        errors.append((join(at, "file"), f"{q['file']}: {e}"))
        return None
    before, units = len(errors), dict[str, str]()
    for place, name in q["columns"].items():
        try:
            units[place] = _number(_at(raw, place))[1]
        except (KeyError, IndexError, ValueError, TypeError):
            errors.append((f"{at}.columns.{place}", "the file has no number at this place"))
            continue
        if str(name) not in table:
            errors.append((f"{at}.columns.{place}",
                           f"{q['file']} has no column {name!r}{suggest(str(name), list(table))}"))
        said = str((q["unit"] or {}).get(place, ""))
        if said != units[place]:
            errors.append((f"{at}.unit.{place}", f"the file has {units[place] or 'no unit'} there; say that the column "
                                                 "has the same"))
    if len(errors) > before:
        return None
    X = np.column_stack([table[str(n)] for n in q["columns"].values()])
    logs = q["like"] == "lognormal"
    if logs and not (X > 0.0).all():
        errors.append((at, "lognormal numbers are above zero"))
        return None
    if len(X) < X.shape[1] + 3:
        errors.append((at, f"{len(X)} specimens for {X.shape[1]} numbers; at least {X.shape[1] + 3} are needed"))
        return None
    X = np.log(X) if logs else X
    if np.linalg.matrix_rank(X - X.mean(axis=0)) < X.shape[1]:
        errors.append((at, "a column does not scatter, or two of them say the same"))
        return None
    return Specimens(tuple(q["columns"]), X, logs, str(q["file"])), units


def read_scatter(value: Any, raw: Mapping[str, Any], folder: Path, errors: list[tuple[str, str]]) -> Scatter | None:
    """The section, checked against the content ``raw`` of the file; None without one or with mistakes."""
    if value is None:
        return None
    before = len(errors)
    q = read_mapping(value, SCATTER, "scatter", errors)
    if len(errors) > before:
        return None
    if not q["values"] and not q["table"]:
        errors.append(("scatter", "needs values, a table or both"))
        return None
    units: dict[str, str] = {}
    space = None
    if q["values"]:
        if not isinstance(q["values"], Mapping):
            errors.append(("scatter.values", "expected place: distribution"))
            return None
        found = [_distribution(str(k), v, raw, f"scatter.values.{k}", errors) for k, v in q["values"].items()]
        pars = [f[0] for f in found if f is not None]
        units = {f[0].name: f[1] for f in found if f is not None}
        C = _matrix(q["correlation"] or [], [p.name for p in pars], errors) if len(pars) == len(found) else None
        if len(errors) == before:
            try:
                space = ParameterSpace(tuple(pars), None if C is None or np.array_equal(C, np.eye(len(pars))) else C)
            except ValueError as e:
                errors.append(("scatter.correlation", str(e)))
    elif q["correlation"]:
        errors.append(("scatter.correlation", "is between places under scatter.values; a table has its own"))
    own = None
    if q["table"]:
        t = read_mapping(q["table"], SCATTER_TABLE, "scatter.table", errors)
        got = _specimens(t, raw, folder, errors) if len(errors) == before else None
        if got is not None:
            own, units = got[0], {**units, **got[1]}
            twice = [p for p in own.places if space is not None and p in space.names]
            if twice:
                errors.append((f"scatter.table.columns.{twice[0]}", "has a distribution under scatter.values, too"))
    if len(errors) > before:
        return None
    return Scatter(q["samples"], q["seed"], q["probability"], space, own, units)
