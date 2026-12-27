"""Benchmarks written down before they are run: what is calculated, what it is compared with, and what would refute it
(``docs/foundation_plan/adr/ADR-003_benchmark_manifests.md``, ``docs/foundations/prereg/FD_V02_benchmarks.md``).

A manifest is a file that a program can read and that a person can rebuild the problem from::

    benchmark: B01
    title: Bar in tension
    tasks: [C02, T01, S01]
    registered: 2026-12-26
    source: {kind: analytic, what: "Hooke's law for a uniform bar", read: derived here}
    level: E2
    data: synthetic
    geometry: {L: 1 m, A: 1e-4 m^2}
    material: {E: 200 GPa, nu: 0.3}
    loads: {F: 1000 N}
    supports: [the end x = 0 does not move along the bar, free to contract]
    run: {case: bar_in_tension, options: {element: H8}, levels: [{cells: 1}, {cells: 4}], budget: {seconds: 60}}
    quantities:
      - {name: elongation, unit: m, value: 5e-5 m, formula: F * L / (E * A), metric: relative, limit: 1e-10,
         reason: the elements hold a constant strain exactly}
    falsifier: a difference that does not fall to rounding on one cell
    limits: [small strains, one material]

**Units.** Every number has its unit, and a formula is worked out with units: a length added to a force, or a
reference that is no length although the quantity is one, is an error of the file. Where a value and a formula are
given they have to agree. Circular frequencies are ``1/s``, frequencies ``Hz``; both have the same dimension, so a
missing factor 2π is something that the reader of a file has to see.

**What may be claimed** follows from what it is compared with (:data:`LEVELS`): a closed form or a manufactured
solution E2, an independent program or a published calculation E3, a measurement E4. A file that claims more is
refused, and so is one without the reason of a limit, without a falsifier or without a word about what it does
not show.

**The digest** of a manifest is that of its content without comments and layout. A recorded run carries it, so a file
that was changed after a run shows.

Reading and checking is here; :mod:`toporlogy.execution.benchmark_runs` runs them.
"""
from __future__ import annotations

import ast
import math
import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from toporlogy.configuration.registry import ConfigError, join, suggest
from toporlogy.configuration.resolve import read_config
from toporlogy.configuration.units import UnitError, dimension_name, is_quantity, parse_quantity
from toporlogy.core.digest import digest

__all__ = ["DATA", "LEVELS", "METRICS", "READING_LEVELS", "Dimensioned", "Judgement", "Manifest", "evaluate",
           "read_manifest", "read_manifests"]

LEVELS = {"analytic": "E2", "manufactured": "E2", "published_numerical": "E3", "independent_code": "E3",
          "experimental": "E4"}
"""What a reference is → the highest level of evidence that a comparison with it can give."""
READING_LEVELS = ("read", "parts read", "abstract only", "not read", "derived here")
DATA = ("none", "synthetic", "handbook", "measured")
METRICS = ("relative", "absolute", "order", "exact")
_KEYS = ("benchmark", "title", "tasks", "registered", "source", "level", "data", "geometry", "material", "loads",
         "supports", "run", "quantities", "falsifier", "limits", "name", "seed")
_NEEDED = ("benchmark", "title", "tasks", "registered", "source", "level", "data", "run", "quantities", "falsifier",
           "limits")
_FROM_OUTSIDE = ("published_numerical", "independent_code", "experimental")
Powers = tuple[float, float, float, float]
_ONE: Powers = (0.0, 0.0, 0.0, 0.0)


@dataclass(frozen=True)
class Dimensioned:
    """A number in SI units with the powers of length, mass, time and temperature."""

    si: float
    powers: Powers = _ONE

    @property
    def dimension(self) -> str:
        whole = tuple(int(round(p)) for p in self.powers)
        if all(abs(p - w) < 1e-9 for p, w in zip(self.powers, whole, strict=True)):
            return dimension_name(whole)  # type: ignore[arg-type]
        return " ".join(f"{s}^{p:g}" for s, p in zip(("L", "M", "T", "Theta"), self.powers, strict=True) if p)

    def same(self, other: Dimensioned) -> bool:
        return all(abs(a - b) < 1e-9 for a, b in zip(self.powers, other.powers, strict=True))


def _read(v: Any, path: str) -> Dimensioned:
    """A number, or text with a unit."""
    if isinstance(v, bool) or not isinstance(v, int | float | str):
        raise ConfigError(f"expected a number with its unit, got {v!r}", path)
    if isinstance(v, str) and is_quantity(v):
        try:
            si, dim, _ = parse_quantity(v)
        except UnitError as e:
            raise ConfigError(str(e), path) from None
        return Dimensioned(si, tuple(float(d) for d in dim))  # type: ignore[arg-type]
    try:
        x = float(v)
    except ValueError:
        raise ConfigError(f'expected a number with its unit, got "{v}"', path) from None
    if not math.isfinite(x):
        raise ConfigError(f"expected a finite number, got {v!r}", path)
    return Dimensioned(x)


_PLAIN: dict[str, Callable[..., float]] = {"exp": math.exp, "log": math.log, "sin": math.sin, "cos": math.cos,
                                           "tan": math.tan, "asin": math.asin, "acos": math.acos, "atan": math.atan,
                                           "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh}


def evaluate(text: str, known: Mapping[str, Dimensioned], path: str = "formula") -> Dimensioned:
    """The value of a formula with its dimension. Words: the names in ``known``, ``pi``, numbers, ``+ - * / **``,
    ``sqrt abs min max`` and the functions of plain numbers (``exp log sin …``)."""
    try:
        tree = ast.parse(str(text).strip(), mode="eval").body
    except (SyntaxError, ValueError, RecursionError, MemoryError) as e:
        raise ConfigError(f'cannot read the formula "{text}": {getattr(e, "msg", e)}', path) from None

    def fail(why: str) -> ConfigError:
        return ConfigError(f'"{text}": {why}', path)

    def both(a: Dimensioned, b: Dimensioned, what: str) -> None:
        if not a.same(b):
            raise fail(f"{what} a {a.dimension} and a {b.dimension}")

    def at(n: ast.AST) -> Dimensioned:
        if isinstance(n, ast.Constant) and isinstance(n.value, int | float) and not isinstance(n.value, bool):
            return Dimensioned(float(n.value))
        if isinstance(n, ast.Name):
            if n.id == "pi":
                return Dimensioned(math.pi)
            if n.id not in known:
                raise fail(f'unknown name "{n.id}"{suggest(n.id, list(known))}; there are {", ".join(known) or "none"}')
            return known[n.id]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub | ast.UAdd):
            v = at(n.operand)
            return Dimensioned(-v.si if isinstance(n.op, ast.USub) else v.si, v.powers)
        if isinstance(n, ast.BinOp):
            a, b = at(n.left), at(n.right)
            if isinstance(n.op, ast.Add | ast.Sub):
                both(a, b, "adds")
                return Dimensioned(a.si + b.si if isinstance(n.op, ast.Add) else a.si - b.si, a.powers)
            if isinstance(n.op, ast.Mult):
                return Dimensioned(a.si * b.si, _times(a.powers, b.powers, 1.0))
            if isinstance(n.op, ast.Div):
                if b.si == 0.0:
                    raise fail("divides by zero")
                return Dimensioned(a.si / b.si, _times(a.powers, b.powers, -1.0))
            if isinstance(n.op, ast.Pow):
                if not b.same(Dimensioned(0.0)):
                    raise fail(f"an exponent is a plain number, not a {b.dimension}")
                return Dimensioned(_real(a.si ** b.si, fail), _times(_ONE, a.powers, b.si))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and not n.keywords:
            x, name = [at(a) for a in n.args], n.func.id
            if name == "sqrt" and len(x) == 1:
                return Dimensioned(_real(x[0].si ** 0.5, fail), _times(_ONE, x[0].powers, 0.5))
            if name == "abs" and len(x) == 1:
                return Dimensioned(abs(x[0].si), x[0].powers)
            if name in ("min", "max") and len(x) == 2:
                both(x[0], x[1], "compares")
                return Dimensioned((min if name == "min" else max)(x[0].si, x[1].si), x[0].powers)
            if name in _PLAIN and len(x) == 1:
                if not x[0].same(Dimensioned(0.0)):
                    raise fail(f"{name} takes a plain number, not a {x[0].dimension}")
                return Dimensioned(_PLAIN[name](x[0].si))
        raise fail("a formula has names, numbers, + - * / **, sqrt, abs, min, max, " + ", ".join(_PLAIN))
    try:
        return at(tree)
    except (OverflowError, ValueError) as e:
        if isinstance(e, ConfigError):
            raise
        raise fail(str(e)) from None


def _times(a: Powers, b: Powers, k: float) -> Powers:
    return (a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2], a[3] + k * b[3])


def _real(x: Any, fail: Callable[[str], ConfigError]) -> float:
    if isinstance(x, complex):
        raise fail("has no real value")
    return float(x)


@dataclass(frozen=True)
class Judgement:
    """One quantity of a benchmark: its reference in SI units, how the difference is measured, the limit and its reason.

    ``metric``: ``relative`` |q − r| / max(|r|, scale); ``absolute`` |q − r|; ``exact`` the same whole number;
    ``order`` the rate at which the error falls between the last two levels, over the level number ``refine``, at least
    ``limit``. ``every``: all levels are judged, not only the last. ``of``: the calculated value that is judged."""

    name: str
    unit: str
    reference: Dimensioned
    metric: str
    limit: float
    reason: str
    scale: float = 0.0
    every: bool = False
    refine: str = ""
    of: str = ""


@dataclass(frozen=True)
class Manifest:
    """A checked file. ``case``: the function that calculates, with ``options`` in words and one table of numbers for
    each of its ``levels``; ``numbers``: every number of geometry, material and loads in SI units; ``seconds`` and
    ``megabytes``: the budget."""

    benchmark: str
    title: str
    tasks: tuple[str, ...]
    registered: str
    kind: str
    level: str
    data: str
    case: str
    options: dict[str, str]
    levels: tuple[dict[str, float], ...]
    numbers: dict[str, Dimensioned]
    quantities: tuple[Judgement, ...]
    falsifier: str
    limits: tuple[str, ...]
    digest: str
    seed: int | None = None
    seconds: float = 60.0
    megabytes: float = 2000.0
    raw: dict[str, Any] = field(default_factory=dict, repr=False)

    def plain(self) -> dict[str, float]:
        """The numbers without their dimensions, for the function that calculates."""
        return {k: v.si for k, v in self.numbers.items()}


def _words(v: Any, path: str, errors: list[tuple[str, str]], least: int = 8) -> str:
    if not isinstance(v, str) or len(v.strip()) < least:
        errors.append((path, f"expected a sentence, got {v!r}"))
        return ""
    return " ".join(v.split())


def _one_of(v: Any, words: Any, path: str, errors: list[tuple[str, str]]) -> str:
    if v not in words:
        errors.append((path, f"one of {', '.join(words)}, got {v!r}{suggest(str(v), list(words))}"))
        return next(iter(words))
    return str(v)


def _quantity(q: Any, known: Mapping[str, Dimensioned], levels: list[dict[str, float]], path: str,
              errors: list[tuple[str, str]]) -> Judgement | None:
    keys = ("name", "of", "unit", "value", "formula", "metric", "limit", "scale", "reason", "every", "refine")
    if not isinstance(q, Mapping):
        errors.append((path, f"expected a mapping with {', '.join(keys)}"))
        return None
    before = len(errors)
    errors += [(join(path, k), f'unknown key "{k}"{suggest(str(k), keys)}') for k in q if k not in keys]
    name = _words(q.get("name"), join(path, "name"), errors, 1)
    metric = _one_of(q.get("metric"), METRICS, join(path, "metric"), errors)
    reason = _words(q.get("reason"), join(path, "reason"), errors)
    unit = q.get("unit")
    try:
        if unit is None:
            raise ConfigError('is missing (a quantity without a dimension has the unit "1")', join(path, "unit"))
        want = _read(1.0 if str(unit) == "1" else f"1 {unit}", join(path, "unit"))
        given = [(k, _read(q[k], join(path, k)) if k == "value" else evaluate(str(q[k]), known, join(path, k)))
                 for k in ("value", "formula") if q.get(k) is not None]
        if not given:
            raise ConfigError("needs a value or a formula to be compared with", path)
        for k, v in given:
            if not v.same(want):
                raise ConfigError(f"is a {v.dimension}, the quantity a {want.dimension}", join(path, k))
        if len(given) == 2 and abs(given[0][1].si - given[1][1].si) > 1e-6 * abs(given[1][1].si):
            raise ConfigError(f"value and formula differ: {given[0][1].si:.10g} and {given[1][1].si:.10g} (SI)", path)
        limit = _read(q.get("limit"), join(path, "limit"))
        scale = _read(q.get("scale", 0.0), join(path, "scale"))
        flat = Dimensioned(0.0)
        if not limit.same(want if metric == "absolute" else flat):
            raise ConfigError(f"for the metric {metric} it is a {(want if metric == 'absolute' else flat).dimension}, "
                              f"got a {limit.dimension}", join(path, "limit"))
        if not (limit.si >= 0.0 if metric == "exact" else limit.si > 0.0):
            raise ConfigError(f"must be positive, got {q.get('limit')!r}", join(path, "limit"))
        if metric == "relative" and given[-1][1].si == 0.0 and not scale.si > 0.0:
            raise ConfigError("a relative difference to zero needs a scale", join(path, "scale"))
        if scale.si and not scale.same(want):
            raise ConfigError(f"is a {scale.dimension}, the quantity a {want.dimension}", join(path, "scale"))
    except ConfigError as e:
        errors += e.errors
        return None
    refine = str(q.get("refine") or "")
    if metric == "order" and (len(levels) < 2 or any(refine not in lv for lv in levels)):
        errors.append((join(path, "refine"), "an order needs at least two levels and the name of the number that is "
                       f"refined; the levels have {', '.join(levels[0]) if levels else 'none'}"))
    return None if len(errors) > before else Judgement(name, str(unit), given[-1][1], metric, limit.si, reason,
                                                       scale.si, bool(q.get("every", False)), refine,
                                                       str(q.get("of") or name))


def read_manifest(path: str | Path) -> Manifest:
    """Read and check one file; every problem is told with its place
    (:class:`~toporlogy.configuration.registry.ConfigError`)."""
    p = Path(path)
    raw = read_config(p)
    raw.pop("name", None)
    e: list[tuple[str, str]] = []
    e += [(str(k), f'unknown key "{k}"{suggest(str(k), _KEYS)}') for k in raw if k not in _KEYS]
    e += [(k, "is missing") for k in _NEEDED if raw.get(k) in (None, "", [], {})]
    if e:
        raise ConfigError(e)
    ident = str(raw["benchmark"])
    if ident != p.stem or not re.fullmatch(r"[A-Z][A-Za-z0-9_-]{1,40}", ident):
        e.append(("benchmark", f'is "{ident}" in the file {p.name}; a capital letter first, and the name of the file'))
    src = raw["source"] if isinstance(raw["source"], Mapping) else {}
    kind = _one_of(src.get("kind"), LEVELS, "source.kind", e)
    _words(src.get("what"), "source.what", e)
    _one_of(src.get("read"), READING_LEVELS, "source.read", e)
    if kind in _FROM_OUTSIDE:
        for k in ("where", "licence"):
            _words(src.get(k), f"source.{k}", e, 2)
    level = _one_of(raw["level"], ("E1", "E2", "E3", "E4"), "level", e)
    if level > LEVELS[kind]:
        e.append(("level", f"{level} is claimed, but a reference that is {kind} gives {LEVELS[kind]} at most"))
    data = _one_of(raw["data"], DATA, "data", e)
    if kind == "experimental" and data == "synthetic":
        e.append(("data", "a comparison with a measurement cannot rest on synthetic material data"))
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", str(raw["registered"])):
        e.append(("registered", f"expected a date like 2026-12-26, got {raw['registered']!r}"))
    known: dict[str, Dimensioned] = {}
    for section in ("geometry", "material", "loads"):
        part = raw.get(section) or {}
        if not isinstance(part, Mapping):
            e.append((section, "expected a mapping name -> number with its unit"))
            continue
        for k, v in part.items():
            if str(k) in known or str(k) == "pi" or not str(k).isidentifier():
                e.append((join(section, str(k)), "a name that is taken, or that a formula cannot use"))
                continue
            try:
                known[str(k)] = _read(v, join(section, str(k)))
            except ConfigError as x:
                e += x.errors
    run = raw["run"] if isinstance(raw["run"], Mapping) else {}
    known_run = ("case", "options", "levels", "budget")
    e += [(join("run", str(k)), f'unknown key "{k}"{suggest(str(k), known_run)}') for k in run if k not in known_run]
    case = _words(run.get("case"), "run.case", e, 1)
    options = {str(k): _words(v, f"run.options.{k}", e, 1) for k, v in (run.get("options") or {}).items()}
    levels: list[dict[str, float]] = []
    for i, lv in enumerate(run.get("levels") or [{}]):
        if not isinstance(lv, Mapping):
            e.append((f"run.levels.{i}", "expected a mapping name -> number"))
            continue
        try:
            levels.append({str(k): _read(v, f"run.levels.{i}.{k}").si for k, v in lv.items()})
        except ConfigError as x:
            e += x.errors
    if len({tuple(lv) for lv in levels}) > 1:
        e.append(("run.levels", "every level needs the same names"))
    budget = run.get("budget") or {}
    seconds, megabytes = (_positive(budget.get(k, d), f"run.budget.{k}", e) for k, d in (("seconds", 60.0),
                                                                                       ("megabytes", 2000.0)))
    q = raw["quantities"] if isinstance(raw["quantities"], list) else []
    judged = [_quantity(v, known, levels, f"quantities.{i}", e) for i, v in enumerate(q)]
    names = [j.name for j in judged if j is not None]
    if len(set(names)) < len(names):
        e.append(("quantities", "two quantities with the same name"))
    falsifier = _words(raw["falsifier"], "falsifier", e)
    limits = tuple(_words(v, f"limits.{i}", e, 4) for i, v in enumerate(
        raw["limits"] if isinstance(raw["limits"], list) else [raw["limits"]]))
    seed = raw.get("seed")
    if seed is not None and (isinstance(seed, bool) or not isinstance(seed, int) or seed < 0):
        e.append(("seed", f"expected a whole number >= 0, got {seed!r}"))
    if e:
        raise ConfigError(e)
    return Manifest(ident, str(raw["title"]), tuple(str(t) for t in raw["tasks"]), str(raw["registered"]), kind, level,
                    data, case, options, tuple(levels), known, tuple(j for j in judged if j is not None), falsifier,
                    limits, digest(_plain(raw)), seed, seconds, megabytes, raw)


def _positive(v: Any, path: str, errors: list[tuple[str, str]]) -> float:
    if isinstance(v, bool) or not isinstance(v, int | float) or not v > 0:
        errors.append((path, f"expected a positive number, got {v!r}"))
        return 1.0
    return float(v)


def _plain(v: Any) -> Any:
    """The content of a file as numbers, words, lists and tables (a date becomes its text)."""
    if isinstance(v, Mapping):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, list | tuple):
        return [_plain(x) for x in v]
    return v if v is None or isinstance(v, bool | int | float | str) else str(v)


def read_manifests(folder: str | Path) -> dict[str, Manifest]:
    """All ``*.yaml`` files of a folder by their names."""
    files = sorted(Path(folder).glob("*.yaml"))
    if not files:
        raise ConfigError(f"no benchmarks (*.yaml) in {folder}")
    out: dict[str, Manifest] = {}
    wrong: list[tuple[str, str]] = []
    for f in files:
        try:
            out[f.stem] = read_manifest(f)
        except ConfigError as e:
            wrong += [(f"{f.name}: {p}", m) for p, m in e.errors]
    if wrong:
        raise ConfigError(wrong)
    return out
