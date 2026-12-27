"""The file of a calibration: tests of a material, a law, what is given and what was held back.

::

    name: bearing rubber
    units: {stress: MPa}
    data: measured                       # or synthetic
    date: 2026-12-27
    law: yeoh                            # mooney_rivlin, gent, arruda_boyce, ogden; j2, chaboche for a metal
    fixed: {kappa: 1500}                 # what these tests cannot tell
    scatter: 2 %                         # one standard deviation, of the largest stress of a test; or a stress
    tests:
      tension: {file: tension.csv, kind: uniaxial}
      strip: {file: strip.csv, kind: planar, x: strain, strain: true}
      inflation: {file: inflation.csv, kind: equibiaxial, held_out: true}
    accept: {misfit: 0.1}                # for the tests that were held out, written down before
    source: {title: …, link: …, licence: …, read: …}

A table has a first line with the names of its columns; ``x`` and ``y`` say which two are meant (``stretch`` or
``strain`` and ``stress`` if nothing is said). Where the rubber kinds of tests ask for the length over the first length,
``strain: true`` says that the column holds the change of length over the first length. ``accept`` is the largest misfit
of a test that was held out (root mean square of the differences over that of the data) with which the law still counts
as confirmed. It belongs into the file before the tests are looked at; without it the comparison is reported and not
judged."""
from __future__ import annotations

import datetime
import hashlib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.drawings import read_mapping
from toporlogy.configuration.fatigue_section import read_columns
from toporlogy.configuration.registry import ConfigError, join, suggest
from toporlogy.configuration.values import Name, Number, Word
from toporlogy.optimization.calibration import LAWS, TESTS, CalibrationError, SpecimenTest, parameter_names
from toporlogy.optimization.material_identification import UNIT_FACTORS

__all__ = ["CalibrationFile", "read_calibration_file"]

_TEXT = Name()
_WHOLE = Number(least=1, whole=True)
_FILE = _table(_p("name", ..., _TEXT), _p("units", ...), _p("data", ..., Word(("measured", "synthetic"))),
               _p("date", None), _p("law", ..., Word(tuple(LAWS))), _p("terms", 1, _WHOLE), _p("fixed", None),
               _p("bounds", None), _p("scatter", None), _p("tests", ...), _p("accept", None),
               _p("source", None), _p("starts", 8, _WHOLE), _p("seed", 0, Number(least=0, whole=True)))
_MAPPINGS = ("units", "fixed", "bounds", "tests", "accept", "source")
_TEST = _table(_p("file", ..., _TEXT), _p("kind", ..., Word(tuple(TESTS))), _p("x", None, _TEXT), _p("y", None, _TEXT),
               _p("strain", False, bool), _p("scatter", None), _p("held_out", False, bool))
_SOURCE = _table(*(_p(k, ..., _TEXT) for k in ("title", "link", "licence", "read")))


@dataclass(frozen=True)
class CalibrationFile:
    """A file that was read: the ``tests`` with their points, the rest as written in ``spec``, ``files`` (name of the
    test → path and digest of its table), ``digest`` of the file itself."""

    spec: dict[str, Any]
    tests: tuple[SpecimenTest, ...]
    fixed: dict[str, float]
    given: dict[str, dict[str, Any]]
    bounds: dict[str, tuple[float, float]]
    files: dict[str, dict[str, Any]]
    digest: str
    unit: str


def _digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _spread(v: Any, y: np.ndarray, path: str, errors: list[tuple[str, str]]) -> float | None:
    """One standard deviation from ``2 %`` (of the largest stress of the test) or a stress."""
    try:
        s = 0.01 * float(str(v).rstrip().removesuffix("%")) * float(np.abs(y).max()) if str(v).rstrip().endswith("%") \
            else float(v)
        if s > 0.0 and np.isfinite(s):
            return s
    except (TypeError, ValueError):
        pass
    errors.append((path, f"expected a positive stress, or a part such as 2 % of the largest one, got {v!r}"))
    return None


def _one(name: str, raw: Any, folder: Path, common: Any, errors: list[tuple[str, str]]
         ) -> tuple[SpecimenTest | None, dict[str, Any]]:
    path, before = f"tests.{name}", len(errors)
    q = read_mapping(raw, _TEST, path, errors)
    if len(errors) > before:
        return None, {}
    at = folder / q["file"]
    try:
        table, digest = read_columns(at), _digest(at.read_bytes())
    except (OSError, ValueError) as e:
        errors.append((join(path, "file"), f"{q['file']}: {e}"))
        return None, {}
    picked = []
    for key, usual in (("x", ("stretch", "strain")), ("y", ("stress",))):
        name_ = q[key] or next((u for u in usual if u in table), None)
        if name_ not in table:
            errors.append((join(path, key), f"{q['file']} has no column {name_ or ' or '.join(usual)!r}; it has "
                                            f"{', '.join(table)}"))
            return None, {}
        picked.append(name_)
    x, y = table[picked[0]], table[picked[1]]
    strain = q["strain"] or (q["x"] is None and picked[0] == "strain")
    if q["kind"] != "bar" and strain:
        x = x + 1.0
    scatter = q["scatter"] if q["scatter"] is not None else common
    if scatter is None:
        errors.append((join(path, "scatter"), "is missing: how far measured stresses of the same material scatter, one "
                                              "standard deviation, for example 2 %; the error bars rest on it"))
        return None, {}
    s = _spread(scatter, y, join(path, "scatter"), errors)
    if s is None:
        return None, {}
    try:
        test = SpecimenTest(name, q["kind"], x, y, s, q["held_out"], digest)
    except CalibrationError as e:
        errors.append((path, str(e).removeprefix(f"{name}: ")))
        return None, {}
    return test, {"file": q["file"], "sha256": digest, "columns": picked, "points": len(x)}


def read_calibration_file(source: str | Path | Mapping[str, Any], folder: str | Path | None = None) -> CalibrationFile:
    """Read and check a file (or a mapping, with the ``folder`` of its tables); all mistakes come back at once."""
    if isinstance(source, Mapping):
        raw, base, digest = dict(source), Path(folder or "."), ""
    else:
        at = Path(source)
        try:
            data = at.read_bytes()
            raw = yaml.safe_load(data.decode("utf-8-sig"))
        except (OSError, UnicodeDecodeError, yaml.YAMLError) as e:
            raise ConfigError(f"{at}: {e}") from None
        base, digest = Path(folder) if folder is not None else at.parent, _digest(data)
    errors: list[tuple[str, str]] = []
    q = read_mapping(raw, _FILE, "", errors)
    errors += [(k, f"expected a mapping, got {q[k]!r}") for k in _MAPPINGS if k in q and not isinstance(
        q[k], Mapping) and (q[k] is not None or k in ("units", "tests"))]
    if errors:
        raise ConfigError(errors)
    unit = str(q["units"].get("stress"))
    if set(q["units"]) != {"stress"} or unit not in UNIT_FACTORS["stress"]:
        errors.append(("units", f"needs stress: {' | '.join(UNIT_FACTORS['stress'])}, got {q['units']!r}"))
    date = q["date"]
    if date is not None and not isinstance(date, datetime.date):
        errors.append(("date", f"expected a day such as 2026-12-27, got {date!r}"))
    q["date"] = None if date is None else str(date)
    names = parameter_names(q["law"], q["terms"])
    if q["terms"] > 1 and not any("[" in k for k in names):
        errors.append(("terms", f"{q['law']} has no terms that could be more than one"))
    fixed, given, bounds = {}, {}, {}
    for k, v in (q["fixed"] or {}).items():
        path = f"fixed.{k}"
        if k not in names:
            errors.append((path, f"{q['law']} has no parameter {k!r}{suggest(str(k), list(names))}; it has "
                                 f"{', '.join(names)}"))
            continue
        d = v if isinstance(v, Mapping) else {"value": v}
        more = {i for i in d if i not in ("value", "reason", "range")}
        try:
            fixed[k] = float(d["value"])
            lo, hi = (float(r) for r in d["range"]) if "range" in d else (0.5 * fixed[k], 2.0 * fixed[k])
            if more or not lo < hi:
                raise ValueError
        except (KeyError, TypeError, ValueError):
            errors.append((path, f"expected a number, or {{value: …, reason: …, range: [low, high]}}, got {v!r}"))
            continue
        given[k] = {"reason": str(d.get("reason") or "given in the calibration file, not fitted; range: half to twice, "
                                                     "chosen by the library"), "range": [lo, hi]}
    for k, v in (q["bounds"] or {}).items():
        try:
            lo, hi = (float(x) for x in v)
            if k not in names or k in fixed or not lo < hi:
                raise ValueError
            bounds[k] = (lo, hi)
        except (TypeError, ValueError):
            errors.append((f"bounds.{k}", f"expected [low, high] for a parameter that is fitted, got {v!r}"))
    accept = q["accept"]
    if accept is not None:
        accept = read_mapping(accept, _table(_p("misfit", ..., Number(above=0.0))), "accept", errors)
    if q["source"] is not None:
        q["source"] = read_mapping(q["source"], _SOURCE, "source", errors)
    tests, files = [], {}
    for name, v in q["tests"].items():
        t, f = _one(str(name), v, base, q["scatter"], errors)
        if t is not None:
            tests.append(t)
            files[t.name] = f
    if not q["tests"]:
        errors.append(("tests", "has no test"))
    for t in tests:
        if t.kind not in LAWS[q["law"]].tests:
            errors.append((f"tests.{t.name}.kind", f"{q['law']} answers tests of the kind "
                                                   f"{', '.join(LAWS[q['law']].tests)} here, not {t.kind}"))
    if tests and all(t.held_out for t in tests):
        errors.append(("tests", "every test is held out; nothing is left for the fit"))
    if errors:
        raise ConfigError(errors)
    q["accept"] = accept
    return CalibrationFile(q, tuple(tests), fixed, given, bounds, files, digest, unit)
