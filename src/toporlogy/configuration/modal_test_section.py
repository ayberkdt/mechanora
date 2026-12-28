"""The section ``modal_test`` of an analysis file: what was measured when the part was struck or shaken::

    modes: 10
    modal_test:
      tapped:
        kind: measured
        data: tapped.csv                                        # columns t, F, a1, a2, …
        time: t
        forces: {hammer: {column: F, at: [20, 30], along: -y, unit: N}}
        sensors:                                                # the column has the name of the sensor
          a1: {at: [20, 30], along: y, unit: m/s^2}
          a2: {at: [80, 30], along: y, unit: m/s^2}
        taps: {length: 2 s, decay: 0.5 s}
        band: [50 Hz, 900 Hz]
        hold_out: [a2]
        update: {material.E: 0.1, supports.0.normal: 0.5}
    limits: [{modal_test: tapped, within: 0.05, mac: 0.9}]

**Data.** A table with a line of names: samples at even times (``time``: the column with them), or responses that
another program has made of them (``frequency``: the column with the frequencies; for every sensor and force two
columns, ``"a1/hammer re"`` and ``"a1/hammer im"``). ``unit`` of a column is needed if the file has ``units``.
``measures`` says whether the sensors tell an ``acceleration``, a ``velocity`` or a ``displacement``. ``at`` is the
place on the drawing and ``along`` the direction in which a sensor counts as positive or a force acts: an axis with or
without a sign, or a vector in space. ``kind`` is ``measured`` or ``synthetic``: numbers that a program has made say
nothing about a part.

**Segments.** ``taps``: ``length`` of the time that is used after every blow, ``decay`` as in
:mod:`toporlogy.solvers.modal_test`, ``level``: the share of the largest force at which a blow is seen. ``noise``:
``length`` of a segment and ``overlap`` for a part that is shaken all the time; ``estimator``: H1 or H2.

**What is done with it** (:mod:`toporlogy.execution.part_modal_test`). Modes in the ``band`` (at most ``most``), each
with its calculated partner. ``hold_out``: sensors that take no part in anything but the last comparison. ``update``:
numbers of this file, by their places, that may move so that the frequencies agree, each with the share by which it is
not known; ``trust``: the share by which a calculated frequency may be off for other reasons (mesh, drawing).
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.drawings import POSITIVE, read_mapping
from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.fatigue_section import read_columns
from toporlogy.configuration.registry import join, suggest
from toporlogy.configuration.scatter_section import _at, _number
from toporlogy.configuration.units import UnitError, active, convert
from toporlogy.configuration.values import DIM, DIRECTION, Name, Number, Numbers, Word, Words, misfits

__all__ = ["MODAL_TEST", "MODAL_TEST_NOISE", "MODAL_TEST_POINT", "MODAL_TEST_TAPS", "read_modal_tests"]

MEASURES = {"displacement": (0, "length"), "velocity": (1, "length/time"), "acceleration": (2, "length/time^2")}
_TEXT, _SHARE = Name(), Number(above=0.0, below=1.0)
MODAL_TEST = _table(_p("kind", ..., Word(("measured", "synthetic"))), _p("data", ..., _TEXT), _p("time", None, _TEXT),
                    _p("frequency", None, _TEXT), _p("forces", ...), _p("sensors", ...),
                    _p("measures", "acceleration", Word(tuple(MEASURES))), _p("taps", None), _p("noise", None),
                    _p("band", ..., Numbers(2, POSITIVE), "1/time"),
                    _p("most", 20, Number(least=1, most=60, whole=True)),
                    _p("hold_out", (), Words(empty=True)), _p("update", None), _p("trust", 0.005, _SHARE),
                    _p("source", None, _TEXT))
MODAL_TEST_POINT = _table(_p("at", ..., Numbers(DIM), "length"), _p("along", ..., DIRECTION),
                          _p("column", None, _TEXT), _p("unit", None, _TEXT))
MODAL_TEST_TAPS = _table(_p("length", ..., POSITIVE, "time"), _p("decay", None, POSITIVE, "time"),
                         _p("level", 0.2, _SHARE))
MODAL_TEST_NOISE = _table(_p("length", ..., POSITIVE, "time"), _p("overlap", 0.5, Number(least=0.0, below=1.0)),
                          _p("estimator", "H1", Word(("H1", "H2"))), _p("window", "hann", Word(("hann", "none"))))


def _factor(unit: str | None, kind: str, path: str, errors: list[tuple[str, str]]) -> float:
    system = active()
    if unit is None:
        if system is not None:
            errors.append((path, "is needed because the file has units"))
        return 1.0
    if system is None:
        errors.append((path, "the file has no units to turn it into"))
        return 1.0
    try:
        return convert(f"1 {unit}", kind, system)
    except UnitError as e:
        errors.append((path, str(e)))
        return 1.0


def _points(value: Any, what: str, unit: str, dim: int, path: str, errors: list[tuple[str, str]]
            ) -> dict[str, dict[str, Any]]:
    if not isinstance(value, Mapping) or not value:
        errors.append((path, f"names of the {what} with the place and the direction of each"))
        return {}
    out = {}
    for name, v in value.items():
        at = join(path, str(name))
        before = len(errors)
        q = read_mapping(v, MODAL_TEST_POINT, at, errors)
        if not q or len(errors) > before:
            continue
        errors += misfits(q, MODAL_TEST_POINT, dim, at)
        way = np.eye(3)["xyz".index(q["along"])] if isinstance(q["along"], str) else np.asarray(q["along"], float)
        if np.any(way[dim:]):
            errors.append((join(at, "along"), "a plane part has the directions x and y"))
        q["along"] = [float(v) for v in way[:dim] / np.linalg.norm(way)]
        q["factor"] = _factor(q["unit"], unit, join(at, "unit"), errors)
        q["column"] = q["column"] or str(name)
        out[str(name)] = q
    return out


def _table_of(q: dict[str, Any], path: str, folder: Path, errors: list[tuple[str, str]]) -> None:
    """The columns of the data: ``samples`` {t, force, motion} or ``responses`` {f, H}."""
    try:
        columns = read_columns(folder / q["data"])
    except (OSError, ValueError, UnicodeDecodeError) as e:
        errors.append((join(path, "data"), str(e) if isinstance(e, ValueError) else f"{q['data']}: "
                       f"{e.__class__.__name__}"))
        return
    key = "time" if q["time"] else "frequency"
    names = [q[key]] + ([v["column"] for k in ("forces", "sensors") for v in q[k].values()] if q["time"] else [
        f"{s}/{f} {part}" for s in q["sensors"] for f in q["forces"] for part in ("re", "im")])
    lost = [n for n in names if n not in columns]
    if lost:
        errors.append((join(path, "data"), f'no column "{lost[0]}" in {q["data"]}' + suggest(lost[0], list(columns))))
        return
    first = columns[q[key]]
    if len(first) < 16 or np.any(np.diff(first) <= 0.0):
        errors.append((join(path, key), "needs 16 lines or more, in growing order"))
        return
    if q["time"]:
        step = float(first[-1] - first[0]) / (len(first) - 1)
        if float(np.abs(first - first[0] - step * np.arange(len(first))).max()) > 0.01 * step:
            errors.append((join(path, "time"), "the samples are not at even times"))
            return
        q["samples"] = {"rate": 1.0 / step, **{k: np.column_stack([columns[v["column"]] * v["factor"] for v in q[
            k].values()]) for k in ("forces", "sensors")}}
    else:
        q["responses"] = {"f": first, "H": np.array([[(columns[f"{s}/{f} re"] + 1j * columns[f"{s}/{f} im"]) * q[
            "sensors"][s]["factor"] / q["forces"][f]["factor"] for f in q["forces"]] for s in q["sensors"]]
            ).transpose(2, 0, 1)}


def _allowed(value: Any, raw: Mapping[str, Any], path: str, errors: list[tuple[str, str]]) -> dict[str, float]:
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        errors.append((path, "places of numbers in this file, each with the share by which it is not known"))
        return {}
    out = {}
    for place, share in value.items():
        at = join(path, str(place))
        if isinstance(share, bool) or not isinstance(share, int | float) or not 0.0 < float(share) <= 2.0:
            errors.append((at, "the share by which the number is not known, 0.1 for ten per cent"))
            continue
        try:
            if _number(_at(raw, str(place)))[0] <= 0.0:
                errors.append((at, "only a positive number can be sought"))
                continue
        except (KeyError, IndexError, ValueError, TypeError):
            errors.append((at, f'there is no number at the place "{place}" of this file'))
            continue
        out[str(place)] = float(share)
    return out


def read_modal_tests(value: Any, raw: Mapping[str, Any], out: Mapping[str, Any], dim: int, folder: Path,
                     errors: list[tuple[str, str]]) -> dict[str, dict[str, Any]]:
    """The section, checked, with its data. ``out``: the sections that were read before it."""
    if value is None:
        return {}
    if not isinstance(value, Mapping) or not value:
        errors.append(("modal_test", "names of tests, each with its data"))
        return {}
    found = {}
    for name, v in value.items():
        path, before = join("modal_test", str(name)), len(errors)
        q = read_mapping(v, MODAL_TEST, path, errors)
        if not q or len(errors) > before:
            continue
        if (q["time"] is None) == (q["frequency"] is None):
            errors.append((path, "either time (samples) or frequency (responses) names the first column"))
        elif q["time"] is not None and (q["taps"] is None) == (q["noise"] is None):
            errors.append((path, "samples need either taps or noise: how they are cut into segments"))
        elif q["frequency"] is not None and not (q["taps"] is None and q["noise"] is None):
            errors.append((path, "responses are not cut into segments; taps and noise are for samples"))
        for key, table in (("taps", MODAL_TEST_TAPS), ("noise", MODAL_TEST_NOISE)):
            if q[key] is not None:
                q[key] = read_mapping(q[key], table, join(path, key), errors)
        if not q["band"][0] < q["band"][1]:
            errors.append((join(path, "band"), "from a lower to a higher frequency"))
        q["order"], unit = MEASURES[q["measures"]]
        q["sensors"] = _points(q["sensors"], "sensors", unit, dim, join(path, "sensors"), errors)
        q["forces"] = _points(q["forces"], "forces", "force", dim, join(path, "forces"), errors)
        for s in q["hold_out"]:
            if s not in q["sensors"]:
                errors.append((join(path, "hold_out"), f'no sensor "{s}"' + suggest(s, list(q["sensors"]))))
        if q["sensors"] and len(set(q["hold_out"])) >= len(q["sensors"]):
            errors.append((join(path, "hold_out"), "leaves no sensor for the comparison"))
        q["update"] = _allowed(q["update"], raw, join(path, "update"), errors)
        if len(errors) == before:
            _table_of(q, path, folder, errors)
        if len(errors) == before:
            found[str(name)] = q
    if found and not out["modes"]:
        errors.append(("modal_test", "needs modes: how many modes are calculated"))
    return found
