"""The section ``motion`` of an analysis file: a part that falls, is hit, or is let go, step by step in time::

    supports: [{type: floor, where: sole, name: ground}]          # presses where it touches, does not hold
    loads: {weight: [{type: gravity, acceleration: [0, -9.81 m/s^2]}]}
    motion:
      drop:
        velocity: [0, -3 m/s]                                    # of the whole part, or {ball: […], plate: […]}
        loads: {weight: {hold: true}}                            # as in a history: ramp, hold or table
        until: 2 ms
        step: 1 us
        restitution: 0
        damping: {ratio: 0.02, at: 2 kHz}
        watch: [{name: corner, at: [40, 0], along: y}]
    limits:
      - {motion: drop, stress: von_mises, upper: 250 MPa, safety: 1.2}
      - {motion: drop, watch: corner, upper: 3 mm}

``start: pull`` lets the part go from the state at rest that it has under a load case. ``damping``: a ratio of critical
damping at one frequency; it grows in proportion to the frequency, and a part that flies is not slowed. ``restitution``:
what a node that meets another face keeps of its speed (:mod:`toporlogy.fem.mesh.motion` says why 0 is right for a body
that is drawn). Without ``step`` a wave crosses the smallest cell in one. ``watch``: what is followed, ``take``
``displacement`` or ``velocity``.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import Any

from toporlogy.configuration.drawings import POSITIVE, read_mapping
from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.registry import join, suggest
from toporlogy.configuration.values import DIM, Name, Number, Numbers, Table, Word

__all__ = ["MOTION", "MOTION_DAMPING", "MOTION_WATCH", "read_motions"]

_TEXT = Name()
MOTION = _table(_p("until", ..., POSITIVE, "time"), _p("step", None, POSITIVE, "time"), _p("velocity", None),
                _p("loads", None, Table(None, "course")), _p("start", None, _TEXT),
                _p("restitution", 0.0, Number(least=0.0, most=1.0)), _p("damping", None), _p("watch", []),
                _p("steps", 200_000, Number(least=1, most=10_000_000, whole=True)))
MOTION_DAMPING = _table(_p("ratio", ..., Number(least=0.0, below=1.0)), _p("at", ..., POSITIVE, "1/time"))
MOTION_WATCH = _table(_p("name", None, _TEXT), _p("at", None, Numbers(DIM), "length"), _p("point", None, _TEXT),
                      _p("along", ..., Word(("x", "y", "z"))),
                      _p("take", "displacement", Word(("displacement", "velocity"))))
_VELOCITY = _table(_p("velocity", ..., Numbers(DIM), "length/time"))


def _velocity(value: Any, parts: list[str], dim: int, path: str, errors: list[tuple[str, str]]) -> Any:
    def one(v: Any, at: str) -> list[float] | None:
        wrong: list[tuple[str, str]] = []
        q = read_mapping({"velocity": v}, _VELOCITY, "", wrong)
        errors.extend((at + p[len("velocity"):], t) for p, t in wrong)
        if wrong or not q:
            return None
        if len(q["velocity"]) != dim:
            errors.append((at, f"needs {dim} numbers"))
            return None
        return [float(x) for x in q["velocity"]]
    if value is None:
        return None
    if not isinstance(value, Mapping):
        return one(value, path)
    out = {}
    for k, v in value.items():
        if str(k) not in parts:
            errors.append((join(path, str(k)), f'no part or region "{k}"' + suggest(str(k), parts)))
            continue
        out[str(k)] = one(v, join(path, str(k)))
    return out


def read_motions(value: Any, out: Mapping[str, Any], cases: list[str], parts: list[str], dim: int,
                 course: Callable[[Any, str, list[tuple[str, str]]], dict[str, Any] | None],
                 errors: list[tuple[str, str]]) -> dict[str, dict[str, Any]]:
    """The section, checked. ``out``: the sections that were read before it; ``course``: what reads the factor of a
    load over the time."""
    if value is None:
        return {}
    if not isinstance(value, Mapping) or not value:
        errors.append(("motion", "names of motions, each with its data"))
        return {}
    found = {}
    if any(not (m or {}).get("rho") for m in out["materials"].values()):
        errors.append(("motion", "every material needs a density (rho)"))
    if out["plane"] == "axisymmetric":
        errors.append(("motion", "is not for a body of revolution yet"))
    for name, v in value.items():
        path, before = join("motion", str(name)), len(errors)
        q = read_mapping(v, MOTION, path, errors)
        if not q or len(errors) > before:
            continue
        q["name"] = str(name)
        q["velocity"] = _velocity(q["velocity"], parts, dim, join(path, "velocity"), errors)
        loads = {}
        for case, c in (q["loads"] or {}).items():
            at = join(path, f"loads.{case}")
            if case not in cases:
                errors.append((at, f'no load case "{case}"' + suggest(str(case), cases)))
            got = course(c, at, errors)
            if got:
                loads[str(case)] = got
        q["loads"] = loads
        if q["start"] is not None and q["start"] not in cases:
            errors.append((join(path, "start"), f'no load case "{q["start"]}"' + suggest(q["start"], cases)))
        if q["damping"] is not None:
            q["damping"] = read_mapping(q["damping"], MOTION_DAMPING, join(path, "damping"), errors) or None
        watch: list[dict[str, Any]] = []
        for j, w in enumerate(q["watch"] if isinstance(q["watch"], list) else [q["watch"]]):
            at, seen = f"{path}.watch.{j}", len(errors)
            r = read_mapping(w, MOTION_WATCH, at, errors)
            if not r or len(errors) > seen:
                continue
            if (r["at"] is None) == (r["point"] is None):
                errors.append((at, "needs one of at (the nearest node) and point"))
            elif r["point"] is not None and r["point"] not in out["points"]:
                errors.append((join(at, "point"), f'no point "{r["point"]}"{suggest(r["point"], list(out["points"]))}'))
            elif r["at"] is not None and len(r["at"]) != dim:
                errors.append((join(at, "at"), f"needs {dim} numbers"))
            if "xyz".index(r["along"]) >= dim:
                errors.append((join(at, "along"), "a plane part has the axes x and y"))
            r["name"] = r["name"] or f"{r['take']} {r['along']} {j + 1}"
            if r["name"] in [o["name"] for o in watch]:
                errors.append((join(at, "name"), f'"{r["name"]}" is given twice'))
            watch.append(r)
        q["watch"] = watch
        if q["velocity"] is None and not loads and q["start"] is None:
            errors.append((path, "nothing moves: give a velocity, loads or a start"))
        if q["step"] is not None and q["step"] > q["until"]:
            errors.append((join(path, "step"), "is longer than the motion"))
        if len(errors) == before:
            found[str(name)] = q
    return found
