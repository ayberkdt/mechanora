"""The growth law of a material and the section ``growth`` of an analysis file: how long a crack takes to grow::

    material:
      E: 72 GPa
      nu: 0.33
      yield: 345 MPa
      growth: {rate: 1.0e-4 mm, at: 10 MPa*m^0.5, m: 3.2, range: [5 MPa*m^0.5, 35 MPa*m^0.5], gamma: 0.6,
               toughness: 60 MPa*m^0.5}
    cracks: {flaw: {face: flaw}}                                    # a line of points of the drawing
    fatigue: {flight: {blocks: [{cycles: 200, loads: {pull: [0.2, 1.0]}}, {loads: {pull: [0, 1.5]}}]}}
    growth: {slow: {crack: flaw, programme: flight, until: 20 mm}}
    limits: [{growth: slow, lower: 300, safety: 3}]

**Law** (:mod:`toporlogy.core.crack_growth`). ``rate`` is the growth of one cycle whose stress intensity goes from 0 to
``at``, ``m`` the slope, ``range`` the ranges that were measured. C of a handbook, for da/dN in metres and K in MPa√m,
is ``rate: C m`` at ``at: 1 MPa*m^0.5``. ``gamma`` is Walker's exponent for cycles that do not begin at zero (1: only
the range counts), ``threshold`` the range below which nothing grows, ``toughness`` that at which the part breaks, and
``forman: true`` lets the rate rise towards it. Numbers of one material, thickness and environment; short cracks are not
in them.

**Programme.** One of the section ``fatigue``; its blocks with ``loads``. ``until``: how far the crack grows at most.
``step``: how far it grows between two meshes; by default a quarter of its length, and at most as far as the integrals
around its tip reach (six cells).
``retardation: {exponent: 1.3}``: Wheeler's, after overloads; ``yield`` and ``zone`` are those of the material and of
the plane if they are not given (:class:`toporlogy.core.crack_growth.Retardation`).
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any

from toporlogy.configuration.drawings import POSITIVE, read_mapping
from toporlogy.configuration.drawings import param as _p
from toporlogy.configuration.drawings import param_table as _table
from toporlogy.configuration.registry import join, suggest
from toporlogy.configuration.values import Name, Number, Numbers
from toporlogy.core.crack_growth import GrowthLaw, Retardation

__all__ = ["GROWTH", "GROWTH_LAW", "RETARDATION", "growth_law", "read_growth", "read_growth_law", "retardation"]

_K, _L, _TEXT = "force/length^1.5", "length", Name()
GROWTH_LAW = _table(_p("rate", ..., POSITIVE, _L), _p("at", ..., POSITIVE, _K), _p("m", ..., POSITIVE),
                    _p("range", ..., Numbers(2, POSITIVE), _K), _p("gamma", 1.0, Number(least=0.0, most=1.0)),
                    _p("threshold", 0.0, Number(least=0.0), _K), _p("toughness", None, POSITIVE, _K),
                    _p("forman", False, bool), _p("source", None, _TEXT))
GROWTH = _table(_p("crack", ..., _TEXT), _p("programme", ..., _TEXT), _p("until", None, POSITIVE, _L),
                _p("step", None, POSITIVE, _L), _p("retardation", None))
RETARDATION = _table(_p("exponent", ..., POSITIVE), _p("yield", None, POSITIVE, "force/length^2"),
                     _p("zone", None, POSITIVE))


def read_growth_law(value: Any, path: str, errors: list[tuple[str, str]]) -> dict[str, Any] | None:
    """The mapping ``growth`` of a material, checked."""
    before = len(errors)
    q = read_mapping(value, GROWTH_LAW, path, errors)
    if len(errors) > before:
        return None
    try:
        growth_law(q)
    except ValueError as e:
        errors.append((path, str(e)))
        return None
    return q


def growth_law(q: Mapping[str, Any]) -> GrowthLaw:
    """The law of a mapping that :func:`read_growth_law` has checked."""
    return GrowthLaw(q["rate"], q["at"], q["m"], (q["range"][0], q["range"][1]), q["gamma"], q["threshold"],
                     math.inf if q["toughness"] is None else q["toughness"], q["forman"], source=q["source"] or "")


def read_growth(raw: Any, out: Mapping[str, Any], errors: list[tuple[str, str]]) -> dict[str, dict[str, Any]]:
    """The section ``growth``; ``out``: the sections that were read before it."""
    if raw is None:
        return {}
    if not isinstance(raw, Mapping):
        errors.append(("growth", f"expected a mapping name → {{crack: …, programme: …}}, got {raw!r}"))
        return {}
    found: dict[str, dict[str, Any]] = {}
    for name, v in raw.items():
        path, before = f"growth.{name}", len(errors)
        q = read_mapping(v, GROWTH, path, errors)
        if len(errors) > before:
            continue
        for key, there, what in (("crack", out["cracks"], "crack"), ("programme", out["fatigue"], "programme")):
            if q[key] not in there:
                errors.append((join(path, key), f'no {what} "{q[key]}"{suggest(q[key], list(there))}'))
        crack = out["cracks"].get(q["crack"])
        if crack is not None and crack.get("face") is None:
            errors.append((join(path, "crack"), "grows only if it is a line of the drawing (face)"))
        if q["retardation"] is not None:
            q["retardation"] = r = read_mapping(q["retardation"], RETARDATION, join(path, "retardation"), errors)
            flow = [m.get("yield") for m in out["materials"].values() if m and m.get("growth") is not None]
            if "yield" in r and r["yield"] is None and any(not isinstance(y, int | float) for y in flow):
                errors.append((join(path, "retardation"), "needs yield, or a material with one yield stress"))
        found[str(name)] = q
    if found and out["history"] is not None:
        errors.append(("growth", "needs stresses that add; not together with history"))
    if found and any(c["type"] == "contact" for c in out["connections"]):
        errors.append(("growth", "needs stresses that add; not together with contact"))
    if found and all((m or {}).get("growth") is None for m in out["materials"].values()):
        errors.append(("growth", "no material has a law of crack growth (material.growth)"))
    return found


def retardation(q: Mapping[str, Any] | None, flow: float | None, plane: str) -> Retardation | None:
    """Of the entry ``retardation``, with the yield stress of the material and the zone of the plane as defaults."""
    if q is None:
        return None
    y = q["yield"] if q["yield"] is not None else flow
    assert y is not None
    zone = q["zone"] if q["zone"] is not None else (1.0 if plane == "stress" else 1.0 / 3.0) / math.pi
    return Retardation(q["exponent"], y, zone)
