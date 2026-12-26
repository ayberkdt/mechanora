"""Drawings in configuration files: outlines of plane parts with holes, regions inside and named points.

Used by analyses (:mod:`toporlogy.configuration.analysis`) and by studies on a mesh
(:mod:`toporlogy.configuration.mesh_build`). An outline is ``polygon``, ``rectangle``, ``circle``, ``ellipse``,
``slot``, ``spline`` (closed) or ``path`` with straight, round, elliptic and smooth pieces
(:mod:`toporlogy.core.drawing`)::

    outline: {type: polygon, points: [[0, 0], [100, 0], [100, 25], [30, 25], [30, 110], [0, 110]],
              names: [bottom, tip, upper, inner, top, wall], radii: [0, 4, 4, 8, 4, 0]}
    holes: [{type: circle, centre: [15, 95], radius: 5, name: hole}]
    inside: [{region: ring, type: circle, centre: [15, 95], radius: 9}]
    marks: {load: [100, 12.5]}
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from toporlogy.configuration.registry import REQUIRED, ConfigError, Param, join, suggest
from toporlogy.configuration.units import is_quantity
from toporlogy.core import drawing as dr

__all__ = ["OUTLINES", "SIDES", "drawn", "lengths", "loop", "loops", "param", "param_table", "read_mapping",
           "read_outline", "sides_of", "typed"]

_L = "length"


def param(name: str, default: Any = ..., kind: Any = None, unit: str = "") -> Param:
    return Param(name, REQUIRED if default is ... else default, kind, nullable=default is None, unit=unit)


def param_table(*params: Param) -> dict[str, Param]:
    return {p.name: p for p in params}


OUTLINES: dict[str, dict[str, Param]] = {
    "polygon": param_table(param("points", ..., list, _L), param("names", None, list), param("radii", 0.0, list, _L),
                     param("corners", None, list)),
    "rectangle": param_table(param("lo", ..., list, _L), param("hi", ..., list, _L), param("names", None, list),
                       param("radii", 0.0, list, _L), param("corners", None, list)),
    "circle": param_table(param("centre", ..., list, _L), param("radius", ..., float, _L), param("name", "", str)),
    "ellipse": param_table(param("centre", ..., list, _L), param("semi_axes", ..., list, _L),
                           param("angle", 0.0, float), param("name", "", str)),
    "spline": param_table(param("points", ..., list, _L), param("name", "", str)),
    "slot": param_table(param("a", ..., list, _L), param("b", ..., list, _L), param("radius", ..., float, _L),
                  param("name", "", str)),
    "path": param_table(param("start", ..., list, _L), param("moves", ..., list)),
}
SIDES = param_table(param("outline"), param("holes", [], list), param("inside", [], list), param("marks", None),
              param("region", "part", str))
"""Keys of a drawing."""


def read_mapping(spec: Any, table: Mapping[str, Param], path: str, errors: list[tuple[str, str]],
                 skip: tuple[str, ...] = ()) -> dict[str, Any]:
    """The mapping ``spec`` with defaults, checked against ``table``."""
    if not isinstance(spec, Mapping):
        errors.append((path, f"expected a mapping with {', '.join(table)}; got {spec!r}"))
        return {}
    out: dict[str, Any] = {}
    for key in spec:
        if key is True:
            errors.append((path, 'YAML reads the key "on" as true; the place is called "where"'))
        elif key not in table and key not in skip:
            errors.append((join(path, str(key)), f'unknown key "{key}"{suggest(str(key), list(table))}'))
    for name, p in table.items():
        if name not in spec:
            if p.required:
                errors.append((join(path, name), "is missing"))
            else:
                out[name] = p.default
            continue
        try:
            out[name] = p.coerce(spec[name], join(path, name))
        except ConfigError as e:
            errors.extend(e.errors)
    return out


def typed(spec: Any, tables: Mapping[str, dict[str, Param]], kind: str, path: str, errors: list[tuple[str, str]]
          ) -> dict[str, Any]:
    """``{type: name, …}`` with the parameters of that type."""
    if not isinstance(spec, Mapping) or "type" not in spec:
        errors.append((path, f"expected {{type: {' | '.join(tables)}, …}}, got {spec!r}"))
        return {}
    name = str(spec["type"])
    if name not in tables:
        errors.append((join(path, "type"), f'unknown {kind} "{name}"{suggest(name, list(tables))}; '
                       f"there are {', '.join(tables)}"))
        return {}
    return {"type": name, **read_mapping(spec, tables[name], path, errors, ("type",))}


def lengths(v: Any, path: str, errors: list[tuple[str, str]]) -> Any:
    """Numbers with units of length anywhere inside lists."""
    if isinstance(v, list | tuple):
        return [lengths(x, path, errors) for x in v]
    if isinstance(v, str) and v != "start":
        try:
            return Param("length", 0.0, float, unit=_L).coerce(v, path)
        except ConfigError as e:
            errors.extend(e.errors)
    return v


def sides_of(spec: Any, path: str, errors: list[tuple[str, str]]) -> list[dr.Side]:
    s = typed(spec, OUTLINES, "outline", path, errors)
    n = len(errors)
    if not s or any(p.startswith(path) for p, _ in errors):
        return []
    try:
        if s["type"] == "path":
            moves = []
            for k, m in enumerate(s["moves"]):
                if not isinstance(m, Mapping):
                    errors.append((f"{path}.moves.{k}", "expected {to: [x, y], …}"))
                    continue
                plain = ("name", "clockwise", "angle", "leave", "arrive")
                moves.append({key: v if key in plain else lengths(v, f"{path}.moves.{k}.{key}", errors)
                              for key, v in m.items()})
            return dr.path(s["start"], *moves) if len(errors) == n else []
        if s["type"] == "circle":
            return dr.circle(s["centre"], s["radius"], s["name"])
        if s["type"] == "ellipse":
            a, b = s["semi_axes"]
            return dr.ellipse(s["centre"], a, b, s["angle"], s["name"])
        if s["type"] == "spline":
            return dr.spline(s["points"], s["name"], closed=True)
        if s["type"] == "slot":
            return dr.slot(s["a"], s["b"], s["radius"], s["name"])
        if s["type"] == "rectangle":
            (x0, y0), (x1, y1) = s["lo"], s["hi"]
            s["points"] = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
            s["names"] = s["names"] or ["bottom", "right", "top", "left"]
        r = s["radii"]
        r = r[0] if isinstance(r, list) and len(r) == 1 else r
        return dr.polygon(s["points"], s["names"], r, s["corners"])
    except (dr.DrawingError, ValueError, TypeError) as e:
        errors.append((path, str(e)))
        return []


def read_outline(s: Mapping[str, Any], path: str, errors: list[tuple[str, str]]) -> dr.Outline | None:
    """The drawing of a mapping that was read with :data:`SIDES`; None if something is wrong with it."""
    before = len(errors)
    sides = sides_of(s["outline"], join(path, "outline"), errors)
    if not sides:
        return None
    try:
        o = dr.Outline(sides, s["region"])
        for i, v in enumerate(s["holes"]):
            loop = sides_of(v, f"{path}.holes.{i}", errors)
            if loop:
                o.hole(loop)
        for i, v in enumerate(s["inside"]):
            region = v.get("region") if isinstance(v, Mapping) else None
            if not region:
                errors.append((f"{path}.inside.{i}.region", "is missing: the name of the region inside"))
                continue
            loop = sides_of({k: x for k, x in v.items() if k != "region"}, f"{path}.inside.{i}", errors)
            if loop:
                o.inside(loop, str(region))
        for name, at in (s["marks"] or {}).items():
            o.point(lengths(at, f"{path}.marks.{name}", errors), str(name))
        o.check()
    except dr.DrawingError as e:
        errors.append((join(path, "outline"), str(e)))
    return o if len(errors) == before else None


# ---------------------------------------------------------------------------------------------- drawings inside shapes
def _plain(v: Any, path: str, errors: list[tuple[str, str]]) -> Any:
    """The same data with numbers instead of lengths with units."""
    if isinstance(v, Mapping):
        return {str(k): _plain(x, join(path, str(k)), errors) for k, x in v.items()}
    if isinstance(v, list | tuple):
        return [_plain(x, path, errors) for x in v]
    return lengths(v, path, errors) if isinstance(v, str) and is_quantity(v) else v


def loop(value: Any, path: str) -> dict[str, Any]:
    """A closed outline as plain data, checked: the type of a component's parameter (:class:`Param`)."""
    errors: list[tuple[str, str]] = []
    out: dict[str, Any] = _plain(value, path, errors)
    sides_of(out, path, errors)
    if errors:
        raise ConfigError(errors)
    return out


def loops(value: Any, path: str) -> list[dict[str, Any]]:
    """A list of closed outlines."""
    return [loop(v, f"{path}.{i}") for i, v in enumerate(value if isinstance(value, list | tuple) else [value])]


def drawn(outline: Mapping[str, Any], holes: Any = None) -> dr.Outline:
    """The drawing of an outline and holes that :func:`loop` and :func:`loops` have checked."""
    errors: list[tuple[str, str]] = []
    o = read_outline({**{k: p.default for k, p in SIDES.items() if not p.required}, "outline": outline,
                      "holes": holes or []}, "", errors)
    if o is None:
        raise ValueError("; ".join(f"{p.lstrip('.')}: {m}" for p, m in errors))
    return o
