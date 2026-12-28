"""Drawings in configuration files: outlines of plane parts with holes, regions inside and named points.

Used by analyses (:mod:`toporlogy.configuration.analysis`) and by studies on a mesh
(:mod:`toporlogy.configuration.mesh_build`). An outline is ``polygon``, ``rectangle``, ``circle``, ``ellipse``,
``slot``, ``spline`` (closed) or ``path`` with straight, round, elliptic and smooth pieces
(:mod:`toporlogy.core.drawing`)::

    outline: {type: polygon, points: [[0, 0], [100, 0], [100, 25], [30, 25], [30, 110], [0, 110]],
              names: [bottom, tip, upper, inner, top, wall], radii: [0, 4, 4, 8, 4, 0]}
    holes: [{type: circle, centre: [15, 95], radius: 5, name: hole}]
    inside: [{region: ring, type: circle, centre: [15, 95], radius: 9}]
    lines: {slit: [[60, 0], [60, 8]]}                  # the cells follow it; it is no boundary by itself
    marks: {load: [100, 12.5]}

The sides of a rectangle are called ``bottom, right, top, left`` unless it has ``names``. Those of a rectangular hole
are ``hole1.bottom`` and so on, those of a rectangle inside have the name of its region before them, ``ring.left``: a
support ``where: left`` holds the side of the part and not those of a hole as well.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from toporlogy.configuration.registry import REQUIRED, ConfigError, Param, join, respell, suggest
from toporlogy.configuration.units import is_quantity
from toporlogy.configuration.values import Kind, Name, Number, Numbers, Rows, Table, Words
from toporlogy.core import drawing as dr

__all__ = ["LINES", "OUTLINES", "SIDES", "drawn", "lengths", "line_of", "loop", "loops", "param", "param_table",
           "read_mapping", "read_outline", "sides_of", "typed"]

_L = "length"


def param(name: str, default: Any = ..., kind: Any = None, unit: str = "") -> Param:
    return Param(name, REQUIRED if default is ... else default, kind.of(unit) if unit and isinstance(kind, Kind) else
                 kind, nullable=default is None, unit=unit)


def param_table(*params: Param) -> dict[str, Param]:
    return {p.name: p for p in params}


POSITIVE, POINT, POINTS = Number(above=0.0), Numbers(2), Rows(Numbers(2), 3)


def _radii(value: Any, path: str) -> list[float]:
    """One radius for all corners or one for each."""
    return Numbers(None, Number(least=0.0, unit=_L))(value, path)


_NAMES = param("names", None, Words(empty=True))
_ROUND = (param("radii", 0.0, _radii, _L), param("corners", None, Words(empty=True)))
OUTLINES: dict[str, dict[str, Param]] = {
    "polygon": param_table(param("points", ..., POINTS, _L), _NAMES, *_ROUND),
    "rectangle": param_table(param("lo", ..., POINT, _L), param("hi", ..., POINT, _L), _NAMES, *_ROUND),
    "circle": param_table(param("centre", ..., POINT, _L), param("radius", ..., POSITIVE, _L), param("name", "", str)),
    "ellipse": param_table(param("centre", ..., POINT, _L), param("semi_axes", ..., Numbers(2, POSITIVE), _L),
                           param("angle", 0.0, Number()), param("name", "", str)),
    "spline": param_table(param("points", ..., POINTS, _L), param("name", "", str)),
    "slot": param_table(param("a", ..., POINT, _L), param("b", ..., POINT, _L), param("radius", ..., POSITIVE, _L),
                        param("name", "", str)),
    "path": param_table(param("start", ..., POINT, _L), param("moves", ..., list)),
}
LINES = {"polyline": param_table(param("points", ..., Rows(Numbers(2), 2), _L), _NAMES, *_ROUND)}
"""The middle of a wall (:func:`line_of`), besides the types of ``OUTLINES``."""
_MOVE = param_table(
    param("to"), param("name", "", str), param("centre", None, POINT, _L), param("clockwise", None, bool),
    param("through", None, POINT, _L), param("radius", None, Number(), _L),
    param("axes", None, Numbers(2, POSITIVE), _L), param("angle", None, Number()),
    param("spline", None, Rows(Numbers(2)), _L),
    param("leave", None, Numbers(2, some=True)), param("arrive", None, Numbers(2, some=True)))
SIDES = param_table(param("outline"), param("holes", [], list), param("inside", [], list),
                    param("marks", None, Table(POINT, "point"), _L), param("lines", None, Table(None, "line")),
                    param("region", "part", Name()))
"""Keys of a drawing."""


def read_mapping(spec: Any, table: Mapping[str, Param], path: str, errors: list[tuple[str, str]],
                 skip: tuple[str, ...] = ()) -> dict[str, Any]:
    """The mapping ``spec`` with defaults, checked against ``table``."""
    if not isinstance(spec, Mapping):
        errors.append((path, f"expected a mapping with {', '.join(table)}; got {spec!r}"))
        return {}
    spec = respell(spec, table)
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


def _move(m: Any, path: str, errors: list[tuple[str, str]]) -> dict[str, Any]:
    """One move of a path with numbers instead of values with units; keys that are not given stay away."""
    got = read_mapping(m, _MOVE, path, errors)
    if got and got.get("to") != "start":
        try:
            got["to"] = Numbers(2).of(_L)(got.get("to"), join(path, "to"))
        except ConfigError as e:
            errors.extend(e.errors)
    return {k: v for k, v in got.items() if v is not None and (k != "name" or v)}


def line_of(spec: Any, path: str, errors: list[tuple[str, str]]) -> list[dr.Side]:
    """The middle line of a wall: a list of points, a ``polyline``, a ``path`` that may end anywhere, or an outline."""
    return sides_of({"type": "polyline", "points": spec} if isinstance(spec, list | tuple) else spec, path, errors,
                    closed=False)


def sides_of(spec: Any, path: str, errors: list[tuple[str, str]], of: str = "", closed: bool = True) -> list[dr.Side]:
    """The closed line of an outline; ``of`` comes before the names of a rectangle that brings none. Not ``closed``: see
    :func:`line_of`."""
    s = typed(spec, OUTLINES if closed else {**LINES, **OUTLINES}, "outline" if closed else "line", path, errors)
    n = len(errors)
    if not s or any(p.startswith(path) for p, _ in errors):
        return []
    try:
        if s["type"] == "path":
            moves = [_move(m, f"{path}.moves.{k}", errors) for k, m in enumerate(s["moves"])]
            if len(moves) < (2 if closed else 1) and len(errors) == n:
                errors.append((join(path, "moves"), "at least two moves enclose an area" if closed else
                               "are missing: a list with one move or more"))
            return dr.path(s["start"], *moves, closed=closed) if len(errors) == n else []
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
            s["names"] = s["names"] or [of + k for k in ("bottom", "right", "top", "left")]
        points = s["points"]
        if s["type"] == "polygon" and len(points) > 3 and points[0] == points[-1]:
            points = points[:-1]                                          # closed by hand, as drawing programs write it

        def each(v: Any) -> Any:
            return v[0] if isinstance(v, list) and len(v) == 1 else v
        if isinstance(s["radii"], list) and len(s["radii"]) not in (1, len(points)):
            errors.append((join(path, "radii"), f"one number, or one for each of the {len(points)} points (0: sharp), "
                                                f"got {len(s['radii'])}"))
            return []
        return dr.polygon(points, each(s["names"]), each(s["radii"]), each(s["corners"]), s["type"] != "polyline")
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
            loop = sides_of(v, f"{path}.holes.{i}", errors, f"hole{i + 1}.")
            if loop:
                o.hole(loop)
        for i, v in enumerate(s["inside"]):
            region = v.get("region") if isinstance(v, Mapping) else None
            if not region:
                errors.append((f"{path}.inside.{i}.region", "is missing: the name of the region inside"))
                continue
            loop = sides_of({k: x for k, x in v.items() if k != "region"}, f"{path}.inside.{i}", errors, f"{region}.")
            if loop:
                o.inside(loop, str(region))
        for name, v in (s.get("lines") or {}).items():
            sides = line_of(v, f"{path}.lines.{name}", errors)
            if sides:
                o.line(sides, str(name))
        for name, at in (s["marks"] or {}).items():
            o.point(at, name)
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
