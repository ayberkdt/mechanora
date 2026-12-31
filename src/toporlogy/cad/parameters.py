"""Dimensions of a CAD design as numbers with a name, a unit and bounds, whatever draws the part.

    design = FreeCadDesign("bracket.FCStd", {"width": "Sizes.width"})          # toporlogy.cad.freecad
    design = TemplateDesign(draw, [CadParameter("width", 60.0, "mm", 40.0, 90.0)])
    shape = design.make({"width": 72.0})                                        # Made: a part, or why there is none

A design is **asked for shapes** and never changed in place. A set of values that gives no sound shape is an ordinary
answer (:attr:`Made.why`) and not an exception, because an optimizer meets it. :class:`DesignHistory` keeps every
question with its answer, so that a study can be told again and the last sound design is known."""
from __future__ import annotations

import json
import math
import time
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

import numpy as np

from toporlogy.cad.assembly import CadAssembly, CadNode
from toporlogy.cad.findings import CadFinding, examine, sound
from toporlogy.cad.model import CadPart
from toporlogy.core.digest import digest

__all__ = ["CadDesign", "CadParameter", "DesignHistory", "Made", "TemplateDesign", "judged"]

UNITS = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "um": 1e-3, "inch": 25.4, "deg": 1.0, "rad": 180.0 / math.pi, "": 1.0}
_NATIVE = {"deg": "deg", "rad": "deg", "": ""}                                                           # else "mm"


@dataclass(frozen=True)
class CadParameter:
    """``value`` in ``unit`` ("mm", "cm", "m", "um", "inch", "deg", "rad" or "" for a plain number); ``lower`` and
    ``upper`` in the same unit; ``target``: where the drawing program keeps it; ``driven_by``: the expression that it
    follows, in which case it cannot be set; ``whole``: only whole numbers (a number of ribs)."""

    name: str
    value: float
    unit: str = "mm"
    lower: float = -math.inf
    upper: float = math.inf
    target: str = ""
    driven_by: str | None = None
    whole: bool = False
    note: str = ""

    def __post_init__(self) -> None:
        if self.unit not in UNITS:
            raise ValueError(f"{self.name}: unit {self.unit!r}, known are {', '.join(repr(u) for u in UNITS)}")
        if not (math.isfinite(self.value) and self.lower <= self.upper):
            raise ValueError(f"{self.name}: value {self.value!r}, bounds {self.lower!r} to {self.upper!r}")

    @property
    def native(self) -> tuple[float, str]:
        """Value in millimetres or degrees, and which of the two."""
        return self.value * UNITS[self.unit], _NATIVE.get(self.unit, "mm")

    def at(self, value: float) -> CadParameter:
        """The parameter with another value; :class:`ValueError` outside the bounds, for a driven one, or for a broken
        number of ribs."""
        if self.driven_by is not None:
            raise ValueError(f"{self.name} follows {self.driven_by!r} and cannot be set")
        if not math.isfinite(value) or not self.lower <= value <= self.upper:
            raise ValueError(f"{self.name} = {value!r} {self.unit} is outside {self.lower:g} to {self.upper:g}")
        if self.whole and abs(value - round(value)) > 1e-9:
            raise ValueError(f"{self.name} = {value!r} must be a whole number")
        return replace(self, value=float(value))


@dataclass(frozen=True, eq=False)
class Made:
    """What a design gave for some values: ``shape`` or the reasons in ``why``. ``findings``: what
    :func:`~toporlogy.cad.findings.examine` found on the parts; ``digest``: of the values and of the design."""

    values: dict[str, float]
    shape: CadAssembly | None
    why: tuple[str, ...]
    seconds: float
    digest: str
    findings: tuple[CadFinding, ...] = ()
    driven: dict[str, float] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return self.shape is not None and not self.why

    def part(self) -> CadPart:
        """The only part; the reasons as an exception when there is none."""
        if self.shape is None:
            raise ValueError("no shape: " + "; ".join(self.why))
        return self.shape.one()


@runtime_checkable
class CadDesign(Protocol):
    """Something with parameters that can be asked for shapes."""

    @property
    def parameters(self) -> tuple[CadParameter, ...]: ...

    @property
    def digest(self) -> str: ...

    def make(self, values: Mapping[str, float] | None = None) -> Made: ...


def complete(parameters: Sequence[CadParameter], values: Mapping[str, float] | None) -> dict[str, float]:
    """The free parameters with the asked values and their own ones for the rest."""
    known = {p.name: p for p in parameters}
    strange = set(values or {}) - set(known)
    if strange:
        raise KeyError(f"no such parameters: {', '.join(sorted(strange))}; there are {', '.join(known)}")
    return {p.name: known[p.name].at(float((values or {}).get(p.name, p.value))).value
            for p in parameters if p.driven_by is None}


def judged(shape: CadAssembly, pieces: int | None = 1) -> tuple[tuple[str, ...], tuple[CadFinding, ...]]:
    """Why a shape cannot be used: a part without a solid, an error found on it, more pieces than there may be."""
    why, found = [], []
    for k, p in shape.parts.items():
        if not p.solids or not p.volume > 0.0:
            why.append(f"{k} has no volume")
            continue
        f = examine(p, deep=len(p.faces) <= 40)
        found += list(f)
        if not sound(f):
            why += [f"{k}: {x.text}" for x in f if x.level == "error"][:3]
        if pieces is not None and len(p.solids) > pieces:
            why.append(f"{k} fell into {len(p.solids)} pieces")
    return tuple(why), tuple(found)


class TemplateDesign:
    """A part that a Python function draws with the kernel: ``draw(**values)`` gets every parameter by name in
    millimetres or degrees and returns a :class:`~toporlogy.cad.model.CadPart`. ``driven``: functions of the free ones,
    worked out first, for parameters that others depend on. ``pieces``: solids that the part may have (``None``: any
    number)."""

    def __init__(self, draw: Callable[..., CadPart], parameters: Sequence[CadParameter],
                 driven: Mapping[str, Callable[[dict[str, float]], float]] | None = None, name: str = "",
                 pieces: int | None = 1) -> None:
        self.draw, self.driven, self.pieces = draw, dict(driven or {}), pieces
        self.name = name or getattr(draw, "__name__", "design")
        self._own = tuple(parameters)
        names = [p.name for p in parameters]
        if len(set(names)) != len(names) or set(names) & set(self.driven):
            raise ValueError("a parameter is there twice")

    @property
    def parameters(self) -> tuple[CadParameter, ...]:
        return self._own

    @property
    def digest(self) -> str:
        code = getattr(self.draw, "__code__", None)
        drawn = (code.co_code, str(code.co_consts), code.co_names) if code is not None else ()
        return digest(self.name, drawn, [(p.name, p.unit, p.lower, p.upper) for p in self._own], sorted(self.driven))

    def beyond_bounds(self, values: Mapping[str, float]) -> Made:
        """The part for values that a tolerance has moved past the bounds of the design."""
        wide = tuple(replace(p, lower=-math.inf, upper=math.inf) if p.driven_by is None else p for p in self._own)
        return TemplateDesign(self.draw, wide, self.driven, self.name, self.pieces).make(values)

    def make(self, values: Mapping[str, float] | None = None) -> Made:
        own, t = complete(self._own, values), time.perf_counter()
        native = {p.name: p.at(own[p.name]).native[0] for p in self._own}
        driven = {k: float(f(native)) for k, f in self.driven.items()}
        key = digest(self.digest, sorted(own.items()))
        try:
            part = self.draw(**native, **driven)
        except Exception as e:                       # noqa: BLE001 - a shape that cannot be drawn is an answer
            return Made(own, None, (f"{type(e).__name__}: {e}",), time.perf_counter() - t, key, driven=driven)
        shape = part if isinstance(part, CadAssembly) else \
            CadAssembly({part.name: part}, CadNode(part.name, part=part.name))
        why, found = judged(shape, self.pieces)
        return Made(own, None if why else shape, why, time.perf_counter() - t, key, found, driven)


@dataclass
class DesignHistory:
    """Every set of values with what came of it, in order. ``results``: numbers that a study found for it (mass,
    stress); ``path``: a file that is written after every entry, one JSON object in a line."""

    design: str
    rows: list[dict[str, Any]] = field(default_factory=list)
    path: Path | None = None

    def add(self, made: Made, **results: Any) -> dict[str, Any]:
        volume = None if made.shape is None else float(made.shape.mass().mass)
        plain = {k: float(v) if isinstance(v, (float, int, np.floating)) else v for k, v in results.items()}
        row = {"number": len(self.rows), "values": made.values, "driven": made.driven, "ok": made.ok,
               "why": list(made.why), "digest": made.digest, "volume": volume, "seconds": made.seconds,
               "shape": None if made.shape is None else [p.fingerprint for p in made.shape.parts.values()],
               "results": plain}
        self.rows.append(row)
        if self.path is not None:
            with open(self.path, "a", encoding="utf-8") as fh:
                fh.write(json.dumps({"design": self.design, **row}) + "\n")
        return row

    @property
    def last_sound(self) -> dict[str, Any] | None:
        return next((r for r in reversed(self.rows) if r["ok"]), None)

    @classmethod
    def load(cls, path: str | Path) -> DesignHistory:
        rows = [json.loads(s) for s in Path(path).read_text(encoding="utf-8").splitlines() if s.strip()]
        names = {r.pop("design") for r in rows}
        if len(names) > 1:
            raise ValueError(f"{path}: histories of several designs: {', '.join(sorted(names))}")
        return cls(names.pop() if names else "", rows, Path(path))
