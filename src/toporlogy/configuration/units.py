"""Unit-checked values in a config: ``units: {length: mm, force: N}`` and values such as ``"210 GPa"`` or ``"-1 kN"``.

Without a top-level ``units`` section nothing changes: every value is a plain number in one consistent set of units
chosen by the user (the library never assumes SI). With it, a parameter whose unit kind is declared (``Param.unit``:
``length``, ``force``, ``force/length^2``, ``mass/length^3``, ``length/time^2``, ``Hz``, …) may be given as text
with a unit; the value is converted by dimensional analysis into the declared system, whose time unit is the second
and whose mass unit follows from force · s² / length (mm, N → tonne). A value whose dimension differs from the
parameter's (a mass for a force, a force for a modulus) is refused with both dimensions named.

A value may also name a property of an engineering material (:mod:`toporlogy.core.material_data`):
``"@al_6061_t6.Fty"``, at a temperature ``"@al_6061_t6.k(250 K)"``, with a factor ``"@al_6061_t6.Fty / 1.4"``. It is
converted like any other value with a unit; a dimensionless property (a Poisson ratio) needs no ``units`` section.

Temperatures: ``K`` is a temperature and a temperature difference; ``degC`` is an absolute temperature only and
``delta_degC`` a difference only (an absolute temperature cannot be used as a difference: 20 °C is not 20 K of
difference). Pre-registered checks: ``docs/olcumler/birimler_onkayit.md`` (U1-U8).
"""
from __future__ import annotations

import contextvars
import math
import re
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Any

__all__ = ["UnitSystem", "UnitError", "is_quantity", "parse_quantity", "kind_dimension", "dimension_name", "convert",
           "active", "use", "SCHEMA_VERSIONS", "check_schema_version", "is_material_value", "material_value"]

SCHEMA_VERSIONS = ("1",)
Dim = tuple[float, float, float, float]               # powers of length, mass, time, temperature

_L, _M, _T, _K = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
_FORCE: Dim = (1, 1, -2, 0)
_PRESSURE: Dim = (-1, 1, -2, 0)
_ENERGY: Dim = (2, 1, -2, 0)
_POWER: Dim = (2, 1, -3, 0)
# name -> (SI factor, dimension)
_UNITS: dict[str, tuple[float, Dim]] = {
    "m": (1.0, _L), "mm": (1e-3, _L), "cm": (1e-2, _L), "um": (1e-6, _L), "km": (1e3, _L), "in": (0.0254, _L),
    "ft": (0.3048, _L),
    "kg": (1.0, _M), "g": (1e-3, _M), "t": (1e3, _M), "lb": (0.45359237, _M),
    "s": (1.0, _T), "ms": (1e-3, _T), "us": (1e-6, _T), "min": (60.0, _T), "h": (3600.0, _T),
    "N": (1.0, _FORCE), "mN": (1e-3, _FORCE), "kN": (1e3, _FORCE), "MN": (1e6, _FORCE),
    "lbf": (4.4482216152605, _FORCE),
    "Pa": (1.0, _PRESSURE), "kPa": (1e3, _PRESSURE), "MPa": (1e6, _PRESSURE), "GPa": (1e9, _PRESSURE),
    "bar": (1e5, _PRESSURE), "psi": (6894.757293168361, _PRESSURE),
    "J": (1.0, _ENERGY), "mJ": (1e-3, _ENERGY), "kJ": (1e3, _ENERGY), "MJ": (1e6, _ENERGY),
    "W": (1.0, _POWER), "mW": (1e-3, _POWER), "kW": (1e3, _POWER), "MW": (1e6, _POWER),
    "Hz": (1.0, (0, 0, -1, 0)), "kHz": (1e3, (0, 0, -1, 0)),
    "K": (1.0, _K), "delta_degC": (1.0, _K),
}
_ABSOLUTE_ONLY = {"degC": 273.15}                     # offset to kelvin
_DIFFERENCE_ONLY = {"delta_degC"}
_KINDS: dict[str, Dim] = {"length": _L, "mass": _M, "time": _T, "force": _FORCE, "temperature": _K, "power": _POWER,
                          "energy": _ENERGY, "temperature difference": _K}
_NAMES: dict[Dim, str] = {(0, 0, 0, 0): "dimensionless", _L: "length", _M: "mass", _T: "time", _K: "temperature",
                          _FORCE: "force", _PRESSURE: "pressure (force/length^2)", (-3, 1, 0, 0): "mass/length^3",
                          (0, 1, -2, 0): "force/length", (-0.5, 1, -2, 0): "force/length^1.5",
                          (2, 1, -2, 0): "force*length (energy)", _POWER: "power",
                          (-1, 1, -3, 0): "power/length^3", (0, 1, -3, 0): "power/length^2",
                          (1, 1, -3, -1): "thermal conductivity (power/length/temperature)",
                          (0, 1, -3, -1): "film coefficient (power/length^2/temperature)",
                          (-1, 1, -2, -1): "volumetric heat capacity (energy/length^3/temperature)",
                          (0, 0, 0, -1): "1/temperature", (2, 0, -2, -1): "specific heat (energy/mass/temperature)",
                          (-2, 1, -2, 0): "force/length^3", (1, 0, -2, 0): "length/time^2",
                          (0, 0, -1, 0): "frequency (1/time)"}
_NUMBER = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*?)\s*$")
_FLOAT = r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?"
_MATERIAL = re.compile(rf"^\s*@\s*([\w-]+)\s*\.\s*(\w+)\s*(?:\(\s*([^()]*?)\s*\))?\s*(?:([*/])\s*({_FLOAT}))?\s*$")


class UnitError(ValueError):
    """A value or unit that cannot be read or does not fit its parameter."""


def _add(a: Dim, b: Dim, k: float = 1) -> Dim:
    return (a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2], a[3] + k * b[3])


def _expression(text: str, table: Mapping[str, tuple[float, Dim]]) -> tuple[float, Dim]:
    """Factor and dimension of a product / quotient of names with integer or half powers ("kg/m^3", "N*m", "N/mm^2",
    "MPa*m^0.5"); one level of parentheses in a denominator is read as a product ("W/(m*K)", "W/(m K)")."""
    text = re.sub(r"/\s*\(([^()/]*)\)", lambda m: "/" + "/".join(re.split(r"[*\s]+", m.group(1).strip())), text)
    factor, sign = 1.0, 1
    dim: Dim = (0, 0, 0, 0)
    for tok in re.split(r"(\*|/)", text.replace(" ", "")):
        if tok in ("*", "/"):
            sign = 1 if tok == "*" else -1
            continue
        if tok == "1":                                                       # "1/K"
            continue
        m = re.fullmatch(r"([A-Za-z_]+)(?:\^([+-]?\d+(?:\.5)?))?", tok)
        if not m or m.group(1) not in table:
            raise UnitError(f'unknown unit "{tok}" in "{text}" (known: {", ".join(sorted(table))})')
        f, d = table[m.group(1)]
        p = sign * (float if "." in (m.group(2) or "") else int)(m.group(2) or 1)
        factor *= f ** p
        dim = _add(dim, d, p)
        sign = 1
    return factor, dim


def dimension_name(d: Dim) -> str:
    if d in _NAMES:
        return _NAMES[d]
    return " ".join(f"{s}^{p}" for s, p in zip(("L", "M", "T", "Theta"), d, strict=True) if p) or "dimensionless"


def kind_dimension(kind: str) -> Dim | None:
    """Dimension of a declared unit kind (``Param.unit``), None for a kind without a physical unit ("elements",
    "eigenvalue", "selector", …). A parenthesis ("force (total)") is a comment."""
    k = re.sub(r"\(.*?\)", "", kind).strip()
    if not k:
        return None
    if k in _KINDS:
        return _KINDS[k]
    try:
        return _expression(k, {**{n: (1.0, d) for n, d in _KINDS.items() if " " not in n}, **_UNITS})[1]
    except UnitError:
        return None


def is_quantity(text: str) -> bool:
    """True for text of the form "<number> <unit>" ("-1 kN"); keywords such as "max" and plain numbers are not
    quantities (PyYAML reads ``1e-6`` as text)."""
    try:
        float(text)
    except ValueError:
        return _NUMBER.match(text) is not None
    return False


def parse_quantity(text: str) -> tuple[float, Dim, str]:
    """(value in SI, dimension, unit text) of "<number> <unit>"; degC is converted to kelvin."""
    m = _NUMBER.match(text)
    if not m:
        raise UnitError(f'expected "<number> <unit>", got "{text}"')
    value, unit = float(m.group(1)), m.group(2)
    if unit in _ABSOLUTE_ONLY:
        return value + _ABSOLUTE_ONLY[unit], _K, unit
    f, d = _expression(unit, _UNITS)
    return value * f, d, unit


@dataclass(frozen=True)
class UnitSystem:
    """The user's consistent units (SI factors). Time is the second; mass = force · s² / length."""

    length: float = 1.0
    force: float = 1.0
    temperature_offset: float = 0.0          # absolute user temperature = kelvin − offset (degC: 273.15)
    names: tuple[str, str, str] = ("m", "N", "K")

    @property
    def mass(self) -> float:
        return self.force / self.length

    @classmethod
    def from_config(cls, spec: Any) -> UnitSystem:
        if not isinstance(spec, Mapping):
            raise UnitError("units: expected a mapping {length: <unit>, force: <unit>, mass: <unit>, temperature: "
                            "K | degC}")
        unknown = set(spec) - {"length", "force", "mass", "temperature"}
        if unknown:
            raise UnitError(f"units: unknown keys {sorted(unknown)} (length, force, mass, temperature)")
        names = {k: str(spec.get(k, d)) for k, d in (("length", "m"), ("force", "N"), ("temperature", "K"))}
        fl, dl = _expression(names["length"], _UNITS)
        ff, df = _expression(names["force"], _UNITS)
        if dl != _L:
            raise UnitError(f'units.length: "{names["length"]}" is a {dimension_name(dl)}, not a length')
        if df != _FORCE:
            raise UnitError(f'units.force: "{names["force"]}" is a {dimension_name(df)}, not a force')
        if names["temperature"] not in ("K", "degC"):
            raise UnitError(f'units.temperature: K or degC, got "{names["temperature"]}"')
        out = cls(fl, ff, _ABSOLUTE_ONLY.get(names["temperature"], 0.0),
                  (names["length"], names["force"], names["temperature"]))
        if "mass" in spec:
            fm, dm = _expression(str(spec["mass"]), _UNITS)
            if dm != _M:
                raise UnitError(f'units.mass: "{spec["mass"]}" is a {dimension_name(dm)}, not a mass')
            if not math.isclose(fm, out.mass, rel_tol=1e-12):
                raise UnitError(f'units are inconsistent: with length {names["length"]} and force {names["force"]} '
                                f"(time in s) the mass unit is {out.mass:g} kg, not {spec['mass']} ({fm:g} kg)")
        return out

    def unit_of(self, kind: str) -> str:
        """The unit of a quantity of ``kind`` in this system, as text: ``N*mm`` for an energy, ``1/s`` for a frequency;
        ``""`` for a ratio and for a kind without a unit."""
        dim = kind_dimension(kind)
        if dim is None or dim == (0, 0, 0, 0):
            return ""
        L, F, K = self.names
        if dim == _M:
            si = {round(f, 12): n for n, (f, d) in _UNITS.items() if d == _M}
            return si.get(round(self.mass, 12), f"{F}*s^2/{L}")
        m = dim[1]                                                                   # mass = force * time^2 / length
        powers = [(F, m), (L, dim[0] - m), ("s", dim[2] + 2 * m), ("K", dim[3])]

        def words(sign: int) -> list[str]:
            return [n if p * sign == 1 else f"{n}^{p * sign:g}" for n, p in powers if p * sign > 0]
        over, under = "*".join(words(1)) or "1", words(-1)
        return over + ("/" + (under[0] if len(under) == 1 else "(" + "*".join(under) + ")") if under else "")

    def from_si(self, value: float, dim: Dim) -> float:
        return value / (self.length ** dim[0] * self.mass ** dim[1])


def is_material_value(text: str) -> bool:
    """True for a value taken from the engineering materials ("@al_6061_t6.Fty / 1.4")."""
    return text.lstrip().startswith("@")


def material_value(text: str, kind: str = "", system: UnitSystem | None = None) -> float:
    """``"@<material>.<property>[(<temperature>)] [*|/ <factor>]"`` as a number of ``system`` for a parameter of unit
    ``kind`` (:data:`~toporlogy.core.material_data.ENGINEERING_MATERIALS`)."""
    from toporlogy.core.material_data import PROPERTY_UNITS, engineering_material
    m = _MATERIAL.match(text)
    if not m:
        raise UnitError(f'"{text}": expected "@<material>.<property>", optionally "(<temperature>)" and "* <factor>" '
                        'or "/ <factor>", e.g. "@al_6061_t6.k(250 K)"')
    T = None
    if m.group(3) is not None:
        t, dim, unit = parse_quantity(m.group(3)) if is_quantity(m.group(3)) else (0.0, None, "")
        if dim != _K or unit in _DIFFERENCE_ONLY:
            raise UnitError(f'"{text}": the temperature needs a unit, e.g. (250 K) or (20 degC)')
        T = t
    try:
        value = engineering_material(m.group(1)).at(m.group(2), T)
    except (KeyError, ValueError) as e:
        raise UnitError(f'"{text}": {e.args[0]}') from None
    if m.group(4):
        f = float(m.group(5))
        if f == 0:
            raise UnitError(f'"{text}": the factor must not be 0')
        value = value * f if m.group(4) == "*" else value / f
    unit = PROPERTY_UNITS[m.group(2)]
    got: Dim = (0, 0, 0, 0) if unit == "1" else _expression(unit, _UNITS)[1]
    want = kind_dimension(kind)
    if want is None or want == (0, 0, 0, 0):
        if got == (0, 0, 0, 0):
            return value
        raise UnitError(f'"{text}" is a {dimension_name(got)}; this parameter has no physical unit')
    if got != want:
        raise UnitError(f'"{text}" is a {dimension_name(got)}; this parameter is a {dimension_name(want)}')
    if system is None:
        raise UnitError(f'"{text}" has a unit ({unit}): it needs the top-level units: section')
    return system.from_si(value, want)


def convert(text: str, kind: str, system: UnitSystem) -> float:
    """``text`` ("210 GPa", "@al_6061_t6.E") as a number of ``system`` for a parameter of unit ``kind``."""
    if is_material_value(text):
        return material_value(text, kind, system)
    want = kind_dimension(kind)
    if want is None:
        raise UnitError(f'"{text}": this parameter has no physical unit ({kind or "none"}); give a plain number')
    m = _NUMBER.match(text)
    unit = m.group(2) if m else ""
    value, got, _ = parse_quantity(text)
    if got != want:
        name = dimension_name(want)
        raise UnitError(f'"{text}" is a {dimension_name(got)}; this parameter is a {name}'
                        + ("" if kind in name else f" ({kind})"))
    if want == _K:
        diff = "difference" in kind
        if diff and unit in _ABSOLUTE_ONLY:
            raise UnitError(f'"{text}" is an absolute temperature; this parameter is a temperature difference '
                            f"(use K or delta_degC)")
        if not diff and unit in _DIFFERENCE_ONLY:
            raise UnitError(f'"{text}" is a temperature difference; this parameter is an absolute temperature')
        return value if diff else value - system.temperature_offset
    return system.from_si(value, want)


_ACTIVE: contextvars.ContextVar[UnitSystem | None] = contextvars.ContextVar("toporlogy_units", default=None)


def active() -> UnitSystem | None:
    """The unit system of the config being resolved (None: plain numbers only)."""
    return _ACTIVE.get()


@contextmanager
def use(system: UnitSystem | None) -> Iterator[None]:
    token = _ACTIVE.set(system)
    try:
        yield
    finally:
        _ACTIVE.reset(token)


def check_schema_version(v: Any) -> str:
    """The schema version of a config ("1" when absent); refuses one this library does not read."""
    s = "1" if v is None else str(v).strip()
    if s.endswith(".0"):
        s = s[:-2]
    if s not in SCHEMA_VERSIONS:
        raise UnitError(f'schema_version "{v}" is not supported (supported: {", ".join(SCHEMA_VERSIONS)})')
    return s
