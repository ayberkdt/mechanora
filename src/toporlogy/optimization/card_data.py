"""What a material card of schema 2 says about its numbers (``docs/foundations/MATERIAL_CARDS.md``,
``docs/foundations/prereg/SB3_material_card_2.md``).

A number in a calculation can be a test result, a value from a publication, the outcome of a fit, an assumption, or
invented for a demonstration. It looks the same in each case, so a card has to say which it is:

============  ==========================================================  ===================================
class         meaning                                                     has to be given
============  ==========================================================  ===================================
measured      read from a test, directly or from a digitised figure       source, place in the source
literature    a parameter as published                                    source, place in the source
fitted        found from test data                                        calibration record
assumed       chosen                                                      reason, range to be examined
synthetic     invented for a demonstration or a test                      reason
============  ==========================================================  ===================================

The classes cannot be mixed: every number has exactly one, none is a default, and what belongs to one class is refused
in another (an assumption cannot name a source, a fit cannot do without its data). Test data used for a fit cannot be
used again for the comparison that is meant to check it.

:data:`RECORD_FIELDS` are the 22 fields of a card. A field without an entry reads ``NOT RECORDED``; it is never left out
of a report. :class:`CardProperty` is a property that may depend on temperature, strain rate and orientation; for fixed
rate and orientation :meth:`CardProperty.law` is a :class:`~toporlogy.core.properties.PropertyFunction` of temperature,
as the thermoelastic, creep and thermal models take it.
"""
from __future__ import annotations

import datetime
import math
import re
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, NoReturn

import numpy as np

from toporlogy.core.material_data import DataSource
from toporlogy.core.properties import Constant, PiecewiseLinear, PropertyFunction
from toporlogy.core.validity import ValidityWarning

__all__ = ["CARD_PROPERTIES", "DATA_CLASSES", "NOT_RECORDED", "PROPERTY_FACTORS", "RECORD_FIELDS", "CalibrationRecord",
           "CardProperty", "Comparison", "Correlation", "Datum", "card_date", "read_calibration", "read_comparisons",
           "read_correlation", "read_datum", "read_properties", "read_record", "read_sources"]

NOT_RECORDED = "NOT RECORDED"
#: class → (keys that are required, further keys that are allowed)
DATA_CLASSES: Mapping[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "measured": (("source", "where"), ("std", "samples", "note")),
    "literature": (("source", "where"), ("std", "samples", "note")),
    "fitted": (("calibration",), ("std", "note")),
    "assumed": (("reason", "range"), ()),
    "synthetic": (("reason",), ("std",))}
#: the 22 fields of a card; those with True are written in ``record``, the others follow from the rest of the card
RECORD_FIELDS: Mapping[str, tuple[str, bool]] = {
    "designation": ("material name (UNS, EN, trade name)", True), "grade": ("alloy, grade, batch", True),
    "heat_treatment": ("heat treatment or cure", True), "process": ("production method", True),
    "orientation": ("direction of the specimen (rolling, build, ply)", True),
    "temperature_range": ("temperatures of the tests or of the use", False),
    "strain_rate_range": ("strain rates of the tests or of the use", False), "specimen": ("specimen geometry", True),
    "loading": ("kind of loading", True), "test_method": ("test method and standard", True),
    "source": ("where the numbers come from", False), "location": ("table, figure or page", False),
    "link": ("DOI or lasting address", False), "licence": ("licence of the data", False),
    "uncertainty": ("kind and coverage of the uncertainty", True), "samples": ("number of specimens", True),
    "acquisition": ("raw file, printed table or digitised figure", True), "validity": ("range of validity", False),
    "extrapolation": ("what happens outside the range: forbid | warn", True),
    "correlation": ("correlation of the parameters", False), "calibration": ("state of the calibration", False),
    "validation": ("comparisons with tests that were not used for a fit", False)}
#: SI unit → units a property may be given in
PROPERTY_FACTORS: Mapping[str, Mapping[str, float]] = {
    "Pa": {"Pa": 1.0, "kPa": 1e3, "MPa": 1e6, "GPa": 1e9}, "1": {"1": 1.0, "%": 0.01},
    "1/s": {"1/s": 1.0, "1/min": 1.0 / 60.0, "1/h": 1.0 / 3600.0}, "s": {"s": 1.0, "min": 60.0, "h": 3600.0},
    "K": {"K": 1.0}, "1/K": {"1/K": 1.0}, "kg/m^3": {"kg/m^3": 1.0, "g/cm^3": 1e3}, "W/m/K": {"W/m/K": 1.0},
    "J/kg/K": {"J/kg/K": 1.0}, "J/mol": {"J/mol": 1.0, "kJ/mol": 1e3},
    "J/m^2": {"J/m^2": 1.0, "kJ/m^2": 1e3, "N/mm": 1e3}, "Pa*m^0.5": {"Pa*m^0.5": 1.0, "MPa*m^0.5": 1e6},
    "m": {"m": 1.0, "mm": 1e-3, "um": 1e-6}}


def _group(unit: str, *names: str) -> dict[str, str]:
    return dict.fromkeys(names, unit)


#: group → property → SI unit. Names with 1, 2, 3 belong to the axes of an orthotropic material (1 = fibre).
CARD_PROPERTIES: Mapping[str, Mapping[str, str]] = {
    "elastic": {**_group("Pa", "E", "G", "K", "E1", "E2", "E3", "G12", "G13", "G23"),
                **_group("1", "nu", "nu12", "nu13", "nu23")},
    "strength": {**_group("Pa", "yield_stress", "ultimate_stress", "Xt", "Xc", "Yt", "Yc", "S12", "S23"),
                 **_group("1", "elongation")},
    "plastic": {**_group("Pa", "hardening_modulus", "saturation_stress"), **_group("1", "saturation_rate",
                                                                                  "hardening_exponent")},
    "rate": {**_group("1", "rate_sensitivity"), **_group("1/s", "reference_rate")},
    "thermal": {"k": "W/m/K", "cp": "J/kg/K", "rho": "kg/m^3", "emissivity": "1", "T_melt": "K",
                **_group("1/K", "alpha", "alpha1", "alpha2", "alpha3")},
    "damage": _group("1", "damage_onset_strain", "failure_strain"),
    "fracture": {**_group("Pa*m^0.5", "K_Ic", "K_IIc"), **_group("J/m^2", "G_Ic", "G_IIc", "G_fibre_tension",
                                                                "G_fibre_compression"), "BK_exponent": "1"},
    "fatigue": {**_group("Pa", "fatigue_strength_coefficient", "endurance_limit"),
                **_group("1", "fatigue_strength_exponent", "fatigue_ductility_coefficient",
                         "fatigue_ductility_exponent", "paris_exponent"), "threshold_range": "Pa*m^0.5"},
    "creep": {"creep_exponent": "1", "creep_activation_energy": "J/mol", "creep_reference_rate": "1/s",
              "creep_reference_stress": "Pa"}}
_GROUP_OF = {name: (group, unit) for group, names in CARD_PROPERTIES.items() for name, unit in names.items()}
_SIGNED = frozenset({"alpha", "alpha1", "alpha2", "alpha3", "nu", "nu12", "nu13", "nu23", "fatigue_strength_exponent",
                     "fatigue_ductility_exponent", "rate_sensitivity"})
_AXES = {"T": "temperature", "rate": "rate", "angle": "angle"}                              # table key → argument


def _refuse(path: str, msg: str) -> NoReturn:
    raise ValueError(f"{path}: {msg}")


def _mapping(path: str, v: Any, known: Sequence[str] | None = None, required: Sequence[str] = ()) -> dict[str, Any]:
    if not isinstance(v, Mapping):
        _refuse(path, f"must be a mapping, got {type(v).__name__}")
    for k in v:
        if known is not None and k not in known:
            _refuse(f"{path}.{k}", f"unknown key (known here: {', '.join(known)})")
    for k in required:
        if k not in v:
            _refuse(f"{path}.{k}", "missing required key")
    return dict(v)


def _text(path: str, v: Any) -> str:
    """A non-empty text; numbers of samples and the like are written as text too."""
    if isinstance(v, bool) or not isinstance(v, (str, int, float)) or not str(v).strip():
        _refuse(path, f"must be a text that is not empty ({NOT_RECORDED} is one), got {v!r}")
    return str(v).strip()


def _real(path: str, v: Any, positive: bool = False) -> float:
    if isinstance(v, bool) or not isinstance(v, (int, float, np.integer, np.floating)) or not math.isfinite(float(v)):
        hint = " (YAML 1.1 needs a sign in the exponent: 5.0e+6)" if isinstance(v, str) else ""
        _refuse(path, f"expected a finite number, got {v!r}{hint}")
    if positive and not float(v) > 0.0:
        _refuse(path, f"must be > 0, got {float(v):g}")
    return float(v)


def card_date(v: Any, path: str = "date") -> str:
    """A calendar date as YYYY-MM-DD; YAML gives dates as dates."""
    if isinstance(v, datetime.date) and not isinstance(v, datetime.datetime):
        return v.isoformat()
    if not (isinstance(v, str) and re.fullmatch(r"\d{4}-\d{2}-\d{2}", v)):
        _refuse(path, f"must be a date YYYY-MM-DD, got {v!r}")
    try:
        return datetime.date.fromisoformat(v).isoformat()
    except ValueError:
        _refuse(path, f"is not a calendar date: {v!r}")


def _names(path: str, v: Any) -> tuple[str, ...]:
    if isinstance(v, (str, bytes)) or not isinstance(v, Sequence) or not v:
        _refuse(path, f"must be a list of names, got {v!r}")
    out = tuple(_text(f"{path}[{i}]", x) for i, x in enumerate(v))
    if len(set(out)) != len(out):
        _refuse(path, "names twice")
    return out


# ------------------------------------------------------------------------------------------------ one number
@dataclass(frozen=True)
class Datum:
    """What is known of one number (module notes): its class ``kind``, ``source`` (key of the card's sources) and place
    ``where`` in it, ``reason`` of an assumption or an invented number, key of the ``calibration`` record, standard
    deviation ``std`` and ``samples``, the ``range`` of an assumption; numbers in the unit of the value."""

    kind: str
    source: str = NOT_RECORDED
    where: str = NOT_RECORDED
    reason: str = NOT_RECORDED
    calibration: str | None = None
    std: float | None = None
    samples: int | None = None
    range: tuple[float, float] | None = None
    note: str = ""


def read_datum(path: str, raw: Any, sources: Mapping[str, DataSource], calibrations: Mapping[str, Any],
               value: float | None = None) -> Datum:
    """One entry of ``data`` (or of a property) against the rules of its class; ``value``: the number it describes."""
    d = _mapping(path, raw, required=("class",))
    kind = d.pop("class")
    if kind not in DATA_CLASSES:
        _refuse(f"{path}.class", f"must be one of {', '.join(DATA_CLASSES)}, got {kind!r}")
    required, allowed = DATA_CLASSES[kind]
    for k in d:
        if k not in required + allowed:
            _refuse(f"{path}.{k}", f"does not belong to a number of the class {kind!r} (known: "
                                   f"{', '.join(required + allowed)})")
    for k in required:
        if k not in d:
            _refuse(f"{path}.{k}", f"required for a number of the class {kind!r}")
    out: dict[str, Any] = {"kind": kind}
    for k in ("source", "where", "reason", "note"):
        if k in d:
            out[k] = _text(f"{path}.{k}", d[k])
    if "source" in d and out["source"] not in sources:
        _refuse(f"{path}.source", f"{out['source']!r} is not one of the card's sources "
                                  f"({', '.join(sources) or 'none'})")
    if kind in ("measured", "literature") and out["where"] == NOT_RECORDED:
        _refuse(f"{path}.where", f"the place in the source is required for a number of the class {kind!r}")
    if kind in ("assumed", "synthetic") and out["reason"] == NOT_RECORDED:
        _refuse(f"{path}.reason", f"a reason is required for a number of the class {kind!r}")
    if "calibration" in d:
        if d["calibration"] not in calibrations:
            _refuse(f"{path}.calibration", f"{d['calibration']!r} is not a calibration record of the card "
                                           f"({', '.join(calibrations) or 'none'})")
        out["calibration"] = str(d["calibration"])
    if "std" in d:
        out["std"] = _real(f"{path}.std", d["std"], positive=True)
    if "samples" in d:
        n = d["samples"]
        if isinstance(n, bool) or not isinstance(n, int) or n < 1:
            _refuse(f"{path}.samples", f"must be a whole number >= 1, got {n!r}")
        out["samples"] = n
    if "range" in d:
        r = d["range"]
        if isinstance(r, (str, bytes)) or not isinstance(r, Sequence) or len(r) != 2:
            _refuse(f"{path}.range", f"must be [low, high], got {r!r}")
        lo, hi = (_real(f"{path}.range[{i}]", x) for i, x in enumerate(r))
        if not lo < hi:
            _refuse(f"{path}.range", "low < high is required: an assumption is examined over a range")
        if value is not None and not lo <= value <= hi:
            _refuse(f"{path}.range", f"the value {value:g} is outside [{lo:g}, {hi:g}]")
        out["range"] = (lo, hi)
    return Datum(**out)


# ------------------------------------------------------------------------------------------------ the card as a whole
def read_record(raw: Any) -> dict[str, str]:
    """The written ones of the 22 fields; what is not there reads ``NOT RECORDED``."""
    written = tuple(k for k, (_, here) in RECORD_FIELDS.items() if here)
    if isinstance(raw, Mapping):
        for k in raw:
            if k in RECORD_FIELDS and k not in written:
                _refuse(f"record.{k}", "follows from the rest of the card and is not written here")
    d = _mapping("record", raw, written)
    out = {k: _text(f"record.{k}", d[k]) if k in d else NOT_RECORDED for k in written}
    if out["extrapolation"] not in ("forbid", "warn", NOT_RECORDED):
        _refuse("record.extrapolation", f"must be forbid or warn, got {out['extrapolation']!r}")
    return out


def read_sources(raw: Any) -> dict[str, DataSource]:
    """key → title, link (DOI or address), licence, and what of it was read."""
    out = {}
    for key, v in _mapping("sources", raw).items():
        p = f"sources.{key}"
        d = _mapping(p, v, ("title", "link", "licence", "read"), ("title", "link", "licence", "read"))
        s = {k: _text(f"{p}.{k}", x) for k, x in d.items()}
        if s["title"] == NOT_RECORDED or s["read"] == NOT_RECORDED:
            _refuse(p, "a source without a title, or without a word on what of it was read, is none")
        out[str(key)] = DataSource(s["title"], s["link"], s["licence"], s["read"])
    return out


@dataclass(frozen=True)
class CalibrationRecord:
    """A fit: names of its test ``data``, ``method``, ``date``, and what is left over (``residual``)."""

    data: tuple[str, ...]
    method: str
    date: str
    residual: str = NOT_RECORDED


def read_calibration(raw: Any) -> dict[str, CalibrationRecord]:
    out = {}
    for key, v in _mapping("calibration", raw).items():
        p = f"calibration.{key}"
        d = _mapping(p, v, ("data", "method", "date", "residual"), ("data", "method", "date"))
        out[str(key)] = CalibrationRecord(_names(f"{p}.data", d["data"]), _text(f"{p}.method", d["method"]),
                                          card_date(d["date"], f"{p}.date"),
                                          _text(f"{p}.residual", d["residual"]) if "residual" in d else NOT_RECORDED)
    return out


@dataclass(frozen=True)
class Comparison:
    """A prediction against a test that was not used for a fit. ``band`` is the largest difference that counts as
    agreement, fixed beforehand if ``preregistered`` names the file, otherwise the comparison is post hoc."""

    data: tuple[str, ...]
    quantity: str
    unit: str
    predicted: float
    measured: float
    band: float
    date: str
    preregistered: str = ""

    @property
    def inside(self) -> bool:
        return abs(self.predicted - self.measured) <= self.band


def read_comparisons(raw: Any, used: Mapping[str, tuple[str, ...]]) -> tuple[Comparison, ...]:
    """The list ``validation``; ``used``: data of every calibration record. The verdict is calculated, not read."""
    if isinstance(raw, (str, bytes)) or not isinstance(raw, Sequence):
        _refuse("validation", f"must be a list of comparisons, got {type(raw).__name__}")
    keys = ("data", "quantity", "unit", "predicted", "measured", "band", "date", "preregistered")
    out = []
    for i, v in enumerate(raw):
        p = f"validation[{i}]"
        d = _mapping(p, v, keys, keys)
        data = _names(f"{p}.data", d["data"])
        for name in data:
            for fit, sets in used.items():
                if name in sets:
                    _refuse(f"{p}.data", f"{name!r} was used for the calibration {fit!r}: a fit cannot be checked with "
                                         "its own data")
        pre = d["preregistered"]
        if pre is not False and not (isinstance(pre, str) and pre.strip()):
            _refuse(f"{p}.preregistered", "name the file in which the band was fixed beforehand, or say false; "
                                          f"got {pre!r}")
        out.append(Comparison(data, _text(f"{p}.quantity", d["quantity"]), _text(f"{p}.unit", d["unit"]),
                              _real(f"{p}.predicted", d["predicted"]), _real(f"{p}.measured", d["measured"]),
                              _real(f"{p}.band", d["band"], positive=True), card_date(d["date"], f"{p}.date"),
                              "" if pre is False else pre.strip()))
    return tuple(out)


@dataclass(frozen=True, eq=False)
class Correlation:
    """Correlation ``matrix`` of the errors of ``parameters`` (paths inside ``parameters``)."""

    parameters: tuple[str, ...]
    matrix: np.ndarray


def read_correlation(raw: Any, data: Callable[[str], Datum | None]) -> Correlation:
    d = _mapping("correlation", raw, ("parameters", "matrix"), ("parameters", "matrix"))
    names = _names("correlation.parameters", d["parameters"])
    for k in names:
        x = data(k)
        if x is None:
            _refuse("correlation.parameters", f"{k!r} is not a parameter of the card")
        if x.std is None:
            _refuse("correlation.parameters", f"{k!r} has no std: a correlation needs the errors that are correlated")
    try:
        M = np.array(d["matrix"], float)
    except (TypeError, ValueError):
        _refuse("correlation.matrix", "must be a square list of lists of numbers")
    n = len(names)
    if M.shape != (n, n) or not np.isfinite(M).all():
        _refuse("correlation.matrix", f"must be {n} x {n} finite numbers, got shape {M.shape}")
    if not np.array_equal(M, M.T) or not np.array_equal(np.diag(M), np.ones(n)):
        _refuse("correlation.matrix", "must be symmetric with ones on the diagonal")
    if float(np.linalg.eigvalsh(M)[0]) < -1e-10:
        _refuse("correlation.matrix", "has a negative eigenvalue: these correlations contradict each other")
    return Correlation(names, M)


# ------------------------------------------------------------------------------------------------ properties
@dataclass(frozen=True, eq=False)
class CardProperty:
    """A property in SI units: a number, or a table over temperature [K], strain rate [1/s] and angle [deg] (in this
    order, ``axes``), linear between the points, for the rate linear in its logarithm. ``extrapolation`` forbid | warn;
    ``warn`` holds the value of the edge."""

    name: str
    group: str
    unit: str
    axes: tuple[tuple[str, np.ndarray], ...]
    values: np.ndarray
    datum: Datum
    extrapolation: str = "forbid"
    given_in: str = ""
    label: str = field(default="", repr=False)

    def _reduce(self, table: np.ndarray, axis: str, x: np.ndarray, at: float | None) -> np.ndarray:
        """Interpolation over the first axis of ``table``."""
        if at is None:
            raise ValueError(f"{self.name} depends on the {axis}: it has to be given")
        lo, hi = float(x[0]), float(x[-1])
        if not lo <= at <= hi:                                                        # also NaN
            msg = f"{self.name}: {axis} {at:g} is outside [{lo:g}, {hi:g}] of the card {self.label!r}"
            if self.extrapolation != "warn" or math.isnan(at):
                raise ValueError(msg + " (no extrapolation)")
            warnings.warn(msg + "; the value at the edge is used", ValidityWarning, stacklevel=4)
            at = min(max(at, lo), hi)
        g, v = (np.log(x), math.log(at)) if axis == "rate" else (x, at)
        i = min(max(int(np.searchsorted(g, v, side="right")) - 1, 0), len(x) - 2)
        w = (v - g[i]) / (g[i + 1] - g[i])
        return np.asarray((1.0 - w) * table[i] + w * table[i + 1])

    def at(self, temperature: float | None = None, rate: float | None = None, angle: float | None = None) -> float:
        """The value in SI units. What the property does not depend on may be given and is not used."""
        given = {"temperature": temperature, "rate": rate, "angle": angle}
        table = self.values
        for axis, x in self.axes:
            table = self._reduce(table, axis, x, given[axis])
        return float(table)

    def law(self, rate: float | None = None, angle: float | None = None,
            domain: tuple[float, float] = (0.0, math.inf)) -> PropertyFunction:
        """The property as a function of temperature at this rate and angle; a :class:`Constant` on ``domain`` when it
        does not depend on temperature."""
        given, table = {"rate": rate, "angle": angle}, self.values
        source = f"material card {self.label}: {self.name} ({self.datum.kind})"
        first = bool(self.axes) and self.axes[0][0] == "temperature"
        for axis, x in self.axes[1:] if first else self.axes:
            moved = np.moveaxis(table, 1, 0) if first else table
            table = self._reduce(moved, axis, x, given[axis])
        positive = self.name not in _SIGNED
        if not first:
            return Constant(float(table), self.unit, source, domain=domain, positive=positive)
        return PiecewiseLinear(self.axes[0][1], table, self.unit, source, positive=positive,
                               extrapolation="error")


def _table(path: str, raw: Mapping[str, Any], factor: float) -> tuple[tuple[tuple[str, np.ndarray], ...], np.ndarray]:
    axes = []
    for key in (k for k in _AXES if k in raw):
        p = f"{path}.{key}"
        v = raw[key]
        if isinstance(v, (str, bytes)) or not isinstance(v, Sequence) or len(v) < 2:
            _refuse(p, f"must be a list of at least two numbers, got {v!r}")
        x = np.array([_real(f"{p}[{i}]", a, positive=key != "angle") for i, a in enumerate(v)])
        if not (np.diff(x) > 0.0).all():
            _refuse(p, "must increase strictly")
        axes.append((_AXES[key], x))
    try:
        y = np.array(raw["values"], float)
    except (TypeError, ValueError):
        _refuse(f"{path}.values", "must be a list of numbers, nested in the order T, rate, angle")
    want = tuple(len(x) for _, x in axes)
    if y.shape != want or not np.isfinite(y).all():
        _refuse(f"{path}.values", f"must be finite numbers of the shape {want} (T, rate, angle as given), "
                                  f"got {y.shape}")
    return tuple(axes), y * factor


def read_properties(raw: Any, sources: Mapping[str, DataSource], calibrations: Mapping[str, Any], extrapolation: str,
                    label: str) -> dict[str, CardProperty]:
    """``properties``: group → name → {value | T, rate, angle, values; unit; class, …}."""
    out = {}
    for group, entries in _mapping("properties", raw, tuple(CARD_PROPERTIES)).items():
        for name, v in _mapping(f"properties.{group}", entries, tuple(CARD_PROPERTIES[group])).items():
            p, unit = f"properties.{group}.{name}", CARD_PROPERTIES[group][name]
            d = _mapping(p, v, required=("unit",))
            given = d.pop("unit")
            factors = PROPERTY_FACTORS[unit]
            if given not in factors:
                _refuse(f"{p}.unit", f"{given!r} is not a unit of {name} ({', '.join(factors)})")
            table = {k: d.pop(k) for k in ("value", "values", *_AXES) if k in d}
            axes: tuple[tuple[str, np.ndarray], ...] = ()
            number = None
            if set(table) == {"value"}:
                number = _real(f"{p}.value", table["value"])
                y = np.array(number * factors[given])
            elif "values" in table and "value" not in table and len(table) > 1:
                axes, y = _table(p, table, factors[given])
            else:
                _refuse(p, "give either value, or values with at least one of T, rate, angle")
            if name not in _SIGNED and not (y > 0.0).all():
                _refuse(p, "must be > 0")
            datum = read_datum(p, d, sources, calibrations, number)
            out[name] = CardProperty(name, group, unit, axes, y, datum, extrapolation, given, label)
    return out
