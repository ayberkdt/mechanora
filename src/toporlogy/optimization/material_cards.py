"""Material cards: a plain (YAML-ready) dict -> one validated physical material model, with units, provenance and a
validity box (WP11 P05; ``docs/foundations/MATERIAL_CARDS.md``, ``docs/foundations/prereg/P05_material_cards.md``).

:func:`load_material_card` takes ``{name, model, units, parameters, provenance, validity}`` and returns a
:class:`MaterialCard` (``.model`` the built model, ``.provenance``, ``.validity`` a
:class:`~toporlogy.optimization.material_identification.ValidityBox` in SI, ``.check(...)``, ``.to_dict()``). Every
problem raises ``ValueError`` whose message starts with the dotted path of the offending key (``parameters.elasticity.E:
...``), the style of :mod:`toporlogy.configuration`.

* Units are never implicit. ``units`` declares one unit per kind used (stress Pa/kPa/MPa/GPa, time s/min/h, temperature
  K, rate 1/s, 1/min, 1/h); the factors are those of
  :data:`~toporlogy.optimization.material_identification.UNIT_FACTORS` and are applied exactly once, when the model
  is built. Celsius/Fahrenheit (as a unit, a unit key, a negative temperature or a string such as ``"25C"``) are
  refused:
  an offset is not a factor. Fixed-unit quantities are not selectable: dimensionless numbers, activation energy J/mol,
  CTE 1/K, C2 of the WLF law K.
* Isotropic elasticity is exactly two of E, nu, K, G. A third modulus is refused, whether it agrees with the pair or not
  (the message says which).
* ``provenance``: ``source``, ``synthetic`` (bool), ``date`` (YYYY-MM-DD) and, when ``synthetic`` is false,
  ``license``. Nothing is inferred about a real material: the module checks that provenance is stated, not that it is
  true.
* ``validity``: closed ranges ``temperature`` [K], ``time``, ``strain_rate`` (box coordinate ``rate``), ``stress`` (a
  signed range; its largest absolute value is the amplitude bound). Each model requires the ranges it needs.
* Two unit sanity checks run when a stress range is declared: **U1** the stress amplitude bound must not exceed the
  smallest Young modulus of the card; **U2** each strength scale (yield_stress, b0, sigma_ref) divided by the
  amplitude bound must lie in [1e-3, 1e3]. They catch a modulus or a strength labelled with the wrong unit while the
  range is right; a card whose every stress number carries the same wrong label is self-consistent and not caught.

**Schema 2** (``schema: 2``; ``docs/foundations/prereg/SB3_material_card_2.md``) keeps the parameters as they are and
adds what is known about them (:mod:`toporlogy.optimization.card_data`): ``data`` gives every number its class
(measured, literature, fitted, assumed, synthetic) with source and place, ``sources``, ``calibration``, ``validation``
and ``correlation`` hold the records, ``record`` the written ones of the 22 fields, ``properties`` further properties
that may depend on temperature, strain rate and orientation. ``model`` may be left out when a card only holds
properties. The models :data:`MATERIAL_MODELS_2` and the ranges ``rotation``, ``strain``, ``stretch`` and ``volume``
need schema 2; the ranges of stretch and volume of a finite-strain law must not contain a standard deformation at which
the law loses strong ellipticity. Cards of schema 1 are read as before; what they do not say reads NOT RECORDED.

All numbers in the cards of schema 1 in this repository are synthetic."""
from __future__ import annotations

import copy
import datetime
import math
import re
import warnings
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from functools import partial
from typing import Any, NoReturn

import numpy as np

from toporlogy.core.creep import ArrheniusFactor, NortonBaileyCreep, NortonCreep
from toporlogy.core.cohesive import HISTORIES, CohesiveLaw
from toporlogy.core.cure import (Arrhenius, ChemicalShrinkage, CuringThermoElasticPoint, KamalSourour, NthOrder)
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.hyperelastic import ArrudaBoyce, Gent, MooneyRivlin, Ogden, Yeoh
from toporlogy.core.linear_elastic import isotropic_moduli
from toporlogy.core.material import Orthotropic
from toporlogy.core.material_data import DataSource
from toporlogy.core.properties import (Constant, IsotropicModuliOfT, PiecewiseLinear, PropertyFunction,
                                       ThermalExpansion, ThermoElasticPoint)
from toporlogy.core.validity import DEFORMATIONS, EllipticityRange, ValidityWarning, ellipticity_range
from toporlogy.core.viscoelastic import ArrheniusShift, GeneralizedMaxwell, PronySeries, WLFShift
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2
from toporlogy.optimization.card_data import (NOT_RECORDED, RECORD_FIELDS, CalibrationRecord, CardProperty, Comparison,
                                              Correlation, Datum, card_date, read_calibration, read_comparisons,
                                              read_correlation, read_datum, read_properties, read_record,
                                              read_sources)
from toporlogy.optimization.material_identification import UNIT_FACTORS, ValidityBox, ValidityBoxError

__all__ = ["MATERIAL_MODELS", "MATERIAL_MODELS_2", "STRENGTH_RATIO_BOUNDS", "MaterialCard", "load_material_card"]

MATERIAL_MODELS = ("thermoelastic", "generalized_maxwell", "norton", "norton_bailey", "physical_j2", "perzyna",
                   "drucker_prager", "curing_thermoelastic")
MATERIAL_MODELS_2 = ("chaboche", "finite_j2", "mooney_rivlin", "yeoh", "gent", "arruda_boyce", "ogden", "cohesive",
                     "orthotropic")
STRENGTH_RATIO_BOUNDS = (1e-3, 1e3)                  # U2: strength scale / stress amplitude bound
_TOP_KEYS = ("name", "model", "units", "parameters", "provenance", "validity")
_VALIDITY_KEYS = {"temperature": ("temperature", "temperature"), "time": ("time", "time"),
                  "strain_rate": ("rate", "rate"), "stress": ("stress", "stress")}      # key -> (unit kind, coordinate)
_TOP_KEYS_2 = ("schema", "name", "date", "model", "units", "parameters", "data", "properties", "validity", "record",
               "sources", "calibration", "validation", "correlation")
_VALIDITY_KEYS_2 = {**_VALIDITY_KEYS, "rotation": ("angle", "rotation"), "strain": ("1", "strain"),
                    "stretch": ("1", "stretch"), "volume": ("1", "volume")}
_UNITS_2: dict[str, dict[str, float]] = {**UNIT_FACTORS, "angle": {"rad": 1.0, "deg": math.pi / 180.0},
                                         "toughness": {"J/m^2": 1.0, "kJ/m^2": 1e3, "N/mm": 1e3}}
_CELSIUS = ("c", "degc", "°c", "celsius", "degf", "°f", "f", "fahrenheit", "delta_degc")
_FIXED = {"1": "dimensionless", "J/mol": "J/mol", "1/K": "1/K", "Pa/m": "Pa/m"}         # fixed-unit kinds
_MODULI = ("E", "nu", "K", "G")
_UNSET: Any = object()


def _fail(path: str, msg: str) -> NoReturn:
    raise ValueError(f"{path}: {msg}" if path else msg)


def _celsius(text: Any) -> bool:
    return isinstance(text, str) and text.strip().lower() in _CELSIUS


_CELSIUS_HINT = ("Celsius and Fahrenheit are refused: temperatures are absolute kelvin (an offset is not a unit "
                 "factor; convert yourself and say so in the provenance)")


def _number(path: str, v: Any, sign: str, kind: str) -> float:
    if isinstance(v, bool) or not isinstance(v, (int, float, np.integer, np.floating)):
        hint = (" (a temperature is a plain number in kelvin; strings such as '25C' are ambiguous and refused)"
                if kind == "temperature" else "")
        if isinstance(v, str) and re.fullmatch(r"[-+]?\d+(\.\d*)?[eE]\d+", v.strip()):
            hint += " (YAML 1.1 reads an exponent without a sign as a string: write 5.0e+6, not 5.0e6)"
        _fail(path, f"expected a number, got {v!r}{hint}")
    x = float(v)
    if not math.isfinite(x):
        _fail(path, f"must be finite, got {v!r}")
    if kind == "temperature" and x < 0.0:
        _fail(path, f"{x:g} is negative: {_CELSIUS_HINT}")
    if sign == "pos" and not x > 0.0:
        _fail(path, f"must be > 0, got {x:g}")
    if sign == "nonneg" and not x >= 0.0:
        _fail(path, f"must be >= 0, got {x:g}")
    return x


class _Ctx:
    def __init__(self, name: str, units: dict[str, str],
                 table: Mapping[str, Mapping[str, float]] = UNIT_FACTORS) -> None:
        self.name, self.units, self.table = name, units, table
        self.leaves: dict[str, tuple[float | None, float]] = {}     # path → (number as given, None for a list; factor)

    def factor(self, kind: str, path: str) -> float:
        if kind in _FIXED:
            return 1.0
        unit = self.units.get(kind)
        if unit is None:
            _fail(path, f"needs units.{kind}, which is not declared (no implicit units)")
        return self.table[kind][unit]


class _Block:
    """A mapping being read: every ``take`` records the key as known; :meth:`done` refuses the rest."""

    def __init__(self, ctx: _Ctx, path: str, raw: Any) -> None:
        if not isinstance(raw, Mapping):
            _fail(path, f"must be a mapping, got {type(raw).__name__}")
        self.ctx, self.path, self.raw = ctx, path, dict(raw)
        self.out: dict[str, Any] = {}
        self.seen: set[str] = set()
        self.children: list[_Block] = []

    def p(self, key: str) -> str:
        return f"{self.path}.{key}" if self.path else key

    def has(self, key: str) -> bool:
        self.seen.add(key)
        return key in self.raw

    def _raw(self, key: str, required: bool) -> Any:
        self.seen.add(key)
        if key not in self.raw:
            if required:
                _fail(self.p(key), "missing required key")
            return _UNSET
        return self.raw[key]

    def number(self, key: str, kind: str, sign: str = "pos", required: bool = True,
               bounds: tuple[float, float, bool] | None = None) -> float | None:
        """The value in SI (None when optional and absent); the card-unit value is kept for ``to_dict``."""
        v = self._raw(key, required)
        if v is _UNSET:
            return None
        x = _number(self.p(key), v, sign, kind)
        if bounds is not None and not (bounds[0] <= x < bounds[1] or (bounds[2] and x == bounds[1])):
            _fail(self.p(key), f"must lie in [{bounds[0]:g}, {bounds[1]:g}{']' if bounds[2] else ')'}, got {x:g}")
        self.out[key] = x
        f = self.ctx.factor(kind, self.p(key))
        self.ctx.leaves[self.p(key)] = (x, f)
        return x * f

    def integer(self, key: str, minimum: int, required: bool = False) -> int | None:
        v = self._raw(key, required)
        if v is _UNSET:
            return None
        if isinstance(v, bool) or not isinstance(v, (int, np.integer)) or v < minimum:
            _fail(self.p(key), f"must be an integer >= {minimum}, got {v!r}")
        self.out[key] = int(v)
        return int(v)

    def array(self, key: str, kind: str, sign: str, required: bool = True) -> np.ndarray | None:
        v = self._raw(key, required)
        if v is _UNSET:
            return None
        if isinstance(v, (str, bytes)) or not hasattr(v, "__len__") or len(v) == 0:
            _fail(self.p(key), f"must be a non-empty list of numbers, got {v!r}")
        xs = [_number(f"{self.p(key)}[{i}]", x, sign, kind) for i, x in enumerate(v)]
        self.out[key] = xs
        f = self.ctx.factor(kind, self.p(key))
        if key != "T":                                                   # the knots of a table carry no class
            self.ctx.leaves[self.p(key)] = (None, f)
        return np.array(xs) * f

    def choice(self, key: str, options: tuple[str, ...], required: bool = True) -> str | None:
        v = self._raw(key, required)
        if v is _UNSET:
            return None
        if v not in options:
            _fail(self.p(key), f"must be one of {options}, got {v!r}")
        self.out[key] = v
        return str(v)

    def sub(self, key: str, required: bool = True) -> _Block | None:
        v = self._raw(key, required)
        if v is _UNSET:
            return None
        child = _Block(self.ctx, self.p(key), v)
        self.out[key] = child.out
        self.children.append(child)
        return child

    def done(self) -> None:
        for k in self.raw:
            if k not in self.seen:
                _fail(self.p(k), f"unknown key (known here: {sorted(self.seen)})")
        for c in self.children:
            c.done()


def _wrap(path: str, fn: Callable[[], Any]) -> Any:
    """Run a library constructor; its ValueError is re-raised with the path of the block."""
    try:
        return fn()
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None


# ------------------------------------------------------------------------------------------------ property values
def _property(b: _Block, key: str, kind: str, sign: str, tdom: tuple[float, float]) -> PropertyFunction:
    """A scalar (constant over the validity temperature range) or a ``{T: [...], values: [...]}`` piecewise-linear
    table; ``kind`` is a unit kind or a fixed unit ("1", "1/K")."""
    raw = b._raw(key, True)
    path = b.p(key)
    units = {"stress": "Pa", "1": "1", "1/K": "1/K"}[kind]
    source = f"material card {b.ctx.name}"
    if isinstance(raw, Mapping):
        t = _Block(b.ctx, path, raw)
        T = t.array("T", "temperature", "pos")
        vals = t.array("values", kind, sign)
        t.done()
        b.out[key] = t.out
        assert T is not None and vals is not None
        if T[0] > tdom[0] or T[-1] < tdom[1]:
            _fail(path, f"table temperatures [{T[0]:g}, {T[-1]:g}] K do not cover validity.temperature "
                        f"[{tdom[0]:g}, {tdom[1]:g}] K")
        return _wrap(path, lambda: PiecewiseLinear(T, vals, units, source, positive=(sign == "pos")))
    x = b.number(key, kind, sign)
    assert x is not None
    return _wrap(path, lambda: Constant(x, units, source, domain=tdom, positive=(sign == "pos")))


# ------------------------------------------------------------------------------------------------ elasticity
@dataclass
class _Info:
    """What a builder reports besides the model: smallest Young modulus [Pa], strength scales [Pa], extra ranges."""

    e_min: float | None = None
    strengths: dict[str, float] = field(default_factory=dict)
    needs: set[str] = field(default_factory=set)


def _read_pair(b: _Block, scalar: bool, tdom: tuple[float, float] | None) -> dict[str, Any]:
    present = [k for k in _MODULI if b.has(k)]
    if len(present) < 2:
        _fail(b.path, f"give exactly two of E, nu, K, G, got {present}")
    vals: dict[str, Any] = {}
    for k in present:
        if k == "nu":
            if scalar:
                nu = b.number("nu", "1", "any")
                assert nu is not None
                if not -1.0 < nu < 0.5:
                    _fail(b.p("nu"), f"must lie in (-1, 0.5), got {nu:g}")
                vals[k] = nu
            else:
                assert tdom is not None
                vals[k] = _property(b, "nu", "1", "any", tdom)
        elif scalar:
            vals[k] = b.number(k, "stress", "pos")
        else:
            assert tdom is not None
            vals[k] = _property(b, k, "stress", "pos", tdom)
    if len(present) > 2:
        first, second = present[0], present[1]
        if scalar:
            full = _wrap(b.path, lambda: isotropic_moduli(**{first: vals[first], second: vals[second]}))
            implied = {"E": full.E, "nu": full.nu, "K": full.K, "G": full.G}
            for extra in present[2:]:
                got, want = vals[extra], implied[extra]
                if abs(got - want) > 1e-9 * max(abs(want), 1e-300):
                    _fail(b.path, f"redundant moduli {present}: {extra} = {got:g} is inconsistent with {first}, "
                                  f"{second} (they imply {extra} = {want:g}); give exactly two")
        _fail(b.path, f"redundant moduli {present}: give exactly two of E, nu, K, G (the extra one is not needed)")
    return vals


def _elastic_scalar(parent: _Block, key: str, info: _Info) -> tuple[float, float]:
    b = parent.sub(key)
    assert b is not None
    vals = _read_pair(b, True, None)
    m = _wrap(b.path, lambda: isotropic_moduli(**vals))
    info.e_min = m.E if info.e_min is None else min(info.e_min, m.E)
    return m.K, m.G


def _elastic_of_T(parent: _Block, key: str, tdom: tuple[float, float], info: _Info) -> IsotropicModuliOfT:
    b = parent.sub(key)
    assert b is not None
    funcs = _read_pair(b, False, tdom)
    mod = _wrap(b.path, lambda: IsotropicModuliOfT(**funcs))
    e = float(np.min(mod.moduli(np.linspace(tdom[0], tdom[1], 33)).E))
    info.e_min = e if info.e_min is None else min(info.e_min, e)
    return mod


# ------------------------------------------------------------------------------------------------ builders
def _build_thermoelastic(b: _Block, tdom: tuple[float, float], info: _Info) -> Any:
    moduli = _elastic_of_T(b, "elasticity", tdom, info)
    alpha = _property(b, "alpha", "1/K", "any", tdom)
    t_ref = b.number("T_ref", "temperature")
    assert t_ref is not None
    return _wrap(b.path, lambda: ThermoElasticPoint(moduli, alpha, t_ref))


def _prony(parent: _Block, key: str) -> PronySeries:
    b = parent.sub(key)
    assert b is not None
    inf = b.number("inf", "stress", "nonneg")
    amp = b.array("amplitudes", "stress", "nonneg")
    taus = b.array("taus", "time", "pos")
    assert inf is not None and amp is not None and taus is not None
    return _wrap(b.path, lambda: PronySeries(inf, amp, taus))


def _build_generalized_maxwell(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    shear, bulk = _prony(b, "shear"), _prony(b, "bulk")
    shift = None
    s = b.sub("shift", required=False)
    if s is not None:
        info.needs.add("temperature")
        kind = s.choice("type", ("wlf", "arrhenius"))
        t_ref = s.number("T_ref", "temperature")
        assert t_ref is not None
        if kind == "wlf":
            c1, c2 = s.number("C1", "1"), s.number("C2", "temperature")      # C2 is a temperature DIFFERENCE in K
            assert c1 is not None and c2 is not None
            shift = _wrap(s.path, lambda: WLFShift(t_ref, c1, c2))
        else:
            ea = s.number("Ea", "J/mol")
            assert ea is not None
            shift = _wrap(s.path, lambda: ArrheniusShift(t_ref, ea))
    k0, g0 = bulk.instantaneous, shear.instantaneous
    info.e_min = 9.0 * k0 * g0 / (3.0 * k0 + g0)
    return _wrap(b.path, lambda: GeneralizedMaxwell(shear, bulk, shift))


def _build_norton(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    K, G = _elastic_scalar(b, "elasticity", info)
    A = b.number("A", "rate", "nonneg")
    sref = b.number("sigma_ref", "stress")
    n = b.number("n", "1")
    arr = None
    a = b.sub("arrhenius", required=False)
    if a is not None:
        info.needs.add("temperature")
        q, t_ref = a.number("Q", "J/mol", "nonneg"), a.number("T_ref", "temperature")
        assert q is not None and t_ref is not None
        arr = _wrap(a.path, lambda: ArrheniusFactor(q, t_ref))
    assert A is not None and sref is not None and n is not None
    info.strengths["sigma_ref"] = sref
    return _wrap(b.path, lambda: NortonCreep(K, G, A, sref, n, arrhenius=arr))


def _build_norton_bailey(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    K, G = _elastic_scalar(b, "elasticity", info)
    B = b.number("B", "1", "nonneg")
    sref, n, m = b.number("sigma_ref", "stress"), b.number("n", "1"), b.number("m", "1")
    t_ref = b.number("t_ref", "time")
    hardening = b.choice("hardening", ("time", "strain"), required=False) or "time"
    assert B is not None and sref is not None and n is not None and m is not None and t_ref is not None
    info.strengths["sigma_ref"] = sref
    return _wrap(b.path, lambda: NortonBaileyCreep(K, G, B, sref, n, m, t_ref, hardening=hardening))


def _build_physical_j2(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    K, G = _elastic_scalar(b, "elasticity", info)
    sy = b.number("yield_stress", "stress")
    H = b.number("hardening", "stress", "nonneg", required=False)
    s_inf = b.number("saturation_stress", "stress", required=False)
    delta = b.number("saturation_rate", "1", required=False)
    assert sy is not None
    info.strengths["yield_stress"] = sy
    kw: dict[str, Any] = {}
    if H is not None:
        kw["hardening"] = H
    if s_inf is not None:
        kw["saturation_stress"] = s_inf
    if delta is not None:
        kw["saturation_rate"] = delta
    return _wrap(b.path, lambda: PhysicalJ2(K, G, sy, **kw))


def _build_perzyna(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    K, G = _elastic_scalar(b, "elasticity", info)
    sy, H = b.number("yield_stress", "stress"), b.number("hardening", "stress", "nonneg")
    tau0, sref, m = b.number("tau0", "time"), b.number("sigma_ref", "stress"), b.number("m", "1")
    assert sy is not None and H is not None and tau0 is not None and sref is not None and m is not None
    info.strengths.update(yield_stress=sy, sigma_ref=sref)
    return _wrap(b.path, lambda: Perzyna(K, G, sy, H, tau0, sref, m))


def _build_drucker_prager(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    K, G = _elastic_scalar(b, "elasticity", info)
    a, b0 = b.number("a", "1"), b.number("b0", "stress")
    H = b.number("hardening", "stress", "nonneg", required=False)
    a_flow = b.number("a_flow", "1", required=False)
    assert a is not None and b0 is not None
    info.strengths["b0"] = b0
    return _wrap(b.path, lambda: DruckerPrager(K, G, a, b0, 0.0 if H is None else H, a_flow))


def _arrhenius_block(parent: _Block, key: str) -> Arrhenius:
    b = parent.sub(key)
    assert b is not None
    A, Q = b.number("A", "rate", "nonneg"), b.number("Q", "J/mol", "nonneg")
    assert A is not None and Q is not None
    return _wrap(b.path, lambda: Arrhenius(A, Q))


def _build_curing(b: _Block, tdom: tuple[float, float], info: _Info) -> Any:
    kb = b.sub("kinetics")
    assert kb is not None
    ktype = kb.choice("type", ("nth_order", "kamal_sourour"))
    if ktype == "nth_order":
        arr = _arrhenius_fields(kb)
        n = kb.number("n", "1")
        assert n is not None
        n_val: float = n
        kinetics = _wrap(kb.path, lambda: NthOrder(arr, n_val))
    else:
        k1, k2 = _arrhenius_block(kb, "k1"), _arrhenius_block(kb, "k2")
        m, n = kb.number("m", "1", "nonneg"), kb.number("n", "1")
        assert m is not None and n is not None
        kinetics = _wrap(kb.path, lambda: KamalSourour(k1, k2, m, n))
    mu = _elastic_of_T(b, "moduli_uncured", tdom, info)
    mc = _elastic_of_T(b, "moduli_cured", tdom, info)
    alpha = _property(b, "alpha", "1/K", "any", tdom)
    t_ref = b.number("T_ref", "temperature")
    beta = b.number("beta", "1", "any")
    gel = b.number("alpha_gel", "1", "nonneg", required=False, bounds=(0.0, 1.0, False))
    a0 = b.number("alpha0", "1", "nonneg", required=False, bounds=(0.0, 1.0, True))
    substeps = b.integer("substeps", 1)
    assert t_ref is not None and beta is not None
    expansion = _wrap(b.path, lambda: ThermalExpansion(alpha, t_ref))
    shrink = _wrap(b.path, lambda: ChemicalShrinkage(beta, 0.0 if gel is None else gel))
    kw: dict[str, Any] = {}
    if a0 is not None:
        kw["alpha0"] = a0
    if substeps is not None:
        kw["substeps"] = substeps
    return _wrap(b.path, lambda: CuringThermoElasticPoint(kinetics, mu, mc, expansion, shrink, **kw))


def _arrhenius_fields(kb: _Block) -> Arrhenius:
    A, Q = kb.number("A", "rate", "nonneg"), kb.number("Q", "J/mol", "nonneg")
    assert A is not None and Q is not None
    return _wrap(kb.path, lambda: Arrhenius(A, Q))


# schema 2
def _numbers(b: _Block, **kinds: str) -> list[float]:
    """Required numbers > 0 of the given unit kinds, in this order."""
    out = [b.number(k, kind) for k, kind in kinds.items()]
    return [v for v in out if v is not None]


def _from_numbers(b: _Block, law: Callable[..., Any], **kinds: str) -> Any:
    """``law`` built from :func:`_numbers`."""
    v = _numbers(b, **kinds)
    return _wrap(b.path, lambda: law(*v))


def _build_chaboche(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    K, G = _elastic_scalar(b, "elasticity", info)
    sy = b.number("yield_stress", "stress")
    C, gamma = b.array("C", "stress", "pos"), b.array("gamma", "1", "nonneg")
    Q, rate = b.number("Q", "stress", "any", required=False), b.number("b", "1", "nonneg", required=False)
    assert sy is not None and C is not None and gamma is not None
    info.strengths["yield_stress"] = sy
    return _wrap(b.path, lambda: Chaboche(K, G, sy, C=tuple(C), gamma=tuple(gamma), Q=0.0 if Q is None else Q,
                                          b=0.0 if rate is None else rate))


def _build_finite_j2(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    small = _build_physical_j2(b, tdom, info)
    return _wrap(b.path, lambda: FiniteJ2Hencky(small.K, small.G, small.sy, hardening=small.H,
                                                saturation_stress=small.s_inf, saturation_rate=small.delta))


def _rubber(info: _Info, model: Any) -> Any:
    info.e_min = 9.0 * model.kappa * model.mu0 / (3.0 * model.kappa + model.mu0)
    return model


def _build_mooney_rivlin(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    c10, c01, kappa = b.number("C10", "stress"), b.number("C01", "stress", "nonneg"), b.number("kappa", "stress")
    assert c10 is not None and c01 is not None and kappa is not None
    return _rubber(info, _wrap(b.path, lambda: MooneyRivlin(c10, c01, kappa)))


def _build_yeoh(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    c10, c20 = b.number("C10", "stress"), b.number("C20", "stress", "any")
    c30, kappa = b.number("C30", "stress", "nonneg"), b.number("kappa", "stress")
    assert c10 is not None and c20 is not None and c30 is not None and kappa is not None
    return _rubber(info, _wrap(b.path, lambda: Yeoh(c10, c20, c30, kappa)))


def _build_gent(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    return _rubber(info, _from_numbers(b, Gent, mu="stress", Jm="1", kappa="stress"))


def _build_arruda_boyce(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    return _rubber(info, _from_numbers(b, ArrudaBoyce, mu="stress", N="1", kappa="stress"))


def _build_ogden(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    mu, alpha, kappa = b.array("mu", "stress", "pos"), b.array("alpha", "1", "any"), b.number("kappa", "stress")
    assert mu is not None and alpha is not None and kappa is not None
    return _rubber(info, _wrap(b.path, lambda: Ogden(tuple(mu), tuple(alpha), kappa)))


def _build_cohesive(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    history = b.choice("history", HISTORIES, required=False) or "frozen"
    return _from_numbers(b, partial(CohesiveLaw, history=history), penalty="Pa/m", normal_strength="stress",
                         shear_strength="stress", G_Ic="toughness", G_IIc="toughness", eta="1")


def _build_orthotropic(b: _Block, tdom: tuple[float, float] | None, info: _Info) -> Any:
    v = _numbers(b, E1="stress", E2="stress", E3="stress", G12="stress", G13="stress", G23="stress")
    nu = [b.number(k, "1", "any") for k in ("nu12", "nu13", "nu23")]
    info.e_min = min(v[:3])
    return _wrap(b.path, lambda: Orthotropic(*v, *(x for x in nu if x is not None)))


# model -> (builder, validity ranges always required, builder needs the temperature range as its property domain)
_MODELS: dict[str, tuple[Callable[..., Any], tuple[str, ...], bool]] = {
    "thermoelastic": (_build_thermoelastic, ("temperature",), True),
    "generalized_maxwell": (_build_generalized_maxwell, ("time",), False),
    "norton": (_build_norton, ("stress",), False),
    "norton_bailey": (_build_norton_bailey, ("stress", "time"), False),
    "physical_j2": (_build_physical_j2, ("stress",), False),
    "perzyna": (_build_perzyna, ("stress", "strain_rate"), False),
    "drucker_prager": (_build_drucker_prager, ("stress",), False),
    "curing_thermoelastic": (_build_curing, ("temperature", "time"), True),
}
_MODELS_2: dict[str, tuple[Callable[..., Any], tuple[str, ...], bool]] = {
    "chaboche": (_build_chaboche, ("stress",), False), "finite_j2": (_build_finite_j2, ("stress",), False),
    "mooney_rivlin": (_build_mooney_rivlin, ("stretch",), False), "yeoh": (_build_yeoh, ("stretch",), False),
    "gent": (_build_gent, ("stretch",), False),
    "arruda_boyce": (_build_arruda_boyce, ("stretch",), False), "ogden": (_build_ogden, ("stretch",), False),
    "cohesive": (_build_cohesive, (), False), "orthotropic": (_build_orthotropic, (), False),
}


# ------------------------------------------------------------------------------------------------ card
@dataclass(frozen=True, eq=False)
class MaterialCard:
    """A validated card: ``model`` (the built physical model, SI; None for a card of properties only), ``kind`` (its
    card name), ``provenance`` (a dict copy), ``validity`` (a :class:`ValidityBox` in SI over ``temperature`` K,
    ``time`` s, ``rate`` 1/s, ``stress`` Pa, and with schema 2 ``rotation`` rad, ``strain``, ``stretch``, ``volume``,
    only the declared coordinates; :class:`~toporlogy.fem.mesh.history.HistoryProblem` takes it as ``validity``),
    ``units`` as declared. :meth:`check` raises outside the box; :meth:`to_dict` returns the card in its declared units
    (a deep copy that loads to the same card).

    Of schema 2: ``data`` (path inside ``parameters`` → :class:`Datum`), ``sources``, ``properties``, ``calibrations``,
    ``comparisons``, ``correlation``, and ``ellipticity``, the ranges of a finite-strain law. :meth:`record` gives the
    22 fields and :meth:`classes` the class of every number, for cards of both schemas."""

    name: str
    kind: str
    model: Any
    provenance: dict[str, Any]
    validity: ValidityBox
    units: dict[str, str]
    _spec: dict[str, Any]
    schema: int = 1
    data: Mapping[str, Datum] = field(default_factory=dict)
    sources: Mapping[str, DataSource] = field(default_factory=dict)
    properties: Mapping[str, CardProperty] = field(default_factory=dict)
    calibrations: Mapping[str, CalibrationRecord] = field(default_factory=dict)
    comparisons: tuple[Comparison, ...] = ()
    correlation: Correlation | None = None
    ellipticity: Mapping[str, EllipticityRange] = field(default_factory=dict)
    _written: Mapping[str, str] = field(default_factory=dict)
    _leaves: Mapping[str, tuple[float | None, float]] = field(default_factory=dict)

    @property
    def synthetic(self) -> bool:
        """Whether a number of the card is invented."""
        if self.schema == 1:
            return bool(self.provenance["synthetic"])
        return "synthetic" in self.classes().values()

    def check(self, *, temperature: Any = None, time: Any = None, rate: Any = None, stress: Any = None,
              strain: Any = None, stretch: Any = None, volume: Any = None, rotation: Any = None) -> None:
        """Raise :class:`ValidityBoxError` (a ValueError) unless every given coordinate, in SI (K, s, 1/s, Pa, rotation
        in rad), lies in the declared closed range; a coordinate the card does not declare raises ValueError. A card
        with ``extrapolation: warn`` warns instead of raising."""
        given = {"temperature": temperature, "time": time, "rate": rate, "stress": stress, "strain": strain,
                 "stretch": stretch, "volume": volume, "rotation": rotation}
        coords = {k: v for k, v in given.items() if v is not None}
        if not coords:
            raise ValueError("check: give at least one of temperature, time, rate, stress (SI units)")
        try:
            self.validity.check(**coords)
        except ValidityBoxError as e:
            if self._written.get("extrapolation") == "warn":
                warnings.warn(f"material card {self.name!r}: {e}", ValidityWarning, stacklevel=2)
                return
            raise ValidityBoxError(f"material card {self.name!r}: {e}") from None
        except ValueError as e:
            raise ValueError(f"material card {self.name!r}: {e}") from None

    def to_dict(self) -> dict[str, Any]:
        return copy.deepcopy(self._spec)

    # ------------------------------------------------------------------ what is known of the numbers
    @property
    def on_outside(self) -> str:
        """The policy ``extrapolation`` in the words of the history solver: forbid → stop, else warn."""
        return "stop" if self._written.get("extrapolation") == "forbid" else "warn"

    def datum(self, path: str) -> Datum | None:
        """What the card says of the parameter ``path`` (as ``elasticity.E``), from the closest entry of ``data``."""
        return _closest(self.data, path)

    def classes(self) -> dict[str, str]:
        """Class of every number: parameters by their path, properties as ``properties.<name>``."""
        whole = "synthetic" if self.schema == 1 and self.provenance["synthetic"] else NOT_RECORDED
        out = {k: d.kind if (d := self.datum(k)) is not None else whole for k in self._leaves}
        return {**out, **{f"properties.{k}": p.datum.kind for k, p in self.properties.items()}}

    @property
    def label(self) -> str:
        """What a result with this card may be called at best: ``demonstration`` with an invented number, ``with
        assumptions`` with an assumed one, ``sourced`` otherwise; NOT RECORDED when a class is missing."""
        kinds = set(self.classes().values())
        if "synthetic" in kinds:
            return "demonstration"
        if NOT_RECORDED in kinds:
            return NOT_RECORDED
        return "with assumptions" if "assumed" in kinds else "sourced"

    def record(self) -> dict[str, str]:
        """The 22 fields (:data:`~toporlogy.optimization.card_data.RECORD_FIELDS`); what the card does not say reads
        NOT RECORDED. The text does not depend on the order of the keys in the file."""
        out = {k: self._written.get(k, NOT_RECORDED) for k in RECORD_FIELDS}
        ranges = self._spec["validity"]

        def span(key: str) -> str:
            u = {"stress": "stress", "time": "time", "temperature": "temperature", "strain_rate": "rate",
                 "rotation": "angle"}.get(key)
            return f"{ranges[key][0]:g} to {ranges[key][1]:g}{' ' + self.units[u] if u in self.units else ''}"
        if "temperature" in ranges:
            out["temperature_range"] = span("temperature")
        if "strain_rate" in ranges:
            out["strain_rate_range"] = span("strain_rate")
        lost = "; ".join(f"strong ellipticity lost in {k} at {r.lost_at:.4g}" for k, r in self.ellipticity.items()
                         if r.lost_at is not None)
        said = "; ".join(f"{k} {span(k)}" for k in _VALIDITY_KEYS_2 if k in ranges) or NOT_RECORDED
        out["validity"] = f"{said}; {lost}" if lost else said
        if self.schema == 1:
            out["source"] = self.provenance["source"]
            out["licence"] = self.provenance.get("license", NOT_RECORDED)
            return out
        if self.sources:
            for f, a in (("source", "title"), ("link", "where"), ("licence", "licence")):
                out[f] = "; ".join(f"[{k}] {getattr(s, a)}" for k, s in sorted(self.sources.items()))
        places = [*(d for _, d in sorted(self.data.items())),
                  *(p.datum for _, p in sorted(self.properties.items()))]
        where = dict.fromkeys(f"[{d.source}] {d.where}" for d in places if d.source != NOT_RECORDED)
        if where:
            out["location"] = "; ".join(where)
        if self.correlation is not None:
            out["correlation"] = f"given for {', '.join(self.correlation.parameters)}"
        out["calibration"] = "; ".join(f"{k}: {c.method}, data {', '.join(c.data)}, {c.date}" for k, c in sorted(
            self.calibrations.items())) or "no number of this card was fitted here"
        n, hits = len(self.comparisons), sum(c.inside for c in self.comparisons)
        pre = sum(bool(c.preregistered) for c in self.comparisons)
        out["validation"] = "not compared with a test" if not n else (
            f"{hits} of {n} comparisons inside their band, {pre} of {n} with a band fixed beforehand")
        return out

    def covariance(self) -> tuple[tuple[str, ...], np.ndarray]:
        """Paths of the parameters with a standard deviation and their covariance in SI units; without an entry in
        ``correlation`` the errors count as independent, which is an assumption."""
        names = tuple(k for k, d in self.data.items() if d.std is not None)
        if not names:
            raise ValueError(f"material card {self.name!r}: no parameter has a standard deviation")
        s = np.array([(self.data[k].std or 0.0) * self._leaves[k][1] for k in names])
        rho = np.eye(len(names))
        if self.correlation is not None:
            at = [names.index(k) for k in self.correlation.parameters]
            rho[np.ix_(at, at)] = self.correlation.matrix
        return names, rho * np.outer(s, s)


def _closest(data: Mapping[str, Datum], path: str) -> Datum | None:
    while path:
        if path in data:
            return data[path]
        path = path.rpartition(".")[0]
    return data.get("all")


def _provenance(ctx: _Ctx, raw: Any) -> tuple[_Block, dict[str, Any]]:
    b = _Block(ctx, "provenance", raw)
    synthetic_raw = b._raw("synthetic", True)
    if not isinstance(synthetic_raw, bool):
        _fail("provenance.synthetic", f"must be true or false (a boolean), got {synthetic_raw!r}")
    src = b._raw("source", True)
    if not (isinstance(src, str) and src.strip()):
        _fail("provenance.source", f"must be a non-empty string, got {src!r}")
    if not synthetic_raw and src.strip().lower() == "synthetic":
        _fail("provenance.source", "a card with synthetic: false must name its real source, not 'synthetic'")
    date = b._raw("date", True)
    if isinstance(date, datetime.datetime):
        _fail("provenance.date", f"must be a date YYYY-MM-DD, got {date!r}")
    if isinstance(date, datetime.date):
        date = date.isoformat()
    if not (isinstance(date, str) and re.fullmatch(r"\d{4}-\d{2}-\d{2}", date)):
        _fail("provenance.date", f"must be a date YYYY-MM-DD, got {date!r}")
    try:
        datetime.date.fromisoformat(date)
    except ValueError:
        _fail("provenance.date", f"is not a calendar date: {date!r}")
    out: dict[str, Any] = {"source": src.strip(), "synthetic": synthetic_raw, "date": date}
    lic = b._raw("license", not synthetic_raw)
    if lic is not _UNSET:
        if not (isinstance(lic, str) and lic.strip()):
            _fail("provenance.license", f"must be a non-empty string, got {lic!r}")
        out["license"] = lic.strip()
    b.done()
    b.out.update(out)
    return b, out


def _read_units(raw: Any, table: Mapping[str, Mapping[str, float]] = UNIT_FACTORS) -> dict[str, str]:
    if not isinstance(raw, Mapping):
        _fail("units", f"must be a mapping of unit kind to unit, got {type(raw).__name__}")
    out: dict[str, str] = {}
    for k, v in raw.items():
        path = f"units.{k}"
        if _celsius(k):
            _fail(path, f"unit kind {k!r}: {_CELSIUS_HINT}")
        if k not in table:
            _fail(path, f"unknown key (unit kinds: {tuple(table)})")
        if _celsius(v):
            _fail(path, f"unit {v!r}: {_CELSIUS_HINT}")
        if not isinstance(v, str) or v not in table[k]:
            _fail(path, f"unit {v!r} is not a {k} unit {tuple(table[k])}")
        out[k] = v
    return out


def _read_validity(raw: Any, known: Mapping[str, tuple[str, str]] = _VALIDITY_KEYS) -> dict[str, tuple[float, float]]:
    """Structural read, card units; unit conversion happens later (it needs the declared units)."""
    if not isinstance(raw, Mapping):
        _fail("validity", f"must be a mapping, got {type(raw).__name__}")
    out: dict[str, tuple[float, float]] = {}
    for k, v in raw.items():
        path = f"validity.{k}"
        if k not in known:
            _fail(path, f"unknown key (known: {tuple(known)})")
        if isinstance(v, (str, bytes)) or not hasattr(v, "__len__") or len(v) != 2:
            _fail(path, f"must be a [lo, hi] pair, got {v!r}")
        kind = known[k][0]
        sign = "any" if k == "stress" else "nonneg"
        lo, hi = (_number(f"{path}[{i}]", x, sign, kind) for i, x in enumerate(v))
        if not lo <= hi:
            _fail(path, f"need lo <= hi, got [{lo:g}, {hi:g}]")
        out[k] = (lo, hi)
    return out


def _box(ctx: _Ctx, ranges: Mapping[str, tuple[float, float]], keys: Mapping[str, tuple[str, str]]
         ) -> tuple[dict[str, tuple[float, float]], dict[str, list[float]]]:
    """The declared ranges in SI by box coordinate, and as declared."""
    box: dict[str, tuple[float, float]] = {}
    spec_validity: dict[str, list[float]] = {}
    for k, (lo, hi) in ranges.items():
        ukind, coord = keys[k]
        f = ctx.factor(ukind, f"validity.{k}")
        box[coord] = (lo * f, hi * f)
        spec_validity[k] = [lo, hi]
    return box, spec_validity


def _build(ctx: _Ctx, kind: str, entry: tuple[Callable[..., Any], tuple[str, ...], bool], raw: Any,
           ranges: Mapping[str, tuple[float, float]], keys: Mapping[str, tuple[str, str]]
           ) -> tuple[Any, dict[str, tuple[float, float]], dict[str, list[float]], _Block]:
    """The model of a card, its ranges (:func:`_box`) and the parameters as read; with the unit checks U1 and U2."""
    builder, required, needs_tdom = entry
    for k in required:
        if k not in ranges:
            _fail(f"validity.{k}", f"required by model {kind!r}")
    tdom = ranges.get("temperature")
    if needs_tdom:
        assert tdom is not None
        if not tdom[0] < tdom[1]:
            _fail("validity.temperature", f"model {kind!r} needs lo < hi, got [{tdom[0]:g}, {tdom[1]:g}] K")
    params = _Block(ctx, "parameters", raw)
    info = _Info()
    model = builder(params, tdom, info)
    params.done()
    for k in info.needs:
        if k not in ranges:
            _fail(f"validity.{k}", f"required by the {kind!r} parameters given (temperature-dependent law)")
    box, spec_validity = _box(ctx, ranges, keys)
    if "stress" in box:
        amp = max(abs(box["stress"][0]), abs(box["stress"][1]))
        if info.e_min is not None and amp > info.e_min:
            _fail("validity.stress", f"amplitude bound {amp:.6g} Pa exceeds the smallest Young modulus "
                                     f"{info.e_min:.6g} Pa of this card (strain > 100 %): a stress or modulus unit is "
                                     "probably mislabelled (check U1)")
        if amp > 0.0:
            lo_r, hi_r = STRENGTH_RATIO_BOUNDS
            for sname, s in info.strengths.items():
                if not lo_r <= s / amp <= hi_r:
                    _fail(f"parameters.{sname}", f"{s:.6g} Pa against the stress amplitude bound {amp:.6g} Pa of "
                                                f"validity.stress is a ratio {s / amp:.3g} outside "
                                                f"[{lo_r:g}, {hi_r:g}]: a stress unit is probably mislabelled "
                                                "(check U2)")
    return model, box, spec_validity, params


def _read_data(raw: Any, leaves: Mapping[str, tuple[float | None, float]], sources: Mapping[str, DataSource],
               calibrations: Mapping[str, CalibrationRecord]) -> dict[str, Datum]:
    """``data``: every number of ``parameters`` has to be covered, by its own path, a block above it or ``all``."""
    if not isinstance(raw, Mapping):
        _fail("data", f"must be a mapping of parameter paths, got {type(raw).__name__}")
    out: dict[str, Datum] = {}
    for path, v in raw.items():
        p = f"data.{path}"
        if path != "all" and not any(k == path or k.startswith(f"{path}.") for k in leaves):
            _fail(p, f"there is no such number in parameters (there are: {', '.join(leaves)})")
        value = leaves[path][0] if path in leaves else None
        x = read_datum(p, v, sources, calibrations, value)
        for what in ("std", "range"):
            if value is None and getattr(x, what) is not None:
                _fail(f"{p}.{what}", "belongs to a single number: make an entry for each")
        out[path] = x
    for k in leaves:
        if _closest(out, k) is None:
            _fail(f"data.{k}", "missing: every number has to say whether it is measured, from the literature, fitted, "
                               "assumed or synthetic")
    return out


def _check_stretch(ranges: Mapping[str, tuple[float, float]], model: Any) -> dict[str, EllipticityRange]:
    """Ellipticity of a finite-strain law along the standard deformations; refuses ranges of stretch and volume that
    contain a state in which it is lost."""
    found = ellipticity_range(model)
    lo, hi = ranges["stretch"]
    small, large = ranges.get("volume", (0.0, math.inf))
    for name, x in found.items():
        if x.lost_at is None:
            continue
        s = np.linalg.svd(DEFORMATIONS[name][0](x.lost_at), compute_uv=False)
        J = float(np.prod(s))
        if lo <= float(s[-1]) and float(s[0]) <= hi and small <= J <= large:
            _fail("validity.stretch", f"[{lo:g}, {hi:g}] contains a state without strong ellipticity: {name} at "
                                      f"{x.lost_at:.4g} (principal stretches {float(s[-1]):.4g} to {float(s[0]):.4g}, "
                                      f"volume {J:.4g}); give smaller ranges of stretch or volume")
    return found


def _plain(x: Any) -> Any:
    """A deep copy with dates as text, as a run file or a JSON record needs them."""
    if isinstance(x, Mapping):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    return x.isoformat() if isinstance(x, datetime.date) else copy.deepcopy(x)


def _load_2(card: Mapping[str, Any]) -> MaterialCard:
    for k in card:
        if k not in _TOP_KEYS_2:
            _fail(str(k), f"unknown key (a card of schema 2 has some of {_TOP_KEYS_2})")
    for k in ("name", "date", "validity"):
        if k not in card:
            _fail(k, "missing required key")
    if "model" not in card and "properties" not in card:
        _fail("model", "a card needs a model, properties, or both")
    for a, b in (("model", "units"), ("model", "parameters"), ("model", "data"), ("parameters", "model"),
                 ("data", "model")):
        if a in card and b not in card:
            _fail(b, f"missing required key (the card has {a})")
    name = card["name"]
    if not (isinstance(name, str) and name.strip()):
        _fail("name", f"must be a non-empty string, got {name!r}")
    units = _read_units(card.get("units", {}), _UNITS_2)
    ctx = _Ctx(name.strip(), units, _UNITS_2)
    sources, calibrations = read_sources(card.get("sources", {})), read_calibration(card.get("calibration", {}))
    comparisons = read_comparisons(card.get("validation", []), {k: c.data for k, c in calibrations.items()})
    written = read_record(card.get("record", {}))
    ranges = _read_validity(card["validity"], _VALIDITY_KEYS_2)
    spec = _plain(card)
    model, kind, data, leaves = None, "", {}, {}
    ellipticity: dict[str, EllipticityRange] = {}
    if "model" in card:
        kind = card["model"]
        models = {**_MODELS, **_MODELS_2}
        if kind not in models:
            _fail("model", f"{kind!r} is not a known model {MATERIAL_MODELS + MATERIAL_MODELS_2}")
        model, box, spec["validity"], params = _build(ctx, kind, models[kind], card["parameters"], ranges,
                                                      _VALIDITY_KEYS_2)
        spec["parameters"], spec["units"] = params.out, units
        leaves = {k.removeprefix("parameters."): v for k, v in ctx.leaves.items()}
        data = _read_data(card["data"], leaves, sources, calibrations)
        if "stretch" in ranges and getattr(model, "kinematics", "") == "finite" and not model.state_fields:
            ellipticity = _check_stretch(ranges, model)
    else:
        box, spec["validity"] = _box(ctx, ranges, _VALIDITY_KEYS_2)
    policy = "warn" if written["extrapolation"] == "warn" else "forbid"
    properties = read_properties(card.get("properties", {}), sources, calibrations, policy, name.strip())
    correlation = None
    if "correlation" in card:
        correlation = read_correlation(card["correlation"], data.get)
    out = MaterialCard(name.strip(), kind, model, {}, ValidityBox(box), units, spec, 2, data, sources, properties,
                       calibrations, comparisons, correlation, ellipticity, written, leaves)
    if comparisons and out.synthetic:
        _fail("validation", "a card with invented numbers cannot be compared with a test")
    out.provenance.update(source="; ".join(s.title for s in sources.values()) or NOT_RECORDED, synthetic=out.synthetic,
                          date=card_date(card["date"]))
    return out


def load_material_card(card: Mapping[str, Any]) -> MaterialCard:
    """Validate ``card`` (a plain dict, e.g. from ``yaml.safe_load``) and build its model; see the module notes.
    Raises ``ValueError`` with the dotted path of the first offending key."""
    if not isinstance(card, Mapping):
        _fail("card", f"must be a mapping, got {type(card).__name__}")
    if "schema" in card:
        if card["schema"] == 2 and not isinstance(card["schema"], bool):
            return _load_2(card)
        if card["schema"] != 1 or isinstance(card["schema"], bool):
            _fail("schema", f"must be 1 or 2, got {card['schema']!r}")
        card = {k: v for k, v in card.items() if k != "schema"}
    for k in _TOP_KEYS:
        if k not in card:
            _fail(k, "missing required key")
    for k in card:
        if k not in _TOP_KEYS:
            _fail(str(k), f"unknown key (a card has exactly {_TOP_KEYS})")
    name = card["name"]
    if not (isinstance(name, str) and name.strip()):
        _fail("name", f"must be a non-empty string, got {name!r}")
    kind = card["model"]
    if kind not in _MODELS:
        _fail("model", f"{kind!r} needs schema: 2" if kind in _MODELS_2 else f"{kind!r} is not a known model "
                                                                             f"{MATERIAL_MODELS}")
    units = _read_units(card["units"])
    ctx = _Ctx(name.strip(), units)
    prov_block, prov = _provenance(ctx, card["provenance"])
    ranges = _read_validity(card["validity"])
    model, box, spec_validity, params = _build(ctx, kind, _MODELS[kind], card["parameters"], ranges, _VALIDITY_KEYS)
    spec = {"name": name.strip(), "model": kind, "units": dict(units), "parameters": params.out,
            "provenance": prov_block.out, "validity": spec_validity}
    return MaterialCard(name.strip(), kind, model, dict(prov), ValidityBox(box), dict(units), copy.deepcopy(spec),
                        _leaves={k.removeprefix("parameters."): v for k, v in ctx.leaves.items()})
