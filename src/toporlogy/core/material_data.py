"""Engineering materials with traceable data: temperature laws and room-temperature allowables in SI units.

Every number carries its source, the place in the source and its statistical basis. Nothing is estimated or filled in:
a property that the sources read do not give is absent (:meth:`EngineeringMaterial.missing`), and the selection in
:mod:`toporlogy.core.material_selection` names the materials that it had to skip for that reason. Sources
(:data:`DATA_SOURCES`):

* NIST cryogenic material properties: published equations for thermal conductivity, specific heat, Young's modulus and
  thermal contraction, with the equation range and the curve-fit error. Pages read for 6061-T6, Ti-6Al-4V, 304, 316,
  Inconel 718, Invar, 3003-F and 5083-O. The other conductivity equations are NIST equations taken from the CMB-S4
  Cryogenic Material Properties compilation (BSD-3); the NIST pages of those materials were not read.
* MIL-HDBK-5J (2003): A-basis (99 % exceedance, 95 % confidence) and B-basis (90 %, 95 %) minimum strengths. The
  handbook was superseded by MMPDS, whose current values were not read. **Not for airworthiness substantiation**: use
  the current MMPDS and the procurement specification of the part.
* DOT/FAA/AR-03/57: Johnson-Cook strength and failure constants (used by :mod:`toporlogy.core.johnson_cook`).
* NASA aerospace structural metals data (NTRS 19720022814): typical physical properties of Ti-6Al-4V.

Laws are :class:`~toporlogy.core.properties.PropertyFunction` objects: kelvin, a validity interval, no extrapolation.
Log-polynomials: log10 y = Σ c_i (log10 T)^i; piecewise polynomials in the absolute temperature for E and for the
thermal contraction (L − L_293)/L_293, whose derivative is the expansion coefficient α referred to the length at 293 K.
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import Any

import numpy as np

from toporlogy.core.properties import PropertyFunction

__all__ = ["DataSource", "DATA_SOURCES", "PropertyValue", "VALUE_BASES", "LogPolynomial", "PiecewisePolynomial",
           "CopperConductivity", "EngineeringMaterial", "ENGINEERING_MATERIALS", "engineering_material",
           "PROPERTY_UNITS", "KSI", "LB_PER_IN3"]

KSI = 6894757.293168361                                             # Pa (1000 lbf/in^2)
LB_PER_IN3 = 0.45359237 / 0.0254 ** 3                               # kg/m^3
VALUE_BASES = ("A", "B", "typical", "minimum")                      # minimum: the statistical basis was not recorded

# SI units of every property key (parsed by configuration.units)
PROPERTY_UNITS: Mapping[str, str] = MappingProxyType({
    "E": "Pa", "Ec": "Pa", "G": "Pa", "nu": "1", "rho": "kg/m^3", "k": "W/m/K", "cp": "J/kg/K", "rho_cp": "J/m^3/K",
    "alpha": "1/K", "contraction": "1", "elongation": "1",
    **{f"{s}{b}": "Pa" for b in ("", "_B") for s in ("Ftu", "Fty", "Fcy", "Fsu", "Fbru_15", "Fbru_20", "Fbry_15",
                                                     "Fbry_20")}})


@dataclass(frozen=True)
class DataSource:
    """A source of material data: what it is, where it is, its licence and what was read of it."""

    title: str
    where: str
    licence: str
    read: str


DATA_SOURCES: Mapping[str, DataSource] = MappingProxyType({
    "NIST": DataSource("NIST Cryogenic Material Properties (cryogenic materials database)",
                       "https://trc.nist.gov/cryogenics/materials/materialproperties.htm",
                       "US government work", "material pages, December 2026"),
    "NIST/CMB-S4": DataSource("NIST conductivity equations in: CMB-S4 Cryogenic Material Properties, "
                              "tc_compilation_allfits_20261214.csv (Nachman et al., doi 10.1109/TASC.2026.3713084)",
                              "https://github.com/CMB-S4/Cryogenic_Material_Properties", "BSD-3-Clause",
                              "data file and fit code, December 2026; the NIST pages of these materials not read"),
    "MIL-HDBK-5J": DataSource("MIL-HDBK-5J, Metallic Materials and Elements for Aerospace Vehicle Structures, "
                              "31 January 2003 (superseded by MMPDS)", "US Department of Defense handbook",
                              "US government work, approved for public release", "the quoted tables, December 2026"),
    "NASA-DATA": DataSource("NASA data handbook on Ti-6Al-4V", "https://ntrs.nasa.gov/citations/19720022814",
                            "US government work", "the physical-property table, December 2026"),
    "FAA-AR-03/57": DataSource("Kay, G. (2003), Failure Modeling of Titanium 6Al-4V and Aluminum 2024-T3 With the "
                               "Johnson-Cook Material Model", "DOT/FAA/AR-03/57", "US government report",
                               "the report's constants tables, December 2026"),
})


@dataclass(frozen=True)
class PropertyValue:
    """One room-temperature number in SI units: ``basis`` A | B | typical, ``source`` a key of DATA_SOURCES, ``where``
    the table or page, ``given`` the number as printed in the source."""

    value: float
    basis: str
    source: str
    where: str
    given: str = ""


# ------------------------------------------------------------------------------------------------ laws
class _Fit(PropertyFunction):
    """Shared base: a smooth fit with an integral by Gauss-Legendre quadrature in log T (relative error below 1e-10
    for the fits of this module, test MD2)."""

    smoothness = "C-infinity"
    _x, _w = np.polynomial.legendre.leggauss(16)

    def _breaks(self) -> tuple[float, ...]:
        return ()

    def _one_integral(self, a: float, b: float) -> float:
        if a == b:
            return 0.0
        if a > b:
            return -self._one_integral(b, a)
        cuts = [a, *(t for t in self._breaks() if a < t < b), b]
        total = 0.0
        for lo, hi in zip(cuts[:-1], cuts[1:], strict=True):
            n = max(1, math.ceil(math.log(hi / lo) / 0.25))                    # panels of ratio <= e^0.25
            s = np.linspace(math.log(lo), math.log(hi), n + 1)
            half = 0.5 * np.diff(s)
            t = np.exp(0.5 * (s[:-1] + s[1:])[:, None] + half[:, None] * self._x)
            total += float((half[:, None] * self._w * t * self._piece_value(t, 0.5 * (lo + hi))).sum())
        return total

    def _piece_value(self, T: np.ndarray, at: float) -> np.ndarray:
        """The law evaluated with the piece that is valid at temperature ``at`` (single-piece laws ignore ``at``)."""
        return self._value(T)

    def _integral(self, T0: np.ndarray, T1: np.ndarray) -> np.ndarray:
        a, b = np.broadcast_arrays(T0, T1)
        return np.array([self._one_integral(float(x), float(y))
                         for x, y in zip(a.ravel(), b.ravel(), strict=True)]).reshape(a.shape)


class LogPolynomial(_Fit):
    """y(T) = 10^(Σ_i c_i (log10 T)^i), the form of the NIST conductivity and specific-heat equations (c_0 first).
    ``fit_error``: the curve-fit error stated by the source, relative to the data (documented, not used)."""

    def __init__(self, coefficients: Sequence[float], domain: tuple[float, float], units: str, source: str,
                 fit_error: float | None = None) -> None:
        super().__init__(units, source, domain, "error", True, "K")
        c = np.asarray(coefficients, float)
        if c.ndim != 1 or not c.size or not np.all(np.isfinite(c)):
            raise ValueError("LogPolynomial: coefficients must be a non-empty finite 1-D sequence")
        if self.domain[0] <= 0 or not math.isfinite(self.domain[1]):
            raise ValueError("LogPolynomial: a finite validity interval above 0 K is required")
        self.coefficients, self.fit_error = c, fit_error
        self._p = np.polynomial.Polynomial(c)
        self._dp = self._p.deriv() if c.size > 1 else np.polynomial.Polynomial([0.0])

    def _value(self, T: np.ndarray) -> np.ndarray:
        return 10.0 ** self._p(np.log10(T))

    def _derivative(self, T: np.ndarray) -> np.ndarray:
        x = np.log10(T)
        return 10.0 ** self._p(x) * self._dp(x) / T              # d(10^p)/dT = 10^p ln10 p'(x) / (T ln10)


class PiecewisePolynomial(_Fit):
    """y(T) = scale Σ_k c_k T^k on consecutive temperature pieces ``[(T_hi, (c_0, c_1, ...)), ...]`` starting at
    ``T_lo``; a temperature on a border belongs to the lower piece. The pieces of a published fit do not join exactly:
    :attr:`jumps` lists the steps, and the derivative is not defined there (:meth:`nonsmooth`)."""

    smoothness = "C-infinity inside each piece, a small step at the borders"

    def __init__(self, T_lo: float, pieces: Sequence[tuple[float, Sequence[float]]], units: str, source: str,
                 scale: float = 1.0, positive: bool = False, fit_error: float | None = None) -> None:
        his = [float(h) for h, _ in pieces]
        if not pieces or not all(a < b for a, b in zip([T_lo, *his], his, strict=False)):
            raise ValueError("PiecewisePolynomial: pieces need increasing upper temperatures above T_lo")
        super().__init__(units, source, (float(T_lo), his[-1]), "error", positive, "K")
        self.borders, self.scale, self.fit_error = np.asarray(his[:-1]), float(scale), fit_error
        self._p = [np.polynomial.Polynomial(np.asarray(c, float)) for _, c in pieces]
        self._dp = [p.deriv() if len(p.coef) > 1 else np.polynomial.Polynomial([0.0]) for p in self._p]
        self.jumps = tuple(self.scale * float(b(t) - a(t)) for t, a, b in zip(self.borders, self._p[:-1], self._p[1:],
                                                                              strict=True))
        if positive:
            self._require_positive(float(self._value(np.linspace(*self.domain, 2001)).min()), "PiecewisePolynomial")

    def _pick(self, polys: list[Any], T: np.ndarray) -> np.ndarray:
        i = np.searchsorted(self.borders, T, side="left")
        out = np.empty(T.shape)
        for j, p in enumerate(polys):
            at = i == j
            out[at] = p(T[at])
        return self.scale * out

    def _value(self, T: np.ndarray) -> np.ndarray:
        return self._pick(self._p, np.atleast_1d(T)).reshape(np.shape(T))

    def _derivative(self, T: np.ndarray) -> np.ndarray:
        return self._pick(self._dp, np.atleast_1d(T)).reshape(np.shape(T))

    def nonsmooth(self, T: Any) -> Any:
        a = self._prep(T)
        return np.isin(a, self.borders)[()] if a.ndim == 0 else np.isin(a, self.borders)

    def _breaks(self) -> tuple[float, ...]:
        return tuple(self.borders)

    def _piece_value(self, T: np.ndarray, at: float) -> np.ndarray:
        return self.scale * self._p[int(np.searchsorted(self.borders, at, side="left"))](T)


class CopperConductivity(_Fit):
    """Thermal conductivity of OFHC copper as a function of the residual resistance ratio (NIST equation with the
    correction term W_c, constants and code of the CMB-S4 compilation): k = 1/(W_0 + W_i + W_i0),
    W_0 = P0/((RRR − 1) T), W_i = P1 T^P2 / (1 + P1 P3 T^(P2+P4) exp(−(P5/T)^P6)) + W_c,
    W_i0 = P7 (RRR − 1)^P8 W_i W_0/(W_i + W_0). RRR 10 … 6000 are the measured samples of the compilation."""

    P = (0.631, 1.754e-08, 2.763, 1102.0, -0.165, 70.0, 1.765, 0.2351, 0.1661)
    WC = ((-0.00012, 420.0, 470.0, 0.7), (-0.00016, 73.0, 87.0, 0.45), (-1e-05, 18.0, 21.0, 0.5))

    def __init__(self, rrr: float) -> None:
        super().__init__("W/m/K", "NIST/CMB-S4: Cu_OFHC_NIST", (0.2, 1250.0), "error", True, "K")
        if not 10.0 <= rrr <= 6000.0:
            raise ValueError(f"RRR must be in [10, 6000] (the samples of the compilation), got {rrr}")
        self.rrr = float(rrr)

    def _parts(self, T: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """W_0, W_i and their derivatives."""
        p = self.P
        w0 = p[0] / ((self.rrr - 1.0) * T)
        q = p[1] * T ** p[2]
        e = np.exp(-(p[5] / T) ** p[6])
        r = p[1] * p[3] * T ** (p[2] + p[4]) * e
        dq = p[2] * q / T
        dr = r * ((p[2] + p[4]) / T + p[6] * (p[5] / T) ** p[6] / T)
        wi, dwi = q / (1.0 + r), dq / (1.0 + r) - q * dr / (1.0 + r) ** 2
        for a, t1, t2, s in self.WC:
            g = np.exp(-(np.log(T / t2) / s) ** 2)
            wi = wi + a * np.log(T / t1) * g
            dwi = dwi + a * g / T * (1.0 - 2.0 * np.log(T / t1) * np.log(T / t2) / s ** 2)
        return w0, wi, -w0 / T, dwi

    def _value(self, T: np.ndarray) -> np.ndarray:
        w0, wi, _, _ = self._parts(np.asarray(T, float))
        c = self.P[7] * (self.rrr - 1.0) ** self.P[8]
        return 1.0 / (w0 + wi + c * wi * w0 / (wi + w0))

    def _derivative(self, T: np.ndarray) -> np.ndarray:
        w0, wi, d0, di = self._parts(np.asarray(T, float))
        c, s = self.P[7] * (self.rrr - 1.0) ** self.P[8], w0 + wi
        dw = d0 + di + c * (di * w0 ** 2 + d0 * wi ** 2) / s ** 2
        return -dw * self._value(T) ** 2


# ------------------------------------------------------------------------------------------------ records
@dataclass(frozen=True)
class EngineeringMaterial:
    """A material with room-temperature ``values`` (:class:`PropertyValue`, SI) and temperature ``laws`` (SI).

    Keys: E, Ec, G, nu, rho; k, cp, rho_cp, alpha, contraction ((L − L_293)/L_293); Ftu, Fty, Fcy, Fsu (ultimate /
    yield in tension, compressive yield, ultimate shear), Fbru_15 / _20 and Fbry_15 / _20 (bearing at e/D = 1.5, 2.0),
    each the A-basis minimum over the grain directions given, ``_B`` the B-basis; elongation. :meth:`at` evaluates a
    law at a temperature or returns the room-temperature value when no temperature is asked."""

    id: str
    name: str
    condition: str
    values: Mapping[str, PropertyValue] = field(default_factory=dict)
    laws: Mapping[str, PropertyFunction] = field(default_factory=dict)
    note: str = ""

    def __post_init__(self) -> None:
        for k, v in self.values.items():
            if k not in PROPERTY_UNITS:
                raise ValueError(f"{self.id}: unknown property {k!r} (known: {', '.join(PROPERTY_UNITS)})")
            if v.basis not in VALUE_BASES or v.source not in DATA_SOURCES or not v.where:
                raise ValueError(f"{self.id}.{k}: basis one of {VALUE_BASES}, a known source and its place are "
                                 "required")
            if not math.isfinite(v.value):
                raise ValueError(f"{self.id}.{k}: not finite")
        for k, law in self.laws.items():
            if k not in PROPERTY_UNITS or k in ("alpha", "rho_cp"):
                raise ValueError(f"{self.id}: unknown law {k!r} (alpha follows from contraction, rho_cp from rho, cp)")
            if law.source.split(":")[0] not in DATA_SOURCES:
                raise ValueError(f"{self.id}.{k}: the law's source must start with a key of DATA_SOURCES")

    def properties(self) -> tuple[str, ...]:
        """Property keys that this record can give, in the order of PROPERTY_UNITS."""
        have = {*self.values, *self.laws} | ({"alpha"} if "contraction" in self.laws else set())
        have |= {"rho_cp"} if {"rho", "cp"} <= have else set()
        return tuple(k for k in PROPERTY_UNITS if k in have)

    def missing(self, keys: Sequence[str]) -> tuple[str, ...]:
        have = self.properties()
        return tuple(k for k in keys if k not in have)

    def at(self, key: str, T: float | None = None) -> float:
        """Value of a property in SI units: at temperature ``T`` (K) from its law, or without ``T`` the room-temperature
        value of the record, else the law at 293 K. A room-temperature strength is never returned for another ``T``."""
        if key not in PROPERTY_UNITS:
            raise KeyError(f"{self.id}: unknown property {key!r} (known: {', '.join(PROPERTY_UNITS)})")
        if key not in self.properties():
            raise KeyError(f"{self.id} has no {key} in the sources read (has {', '.join(self.properties())})")
        if key == "rho_cp":                                       # the density at room temperature times cp
            return self.values["rho"].value * self.at("cp", T)
        if T is None:
            if key in self.values:
                return self.values[key].value
            T = 293.0
        elif key not in self.laws and not (key == "alpha" and "contraction" in self.laws):
            raise ValueError(f"{self.id}.{key} is a room-temperature value; the sources read give no temperature law")
        if key == "alpha":
            return float(self.laws["contraction"].derivative(T))
        return float(self.laws[key].value(T))

    def source_of(self, key: str, T: float | None = None) -> str:
        """Source and place of what :meth:`at` returns."""
        if key == "rho_cp":
            return f"rho: {self.source_of('rho')}; cp: {self.source_of('cp', T)}"
        if T is None and key in self.values:
            v = self.values[key]
            return f"{v.source}, {v.where} ({v.basis}-basis)" if v.basis in "AB" else f"{v.source}, {v.where} (typical)"
        return self.laws["contraction" if key == "alpha" else key].source


# ------------------------------------------------------------------------------------------------ data
def _k(c: Sequence[float], lo: float, hi: float, err: float | None = None, src: str = "NIST") -> LogPolynomial:
    return LogPolynomial(c, (lo, hi), "W/m/K", f"{src}: thermal conductivity equation", err)


def _cp(c: Sequence[float], lo: float, hi: float, err: float) -> LogPolynomial:
    return LogPolynomial(c, (lo, hi), "J/kg/K", "NIST: specific heat equation", err)


def _e(lo: float, pieces: Sequence[tuple[float, Sequence[float]]], err: float) -> PiecewisePolynomial:
    return PiecewisePolynomial(lo, pieces, "Pa", "NIST: Young's modulus equation", 1e9, True, err)


def _dl(c: Sequence[float], t_low: float, f: float, err: float, hi: float = 300.0) -> PiecewisePolynomial:
    return PiecewisePolynomial(4.0, [(t_low, (f,)), (hi, c)], "1", "NIST: linear expansion equation", 1e-5, False, err)


_TYPICAL = {"E": ("10^3 ksi", 1e3 * KSI), "Ec": ("10^3 ksi", 1e3 * KSI), "G": ("10^3 ksi", 1e3 * KSI), "nu": ("", 1.0),
            "rho": ("lb/in^3", LB_PER_IN3)}


def _mil(where: str, elastic: Mapping[str, float], elongation: float, **ksi: tuple[float, float]
         ) -> dict[str, PropertyValue]:
    """MIL-HDBK-5J values: ``elastic`` typical (moduli in 10^3 ksi, density in lb/in^3), ``elongation`` in per cent,
    strengths as (A-basis, B-basis) in ksi."""
    out = {k: PropertyValue(v * _TYPICAL[k][1], "typical", "MIL-HDBK-5J", where, f"{v:g} {_TYPICAL[k][0]}".strip())
           for k, v in elastic.items()}
    for key, (a, b) in ksi.items():
        out[key] = PropertyValue(a * KSI, "A", "MIL-HDBK-5J", where, f"{a:g} ksi")
        out[f"{key}_B"] = PropertyValue(b * KSI, "B", "MIL-HDBK-5J", where, f"{b:g} ksi")
    out["elongation"] = PropertyValue(elongation / 100.0, "minimum", "MIL-HDBK-5J", where, f"{elongation:g} %")
    return out


_AL_CP = (46.6467, -314.292, 866.662, -1298.3, 1162.27, -637.795, 210.351, -38.3094, 2.96344)
_AL_DL = (-412.77, -0.30389, 8.7696e-3, -9.9821e-6, 0.0)
_SS_K = (-1.4087, 1.3982, 0.2543, -0.6260, 0.2334, 0.4256, -0.4658, 0.1650, -0.0199)
_SS_DL = (-295.54, -0.39811, 9.2683e-3, -2.0261e-5, 1.7127e-8)
_TI_K = (-5107.8774, 19240.422, -30789.064, 27134.756, -14226.379, 4438.2154, -763.07767, 55.796592, 0.0)
_TI_DL = (-171.1, -0.2140, 4.807e-3, -7.111e-6, 0.0)
_NIST_CMB = "NIST/CMB-S4"


def _ti(where: str, elongation: float, **strength: tuple[float, float]) -> dict[str, PropertyValue]:
    out = _mil(where, {"E": 16.0, "Ec": 16.4, "G": 6.2, "nu": 0.31, "rho": 0.160}, elongation, **strength)
    out["cp"] = PropertyValue(135.0 * 4.184, "typical", "NASA-DATA", "physical properties", "0.135 cal/(g C)")
    return out


_TI_LAWS: dict[str, PropertyFunction] = {"k": _k(_TI_K, 20.0, 300.0, 0.02),
                                         "contraction": _dl(_TI_DL, 24.0, -173.61, 0.015)}

_MATERIALS: tuple[EngineeringMaterial, ...] = (
    EngineeringMaterial(
        "al_6061_t6", "Aluminium 6061-T6", "T6 / T62 sheet, 0.010-0.249 in (strengths); T6 (temperature laws)",
        _mil("Table 3.6.2.0(b1), p. 3-264", {"E": 9.9, "Ec": 10.1, "G": 3.8, "nu": 0.33, "rho": 0.098}, 8.0,
             Ftu=(42.0, 43.0), Fty=(35.0, 37.0), Fcy=(35.0, 37.0), Fsu=(27.0, 28.0), Fbru_15=(67.0, 69.0),
             Fbru_20=(88.0, 90.0), Fbry_15=(50.0, 53.0), Fbry_20=(58.0, 61.0)),
        {"k": _k((0.07918, 1.0957, -0.07277, 0.08084, 0.02803, -0.09464, 0.04179, -0.00571, 0.0), 1.0, 300.0, 0.005),
         "cp": _cp(_AL_CP, 4.0, 300.0, 0.05),
         "E": _e(2.0, [(295.0, (77.71221, 1.030646e-2, -2.924100e-4, 8.993600e-7, -1.070900e-9))], 0.01),
         "contraction": _dl(_AL_DL, 18.0, -415.45, 0.04)},
        "Fty: the lower of L (36 / 38 ksi) and LT (35 / 37); Fcy the lower of L (35 / 37) and LT (36 / 38). "
        "Conductivity data 4-300 K. The NIST modulus is about 3 % above the handbook's."),
    EngineeringMaterial(
        "ti_6al_4v_annealed", "Titanium Ti-6Al-4V, annealed plate", "annealed plate, 0.1875-2.000 in",
        _ti("Table 5.4.1.0(b), PDF p. 945", 10.0, Ftu=(130.0, 135.0), Fty=(120.0, 125.0), Fcy=(124.0, 129.0),
            Fsu=(79.0, 84.0), Fbru_15=(206.0, 214.0), Fbru_20=(260.0, 276.0), Fbry_15=(164.0, 179.0),
            Fbry_20=(194.0, 212.0)), _TI_LAWS,
        "Conductivity data 23-300 K. cp from 0.135 cal/(g C). NASA's typical conductivity (0.012 cal/(cm s C)) is "
        "5.0 W/(m K), below the NIST equation at 293 K: the two sources disagree."),
    EngineeringMaterial(
        "ti_6al_4v_annealed_sheet", "Titanium Ti-6Al-4V, annealed sheet", "annealed sheet, up to 0.1875 in",
        _ti("Table 5.4.1.0(b), PDF p. 945", 8.0, Ftu=(134.0, 139.0), Fty=(126.0, 131.0), Fcy=(133.0, 138.0),
            Fsu=(87.0, 90.0), Fbru_15=(213.0, 221.0), Fbru_20=(272.0, 283.0), Fbry_15=(171.0, 178.0),
            Fbry_20=(208.0, 217.0)), _TI_LAWS, "Laws as for ti_6al_4v_annealed."),
    EngineeringMaterial(
        "ss_304", "Stainless steel 304", "condition not stated by NIST", {},
        {"k": _k(_SS_K, 1.0, 300.0, 0.02),
         "cp": _cp((22.0061, -127.5528, 303.647, -381.0098, 274.0328, -112.9212, 24.7593, -2.239153, 0.0), 4.0, 300.0,
                   0.05),
         "E": _e(5.0, [(57.0, (209.8145, 0.1217019, -1.146999e-2, 3.605430e-4, -3.017900e-6)),
                       (293.0, (210.0593, 0.1534883, -1.617390e-3, 5.117060e-6, -6.154600e-9))], 0.01),
         "contraction": _dl(_SS_DL, 23.0, -300.04, 0.05)}, "304L has the same conductivity equation."),
    EngineeringMaterial(
        "ss_316", "Stainless steel 316", "condition not stated by NIST", {},
        {"k": _k(_SS_K, 1.0, 300.0, 0.02),
         "E": _e(8.0, [(50.0, (208.4729, -0.1358965, 8.368629e-3, -1.381700e-4, 6.831930e-7)),
                       (294.0, (207.9488, 7.394241e-2, -9.627200e-4, 2.845560e-6, -3.240800e-9))], 0.01),
         "contraction": _dl(_SS_DL, 23.0, -300.04, 0.05)}, "NIST uses the 304 equations for k and expansion."),
    EngineeringMaterial(
        "inconel_718", "Inconel 718", "condition not stated by NIST", {},
        {"k": _k((-8.28921, 39.4470, -83.4353, 98.1690, -67.2088, 26.7082, -5.7205, 0.51115, 0.0), 4.0, 300.0, 0.02),
         "contraction": _dl((-236.8, -0.2120, 5.497e-3, -6.882e-6, 0.0), 20.0, -238.87, 0.011)},
        "Conductivity data 6-275 K."),
    EngineeringMaterial(
        "invar_36", "Invar, Fe-36Ni", "condition not stated by NIST", {},
        {"k": _k((-2.7064, 8.5191, -15.923, 18.276, -11.9116, 4.40318, -0.86018, 0.068508, 0.0), 4.0, 300.0, 0.02,
                 _NIST_CMB),
         "E": _e(3.0, [(298.0, (141.565, 2.54435e-2, -1.00842e-3, 6.72797e-6, -1.08230e-8))], 0.01),
         "contraction": _dl((-52.65, 0.1009, 8.395e-4, -1.973e-6, 8.794e-11), 80.0, -40.0, 0.05)},
        "Conductivity: compilation; its first constant was checked against the NIST page."),
    EngineeringMaterial(
        "al_3003_f", "Aluminium 3003-F", "F", {},
        {"k": _k((0.63736, -1.1437, 7.4624, -12.6905, 11.9165, -6.18721, 1.63939, -0.172667, 0.0), 1.0, 300.0),
         "cp": _cp(_AL_CP, 4.0, 300.0, 0.05), "contraction": _dl(_AL_DL, 18.0, -415.45, 0.04)},
        "NIST uses the 6061-T6 equations for specific heat and expansion."),
    EngineeringMaterial(
        "al_5083_o", "Aluminium 5083-O", "O", {},
        {"k": _k((-0.90933, 5.751, -11.112, 13.612, -9.3977, 3.6873, -0.77295, 0.067336, 0.0), 1.0, 300.0),
         "cp": _cp(_AL_CP, 4.0, 300.0, 0.05)}, "NIST uses the 6061-T6 equation for specific heat."),
    *(EngineeringMaterial(i, n, "not stated", {}, {"k": _k(c, lo, hi, None, _NIST_CMB)}, "Thermal conductivity only.")
      for i, n, lo, hi, c in (
        ("al_1100", "Aluminium 1100", 4.0, 300.0,
         (23.3917, -148.573, 422.192, -653.666, 607.04, -346.152, 118.428, -22.2781, 1.77019)),
        ("al_6063_t5", "Aluminium 6063-T5", 4.0, 296.0,
         (22.4014, -141.134, 394.955, -601.154, 547.832, -305.997, 102.387, -18.8102, 1.45769)),
        ("be_cu", "Beryllium copper", 2.0, 80.0,
         (-0.50015, 1.9319, -1.6954, 0.71218, 1.2788, -1.6145, 0.68722, -0.10501, 0.0)),
        ("molybdenum", "Molybdenum", 2.0, 373.0,
         (10.7826, -72.1307, 228.574, -384.504, 381.438, -228.838, 81.2666, -15.691, 1.26814)),
        ("lead", "Lead", 4.0, 296.0,
         (38.9635, -221.405, 597.566, -900.938, 816.405, -455.083, 152.94, -28.4512, 2.25162)),
        ("platinum", "Platinum", 3.0, 298.0,
         (-7.3345, 80.855, -268.441, 481.629, -503.89, 314.813, -115.699, 23.0957, -1.93362)),
        ("ti_15v_3cr_3sn_3al", "Titanium Ti-15V-3Cr-3Sn-3Al", 1.4, 300.0,
         (-2.39879, 8.97074, -29.1929, 54.8714, -59.6714, 38.8932, -14.9418, 3.11162, -0.270453)),
        ("ni_steel_2_25", "Nickel steel, 2.25 % Ni", 4.0, 300.0,
         (-3.5785, 20.804, -55.826, 87.812, -83.5016, 49.08, -17.4348, 3.4277, -0.28622)),
        ("ni_steel_3_25", "Nickel steel, 3.25 % Ni", 4.0, 300.0,
         (0.89481, -8.1998, 22.096, -27.645, 19.7524, -8.1113, 1.77866, -0.16172, 0.0)),
        ("ni_steel_5", "Nickel steel, 5 % Ni", 4.0, 300.0,
         (-0.57245, -0.33593, 3.9379, -5.4589, 4.2337, -1.8653, 0.43223, -0.041207, 0.0)),
        ("ni_steel_9", "Nickel steel, 9 % Ni", 4.0, 300.0,
         (-0.0712785, -3.48735, 10.6547, -12.9153, 8.89066, -3.51482, 0.743643, -0.0657884, 0.0)),
        ("g10_cr_normal", "Glass-epoxy G-10 CR, normal direction", 4.0, 300.0,
         (-4.1236, 13.788, -26.068, 26.272, -14.663, 4.4954, -0.6905, 0.0397, 0.0)),
        ("g10_cr_warp", "Glass-epoxy G-10 CR, warp direction", 4.0, 300.0,
         (-2.64827, 8.80228, -24.8998, 41.1625, -39.8754, 23.1778, -7.95635, 1.48806, -0.11701)),
        ("nylon", "Nylon (polyamide)", 4.0, 300.0,
         (-2.6135, 2.3239, -4.7586, 7.1602, -4.9155, 1.6324, -0.2507, 0.0131, 0.0)),
        ("pet", "PET film (Mylar)", 1.0, 83.0,
         (-1.37737, -3.40668, 20.5842, -53.1244, 73.2476, -57.6546, 26.1192, -6.3479, 0.640331)),
        ("ps_foam_2", "Polystyrene foam, 2.0 lb/ft^3", 33.0, 300.0,
         (-1145.45, 4086.02, -6234.29, 5260.11, -2649.91, 797.037, -132.524, 9.3968, 0.0)))),
    *(EngineeringMaterial(f"cu_ofhc_rrr{r}", f"Copper OFHC, RRR {r}", f"residual resistance ratio {r}", {},
                          {"k": CopperConductivity(r)}, "Thermal conductivity only; other RRR: CopperConductivity.")
      for r in (50, 100, 300)),
)
ENGINEERING_MATERIALS: Mapping[str, EngineeringMaterial] = MappingProxyType({m.id: m for m in _MATERIALS})


def engineering_material(name: str) -> EngineeringMaterial:
    """The record with this id (case-insensitive, "-" and " " as "_"); an unknown id names the closest ones."""
    import difflib
    key = str(name).strip().lower().replace("-", "_").replace(" ", "_")
    if key in ENGINEERING_MATERIALS:
        return ENGINEERING_MATERIALS[key]
    near = difflib.get_close_matches(key, list(ENGINEERING_MATERIALS), n=3, cutoff=0.4)
    raise KeyError(f'no engineering material "{name}"' + (f"; did you mean {', '.join(near)}?" if near else "")
                   + f" (ids: {', '.join(ENGINEERING_MATERIALS)})")
