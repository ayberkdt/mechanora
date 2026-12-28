"""Thermal design relations that set the boundary conditions of a heat problem: radiation between surfaces, fins,
convection correlations, contact conductance and melting.

All formulas are textbook relations written **from memory** (Incropera et al.; Howell et al.; Yovanovich); none was
looked up here. The tests check each against an independent calculation where one exists (a double contour integral, a
similarity solution, a finite-difference solution, an asymptote); a correlation that is only an empirical fit says so
and refuses arguments outside its range. No fluid property is stored: give k, ν and Pr of your fluid at the film
temperature.

Units: any consistent set; temperatures absolute where radiation is involved.
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfcx, i0e, i1e, k0e, k1e

from toporlogy.references import cite

__all__ = ["STEFAN_BOLTZMANN", "view_factor_parallel_rectangles", "view_factor_perpendicular_rectangles",
           "view_factor_coaxial_disks", "view_factor_polygons", "Enclosure", "fin_efficiency", "annular_fin_efficiency",
           "fin_array_resistance", "CORRELATIONS", "nusselt", "parallel_plate_nusselt", "optimal_plate_spacing",
           "contact_conductance", "stefan_front"]


STEFAN_BOLTZMANN = 5.670374419e-8            # W/(m² K⁴), CODATA 2018 (exact in the revised SI, rounded here)


# ------------------------------------------------------------------------------------------- view factors
@cite("howell_2010", note="equal directly opposed rectangles; from memory, checked by a contour integral")
def view_factor_parallel_rectangles(a: float, b: float, gap: float) -> float:
    """Two equal, parallel, directly opposed a × b rectangles."""
    if min(a, b, gap) <= 0:
        raise ValueError("a, b and gap must be positive")
    X, Y = a / gap, b / gap
    p, q = math.sqrt(1 + X * X), math.sqrt(1 + Y * Y)
    s = 0.5 * math.log((p * q) ** 2 / (1 + X * X + Y * Y))
    s += X * q * math.atan(X / q) + Y * p * math.atan(Y / p) - X * math.atan(X) - Y * math.atan(Y)
    return 2.0 * s / (math.pi * X * Y)


@cite("howell_2010", note="rectangles at a right angle with a common edge; from memory, checked by a contour integral")
def view_factor_perpendicular_rectangles(edge: float, width: float, height: float) -> float:
    """From a rectangle ``edge`` × ``width`` to one of ``edge`` × ``height`` at a right angle, sharing ``edge``."""
    if min(edge, width, height) <= 0:
        raise ValueError("edge, width and height must be positive")
    W, H = width / edge, height / edge
    w, h = W * W, H * H
    r = math.sqrt(w + h)
    s = W * math.atan(1 / W) + H * math.atan(1 / H) - r * math.atan(1 / r)
    s += 0.25 * (math.log((1 + w) * (1 + h) / (1 + w + h)) + w * math.log(w * (1 + w + h) / ((1 + w) * (w + h)))
                 + h * math.log(h * (1 + h + w) / ((1 + h) * (h + w))))
    return s / (math.pi * W)


@cite("howell_2010", note="coaxial parallel disks; from memory, checked by a contour integral of polygons")
def view_factor_coaxial_disks(r1: float, r2: float, gap: float) -> float:
    """From a disk of radius r1 to a coaxial parallel disk of radius r2."""
    if min(r1, r2, gap) <= 0:
        raise ValueError("r1, r2 and gap must be positive")
    s = 1.0 + (gap * gap + r2 * r2) / (r1 * r1)
    c = (r2 / r1) ** 2
    return 2.0 * c / (s + math.sqrt(s * s - 4.0 * c))


def _log_integral(p: np.ndarray, q0: np.ndarray, q1: np.ndarray) -> np.ndarray:
    """∫ ln|p − q| dl over the segment q0 → q1, closed form, for points p (n, 3)."""
    L = float(np.linalg.norm(q1 - q0))
    u = (q1 - q0) / L
    t0 = (p - q0) @ u
    d = np.linalg.norm(p - q0 - t0[:, None] * u, axis=1)

    def g(t: np.ndarray) -> np.ndarray:
        r2 = t * t + d * d
        safe = np.where(r2 > 0, r2, 1.0)
        return np.asarray(0.5 * t * np.log(safe) - t + d * np.arctan2(t, np.where(d > 0, d, 1.0)) * (d > 0))
    return np.asarray(g(L - t0) - g(-t0))


def view_factor_polygons(first: Any, second: Any, order: int = 48) -> float:
    """View factor from one plane polygon to another, vertices (n, 3) counter-clockwise seen from the radiating side.

    A₁ F₁₂ = (1/2π) ∮∮ ln r dl₁·dl₂ (Stokes' theorem), the inner integral in closed form. The surfaces must see each
    other completely: nothing in between, neither one cut by the plane of the other."""
    P, Q = np.asarray(first, float), np.asarray(second, float)
    if P.ndim != 2 or Q.ndim != 2 or P.shape[1] != 3 or Q.shape[1] != 3 or min(len(P), len(Q)) < 3:
        raise ValueError("polygons: arrays (n >= 3, 3) of vertices")

    def area(V: np.ndarray) -> np.ndarray:
        return np.asarray(0.5 * np.cross(V, np.roll(V, -1, axis=0)).sum(axis=0))
    n1, n2 = area(P), area(Q)
    tol = 1e-9 * max(float(np.ptp(P, axis=0).max()), float(np.ptp(Q, axis=0).max()))
    for V, W, n, what in ((Q, P, n1, "second"), (P, Q, n2, "first")):
        if np.min((V - W[0]) @ (n / np.linalg.norm(n))) < -tol:
            raise ValueError(f"the {what} polygon lies (partly) behind the other one: check the vertex order or cut it")
    x, w = np.polynomial.legendre.leggauss(order)
    s = 0.5 * (x + 1)
    t, wt = s * s * (3 - 2 * s), 0.5 * w * 6 * s * (1 - s)              # points gathered at the ends (corner contact)
    total = 0.0
    for i in range(len(P)):
        a, b = P[i], P[(i + 1) % len(P)]
        pts, la = a + t[:, None] * (b - a), float(np.linalg.norm(b - a))
        for j in range(len(Q)):
            c, d = Q[j], Q[(j + 1) % len(Q)]
            dot = float((b - a) @ (d - c)) / (la * float(np.linalg.norm(d - c)))
            if abs(dot) > 1e-14:
                total += dot * la * float(wt @ _log_integral(pts, c, d))
    return total / (2.0 * math.pi * float(np.linalg.norm(n1)))


# ------------------------------------------------------------------------------------------- enclosure
@dataclass(frozen=True)
class Enclosure:
    """Grey diffuse surfaces that see only each other: areas, emissivities and the view-factor matrix F_ij (rows add up
    to 1; add deep space as a surface with ε = 1)."""

    areas: np.ndarray
    emissivity: np.ndarray
    view: np.ndarray
    stefan_boltzmann: float = STEFAN_BOLTZMANN

    def __post_init__(self) -> None:
        A, e, F = (np.asarray(v, float) for v in (self.areas, self.emissivity, self.view))
        n = A.size
        if A.ndim != 1 or e.shape != (n,) or F.shape != (n, n) or np.any(A <= 0) or np.any(e <= 0) or np.any(e > 1):
            raise ValueError("enclosure: areas > 0 (n,), 0 < emissivity <= 1 (n,), view factors (n, n)")
        if np.any(F < -1e-12) or np.abs(F.sum(axis=1) - 1).max() > 1e-6:
            raise ValueError(f"view factors must be >= 0 with rows that add up to 1, got {F.sum(axis=1)}")
        M = A[:, None] * F
        if np.abs(M - M.T).max() > 1e-6 * M.max():
            raise ValueError("view factors are not reciprocal: A_i F_ij = A_j F_ji")
        for k, v in (("areas", A), ("emissivity", e), ("view", F)):
            object.__setattr__(self, k, v)

    def solve(self, temperature: Sequence[float | None], heat: Sequence[float | None]) -> tuple[np.ndarray, np.ndarray]:
        """(T, Q): every surface has either a temperature or a net heat (positive = the surface gives heat to the
        enclosure); the other one is found. At least one temperature is needed."""
        A, e, F, s = self.areas, self.emissivity, self.view, self.stefan_boltzmann
        n = A.size
        if len(temperature) != n or len(heat) != n or any((t is None) == (q is None) for t, q in
                                                          zip(temperature, heat, strict=True)):
            raise ValueError("give for every surface either a temperature or a heat")
        if all(t is None for t in temperature):
            raise ValueError("at least one surface needs a temperature")
        M, b = np.eye(n) - F, np.zeros(n)
        for i, (t, q) in enumerate(zip(temperature, heat, strict=True)):
            if t is not None:
                M[i] = np.eye(n)[i] - (1 - e[i]) * F[i]
                b[i] = e[i] * s * t ** 4
            else:
                b[i] = float(q or 0.0) / A[i]
        J = np.linalg.solve(M, b)
        flux = J - F @ J
        T4 = (J + flux * (1 - e) / e) / s
        if np.any(T4 < 0):
            raise ValueError("no solution with positive absolute temperatures: more heat is taken out than comes in")
        return T4 ** 0.25, flux * A

    def exchange_areas(self) -> np.ndarray:
        """G_ij with Q_ij = G_ij σ (T_i⁴ − T_j⁴) (Gebhart's factors times ε A): conductors of a thermal network."""
        n, e = self.areas.size, self.emissivity
        B = np.linalg.solve(np.eye(n) - self.view * (1 - e)[None, :], self.view * e[None, :])
        return np.asarray((e * self.areas)[:, None] * B)


# ------------------------------------------------------------------------------------------- fins
def fin_efficiency(h: float, k: float, thickness: float, length: float) -> float:
    """Straight fin of constant thickness, adiabatic tip (add half the thickness to ``length`` for a convecting tip):
    tanh(mL)/(mL), m = √(2h/(k t)). One-dimensional: valid for h t / k ≪ 1."""
    if min(h, k, thickness, length) <= 0:
        raise ValueError("h, k, thickness and length must be positive")
    x = length * math.sqrt(2.0 * h / (k * thickness))
    return math.tanh(x) / x


def annular_fin_efficiency(h: float, k: float, thickness: float, inner: float, outer: float) -> float:
    """Annular fin of constant thickness on a tube of radius ``inner``, adiabatic tip at ``outer``."""
    if min(h, k, thickness, inner) <= 0 or outer <= inner:
        raise ValueError("h, k, thickness, inner > 0 and outer > inner are required")
    m = math.sqrt(2.0 * h / (k * thickness))
    a, b = m * inner, m * outer
    g = math.exp(-2.0 * (b - a))                              # exponentially scaled Bessel functions: no overflow
    num = float(k1e(a) * i1e(b) - g * i1e(a) * k1e(b))
    den = float(g * i0e(a) * k1e(b) + k0e(a) * i1e(b))
    return 2.0 * inner / (m * (outer ** 2 - inner ** 2)) * num / den


def fin_array_resistance(h: float, efficiency: float, fin_area: float, bare_area: float) -> float:
    """Thermal resistance base → fluid of a finned surface: 1 / (h (η A_fins + A_bare)); areas are the wetted ones."""
    if not (h > 0 and 0 < efficiency <= 1 and fin_area >= 0 and bare_area >= 0 and fin_area + bare_area > 0):
        raise ValueError("h > 0, 0 < efficiency <= 1 and areas >= 0 are required")
    return 1.0 / (h * (efficiency * fin_area + bare_area))


# ------------------------------------------------------------------------------------------- convection
@dataclass(frozen=True)
class _Correlation:
    formula: Any
    group: str                                     # "Re" or "Ra"
    range: tuple[float, float]
    prandtl: tuple[float, float]
    length: str
    text: str


def _flat_plate(Re: float, Pr: float) -> float:
    Rc = 5e5
    lam = 0.664 * math.sqrt(min(Re, Rc))
    return (lam + (0.037 * (Re ** 0.8 - Rc ** 0.8) if Re > Rc else 0.0)) * Pr ** (1 / 3)


def _cylinder(Re: float, Pr: float) -> float:
    return 0.3 + 0.62 * math.sqrt(Re) * Pr ** (1 / 3) / (1 + (0.4 / Pr) ** (2 / 3)) ** 0.25 * (
        1 + (Re / 282000.0) ** 0.625) ** 0.8


def _gnielinski(Re: float, Pr: float) -> float:
    f = (0.79 * math.log(Re) - 1.64) ** -2 / 8.0
    return f * (Re - 1000.0) * Pr / (1.0 + 12.7 * math.sqrt(f) * (Pr ** (2 / 3) - 1.0))


def _vertical(Ra: float, Pr: float) -> float:
    return (0.825 + 0.387 * Ra ** (1 / 6) / (1 + (0.492 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2


def _vertical_laminar(Ra: float, Pr: float) -> float:
    return 0.68 + 0.670 * Ra ** 0.25 / (1 + (0.492 / Pr) ** (9 / 16)) ** (4 / 9)


CORRELATIONS: dict[str, _Correlation] = {
    "flat_plate": _Correlation(_flat_plate, "Re", (0.0, 1e8), (0.6, 60.0), "plate length",
                               "average, laminar (Pohlhausen) up to Re 5e5, then turbulent 0.037 Re^0.8"),
    "cylinder": _Correlation(_cylinder, "Re", (0.5, 1e7), (0.2, 1e4), "diameter",
                             "average, cross flow (Churchill & Bernstein), empirical"),
    "sphere": _Correlation(lambda Re, Pr: 2.0 + 0.6 * math.sqrt(Re) * Pr ** (1 / 3), "Re", (0.0, 2e5), (0.6, 380.0),
                           "diameter", "average (Ranz & Marshall), empirical"),
    "pipe_isothermal": _Correlation(lambda Re, Pr: 3.6568, "Re", (0.0, 2300.0), (0.0, 1e6), "hydraulic diameter",
                                    "laminar, fully developed, wall temperature uniform"),
    "pipe_uniform_flux": _Correlation(lambda Re, Pr: 48.0 / 11.0, "Re", (0.0, 2300.0), (0.0, 1e6),
                                      "hydraulic diameter", "laminar, fully developed, heat flux uniform"),
    "pipe_turbulent": _Correlation(_gnielinski, "Re", (3000.0, 5e6), (0.5, 2000.0), "hydraulic diameter",
                                   "fully developed, smooth (Gnielinski, Petukhov friction), empirical"),
    "vertical_plate": _Correlation(_vertical, "Ra", (0.1, 1e12), (0.01, 1e4), "height",
                                   "average, natural convection, laminar and turbulent (Churchill & Chu), empirical"),
    "vertical_plate_laminar": _Correlation(_vertical_laminar, "Ra", (0.0, 1e9), (0.01, 1e4), "height",
                                           "average, natural convection, laminar (Churchill & Chu), empirical"),
    "hot_plate_up": _Correlation(lambda Ra, Pr: 0.54 * Ra ** 0.25 if Ra <= 1e7 else 0.15 * Ra ** (1 / 3), "Ra",
                                 (1e4, 1e11), (0.6, 100.0), "area / perimeter",
                                 "average, natural convection, hot side up or cold side down, empirical"),
    "hot_plate_down": _Correlation(lambda Ra, Pr: 0.27 * Ra ** 0.25, "Ra", (1e5, 1e10), (0.6, 100.0),
                                   "area / perimeter",
                                   "average, natural convection, hot side down or cold side up, empirical"),
}


@cite("incropera_2007", note="correlations and their ranges; from memory, see the module notes")
def nusselt(name: str, group: float, prandtl: float) -> float:
    """Nusselt number h L / k of :data:`CORRELATIONS` ``name``; ``group``: Reynolds or Rayleigh number on the length the
    entry names. Raises outside the range of the correlation."""
    c = CORRELATIONS.get(name)
    if c is None:
        raise ValueError(f"unknown correlation {name!r}: one of {', '.join(CORRELATIONS)}")
    if not c.range[0] <= group <= c.range[1]:
        raise ValueError(f"{name}: {c.group} = {group:.4g} is outside {c.range[0]:g} … {c.range[1]:g}")
    if not (c.prandtl[0] <= prandtl <= c.prandtl[1] and prandtl > 0):
        raise ValueError(f"{name}: Pr = {prandtl:.4g} is outside {c.prandtl[0]:g} … {c.prandtl[1]:g}")
    return float(c.formula(float(group), float(prandtl)))


@cite("bar_cohen_rohsenow_1984", note="symmetric isothermal plates; from memory")
def parallel_plate_nusselt(elenbaas: float) -> float:
    """h z / k of a vertical channel between two isothermal plates a distance z apart, by El = g β ΔT z⁴ Pr/(ν² L):
    fully developed flow (El/24) and the single plate blended."""
    if not elenbaas > 0:
        raise ValueError("elenbaas > 0")
    return (576.0 / elenbaas ** 2 + 2.873 / math.sqrt(elenbaas)) ** -0.5


def optimal_plate_spacing(P: float) -> float:
    """Spacing of thin vertical isothermal plates that carries the most heat per volume, P = g β ΔT Pr/(ν² L)
    (1/length⁴): the maximum of :func:`parallel_plate_nusselt` / z², z = 2.714 P^(−1/4)."""
    if not P > 0:
        raise ValueError("P > 0")
    # minimise z⁴/Nu² = 576 P⁻² z⁻⁴ + 2.873 P^(−1/2) z²:  z⁶ = (4·576)/(2·2.873) P^(−3/2)
    return (4.0 * 576.0 / (2.0 * 2.873)) ** (1.0 / 6.0) * P ** -0.25


# ------------------------------------------------------------------------------------------- contact, melting
@cite("yovanovich_2005", note="Cooper-Mikic-Yovanovich plastic contact; from memory, checked against the integral form")
def contact_conductance(pressure: float, hardness: float, k1: float, k2: float, roughness: float, slope: float,
                        gap_conductance: float = 0.0) -> float:
    """Joint conductance (power / area / temperature) of nominally flat rough surfaces in vacuum:
    1.25 k_s (m/σ) (P/H)^0.95 plus ``gap_conductance``. ``roughness`` σ = √(σ₁² + σ₂²), ``slope`` m = √(m₁² + m₂²),
    ``hardness`` of the softer surface (micro-hardness, higher than the bulk value). 1e-6 <= P/H <= 2.3e-2."""
    if min(pressure, hardness, k1, k2, roughness, slope) <= 0 or gap_conductance < 0:
        raise ValueError("pressure, hardness, conductivities, roughness and slope must be positive")
    r = pressure / hardness
    if not 1e-6 <= r <= 2.3e-2:
        raise ValueError(f"P/H = {r:.3g} is outside 1e-6 … 2.3e-2")
    return 1.25 * 2.0 * k1 * k2 / (k1 + k2) * slope / roughness * r ** 0.95 + gap_conductance


@cite("carslaw_jaeger_1959", note="Neumann's solution of the two-phase Stefan problem; from memory")
def stefan_front(time: Any, wall: float, melt: float, initial: float, latent: float, density: float, growing: Any,
                 parent: Any) -> tuple[np.ndarray, float]:
    """(s(t), λ): melting or freezing front s = 2λ√(α t) in a half space at ``initial`` whose surface is held at
    ``wall``. ``growing`` and ``parent``: (conductivity, specific heat) of the phase at the wall and of the original
    phase; equal densities. Neumann's similarity solution::

        exp(−λ²)/erf(λ) − (k₂/k₁) √(α₁/α₂) (T_i − T_m)/(T_m − T_w) exp(−λ² α₁/α₂)/erfc(λ√(α₁/α₂)) = λ √π / St
    """
    (k1, c1), (k2, c2) = (tuple(float(v) for v in p) for p in (growing, parent))
    if min(k1, c1, k2, c2, latent, density) <= 0 or (wall - melt) * (initial - melt) > 0 or wall == melt:
        raise ValueError("wall and initial temperature must lie on opposite sides of the melting point (initial may "
                         "equal it), properties > 0")
    a1, a2 = k1 / (density * c1), k2 / (density * c2)
    St, r = c1 * abs(wall - melt) / latent, math.sqrt(a1 / a2)
    drive = k2 / k1 * r * abs(initial - melt) / abs(wall - melt)

    def f(x: float) -> float:
        lead = math.exp(-x * x) / math.erf(x) - x * math.sqrt(math.pi) / St
        if drive == 0.0:
            return lead
        z = x * r
        return lead - drive / float(erfcx(z))
    lam = float(brentq(f, 1e-9, 20.0 if drive == 0 else 5.0, xtol=1e-15, rtol=8.9e-16))
    return 2.0 * lam * np.sqrt(a1 * np.asarray(time, float)), lam


