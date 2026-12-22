"""Johnson–Cook strength and failure: flow stress with strain rate and temperature, adiabatic heating, ductile damage.

    σ_y = [A + B ε_p^n] [1 + C ln ε̇*] [1 − T*^m],   ε̇* = ε̇_p/ε̇₀ (not below 1),   T* = (T − T_room)/(T_melt − T_room)
    ε_f = [D₁ + D₂ exp(−D₃ η)] [1 + D₄ ln ε̇*] [1 + D₅ T*],   D = ∫ dε_p/ε_f,   failure at D = 1

η = σ_m/σ_eq is the stress triaxiality, tension positive. The report the constants come from writes D₂ exp(D₃ σ*) with
σ* = *pressure*/effective stress, compression positive; −D₃ η is the same thing with its D₃.

Heating is adiabatic: ρ c dT = χ σ dε_p with the Taylor–Quinney share χ (often taken as 0.9; 0 = isothermal). The
three-dimensional update is a radial return for J2 plasticity with the rate and the temperature at the end of the step
(backward Euler): one scalar equation per point.

:data:`JOHNSON_COOK_CARDS` holds the constants of Ti-6Al-4V and 2024-T3 read in DOT/FAA/AR-03/57 (Kay 2003), converted
from ksi. The report gives no density, melting temperature or specific heat with them: the user supplies these. The
constants come from high-rate tests and overstate or understate quasi-static data; ε̇₀ = 1/s.

Not covered: the drop of the ductility between tension and shear (Lode angle), damage that softens the material, heat
conduction, void growth.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.references import cite

__all__ = ["JohnsonCook", "JohnsonCookFailure", "JOHNSON_COOK_CARDS", "JCState", "uniaxial_curve"]

_KSI = 6.894757293168361e6


@dataclass(frozen=True)
class JohnsonCookFailure:
    """D₁ … D₅ (module notes: D₃ > 0 means less ductility in tension)."""

    D1: float
    D2: float
    D3: float
    D4: float = 0.0
    D5: float = 0.0

    def strain(self, triaxiality: Any, rate: Any = 1.0, homologous: Any = 0.0) -> np.ndarray:
        """ε_f (at least 1e-6) for triaxiality η, dimensionless rate ε̇* and homologous temperature T*."""
        r = np.maximum(np.asarray(rate, float), 1.0)
        e = (self.D1 + self.D2 * np.exp(-self.D3 * np.asarray(triaxiality, float))) * (1.0 + self.D4 * np.log(r))
        return np.maximum(e * (1.0 + self.D5 * np.asarray(homologous, float)), 1e-6)


@dataclass
class JCState:
    """Internal state of the points: equivalent plastic strain, temperature, damage."""

    ep: np.ndarray
    T: np.ndarray
    damage: np.ndarray


@dataclass(frozen=True)
class JohnsonCook:
    """Strength constants (consistent units, T in any scale with T_room and T_melt in the same). ``E``, ``nu`` for the
    elastic part; ``heat_capacity`` = ρ c per volume and ``taylor_quinney`` χ for the heating."""

    A: float
    B: float
    n: float
    C: float
    m: float
    T_room: float
    T_melt: float
    E: float
    nu: float = 0.3
    rate0: float = 1.0
    heat_capacity: float = math.inf
    taylor_quinney: float = 0.0
    failure: JohnsonCookFailure | None = None

    def __post_init__(self) -> None:
        if not (self.A > 0 and self.B >= 0 and 0 < self.n <= 2 and self.C >= 0 and self.m > 0 and self.E > 0
                and self.rate0 > 0 and self.T_melt > self.T_room and -1 < self.nu < 0.5 and self.heat_capacity > 0
                and 0 <= self.taylor_quinney <= 1):
            raise ValueError("Johnson-Cook: A, m, E, rate0, heat_capacity > 0, B, C >= 0, 0 < n <= 2, T_melt > T_room, "
                             "-1 < nu < 0.5, 0 <= taylor_quinney <= 1 are required")

    @property
    def G(self) -> float:
        return self.E / (2.0 * (1.0 + self.nu))

    def homologous(self, T: Any) -> np.ndarray:
        """T*, limited to [0, 1] (below room temperature the law keeps its room-temperature value)."""
        return np.clip((np.asarray(T, float) - self.T_room) / (self.T_melt - self.T_room), 0.0, 1.0)

    @cite("johnson_cook_1983", "johnson_cook_1985", "kay_2003", note="as restated in the FAA report, which was read")
    def flow_stress(self, ep: Any, rate: Any = 1.0, T: Any = None) -> np.ndarray:
        """σ_y(ε_p, ε̇_p, T); T None = room temperature. Zero at the melting temperature."""
        p, h = np.maximum(np.asarray(ep, float), 0.0), self.homologous(self.T_room if T is None else T)
        r = np.maximum(np.asarray(rate, float) / self.rate0, 1.0)
        return np.asarray((self.A + self.B * p ** self.n) * (1.0 + self.C * np.log(r)) * (1.0 - h ** self.m))

    def start(self, n: int, T: float | None = None) -> JCState:
        return JCState(np.zeros(n), np.full(n, self.T_room if T is None else float(T)), np.zeros(n))

    def update(self, stress: np.ndarray, d_eps: np.ndarray, dt: float, state: JCState
               ) -> tuple[np.ndarray, JCState]:
        """(stress, state) after a strain increment: Voigt [xx, yy, zz, yz, xz, xy], engineering shear strains, arrays
        (n, 6); ``dt`` the time of the step. The input is not changed."""
        s0, de = np.atleast_2d(np.asarray(stress, float)), np.atleast_2d(np.asarray(d_eps, float))
        if s0.shape != de.shape or s0.shape[1] != 6 or not dt > 0:
            raise ValueError("stress and d_eps: (n, 6), dt > 0")
        G, lam = self.G, self.E * self.nu / ((1 + self.nu) * (1 - 2 * self.nu))
        tr = s0 + 2 * G * de * np.array([1, 1, 1, 0.5, 0.5, 0.5])
        tr[:, :3] += lam * de[:, :3].sum(axis=1, keepdims=True)
        mean = tr[:, :3].mean(axis=1)
        dev = tr.copy()
        dev[:, :3] -= mean[:, None]
        q = np.sqrt(1.5 * ((dev[:, :3] ** 2).sum(axis=1) + 2 * (dev[:, 3:] ** 2).sum(axis=1)))
        heat = self.taylor_quinney / self.heat_capacity

        def excess(dp: np.ndarray) -> np.ndarray:
            s = q - 3 * G * dp
            return np.asarray(s - self.flow_stress(state.ep + dp, dp / dt, state.T + heat * np.maximum(s, 0.0) * dp))
        dp = np.zeros_like(q)
        act = excess(dp) > 0.0
        if np.any(act):
            lo, hi = np.zeros_like(q), q / (3 * G)                    # excess(hi) = −σ_y <= 0: always bracketed
            x = 0.5 * hi
            for _ in range(200):
                f = excess(x)
                lo, hi = np.where(f > 0, x, lo), np.where(f > 0, hi, x)
                h = np.maximum(1e-7 * q / (3 * G), 1e-300)
                slope = (excess(x + h) - f) / h
                new = x - f / np.where(slope < 0, slope, -3 * G)
                new = np.where((new > lo) & (new < hi), new, 0.5 * (lo + hi))
                done = np.abs(new - x) <= 1e-14 * q / (3 * G)
                x = new
                if bool(np.all(done | ~act)):
                    break
            dp = np.where(act, x, 0.0)
        s_new = np.where(act, q - 3 * G * dp, q)
        scale = np.where(q > 0, s_new / np.where(q > 0, q, 1.0), 1.0)
        out = dev * scale[:, None]
        out[:, :3] += mean[:, None]
        T = state.T + heat * s_new * dp
        damage = state.damage
        if self.failure is not None:
            eta = mean / np.where(s_new > 0, s_new, np.inf)
            limit = self.failure.strain(eta, dp / dt / self.rate0, self.homologous(T))
            damage = damage + np.where(act, dp / limit, 0.0)
        return out, JCState(state.ep + dp, T, damage)


def _card(A: float, B: float, n: float, C: float, m: float, *D: float) -> dict[str, Any]:
    return {"A": A * _KSI, "B": B * _KSI, "n": n, "C": C, "m": m, "failure": JohnsonCookFailure(*D)}


JOHNSON_COOK_CARDS: dict[str, dict[str, Any]] = {
    "ti_6al_4v": _card(159.246, 158.376, 0.93, 0.014, 1.1, -0.090, 0.270, 0.480, 0.014, 3.870),
    "al_2024_t3": _card(53.517, 99.202, 0.73, 0.0083, 1.7, 0.112, 0.123, 1.500, 0.007, 0.0),
}
"""Strength (Pa) and failure constants of DOT/FAA/AR-03/57: ``JohnsonCook(**JOHNSON_COOK_CARDS["ti_6al_4v"], T_room=…,
T_melt=…, E=…)``."""


def uniaxial_curve(material: JohnsonCook, strain: float, rate: float, steps: int = 400, T: float | None = None
                   ) -> dict[str, np.ndarray]:
    """Uniaxial **stress** test at constant total strain rate up to ``strain``: arrays ``strain``, ``stress``, ``ep``,
    ``T``, ``damage`` (true stress and strain; no necking). Stops at damage 1. The lateral strain keeps the lateral
    stress at zero (scalar Newton in every step)."""
    if not (strain > 0 and rate > 0 and steps >= 1):
        raise ValueError("strain > 0, rate > 0 and steps >= 1 are required")
    de, st, s = strain / steps, material.start(1, T), np.zeros((1, 6))
    rows = [(0.0, 0.0, 0.0, float(st.T[0]), 0.0)]
    lat = -material.nu * de
    for i in range(steps):
        for _ in range(60):
            def side(x: float, s: np.ndarray = s, st: JCState = st) -> float:
                return float(material.update(s, np.array([[de, x, x, 0.0, 0.0, 0.0]]), de / rate, st)[0][0, 1])
            f = side(lat)
            if abs(f) <= 1e-12 * material.A:
                break
            h = 1e-7 * de
            lat -= f * h / (side(lat + h) - f)
        s, st = material.update(s, np.array([[de, lat, lat, 0.0, 0.0, 0.0]]), de / rate, st)
        rows.append(((i + 1) * de, float(s[0, 0]), float(st.ep[0]), float(st.T[0]), float(st.damage[0])))
        if st.damage[0] >= 1.0:
            break
    a = np.array(rows)
    return dict(zip(("strain", "stress", "ep", "T", "damage"), a.T, strict=True))
