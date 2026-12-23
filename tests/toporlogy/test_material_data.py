"""Engineering materials, selection indices and material values in configs. Preregistration:
docs/foundations/prereg/TMD_T2_material_data.md (MD1-MD8, MS1-MS3, MC1-MC4, CL1)."""
from __future__ import annotations

import math
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
import yaml
from scipy.integrate import quad
from scipy.optimize import brentq

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.units import is_quantity
from toporlogy.core.material_data import (DATA_SOURCES, ENGINEERING_MATERIALS, KSI, LB_PER_IN3, CopperConductivity,
                                          EngineeringMaterial, LogPolynomial, PiecewisePolynomial, PropertyValue,
                                          engineering_material)
from toporlogy.core.material_selection import SELECTION_INDICES, rank_materials, selection_index
from toporlogy.execution.cli import main

getcontext().prec = 40
LAWS = [(m.id, k) for m in ENGINEERING_MATERIALS.values() for k in m.laws]


def _law(mat: str, key: str):
    return ENGINEERING_MATERIALS[mat].laws[key]


def _exact(law, T: float) -> Decimal:
    """The published equation in 40-digit arithmetic, written independently of the implementation."""
    t = Decimal(repr(T))
    if isinstance(law, LogPolynomial):
        x = t.log10()
        return Decimal(10) ** sum((Decimal(repr(float(c))) * x ** i for i, c in enumerate(law.coefficients)), Decimal(0))
    if isinstance(law, PiecewisePolynomial):
        j = sum(1 for b in law.borders if b < T)
        c = law._p[j].coef
        return Decimal(repr(law.scale)) * sum((Decimal(repr(float(v))) * t ** i for i, v in enumerate(c)), Decimal(0))
    p = [Decimal(repr(v)) for v in law.P]
    r1 = Decimal(repr(law.rrr)) - 1
    wi = p[1] * t ** p[2] / (1 + p[1] * p[3] * t ** (p[2] + p[4]) * (-((p[5] / t) ** p[6])).exp())
    for a, b, c, s in law.WC:
        a, b, c, s = (Decimal(repr(v)) for v in (a, b, c, s))
        wi += a * (t / b).ln() * (-(((t / c).ln() / s) ** 2)).exp()
    w0 = p[0] / (r1 * t)
    return 1 / (w0 + wi + p[7] * r1 ** p[8] * wi * w0 / (wi + w0))


@pytest.mark.xfail(strict=True, reason="pre-registered MD1 (1e-12 relative) FAILED on the first run: 7.8e-11. The "
                   "NIST log-polynomials have alternating constants up to 6e3 that cancel to order one, so rounding "
                   "in the sum is amplified by about 3e5; the threshold did not provide for it. Post hoc MD1b checks "
                   "the a priori rounding bound")
def test_md1_laws_against_high_precision_equations() -> None:
    worst = 0.0
    for mat, key in LAWS:
        law = _law(mat, key)
        Ts = np.exp(np.linspace(*np.log(law.domain), 42))[1:-1]
        ref = np.array([float(_exact(law, float(T))) for T in Ts])
        scale = np.abs(ref).max() if key == "contraction" else np.abs(ref)            # contraction passes through 0
        worst = max(worst, float((np.abs(law.value(Ts) - ref) / scale).max()))
    print(f"MD1 {len(LAWS)} laws: max relative error {worst:.2e}")
    assert worst <= 1e-12


def test_md1b_post_hoc_rounding_bound() -> None:
    """Post hoc (after MD1 failed): |y/y_exact - 1| <= 2 (n + 2) u ln(10) sum |c_i| |log10 T|^i for the log-polynomials
    (u = 2^-53, n constants), and the other laws meet 1e-12. The bound stays below 1e-8 (first guess 1e-9, wrong); the
    fits are given to 0.5 to 5 per cent."""
    worst = other = largest = 0.0
    for mat, key in LAWS:
        law = _law(mat, key)
        Ts = np.exp(np.linspace(*np.log(law.domain), 42))[1:-1]
        ref = np.array([float(_exact(law, float(T))) for T in Ts])
        if isinstance(law, LogPolynomial):
            c, x = np.abs(law.coefficients), np.abs(np.log10(Ts))
            bound = 2 * (c.size + 2) * 2.0 ** -53 * math.log(10) * (c * x[:, None] ** np.arange(c.size)).sum(axis=1)
            worst = max(worst, float((np.abs(law.value(Ts) / ref - 1) / (bound + 4e-16)).max()))
            largest = max(largest, float(bound.max()))
        else:
            scale = np.abs(ref).max() if key == "contraction" else np.abs(ref)
            other = max(other, float((np.abs(law.value(Ts) - ref) / scale).max()))
    print(f"MD1b error / rounding bound {worst:.3f}, largest bound {largest:.1e}; other laws {other:.1e}")
    assert worst <= 1.0 and largest <= 1e-8 and other <= 1e-12


def test_md2_derivatives_and_integrals() -> None:
    wd = wi = 0.0
    for mat, key in LAWS:
        law = _law(mat, key)
        lo, hi = law.domain
        borders = [*getattr(law, "borders", ())]
        for T in np.exp(np.linspace(math.log(lo * 1.02), math.log(hi * 0.98), 25)):
            h = 1e-3 * T
            if any(abs(T - b) < 3 * h for b in borders):
                continue
            d = [(law.value(T + s * h) - law.value(T - s * h)) / (2 * s * h) for s in (1.0, 2.0)]
            fd = (4 * d[0] - d[1]) / 3
            size = max(abs(fd), abs(law.value(T)) / T)
            wd = max(wd, abs(law.derivative(T) - fd) / size)
        for a, b in ((lo, hi), (lo + 0.3 * (hi - lo), lo + 0.35 * (hi - lo)), (hi, lo)):
            pts = [p for p in borders if min(a, b) < p < max(a, b)]
            ref = quad(law.value, a, b, points=pts or None, epsabs=0, epsrel=1e-12, limit=400)[0]
            wi = max(wi, abs(law.integral(a, b) - ref) / abs(ref))
    print(f"MD2 derivative {wd:.2e}, integral {wi:.2e}")
    assert wd <= 1e-7 and wi <= 1e-9


def test_md3_borders_and_reference_length() -> None:
    e = c = z = 0.0
    for mat, key in LAWS:
        law = _law(mat, key)
        if key == "E":
            e = max([e, *(abs(j) / law.value(b) for j, b in zip(law.jumps, law.borders, strict=True))])
        if key == "contraction":
            cold = abs(law.value(law.domain[0]))
            c = max(c, abs(law.jumps[0]) / cold)
            z = max(z, abs(law.value(293.0)) / cold)
    print(f"MD3 E step {e:.2e}, contraction step {c:.2e}, contraction(293 K) {z:.2e} of the low-temperature value")
    assert e <= 1e-2 and c <= 1e-2 and z <= 1e-2


# rows of tc_compilation_allfits_20261214.csv (CMB-S4, BSD-3), highest power first
COMPILATION = {
    "al_6061_t6": (0.0, -0.00571, 0.04179, -0.09464, 0.02803, 0.08084, -0.07277, 1.0957, 0.07918),
    "al_3003_f": (0.0, -0.172667, 1.63939, -6.18721, 11.9165, -12.6905, 7.4624, -1.1437, 0.63736),
    "al_5083_o": (0.0, 0.067336, -0.77295, 3.6873, -9.3977, 13.612, -11.112, 5.751, -0.90933),
    "ss_304": (-0.0199, 0.165, -0.4658, 0.4256, 0.2334, -0.626, 0.2543, 1.3982, -1.4087),
    "inconel_718": (0.0, 0.51115, -5.7205, 26.7082, -67.2088, 98.169, -83.4353, 39.447, -8.28921)}
COMPILATION_TI = (0.0, 55.7966, -763.078, 4438.22, -14226.4, 27134.8, -30789.1, 19240.4, -5107.88)


def test_md4_two_transcriptions_of_the_nist_constants_agree() -> None:
    for mat, row in COMPILATION.items():
        assert tuple(_law(mat, "k").coefficients) == row[::-1], mat
    ti = _law("ti_6al_4v_annealed", "k").coefficients
    assert np.abs(ti - np.array(COMPILATION_TI[::-1])).max() <= 1e-5 * np.abs(ti).max()
    assert np.allclose(ti[:8], COMPILATION_TI[::-1][:8], rtol=1e-5, atol=0)


def _last_place(c: float) -> float:
    """Half a unit in the last printed place of a constant (0 for a zero constant)."""
    return 0.0 if c == 0 else 0.5 * 10.0 ** Decimal(repr(float(c))).as_tuple().exponent


def test_md4b_post_hoc_printed_digits_are_enough() -> None:
    """Post hoc, after the first table of values showed 264 W/(m K) for aluminium 1100 and 93 for platinum. A constant
    rounded to six significant digits is known to half a unit in its last place; ln(10) sum |dc_i| |log10 T|^i bounds
    the relative change of the conductivity. Every row of the compilation that is kept has a bound below 6 per cent, or
    constants printed with at most five digits (then nothing was cut). The dropped rows are not in the library."""
    kept = {}
    for m in ENGINEERING_MATERIALS.values():
        law = m.laws.get("k")
        if isinstance(law, LogPolynomial) and law.source.startswith("NIST/CMB-S4"):
            c, x = law.coefficients, np.log10(np.array(law.domain))
            cut = any(len(Decimal(repr(float(v))).normalize().as_tuple().digits) >= 6 for v in c)
            bound = max(math.log(10) * sum(_last_place(v) * abs(t) ** i for i, v in enumerate(c)) for t in x)
            kept[m.id] = (cut, bound)
    print("MD4b " + ", ".join(f"{k} {100 * b:.1f} %{'' if cut else ' (not cut)'}" for k, (cut, b) in kept.items()))
    assert len(kept) == 10 and all(b <= 0.06 or not cut for cut, b in kept.values())
    # the constants of aluminium 1100 as printed in the compilation: the bound that made this row unusable
    al1100 = (23.3917, -148.573, 422.192, -653.666, 607.04, -346.152, 118.428, -22.2781, 1.77019)
    bad = math.log(10) * sum(_last_place(v) * math.log10(300.0) ** i for i, v in enumerate(al1100))
    T = np.linspace(25.0, 300.0, 100)
    full = _law("ti_6al_4v_annealed", "k").value(T)
    six = LogPolynomial(COMPILATION_TI[::-1], (20.0, 300.0), "W/m/K", "NIST: six digits").value(T)
    print(f"MD4b bound for 1100: {100 * bad:.0f} %; Ti-6Al-4V with 8 against 6 digits: "
          f"{100 * np.abs(six / full - 1).max():.1f} %")
    assert bad > 0.5


def test_md5_two_sources_of_the_same_property() -> None:
    al, ti = engineering_material("al_6061_t6"), engineering_material("ti_6al_4v_annealed")
    r = al.at("E", 293.0) / al.at("E")
    a = ti.at("alpha", 293.0) / 8.8e-6
    k = ti.at("k", 293.0) / (0.012 * 418.4)                                # NASA: 0.012 cal/(cm s C)
    print(f"MD5 6061-T6 E NIST / handbook {r:.4f}; Ti-6Al-4V alpha NIST(293 K) / NASA(0-100 C) {a:.4f}; "
          f"k NIST(293 K) / NASA {k:.3f}")
    assert abs(r - 1) <= 0.05 and abs(a - 1) <= 0.20


# Hust and Giarratano, NBSIR 74-393 (1974), copper with RRR 213, from the compilation's raw data file (BSD-3)
HUST_T = (8, 9, 10, 12, 14, 16, 18, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100, 120, 140, 160, 180, 200, 220, 240,
          260, 280, 300)
HUST_K = (2730, 3000, 3230, 3610, 3900, 4070, 4120, 4050, 3550, 2870, 2250, 1770, 1410, 1150, 834, 664, 568, 513, 480,
          448, 434, 426, 420, 415, 412, 411, 412, 412, 411)


def test_md6_copper_against_measurements() -> None:
    law = CopperConductivity(213.0)
    dev = law.value(np.array(HUST_T, float)) / np.array(HUST_K, float) - 1
    rms = float(np.sqrt((dev ** 2).mean()))
    cold = law.value(0.2) / (212.0 * 0.2 / 0.631)
    print(f"MD6 copper RRR 213: max deviation {np.abs(dev).max():.3f} at {HUST_T[int(np.abs(dev).argmax())]} K, RMS "
          f"{rms:.3f}; k(0.2 K) / residual-resistance limit {cold:.5f}")
    assert np.abs(dev).max() <= 0.10 and rms <= 0.05 and abs(cold - 1) <= 0.01


def test_md7_unit_factors() -> None:
    inch, lb, g = Fraction(254, 10000), Fraction(45359237, 100000000), Fraction(980665, 100000)
    psi = lb * g / inch ** 2
    assert abs(KSI / float(1000 * psi) - 1) <= 1e-14
    assert abs(LB_PER_IN3 / float(lb / inch ** 3) - 1) <= 1e-14
    al = engineering_material("al_6061_t6")
    assert abs(al.at("E") / float(Fraction(99, 10) * 10 ** 6 * psi) - 1) <= 1e-14
    assert abs(al.at("rho") / float(Fraction(98, 1000) * lb / inch ** 3) - 1) <= 1e-14
    print(f"MD7 6061-T6 E = {al.at('E') / 1e9:.4f} GPa, rho = {al.at('rho'):.2f} kg/m^3")


def test_md8_records_are_consistent_and_refuse_what_they_lack() -> None:
    for m in ENGINEERING_MATERIALS.values():
        assert m.properties() and all(m.source_of(k) for k in m.properties()), m.id
        for k, v in m.values.items():
            assert v.given and DATA_SOURCES[v.source].licence and DATA_SOURCES[v.source].read, f"{m.id}.{k}"
            if f"{k}_B" in m.values:
                assert v.value <= m.values[f"{k}_B"].value, f"{m.id}.{k}"
        if "Fty" in m.values:
            assert m.at("Fty") < m.at("Ftu") and m.at("Fsu") < m.at("Ftu") < m.at("Fbru_15") < m.at("Fbru_20")
    al, ss = engineering_material("AL-6061 T6"), engineering_material("ss_304")
    assert al.id == "al_6061_t6" and al.at("rho_cp", 200.0) == al.at("rho") * al.at("cp", 200.0)
    with pytest.raises(KeyError, match="has no rho"):
        ss.at("rho")
    with pytest.raises(KeyError, match="unknown property"):
        al.at("hardness")
    with pytest.raises(ValueError, match="no temperature law"):
        al.at("Fty", 400.0)
    with pytest.raises(ValueError, match="validity interval"):
        al.at("k", 400.0)
    with pytest.raises(KeyError, match="did you mean"):
        engineering_material("al_6061")
    with pytest.raises(ValueError, match="basis"):
        EngineeringMaterial("x", "x", "x", {"E": PropertyValue(1.0, "guess", "NIST", "p. 1")})
    with pytest.raises(ValueError, match="unknown property"):
        EngineeringMaterial("x", "x", "x", {"hardness": PropertyValue(1.0, "typical", "NIST", "p. 1")})
    with pytest.raises(ValueError, match="alpha follows"):
        EngineeringMaterial("x", "x", "x", {}, {"alpha": al.laws["k"]})
    with pytest.raises(ValueError, match="source must start"):
        EngineeringMaterial("x", "x", "x", {}, {"k": LogPolynomial((1.0,), (4, 300), "W/m/K", "a colleague")})
    with pytest.raises(ValueError, match="RRR"):
        CopperConductivity(1.0)


# --------------------------------------------------------------------------------------------- selection
def test_ms1_indices_by_hand() -> None:
    al, ti = engineering_material("al_6061_t6"), engineering_material("ti_6al_4v_annealed")
    E, rho, s = al.at("E"), al.at("rho"), al.at("Fty")
    k, a = al.at("k", 200.0), al.at("alpha", 200.0)
    by_hand = {"light_stiff_tie": E / rho, "light_stiff_beam": math.sqrt(E) / rho, "light_stiff_plate": E ** (1 / 3) / rho,
               "light_strong_tie": s / rho, "light_strong_beam": s ** (2 / 3) / rho,
               "light_strong_plate": math.sqrt(s) / rho, "spring_volume": s * s / E, "spring_mass": s * s / E / rho,
               "flexure_hinge": s / E}
    for i, v in by_hand.items():
        assert abs(SELECTION_INDICES[i].value(al) / v - 1) <= 1e-13, i
    for i, v in {"thermal_distortion": k / a, "light_heat_strap": k / rho,
                 "thermal_diffusivity": k / rho / al.at("cp", 200.0), "heat_storage_mass": al.at("cp", 200.0),
                 "cold_strut_stiffness": al.at("E", 200.0) / k}.items():
        assert abs(SELECTION_INDICES[i].value(al, 200.0) / v - 1) <= 1e-13, i
    assert abs(SELECTION_INDICES["cold_strut_strength"].value(al) / (s / al.at("k")) - 1) <= 1e-13
    assert abs(SELECTION_INDICES["thermal_strain_strength"].value(al) / (s / E / al.at("alpha")) - 1) <= 1e-13
    for text, i in (("E^0.5/rho", "light_stiff_beam"), ("Fty^2/E/rho", "spring_mass"), ("k / alpha", "thermal_distortion")):
        assert dict(selection_index(text).powers) == dict(SELECTION_INDICES[i].powers)
    assert dict(selection_index("1/k").powers) == {"k": -1.0}
    assert dict(selection_index({"E": 1, "rho": -1}).powers) == {"E": 1.0, "rho": -1.0}
    r = rank_materials("light_stiff_beam")
    assert [x.material.id for x in r.ranked] == sorted((x.material.id for x in r.ranked), key=lambda i: -math.sqrt(
        engineering_material(i).at("E") / 1e6) / (engineering_material(i).at("rho") * 1e-9))
    assert r.ranked[0].relative == 1.0 and SELECTION_INDICES["light_stiff_beam"].value(ti) in [x.value for x in r.ranked]
    for bad in ("stiff", "E^x/rho", "hardness/rho"):
        with pytest.raises(KeyError):
            selection_index(bad)


def test_ms2_mass_ratios_of_sized_parts() -> None:
    """Size the free dimension of each part from its mechanics; the masses must be in the inverse ratio of the index."""
    L, F, S, W = 0.7, 900.0, 4.0e5, 0.2
    mats = [engineering_material(m) for m in ("al_6061_t6", "ti_6al_4v_annealed", "ti_6al_4v_annealed_sheet")]

    def size(f) -> float:                                             # the dimension where the requirement is just met
        return brentq(f, 1e-6, 10.0, xtol=1e-15, rtol=1e-15)

    def masses(m) -> dict[str, float]:
        E, s, rho = m.at("E"), m.at("Fty"), m.at("rho")
        k = m.at("k", 293.0)
        out = {"light_stiff_tie": rho * L * size(lambda A: E * A / L - S),
               "light_stiff_beam": rho * L * size(lambda b: 3 * E * b ** 4 / 12 / L ** 3 - S) ** 2,       # cantilever
               "light_stiff_plate": rho * L * W * size(lambda t: 3 * E * W * t ** 3 / 12 / L ** 3 - S),
               "light_strong_tie": rho * L * size(lambda A: s * A - F * 100),
               "light_strong_beam": rho * L * size(lambda b: s * b ** 3 / 6 - F * L) ** 2,
               "light_strong_plate": rho * L * W * size(lambda t: s * W * t ** 2 / 6 - F * L),
               "spring_volume": size(lambda V: s ** 2 / (2 * E) * V - 50.0),
               "spring_mass": rho * size(lambda V: s ** 2 / (2 * E) * V - 50.0),
               "light_heat_strap": rho * L * size(lambda A: k * A / L - 0.8)}
        return out
    worst = 0.0
    ref = masses(mats[0])
    for m in mats[1:]:
        for i, mass in masses(m).items():
            T = 293.0 if i == "light_heat_strap" else None
            M = SELECTION_INDICES[i]
            worst = max(worst, abs(mass / ref[i] * M.value(m, T) / M.value(mats[0], T) - 1))
    print(f"MS2 mass ratio x index ratio - 1: {worst:.2e}")
    assert worst <= 1e-9


def test_ms3_limits_and_reasons() -> None:
    r = rank_materials("light_strong_tie", limits={"Fty": (300e6, None)})
    assert {x.material.id for x in r.ranked} == {"ti_6al_4v_annealed", "ti_6al_4v_annealed_sheet"}
    assert r.skipped["al_6061_t6"].startswith("Fty = 2.413e+08 outside") and "no Fty, rho" in r.skipped["ss_304"]
    cold = rank_materials("k", T=20.0, limits={"k": (None, 1.0)})
    assert all(x.material.at("k", 20.0) <= 1.0 for x in cold.ranked) and len(cold.ranked) >= 3
    assert "validity interval" in rank_materials("k", T=10.0).skipped["ti_6al_4v_annealed"]
    assert [x.material.id for x in rank_materials("E/k", 100.0, materials=["ss_304", "invar_36"]).ranked]
    assert "no temperature law" in rank_materials("Fty/k", T=100.0).skipped["al_6061_t6"]
    with pytest.raises(KeyError, match="limits on unknown"):
        rank_materials("E", limits={"price": (None, 1.0)})


# --------------------------------------------------------------------------------------------- configs
CANTILEVER = {
    "units": {"length": "mm", "force": "N"},
    "domain": {"type": "box", "shape": [12, 6], "h": "2 mm", "thickness": "3 mm"},
    "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
    "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": [24, 6]}, "force": [0, "-0.2 kN"]}]}],
    "chain": [{"type": "density_filter", "rmin": 1.5}], "objective": "compliance",
    "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "oc", "run": {"max_iter": 3}}


def test_mc1_catalog_material_equals_typed_numbers() -> None:
    a = {**CANTILEVER, "material": {"catalog": "al_6061_t6"}}
    b = {**CANTILEVER, "material": {"E0": 9.9e6 * 6894.757293168361 / 1e6, "nu": 0.33,
                                    "rho": 0.098 * 0.45359237 / 0.0254 ** 3 * 1e-12}}
    sa, sb = build_setup(a), build_setup(b)
    for k in ("E0", "nu", "rho"):
        assert abs(sa.config["material"][k] / sb.config["material"][k] - 1) <= 1e-14, k
    fa, fb = sa.study.run(max_iter=3).objective, sb.study.run(max_iter=3).objective
    print(f"MC1 compliance {fa:.6g} N mm, relative difference {abs(fa / fb - 1):.2e}")
    assert abs(fa / fb - 1) <= 1e-12


HEAT = {
    "domain": {"type": "box", "shape": [10, 6], "h": "5 mm", "thickness": "2 mm"},
    "physics": {"type": "heat_conduction", "conductivity": "@al_6061_t6.k(250 K)", "power": "15 W",
                "source": {"type": "plane", "axis": "x", "at": "min"},
                "sides": {"h": "8 W/(m^2 K)", "T_inf": "290 K", "emissivity": 0.85, "T_env": "3 K", "faces": 1}},
    "chain": [{"type": "density_filter", "rmin": 1.5}], "objective": "mean_temperature",
    "constraints": [{"response": "volume", "upper": 0.5}, {"response": {"type": "peak_temperature", "T_max": "60 degC"}}],
    "optimizer": "mma", "run": {"max_iter": 1}}


def _error(cfg: dict) -> str:
    with pytest.raises(ConfigError) as e:
        build_setup(cfg)
    return str(e.value)


def test_mc2_material_values_in_configs() -> None:
    al = engineering_material("al_6061_t6")
    stress = {**CANTILEVER, "material": {"catalog": "al_6061_t6"}, "optimizer": "mma",
              "constraints": [{"response": "volume", "upper": 0.5},
                              {"response": {"type": "stress", "sigma_lim": "@al_6061_t6.Fty / 1.4"}}]}
    s = build_setup(stress)
    got = s.config["constraints"][1]["response"]["sigma_lim"]
    assert abs(got / (al.at("Fty") / 1e6 / 1.4) - 1) <= 1e-13
    h = build_setup({"units": {"length": "mm", "force": "N"}, **HEAT})
    assert abs(h.config["physics"]["conductivity"] / al.at("k", 250.0) - 1) <= 1e-13        # mW/(mm K) = W/(m K)
    assert h.config["physics"]["power"] == 15000.0                                            # N mm / s = mW
    te = {k: v for k, v in CANTILEVER.items() if k != "optimizer"}
    te = build_setup({**te, "optimizer": "mma", "material": {"E0": "@al_6061_t6.E(100 K)", "nu": "@al_6061_t6.nu"},
                      "physics": {"type": "thermoelastic", "alpha": "@al_6061_t6.alpha(20 degC) * 2",
                                  "delta_T": "30 K"}})
    assert te.config["material"]["nu"] == 0.33 and te.config["physics"]["delta_T"] == 30.0
    assert abs(te.config["material"]["E0"] / (al.at("E", 100.0) / 1e6) - 1) <= 1e-13
    assert abs(te.config["physics"]["alpha"] / (2 * al.at("alpha", 293.15)) - 1) <= 1e-13
    plain = {k: v for k, v in CANTILEVER.items() if k not in ("units", "domain", "load_cases")}
    plain |= {"domain": {"type": "box", "shape": [8, 4]}, "material": {"nu": "@ti_6al_4v_annealed.nu"},
              "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": [8, 2]}, "force": [0, -1]}]}]}
    assert build_setup(plain).config["material"]["nu"] == 0.31                 # dimensionless: no units section needed


def test_post_hoc_plain_numbers_in_lists_with_a_units_section() -> None:
    """Regression, found by MC4: PyYAML reads 1e-6 as text, and with a units section a list value such as
    ``force: [0, 1e-6]`` was refused as the number 1 with the unit "e-6" (also at d2527ea)."""
    cfg = {**CANTILEVER, "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": [24, 6]},
                                                    "force": [0, "1e-6"]}]}]}
    F = np.asarray(build_setup(cfg).study.F)
    assert F.sum() == 1e-6 and not is_quantity("250") and not is_quantity("1e-6") and is_quantity("1e-6 m")


def test_mc3_units_of_the_radiator() -> None:
    T = []
    for length in ("m", "mm"):
        s = build_setup({"units": {"length": length, "force": "N"}, **HEAT})
        T.append(np.asarray(s.study.evaluate(s.study.default_start()).U)[:, 0])
    d = float(np.abs(T[0] - T[1]).max() / T[0].max())
    print(f"MC3 radiator {T[0].min():.3f} ... {T[0].max():.3f} K, m against mm: {d:.2e}")
    assert d <= 1e-11


def test_mc4_refusals() -> None:
    si = {"units": {"length": "m", "force": "N"}}

    def heat(value: str, **top) -> str:
        return _error({**si, **HEAT, "physics": {**HEAT["physics"], "conductivity": value}, **top})
    assert "did you mean" in heat("@al_6061.k")
    assert "unknown property" in heat("@al_6061_t6.kk")
    assert "has no rho" in heat("@ss_304.rho")
    assert "pressure" in heat("@al_6061_t6.E") and "thermal conductivity" in heat("@al_6061_t6.E")
    assert "validity interval" in heat("@al_6061_t6.k(500 K)")
    assert "temperature needs a unit" in heat("@al_6061_t6.k(250)")
    assert "factor must not be 0" in heat("@al_6061_t6.k / 0")
    assert 'expected "@<material>.<property>"' in heat("@al_6061_t6")
    assert "needs the top-level units" in _error({**HEAT, "domain": {"type": "box", "shape": [10, 6]}, "constraints": [],
                                                  "physics": {"type": "heat_conduction",
                                                              "conductivity": "@al_6061_t6.k(250 K)"}})


def test_cl1_command_line(capsys, tmp_path: Path) -> None:
    def run(*args: str) -> tuple[int, str, str]:
        code = main(["materials", *args])
        c = capsys.readouterr()
        return code, c.out, c.err
    code, out, _ = run()
    assert code == 0 and all(m in out for m in ENGINEERING_MATERIALS) and "6.826e+04" in out
    code, out, _ = run("al_6061_t6", "--at", "100")
    assert code == 0 and "MIL-HDBK-5J" not in out.split("source")[0] and "NIST" in out and "k(T): 1 ... 300 K" in out
    code, out, _ = run("al_6061_t6")
    assert code == 0 and "Table 3.6.2.0(b1)" in out and "241.3" in out and "US government work" in out
    code, out, _ = run("--rank", "light_strong_tie", "--limit", "Fty>=300")
    assert code == 0 and out.index("ti_6al_4v_annealed_sheet") < out.index("ti_6al_4v_annealed  ") and "skipped" in out
    code, out, _ = run("--rank", "E^0.5/rho", "al_6061_t6", "ti_6al_4v_annealed")
    assert code == 0 and "1.000" in out
    code, out, _ = run("--indices")
    assert code == 0 and "E^0.5 / rho" in out
    for bad in (("steel",), ("--rank", "stiff"), ("--rank", "E", "--limit", "E=3")):
        code, _, errtext = run(*bad)
        assert code == 2 and "ERROR" in errtext, bad
    cfg = tmp_path / "c.yaml"
    cfg.write_text(yaml.safe_dump({"units": {"length": "mm", "force": "N"}, **HEAT}), encoding="utf-8")
    assert main(["validate", str(cfg)]) == 0
