"""Harmonic and random vibration. Preregistration: docs/foundations/prereg/TMD_T6_vibration.md (HR1-HR12)."""
from __future__ import annotations

import json
import math
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
from scipy.integrate import trapezoid

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.core.fatigue import rainflow
from toporlogy.core.material_data import engineering_material
from toporlogy.core.random_vibration import (
    PSD, dirlik_damage_rate, dirlik_range_density, gaussian_history, miles_rms, narrow_band_damage_rate, rms_von_mises,
    sdof_rms, spectral_moments, von_mises_form,
)
from toporlogy.fem.elements import D_plane_stress, b_centroid_q4
from toporlogy.fem.harmonic import Damping, HarmonicElasticity, modal_response
from toporlogy.fem.modal import Modal
from toporlogy.fem.random_response import random_response


@pytest.mark.parametrize("ratio", [0.3, 1.0, 2.2])
def test_hr1_bar_closed_form(ratio: float) -> None:
    """Fixed-free bar, ν = 0, force at the end: u(L) = F tan(κL) / (E*A κ), κ = ω √(ρ/E*), E* = E(1 + iη); ratio =
    frequency over the first natural frequency."""
    E, rho, L, eta = 4.0, 2.0, 10.0, 0.05
    w = ratio * 0.5 * math.pi / L * math.sqrt(E / rho)
    Es = E * (1 + 1j * eta)
    kap = w * np.sqrt(rho / Es)
    exact = np.tan(kap * L) / (Es * 2.0 * kap)                      # unit force on a section of area 2 x 1
    err = []
    for n in (10, 20, 40):
        d = Domain((n, max(2, n // 5)), h=L / n)
        X = np.asarray(d.node_coords(), float)
        fixed = np.r_[2 * np.flatnonzero(X[:, 0] < 1e-12), 2 * np.arange(d.nn) + 1]
        end = np.flatnonzero(X[:, 0] > L - 1e-9)
        F = np.zeros(d.ndof)
        F[2 * end] = 1.0 / (len(end) - 1)
        F[2 * end[[np.argmin(X[end, 1]), np.argmax(X[end, 1])]]] *= 0.5
        m = HarmonicElasticity(d, fixed, nu=0.0, damping=Damping(eta))
        u = m.solve_numpy(np.full(d.ne, E), np.full(d.ne, rho), F, [w])[2 * end, 0, 0]
        assert np.ptp(np.abs(u)) <= 1e-9 * abs(exact)
        err.append(abs(u[0] / exact - 1))
    rates = [math.log2(err[i] / err[i + 1]) for i in range(2)]
    print(f"\nHR1 f/f1 = {ratio}: errors {', '.join(f'{e:.2e}' for e in err)}, rates {rates[0]:.2f}, {rates[1]:.2f}")
    assert err[-1] <= 5e-3 and 1.8 <= rates[1] <= 2.2


def _plate(shape: tuple[int, int] = (6, 2)) -> tuple[Domain, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    d = Domain(shape, h=0.5)
    X = np.asarray(d.node_coords(), float)
    left = np.flatnonzero(X[:, 0] < 1e-12)
    rng = np.random.default_rng(6)
    return d, (2 * left[:, None] + np.arange(2)).ravel(), rng.uniform(0.3, 1.0, d.ne), rng.uniform(0.5, 1.0, d.ne), X


def test_hr2_direct_against_modes_with_static_correction() -> None:
    d, fixed, E, rho, _ = _plate()
    m = HarmonicElasticity(d, fixed, damping=Damping(0.03))
    K, M = m.modal.stiffness(E).toarray(), m.modal.mass_matrix(rho).toarray()
    lam, V = sla.eigh(K, M)
    Phi = m.modal.full_modes(V)
    F = np.zeros(d.ndof)
    F[-1], F[-4] = 1.0, 0.3
    w = np.sqrt(lam[0]) * np.array([0.0, 0.5, 1.0, 1.7])
    U = m.solve_numpy(E, rho, F, w)[:, 0]
    q, _ = modal_response(lam, Phi, F, w, eta=0.03)
    full = np.abs(Phi @ q - U).max() / np.abs(U).max()
    st = np.zeros(d.ndof)
    st[m.free] = np.linalg.solve(K, F[m.free])
    q4, plain = modal_response(lam[:4], Phi[:, :4], F, w, eta=0.03)
    q5, rest = modal_response(lam[:4], Phi[:, :4], F, w, eta=0.03, static=st)
    e0 = np.abs(Phi[:, :4] @ q4 + plain[:, None] - U).max() / np.abs(U).max()
    e1 = np.abs(Phi[:, :4] @ q5 + rest[:, None] - U).max() / np.abs(U).max()
    print(f"\nHR2 all modes {full:.1e}; four modes {e0:.1e}, with the static rest {e1:.1e}")
    assert full <= 1e-9 and e1 <= 0.1 * e0


def test_hr3_moving_base_against_prescribed_motion() -> None:
    """Relative motion from the inertia load = absolute motion with the supports moved by −a/ω² (dense), minus it."""
    d, fixed, E, rho, X = _plate()
    m = HarmonicElasticity(d, fixed, damping=Damping(0.04))
    free_free = Modal(d, [], n_modes=1)
    K, M = free_free.stiffness(E).toarray(), free_free.mass_matrix(rho).toarray()
    r = np.array([0.6, 0.8])
    err = []
    for w in (0.2, 0.9):
        A = (1 + 0.04j) * K - w ** 2 * M
        ub = np.tile(r, d.nn) * (-1.0 / w ** 2)
        fr = m.free
        absolute = ub.astype(complex)
        absolute[fr] = np.linalg.solve(A[np.ix_(fr, fr)], -A[np.ix_(fr, fixed)] @ ub[fixed])
        got = m.solve_numpy(E, rho, m.base_load(rho, r), [w])[:, 0, 0]
        err.append(np.abs(got - (absolute - ub)).max() / np.abs(got).max())
    print(f"\nHR3 relative motion {max(err):.1e}")
    assert max(err) <= 1e-10


@pytest.mark.parametrize("zeta", [0.01, 0.05, 0.2])
def test_hr4_oscillator_under_white_noise(zeta: float) -> None:
    fn, S, Q = 100.0, 0.04, 0.5 / zeta
    got = sdof_rms(PSD((1e-3, 1e8), (S, S)), fn, zeta) ** 2
    exact = 0.5 * math.pi * fn * Q * S * (1 + 4 * zeta ** 2)
    print(f"\nHR4 zeta {zeta}: integral {abs(got / exact - 1):.1e}; Miles low by {1 - miles_rms(fn, Q, S) ** 2 / exact:.2e}")
    assert abs(got / exact - 1) <= 1e-4
    assert math.isclose(float(miles_rms(fn, Q, S)) ** 2 * (1 + 4 * zeta ** 2), exact, rel_tol=1e-12)


def test_hr5_spectrum_rms() -> None:
    """Break points of the general environmental specification as remembered (20-50 Hz +6 dB/oct, 0.16 g²/Hz, 800-2000
    Hz −6 dB/oct, stated overall level 14.1 g rms); the numbers were not looked up here."""
    p = PSD.from_table([[20, 0.026], [50, 0.16], [800, 0.16], [2000, 0.026]])
    f = np.unique(np.r_[np.geomspace(20, 2000, 400001), 50, 800])
    num = math.sqrt(trapezoid(p(f), f))
    db = 10 * math.log10(2) * p.exponents
    flat = PSD((1.0, 3.0, 9.0), (3.0, 1.0, 1.0 / 3.0))                    # slope −1: the logarithmic case
    print(f"\nHR5 {p.rms():.4f} g rms (numerical {num:.4f}), slopes {db[0]:.2f}, {db[2]:.2f} dB/oct")
    assert abs(p.rms() / num - 1) <= 1e-8 and abs(p.rms() - 14.1) <= 0.05
    assert abs(db[0] - 6) <= 0.1 and abs(db[2] + 6) <= 0.1 and p(10.0) == 0.0 == p(2001.0)
    assert math.isclose(flat.mean_square(), 3 * math.log(9), rel_tol=1e-12)
    for bad in ([[1, 1]], [[2, 1], [1, 1]], [[1, 0], [2, 1]], [[1, 1, 1], [2, 1, 1]]):
        with pytest.raises(ValueError):
            PSD.from_table(bad)


@pytest.mark.parametrize("n", [3, 6])
def test_hr6_rms_von_mises_against_samples(n: int) -> None:
    rng = np.random.default_rng(11)
    s, L = rng.normal(size=(5, n, 4)), rng.normal(size=(4, 4))
    got = rms_von_mises(s, L @ L.T)
    x = s @ (L @ rng.standard_normal((4, 200000)))                       # (points, components, samples)
    if n == 3:
        v2 = x[:, 0] ** 2 - x[:, 0] * x[:, 1] + x[:, 1] ** 2 + 3 * x[:, 2] ** 2
    else:
        v2 = 0.5 * ((x[:, 0] - x[:, 1]) ** 2 + (x[:, 1] - x[:, 2]) ** 2 + (x[:, 2] - x[:, 0]) ** 2) + 3 * (
            x[:, 3:] ** 2).sum(axis=1)
    z = (v2.mean(axis=1) - got ** 2) / (v2.std(axis=1) / math.sqrt(v2.shape[1]))
    print(f"\nHR6 {n} components: deviations in standard errors {np.round(z, 2)}")
    assert np.abs(z).max() <= 4.0


def test_hr7_random_response_against_dense_integration() -> None:
    """Every mode by dense algebra on the same frequencies, against six modes plus the static rest."""
    d, fixed, E, rho, _ = _plate((8, 3))
    m = Modal(d, fixed)
    K, M, fr = m.stiffness(E).toarray(), m.mass_matrix(rho).toarray(), m.free
    lam, V = sla.eigh(K, M)
    f1 = math.sqrt(lam[0]) / (2 * math.pi)
    p, r, z = PSD((0.2 * f1, 2 * f1, 6 * f1), (1.0, 3.0, 0.5)), np.array([0.0, 1.0]), 0.03
    out = random_response(m, E, rho, p, r, zeta=z, n_modes=6, gravity=2.0, E_solid=1.5)
    f = out.grid
    S, w = 4.0 * p(f), 2 * math.pi * f
    C = M @ V @ np.diag(2 * z * np.sqrt(lam)) @ V.T @ M
    R, whole = np.tile(r, d.nn)[fr], np.zeros((d.ndof, d.ndof))
    for i, q in zip(m.edof, rho, strict=True):                          # with the mass between free nodes and supports (DY3)
        whole[np.ix_(i, i)] += q * m.mgeom * m.ME
    load = -(whole @ np.tile(r, d.nn))[fr]
    U = np.stack([np.linalg.solve(K + 1j * v * C - v ** 2 * M, load) for v in w], axis=1)
    acc = np.sqrt(trapezoid(S * np.abs(R[:, None] - w ** 2 * U) ** 2, f, axis=1))
    full = np.zeros((d.ndof, len(f)), complex)
    full[fr] = U
    s = 1.5 * np.einsum("ab,ebf->eaf", D_plane_stress(0.3) @ b_centroid_q4() / d.h, full[m.edof])
    vm = np.sqrt(trapezoid(S * np.real(np.einsum("eaf,ab,ebf->ef", s.conj(), von_mises_form(3), s)), f, axis=1))
    ea, es = np.abs(out.acceleration_rms[fr] / acc - 1).max(), np.abs(out.von_mises_rms / vm - 1).max()
    mv = abs(math.sqrt(trapezoid(out.von_mises_psd, f)) / out.von_mises_rms[out.hottest] - 1)
    print(f"\nHR7 acceleration {ea:.1e}, von Mises {es:.1e}, spectrum of the hottest element {mv:.1e}; "
          f"effective mass {out.effective_mass.sum():.3f}")
    assert ea <= 2e-2 and es <= 2e-2 and mv <= 1e-6 and out.effective_mass.sum() <= 1.0 + 1e-9


def _stress_spectrum(name: str) -> Any:
    def peak(f: Any, fn: float, z: float) -> np.ndarray:
        r = np.asarray(f) / fn
        return np.asarray(1.0 / ((1 - r * r) ** 2 + (2 * z * r) ** 2))
    return {"one resonance": lambda f: peak(f, 10.0, 0.02),
            "two resonances": lambda f: peak(f, 8.0, 0.03) + 0.15 * peak(f, 30.0, 0.03),
            "band": lambda f: np.where((np.asarray(f) > 2) & (np.asarray(f) < 40), 1.0, 0.0)}[name]


HR8_XFAIL = pytest.mark.xfail(strict=True, reason="pre-registered HR8 FAILED for one resonance (run 3): narrow band / "
                              "counted = 0.932 against the demanded 0.95; the counted damage of six 400 s histories has a "
                              "standard error of 4.4 %, which the threshold ignored. Post hoc HR8b with longer histories")


@pytest.mark.parametrize("name", [pytest.param("one resonance", marks=HR8_XFAIL), "two resonances", "band"])
def test_hr8_fatigue_against_rainflow(name: str) -> None:
    """Damage of simulated Gaussian histories counted by rainflow, S-N exponent 4."""
    psd = _stress_spectrum(name)
    C, k, T, fmax = 1e9, 4.0, 400.0, 60.0
    grid = np.linspace(1e-3, fmax, 200001)
    m = spectral_moments(grid, psd(grid))
    counted, var = [], []
    for seed in range(6):
        x = gaussian_history(psd, T, 1 / 1024, seed, fmax)[1]
        var.append(float(x.var()) / m[0])
        c = rainflow(x)
        counted.append(float(np.sum(c.count * c.range ** k)) / C / T)
    want, sem = float(np.mean(counted)), float(np.std(counted, ddof=1) / math.sqrt(6))
    dk, nb = dirlik_damage_rate(m, C, k), narrow_band_damage_rate(m, C, k)
    x = np.linspace(0, 40 * math.sqrt(m[0]), 200001)
    p = dirlik_range_density(x, m)
    mean = float(trapezoid(p * x ** k, x)) * math.sqrt(m[3] / m[2]) / C
    assert abs(np.mean(var) - 1) <= 0.05                               # the histories have the variance of the spectrum
    print(f"\nHR8 {name}: Dirlik / counted {dk / want:.3f}, narrow band {nb / want:.3f} (±{sem / want:.3f}); density "
          f"integrates to {trapezoid(p, x):.6f}")
    assert abs(trapezoid(p, x) - 1) <= 1e-6 and abs(mean / dk - 1) <= 1e-6
    assert abs(dk / want - 1) <= 0.15 and nb >= 0.95 * want


def test_hr8b_post_hoc_longer_histories_and_the_mean_range() -> None:
    """Post hoc: one resonance with twelve 2000 s histories. And an exact identity: the counted ranges add up to half
    the total variation, so the mean range is √(2π) γ √m₀ for any Gaussian history; Dirlik's constant 1.25 stands for
    √(π/2) = 1.2533."""
    psd, C, k, T, fmax = _stress_spectrum("one resonance"), 1e9, 4.0, 2000.0, 60.0
    grid = np.linspace(1e-3, fmax, 200001)
    m = spectral_moments(grid, psd(grid))
    cnt = [rainflow(gaussian_history(psd, T, 1 / 1024, 100 + s, fmax)[1]) for s in range(12)]
    counted = [float(np.sum(c.count * c.range ** k)) / C / T for c in cnt]
    want, sem = float(np.mean(counted)), float(np.std(counted, ddof=1) / math.sqrt(12))
    dk, nb = dirlik_damage_rate(m, C, k) / want, narrow_band_damage_rate(m, C, k) / want
    print(f"\nHR8b one resonance: Dirlik / counted {dk:.3f}, narrow band {nb:.3f} (±{sem / want:.3f})")
    assert abs(dk - 1) <= 0.1 and nb >= 1 - 3 * sem / want
    for name in ("one resonance", "two resonances", "band"):
        p = _stress_spectrum(name)
        m = spectral_moments(grid, p(grid))
        x = np.linspace(0, 40 * math.sqrt(m[0]), 200001)
        exact = math.sqrt(2 * math.pi) * m[2] / math.sqrt(m[3])
        c = rainflow(gaussian_history(p, 400.0, 1 / 1024, 5, fmax)[1])
        got, seen = float(trapezoid(x * dirlik_range_density(x, m), x)), float((c.count @ c.range) / c.cycles)
        print(f"HR8b mean range {name}: Dirlik {got / exact:.4f}, counted {seen / exact:.4f} of the exact value")
        assert abs(got / exact - 1) <= 3e-3 and abs(seen / exact - 1) <= 0.05


def _cfg(objective: Any, **kw: Any) -> dict[str, Any]:
    return {"domain": {"type": "box", "shape": [12, 6]}, "material": {"E0": 2.0, "nu": 0.3, "rho": 1.5},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]},
                                       "force": [0.0, -1.0]}]},
                           {"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "min"]},
                                       "force": [0.4, 0.1]}]}],
            "chain": [{"type": "density_filter", "rmin": 1.5}], "objective": objective,
            "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 2}, **kw}


TIP = {"where": {"type": "point", "at": ["max", "max"]}, "direction": [0.3, 1.0]}


@pytest.mark.parametrize("objective", [
    {"type": "harmonic_compliance", "frequency": 0.004},
    {"type": "harmonic_compliance", "frequency": [0.002, 0.006, 0.02], "aggregate": "rms", "weights": [1.0, 0.5, 2.0],
     "loss_factor": 0.05},
    {"type": "harmonic_compliance", "frequency": [0.0, 0.01], "aggregate": "pnorm", "parameter": 6.0, "alpha": 0.01,
     "beta": 0.02, "mass": "linear"},
    {"type": "harmonic_displacement", "frequency": [0.003, 0.012], **TIP},
    {"type": "harmonic_displacement", "frequency": [0.003, 0.012], "base": "y", "aggregate": "rms", **TIP}])
def test_hr9_design_gradients(objective: dict[str, Any]) -> None:
    s = build_setup(_cfg(objective)).study
    rng = np.random.default_rng(4)
    x, v = rng.uniform(0.4, 0.8, s.n_var), rng.normal(size=s.n_var)
    ad = float(s.evaluate(x).df0 @ v)

    def f(t: float) -> float:
        return float(s.evaluate(x + t * v, False).f0)
    h = 1e-3
    fd = (4 * (f(h) - f(-h)) / (2 * h) - (f(2 * h) - f(-2 * h)) / (4 * h)) / 3
    print(f"\nHR9 {objective['type']} {objective.get('aggregate', 'sum')} base {objective.get('base')}: {abs(ad / fd - 1):.1e}")
    assert abs(ad / fd - 1) <= 1e-6


def test_hr9b_static_limit() -> None:
    a = build_setup(_cfg({"type": "harmonic_compliance", "frequency": 0.0, "loss_factor": 0.0})).study
    b = build_setup(_cfg("compliance")).study
    x = np.random.default_rng(1).uniform(0.3, 1.0, a.n_var)
    ea, eb = a.evaluate(x), b.evaluate(x)
    assert abs(ea.f0 / eb.f0 - 1) <= 1e-11 and np.abs(ea.df0 - eb.df0).max() <= 1e-9 * np.abs(eb.df0).max()


def test_hr10_design_for_a_driving_frequency() -> None:
    """Driven at 0.9 of the first natural frequency of the static optimum, whose response is amplified there."""
    base = {**_cfg("compliance"), "domain": {"type": "box", "shape": [40, 20]}, "run": {"max_iter": 60, "tol": 1e-3},
            "chain": [{"type": "density_filter", "rmin": 1.8}]}
    base["load_cases"] = base["load_cases"][:1]
    static = build_setup(base).study
    rs = static.run(max_iter=60)
    xs = np.asarray(rs.xphys)
    act = static.domain.active_elements
    import torch
    E = static.interp(torch.as_tensor(xs)).numpy().ravel()[act]
    lam = Modal(static.domain, static.physics.fixed).solve_numpy(E, 1.5 * xs.ravel()[act], 1)[0]
    f = 0.9 * math.sqrt(lam[0]) / (2 * math.pi)
    dyn = build_setup({**base, "objective": {"type": "harmonic_compliance", "frequency": f}}).study
    rd = dyn.run(max_iter=60)
    ref = float(dyn.evaluate_density(xs).values["harmonic_compliance"])
    got = float(dyn.evaluate_density(np.asarray(rd.xphys)).values["harmonic_compliance"])
    print(f"\nHR10 driven at {f:.4g} Hz: static optimum {ref:.4g}, dynamic optimum {got:.4g} (x {got / ref:.3f})")
    assert got <= 0.7 * ref


def test_hr11_yaml_units_and_refusals(tmp_path: Any) -> None:
    rec = {}
    for unit in ("m", "mm"):
        c = {"units": {"length": unit, "force": "N"}, "material": {"catalog": "al_6061_t6"},
             "domain": {"type": "box", "shape": [20, 8], "h": "5 mm", "thickness": "3 mm"},
             "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
             "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]},
                                        "force": ["0 N", "-10 N"]}]}],
             "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.6}], "run": {"max_iter": 8},
             "post": [{"type": "random_vibration", "axis": "y", "psd": [[20, 0.026], [50, 0.16], [800, 0.16],
                                                                       [2000, 0.026]],
                       "allowable": "@al_6061_t6.Fty", "safety": 1.25}]}
        st = build_setup(c)
        res = st.study.run(max_iter=8)
        rec[unit] = st.post[0][1](res, st.study, tmp_path)
        assert json.loads((tmp_path / "random_vibration.json").read_text(encoding="utf-8"))["margin"] == rec[unit]["margin"]
    a, b = rec["m"], rec["mm"]
    ef = np.abs(np.array(a["frequencies_hz"]) / np.array(b["frequencies_hz"]) - 1).max()
    es = abs(a["stress_peak"] / 1e6 / b["stress_peak"] - 1)
    print(f"\nHR11 {b['summary']}; units: frequencies {ef:.1e}, stress {es:.1e}, g rms {a['peak_grms'] / b['peak_grms'] - 1:.1e}")
    assert ef <= 1e-8 and es <= 1e-8 and abs(a["peak_grms"] / b["peak_grms"] - 1) <= 1e-8
    fty = float(engineering_material("al_6061_t6").at("Fty")) / 1e6
    assert abs((b["margin"] + 1) * 1.25 * 3.0 * b["stress_rms"] / fty - 1) <= 1e-9

    def error(objective: Any = "compliance", **kw: Any) -> str:
        with pytest.raises(ConfigError) as e:
            build_setup(_cfg(objective, **kw))
        return str(e.value)
    hc = {"type": "harmonic_compliance", "frequency": 1.0}
    assert "aggregate" in error({**hc, "aggregate": "mean"})
    assert "mass" in error({**hc, "mass": "none"})
    assert "material.rho" in error(hc, material={"E0": 1.0, "nu": 0.3}, units={"length": "mm", "force": "N"})
    assert "units section" in error(post=[{"type": "random_vibration", "axis": "y", "psd": [[1, 1], [2, 1]]}])
    assert "increase" in error(post=[{"type": "random_vibration", "axis": "y", "psd": [[2, 1], [1, 1]], "gravity": 1.0}])


def test_hr11b_post_hoc_carried_mass() -> None:
    """Added after the preregistration: a carried mass at the tip. The random-vibration step finds the frequency of
    physics modal with the same mass, and the moving-base gradient includes the inertia of the mass."""
    at = {"type": "point", "at": ["max", "mid"]}
    c = _cfg("compliance", post=[{"type": "random_vibration", "axis": "y", "psd": [[1e-3, 1], [1, 1]], "gravity": 1.0,
                                  "added_mass": 40.0, "added_mass_at": at}])
    st = build_setup(c)
    res = st.study.run(max_iter=30)
    out = st.post[0][1](res, st.study, None)
    m = {**_cfg({"type": "maximize", "response": "frequency"}),
         "physics": {"type": "modal", "added_mass": 40.0, "added_mass_at": at}}
    m.pop("load_cases")
    from toporlogy.optimization.benchmark import binarize
    val = build_setup(m).study.evaluate_density(binarize(res.xphys, st.study.domain, 0.5)).values
    ref = abs(next(v for k, v in val.items() if "frequency" in k))
    print(f"\nHR11b first frequency {out['frequencies_hz'][0]:.6g} Hz, physics modal {ref:.6g} Hz")
    assert abs(out["frequencies_hz"][0] / ref - 1) <= 1e-9 and out["effective_mass"][0] > 0.6
    s = build_setup(_cfg({"type": "harmonic_displacement", "frequency": 0.003, "base": "y", "added_mass": 40.0,
                          "added_mass_at": at, **TIP})).study
    rng = np.random.default_rng(4)
    x, v, h = rng.uniform(0.4, 0.8, s.n_var), rng.normal(size=s.n_var), 1e-3
    f = [float(s.evaluate(x + t * v, False).f0) for t in (h, -h, 2 * h, -2 * h)]
    fd = (8 * (f[0] - f[1]) - (f[2] - f[3])) / (12 * h)
    assert abs(float(s.evaluate(x).df0 @ v) / fd - 1) <= 1e-6


def test_hr12_cantilever_beam_against_beam_theory() -> None:
    """Slender cantilever on a shaken base, spectrum below the second mode: root stress from the first beam mode."""
    L, b, E, rho, z, ny = 100.0, 4.0, 70.0, 2.7, 0.02, 8
    d = Domain((200, ny), h=b / ny)
    X = np.asarray(d.node_coords(), float)
    left = np.flatnonzero(X[:, 0] < 1e-12)
    bl, sg = 1.8751040687, 0.7340955138
    w1 = (bl / L) ** 2 * math.sqrt(E * b ** 2 / 12 / rho)
    f1 = w1 / (2 * math.pi)
    out = random_response(Modal(d, (2 * left[:, None] + np.arange(2)).ravel(), nu=0.0), np.full(d.ne, E), np.full(d.ne, rho),
                          PSD((0.05 * f1, 3 * f1), (1.0, 1.0)), [0.0, 1.0], zeta=z, n_modes=6, E_solid=E)
    ex = np.asarray(d.element_ijk())
    e = int(np.flatnonzero((ex[:, 0] == 4) & (ex[:, 1] == ny - 1))[0])
    x, y = (4.5) * d.h * bl / L, 0.5 * b * (1 - 1 / ny)
    curv = (bl / L) ** 2 * (math.cosh(x) + math.cos(x) - sg * (math.sinh(x) + math.sin(x)))
    gam = 2 * sg / bl
    r = np.linspace(0.05, 3, 400001)
    band = trapezoid(1 / ((1 - r ** 2) ** 2 + (2 * z * r) ** 2), r) * f1 / w1 ** 4      # ∫ |h1|² df over the band
    want = E * y * curv * gam * math.sqrt(band)
    print(f"\nHR12 f1 {out.frequencies[0] / f1 - 1:+.3%}, effective mass {out.effective_mass[0]:.4f} (beam 0.6131), root "
          f"stress {out.von_mises_rms[e] / want - 1:+.2%}")
    assert abs(out.frequencies[0] / f1 - 1) <= 0.02 and abs(out.effective_mass[0] - 0.6131) <= 0.005
    assert abs(out.von_mises_rms[e] / want - 1) <= 0.05
