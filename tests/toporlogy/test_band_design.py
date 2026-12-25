"""DY14: design responses for a band of frequencies (prereg DY14_band_design.md)."""
from __future__ import annotations

import json
import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
import scipy.integrate as sint
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.core.domain import Domain
from toporlogy.core.random_vibration import PSD, von_mises_form
from toporlogy.fem.frequency_response import FrequencyResponse, cycle_peak
from toporlogy.fem.harmonic import Damping, HarmonicElasticity
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.resonance import band_peak
from toporlogy.optimization.band import BandMeanSquare, BandPeak, BandStress, ExcludedBand
from toporlogy.geometry import largest_component
from toporlogy.optimization.benchmark import binarize
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.stress import centroid_stress

RNG = np.random.default_rng
TWO = 2 * math.pi


def model(shape: tuple[int, ...], damping: Damping, h: float = 1.0) -> tuple[HarmonicElasticity, np.ndarray]:
    d = Domain(shape, h=h)
    return HarmonicElasticity(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3, damping=damping), np.asarray(d.node_coords())


def evaluate(r: Any, m: HarmonicElasticity, x: np.ndarray, F: np.ndarray | None, grad: bool = False) -> tuple[float, np.ndarray]:
    """Value and derivative for E = x³ and ρ = x."""
    t = torch.tensor(x.reshape(m.domain.shape), requires_grad=grad)
    v = r(EvalContext(m.domain, t, t ** 3, F=F))
    if grad:
        v.backward()
    return float(v.detach()), np.zeros(0) if t.grad is None else t.grad.numpy().ravel().copy()


def slope(f: Callable[[np.ndarray], float], x: np.ndarray, v: np.ndarray, h: float) -> float:
    return (8 * (f(x + h * v) - f(x - h * v)) - (f(x + 2 * h * v) - f(x - 2 * h * v))) / (12 * h)


def natural(m: HarmonicElasticity, x: np.ndarray, k: int = 8) -> np.ndarray:
    return np.sqrt(m.modal.solve_numpy(x ** 3, x, k)[0]) / TWO


def loads(m: HarmonicElasticity, X: np.ndarray) -> np.ndarray:
    F = np.zeros((m.domain.ndof, 2))
    F[-1, 0], F[2 * int(np.flatnonzero((X[:, 0] == 6) & (X[:, 1] == 4))[0]), 1] = 1.0, -0.7
    return F


def test_bd1_peaks_and_their_derivatives() -> None:
    """Every kind of peak response: against the proven maximum of the same structure, and its derivative against differences,
    over three resonances."""
    m, X = model((12, 4), Damping(0.02, 0.001, 0.05))
    rng = RNG(0)
    x, v = rng.uniform(0.4, 0.9, m.domain.ne), rng.normal(size=m.domain.ne)
    F, f = loads(m, X), natural(m, x)
    band = [0.6 * f[0], 1.05 * f[2]]
    tip = np.array([m.domain.ndof - 1, m.domain.ndof - 2])
    see = {"dofs": tip, "coefficients": np.array([0.8, 0.6])}
    rows = {}
    s = structural_model(m.modal, x ** 3, x)
    fr = FrequencyResponse(s, m.damping.modulus, alpha=0.001)
    C = np.zeros((m.domain.ndof, 1))
    C[tip, 0] = see["coefficients"]
    for name, kw, load, sure in (
            ("compliance of two cases", {"case_weights": [1.0, 0.5]}, F, None), ("displacement", see, F[:, :1], "displacement"),
            ("velocity", {**see, "kind": "velocity"}, F[:, :1], "velocity"), ("acceleration", {**see, "kind": "acceleration"}, F[:, :1], "acceleration"),
            ("transmissibility", {**see, "kind": "acceleration", "base": np.array([0.0, 1.0])}, None, "acceleration"),
            ("relative displacement", {**see, "base": np.array([0.6, 0.8])}, None, "displacement")):
        r = BandPeak(m, band, 12.0, rtol=1e-6, **kw)
        J, g = evaluate(r, m, x, load, True)
        top, n = max(q for _, q in r.found), len(r.found)
        fd = slope(lambda y, r=r, load=load: evaluate(r, m, y, load)[0], x, v, 2e-4)
        ref = math.nan
        if sure:
            p = band_peak(fr, None if load is None else load, C, TWO * band[0], TWO * band[1], sure, rtol=1e-6, base=kw.get("base"))
            ref = max(top / p.upper - 1, 1 - top / p.lower)
        rows[name] = (float(g @ v) / fd - 1, ref, n, J / top)
    print("BD1 (derivative, outside of the proven interval, peaks, sum over largest)", rows)
    assert max(abs(q[0]) for q in rows.values()) <= 1e-6 and max(q[1] for q in rows.values() if q[1] == q[1]) <= 1e-6
    assert all(1 <= q[3] <= q[2] ** (1 / 12) + 1e-9 for q in rows.values()) and min(q[2] for q in rows.values()) >= 2


def test_bd2_double_modes_are_no_matter() -> None:
    """A square bar whose first two modes are equal: the derivative in a direction that parts them, and while they cross."""
    m, _ = model((6, 2, 2), Damping(0.03))
    n = m.domain.ne
    y, z = np.asarray(m.domain.element_centers())[:, 1], np.asarray(m.domain.element_centers())[:, 2]
    one, v = np.full(n, 0.7), np.where((y > 1) == (z > 1), 1.0, -1.0) * 0.5 + RNG(1).normal(size=n) * 0.2
    F = np.zeros((m.domain.ndof, 1))
    F[-1], F[-2] = 1.0, 0.4
    f = natural(m, one, 4)
    r = BandPeak(m, [0.7 * f[0], 1.3 * f[0]], rtol=1e-6)
    out = []
    for q in (-1e-3, 0.0, 1e-3):
        x = one + q * v
        _, g = evaluate(r, m, x, F, True)
        lam = natural(m, x, 2)
        out.append((lam[1] / lam[0] - 1, float(g @ v) / slope(lambda y: evaluate(r, m, y, F)[0], x, v, 1e-4) - 1))
    print("BD2 (split of the pair, derivative)", out)
    assert abs(out[1][0]) <= 1e-9 and max(abs(e) for _, e in out) <= 1e-6


def test_bd3_mean_square() -> None:
    """The RMS value under a spectrum against adaptive quadrature of full solutions, and its derivative."""
    m, X = model((12, 4), Damping(0.01, 0.0, 0.02))
    rng = RNG(2)
    x, v = rng.uniform(0.4, 0.9, m.domain.ne), rng.normal(size=m.domain.ne)
    f = natural(m, x)
    band, tip = [0.5 * f[0], 1.1 * f[2]], [m.domain.ndof - 1]
    psd = PSD((0.4 * f[0], 1.5 * f[0], 2.0 * f[2]), (0.5, 2.0, 0.1))
    s = structural_model(m.modal, x ** 3, x)
    fr = FrequencyResponse(s, m.damping.modulus)
    rows = {}
    for name, kw, base in (("displacement", {}, None), ("transmissibility", {"kind": "acceleration"}, np.array([0.0, 1.0]))):
        F = None if base is not None else loads(m, X)[:, :1]
        r = BandMeanSquare(m, band, psd, dofs=np.array(tip), base=base, rtol=1e-6, **kw)
        J, g = evaluate(r, m, x, F, True)
        fd = slope(lambda y, r=r, F=F: evaluate(r, m, y, F)[0], x, v, 2e-4)

        def power(q: float, F: Any = F, base: Any = base) -> float:
            t = fr.base(TWO * q, base, tip) if base is not None else fr.direct(TWO * q, F, tip)
            return float(abs(t.value[0, 0, 0]) ** 2 * psd(q)[()])
        ends = np.unique(np.concatenate([band, [1.5 * f[0]], *(q * (1 + 0.01 * np.array([-8, -2, -0.5, 0, 0.5, 2, 8])) for q in f[:4])]))
        ends = ends[(ends >= band[0]) & (ends <= band[1])]
        ref = math.sqrt(sum(sint.quad(power, a, b, epsrel=1e-9, limit=200)[0] for a, b in zip(ends[:-1], ends[1:], strict=True)))
        rows[name] = (J / ref - 1, float(g @ v) / fd - 1)
    print("BD3 (value, derivative)", rows)
    assert max(abs(q) for p in rows.values() for q in p) <= 1e-6


def test_bd4_a_band_without_resonance() -> None:
    """Sign, bound and derivative of the constraint; a study that has to clear a band: no natural frequency is left in it."""
    d = Domain((10, 4))
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3, n_modes=5)
    rng = RNG(3)
    x, v = rng.uniform(0.4, 0.9, d.ne), rng.normal(size=d.ne)
    f = np.sqrt(m.solve_numpy(x ** 3, x, 5)[0]) / TWO

    def g(y: np.ndarray, band: tuple[float, float], back: bool = False, k: int = 5) -> tuple[float, np.ndarray]:
        t = torch.tensor(y.reshape(d.shape), requires_grad=back)
        c = ExcludedBand(band, k)(EvalContext(d, t, t ** 3, physics=m))
        if back:
            c.backward()
        return float(c.detach()), np.zeros(0) if t.grad is None else t.grad.numpy().ravel()
    j = int(np.argmax(f[1:4] / f[:3]))
    inside, clear = g(x, (0.9 * f[1], 1.2 * f[1]))[0], g(x, (1.05 * f[j], 0.95 * f[j + 1]))[0]
    band = (0.95 * f[1], 1.2 * f[1])
    err = float(g(x, band, True)[1] @ v) / slope(lambda y: g(y, band)[0], x, v, 2e-4) - 1
    few, many = g(x, (0.9 * f[1], 1.2 * f[4]), k=1)[0], g(x, (0.9 * f[1], 1.2 * f[4]), k=40)[0]
    cfg: dict[str, Any] = {
        "domain": {"type": "box", "shape": [30, 10]}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0}, "physics": {"type": "modal", "n_modes": 6},
        "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}], "chain": [{"type": "density_filter", "rmin": 1.5}],
        "interpolation": {"type": "two_range_simp", "emin_ratio": 1e-3},                          # a stiffer void: no loose patches of thin material
        "objective": {"type": "maximize", "response": {"type": "min_eigenvalue_ks", "n_modes": 4}},
        "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 40}}
    s = build_setup(cfg).study
    free = s.run(max_iter=40)

    def frequencies(study: Any, field: Any) -> np.ndarray:
        t = torch.as_tensor(np.asarray(field, float))
        E, rho = (q(t).detach().numpy().ravel() for q in (study.interp, study.physics.density))
        r = modal_analysis(structural_model(Modal(study.domain, study.physics.fixed, nu=0.3), E, rho), 10)
        assert math.sqrt(r.below) / TWO > 0.02                                                   # counted beyond the band
        return r.frequency
    before = frequencies(s, free.xphys)
    wide = [0.85 * before[1], 1.15 * before[1]]
    cfg["constraints"] = [{"response": "volume", "upper": 0.5}, {"response": {"type": "excluded_band", "band": wide, "n_modes": 6}}]
    s2 = build_setup(cfg).study
    after = frequencies(s2, s2.run(max_iter=60, x0=free.x).xphys)                                # the design without it to begin with
    print("BD4 inside", inside, "clear", clear, "derivative", err, "one mode to begin with", few - many, "band", wide, "before", before[:4], "after", after[:4])
    assert inside > 0.5 and clear < 0 and abs(err) <= 1e-6 and abs(few - many) <= 1e-12 and wide[0] < before[1] < wide[1]
    assert not ((after > wide[0] * 1.002) & (after < wide[1] * 0.998)).any() and after[0] >= 0.7 * before[0]


def test_bd5_stress() -> None:
    """The stress over a band against full solutions at 4000 frequencies, and its derivative."""
    m, X = model((10, 4), Damping(0.03))
    rng = RNG(4)
    x, v = rng.uniform(0.4, 0.9, m.domain.ne), rng.normal(size=m.domain.ne)
    f, F = natural(m, x), loads(m, X)[:, :1]
    band = [0.6 * f[0], 1.1 * f[1]]
    r = BandStress(m, band, 1.0, 8.0, most=1, rtol=1e-6)
    J, g = evaluate(r, m, x, F, True)
    fd = slope(lambda y: evaluate(r, m, y, F)[0], x, v, 2e-4)
    at, v0 = r.found[0]

    def field(q: float) -> np.ndarray:
        U = m.solve_numpy(x ** 3, x, F, [TWO * q])[:, 0, 0]
        s = np.stack([centroid_stress(m.domain, torch.from_numpy(p), 0.3).numpy()[:, :, 0] for p in (U.real, U.imag)])
        return np.asarray(cycle_peak(s[0] + 1j * s[1], von_mises_form(3)) * np.sqrt(x))
    best = max(float((field(q) ** 8).sum() ** (1 / 8)) for q in np.concatenate([np.linspace(*band, 400), np.linspace(0.999 * at, 1.001 * at, 21)]))
    own = field(at)
    print("BD5 value", J / best - 1, "largest element over the sum", own.max() / J, "derivative", float(g @ v) / fd - 1, "at", at / f[0], v0 / J - 1)
    assert abs(J / best - 1) <= 1e-6 and abs(float(g @ v) / fd - 1) <= 1e-5 and 0.5 <= own.max() / J <= 1


def test_bd6_the_highest_frequency_is_not_the_best_design() -> None:
    """A console on a shaking base, for a band around its best first frequency: the design with the highest first frequency
    against the one with the smallest peak of the tip acceleration, both as 0/1 designs of one volume. A measurement with a limit."""
    base: dict[str, Any] = {
        "domain": {"type": "box", "shape": [40, 16], "keep": [{"type": "box", "lo": [36, 6], "hi": [40, 10]}]}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0},
        "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
        "chain": [{"type": "density_filter", "rmin": 1.8}, {"type": "heaviside_projection", "beta": 4.0}], "interpolation": {"type": "two_range_simp"},
        "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma", "run": {"max_iter": 60}}
    pad = {"type": "in_box", "lo": [36, 6], "hi": [40, 10]}                                        # a payload of a fifth of the structure
    s = build_setup({**base, "physics": {"type": "modal", "n_modes": 4, "added_mass": 64.0, "added_mass_at": pad}, "objective": {"type": "maximize", "response": {"type": "min_eigenvalue_ks", "n_modes": 3}}}).study


    def solid(res: Any, d: Domain) -> np.ndarray:                                              # 0/1, without loose pieces
        return np.asarray(largest_component(np.asarray(binarize(res.xphys, d, 0.5)) > 0.5), float)
    high = solid(s.run(max_iter=60), s.domain)

    def check(z: np.ndarray, band: list[float] | None = None) -> dict[str, float]:
        d = s.domain
        t = torch.as_tensor(z)
        E, rho = s.interp(t).numpy().ravel(), z.ravel()
        carry = Modal(d, s.physics.fixed, nu=0.3)
        carry.point_mass[:] = s.physics.point_mass
        q = structural_model(carry, E, rho)
        r = FrequencyResponse(q, Damping(0.03).modulus)
        out = {"f1": float(modal_analysis(q, 2).frequency[0])}
        X = np.asarray(d.node_coords())
        tip = int(np.flatnonzero((X[:, 0] == 40) & (X[:, 1] == 8))[0])
        F = np.zeros(d.ndof)
        F[2 * tip + 1] = 1.0
        out["static"] = float(Modal(d, s.physics.fixed, nu=0.3).static(E, F[q.free]) @ F[q.free])
        if band:
            p = band_peak(r, None, [2 * tip + 1], TWO * band[0], TWO * band[1], "acceleration", base=[0.0, 1.0], rtol=1e-3)
            out["largest acceleration"], out["at"] = p.upper, p.at / TWO
        return out
    f = check(high)["f1"]
    band = [0.7 * f, 1.4 * f]
    tip = {"type": "point", "at": ["max", "mid"]}
    limit = 4.0 * check(high)["static"]
    quiet = build_setup({**base, "physics": "elasticity", "load_cases": [{"loads": [{"type": "force", "where": tip, "force": [0.0, 1.0]}]}],
                         "objective": {"type": "band_peak", "band": band, "where": tip, "direction": "y", "base": "y", "kind": "acceleration", "loss_factor": 0.03,
                                       "added_mass": 64.0, "added_mass_at": pad},
                         "constraints": [{"response": "volume", "upper": 0.5}, {"response": "compliance", "upper": limit}]}).study
    z = solid(quiet.run(max_iter=60), quiet.domain)
    rows = {"highest frequency": check(high, band), "smallest peak": check(z, band)}
    print("BD6 band", band, "volumes", high.mean(), z.mean(), rows)
    assert rows["smallest peak"]["largest acceleration"] <= 0.5 * rows["highest frequency"]["largest acceleration"]
    assert rows["smallest peak"]["f1"] < rows["highest frequency"]["f1"] and rows["smallest peak"]["static"] <= 1.3 * limit


def test_bd7_from_a_file(tmp_path: Any) -> None:
    tip = {"type": "point", "at": ["max", "mid"]}
    cfg = {"domain": {"type": "box", "shape": [16, 8]}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0},
           "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
           "load_cases": [{"loads": [{"type": "force", "where": tip, "force": [0.0, -1.0]}]}],
           "chain": [{"type": "density_filter", "rmin": 1.5}], "optimizer": "mma", "run": {"max_iter": 4},
           "objective": {"type": "band_rms", "band": [0.001, 0.02], "spectrum": [[0.001, 1.0], [0.02, 1.0]]},
           "constraints": [{"response": "volume", "upper": 0.5}, {"response": {"type": "band_stress", "band": [0.001, 0.02]}, "upper": 1e6},
                           {"response": {"type": "band_peak", "band": [[0.001, 0.01], [0.015, 0.02]], "where": tip, "direction": "y"}, "upper": 1e9}],
           "post": [{"type": "frequency_response", "band": [0.001, 0.02], "watch_at": tip, "watch": "y", "force_at": tip, "force": "y"},
                    {"type": "frequency_response", "band": [0.001, 0.02], "watch_at": tip, "watch": "y", "base": "y", "limit": 1e-3}]}
    setup = build_setup(cfg)
    res = setup.study.run(max_iter=4)
    a = setup.post[0][1](res, setup.study, tmp_path)
    first = json.loads((tmp_path / "frequency_response.json").read_text(encoding="utf-8"))
    curve = np.loadtxt(tmp_path / "frequency_response.csv", delimiter=",", skiprows=1)
    b = setup.post[1][1](res, setup.study, tmp_path)
    print("BD7", a["summary"], "|", b["summary"], "|", a["resonances"][0], a["antiresonances_hz"])
    assert first["lower"] <= first["largest"] <= first["upper"] and curve[:, 1].max() <= first["upper"] and curve.shape == (400, 3)
    assert b["passed"] is False and len(a["resonances"]) >= 1 and res.history["f0"][-1] < res.history["f0"][0]


def test_bd8_refusals() -> None:
    m, _ = model((4, 2), Damping(0.02))
    with pytest.raises(ValueError, match="needs damping"):
        BandPeak(model((4, 2), Damping())[0], [0.1, 0.2])
    with pytest.raises(ValueError, match="needs load cases"):
        evaluate(BandPeak(m, [0.01, 0.02]), m, np.ones(8), None)
    with pytest.raises(ValueError, match="case weights"):
        evaluate(BandPeak(m, [0.01, 0.02], case_weights=[1.0, 2.0]), m, np.ones(8), np.ones((m.domain.ndof, 1)))
    for bad in (lambda: BandPeak(m, [0.2, 0.1]), lambda: BandPeak(m, [0.1, 0.2], kind="jerk"), lambda: BandPeak(m, [0.1, 0.2], base=np.array([0, 1.0])),
                lambda: BandPeak(m, [0.1, 0.2], 0.5), lambda: BandStress(m, [0.1, 0.2], P=0.5), lambda: ExcludedBand((0.2, 0.1)), lambda: ExcludedBand((0.1, 0.2), 0)):
        with pytest.raises(ValueError):
            bad()
