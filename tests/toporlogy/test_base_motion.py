"""Shock spectra and structures on supports that move (docs/foundations/prereg/SD9_base_motion.md)."""
from __future__ import annotations

import functools
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.linalg import eigh, expm
from test_laminate_study import held

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.random_vibration import PSD, sdof_rms, sdof_transmissibility
from toporlogy.core.shock import combine_modes, half_sine, largest_displacement, oscillator_history, shock_spectrum
from toporlogy.fem.base_motion import BaseMotion, base_motion
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import flat_rectangle

sys.path.insert(0, str(Path(__file__).parents[2] / "examples" / "foundations"))
import composite_panel as cp  # noqa: E402

UP = np.array([0.0, 0.0, 1.0])


def _half_sine(ft: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Largest answer during and after a half-sine pulse without damping, over its peak; ft = frequency × duration."""
    b = 1.0 / (2.0 * ft)
    after = np.abs(2.0 * b * np.cos(np.pi / (2.0 * b)) / (1.0 - b * b))
    during = []
    for x in b:
        t = np.linspace(0.0, np.pi, 200001)                                                         # Ωt
        n = np.arange(1, 200)
        at = np.concatenate([2 * np.pi * n * x / (1 + x), 2 * np.pi * n * x / abs(1 - x), [np.pi]])    # cos Ωt = cos ωt
        at = at[at <= np.pi]
        during.append(np.abs((np.sin(at) - x * np.sin(at / x)) / (1 - x * x)).max())
        assert during[-1] >= np.abs((np.sin(t) - x * np.sin(t / x)) / (1 - x * x)).max() - 1e-9
    return np.array(during), after


def test_bm1_spectrum_of_two_pulses() -> None:
    """Closed forms without damping; with damping against the exponential of a matrix; control: too few points."""
    ft, T = np.array([0.1, 0.2, 0.35, 0.6, 0.81, 1.2, 1.9, 3.3, 5.7, 10.0]), 0.011
    a = half_sine(30.0, T, T / 2000)
    during, after = _half_sine(ft)
    err = {k: float(np.abs(shock_spectrum(a, T / 2000, ft / T, np.inf, k) / 30.0 - v).max())
           for k, v in (("primary", during), ("residual", after), ("largest", np.maximum(during, after)))}
    box = shock_spectrum(np.full(21, 5.0), T / 20, ft / T, np.inf)
    step = np.where(ft < 0.5, 2 * np.abs(np.sin(np.pi * ft)), 2.0)
    err["rectangle"] = float(np.abs(box / 5.0 / step - 1).max())
    rng, worst = np.random.default_rng(2), 0.0
    x, dt = rng.normal(size=40), 1e-3
    for f, Q in ((13.0, 10.0), (90.0, 25.0), (260.0, 0.9)):
        w, z = 2 * np.pi * f, 0.5 / Q
        A = np.zeros((4, 4))                                                    # z, z′, a, a′ within a step
        A[0, 1], A[1, :3], A[2, 3] = 1.0, (-w * w, -2 * z * w, -1.0), 1.0
        s, states = np.zeros(4), [np.zeros(2)]
        for n in range(39):
            s = expm(A * dt) @ np.r_[s[:2], x[n], (x[n + 1] - x[n]) / dt]
            states.append(s[:2])
        S = np.array(states)
        rel, abso = oscillator_history(x, dt, f, Q)
        ref = -(w * w * S[:, 0] + 2 * z * w * S[:, 1])
        worst = max(worst, float(np.abs(rel - S[:, 0]).max() / np.abs(S[:, 0]).max()), float(np.abs(abso - ref).max() / np.abs(ref).max()))
    coarse = float(np.abs(shock_spectrum(a[::100], T / 20, ft / T, np.inf, per_cycle=10) / shock_spectrum(a[::100], T / 20, ft / T, np.inf) - 1).max())
    print("BM1", err, "against the matrix exponential", worst, "control", coarse)
    assert max(err.values()) <= 1e-3 and worst <= 1e-10 and coarse >= 5e-3


def test_bm2_limits_and_signs() -> None:
    """Slow oscillators see the change of velocity, 2πf ΔV; stiff ones the acceleration itself."""
    a, dt = half_sine(100.0, 0.002, 2e-6), 2e-6
    dv = 100.0 * 0.002 * 2 / np.pi
    slow = shock_spectrum(a, dt, [2.0, 5.0], np.inf) / (2 * np.pi * np.array([2.0, 5.0]) * dv) - 1
    stiff = shock_spectrum(a, dt, [2e4], 10.0)[0] / 100.0 - 1
    x = np.r_[0.0, np.random.default_rng(4).normal(size=60), 0.0]
    f = np.array([20.0, 90.0, 300.0])
    p, n = (shock_spectrum(x, 1e-3, f, 10.0, k) for k in ("positive", "negative"))
    m, q = (shock_spectrum(-x, 1e-3, f, 10.0, k) for k in ("positive", "negative"))
    big = shock_spectrum(x, 1e-3, f, 10.0)
    print("BM2 slow", slow, "stiff", stiff)
    assert np.abs(slow).max() <= 2e-3 and abs(stiff) <= 0.02
    assert np.array_equal(p, q) and np.array_equal(n, m) and np.array_equal(big, np.maximum(p, n))
    assert combine_modes([3.0, -4.0], "abs") == 7.0 and combine_modes([3.0, 4.0]) == 5.0
    assert combine_modes([3.0, 4.0, 12.0], "nrl") == 17.0


def test_bm3_one_oscillator() -> None:
    """A single mass on a spring through the general module."""
    f0, z, m = 80.0, 0.04, 2.5
    k = m * (2 * np.pi * f0) ** 2
    b = base_motion(lambda v: v / k, np.array([[m]]), np.ones(1), np.arange(1), np.array([k / m]), np.array([[m ** -0.5]]), z)
    f, psd = np.array([1.0, 40.0, 79.0, 80.0, 95.0, 400.0]), PSD((20.0, 80.0, 500.0), (0.01, 0.05, 0.02))
    H = b.acceleration @ b.coordinates(f)[1]
    e1 = float(np.abs(np.abs(H[0]) ** 2 / sdof_transmissibility(f, f0, z) - 1).max())
    e2 = float(b.rms(psd, 4000)[1][0] / sdof_rms(psd, f0, z, 8000) - 1)
    x = np.random.default_rng(0).normal(size=300)
    rel, abso = oscillator_history(x, 1e-3, f0, 0.5 / z)
    e3 = max(float(np.abs(b.history(x, 1e-3, [0])[0] - abso).max()), float(np.abs(b.history(x, 1e-3, [0], "displacement")[0] - rel).max()))
    u, a = b.shock(x, 1e-3, "abs")
    print("BM3", e1, e2, e3, "masses", b.effective_mass, b.total_mass)
    assert e1 <= 1e-12 and abs(e2) <= 1e-3 and e3 <= 1e-12 and b.effective_mass[0] == pytest.approx(m, rel=1e-13)
    assert a[0] == pytest.approx(shock_spectrum(x, 1e-3, [f0], 0.5 / z)[0], rel=1e-9)
    assert u[0] == pytest.approx(largest_displacement(x, 1e-3, [f0], 0.5 / z)[0], rel=1e-9)


# ------------------------------------------------------------------------------------------------- the panel
@functools.cache
def panel() -> tuple[LaminatedShell, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The satellite panel with held edges on 12 × 8 facets: shell, C, I, K and M of the free degrees of freedom, box."""
    p = cp.Panel(12)
    m, q = cp.laid(p, (45.0, -45.0, 0.0, 90.0), 19.0, True)
    s = m.state(q)
    C, I = m.elements(s.C).numpy(), m.elements(s.I).numpy()                                         # type: ignore[arg-type]
    K, M = m.shell.factorized(1.0, C)[0].toarray(), m.shell.mass_matrix(1.0, I).toarray()
    return m.shell, C, I, K, M, 6 * p.box + 2


def full_model(zeta: float) -> BaseMotion:
    """All modes that have a mass."""
    sh, _, _, K, M, _ = panel()
    mu, v = eigh(M[np.ix_(sh.free, sh.free)], K)
    on = mu > 1e-12 * mu.max()
    lam = 1.0 / mu[on][::-1]
    phi = v[:, on][:, ::-1] * np.sqrt(lam)
    return base_motion(lambda b: np.linalg.solve(K, b), M, np.tile(np.r_[UP, 0, 0, 0], sh.mesh.nn), sh.free, lam, phi, zeta)


def test_bm4_masses_and_slow_motion() -> None:
    """Effective masses of all modes and the part of the supports against the whole mass; a slow base is followed exactly
    with one mode and the rest."""
    every, (sh, C, I, K, M, _) = full_model(0.05), panel()
    r, dev = np.tile(np.r_[UP, 0, 0, 0], sh.mesh.nn), []
    free, fix = sh.free, np.setdiff1d(np.arange(sh.ndof), sh.free)
    link = M[np.ix_(free, fix)] @ r[fix]                                    # condensation of the free nodes on the supports
    direct = r[fix] @ M[np.ix_(fix, fix)] @ r[fix] - link @ np.linalg.lstsq(M[np.ix_(free, free)], link, rcond=1e-13)[0]
    whole = float(r @ M @ r)
    total = float(abs((every.effective_mass.sum() + direct) / whole - 1))
    static = np.zeros(sh.ndof)
    static[sh.free] = -np.linalg.solve(K, (M @ r)[sh.free])
    for k in (1, 6):
        b = sh.base_motion(UP, k, 0.05, C, I)
        qu, qa = b.coordinates(1e-3)
        dev += [float(np.abs((b.displacement @ qu)[:, 0].real - static).max() / np.abs(static).max()),
                float(np.abs(np.abs(b.acceleration @ qa)[:, 0] - np.abs(r)).max())]
    print("BM4 sum of the effective masses", total, "on the supports", direct / whole, "slow motion", dev, "first share",
          every.effective_mass[0] / every.total_mass)
    assert total <= 1e-10 and max(dev) <= 1e-8 and 0.0 < direct / whole < 0.02
    assert every.total_mass == pytest.approx(cp.BOX_MASS + cp.A * cp.B * (8 * cp.PLY_T * 1.57e-9 + 19 * 5e-11), rel=1e-9)


def test_bm5_frequency_response_with_few_modes() -> None:
    """Six modes and the rest against the solution of the whole system with the damping of these modes; control: without
    the rest. Displacement and acceleration of the box and of a node near a corner."""
    sh, C, I, K, M, box = panel()
    b = sh.base_motion(UP, 6, 0.05, C, I)
    free, r = sh.free, np.tile(np.r_[UP, 0, 0, 0], sh.mesh.nn)
    Mf = M[np.ix_(free, free)]
    w, modes = sh.modes(6, C=C, I=I)
    phi = modes[free]
    D = (Mf @ phi) @ np.diag(2 * 0.05 * w) @ (Mf @ phi).T
    f = np.array([10.0, 40.0, 58.0, 63.0, 70.0, 100.0, 150.0, 0.5 * b.frequency[-1]])
    far = 6 * int(np.argmin(np.abs(sh.mesh.nodes[:, 0] - 66.7) + np.abs(sh.mesh.nodes[:, 1] - 62.5))) + 2
    rows = np.r_[box[len(box) // 2], far]
    ref_u, ref_a = [], []
    for v in 2 * np.pi * f:
        u = np.zeros(sh.ndof, complex)
        u[free] = np.linalg.solve(K - v ** 2 * Mf + 1j * v * D, -(M @ r)[free].astype(complex))
        ref_u.append(u[rows])
        ref_a.append((r - v ** 2 * u)[rows])
    U, A = np.array(ref_u).T, np.array(ref_a).T
    qu, qa = b.coordinates(f)
    err, control = [], []
    for shapes, q, ref in ((b.displacement[rows], qu, U), (b.acceleration[rows], qa, A)):
        err.append(np.abs(shapes @ q - ref) / np.abs(ref))
        control.append(np.abs(shapes[:, :-1] @ q[:-1] - ref) / np.abs(ref))
    print("BM5 frequencies", np.round(b.frequency, 1), "with the rest", [np.round(e, 5) for e in err], "without", [np.round(c, 3) for c in control])
    assert max(float(e.max()) for e in err) <= 0.05 and max(float(e[:, :6].max()) for e in err) <= 0.01
    assert max(float(c[1].max()) for c in control) >= 0.2


def test_bm6_random_vibration_of_the_panel() -> None:
    """Six modes and the rest against all modes; Miles' equation for the box."""
    sh, C, I, _, _, box = panel()
    psd = PSD((20.0, 50.0, 800.0, 2000.0), (0.01, 0.04, 0.04, 0.01))
    few, every = sh.base_motion(UP, 8, 0.05, C, I), full_model(0.05)
    a, b = few.rms(psd, 1500), every.rms(psd, 1500)
    miles = float(np.sqrt(np.pi / 2 * few.frequency[0] * 10 * 0.04))
    print("BM6 box, g rms", a[1][box].max(), b[1][box].max(), "Miles", miles, "displacement", a[0][box].max() * cp.G0, b[0][box].max() * cp.G0)
    assert abs(a[1][box].max() / b[1][box].max() - 1) <= 0.02 and abs(a[0][box].max() / b[0][box].max() - 1) <= 0.01
    assert abs(a[1][box].max() / miles - 1) <= 0.15


@pytest.mark.parametrize("duration", [0.011, 0.002])
def test_bm7_shock_of_the_panel(duration: float) -> None:
    """History from eight modes and the rest against all modes; the rules for the largest value."""
    sh, C, I, _, _, box = panel()
    dt = duration / 200
    a = np.r_[half_sine(10.0, duration, dt), np.zeros(1600)]
    few, every = sh.base_motion(UP, 8, 0.05, C, I), full_model(0.05)
    h, H = few.history(a, dt, box), every.history(a, dt, box)
    peak = float(np.abs(H).max())
    rules = {k: float(few.shock(a, dt, k)[1][box].max()) for k in ("abs", "srss", "nrl")}
    print("BM7", duration, "peak", peak, "few modes", float(np.abs(h).max()) / peak - 1, "rules", {k: round(v / peak, 3) for k, v in rules.items()})
    assert abs(float(np.abs(h).max()) / peak - 1) <= 0.02 and rules["abs"] >= peak * 0.999
    assert rules["srss"] <= rules["nrl"] <= rules["abs"] and rules["srss"] >= 0.7 * peak


def test_bm8_refusals() -> None:
    for bad in (([1.0], 1e-3), ([1.0, np.nan], 1e-3), ([1.0, 2.0], 0.0)):
        with pytest.raises(ValueError, match="at least two finite samples"):
            shock_spectrum(*bad, 10.0)
    for kw in ({"Q": 0.5}, {"part": "both"}, {"per_cycle": 5}):
        with pytest.raises(ValueError, match="are required"):
            shock_spectrum([0.0, 1.0], 1e-3, 10.0, **kw)                                             # type: ignore[arg-type]
    with pytest.raises(ValueError, match="multiple of dt"):
        half_sine(1.0, 0.01, 0.003)
    with pytest.raises(ValueError, match="rule out of"):
        combine_modes([1.0], "cqc")
    mesh = flat_rectangle(10.0, 10.0, 2, 2)
    sh = LaminatedShell(mesh, LaminateSection.isotropic(1e5, 0.3, 1.0, rho=1e-9), held(mesh, {"left": tuple(range(6))}))
    with pytest.raises(ValueError, match="damping ratios"):
        sh.base_motion(UP, 2, 1.0)
    with pytest.raises(ValueError, match="acceleration | displacement"):
        sh.base_motion(UP, 2).history([0.0, 1.0], 1e-3, [0], "velocity")


def test_bm9_the_panel_of_the_example() -> None:
    """The strengths with the acceleration of the box instead of the 20 g for which the panel was sized."""
    p, half = cp.Panel(12), (45.0, -45.0, 0.0, 90.0)
    v: dict[str, Any] = cp.vibration(p, half, 19.0)
    sized = {k: x for k, x in cp.all_margins(p, half, 19.0).items() if k != "frequency"}
    print("BM9", v, "smallest with 20 g", min(sized.values()))
    assert v["box_3_sigma_g"] == pytest.approx(3 * v["box_rms_g"], rel=1e-12) and v["shock_box_g"] <= v["shock_bound_g"]
    assert (v["acceleration_g"] > cp.ACC) == (v["margin"] < min(sized.values())) and v["margin"] >= 1.0


def test_bm10_a_face_that_moves_with_a_body() -> None:
    """Found by demonstrator A (docs/foundations/prereg/FD_V08_demonstrators.md): a rigid face with a mass at a point beside it. All modes against the
    solution with the whole matrices, and the whole mass; the stress of the sheet and the motion of the box came out as if the box stood still."""
    from toporlogy.fem.mesh.mesh import box
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    from toporlogy.fem.modal_analysis import structural_model
    m = ElasticModel(box(3, 1, 1, 60.0, 10.0, 5.0, "H8"), Elastic(70e3, 0.33, rho=2.7e-9)).fix("left")
    m.remote("P", "right", [80.0, 5.0, 12.0]).mass_remote("P", 2e-4, 0.05)
    s, p = structural_model(m), m.points["P"].first
    assert s.follow is not None and p not in s.free
    K, M = s.K.toarray(), s.M.toarray()
    lam, Phi = eigh(K, M)
    f = np.array([1.0, 60.0, 0.5 * (np.sqrt(lam[2]) + np.sqrt(lam[3])) / (2 * np.pi)])
    off = []
    for axis in range(3):
        r = s.rigid()[:, axis]
        b = base_motion(lambda q: np.linalg.solve(K, q), s.whole, r, s.free, lam, Phi, 0.0, s.follow)
        qu, qa = b.coordinates(f)
        for i, w in enumerate(2 * np.pi * f):
            u = np.asarray(s.follow @ np.linalg.solve(K - w ** 2 * M, -(s.follow.T @ (s.whole @ r))))
            off.append(float(np.abs(b.displacement @ qu[:, i] - u).max() / np.abs(u).max()))
            off.append(float(np.abs(b.acceleration @ qa[:, i] - (r - w ** 2 * u)).max() / np.abs(r - w ** 2 * u).max()))
        moved = abs(float((b.acceleration @ qa[:, 1])[p + axis]) - 1.0)
        assert b.total_mass == pytest.approx(60 * 10 * 5 * 2.7e-9 + 2e-4, rel=1e-9) and moved > 1e-6
    print("BM10", max(off), "Hz", np.sqrt(lam[:3]) / 2 / np.pi)
    assert max(off) < 1e-9
