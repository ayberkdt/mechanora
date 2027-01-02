"""DY19: fatigue under stresses in more than one direction, random stresses and design for a number of cycles (prereg DY19_fatigue.md)."""
from __future__ import annotations

import json
import math
from functools import lru_cache
from itertools import combinations
from typing import Any

import numpy as np
import pytest
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.critical_plane import EnduranceLimits, directions, invariant_amplitudes, smallest_ball, strain_parameters, worst_plane
from toporlogy.core.cross_spectra import CrossSpectra
from toporlogy.core.domain import Domain
from toporlogy.core.fatigue import rainflow
from toporlogy.core.random_vibration import PSD, gaussian_history, spectral_moments
from toporlogy.core.spectral_fatigue import METHODS, ORDERS, damage_rate, plane_damage, resolved_normal, resolved_shear, spectral_moment_matrices
from toporlogy.core.tensor import random_rotations
from toporlogy.fem.body_motion import rigid_motions
from toporlogy.fem.frequency_response import FrequencyResponse
from toporlogy.fem.modal import Modal
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.fem.multi_axis_random import MultiAxisRandom
from toporlogy.fem.transient import TransientResponse
from toporlogy.optimization.fatigue import FatigueIndex
from toporlogy.optimization.responses import EvalContext
from toporlogy.optimization.stress import centroid_stress

RNG = np.random.default_rng
IJ = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
T = 2 * np.pi * np.arange(720) / 720


def history(mean: Any, c: Any, s: Any, n: int = 720) -> np.ndarray:
    """(n, 6): mean + c cos + s sin."""
    t = 2 * np.pi * np.arange(n) / n
    return np.asarray(mean, float) + np.outer(np.cos(t), np.asarray(c, float)) + np.outer(np.sin(t), np.asarray(s, float))


def tensor(v: np.ndarray) -> np.ndarray:
    A = np.zeros((*v.shape[:-1], 3, 3))
    for i, (a, b) in enumerate(IJ):
        A[..., a, b] = A[..., b, a] = v[..., i]
    return A


def turned(h: np.ndarray, R: np.ndarray) -> np.ndarray:
    A = np.einsum("ai,tij,bj->tab", R, tensor(h), R)
    return np.stack([A[:, a, b] for a, b in IJ], axis=1)


def ellipse_planes(mean: np.ndarray, c: np.ndarray, s: np.ndarray, n: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(shear amplitude, largest normal stress) for sinusoidal stresses in closed form: the path is an ellipse."""
    M, C, S = (tensor(np.asarray(v, float)) @ n.T for v in (mean, c, s))                                         # (3, planes)
    sn = [np.einsum("ip,pi->p", v, n) for v in (M, C, S)]
    a, b = C - sn[1] * n.T, S - sn[2] * n.T
    p, q, r = (a * a).sum(0), (b * b).sum(0), (a * b).sum(0)
    return np.sqrt(0.5 * (p + q) + np.sqrt(0.25 * (p - q) ** 2 + r * r)), sn[0] + np.hypot(sn[1], sn[2])


def test_fa1_smallest_ball() -> None:
    """Against all balls through two to d + 1 points; a triangle whose longest chord says 13 % less; an ellipse."""
    worst, rng = 0.0, RNG(0)
    for d in (2, 3, 5):
        for _ in range(40):
            P = rng.normal(size=(9, d)) * rng.uniform(0.01, 1, d) + 100 * rng.normal(size=d)
            c, r = smallest_ball(P)
            best = math.inf
            for m in range(2, d + 2):
                for I in combinations(range(9), m):
                    Q = P[list(I)]
                    B = (Q[1:] - Q[0]).T
                    x = np.linalg.lstsq(2 * B.T @ B, (B * B).sum(0), rcond=None)[0]
                    o = Q[0] + B @ x
                    R = float(np.linalg.norm(Q[0] - o))
                    if best > R and np.linalg.norm(P - o, axis=1).max() <= R * (1 + 1e-9):
                        best = R
            worst = max(worst, abs(r / best - 1), float(np.linalg.norm(P - c, axis=1).max() / r - 1))
    a = 2 * np.pi * np.arange(3) / 3
    three = smallest_ball(np.column_stack([np.cos(a), np.sin(a)]))[1]
    el = smallest_ball(np.column_stack([3 * np.cos(T), 0.5 * np.sin(T)]) @ np.linalg.qr(rng.normal(size=(2, 2)))[0])[1]
    print("FA1 against all subsets", worst, "triangle over half its side", three / (math.sqrt(3) / 2), "ellipse", el / 3 - 1, "one point", smallest_ball(np.ones((4, 2)))[1])
    assert worst <= 1e-10 and abs(three - 1) <= 1e-12 and abs(el / 3 - 1) <= 1e-12


def test_fa2_criteria_in_closed_form() -> None:
    """The two tests that calibrate them; bending with torsion in phase and a quarter period apart; other axes; what cannot be calibrated."""
    f, t, f0 = 300.0, 190.0, 220.0
    L = EnduranceLimits(f, t, f0)
    x, z = np.array([1.0, 0, 0, 0, 0, 0]), np.array([0, 0, 0, 0, 0, 1.0])
    zero = np.zeros(6)
    tension, torsion, pulsating = history(zero, f * x, zero), history(zero, t * z, zero), history(f0 * x, f0 * x, zero)
    one = {k: (fn(tension) if k != "sines" else fn(pulsating), fn(torsion)) for k, fn in (("findley", lambda h: L.findley(h)[0]), ("crossland", L.crossland), ("dang van", L.dang_van), ("sines", L.sines))}
    c = 2 * t / f - 1
    k = c / math.sqrt(1 - c * c)
    s, q = 200.0, 90.0
    both = history(zero, s * x + q * z, zero)
    R = math.hypot(s / 2, q)
    want = (k * s / 2 + math.hypot(1, k) * R) / (t * math.hypot(1, k)), (math.sqrt(s * s / 3 + q * q) + (3 * t / f - math.sqrt(3)) * s / 3) / t, (R + 3 * (t / f - 0.5) * s / 3) / t
    got = L.findley(both)[0], L.crossland(both), L.dang_van(both)
    apart = invariant_amplitudes(history(zero, s * x, q * z))[0], max(s / math.sqrt(3), q)
    move = 0.0
    h = history([50, 10, 0, 5, 0, 20], s * x + 30 * np.eye(6)[1], q * z + 40 * np.eye(6)[4])
    ref = L.findley(h)[0], L.crossland(h), L.dang_van(h), L.sines(h)
    for Q in random_rotations(3, RNG(1)):
        v = turned(h, Q)
        move = max(move, *(abs(a / b - 1) for a, b in zip((L.findley(v)[0], L.crossland(v), L.dang_van(v), L.sines(v)), ref, strict=True)))
    print("FA2 calibration (tension, torsion)", one, "in phase", [a / b - 1 for a, b in zip(got, want, strict=True)], "a quarter apart", apart[0] / apart[1] - 1, "other axes", move)
    assert max(abs(a - 1) for v in one.values() for a in v) <= 1e-5 and max(abs(a / b - 1) for a, b in zip(got, want, strict=True)) <= 1e-6 and abs(apart[0] / apart[1] - 1) <= 1e-9 and move <= 1e-6
    with pytest.raises(ValueError, match="1/2 <= t/f"):
        EnduranceLimits(300.0, 140.0).findley(tension)
    with pytest.raises(ValueError, match="tension from zero"):
        EnduranceLimits(300.0, 190.0).sines(tension)


def test_fa3_no_worse_plane() -> None:
    """Stresses out of phase with a mean: the plane that the search finds against 800 000 planes in closed form (the path of a sinusoidal
    stress is an ellipse); what a grid of planes 10 degrees apart misses."""
    rng, out, coarse = RNG(2), [], []
    a = np.radians(np.arange(0, 180, 10))
    th, ph = np.meshgrid(np.radians(np.arange(5, 90, 10)), np.concatenate([a, a + math.pi]))
    G = np.column_stack([(np.sin(th) * np.cos(ph)).ravel(), (np.sin(th) * np.sin(ph)).ravel(), np.cos(th).ravel()])
    for _ in range(6):
        m, c, s = (rng.normal(size=6) * v for v in (0.3, 1.0, 1.0))
        k = float(rng.uniform(0.1, 0.6))
        v, p = worst_plane(history(m, c, s, 4320), lambda x, k=k: x.shear + k * x.normal_max)
        n = rng.normal(size=(800_000, 3))
        n /= np.linalg.norm(n, axis=1)[:, None]
        ta, sn = ellipse_planes(m, c, s, n)
        one = ellipse_planes(m, c, s, p.normal[None])
        ta2, sn2 = ellipse_planes(m, c, s, G)
        out.append((v / float((ta + k * sn).max()) - 1, p.shear / float(one[0][0]) - 1, p.normal_max / float(one[1][0]) - 1))
        coarse.append(1 - float((ta2 + k * sn2).max()) / v)
    print("FA3 (found over the best of 800 000, shear amplitude, normal stress on it)", out, "missed by 10 degrees", max(coarse), "directions", len(directions(25)))
    assert all(v[0] >= -1e-6 and v[0] <= 2e-4 and abs(v[1]) <= 1e-5 and abs(v[2]) <= 1e-5 for v in out)


def test_fa4_strains() -> None:
    """Brown–Miller and Fatemi–Socie for tension and torsion in closed form."""
    e, nu, E, g = 0.004, 0.33, 2e5, 0.006
    G = E / (2 * (1 + nu))
    strain, stress = history(np.zeros(6), e * np.array([1, -nu, -nu, 0, 0, 0]), np.zeros(6)), history(np.zeros(6), E * e * np.eye(6)[0], np.zeros(6))
    bm, fs = strain_parameters(strain, stress, 400.0, 1.0, 1.0)
    # plane at the angle a to the axis: gamma_a = (1 + nu) e sin 2a, normal strain amplitude e (cos² a − nu sin² a)
    a = np.linspace(0, np.pi / 2, 200_001)
    want = float(((1 + nu) * e * np.sin(2 * a) + 2 * e * (np.cos(a) ** 2 - nu * np.sin(a) ** 2)).max()), float(((1 + nu) * e * np.sin(2 * a) * (1 + E * e * np.cos(a) ** 2 / 400)).max())
    twist = strain_parameters(history(np.zeros(6), g * np.eye(6)[5], np.zeros(6)), history(np.zeros(6), G * g * np.eye(6)[5], np.zeros(6)), 400.0, 0.0, 0.0)
    print("FA4 tension", bm / want[0] - 1, fs / want[1] - 1, "torsion", twist[0] / g - 1, twist[1] / g - 1)
    assert max(abs(bm / want[0] - 1), abs(fs / want[1] - 1), abs(twist[0] / g - 1), abs(twist[1] / g - 1)) <= 1e-5


def counted(x: np.ndarray, k: float) -> float:
    r = rainflow(x)
    return float((r.count * r.range ** k).sum())


def spectra_and_counts(ks: tuple[float, ...], more: bool = False) -> dict[str, dict[str, Any]]:
    """Spectral over counted damage of 16 records of 400 s for three spectra (``more``: for six others)."""
    f = np.linspace(0.05, 30, 4000)

    def peak(c: float, z: float = 0.1) -> np.ndarray:
        return 1 / ((1 - (f / c) ** 2) ** 2 + (z * f / c) ** 2)
    shapes = {"resonance": peak(5, 0.04), "flat band": np.where((f > 1) & (f < 20), 1.0, 0.0), "two peaks": peak(2) + 0.05 * peak(15)}
    if more:
        shapes = {"small second peak": peak(2) + 0.005 * peak(15), "large second peak": peak(2) + 0.3 * peak(15), "close peaks": peak(3) + 0.3 * peak(6),
                  "three peaks": peak(1.5) + 0.1 * peak(6) + 0.02 * peak(20), "low pass": np.where(f < 10, 1.0, 0.0), "1/f^2": np.where(f > 0.5, f ** -2.0, 0.0)}
    out = {}
    for name, S in shapes.items():
        m = spectral_moments(f, S, ORDERS)
        sigma = math.sqrt(m[0])
        got = np.array([[counted(gaussian_history(lambda q, S=S: np.interp(q, f, S, left=0.0, right=0.0), 400.0, 1 / 600, seed)[1] / sigma, k) for k in ks] for seed in range(16)]) / 400.0
        mean, err = got.mean(0), got.std(0, ddof=1) / 4 / got.mean(0)
        m = m / m[0]
        out[name] = {w: [round(float(damage_rate(m, 1.0, k, w) / mean[i]), 3) for i, k in enumerate(ks)] for w in METHODS} | {"error of the count": err.round(3).tolist()}
    return out


def test_fa5_spectra_against_rainflow_counts() -> None:
    """Damage from moments against counts in simulated histories: one resonance, a flat band, two peaks; three exponents."""
    out = spectra_and_counts((3.0, 5.0, 10.0))
    print("FA5 (spectral over counted damage for k = 3, 5, 10)", out)
    assert all(abs(v - 1) <= 0.15 for s in ("resonance", "flat band") for v in out[s]["tovo_benasciutti"][:2]) and abs(out["two peaks"]["tovo_benasciutti"][0] - 1) <= 0.15
    assert all(v >= 0.9 for s in out.values() for v in s["narrow_band"]) and all(0.7 <= v <= 1.2 for s in out.values() for w in ("tovo_benasciutti", "dirlik") for v in s[w])


def test_fa5_two_peaks_as_registered() -> None:
    """The formula of Tovo and Benasciutti gives 0.845 of the counted damage; the default (alpha_075) holds the registered 15 % for the
    three spectra and k = 3 and 5."""
    out = spectra_and_counts((3.0, 5.0))
    assert all(abs(v - 1) <= 0.15 for s in out.values() for v in s["alpha_075"])
    assert 0.80 <= out["two peaks"]["tovo_benasciutti"][1] <= 0.89 and 0.78 <= out["two peaks"]["dirlik"][1] <= 0.88


@pytest.mark.slow
def test_fa5b_six_more_spectra() -> None:
    """What the module notes say of the formulas: smallest and largest ratio over nine spectra for small and for large exponents."""
    every = [*spectra_and_counts((3.0, 5.0, 8.0, 10.0)).values(), *spectra_and_counts((3.0, 5.0, 8.0, 10.0), more=True).values()]
    table = {w: [[f(v for s in every for v in s[w][q]) for f in (min, max)] for q in (slice(0, 2), slice(2, 4))] for w in METHODS}
    print("FA5b", table, "scatter of the counts", max(s["error of the count"][1] for s in every), max(s["error of the count"][3] for s in every))
    assert table["alpha_075"][0][0] >= 0.85 and table["alpha_075"][0][1] <= 1.10 and table["alpha_075"][1][0] >= 0.80 and table["alpha_075"][1][1] <= 1.35
    assert table["narrow_band"][0][0] >= 1.0 and table["tovo_benasciutti"][0][0] <= 0.85 and table["tovo_benasciutti"][1][0] <= 0.75


@lru_cache(maxsize=1)
def random_planes() -> tuple[float, dict[str, tuple[float, ...]]]:
    """Six correlated components: (moments of a plane against the spectrum of its stress, for normal and shear stress: spectral over counted
    damage on the worst plane, counted there over the largest count on a grid of planes, median over the planes, rank)."""
    rng = RNG(4)
    A = rng.normal(size=(3, 6, 6))
    peak = (4.0, 7.0, 11.0)
    f = np.linspace(0.5, 25, 1500)
    S = sum(np.einsum("ab,cb->ac", a, a)[None] * (1 / ((1 - (f / p) ** 2) ** 2 + (0.1 * f / p) ** 2))[:, None, None] * np.exp(-((f - p) / 6) ** 2)[:, None, None] for a, p in zip(A, peak, strict=True))
    x = CrossSpectra.from_table(f, S + 0j)
    M = spectral_moment_matrices(f, S)
    n = np.array([0.3, -0.5, 0.8]) / math.sqrt(0.98)
    a = resolved_normal(n)
    direct = spectral_moments(f, np.einsum("a,fab,b->f", a, S, a), ORDERS)
    same = float(np.abs(np.einsum("a,jab,b->j", a, M, a) / direct - 1).max())
    k, N = 5.0, directions(5)
    out = {}
    time = [x.histories(200.0, 1 / 400, s)[1] for s in range(6)]
    for kind in ("normal", "shear"):
        worst = plane_damage(M, 1.0, k, kind)
        if kind == "normal":
            rows = resolved_normal(N)
        else:
            from toporlogy.core.critical_plane import _axes
            r = []
            for v in N:
                p, q = _axes(v)
                B = np.stack([resolved_shear(v, p), resolved_shear(v, q)])
                w, X = np.linalg.eigh(B @ M[0] @ B.T)
                r.append(X[:, 1] @ B)
            rows = np.array(r)
        count = np.mean([[counted(r @ h, k) / 200.0 for r in rows] for h in time], axis=0)
        on = np.mean([counted(worst.row[0] @ h, k) / 200.0 for h in time])
        each = damage_rate(np.einsum("na,jab,nb->jn", rows, M, rows), 1.0, k)
        out[kind] = (float(worst.rate[0] / on), float(on / count.max()), float(np.median(each / count)), float(each[np.argmax(count)] / each.max()))
    return same, out


def test_fa6_the_worst_plane_of_a_random_stress() -> None:
    """Six correlated components: moments on a plane against the spectrum of the resolved history; the plane found from the moments against
    rainflow counts on all planes of a grid; damage on it; shear alike."""
    same, out = random_planes()
    print("FA6 moments", same, "(spectral over counted on the worst plane, counted there over the worst of the grid, median over all planes, the grid's worst plane by counts in the spectral ranking)", out)
    assert same <= 1e-12 and all(0.75 <= v[0] <= 1.15 and v[1] >= 0.97 and v[3] >= 0.97 for v in out.values())


def test_fa6_damage_as_registered() -> None:
    assert all(abs(v[0] - 1) <= 0.15 for v in random_planes()[1].values())


def test_fa7_a_shaken_structure() -> None:
    """The plate of a stress that is random in two directions: damage of the hottest element from the modes against rainflow counts of the
    motion in time; what a von Mises stress of the same spectrum would say."""
    d = Domain((10, 4), h=1.0)
    m = Modal(d, d.dofs(np.flatnonzero(np.asarray(d.node_coords())[:, 0] == 0)), nu=0.3)
    s = structural_model(m)
    fr = FrequencyResponse(s, ratios=0.03)
    w = np.sqrt(fr.modes(3).lam) / (2 * np.pi)
    hi = 1.3 * w[2]
    flat = PSD((0.3 * w[0], hi), (1.0, 1.0))
    R = rigid_motions(s.nodes)[:, :2]
    r = MultiAxisRandom(FrequencyResponse(s, ratios=0.03), CrossSpectra([flat, flat], np.array([[1, 0.4], [0.4, 1]])), motion=R, k=5)
    field = lambda u: centroid_stress(d, torch.as_tensor(np.ascontiguousarray(u))[:, None], 0.3, 1.0)[:, :, 0].numpy()           # noqa: E731
    S = r.stress(field)
    k = 5.0
    all_ = S.damage(1.0, k)
    e = int(np.argmax(all_.rate))
    row = np.stack([field(np.eye(s.ndof)[i])[e] for i in range(s.ndof)])
    dt, n = 1 / (24 * hi), 200_000
    load = np.zeros((s.ndof, 2))
    load[s.free] = r.load
    got = []
    for seed in range(3):
        _, a = r.spectra.histories(n * dt, dt, seed)
        h = TransientResponse(s).modal(load, a, dt, row, k=5, ratios=0.03).u[:, n // 20:]
        got.append(counted(all_.row[e][[0, 1, 5]] @ h, k) / (h.shape[1] * dt))
    A = np.array([[1, -0.5, 0], [-0.5, 1, 0], [0, 0, 3.0]])
    vm = damage_rate(np.array([np.trace(A @ (S.shapes[e] @ M @ S.shapes[e].T)) for M in S.moments]), 1.0, k)
    ratio = [float(damage_rate(np.array([np.trace(A @ (q @ M @ q.T)) for M in S.moments]), 1.0, k) / v) for q, v in zip(S.shapes, all_.rate, strict=True)]
    print("FA7 spectral over counted", float(all_.rate[e] / np.mean(got)), "scatter", float(np.std(got) / np.mean(got)), "plane", all_.normal[e], "von Mises over the plane: here", float(vm / all_.rate[e]), "smallest and largest", min(ratio), max(ratio))
    assert 0.8 <= all_.rate[e] / np.mean(got) <= 1.2 and np.abs(S.moments[0] - S.covariance).max() == 0


def context(d: Domain, x: torch.Tensor, F: np.ndarray, fixed: np.ndarray) -> EvalContext:
    from toporlogy.fem.elastic import Elasticity
    E = 1e-3 + (1 - 1e-3) * x ** 3
    U = Elasticity(d, fixed, nu=0.3).solve(E.reshape(-1), F)
    return EvalContext(d, x, E, U)


def test_fa8_the_index_of_a_programme() -> None:
    """Index of a programme of blocks against the sum of Miner by hand, tension and shear; derivative against differences; how often the
    programme is borne."""
    d = Domain((6, 4), h=1.0)
    X = np.asarray(d.node_coords())
    fixed = d.dofs(np.flatnonzero(X[:, 0] == 0))
    F = np.zeros((d.ndof, 2))
    F[2 * np.flatnonzero(X[:, 0] == 6), 0] = 1.0
    F[2 * np.flatnonzero(X[:, 0] == 6) + 1, 1] = 0.7
    q, sN, k, N0 = 0.65, 0.9, 6.0, 1e6
    blocks = [{"case": 0, "amplitude": 1.0, "mean": 0.5, "cycles": 2e5}, {"case": 1, "amplitude": 0.4, "cycles": 3e6}, {"case": 1, "amplitude": 0.8, "mean": -0.3, "cycles": 1e4}]
    fi = FatigueIndex(d, blocks, sN, k, N0, q, nu=0.3, E0=1.0, eps=1e-9)
    x = torch.as_tensor(RNG(0).uniform(0.4, 1, d.shape))
    c = context(d, x, F, fixed)
    assert c.U is not None
    s = centroid_stress(d, c.U, 0.3, 1.0).numpy()
    D = np.zeros(d.ne)
    for b in blocks:
        z = s[:, :, b["case"]]
        vm, I = np.sqrt(z[:, 0] ** 2 + z[:, 1] ** 2 - z[:, 0] * z[:, 1] + 3 * z[:, 2] ** 2), z[:, 0] + z[:, 1]
        amp = (b["amplitude"] * vm / math.sqrt(3) + (3 * q - math.sqrt(3)) * (b["amplitude"] * np.abs(I) + b.get("mean", 0.0) * I) / 3) / q
        D += b["cycles"] / (N0 * (sN / amp) ** k)
    got = fi.solid_ratio(c).numpy()[:, 0]
    by_hand = float(np.abs(got ** k / D - 1).max())
    v = torch.as_tensor(RNG(1).normal(size=d.shape))
    y = x.clone().requires_grad_(True)
    J = (fi(context(d, y, F, fixed)) ** 8).sum() ** (1 / 8)
    g = float((torch.autograd.grad(J, y)[0] * v).sum())

    def value(h: float) -> float:
        with torch.no_grad():
            return float((fi(context(d, x + h * v, F, fixed)) ** 8).sum() ** (1 / 8))
    h = 2e-4
    fd = (8 * (value(h) - value(-h)) - (value(2 * h) - value(-2 * h))) / (12 * h)
    times = float(fi.programmes(float(got.max())))
    with pytest.raises(ValueError, match="a block has"):
        FatigueIndex(d, [{"cycles": 1.0}], 1.0, 5.0, 1e6)
    with pytest.raises(ValueError, match="load case 3"):
        FatigueIndex(d, [{"case": 3, "amplitude": 1.0, "cycles": 1.0}], 1.0, 5.0, 1e6).amplitudes(c)
    print("FA8 against Miner's sum", by_hand, "derivative", g / fd - 1, "programmes", times, 1 / D.max())
    assert by_hand <= 1e-9 and abs(g / fd - 1) <= 1e-8 and abs(times * D.max() - 1) <= 1e-9


def bracket(objective: str, iters: int) -> dict[str, Any]:
    """The L-shaped bracket of examples/research/stress_lbracket2d.yaml."""
    blocks = [{"amplitude": 1.0, "cycles": 1e5}, {"amplitude": 0.5, "mean": 0.5, "cycles": 1e6}]
    fatigue = {"type": "fatigue", "blocks": blocks, "strength": 1.0, "k": 6.0, "life": 1e6, "torsion_ratio": 0.6, "exclude": [{"type": "box", "lo": [34, 12], "hi": [40, 16]}]}
    return {"domain": {"type": "csg", "h": 1.0, "shapes": [{"type": "box", "lo": [0, 0], "hi": [40, 16]}, {"type": "box", "lo": [0, 0], "hi": [16, 40]}], "keep": [{"type": "box", "lo": [36, 12], "hi": [40, 16]}]},
            "material": {"E0": 1.0, "nu": 0.3}, "supports": [{"type": "fixed", "where": {"type": "on_plane", "axis": "y", "at": "max"}}],
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "in_box", "lo": [37, 16], "hi": [40, 16]}, "force": [0, -1]}]}],
            "chain": [{"type": "density_filter", "rmin": 2.0}, {"type": "heaviside_projection", "beta": 1.0}], "interpolation": {"type": "simp", "penal": 3.0, "emin_ratio": 1e-6},
            "objective": fatigue if objective == "fatigue" else objective, "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": {"type": "mma", "move": 0.1},
            "schedule": {"type": "beta_continuation", "beta_max": 8.0, "every": 30}, "run": {"max_iter": iters, "tol": 1e-4}, "post": [{**fatigue, "type": "fatigue_check"}]}


def test_fa9_a_bracket_for_many_cycles(tmp_path: Any) -> None:
    """An L-shaped bracket with half of its material: the stiffest design against the one with the least damage: repetitions of the same
    programme until the damage is one, both cut to 0/1."""
    out = {}
    for name, objective in (("stiffest", "compliance"), ("longest life", "fatigue")):
        st = build_setup(bracket(objective, 150))
        res = st.study.run(max_iter=150)
        rec = st.post[0][1](res, st.study, tmp_path)
        x = rec["design"]
        out[name] = (rec["programmes"], rec["index"], rec["hottest_cell"], float(np.asarray(res.xphys).sum()), x)
    saved = json.loads((tmp_path / "fatigue_check.json").read_text(encoding="utf-8"))
    gain = out["longest life"][0] / out["stiffest"][0]
    print("FA9 (programmes, index, hottest cell, material)", out, "life", gain)
    assert gain >= 3.0 and saved["programmes"] == out["longest life"][0]


def test_fa10_study_files() -> None:
    """Damage of a random vibration in a study file: one input against the module; both kinds; refusals."""
    psd = [[20, 0.01], [80, 0.04], [500, 0.04], [2000, 0.01]]
    step = {"type": "multi_axis_random", "inputs": [{"axis": "x", "psd": psd}, {"axis": "y", "psd": psd}], "duration": 120.0, "sn_C": 1e60, "sn_k": 6.0}
    c: dict[str, Any] = {"units": {"length": "m", "force": "N"}, "material": {"catalog": "al_6061_t6"}, "domain": {"type": "box", "shape": [20, 8], "h": "5 mm", "thickness": "3 mm"},
                         "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
                         "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max", "mid"]}, "force": ["0 N", "-10 N"]}]}],
                         "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.6}], "run": {"max_iter": 8},
                         "post": [step, {**step, "sn_on": "shear"}, {**step, "duration": 240.0}]}
    st = build_setup(c)
    res = st.study.run(max_iter=8)
    a, b, twice = (fn(res, st.study, None) for _, fn in st.post)
    print("FA10 damage by normal and shear stress", a["fatigue_damage"], b["fatigue_damage"], a["fatigue_plane"], b["fatigue_plane"], "twice as long", twice["fatigue_damage"] / a["fatigue_damage"])
    assert abs(twice["fatigue_damage"] / a["fatigue_damage"] - 2) <= 1e-12 and 0 < b["fatigue_damage"] < a["fatigue_damage"]
    with pytest.raises(ConfigError, match="both sn_C and sn_k"):
        build_setup({**c, "post": [{**step, "sn_k": None}]})
    with pytest.raises(ConfigError, match="torsion_ratio"):
        build_setup({**c, "constraints": [{"response": {"type": "fatigue", "blocks": [{"amplitude": 1, "cycles": 1}], "strength": 1e8, "k": 5, "life": 1e6, "torsion_ratio": 0.4}, "upper": 1.0}]})
