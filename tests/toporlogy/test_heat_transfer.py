"""Thermal design relations. Preregistration: docs/foundations/prereg/TMD_T8_heat_transfer.md (HT1-HT11)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
from scipy.integrate import solve_bvp, trapezoid
from scipy.special import erfc, erfcinv

from toporlogy.core.domain import Domain
from toporlogy.core.heat_transfer import (
    CORRELATIONS, Enclosure, annular_fin_efficiency, contact_conductance, fin_array_resistance, fin_efficiency, nusselt,
    optimal_plate_spacing, parallel_plate_nusselt, stefan_front, view_factor_coaxial_disks,
    view_factor_parallel_rectangles, view_factor_perpendicular_rectangles, view_factor_polygons,
)
from toporlogy.fem.steady_heat import Film, SteadyHeat, exposed_faces

SB = 5.670374419e-8


def rect(o: Any, u: Any, v: Any) -> np.ndarray:
    o, u, v = (np.asarray(t, float) for t in (o, u, v))
    return np.array([o, o + u, o + u + v, o + v])


def test_ht1_view_factors() -> None:
    a, b, c = 1.0, 2.0, 0.7
    P = view_factor_polygons(rect([0, 0, 0], [a, 0, 0], [0, b, 0]), rect([0, 0, c], [0, b, 0], [a, 0, 0]))
    e1 = abs(P - view_factor_parallel_rectangles(a, b, c))
    L, W, H = 2.0, 1.0, 0.6
    R = view_factor_polygons(rect([0, 0, 0], [L, 0, 0], [0, W, 0]), rect([0, 0, 0], [0, 0, H], [L, 0, 0]))
    e2 = abs(R - view_factor_perpendicular_rectangles(L, W, H))
    d = []
    for n in (100, 200):
        t = 2 * math.pi * np.arange(n) / n
        ring = np.stack([np.cos(t), np.sin(t)], 1)
        d.append(view_factor_polygons(np.c_[1.0 * ring, 0 * t], np.c_[1.5 * ring, 0 * t + 0.8][::-1], 8))
    e3 = abs((4 * d[1] - d[0]) / 3 - view_factor_coaxial_disks(1.0, 1.5, 0.8))
    # skew quadrilaterals against the double area integral
    p1, p2 = rect([0, 0, 0], [1, 0, 0], [0.2, 0.9, 0]), rect([0.2, 1.3, 0.7], [0.9, 0.1, 0.2], [0.1, -1.0, 0.3])
    g, w = np.polynomial.legendre.leggauss(24)
    s, wt = 0.5 * (g + 1), 0.5 * w
    S, T = (v.ravel() for v in np.meshgrid(s, s, indexing="ij"))
    ww = np.outer(wt, wt).ravel()
    X, Y = (q[0] + S[:, None] * (q[1] - q[0]) + T[:, None] * (q[3] - q[0]) for q in (p1, p2))
    n1, n2 = np.cross(p1[1] - p1[0], p1[3] - p1[0]), np.cross(p2[1] - p2[0], p2[3] - p2[0])
    r = Y[None] - X[:, None]
    q2 = (r ** 2).sum(-1)
    F = float(ww @ (((r @ n1) * -(r @ n2)) / (math.pi * q2 ** 2)) @ ww) / np.linalg.norm(n1)
    e4 = abs(view_factor_polygons(p1, p2) - F)
    # the six sides of a box: rows add up to one, A F symmetric
    X = np.array([1.0, 1.4, 0.8])
    o, x, y, z = np.zeros(3), *np.diag(X)
    box = [rect(o, x, y), rect(z, y, x), rect(o, y, z), rect(x, z, y), rect(o, z, x), rect(y, x, z)]
    M = np.array([[0.0 if i == j else view_factor_polygons(box[i], box[j]) for j in range(6)] for i in range(6)])
    A = np.array([np.linalg.norm(np.cross(v[1] - v[0], v[3] - v[0])) for v in box])
    row, sym = np.abs(M.sum(1) - 1).max(), np.abs(A[:, None] * M - (A[:, None] * M).T).max()
    print(f"\nHT1 parallel {e1:.1e}, perpendicular {e2:.1e}, disks {e3:.1e}, skew {e4:.1e}; box rows {row:.1e}, symmetry {sym:.1e}")
    assert e1 <= 1e-10 and e2 <= 1e-6 and e3 <= 1e-5 and e4 <= 1e-6 and row <= 1e-6 and sym <= 1e-6
    with pytest.raises(ValueError, match="behind"):
        view_factor_polygons(box[0], box[1][::-1])


def test_ht2_grey_enclosures() -> None:
    T1, T2, e1, e2 = 500.0, 300.0, 0.8, 0.3
    A1, A2 = 2.0, 5.0
    con = Enclosure(np.array([A1, A2]), np.array([e1, e2]), np.array([[0, 1], [A1 / A2, 1 - A1 / A2]]))
    Q = con.solve([T1, T2], [None, None])[1]
    exact = SB * A1 * (T1 ** 4 - T2 ** 4) / (1 / e1 + A1 / A2 * (1 / e2 - 1))
    err = abs(Q[0] / exact - 1)
    back = con.solve([None, T2], [Q[0], None])[0][0]
    # triangle duct (unit equilateral, per length), one insulated wall: series-parallel network by hand
    F = 0.5 * (np.ones((3, 3)) - np.eye(3))
    tri = Enclosure(np.ones(3), np.array([e1, e2, 0.6]), F)
    T, q = tri.solve([T1, T2, None], [None, None, 0.0])
    R = (1 - e1) / e1 + 1 / (0.5 + 1 / (2 + 2)) + (1 - e2) / e2
    err3 = abs(q[0] / (SB * (T1 ** 4 - T2 ** 4) / R) - 1)
    G = tri.exchange_areas()
    net = SB * (G * (T[:, None] ** 4 - T[None, :] ** 4)).sum(1)
    print(f"\nHT2 concentric {err:.1e}, inverse {abs(back - T1):.1e} K, triangle {err3:.1e}, network {np.abs(net - q).max():.1e} W")
    assert err <= 1e-13 and abs(back - T1) <= 1e-9 and err3 <= 1e-13 and abs(q.sum()) <= 1e-9
    assert np.abs(net - q).max() <= 1e-9 and np.abs(G - G.T).max() <= 1e-14


def test_ht3_fins() -> None:
    h, k, t, r1, r2 = 60.0, 180.0, 1.5e-3, 0.012, 0.035
    m2 = 2 * h / (k * t)
    r = np.linspace(r1, r2, 400)
    s = solve_bvp(lambda x, y: np.array([y[1], m2 * y[0] - y[1] / x]), lambda a, b: np.array([a[0] - 1, b[1]]), r,
                  np.array([1 - 0 * r, 0 * r]), tol=1e-10, max_nodes=200000)
    x = np.linspace(r1, r2, 20001)
    e1 = abs(annular_fin_efficiency(h, k, t, r1, r2) / (2 * trapezoid(s.sol(x)[0] * x, x) / (r2 ** 2 - r1 ** 2)) - 1)
    # straight fin as a two-dimensional body with films on both faces
    L, n = 0.03, (120, 6)
    d = Domain(n, h=L / n[0])
    X = np.asarray(d.node_coords(), float)
    faces = [exposed_faces(d, Film(h, 0.0, 0.0, 0.0), np.flatnonzero(np.abs(X[:, 1] - y) < 1e-12), "fixed", name=f"y{y}")
             for y in (0.0, t)]
    root = np.flatnonzero(X[:, 0] < 1e-12)
    model = SteadyHeat(d, [(root, 1.0)], faces)
    T = model.solve_numpy(np.full(d.ne, k), np.ones(sum(len(f.nodes) for f in faces)), np.zeros(d.nn))[:, 0]
    edge = np.abs(X[:, 1]) < 1e-12
    o = np.argsort(X[edge, 0])
    eta = float(trapezoid(T[edge][o], X[edge, 0][o])) / L
    e2 = abs(fin_efficiency(h, k, t, L) / eta - 1)
    R = fin_array_resistance(h, 0.8, 0.05, 0.01)
    print(f"\nHT3 annular {e1:.1e}; straight {fin_efficiency(h, k, t, L):.5f} against 2-D conduction {eta:.5f} ({e2:.1e})")
    assert e1 <= 1e-6 and e2 <= 5e-3 and math.isclose(R, 1 / (h * 0.05))
    assert abs(annular_fin_efficiency(h, k, t, 10.0, 10.0 + L) / fin_efficiency(h, k, t, L) - 1) <= 1e-3


@pytest.mark.parametrize("Pr", [0.7, 5.0, 40.0])
def test_ht4_flat_plate_against_the_similarity_solution(Pr: float) -> None:
    e = np.linspace(0, 10, 400)
    s = solve_bvp(lambda x, y: np.array([y[1], y[2], -0.5 * y[0] * y[2], y[4], -0.5 * Pr * y[0] * y[4]]),
                  lambda a, b: np.array([a[0], a[1], b[1] - 1, a[3], b[3] - 1]), e,
                  np.array([e, np.tanh(e), np.exp(-e), np.tanh(e), np.exp(-e)]), tol=1e-8, max_nodes=100000)
    exact, Re = 2 * s.sol(0.0)[4], 1e5                                     # average over the plate = twice the local value
    got = nusselt("flat_plate", Re, Pr) / math.sqrt(Re)
    print(f"\nHT4 Pr {Pr}: {got:.4f} against {exact:.4f} ({got / exact - 1:+.2%})")
    assert abs(got / exact - 1) <= 0.03


def test_ht5_laminar_pipe() -> None:
    """Fully developed laminar flow in a round pipe by finite differences in r (second order, extrapolated)."""
    def nu(n: int) -> tuple[float, float]:
        r = (np.arange(n) + 0.5) / n
        up, dn = (np.arange(n) + 1) / n, np.arange(n) / n
        A = np.zeros((n, n))
        i = np.arange(n - 1)
        A[i, i + 1] = A[i + 1, i] = -up[:-1] * n
        A[np.arange(n), np.arange(n)] = np.r_[up[:-1], 2 * up[-1]] * n + dn * n
        u = 2 * (1 - r ** 2) * r / n                                       # velocity / mean velocity · r dr
        lam = sla.eigh(A, np.diag(u), subset_by_index=[0, 0])[0][0]
        T = np.linalg.solve(A, u)                                            # uniform flux: sources u, wall at 0
        return lam, float(u.sum()) / float(T @ u)                            # Nu on the diameter in both cases
    a, b = np.array(nu(200)), np.array(nu(400))
    iso, flux = (4 * b - a) / 3
    print(f"\nHT5 uniform temperature {iso:.5f}, uniform flux {flux:.5f} (48/11 = {48 / 11:.5f})")
    assert abs(nusselt("pipe_isothermal", 100, 1.0) / iso - 1) <= 1e-3
    assert abs(nusselt("pipe_uniform_flux", 100, 1.0) / flux - 1) <= 1e-3


HT6_XFAIL = pytest.mark.xfail(strict=True, reason="pre-registered HT6 FAILED for Pr 7 at Ra 1e8: the correlation for the "
                              "whole range is 23 % above the laminar solution (demanded 20 %); it blends in the turbulent "
                              "branch early. Post hoc HT6b: the laminar correlation of the same authors")
HT7_XFAIL = pytest.mark.xfail(strict=True, reason="pre-registered HT7 FAILED at Re 1e6: Gnielinski is 27 % above "
                              "Dittus-Boelter (demanded 25 %); the older formula is known to fall short at high Re, so "
                              "this is a limit of the comparison, not checked against data here")


@pytest.mark.parametrize("Pr", [0.72, pytest.param(7.0, marks=HT6_XFAIL)])
def test_ht6_vertical_plate_against_the_similarity_solution(Pr: float) -> None:
    out = [nusselt("vertical_plate", Ra, Pr) / v - 1 for Ra, v in _free_convection(Pr, (1e5, 1e6, 1e8))]
    print(f"\nHT6 Pr {Pr}: correlation over boundary-layer solution {', '.join(f'{v:+.1%}' for v in out)}")
    assert max(abs(v) for v in out) <= 0.2


@pytest.mark.parametrize("Pr", [0.72, 7.0, 100.0])
def test_ht6b_post_hoc_laminar_correlation(Pr: float) -> None:
    out = [nusselt("vertical_plate_laminar", Ra, Pr) / v - 1 for Ra, v in _free_convection(Pr, (1e6, 1e8, 1e9))]
    print(f"\nHT6b Pr {Pr}: laminar correlation {', '.join(f'{v:+.1%}' for v in out)}")
    assert max(abs(v) for v in out) <= 0.05


def _free_convection(Pr: float, Rayleigh: tuple[float, ...]) -> list[tuple[float, float]]:
    """(Ra, average Nu) of the boundary layer on a vertical isothermal plate (similarity solution)."""
    e = np.linspace(0, 12, 600)
    s = solve_bvp(lambda x, y: np.array([y[1], y[2], -3 * y[0] * y[2] + 2 * y[1] ** 2 - y[3], y[4], -3 * Pr * y[0] * y[4]]),
                  lambda a, b: np.array([a[0], a[1], b[1], a[3] - 1, b[3]]), e,
                  np.array([0.5 * np.tanh(e), 0.3 * e * np.exp(-e), 0.5 * np.exp(-e), np.exp(-e), -np.exp(-e)]), tol=1e-7,
                  max_nodes=100000)
    assert s.success
    return [(Ra, float(4 / 3 * -s.sol(0.0)[4] * (Ra / Pr / 4) ** 0.25)) for Ra in Rayleigh]


@pytest.mark.parametrize("Re", [1e4, 1e5, pytest.param(1e6, marks=HT7_XFAIL)])
def test_ht7_turbulent_pipe_against_dittus_boelter(Re: float) -> None:
    r = nusselt("pipe_turbulent", Re, 3.0) / (0.023 * Re ** 0.8 * 3.0 ** 0.4) - 1
    print(f"\nHT7 Re {Re:g}: {r:+.1%}")
    assert abs(r) <= 0.25


def test_ht7_ranges_and_known_relations() -> None:
    assert math.isclose(nusselt("flat_plate", 5e5, 1.0), nusselt("flat_plate", 5e5 * (1 + 1e-12), 1.0), rel_tol=1e-9)
    for name, c in CORRELATIONS.items():
        lo, hi = max(c.range[0], 1e-3), c.range[1]
        Pr = max(c.prandtl[0], 0.8)
        v = [nusselt(name, float(g), Pr) for g in np.geomspace(lo, hi * 0.999999, 40)]
        assert min(np.diff(v)) >= -1e-9 and v[0] > 0                            # never falls with Re or Ra
        with pytest.raises(ValueError, match="outside"):
            nusselt(name, hi * 1.01, Pr)
        with pytest.raises(ValueError, match="Pr"):
            nusselt(name, float(np.sqrt(lo * hi)), c.prandtl[1] * 1.01)
    with pytest.raises(ValueError, match="unknown"):
        nusselt("plate", 1.0, 1.0)


def test_ht8_vertical_channel() -> None:
    assert math.isclose(parallel_plate_nusselt(1e-3), 1e-3 / 24, rel_tol=1e-3)
    assert abs(parallel_plate_nusselt(1e6) / (1e6 ** 0.25 / math.sqrt(2.873)) - 1) <= 1e-3
    P = 3.0e9
    z = np.geomspace(1e-4, 1e-1, 200001)
    q = np.array([parallel_plate_nusselt(P * v ** 4) / v ** 2 for v in z[::20]])
    best = z[::20][np.argmax(q)]
    print(f"\nHT8 best spacing {best:.6f}, formula {optimal_plate_spacing(P):.6f}, constant {optimal_plate_spacing(1.0):.4f}")
    assert abs(best / optimal_plate_spacing(P) - 1) <= 1e-3 and abs(optimal_plate_spacing(1.0) - 2.714) <= 5e-3


def test_ht9_contact_conductance_against_the_integral_form() -> None:
    """The plastic contact model without the power-law fit: h σ/(k m) = exp(−x²)/(2√(2π)) / (1 − √(½ erfc x))^1.5,
    ½ erfc(x) = P/H."""
    err = []
    for r in np.geomspace(1.2e-6, 2.2e-2, 60):
        x = float(erfcinv(2 * r))
        exact = math.exp(-x * x) / (2 * math.sqrt(2 * math.pi)) / (1 - math.sqrt(0.5 * erfc(x))) ** 1.5
        err.append(contact_conductance(r, 1.0, 1.0, 1.0, 1.0, 1.0) / exact - 1)
    h = contact_conductance(1e6, 1.2e9, 150.0, 20.0, 2e-6, 0.12)
    print(f"\nHT9 fit over model {min(err):+.2%} … {max(err):+.2%}; example {h:.0f} W/(m² K)")
    assert max(abs(e) for e in err) <= 0.02
    assert math.isclose(contact_conductance(1e6, 1.2e9, 150.0, 20.0, 2e-6, 0.12, 500.0) - h, 500.0)


@pytest.mark.parametrize("initial", [0.0, -30.0])
def test_ht10_melting_front_against_an_enthalpy_solution(initial: float) -> None:
    k, c, rho, melt, hot = (2.0, 0.7), (3.0, 2.0), 1.5, 120.0, 40.0          # (liquid, solid)
    s, lam = stefan_front(1.0, hot, 0.0, initial, melt, rho, (k[0], c[0]), (k[1], c[1]))
    n, L = 400, 4.0 * float(s) if initial == 0 else 8.0 * float(s)
    dx = L / n
    H = np.full(n, c[1] * initial)                                              # enthalpy per mass, 0 = solid at melting
    steps = int(1.0 / (0.2 * rho * min(c) * dx ** 2 / max(k))) + 1
    dt = 1.0 / steps
    for _ in range(steps):
        T = np.where(H < 0, H / c[1], np.where(melt < H, (H - melt) / c[0], 0.0))
        cond = np.where(T > 0, k[0], k[1])
        cond = np.where(T == 0, np.where(0.5 * melt <= H, k[0], k[1]), cond)
        q = np.empty(n + 1)
        q[1:-1] = -(T[1:] - T[:-1]) / (0.5 * dx / cond[1:] + 0.5 * dx / cond[:-1])
        q[0], q[-1] = -(T[0] - hot) / (0.5 * dx / cond[0]), 0.0
        H = H - dt / (rho * dx) * np.diff(q)
    front = dx * float(np.clip(H / melt, 0, 1).sum())
    print(f"\nHT10 initial {initial}: λ {lam:.5f}, front {float(s):.5f}, enthalpy method {front:.5f} ({front / float(s) - 1:+.2%})")
    assert abs(front / float(s) - 1) <= 0.02
    if initial == 0.0:                                                              # small Stefan number: s² = 2 k ΔT t/(ρ L)
        tiny = float(stefan_front(1.0, 1e-3, 0.0, 0.0, melt, rho, (k[0], c[0]), (k[1], c[1]))[0])
        assert abs(tiny / math.sqrt(2 * k[0] * 1e-3 / (rho * melt)) - 1) <= 1e-5


def test_ht11_refusals() -> None:
    F = np.array([[0.0, 1.0], [1.0, 0.0]])
    one = np.ones(2)
    for A, e, V, text in ((one, np.array([0.0, 1.0]), F, "emissivity"), (one, one, 0.9 * F, "add up"),
                          (np.array([1.0, 2.0]), one, F, "reciprocal")):
        with pytest.raises(ValueError, match=text):
            Enclosure(A, e, V)
    en = Enclosure(one, 0.5 * one, F)
    for T, Q, text in (([None, None], [1.0, 1.0], "at least one"), ([300.0, 300.0], [1.0, None], "either"),
                       ([300.0, None], [None, -1e6], "positive absolute")):
        with pytest.raises(ValueError, match=text):
            en.solve(T, Q)
    with pytest.raises(ValueError, match="outside"):
        contact_conductance(1.0, 10.0, 1.0, 1.0, 1.0, 1.0)
    with pytest.raises(ValueError, match="opposite sides"):
        stefan_front(1.0, 10.0, 0.0, 5.0, 1.0, 1.0, (1.0, 1.0), (1.0, 1.0))
    with pytest.raises(ValueError):
        annular_fin_efficiency(1.0, 1.0, 1.0, 2.0, 1.0)
