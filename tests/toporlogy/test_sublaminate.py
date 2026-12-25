"""Delaminations under the outer plies of a laminate (docs/foundations/prereg/SD7b_composite_panel.md, DG1 to DG8)."""
from __future__ import annotations

import math

import numpy as np
import pytest
import torch
from scipy.optimize import minimize
from scipy.special import j1, jn_zeros
from test_laminate_study import CFRP, _differences, _study, held

from toporlogy.core.laminate import Laminate
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.sandwich import CoreData, worst_direction
from toporlogy.core.sublaminate import Sublaminate, growth_energy, opening_size, released_energy, strip_release
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import ShellMesh, flat_rectangle
from toporlogy.fem.shell_nonlinear import EquilibriumPoint, NonlinearShell
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.laminate_design import LaminateModel, LaminatePhysics, DesignLayer, LayUp, PlyMaterial
from toporlogy.optimization.laminate_responses import DelaminationIndex, LaminateMass
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import EvalContext

K1 = float(jn_zeros(1, 1)[0])
PLY = ElasticTensor.orthotropic(171420.0, 9080.0, 9080.0, 5290.0, 5290.0, 3130.0, 0.32, 0.32, 0.45)
T = 0.131


def disc(m: int, a: float, b: float, angle: float = 0.0) -> ShellMesh:
    """Ellipse with the semi-axes a and b: a rounded square of m × m facets and rings around it."""
    s = np.linspace(-1, 1, m + 1)
    X, Y = np.meshgrid(s, s)
    far = np.hypot(X, Y)
    k = 0.55 * (0.5 * np.divide(np.maximum(abs(X), abs(Y)), far, out=np.ones_like(far), where=far > 0) + 0.425)
    pts, quads = [np.column_stack([(X * k).ravel(), (Y * k).ravel()])], []

    def at(i: int, j: int) -> int:
        return i + (m + 1) * j
    for j in range(m):
        quads += [(at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)) for i in range(m)]
    ring = [at(i, 0) for i in range(m)] + [at(m, j) for j in range(m)] + [at(i, m) for i in range(m, 0, -1)] + \
        [at(0, j) for j in range(m, 0, -1)]
    inner, th = pts[0][ring], np.pi * (np.arange(4 * m) / (2 * m) - 0.75)
    outer, layers, n = np.column_stack([np.cos(th), np.sin(th)]), max(2, m // 2), (m + 1) ** 2
    for q in range(1, layers + 1):
        pts.append(inner + q / layers * (outer - inner))
        new = list(range(n, n + 4 * m))
        n += 4 * m
        quads += [(ring[i], new[i], new[(i + 1) % (4 * m)], ring[(i + 1) % (4 * m)]) for i in range(4 * m)]
        ring = new
    c, s_ = math.cos(angle), math.sin(angle)
    xy = np.vstack(pts) * (a, b) @ np.array([[c, s_], [-s_, c]])
    return ShellMesh(np.column_stack([xy, np.zeros(len(xy))]), np.array(quads), {"edge": np.array(ring)},
                     np.tile([0.0, 0.0, 1.0], (len(xy), 1)))


def outer_plies(angles: list[float]) -> Sublaminate:
    """``angles`` as the lowest plies of a laminate."""
    return Sublaminate(Laminate.from_angles(PLY, [*angles, *[0.0] * 8], T), len(angles), top=False)


# ------------------------------------------------------------------------------------------------- DG1, DG2 size
def test_dg1_exact_sizes() -> None:
    iso = np.array([[1, 0.3, 0], [0.3, 1, 0], [0, 0, 0.35]])
    circle = (float(opening_size(iso, [-1.0, -1.0, 0.0])) / 2) ** 2 / K1 ** 2 - 1
    # x = D11^1/4 x', y = D22^1/4 y' makes a plate with D12 + 2 D66 = √(D11 D22) isotropic
    D = np.array([[16.0, 2.0, 0], [2.0, 1.0, 0], [0, 0, 1.0]])
    ellipse = (float(opening_size(D, [-4.0, -1.0, 0.0], ratio=0.5)) / 2) ** 2 * 4.0 / 16.0 / K1 ** 2 - 1
    rng = np.random.default_rng(3)
    lam = Laminate.from_angles(PLY, [20.0, 65.0, -10.0], T)
    turned = Laminate.from_angles(PLY, [55.0, 100.0, 25.0], T)
    c, s = math.cos(math.radians(35)), math.sin(math.radians(35))
    worst = 0.0
    for N in rng.normal(size=(5, 3)):
        n = np.array([[N[0], N[2]], [N[2], N[1]]])
        m = np.array([[c, -s], [s, c]]) @ n @ np.array([[c, s], [-s, c]])
        a, b = (float(opening_size(x.D, y, 0.6, ang)) for x, y, ang in ((lam, N, 15.0), (turned, [m[0, 0], m[1, 1], m[0, 1]], 50.0)))
        worst = max(worst, abs(a / b - 1))
    strip = [float(opening_size(iso, [0.0, -1.0, 0.0], ratio=r, degree=10)) * r / (2 * np.pi) for r in (0.2, 0.1, 0.05)]
    half = float(opening_size(lam.D, 4 * np.array([-1.0, 0.2, 0.3])) / opening_size(lam.D, [-1.0, 0.2, 0.3]))
    print("DG1 circle", circle, "ellipse", ellipse, "turned", worst, "long ellipse over strip", strip)
    assert abs(circle) <= 1e-8 and abs(ellipse) <= 1e-8 and worst <= 1e-10 and abs(half - 0.5) <= 1e-12
    assert strip[0] > strip[1] > strip[2] > 1.0 and strip[2] <= 1.02
    assert np.isinf(opening_size(iso, [1.0, 2.0, 0.0])) and np.isfinite(opening_size(iso, [0.0, 0.0, 1.0]))


@pytest.mark.parametrize("angles", [[0.0], [45.0, -45.0], [45.0, 0.0, 90.0], [45.0, 90.0, -45.0]])
def test_dg2_shell_on_a_disc(angles: list[float]) -> None:
    """Linear bifurcation of the laminated shell with a clamped round edge. Coupling between N and curvature: the reduced
    stiffness is on the safe side, the bending stiffness of the plies alone far on the other."""
    s, a = outer_plies(angles), 10.0
    mesh = disc(20, a, a)
    sh = LaminatedShell(mesh, LaminateSection(s.own), held(mesh, {"edge": tuple(range(6))}))
    B, reduced, plain = np.abs(s.own.B).max() / (np.abs(s.own.A).max() * s.own.thickness), [], []
    for N in ([-1.0, 0.0, 0.0], [-1.0, -1.0, 0.0], [0.3, -1.0, 0.5], [0.0, 0.0, 1.0]):
        lam = float(sh.buckling(N=np.tile(N, (mesh.ne, 1)), k=2)[0][0])
        reduced.append(float((s.opening(N) / (2 * a)) ** 2) / lam - 1)
        plain.append(float((opening_size(s.own.D, N) / (2 * a)) ** 2) / lam - 1)
    print("DG2", angles, "load that opens over that of the shell: reduced", np.round(reduced, 4), "D alone", np.round(plain, 3))
    assert max(reduced) <= 0.01
    if len(angles) < 3:                                          # the membrane strains can relax fully
        assert min(reduced) >= -0.02
    if B > 1e-6:
        assert min(plain) >= 0.4


# ------------------------------------------------------------------------------------------------- DG3 to DG6 energy
def _energy(nl: NonlinearShell, u: np.ndarray) -> float:
    e = nl.strains(u)[0]
    s = nl.shell
    return float(0.5 * np.einsum("eq,eqi,eij,eqj->", s.dA, e, s.C, e) - np.einsum("eq,ei,eqi->", s.dA, nl.rT, e))


def test_dg3_straight_blister() -> None:
    """Heated strip between clamped ends: the energy that one more millimetre of width releases, from two solutions of
    the nonlinear shell, against the formula."""
    E, nu, h, alpha, w, n = 70000.0, 0.3, 0.2, 2e-5, 30.0, 80
    sec = LaminateSection.isotropic(E, nu, h, alpha)
    A, D, out = float(sec.A[0, 0]), float(sec.D[0, 0]), []

    def released(width: float, dT: float) -> float:
        mesh = flat_rectangle(width, width / n, n, 1)
        fix = held(mesh, {"left": tuple(range(6)), "right": tuple(range(6))}) + \
            [6 * k + c for k in range(mesh.nn) for c in (1, 3, 5)]
        sh = LaminatedShell(mesh, sec, sorted(set(fix)))
        nl = NonlinearShell(sh, sh.pressure_load(1e-9), dT0=dT)
        k, x, u = 2 * np.pi / width, mesh.nodes[:, 0], np.zeros(sh.ndof)
        u[2::6], u[4::6] = 0.9 * h * (1 - np.cos(k * x)), -0.9 * h * k * np.sin(k * x)
        return -_energy(nl, nl.load_steps([1.0], 1e-10, 60, EquilibriumPoint(0.0, u, 0.0))[0].u) / (width / n)
    for r in (0.8, 0.5, 1 / 3, 0.2, 0.1):
        n0 = 4 * np.pi ** 2 * D / w ** 2 / r
        dT = n0 * (1 - nu) / (E * h * alpha)
        G = (released(1.002 * w, dT) - released(0.998 * w, dT)) / (0.004 * w)
        out.append((r, G / float(strip_release(n0, w, A, D)) - 1, G / (n0 ** 2 / (2 * A))))
    print("DG3 n_c/n, deviation, G over n²/2a", np.round(out, 5))
    o = np.array(out)
    assert np.abs(o[:, 1]).max() <= 5e-3 and int(o[:, 2].argmax()) == 2 and abs(o[2, 2] / (4 / 3) - 1) <= 5e-3
    assert float(strip_release(1.0, 1.0, A, D)) == 0.0


def test_dg4_released_energy_against_a_direct_maximum() -> None:
    """max over E = L Lᵀ of −N : E − ½ E : A : E."""
    rng, worst, kinds, strip_only = np.random.default_rng(5), 0.0, set(), []
    for k in range(24):
        lam = Laminate.from_angles(PLY, list(rng.choice([0.0, 45.0, -45.0, 90.0, 20.0], size=3)), T)
        N = rng.normal(size=3) * (1.0, 1.0, 0.4) - (1.5 * (k % 2), 1.5 * (k % 2), 0.0)
        A = lam.A / np.abs(lam.A).max()

        def lost(v: np.ndarray, A: np.ndarray = A, N: np.ndarray = N) -> float:
            e = np.array([v[0] ** 2, v[1] ** 2 + v[2] ** 2, 2 * v[0] * v[1]])
            return float(N @ e + 0.5 * e @ A @ e)
        best = -min(minimize(lost, rng.normal(size=3), method="BFGS", options={"gtol": 1e-12}).fun for _ in range(8))
        R, th = released_energy(A, N)
        kinds.add(bool(np.isnan(th)))
        worst = max(worst, abs(float(R) - best) / max(abs(best), 1e-3))
        if np.isnan(th):
            one = float(worst_direction(lambda f, t, A=A: np.maximum(_across(f, t), 0) ** 2 / (2 * _along(A, t)), N, np.pi)[0])
            strip_only.append(one / best)
    # control with a known answer: isotropic plies, equal compression, one direction gives (1 + ν)/2 of the maximum
    iso = np.array([[1, 0.3, 0], [0.3, 1, 0], [0, 0, 0.35]])
    known = 1.0 / (2.0 * iso[0, 0]) / float(released_energy(iso, [-1.0, -1.0, 0.0])[0])
    print("DG4 worst", worst, "kinds", kinds, "one direction only, share of the maximum", np.round(sorted(strip_only), 3), known)
    assert worst <= 1e-6 and kinds == {True, False} and max(strip_only) <= 1.0 + 1e-9 and abs(known - 0.65) <= 1e-12
    assert float(growth_energy(A, N)) == pytest.approx(4 / 3 * float(released_energy(A, N)[0]), rel=1e-14)


def _across(N: np.ndarray, t: np.ndarray) -> np.ndarray:
    c, s = np.cos(t), np.sin(t)
    return -(N[..., 0] * c * c + N[..., 1] * s * s + 2 * N[..., 2] * c * s)


def _along(A: np.ndarray, t: np.ndarray) -> np.ndarray:
    v = np.stack([np.cos(t) ** 2, np.sin(t) ** 2, 2 * np.cos(t) * np.sin(t)], -1)
    return np.einsum("...i,ij,...j->...", v, A, v)


def _circle(ratios: np.ndarray, nu: float, n: int = 80) -> np.ndarray:
    """Clamped circular plate under equal compression far beyond buckling: von Kármán's equations for the slope β = r B(s)
    and the radial force N(s), s = r², by Chebyshev collocation; Et = D = a = 1. Returns G/(n₀²/2A) at the edge, from the
    edge moment and the jump of the radial force, for n₀ over the buckling load."""
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2, np.ones(n - 1), 2] * (-1.0) ** np.arange(n + 1)
    d = np.outer(c, 1 / c) / (x[:, None] - x[None] + np.eye(n + 1))
    d = 2 * (d - np.diag(d.sum(1)))
    s, one, m, A, out = 0.5 * (x + 1), np.eye(n + 1), n + 1, 1 / (1 - nu ** 2), []
    L, r = 4 * (2 * d + s[:, None] * (d @ d)), np.sqrt(s)
    B, N = 4 * np.divide(j1(K1 * r), r, out=np.full(m, K1 / 2), where=r > 0), np.full(m, -K1 ** 2)
    for f in ratios:
        n0 = f * K1 ** 2
        for _ in range(60):
            R = np.r_[L @ B - N * B, 2 * (L @ N) + B * B]
            J = np.block([[L - np.diag(N), -np.diag(B)], [np.diag(2 * B), 2 * L]])
            R[0], J[0] = B[0], np.r_[one[0], np.zeros(m)]                                            # β(1) = 0
            R[m], J[m] = (1 - nu) * (N[0] + n0) + 2 * d[0] @ N, np.r_[np.zeros(m), (1 - nu) * one[0] + 2 * d[0]]
            step = np.linalg.solve(J, -R)
            B, N = B + step[:m], N + step[m:]
            if np.abs(step).max() < 1e-9 * max(np.abs(B).max(), np.abs(N).max()):
                break
        else:
            raise RuntimeError(f"no solution at {f}")
        out.append((0.5 * (2 * d[0] @ B) ** 2 + (N[0] + n0) ** 2 / (2 * A)) / (n0 ** 2 / (2 * A)))
    return np.array(out)


def test_dg5_round_blister_far_beyond_buckling() -> None:
    f = np.array([1.05, 1.1, 1.2, 1.5, 2, 3, 5, 8, 12, 20, 35, 60, 100, 200, 400, 1000])
    near, share = [], []
    for nu in (0.0, 0.3, 0.45):
        G = _circle(f, nu)
        R = 2 / (1 + nu)                                                                # of n²/2A, all of the energy
        near.append(G[0] / (R / (1 + 0.9021 * (1 - nu)) * (1 - 1 / f[0] ** 2)) - 1)     # Hutchinson and Suo, near buckling
        share.append(G / R)
        assert np.abs(_circle(f, nu, 110) / G - 1).max() <= 1e-6
    print("DG5 near buckling", np.round(near, 4), "share of R", *(np.round(s, 3) for s in share), sep="\n")
    assert np.abs(near).max() <= 0.01
    assert all((np.diff(s) > 0).all() and s[-1] < 1.0 and s[-1] > 0.9 for s in share)
    assert share[0][-1] * 2 > 4 / 3                                                     # one direction is no bound here


@pytest.mark.parametrize("angles,alpha", [([45.0, -45.0], (4e-5, 2.6e-5)), ([30.0], (4e-5, 2.6e-5)),
                                          ([45.0, 0.0, 90.0], (4e-5, 2.6e-5)), ([20.0], (-4e-5, 6e-5))])
def test_dg6_no_blister_releases_more(angles: list[float], alpha: tuple[float, float]) -> None:
    """Nonlinear shell on an oblique ellipse, heated between clamped edges up to 20 times its buckling load."""
    sec = LaminateSection(Laminate.from_angles(PLY, angles, T, alpha))
    mesh = disc(10, 10.0, 5.0, math.radians(20))
    sh = LaminatedShell(mesh, sec, held(mesh, {"edge": tuple(range(6))}))
    unit = -sec.thermal(1.0)[:3]
    lam, phi = sh.buckling(N=np.tile(unit, (mesh.ne, 1)), k=2)
    u, out = phi[:, 0] * (0.7 * sec.thickness / np.abs(phi[2::6, 0]).max()), []
    for f in (1.3, 1.7, 2.5, 4, 7, 12, 20):
        nl = NonlinearShell(sh, sh.pressure_load(1e-9), dT0=f * float(lam[0]))
        u = nl.load_steps([1.0], 1e-9, 60, EquilibriumPoint(0.0, u, 0.0))[0].u
        out.append(-_energy(nl, u) / (float(released_energy(sec.A, f * float(lam[0]) * unit)[0]) * float(sh.dA.sum())))
    print("DG6", angles, "one direction" if np.isfinite(released_energy(sec.A, unit)[1]) else "all directions", np.round(out, 3))
    assert out[0] > 0 and (np.diff(out) > 0).all() and out[-1] < 1.0


# ------------------------------------------------------------------------------------------------- DG7, DG8 design
CORE = PlyMaterial(ElasticTensor.orthotropic(1.0, 1.0, 1000.0, 1.0, 400.0, 200.0, 0.0, 0.0, 0.0), 5e-11, (2e-5, 2e-5), None,
                   "honeycomb", CoreData(2.0, 1.2, 6.0))


def test_dg7_index_and_derivatives() -> None:
    v = [DesignVariable("a", -90, 90), DesignVariable("t", 0.05, 0.4), DesignVariable("c", 5.0, 40.0), DesignVariable("u", 0.05, 0.3)]
    lay = LayUp((DesignLayer(CFRP, "a", "t"), DesignLayer(CFRP, 90.0, "u"), DesignLayer(CFRP, "-a", "t"), DesignLayer(CORE, 0.0, "c"),
                 DesignLayer(CFRP, "a", "u"), DesignLayer(CFRP, 0.0, "t")))
    mesh = flat_rectangle(300.0, 200.0, 8, 6)
    m = LaminateModel(mesh, lay, v, held(mesh, {"left": tuple(range(6))}))
    F = np.stack([m.shell.line_load(mesh.node_sets["right"], (-9000.0, 3000.0, 0.0)), m.shell.pressure_load(-0.02)], 1)
    dT0, dT1, q = [-60.0, 20.0], [0.0, 1.0], torch.tensor([35.0, 0.2, 12.0, 0.15], dtype=torch.float64)
    phys, d = LaminatePhysics(m, dT0, dT1), DelaminationIndex(0.3, 0.8)
    ctx = EvalContext(None, None, q, phys.solve(q, F), physics=phys)                                # type: ignore[arg-type]
    got, lam, worst = d.per_zone(ctx)[0].numpy()[..., 0], m.laminates(q.numpy())[0], 0.0
    assert [i[:2] for i in d.interfaces(m)] == [(1, False), (2, False), (1, True), (3, False), (2, True)]
    for c in (0, 1):
        e = m.shell.strains(ctx.U[:, c].numpy())[:, 0, :6]                                          # type: ignore[index]
        for k, (n, top, G) in enumerate(d.interfaces(m)):
            s = Sublaminate(lam, n, top)
            ref = s.growth(s.forces(e, dT0[c], dT1[c])) / G                                         # 1e-12 below the root
            worst = max(worst, float(np.abs(got[c, :, k] ** 2 - 1e-12 - ref).max() / ref.max()))
    st = _study(m, F, [LaminateMass(), Aggregated(d, "pnorm", 10.0, name="delamination")], dT0=dT0, dT1=dT1)
    err = []
    for x in (np.array([0.63, 0.4, 0.3, 0.7]), np.array([0.2, 0.7, 0.6, 0.45])):
        ev = st.evaluate(x)
        a, b = np.vstack([ev.df0, ev.dg])[1], _differences(st, x, 1e-4)[1]
        err.append(float(np.abs(a - b).max() / np.abs(b).max()))
    plain = LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, 0.2), DesignLayer(CFRP, 90.0, 0.2), DesignLayer(CFRP, 45.0, "t")), True), v[1:2],
                          m.shell.fixed)
    print("DG7 against the section by section value", worst, "derivatives", err)
    assert worst <= 1e-8 and max(err) <= 1e-5
    assert [i[:2] for i in DelaminationIndex(0.3).interfaces(plain)] == [(k, s) for s in (False, True) for k in (1, 2, 3)]


def test_dg8_refusals() -> None:
    lam = Laminate.from_angles(PLY, [0.0, 90.0, 0.0], T)
    for n in (0, 3):
        with pytest.raises(ValueError, match="plies"):
            Sublaminate(lam, n)
    with pytest.raises(ValueError, match="no alpha"):
        Sublaminate(lam, 1).forces(np.zeros(6), 10.0)
    with pytest.raises(ValueError, match="ratio"):
        opening_size(np.eye(3), [-1.0, 0, 0], ratio=0.0)
    for bad in ((0.0, None), (0.3, -1.0)):
        with pytest.raises(ValueError, match="G > 0"):
            DelaminationIndex(*bad)
    mesh = flat_rectangle(10.0, 10.0, 1, 1)
    single = LaminateModel(mesh, LayUp((DesignLayer(CFRP, 0.0, "t"),)), [DesignVariable("t", 0.1, 1.0)], held(mesh, {"left": (0, 1, 2)}))
    with pytest.raises(ValueError, match="no interface"):
        DelaminationIndex(0.3).interfaces(single)
