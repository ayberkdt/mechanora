"""Buckling of parts and vibrations under load against closed forms, one-dimensional problems and CalculiX.
Registered in docs/foundations/prereg/FD_T05_stability.md (BK1 to BK14)."""
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg as sla
from scipy.optimize import brentq

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.benchmarks import read_manifest
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.execution.benchmark_runs import run_benchmark
from toporlogy.execution.calculix import run_calculix, with_its_points
from toporlogy.execution.crosscheck import AGREES, crosscheck
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.fem.mesh.solid import joined
from toporlogy.fem.mesh.stability import added_stiffness, buckling, mode_errors, modes_under, yielded_before

from _calculix import CCX

E = 210e3
EVEN = Elastic(E, 0.0, rho=7.85e-9)                            # no strain across: the sections of beams stay as they are
STEEL = Elastic(E, 0.3, rho=7.85e-9)
CELLS = ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"]
needs = [pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]


def uneven(element, seed=3):
    if element in ("T4", "T10", "H8"):
        return perturb(box(3, 2, 2, 6.0, 4.0, 3.0, element), 0.12, seed=seed)
    return perturb(rectangle(4, 3, 6.0, 4.0, element), 0.12, seed=seed)


def turn(w, r):
    """w × r in the plane or in space."""
    return np.stack([-w[-1] * r[:, 1], w[-1] * r[:, 0]], axis=1) if r.shape[1] == 2 else np.cross(w, r)


# ------------------------------------------------------------------------------------------------------ BK1
@pytest.mark.parametrize("element", CELLS)
def test_bk1_any_even_gradient(element):
    """uᵀ G u of u = A x is A σ Aᵀ integrated over the part, and a shift costs nothing."""
    rng = np.random.default_rng(1)
    m = ElasticModel(uneven(element), STEEL, thickness=1.0 if element in ("T4", "T10", "H8") else 2.0).fix("left")
    dim = m.dim
    m.traction("right", rng.uniform(-3, 3, dim), case="F").traction("top", rng.uniform(-3, 3, dim), case="F")
    s = m.solve()
    G = added_stiffness(s, "F")
    sigma = s.stress("F")
    total = np.zeros((dim, dim))
    for v, (i, j) in enumerate([(0, 0), (1, 1), (0, 1)] if dim == 2 else [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]):
        total[i, j] = total[j, i] = float((sigma[..., v] * m.problem.geom.dV).sum()) * m.thickness
    size = np.abs(sigma).max() * m.problem.geom.dV.sum()
    for _ in range(3):
        A, B = rng.standard_normal((2, dim, dim))
        a, b = (m.mesh.points @ A.T).ravel(), (m.mesh.points @ B.T).ravel()
        assert abs(a @ (G @ b) - np.trace(A @ total @ B.T)) < 1e-11 * size
    shift = np.tile(rng.standard_normal(dim), m.mesh.n_nodes)
    assert np.abs(G @ shift).max() < 1e-11 * abs(G).max()
    assert abs(G - G.T).max() < 1e-13 * abs(G).max()


@pytest.mark.parametrize("element", CELLS)
def test_bk1_a_body_in_a_fluid_may_turn(element):
    """The same pressure from all sides: turning the body costs nothing if the pressure turns with it, and sets
    2 p V free (θ² per plane of the turn) if it keeps its direction."""
    m = ElasticModel(uneven(element), STEEL, plane="strain")
    dim, X = m.dim, m.mesh.points
    faces = ["left", "right", "bottom", "top"] + (["back", "front"] if dim == 3 else [])
    for f in faces:
        m.pressure(f, 5.0, case="sea")
    m.fix([0], "xy" if dim == 2 else "xyz")
    corner = [int(np.argmax(X[:, 0] - X[:, 1])), int(np.argmax(X[:, 1] - X[:, 0]))]
    m.fix([corner[0]], "y" if dim == 2 else "yz")
    if dim == 3:
        m.fix([corner[1]], "z")
    s = m.solve()
    assert np.abs(s.stress("sea")[..., :dim] + 5.0).max() < 1e-9
    V = m.problem.geom.dV.sum()
    rng = np.random.default_rng(2)
    for _ in range(3):
        w = rng.standard_normal(1 if dim == 2 else 3)
        u = turn(w, X).ravel()
        assert abs(u @ (added_stiffness(s, "sea", True) @ u)) < 1e-10 * 5.0 * V * (w @ w)
        assert abs(u @ (added_stiffness(s, "sea", False) @ u) / (-2.0 * 5.0 * V * (w @ w)) - 1.0) < 1e-10


@pytest.mark.parametrize("element", ["T6", "Q4", "T10", "H8"])
def test_bk1_a_turning_body(element):
    """In a part that turns with ω, K + G of a small turn w about any axis through the centre is
    ω² ∫ρ [(w × x)·P… ] in closed form: nothing about the axis itself, ω² (∫ρ x² − ∫ρ z²) for a tilt."""
    flat = element in ("T6", "Q4")
    mesh = rectangle(4, 2, 6.0, 4.0, element) if flat else box(3, 2, 2, 6.0, 4.0, 3.0, element)
    mesh = replace(mesh, points=mesh.points - 0.5 * (mesh.points.max(axis=0) + mesh.points.min(axis=0)))
    rho, omega = 7.85e-9, 2.0e5
    m = ElasticModel(mesh, STEEL).spin(omega, case="spin")
    X, dim = mesh.points, m.dim
    m.fix([int(np.argmin(np.linalg.norm(X, axis=1)))])
    m.fix([int(np.argmax(X[:, 0]))], "y" if dim == 2 else "yz")
    if dim == 3:
        m.fix([int(np.argmax(10.0 * X[:, 1] + X[:, 0]))], "z")
    s = m.solve()
    force = np.abs(s.reaction(None, "spin")[0]).max()
    A = s.K + added_stiffness(s, "spin")
    size = rho * omega ** 2 * m.problem.geom.dV.sum() * 6.0 ** 2
    assert force < 1e-9 * size                                                     # balanced: nothing holds it
    second = rho * np.array([6.0 * 4.0 * (3.0 if dim == 3 else 1.0) * v ** 2 / 12.0 for v in ((6.0, 4.0, 3.0)[:dim])])
    for w in (np.eye(3) if dim == 3 else [np.array([1.0])]):
        u = turn(w, X).ravel()
        got = float(u @ (A @ u)) / omega ** 2
        i = int(np.argmax(w)) if dim == 3 else 2
        wanted = 0.0 if i == 2 else second[1 - i] - second[2]                       # tilt about x: ∫ρy² − ∫ρz²
        print(element, "turn about", "xyz"[i], got, wanted)
        assert abs(got - wanted) < 1e-9 * second.sum()


@pytest.mark.parametrize("rigid", [True, False])
@pytest.mark.parametrize("dim", [2, 3])
def test_bk1_an_arm(dim, rigid):
    """A part that is held at q and carries a force F at a point p outside of it: turning all of it by w costs
    −F · w × (w × (p − q)), whatever the moment at p is."""
    rng = np.random.default_rng(4)
    mesh = uneven("T10" if dim == 3 else "T6")
    m = ElasticModel(mesh, STEEL)
    X = mesh.points
    p = np.array([9.0, 5.0, -2.0])[:dim]
    m.remote("eye", "right", p, rigid=rigid)
    F, M = rng.uniform(-9, 9, dim), rng.uniform(-9, 9, 1 if dim == 2 else 3)
    m.load_remote("eye", F, M, case="F")
    foot = mesh.facet_sets["left"]
    m.remote("foot", foot, [0.0, 0.0, 0.0][:dim], rigid=True).fix_remote("foot")
    s = m.solve()
    G = added_stiffness(s, "F")
    q = np.zeros(dim)                                              # the foot is held there, its own arm counts as well
    for _ in range(3):
        w = rng.standard_normal(1 if dim == 2 else 3)
        u = np.zeros(m.n_total)
        u[:m.n] = turn(w, X - q).ravel()
        for name, at in (("eye", p), ("foot", q)):
            first = m.points[name].first
            u[first:first + dim] = turn(w, (at - q)[None])[0]
            u[first + dim:first + dim + len(w)] = w
        r = p - q
        twice = -(w @ w) * r if dim == 2 else np.cross(w, np.cross(w, r))
        got, wanted = float(u @ (G @ u)), -float(F @ twice)
        print(dim, rigid, got, wanted)
        assert abs(got - wanted) < 1e-9 * np.linalg.norm(F) * 10.0 * (w @ w)


# ------------------------------------------------------------------------------------------------------ BK2
def column(kind, element, L=400.0, h=10.0, n=40, material=EVEN):
    """A straight strip in the plane, pressed with one newton in all."""
    m = ElasticModel(rectangle(n if element in ("Q9", "Q4") else 2 * n, 2, L, h, element), material)
    if kind == "free":
        return m.fix("left").traction("right", [-1.0 / h, 0.0], case="push")
    m.remote("head", "right").load_remote("head", [-1.0, 0.0], case="push")
    if kind == "both pinned":
        m.remote("foot", "left").fix_remote("foot", ["ux", "uy"])
    else:
        m.fix("left")
    return m.fix_remote("head", {"both pinned": ["uy"], "pinned": ["uy"], "guided": ["uy", "rz"], "sways": ["rz"]}[kind])


@pytest.mark.parametrize("element", ["T6", "Q9"])
@pytest.mark.parametrize("kind", ["free", "both pinned", "pinned", "guided", "sways"])
def test_bk2_columns(kind, element):
    L, h = 400.0, 10.0
    k = {"free": np.pi / 2, "both pinned": np.pi, "pinned": brentq(lambda x: np.tan(x) - x, 4.4, 4.6), "guided": 2 * np.pi, "sways": np.pi}[kind] / L
    P = E * h ** 3 / 12 * k ** 2
    P /= 1.0 + P / (5.0 / 6.0 * 0.5 * E * h)                                                    # shear, Engesser
    b = buckling(column(kind, element).solve(), "push", 2)
    print(kind, element, b.factors[0], P, b.factors[0] / P - 1.0, "estimated", b.errors[0], b.counted)
    assert abs(b.factors[0] / P - 1.0) < 5e-3 and b.counted and b.groups == ((0,), (1,)) and b.turning is None
    assert np.linalg.norm(b.shapes[:, :, 0], axis=1).max() == pytest.approx(1.0)


# ------------------------------------------------------------------------------------------------------ BK3
def test_bk3_a_square_column_has_every_shape_twice():
    L, h = 200.0, 10.0
    m = ElasticModel(box(20, 2, 2, L, h, h, "T10"), EVEN).fix("left").traction("right", [-1.0 / h ** 2, 0, 0], case="push")
    b = buckling(m.solve(), "push", 4)
    P = np.pi ** 2 * E * h ** 4 / 12 / (4 * L * L)
    P /= 1.0 + P / (5.0 / 6.0 * 0.5 * E * h * h)
    print(b.factors / P, b.groups, b.counted)
    assert b.groups == ((0, 1), (2, 3)) and b.counted and np.abs(b.factors[:2] / P - 1.0).max() < 0.01
    # the two shapes of a group span both directions
    tip = b.shapes[m.mesh.facet_nodes(m.facets("right")).ravel()].mean(axis=0)[1:, :2]
    assert abs(np.linalg.det(tip)) > 0.5
    # and one that is cut in two is told
    c = buckling(m.solve(), "push", 3)
    assert c.groups == ((0, 1), (2,)) and any(f.code == "group" for f in c.findings)


def test_bk3_benchmark_b03():
    r = run_benchmark(read_manifest(Path(__file__).parents[2] / "science" / "benchmarks" / "B03.yaml"))
    print(r["verdict"], r["message"], [(j["name"], j["difference"]) for j in r["judged"]])
    assert r["verdict"] == "PASS", (r["message"], [j for j in r["judged"] if not j["passed"]])


# ------------------------------------------------------------------------------------------------------ BK4
def test_bk4_a_plate():
    """Square plate, its edges stay in their plane but may turn and slide, pressed along x."""
    a, t, n = 200.0, 5.0, 16
    m = ElasticModel(box(n, n, 1, a, a, t, "T10"), STEEL)
    X = m.mesh.points
    middle = np.abs(X[:, 2] - t / 2) < 1e-9
    edge = middle & ((np.abs(X[:, 0]) < 1e-9) | (np.abs(X[:, 0] - a) < 1e-9) | (np.abs(X[:, 1]) < 1e-9) | (np.abs(X[:, 1] - a) < 1e-9))
    m.fix(np.flatnonzero(edge), "z")
    at = lambda x, y: [int(np.argmin(np.linalg.norm(X - np.array([x, y, t / 2]), axis=1)))]                     # noqa: E731
    m.fix(at(0, a / 2), "xy").fix(at(a, a / 2), "y")
    m.traction("left", [1.0 / t, 0, 0], case="push").traction("right", [-1.0 / t, 0, 0], case="push")
    b = buckling(m.solve(), "push", 2)
    D = E * t ** 3 / 12 / (1 - 0.09)
    k = 2 * (np.pi / a) ** 2                                                                # α² + β², one half wave each
    N = D * k * k / (np.pi / a) ** 2 / (1.0 + D * k / (5.0 / 6.0 * E / 2.6 * t))
    print("plate", b.factors, N, b.factors[0] / N - 1.0, "second over first", b.factors[1] / b.factors[0], b.errors)
    assert abs(b.factors[0] / N - 1.0) < 0.02 and b.counted
    assert abs(b.factors[1] / b.factors[0] / 1.5625 - 1.0) < 0.02                          # two half waves along the push


# ------------------------------------------------------------------------------------------------------ BK5
def arc(R, t, n, nr, element, first, angle):
    m = rectangle(n, nr, angle, t, element)
    a, r = first - m.points[:, 0], R - t / 2 + m.points[:, 1]                          # the top is outside
    return replace(m, points=np.column_stack([r * np.cos(a), r * np.sin(a)]))


def quarter(R=100.0, t=5.0, n=16, element="Q9"):
    m = ElasticModel(arc(R, t, n, 2, element, np.pi / 2, np.pi / 2), STEEL, plane="strain")
    return m.fix("left", "x").fix("right", "y").pressure("top", 1.0, case="water")


@pytest.mark.parametrize("element", ["T6", "Q9"])
def test_bk5_a_ring_in_water(element):
    R, t = 100.0, 5.0
    b = buckling(quarter(R, t, element=element).solve(), "water", 2)
    EI = E / (1 - 0.09) * t ** 3 / 12
    turning, straight = 3 * EI / R ** 3, 4 * EI / R ** 3 * (R / (R + t / 2)) ** 2
    print(element, b.turning / turning, b.straight / straight, b.errors, [str(f) for f in b.findings])
    assert abs(b.turning[0] / turning - 1.0) < 0.01 and abs(b.straight[0] / straight - 1.0) < 0.01
    assert b.factors[0] == b.turning[0] and not any(f.code == "no_energy" for f in b.findings)
    assert any(f.code == "pressure" for f in b.findings)


# ------------------------------------------------------------------------------------------------------ BK6
def test_bk6_a_bar_between_walls_gets_warm():
    L, h, alpha, dT = 400.0, 10.0, 1.2e-5, 10.0
    m = ElasticModel(rectangle(40, 2, L, h, "Q9"), replace(EVEN, alpha=alpha)).fix("left").fix("right").temperature(dT, case="warm")
    b = buckling(m.solve(), "warm", 1)
    P = 4 * np.pi ** 2 * E * h ** 3 / 12 / L ** 2
    P /= 1.0 + P / (5.0 / 6.0 * 0.5 * E * h)
    print("warm", b.factors, P / (E * alpha * dT * h))
    assert abs(b.factors[0] / (P / (E * alpha * dT * h)) - 1.0) < 5e-3


# ------------------------------------------------------------------------------------------------------ BK7
@pytest.mark.parametrize("e", [25.0, 100.0, -60.0])
def test_bk7_a_force_on_a_mast(e):
    """The force acts at the distance e above the head (or below it): k L tan k L = L / e."""
    L, h = 400.0, 10.0
    m = ElasticModel(rectangle(80, 2, L, h, "T6"), EVEN).fix("left").remote("top", "right", [L + e, h / 2])
    b = buckling(m.load_remote("top", [-1.0, 0.0], case="push").solve(), "push", 1)
    hi = np.pi / 2 if e > 0 else np.pi
    k = brentq(lambda x: np.cos(x) - e / L * x * np.sin(x), 1e-6 if e > 0 else np.pi / 2, hi) / L
    P = E * h ** 3 / 12 * k * k
    print("mast", e, b.factors[0] / P - 1.0)
    assert abs(b.factors[0] / P - 1.0) < 5e-3


def polynomials(first, n, s):
    """s^first times Legendre's polynomials on (0, 1), and two derivatives: rows (n, points)."""
    from numpy.polynomial import legendre as leg
    out = np.zeros((3, n, len(s)))
    p = [s ** first, first * s ** (first - 1), first * (first - 1) * s ** max(first - 2, 0)]
    for j in range(n):
        c = np.eye(n)[j]
        q = [leg.legval(2 * s - 1, c), 2 * leg.legval(2 * s - 1, leg.legder(c)), 4 * leg.legval(2 * s - 1, leg.legder(c, 2))]
        out[:, j] = p[0] * q[0], p[1] * q[0] + p[0] * q[1], p[2] * q[0] + 2 * p[1] * q[1] + p[0] * q[2]
    return out


def sideways(EI, GJ, EC, L, a, plane_end):
    """Smallest force at the end of a cantilever, at the height a above the middle of its section, under which it moves
    sideways: least energy over polynomials for the twist φ, from GJ φ'² + E C φ''² − M² φ²/(E I) with M = P (L − x)
    and − P a φ(L)²."""
    x, w = np.polynomial.legendre.leggauss(40)
    s, w = 0.5 * (x + 1.0), 0.5 * w
    first, n = 2 if EC else 1, 12
    f, d, dd = polynomials(first, n, s) / np.array([1.0, L, L * L])[:, None, None]
    end, slope = polynomials(first, n, np.ones(1))[:2, :, 0]
    K = L * (GJ * (d * w) @ d.T + EC * (dd * w) @ dd.T)
    B = L / EI * (f * w * (L * (1.0 - s)) ** 2) @ f.T
    Z = sla.null_space(slope[None]) if plane_end else np.eye(n)

    def least(P):
        return float(np.linalg.eigvalsh(Z.T @ (K - P * P * B - P * a * np.outer(end, end)) @ Z)[0])
    P = 4.013 * np.sqrt(EI * GJ) / L ** 2
    lo, hi = 0.0, 0.2 * P
    while least(hi) > 0.0:
        lo, hi = hi, hi + 0.05 * P
    return brentq(least, lo, hi, xtol=1e-12 * P)


def narrow(a, rigid, cells):
    """(factor over the load of the one-dimensional problem − 1, estimated error)"""
    L, h, b = 240.0, 20.0, 2.0
    G = 0.5 * E
    J = h * b ** 3 / 3 * (1 - 0.630 * b / h * (1 - (b / h) ** 4 / 12))
    P = sideways(E * h * b ** 3 / 12, G * J, E * (h * b) ** 3 / 144, L, a, rigid)
    m = ElasticModel(box(*cells, 1, L, h, b, "T10"), EVEN).fix("left")                             # x along, y up
    m.remote("tip", "right", [L, h / 2 + a, b / 2], rigid=rigid).load_remote("tip", [0.0, -1.0, 0.0], case="load")
    r = buckling(m.solve(), "load", 1)
    print("sideways", a, rigid, cells, r.factors[0], P, r.factors[0] / P - 1.0, r.errors)
    return r.factors[0] / P - 1.0, r.errors[0], P


def test_bk7_timoshenko_s_number():
    assert abs(sideways(1.0, 1.0, 0.0, 1.0, 0.0, False) / 4.0126 - 1.0) < 1e-4


@pytest.mark.parametrize("rigid", [True, False])
@pytest.mark.parametrize("a", [-10.0, 0.0, 10.0])
def test_bk7_a_narrow_beam_moves_sideways(a, rigid):
    assert abs(narrow(a, rigid, (60, 6))[0]) < 0.02


@pytest.mark.xfail(strict=True, reason="missed as registered: 36 x 4 cells of T10 give 2.3 % more than the one-dimensional problem, 2 % were allowed; 72 x 8 give 0.7 %, 108 x 12 0.3 %")
def test_bk7_on_the_registered_mesh():
    assert abs(narrow(0.0, False, (36, 4))[0]) < 0.02


# ------------------------------------------------------------------------------------------------------ BK8
def test_bk8_a_beam_under_load_sounds_lower():
    m = column("both pinned", "Q9")
    m.load_remote("head", [1.0, 0.0], case="pull")
    s = m.solve()
    P = buckling(s, "push", 1).factors[0]
    f0, U0 = m.modes(1)
    L, h = 400.0, 10.0
    exact = np.pi / 2 / L ** 2 * np.sqrt(E * h ** 2 / 12 / EVEN.rho)
    assert abs(f0[0] / exact - 1.0) < 5e-3
    for q in (0.5, 0.9, 0.99, -1.0):
        t = s.combined({"now": {"push" if q > 0 else "pull": abs(q) * P}})
        f, U = modes_under(t, "now", 1)
        print("under", q, f[0] / f0[0], np.sqrt(1 - q), mode_errors(m, f, U, t, "now"), mode_errors(m, f0, U0))
        assert abs((f[0] / f0[0]) ** 2 - (1 - q)) < 2e-3 * (1 - q) + 2e-5
    with pytest.raises(ModelError, match="buckled the part already"):
        modes_under(s.combined({"now": {"push": 1.01 * P}}), "now", 1)


def test_bk8_a_blade_that_turns():
    """A strip that is clamped at the axis and swings in the plane of its turn: least energy over polynomials with the
    tension ½ ρ A Ω² (L² − x²) and the centrifugal force that follows, − ρ A Ω² w²."""
    L, h = 400.0, 10.0
    EI, rA = E * h ** 3 / 12, EVEN.rho * h
    x, w = np.polynomial.legendre.leggauss(40)
    s, w = 0.5 * (x + 1.0), 0.5 * w
    f, d, dd = polynomials(2, 11, s) / np.array([1.0, L, L * L])[:, None, None]
    M = L * rA * (f * w) @ f.T
    f0 = np.sqrt(sla.eigh(L * EI * (dd * w) @ dd.T, M, eigvals_only=True)[0]) / (2 * np.pi)
    assert abs(f0 / (1.8751040687 ** 2 / (2 * np.pi * L ** 2) * np.sqrt(EI / rA)) - 1.0) < 1e-8
    for ratio in (1.0, 2.0):
        W = ratio * 2 * np.pi * f0
        T = 0.5 * rA * W ** 2 * L ** 2 * (1 - s ** 2)
        K = L * (EI * (dd * w) @ dd.T + (d * w * T) @ d.T) - W ** 2 * M
        want = np.sqrt(sla.eigh(K, M, eigvals_only=True)[0]) / (2 * np.pi)
        m = ElasticModel(rectangle(40, 2, L, h, "Q9"), EVEN).fix("left").spin(W, point=[0.0, h / 2], case="spin")
        got = modes_under(m.solve(), "spin", 1)[0][0]
        print("blade", ratio, got, want, got / want - 1.0, "at rest", f0)
        assert abs(got / want - 1.0) < 5e-3


# ------------------------------------------------------------------------------------------------------ BK9
def test_bk9_the_tangent_of_a_history_says_the_same():
    """The ring in water with large displacements: no negative eigenvalue below the factor, one above it."""
    m = quarter()
    P = buckling(m.solve(), "water", 1).factors[0]
    s = PartHistory(m, large=True).run({"water": Course([0, 1.02], [0, 1.02 * P])}, 0.17, {"below": 0.98, "above": 1.02})
    seen = {n: s.state(n).negative for n in s.names}
    print("history", seen, s.stopped)
    assert seen == {"below": 0, "above": 1}


# ------------------------------------------------------------------------------------------------------ BK10
TWICE = pytest.mark.xfail(strict=True, reason="missed as registered: CalculiX 2.21 gives twice our factors for its plane cell of four nodes (CPE4); a slab of the same cells (H8, held across) has ours in both programs")


@pytest.mark.parametrize("element", [pytest.param(e, marks=[*needs, *([TWICE] if e == "Q4" else [])]) for e in ("T3", "T6", "Q4", "T4", "T10", "H8")])
def test_bk10_the_same_cells_in_calculix(element, tmp_path):
    """Traction, weight and pressure together, without and with a held tension: factors; frequencies under the tension
    in a part that is warm. It takes no temperature in a search for buckling."""
    solid = element in ("T4", "T10", "H8")
    mesh = box(12, 2, 2, 120.0, 12.0, 8.0, element) if solid else rectangle(24, 3, 120.0, 9.0, element)
    m = ElasticModel(perturb(mesh, 0.1, seed=5), replace(STEEL, alpha=1.2e-5), plane="strain").fix("left")
    e = np.eye(m.dim)
    m.traction("right", -4.0 * e[0] + 0.02 * e[1], case="push").pressure("top", 0.05, case="push").gravity(-9.81e6 * e[1], case="push")
    m.traction("right", 5.0 * e[0], case="pull").traction("right", 5.0 * e[0], case="warm")
    if element not in ("Q4", "H8"):                                    # it takes one mean temperature in such a cell
        m.temperature(lambda X: 3.0 + 0.05 * X[:, 0] + 0.02 * X[:, 1] ** 2, case="warm")
    m = with_its_points(m)
    s = m.solve()
    ours = buckling(s, "push", 3)
    there = run_calculix(m, tmp_path / "a", "push", buckling=3).factors
    held = buckling(s, "push", 3, held="pull").straight
    held_there = run_calculix(m, tmp_path / "b", "push", buckling=3, held="pull").factors
    f = modes_under(s, "warm", 3)[0]
    f_there = run_calculix(m, tmp_path / "c", "warm", modes=3, held="warm").frequencies
    r = [float(np.abs(a / b[:3] - 1.0).max()) for a, b in ((ours.straight, there), (held, held_there), (f, f_there))]
    print(element, [f"{v:.1e}" for v in r], ours.straight)
    assert r[0] < 1e-5 and max(r[1:]) < 1e-5 + 10 * 5.0 / E


@pytest.mark.parametrize("dummy", [pytest.param(0, marks=needs)])
def test_bk10_plane_cells_of_four_nodes(dummy, tmp_path):
    """Which of the two is right: the slab of the same cells has our factors here and there, and theirs are twice."""
    def models():
        yield "plane", ElasticModel(rectangle(24, 3, 120.0, 9.0, "Q4"), STEEL, plane="strain")
        slab = ElasticModel(box(24, 3, 1, 120.0, 9.0, 5.0, "H8"), STEEL)
        yield "slab", slab.fix(np.arange(slab.mesh.n_nodes), "z")
    here, there = {}, {}
    for name, m in models():
        m.fix("left").traction("right", -4.0 * np.eye(m.dim)[0], case="push")
        here[name] = buckling(m.solve(), "push", 3).factors
        there[name] = run_calculix(m, tmp_path / name, "push", buckling=3).factors
    print(here, there)
    assert np.abs(here["slab"] / here["plane"] - 1.0).max() < 1e-8 and np.abs(there["slab"] / here["slab"] - 1.0).max() < 1e-6
    assert np.abs(there["plane"] / here["plane"] - 2.0).max() < 1e-5


@pytest.mark.parametrize("dummy", [pytest.param(0, marks=needs)])
def test_bk10_from_a_file(dummy, tmp_path):
    """A ring in water with an uneven mesh and a hole in its wall, and frequencies under the pressure."""
    spec = {"name": "ring", "plane": "strain", "part": {"type": "drawing", "outline": {"type": "circle", "centre": [0, 0], "radius": 52.5, "name": "outside"},
                                                        "holes": [{"type": "circle", "centre": [0, 0], "radius": 47.5, "name": "inside"},
                                                                  {"type": "circle", "centre": [50, 0], "radius": 1.0, "name": "hole"}]},
            "mesh": {"size": 4, "element": "T6", "near": {"hole": 0.8}}, "material": {"E": 210e3, "nu": 0.3, "rho": 7.85e-9},
            "supports": [{"type": "fixed", "where": {"set": "inside", "y": [-50, -40]}}], "loads": {"water": [{"type": "pressure", "where": "outside", "value": 1.0}], "push": [{"type": "traction", "where": "hole", "value": [0.0, 1.0]}]},
            "buckling": [{"case": "water", "modes": 3}], "modes": {"number": 3, "under": "push"},
            "output": {"folder": str(tmp_path), "vtu": False, "report": False}}
    said = []
    r, folder, code = crosscheck(spec, tmp_path / "out", echo=said.append)
    print("\n".join(said))
    assert code == 0 and r["verdict"] == AGREES and {c["case"] for c in r["cases"]} == {"water", "push", "buckling under water", "natural frequencies under push"}


# ------------------------------------------------------------------------------------------------------ BK11
def test_bk11_signs_sizes_and_combinations():
    m = ElasticModel(rectangle(40, 2, 300.0, 10.0, "T6"), STEEL).fix("left")
    m.traction("right", [-1.0, 0.0], case="push").traction("right", [1.0, 0.0], case="pull").pressure("top", 0.01, case="side")
    s = m.solve().combined({"both": {"push": 1.0, "side": 1.0}, "twice": {"push": 2.0, "side": 2.0}, "back": {"pull": -1.0}}).combined({"again": {"twice": 0.5}})
    one = buckling(s, "push", 2)
    P = one.factors[0]
    none = buckling(s, "pull", 2)
    assert len(none.factors) == 0 and none.shapes.shape == (m.mesh.n_nodes, 2, 0) and none.counted is None
    assert abs(none.reverse / P - 1.0) < 1e-6 and one.reverse is None
    assert np.abs(buckling(s, "back", 2).factors / one.factors - 1.0).max() < 1e-9
    both, twice, again = (buckling(s, k, 2) for k in ("both", "twice", "again"))
    for a, b, f in ((both, twice, 2.0), (both, again, 1.0)):
        assert np.abs(b.turning * f / a.turning - 1.0).max() < 1e-9 and np.abs(b.straight * f / a.straight - 1.0).max() < 1e-9
    assert np.abs(both.turning / both.straight - 1.0).max() > 1e-6
    # a tension that is held adds itself, but for the way in which it spreads the push over the clamped end
    held = buckling(s, "push", 2, held="pull")
    assert np.abs(held.factors / (one.factors + 1.0) - 1.0).max() < 1e-5 + 10.0 / E
    # a stiffer part, and other units of length
    stiff = ElasticModel(m.mesh, replace(STEEL, E=4 * E)).fix("left").traction("right", [-1.0, 0.0], case="push").solve()
    metres = ElasticModel(replace(m.mesh, points=1e-3 * m.mesh.points), Elastic(E * 1e6, 0.3), thickness=1e-3).fix("left").traction("right", [-1.0e6, 0.0], case="push").solve()
    assert abs(buckling(stiff, "push", 1).factors[0] / (4 * P) - 1.0) < 1e-9
    assert abs(buckling(metres, "push", 1).factors[0] / P - 1.0) < 1e-9


# ------------------------------------------------------------------------------------------------------ BK12
@pytest.mark.parametrize("element,n", [("T3", 40), ("Q4", 20), ("T6", 5), ("Q9", 3)])
def test_bk12_the_estimated_error(element, n):
    """Cells that are too large, against a fine mesh of Q9."""
    def first(e, k):
        return buckling(column("pinned", e, L=200.0, h=10.0, n=k, material=STEEL).solve(), "push", 1)
    b, fine = first(element, n), first("Q9", 80).factors[0]
    true = 1.0 - fine / b.factors[0]
    print(element, "true", true, "estimated", b.errors[0])
    assert true > 1e-3 and 0.3 < b.errors[0] / true < 3.0


# ------------------------------------------------------------------------------------------------------ BK13
FILE = {"name": "strip", "part": {"type": "rectangle", "size": [300, 10], "cells": [30, 2]}, "mesh": {"element": "T6"},
        "material": {"E": 210e3, "nu": 0.3, "rho": 7.85e-9, "yield": 235.0}, "supports": [{"type": "fixed", "where": "left"}],
        "loads": {"push": [{"type": "traction", "where": "right", "value": [-10.0, 0.0]}], "side": [{"type": "traction", "where": "right", "value": [0.0, 0.01]}],
                  "pull": [{"type": "traction", "where": "right", "value": [10.0, 0.0]}]}}
P1 = np.pi ** 2 * 210e3 / 12 * 10.0 ** 2 / (4 * 300.0 ** 2) / 10.0                                        # Euler, 4.8 times the push


def test_bk13_a_file(tmp_path, capsys):
    first = run_analysis(read_analysis({**FILE, "buckling": ["push"]})).summary["buckling"][0]["factors"][0]
    spec = {**FILE, "combinations": {"all": {"push": 1.0, "side": 1.0}}, "buckling": [{"case": "push", "modes": 3}, {"case": "all", "held": "pull"}, "pull"],
            "modes": {"number": 2, "under": "push"}, "output": {"folder": str(tmp_path)},
            "limits": [{"buckling": "push", "lower": 3.0}, {"buckling": "push", "lower": 6.0}, {"buckling": "push", "lower": first}, {"buckling": "pull", "lower": 100.0}, {"frequency": 1, "lower": 10.0}]}
    o, folder, code = analyse(spec)
    text = capsys.readouterr().out
    r = json.loads((folder / "results.json").read_text(encoding="utf-8"))
    push, both, pull = r["buckling"]
    print(push, both, pull, [v["verdict"] for v in r["limits"]])
    assert abs(push["factors"][0] / P1 - 1.0) < 5e-3 and len(push["factors"]) == 3 and push["counted"]
    assert abs(both["factors"][0] - push["factors"][0] - 1.0) < 1e-3 and both["held"] == "pull"
    assert pull["factors"] == [] and abs(pull["reverse"] / push["factors"][0] - 1.0) < 1e-6
    assert [v["verdict"] for v in r["limits"]] == ["PASS", "FAIL", "UNVERIFIED", "PASS", "PASS"] and code == 1
    f0 = run_analysis(read_analysis({**FILE, "modes": 2})).summary["frequencies"][0]["frequency"]
    f = r["frequencies"][0]["frequency"]
    assert r["frequencies under"] == "push" and 0.85 < f / f0 < 0.92                        # √(1 − 1/4.8) for a sine
    codes = {q["code"] for q in r["findings"]}
    assert {"second_order", "buckling_plane", "buckling_none"} <= codes and "buckled" not in codes
    assert "buckling under push: " in text and "under push" in text and "natural frequency 1" in text
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert "Buckling under push" in page and "Buckling under all with pull acting all the time" in page and "Natural frequencies while push acts" in page
    assert "counted: no smaller factor was missed" in page and "do not buckle the part" in page
    vtu = (folder / "fields.vtu").read_text(encoding="utf-8", errors="ignore")
    assert "push buckling 1" in vtu


def test_bk13_what_a_factor_means_for_the_rest():
    def codes(load, **more):
        loads = {"push": [{"type": "traction", "where": "right", "value": [-load, 0.0]}]}
        r = run_analysis(read_analysis({**FILE, "loads": loads, "buckling": "push", **more})).summary
        return {q["code"]: q["level"] for q in r["findings"]}, r
    seen, r = codes(60.0)                                                                                  # above Euler's load
    assert seen["buckled"] == "error" and r["status"] == "check"
    assert codes(30.0)[0]["second_order"] == "warning" and codes(10.0)[0]["second_order"] == "note" and "second_order" not in codes(1.0)[0]
    short = {"part": {"type": "rectangle", "size": [60, 10], "cells": [12, 2]}}
    seen, r = codes(10.0, **short)                                                    # buckles at 1000 MPa, yields at 235
    assert seen["yields_first"] == "warning" and "yields_first" not in codes(10.0)[0]
    m = ElasticModel(rectangle(12, 2, 60.0, 10.0, "T6"), STEEL).fix("left").traction("right", [-10.0, 0.0], case="push").solve()
    b = buckling(m, "push", 1)
    assert yielded_before(m, b, [None]) == 0.0 and yielded_before(m, b, [0.5 * b.factors[0] * 10.0]) > 0.99


def test_bk13_wrong_files():
    base = {**FILE, "buckling": [{"case": "push"}]}
    wrong = {
        "no such case": ({"buckling": [{"case": "psh"}]}, "buckling.0.case", "push"),
        "no case of several": ({"buckling": [{"modes": 2}]}, "buckling.0.case", "is missing"),
        "no such held": ({"buckling": [{"case": "push", "held": "weight"}]}, "buckling.0.held", "no load case"),
        "held is the case": ({"buckling": [{"case": "push", "held": "push"}]}, "buckling.0.held", "grow and be held"),
        "twice": ({"buckling": ["push", "push"]}, "buckling.1.case", "asked for twice"),
        "no shapes": ({"buckling": [{"case": "push", "modes": 0}]}, "buckling.0.modes", ""),
        "unknown key": ({"buckling": [{"case": "push", "number": 2}]}, "buckling.0.number", "unknown key"),
        "limit without": ({"limits": [{"buckling": "side", "lower": 2.0}]}, "limits.0.buckling", "no buckling is asked"),
        "limit above": ({"limits": [{"buckling": "push", "upper": 2.0}]}, "limits.0", ""),
        "modes under nothing": ({"modes": {"number": 2, "under": "wind"}}, "modes.under", "no load case"),
        "modes without number": ({"modes": {"under": "push"}}, "modes.number", "is missing"),
        "a history": ({"history": {"step": 0.5, "report": {"end": 1.0}, "loads": {k: {"ramp": 1.0} for k in FILE["loads"]}}}, "buckling", "history says by itself"),
        "a body of revolution": ({"plane": "axisymmetric", "supports": [{"type": "fixed", "where": "left", "components": "y"}]}, "buckling", "waves around its axis"),
    }
    for name, (change, place, words) in wrong.items():
        with pytest.raises(ConfigError) as e:
            read_analysis({**base, **change})
        assert any(p.startswith(place) and words in t for p, t in e.value.errors), (name, e.value.errors)
    read_analysis(base)
    for change, place, words in (({"loads": {"push": FILE["loads"]["push"], "pull": [{"type": "traction", "where": "right", "value": [-100.0, 0.0]}]}, "buckling": [{"case": "push", "held": "pull"}]}, "buckling.0", "alone buckle the part"),
                                 ({"loads": {"push": [{"type": "traction", "where": "right", "value": [-60.0, 0.0]}]}, "modes": {"number": 1, "under": "push"}}, "modes.under", "buckled the part already")):
        with pytest.raises(ConfigError) as e:
            run_analysis(read_analysis({**base, **change}))
        assert any(p == place and words in t for p, t in e.value.errors), e.value.errors


def test_bk13_refusals():
    ring = ElasticModel(rectangle(4, 2, 5.0, 2.0, "Q9"), STEEL, plane="axisymmetric").fix("bottom", "y").pressure("right", 1.0).solve()
    with pytest.raises(ModelError, match="waves around its axis"):
        buckling(ring)
    m = quarter()
    s = PartHistory(m).run({"water": Course([0, 1], [0, 1])}, 0.5, {"end": 1.0})
    for f in (buckling, modes_under):
        with pytest.raises(ModelError, match="start from a linear solution"):
            f(s, "end")
    lin = m.solve()
    with pytest.raises(ModelError, match="no load case"):
        buckling(lin, "wind")
    with pytest.raises(ModelError, match="1 or more"):
        buckling(lin, "water", 0)
    with pytest.raises(ModelError, match="grow and be held"):
        buckling(lin, "water", 1, held="water")
    with pytest.raises(ModelError, match="direct method"):
        m.modes(1, method="iterative", added=added_stiffness(lin))


# ------------------------------------------------------------------------------------------------------ BK14
@pytest.mark.parametrize("element", CELLS)
def test_bk14_the_shared_kernel(element):
    """The stiffness of a prestress against the sum written out, and the matrix of the design responses."""
    m = ElasticModel(uneven(element), STEEL).fix("left").traction("right", np.arange(1.0, get_dim(element) + 1), case="F")
    s, g = m.solve(), m.problem.geom
    sigma = s.stress("F")
    S = np.zeros((*sigma.shape[:2], m.dim, m.dim))
    for v, (i, j) in enumerate([(0, 0), (1, 1), (0, 1)] if m.dim == 2 else [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]):
        S[..., i, j] = S[..., j, i] = sigma[..., v]
    k = np.einsum("eqai,eqij,eqbj,eq->eab", g.dNdx, S, g.dNdx, g.dV)
    full = np.einsum("eab,cd->eacbd", k, np.eye(m.dim)).reshape(len(k), g.dNdx.shape[2] * m.dim, -1)
    assert np.abs(kn.prestress_stiffness(g.dNdx, sigma, g.dV) - full).max() < 1e-13 * np.abs(full).max()


def get_dim(element):
    return 3 if element in ("T4", "T10", "H8") else 2


def test_bk14_two_half_rings_are_one():
    """The whole ring: every shape twice, and the factor of its quarter, which has the same cells."""
    ring = joined(arc(100.0, 5.0, 32, 2, "Q9", np.pi, np.pi), arc(100.0, 5.0, 32, 2, "Q9", 0.0, np.pi))
    m = ElasticModel(ring, STEEL, plane="strain")
    X = ring.points
    at = lambda x, y: [int(np.argmin(np.hypot(X[:, 0] - x, X[:, 1] - y)))]                                 # noqa: E731
    m.fix(at(100, 0), "y").fix(at(-100, 0), "y").fix(at(0, 100), "x").pressure("top", 1.0, case="water")
    b = buckling(m.solve(), "water", 2)
    q = buckling(quarter().solve(), "water", 1)
    print("ring", b.turning, q.turning, b.groups, b.counted)
    assert b.groups == ((0, 1),) and b.counted and np.abs(b.turning / q.turning[0] - 1.0).max() < 5e-3
