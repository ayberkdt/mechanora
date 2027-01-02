"""C03 of the foundation plan: bars and beams (``docs/foundations/prereg/FD_C03_frames.md``).

The twelve checks of an element run in ``test_element_checks.py`` (cases ``beam …`` and ``bar …``). Here:

* FR1: closed forms for rods, cantilevers, supported and clamped beams, temperature, settlement.
* FR2: slenderness from 1 to 10⁴ without locking.
* FR3: stiffness and mass of a frame in space in another program (pyfe3d).
* FR4: numbers of the sections against solutions of torsion and shear on a mesh of the section.
* FR5: section forces and stresses.
* FR6: bars and hinges.
* FR7: reference lines beside the centroid, rigid links.
* FR8: frequencies, and the frame in the dynamics.
* FR9: a short beam as a solid.
* FR10: the frame as a structure like any other.
* FR11: what is refused.
* FR12: torsion with warping (31 December 2026).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from _element_cases import timoshenko_frequency
from scipy.linalg import eigh

from toporlogy.configuration.benchmarks import read_manifest
from toporlogy.core.conformance import failed_checks
from toporlogy.core.drawing import Outline, circle, enclosed_area, polygon
from toporlogy.execution.benchmark_runs import run_benchmark
from toporlogy.execution.independent_codes import pyfe3d_frame
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.problem import Dirichlet, HeatProblem
from toporlogy.fem.modal_analysis import modal_analysis, structural_model
from toporlogy.fem.structure import check_structure

E, NU, RHO = 70e3, 0.33, 2.7e-9
G = E / 2 / (1 + NU)
METAL = Elastic(E, NU, rho=RHO, alpha=2.3e-5)
FOLDER = Path(__file__).resolve().parents[2] / "science" / "benchmarks"


def line(L: float, n: int = 1, dim: int = 3, direction=(1.0, 0.0, 0.0), at=None) -> tuple[np.ndarray, np.ndarray]:
    """Points and members of a straight line; ``at``: places between 0 and 1."""
    s = np.linspace(0, 1, n + 1) if at is None else np.array([0.0, *at, 1.0])
    d = np.array(direction[:dim], float)
    return L * s[:, None] * d / np.linalg.norm(d), np.column_stack([np.arange(len(s) - 1), np.arange(1, len(s))])


# ------------------------------------------------------------------------------------------------------ FR1: closed forms
@pytest.mark.parametrize("direction", [(1, 0, 0), (0, 0, 1), (2, -1, 3)], ids=str)
@pytest.mark.parametrize("n", [1, 3])
def test_fr1_rod_pulled_and_twisted(direction, n):
    s, L, P, T, g = Section.tube(30, 4), 800.0, 4e3, 5e4, 9810.0
    X, m = line(L, n, direction=direction)
    e = np.array(direction) / np.linalg.norm(direction)
    r = Frame(X, m, s, METAL).fix(0).force(n, P * e, T * e).gravity(g * e, case="weight").solve()
    u, turn = r.displacement()[-1] @ e, r.rotation()[-1] @ e
    assert u == pytest.approx(P * L / (E * s.A), rel=1e-10) and turn == pytest.approx(T * L / (G * s.J), rel=1e-10)
    F, M = r.reaction(0)
    assert F @ e == pytest.approx(-P, rel=1e-10) and M @ e == pytest.approx(-T, rel=1e-10)
    w = RHO * g * s.A
    assert r.displacement("weight")[-1] @ e == pytest.approx(w * L ** 2 / 2 / (E * s.A), rel=1e-10)
    first = r.forces(0, case="weight")
    x = np.linspace(0, L / n, 21)
    np.testing.assert_allclose(first[:, 0], w * (L - x), rtol=1e-10, atol=1e-10 * w * L)
    middle = r.along(0, [0.4 * L / n], case="weight")[0, :3] @ e
    a = 0.4 * L / n
    assert middle == pytest.approx(w * (L * a - a * a / 2) / (E * s.A), rel=1e-10)


@pytest.mark.parametrize("shear", [True, False])
@pytest.mark.parametrize("across", ["y", "z"])
def test_fr1_cantilever(shear, across):
    s, L, P = Section.rectangle(20, 30), 100.0, 500.0
    X, m = line(L, direction=(1, 2, -0.5))
    f = Frame(X, m, s, METAL, up=(0.3, 0.1, 1), shear=shear)
    ex, ey, ez = f.T[0]
    load, I = (ey, s.Iz) if across == "y" else (ez, s.Iy)
    r = f.fix(0).force(1, P * load).solve()
    want = P * L ** 3 / (3 * E * I) + (P * L / (5 / 6 * G * s.A) if shear else 0)
    assert r.displacement()[1] @ load == pytest.approx(want, rel=1e-10)
    turn = ez if across == "y" else -ey                                                  # to push along z turns about −y
    assert r.rotation()[1] @ turn == pytest.approx(P * L ** 2 / (2 * E * I), rel=1e-10)
    F, M = r.reaction(0)
    np.testing.assert_allclose(F, -P * load, atol=1e-7 * P)
    np.testing.assert_allclose(M, -P * L * turn, atol=1e-7 * P * L)
    q = r.forces(0, [0.0, 0.5 * L, L])
    V, B = (1, 5) if across == "y" else (2, 4)
    np.testing.assert_allclose(q[:, V], P, rtol=1e-9)
    np.testing.assert_allclose(q[:, B], np.array([1, 0.5, 0]) * P * L * (1 if across == "y" else -1), atol=1e-7 * P * L)
    edge = np.abs(r.stress(0, [0.0])).max()
    assert edge == pytest.approx(P * L * (15 if across == "y" else 10) / I, rel=1e-9)


@pytest.mark.parametrize("dim", [2, 3])
def test_fr1_point_load_between_two_supports(dim):
    """The load at 0.3 of the length; the point under it is one of the frame."""
    s, L, P = Section.rectangle(20, 30), 600.0, 900.0
    X, m = line(L, dim=dim, at=[0.3])
    f = Frame(X, m, s, METAL)
    down = np.array([0, -1.0] if dim == 2 else [0, 0, -1.0])
    f.fix(0, "x y" if dim == 2 else "x y z rx").fix(2, "y" if dim == 2 else "y z").force(1, P * down)
    r, a, b, I = f.solve(), 0.3 * L, 0.7 * L, s.Iz
    want = P * a ** 2 * b ** 2 / (3 * E * I * L) + P * a * b / (5 / 6 * G * s.A * L)
    assert r.displacement()[1] @ down == pytest.approx(want, rel=1e-10)
    assert r.reaction(0)[0] @ down == pytest.approx(-P * b / L, rel=1e-10)
    assert r.reaction(2)[0] @ down == pytest.approx(-P * a / L, rel=1e-10)
    M = r.forces(0, [a])[0, -1], r.forces(1, [0.0])[0, -1]
    np.testing.assert_allclose(np.abs(M), P * a * b / L, rtol=1e-10)
    V = r.forces(0)[:, 1], r.forces(1)[:, 1]
    np.testing.assert_allclose(np.ptp(np.concatenate(V)), P, rtol=1e-10)                  # the jump is the load


def test_fr1_clamped_beams_under_loads_along_them():
    s, L, q = Section.rectangle(20, 30), 700.0, 3.0
    X, m = line(L, dim=2)
    EI, GA = E * s.Iz, 5 / 6 * G * s.A
    r = Frame(X, m, s, METAL).fix([0, 1]).line_load(None, [0, -q]).solve()
    np.testing.assert_allclose(r.forces(0, [0, L / 2, L])[:, 2], np.array([-1 / 12, 1 / 24, -1 / 12]) * q * L ** 2, rtol=1e-9)
    assert -r.along(0, [L / 2])[0, 1] == pytest.approx(q * L ** 4 / (384 * EI) + q * L ** 2 / (8 * GA), rel=1e-10)
    # a load that grows from nothing: end moments q L²/30 and q L²/20 without shear
    t = Frame(X, m, s, METAL, shear=False).fix([0, 1]).line_load(0, [0, 0], [0, -q]).solve()
    np.testing.assert_allclose(np.abs(t.forces(0, [0, L])[:, 2]), [q * L ** 2 / 30, q * L ** 2 / 20], rtol=1e-9)
    np.testing.assert_allclose([t.reaction(0)[0][1], t.reaction(1)[0][1]], [3 / 20 * q * L, 7 / 20 * q * L], rtol=1e-9)
    # one end clamped, the other on a support, shear included: the support brings the end of the cantilever back
    p = Frame(X, m, s, METAL).fix(0).fix(1, "y").line_load(0, [0, -q]).solve()
    want = (q * L ** 4 / (8 * EI) + q * L ** 2 / (2 * GA)) / (L ** 3 / (3 * EI) + L / GA)
    assert p.reaction(1)[0][1] == pytest.approx(want, rel=1e-10)


def test_fr1_more_members_change_nothing():
    """The points of the frame lie on the exact line whatever the number of members, under loads along them."""
    s, L = Section.tube(40, 3), 900.0
    tips = []
    for n in (1, 2, 5):
        X, m = line(L, n, direction=(1, 1, 0.4))
        f = Frame(X, m, s, METAL).fix(0).fix(n, "z").line_load(None, [0.1, -0.7, 0.4]).gravity([0, 0, -9810.0])
        r = f.solve()
        tips.append(np.concatenate([r.displacement()[-1], r.rotation()[-1]]))
        x = np.linspace(0, L / n, 7)
        cut = r.forces(n - 1, x)[:, [1, 2, 4, 5]]
        assert np.abs(cut[-1, 2:]).max() < 1e-7 * np.abs(cut).max()                         # no moment at the free end
    np.testing.assert_allclose(tips[1], tips[0], rtol=1e-9)
    np.testing.assert_allclose(tips[2], tips[0], rtol=1e-9)


def test_fr1_temperature_and_settlement():
    s, L, T, slope = Section.rectangle(20, 30), 500.0, 80.0, 2.0
    X, m = line(L, 2, dim=2)
    a = METAL.alpha
    held = Frame(X, m, s, METAL).fix([0, 2]).temperature(None, T, slope).solve()
    np.testing.assert_allclose(held.forces(1)[:, [0, 2]], np.tile([-E * s.A * a * T, E * s.Iz * a * slope], (21, 1)), rtol=1e-9)
    assert np.abs(held.displacement()).max() < 1e-12 * L and np.abs(held.along(0)).max() < 1e-12 * L
    free = Frame(X, m, s, METAL).fix(0).temperature(None, T, slope).solve()
    u, v = free.displacement()[-1]
    assert u == pytest.approx(a * T * L, rel=1e-10) and v == pytest.approx(-a * slope * L ** 2 / 2, rel=1e-10)     # hot side up: bends down
    assert np.abs(free.forces(0)[:, 0]).max() < 1e-7 * E * s.A * a * T
    # one end sinks by d: V = 12 E I d / L³ / (1 + φ)
    d, (X1, m1) = 3.0, line(L, dim=2)
    sunk = Frame(X1, m1, s, METAL).fix(0).fix(1, "x y rz", [0, -d, 0]).solve()
    phi = 12 * E * s.Iz / (5 / 6 * G * s.A * L ** 2)
    assert sunk.displacement()[1, 1] == pytest.approx(-d, rel=1e-12)
    assert sunk.reaction(0)[0][1] == pytest.approx(12 * E * s.Iz * d / L ** 3 / (1 + phi), rel=1e-10)
    space = Frame(*line(L), Section.rectangle(20, 30), METAL).fix(0).temperature(0, 0.0, [0.0, slope]).solve()
    w = space.displacement()[-1] @ space.frame.T[0, 2]
    assert w == pytest.approx(-a * slope * L ** 2 / 2, rel=1e-10)


# ------------------------------------------------------------------------------------------------------ FR2: locking
@pytest.mark.parametrize("n", [1, 8])
def test_fr2_no_locking(n):
    """Deflection of a cantilever over the exact one with shear, for L/h from 1 to 10⁴."""
    out = {}
    for ratio in (1, 10, 100, 1000, 10000):
        h = 1000.0 / ratio
        s = Section.rectangle(h, h)
        X, m = line(1000.0, n, dim=2)
        r = Frame(X, m, s, METAL).fix(0).force(n, [0, 1.0]).solve()
        out[ratio] = r.displacement()[-1, 1] / (1e9 / (3 * E * s.Iz) + 1000 / (5 / 6 * G * s.A)) - 1
    print("slenderness", n, out)
    assert max(abs(v) for v in out.values()) < 1e-6
    assert max(abs(out[k]) for k in (1, 10, 100)) < 1e-9


# ------------------------------------------------------------------------------------------------------ FR3: another program
def space_frame(rng: np.random.Generator, n: int = 12) -> Frame:
    X = rng.uniform(0, 500, (n, 3))
    members = np.vstack([np.column_stack([np.arange(n - 1), np.arange(1, n)]), rng.integers(0, n, (8, 2))])
    members = members[members[:, 0] != members[:, 1]]
    angle = Section.polygon([(0, 0), (40, 0), (40, 5), (5, 5), (5, 30), (0, 30)], J=2800.0)
    sections = [Section.tube(40, 3), Section.rectangle(20, 30), Section.box(40, 60, 2), angle]
    return Frame(X, members, sections, [METAL, Elastic(210e3, 0.3, rho=7.85e-9)], rng.integers(0, 4, len(members)),
                 rng.integers(0, 2, len(members)), up=rng.normal(size=(len(members), 3)))


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_fr3_a_frame_in_pyfe3d(seed):
    pytest.importorskip("pyfe3d")
    f = space_frame(np.random.default_rng(seed))
    K, M, version = pyfe3d_frame(f)
    out = {}
    for name, mine, other in (("K", f.stiffness(), K), ("M", f.mass(), M)):
        d = 1 / np.sqrt(other.diagonal())                                    # translations and rotations have other units
        a, b = d[:, None] * mine.toarray() * d, d[:, None] * other.toarray() * d
        out[name] = float(np.abs(a - b).max())
    print(version, out)
    assert max(out.values()) < 1e-10


# ------------------------------------------------------------------------------------------------------ FR4: sections
def section_by_mesh(o: Outline, h: float) -> dict[str, float]:
    """A, centroid, moments, torsion constant and shear factors (without Poisson's ratio) of an outline in the plane y, z.

    Torsion: −Δφ = 2 with φ = 0 outside and one value along every hole, J = 2 ∫φ + 2 Σ φ_hole A_hole. Shear along y:
    −Δψ = y/I with no flow through the edge, 1/(k A) = ∫|∇ψ|²."""
    m = mesh_outline(o, h, "Q9")
    p = HeatProblem(m)
    one = p.body_force([1.0])
    y, z = m.points.T
    A = float(one.sum())
    M = p.capacity(1.0)
    yc, zc = float(one @ y) / A, float(one @ z) / A
    y, z = y - yc, z - zc
    out = {"A": A, "yc": yc, "zc": zc, "Iz": float(y @ M @ y), "Iy": float(z @ M @ z), "Iyz": float(y @ M @ z)}
    pin = Dirichlet([([0], 0.0)])
    for name, v, I in (("ky", y, out["Iz"]), ("kz", z, out["Iy"])):
        f = M @ v / I
        out[name] = 1 / (A * float(f @ p.solve(f, pin).u[:, 0]))
    outside, hole = (np.unique(m.facet_nodes(m.facet_sets[k])) if k in m.facet_sets else np.zeros(0, int) for k in ("outside", "hole"))
    phi = p.solve(2 * one, Dirichlet.fixed(np.union1d(outside, hole))).u[:, 0]
    if len(hole):                                                   # the value along the hole makes the warping one-valued
        unit = p.solve(0 * one, Dirichlet([(outside, 0.0), (hole, 1.0)])).u[:, 0]
        ring = np.zeros(m.n_nodes)
        ring[hole] = 1.0
        K = p.K
        area = abs(enclosed_area(o.loops[1].sides))
        value = float((2 * area - ring @ (K @ phi - 2 * one)) / (ring @ K @ unit))
        phi = phi + value * unit
        out["J"] = float(2 * one @ phi) + 2 * value * area
    else:
        out["J"] = float(2 * one @ phi)
    return out


def rect(b: float, h: float, name: str) -> list:
    """Width b along z, height h along y, in the plane (y, z)."""
    return polygon([(-h / 2, -b / 2), (h / 2, -b / 2), (h / 2, b / 2), (-h / 2, b / 2)], names=name)


SHAPES = {
    "rectangle 1:1": (Section.rectangle(20, 20), lambda: Outline(rect(20, 20, "outside")), 3.0, 2e-4),
    "rectangle 1:3": (Section.rectangle(10, 30), lambda: Outline(rect(10, 30, "outside")), 2.0, 2e-4),
    "bar": (Section.tube(20), lambda: Outline(circle((0, 0), 10, name="outside")), 2.0, 5e-4),
    "tube 40 x 8": (Section.tube(40, 8), lambda: Outline(circle((0, 0), 20, name="outside")).hole(circle((0, 0), 12, name="hole")), 3.0, 5e-4),
    "tube 40 x 2": (Section.tube(40, 2), lambda: Outline(circle((0, 0), 20, name="outside")).hole(circle((0, 0), 18, name="hole")), 1.0, 5e-4)}


@pytest.mark.parametrize("name", list(SHAPES))
def test_fr4_sections_in_closed_form(name):
    s, make, h, limit = SHAPES[name]
    got = section_by_mesh(make(), h)
    off = {k: got[k] / getattr(s, k) - 1 for k in ("A", "Iy", "Iz", "J", "ky", "kz")}
    print(name, {k: f"{v:.1e}" for k, v in off.items()})
    assert max(abs(v) for v in off.values()) < limit


@pytest.mark.parametrize("wall", [1.0, 2.0])
def test_fr4_box_with_thin_walls(wall):
    """Bredt's formula and the shear flow in the middle of the walls are for thin walls: 1/40 and 1/20 of the smaller side."""
    s = Section.box(40, 60, wall)
    got = section_by_mesh(Outline(rect(40, 60, "outside")).hole(rect(40 - 2 * wall, 60 - 2 * wall, "hole")), wall)
    off = {k: got[k] / getattr(s, k) - 1 for k in ("A", "Iy", "Iz", "J", "ky", "kz")}
    print(wall, {k: f"{v:.1e}" for k, v in off.items()})
    assert max(abs(off[k]) for k in ("A", "Iy", "Iz")) < 1e-9
    assert max(abs(off[k]) for k in ("J", "ky", "kz")) < 0.02 * wall


def test_fr4_any_outline():
    corners = [(0, 0), (40, 0), (40, 5), (5, 5), (5, 30), (0, 30)]
    s = Section.polygon(corners, J=2800.0)
    got = section_by_mesh(Outline(polygon(corners, names="outside")), 2.5)
    assert (s.A, *s.centroid) == pytest.approx((got["A"], got["yc"], got["zc"]), rel=1e-10)
    assert (s.Iy, s.Iz, s.Iyz) == pytest.approx((got["Iy"], got["Iz"], got["Iyz"]), rel=1e-10)
    assert Section.polygon(corners[::-1], J=1.0).Iyz == pytest.approx(s.Iyz, rel=1e-12)
    r = Section.polygon([(-15, -10), (15, -10), (15, 10), (-15, 10)], J=1.0)
    assert (r.A, r.Iy, r.Iz) == pytest.approx((600, 20e3, 45e3), rel=1e-12) and abs(r.Iyz) < 1e-9
    assert np.allclose(r.centroid, 0, atol=1e-12)


@pytest.mark.parametrize("ratio, stiffness, strength", [(1, 0.1406, 0.208), (1.5, 0.196, 0.231), (2, 0.229, 0.246), (3, 0.263, 0.267), (10, 0.312, 0.312)])
def test_fr4_torsion_of_rectangles_in_the_tables(ratio, stiffness, strength):
    """J = k₁ s w³ and torque over the largest shear stress = k₂ s w², three digits as in the textbooks (Timoshenko and Goodier)."""
    s = Section.rectangle(1.0, ratio)
    assert s.J / ratio == pytest.approx(stiffness, abs=6e-4) and s.Wt / ratio == pytest.approx(strength, abs=6e-4)


# ------------------------------------------------------------------------------------------------------ FR5: section forces
@pytest.mark.parametrize("seed", [3, 4])
def test_fr5_every_joint_and_every_cut_in_balance(seed):
    """At every point the ends of its members, the loads and the supports add up to nothing; along every member the change of
    the section forces is the load between the cuts."""
    rng = np.random.default_rng(seed)
    f = space_frame(rng).fix([0, 1])
    q0, q1 = rng.normal(size=(2, 3))
    f.line_load([2, 5, 9], q0, q1).force([4, 7], rng.normal(size=3) * 100, rng.normal(size=3) * 1e3).gravity([0, 0, -9810.0])
    r = f.solve()
    at = np.zeros((len(f.X), 6))
    ends = np.einsum("mji,mj->mi", f.turn, r.ends()).reshape(-1, 2, 6)                    # on the members, global axes
    np.add.at(at, f.members, ends)
    P = np.zeros_like(at)
    for where, v in f.nodal["load"]:
        np.add.at(P.ravel(), where, v)
    held = r.base.conditions[:, 0].reshape(-1, 6)
    size = np.abs(ends).max(axis=(0, 1))
    assert (np.abs(at - P - held) / size).max() < 1e-9
    for e in range(len(f.members)):
        x = np.array([0.0, 0.37, 1.0]) * f.L[e]
        q = r.forces(e, x)
        a, b = r.ends()[e].reshape(2, 6)
        np.testing.assert_allclose(q[-1], b, atol=1e-9 * np.abs(q).max())
        np.testing.assert_allclose(q[0], -a, atol=1e-7 * np.abs(q).max())                   # the member as a whole
        t, w = np.polynomial.legendre.leggauss(4)
        t = x[1] + (x[2] - x[1]) * (t + 1) / 2
        load = np.zeros((4, 3)) + RHO * 0
        for k in f.lines["load"]:
            load = load + k.q1[e, :3] + t[:, None] / f.L[e] * (k.q2[e, :3] - k.q1[e, :3])
        total = (w[:, None] * load).sum(axis=0) * (x[2] - x[1]) / 2
        np.testing.assert_allclose(q[1, :3] - q[2, :3], total, atol=1e-8 * np.abs(q[:, :3]).max() + 1e-9)


def test_fr5_stress_of_any_section():
    """σ over a mesh of an angle gives back the force and the moments about the reference line."""
    corners = [(0, 0), (40, 0), (40, 5), (5, 5), (5, 30), (0, 30)]
    s = Section.polygon(corners, J=2800.0)
    m = mesh_outline(Outline(polygon(corners, names="outside")), 2.5, "Q9")
    p = HeatProblem(m)
    q = np.array([[300.0, 10, -20, 500, 4e3, -7e3], [-100, 0, 0, 0, 2e3, 1e3]])
    sigma = s.normal_stress(q, m.points)                                                                  # (2, nodes)
    M = p.capacity(1.0)
    y, z = m.points.T
    np.testing.assert_allclose(sigma @ M @ np.ones(len(y)), q[:, 0], rtol=1e-9)
    np.testing.assert_allclose(sigma @ M @ z, q[:, 4], rtol=1e-9)
    np.testing.assert_allclose(-(sigma @ M @ y), q[:, 5], rtol=1e-9)
    assert np.abs(s.normal_stress(q)).max() == pytest.approx(np.abs(sigma).max(), rel=1e-9)               # at a corner


def test_fr5_unsymmetrical_bending_and_the_largest_stress():
    """An angle bends across the load; its two main axes, put together by hand, give the same."""
    s = Section.polygon([(0, 0), (40, 0), (40, 5), (5, 5), (5, 30), (0, 30)], J=2800.0)
    L, P = 400.0, 50.0
    f = Frame(*line(L), s, METAL, up=(0, 0, 1), shear=False)
    ey, ez = f.T[0, 1:]
    r = f.fix(0).force(1, P * ey, -P * s.centroid[1] * f.T[0, 0]).solve()                            # through the centroid
    I = np.array([[s.Iz, s.Iyz], [s.Iyz, s.Iy]])                                                     # ∫(y, z)(y, z)ᵀ
    w, V = np.linalg.eigh(I)
    want = sum(P * V[0, k] * L ** 3 / (3 * E * w[k]) * V[:, k] for k in range(2))
    np.testing.assert_allclose(r.displacement()[1] @ np.array([ey, ez]).T, want, rtol=1e-9)
    top, member, x = r.largest_stress()
    Y = np.array(s.corners) - s.centroid
    assert member == 0 and x == 0.0
    assert top == pytest.approx(np.abs(P * L * (Y @ V / w * V[0]).sum(axis=1)).max(), rel=1e-9)
    twist = Frame(*line(L), Section.tube(30, 2), METAL).fix(0).force(1, moment=[1e4, 0, 0]).solve()
    np.testing.assert_allclose(twist.torsion_stress(0), 1e4 * 15 / Section.tube(30, 2).J, rtol=1e-9)


# ------------------------------------------------------------------------------------------------------ FR6: bars and hinges
def test_fr6_trusses():
    a, bar = 1000.0, Section(100.0)
    X = np.array([[0, 0], [a, 0], [2 * a, 0], [a / 2, a], [3 * a / 2, a]])
    members = [(0, 1), (1, 2), (3, 4), (0, 3), (3, 1), (1, 4), (4, 2)]
    P = 1e3
    f = Frame(X, members, bar, METAL, bars=range(7)).fix(0, "x y").fix(2, "y").force(1, [0, -P])
    r = f.solve()
    N = np.array([r.forces(e, [0])[0, 0] for e in range(7)])
    d = np.hypot(0.5, 1) / 1 * P / 2                                                              # by the joints
    np.testing.assert_allclose(N, [P / 4, P / 4, -P / 2, -d, d, d, -d], rtol=1e-9)
    assert np.abs(r.rotation()).max() == 0.0
    assert r.base.energy() == pytest.approx(0.5 * float((N ** 2 * f.L / (E * bar.A)).sum()), rel=1e-9)
    # three bars under one load, one too many: the middle one takes P / (1 + 2 cos³ α)
    alpha, H = math.radians(35), 500.0
    Y = np.array([[0, 0], [-H * math.tan(alpha), H], [0, H], [H * math.tan(alpha), H]])
    t = Frame(Y, [(0, 1), (0, 2), (0, 3)], bar, METAL, bars=[0, 1, 2]).fix([1, 2, 3], "x y").force(0, [0, -P]).solve()
    N = [t.forces(e, [0])[0, 0] for e in range(3)]
    mid = P / (1 + 2 * math.cos(alpha) ** 3)
    np.testing.assert_allclose(N, [mid * math.cos(alpha) ** 2, mid, mid * math.cos(alpha) ** 2], rtol=1e-9)
    # a warmed bar between two walls, and a pole on three legs in space
    warm = Frame([[0, 0], [a, 0]], [(0, 1)], bar, METAL, bars=[0]).fix([0, 1], "x y").temperature(0, 50.0, 3.0).solve()
    assert warm.forces(0)[:, 0] == pytest.approx(-E * bar.A * METAL.alpha * 50.0, rel=1e-12)
    legs = np.array([[0, 0, a], [a, 0, 0], [-a / 2, a * math.sqrt(3) / 2, 0], [-a / 2, -a * math.sqrt(3) / 2, 0]])
    p = Frame(legs, [(0, 1), (0, 2), (0, 3)], bar, METAL, bars=range(3)).fix([1, 2, 3], "x y z").force(0, [0, 0, -P]).solve()
    np.testing.assert_allclose([p.forces(e, [0])[0, 0] for e in range(3)], -P * math.sqrt(2) / 3, rtol=1e-9)
    np.testing.assert_allclose(p.stress(1), -P * math.sqrt(2) / 3 / bar.A, rtol=1e-9)


def test_fr6_hinges():
    s, L, q = Section.rectangle(20, 30), 400.0, 2.0
    # clamped, a hinge at L, a support at 2 L: the second member is a simple beam, the first a cantilever with half its load
    X, m = line(2 * L, 2, dim=2)
    r = Frame(X, m, s, METAL).fix(0).fix(2, "y").hinge(1, 0).line_load(None, [0, -q]).solve()
    assert r.reaction(2)[0][1] == pytest.approx(q * L / 2, rel=1e-9)
    assert r.reaction(0)[1][0] == pytest.approx(q * L / 2 * L + q * L ** 2 / 2, rel=1e-9)
    M = r.forces(1, [0, L / 2, L])[:, 2]
    np.testing.assert_allclose(np.abs(M), [0, q * L ** 2 / 8, 0], atol=1e-6 * q * L ** 2)
    v = -(q * L / 2 * L ** 3 / 3 + q * L ** 4 / 8) / (E * s.Iz) - (q * L / 2 * L + q * L ** 2 / 2) / (5 / 6 * G * s.A)
    assert r.displacement()[1, 1] == pytest.approx(v, rel=1e-9)
    turn = [g for g in r.base.groups if g.owner]
    assert len(turn) == 1 and turn[0].owner == "hinge of member 1, end 0"
    assert r.base.values("rotation", owner=turn[0].owner)[0, 0] != pytest.approx(r.rotation()[1, 0])
    # in space, about one axis only: moments about the others pass
    X, m = line(2 * L, 2)
    for axis, comp, free in (((0, 0, 1), 5, True), ((0, 1, 0), 5, False)):
        f = Frame(X, m, s, METAL, up=(0, 1, 0)).fix([0, 2]).hinge(1, 0, axis=axis).force(1, [0, -500.0, 0], [3e4, 0, 0]).solve()
        inside = f.forces(1, [0.0])[0]
        assert (abs(inside[comp]) < 1e-6 * np.abs(f.forces(0)[:, 5]).max()) == free
        assert abs(inside[3]) == pytest.approx(1.5e4, rel=1e-9)                                  # half the torque each
    # a beam with ball joints would be a bar; every member of a joint on a hinge leaves its point without a rotation
    two = Frame(X, m, s, METAL)
    two.hinge(0, 1)
    with pytest.raises(ModelError, match="bar"):
        two.hinge(0, 0)
    knee = Frame([[0, 0], [L, L], [2 * L, 0]], [(0, 1), (1, 2)], s, METAL).hinge(0, 1).hinge(1, 0).fix([0, 2]).force(1, [0, -1e3])
    k = knee.solve()
    N = k.forces(0)[:, 0]
    assert np.abs(k.forces(0, [L * math.sqrt(2)])[0, 2]) < 1e-7 * 1e3 * L and (N < 0).all()


# ------------------------------------------------------------------------------------------------------ FR7: offsets and links
def test_fr7_a_reference_line_beside_the_centroid():
    """The same beam twice: with an offset in its section, and along its centroid with rigid arms to the points."""
    c, L, rng = (12.0, -7.0), 600.0, np.random.default_rng(5)
    base = Section.rectangle(20, 30)
    shifted = Section(base.A, base.Iz, base.Iy, base.J, 0.0, base.ky, base.kz, c)
    X, m = line(L, 2, direction=(1, 0.3, 0.2))
    a = Frame(X, m, shifted, METAL, up=(0, 0, 1))
    d = c[0] * a.T[0, 1] + c[1] * a.T[0, 2]
    b = Frame(np.vstack([X, X + d]), m + 3, base, METAL, up=(0, 0, 1))
    for i in range(3):
        b.rigid(i, [i + 3])
    F, M, q = rng.normal(size=(3, 3)) * [[100], [1e4], [0.5]]
    for f in (a, b):
        f.fix(0).force(1, F, M).force(2, -M / 1e3, F).gravity([0, 0, -9810.0], case="weight")
    ra, rb = a.solve(), b.solve()
    for case in ("load", "weight"):
        ua, ub = ra.displacement(case), rb.displacement(case)[:3]
        ta, tb = ra.rotation(case), rb.rotation(case)[:3]
        assert np.abs(ua - ub).max() < 1e-9 * np.abs(ua).max() and np.abs(ta - tb).max() < 1e-9 * np.abs(ta).max()
        for x, y in zip(ra.reaction(0, case), rb.reaction([0, 3], case), strict=True):                  # support and arm
            np.testing.assert_allclose(x, y, atol=1e-7 * np.abs(x).max())
        one, two = ra.stress(1, case=case, at=[(27.0, 3.0)]), rb.stress(1, case=case, at=[(15.0, 10.0)])
        np.testing.assert_allclose(one, two, atol=1e-6 * np.abs(two).max())
    fa, fb = a.modes(6)[0], b.modes(6)[0]
    np.testing.assert_allclose(fa, fb, rtol=1e-9)


# ------------------------------------------------------------------------------------------------------ FR8: dynamics
def supported(dim: int, n: int, L: float = 500.0) -> tuple[Frame, Section]:
    """Simply supported beam of thickness L/10 that bends in the plane x, y."""
    s = Section.rectangle(30, 50)
    X, m = line(L, n, dim=dim)
    f = Frame(X, m, s, METAL, up=None if dim == 2 else (0, 1, 0))
    f.fix(0, "x y" if dim == 2 else "x y z rx").fix(n, "y" if dim == 2 else "y z")
    return (f.fix(range(n + 1), "z") if dim == 3 else f), s


def above(f: Frame, s: Section, k: int, L: float = 500.0) -> tuple[float, int]:
    """How much the k-th bending frequency is too high, and its number."""
    want = timoshenko_frequency(k * np.pi / L, E * s.Iz, 5 / 6 * G * s.A, RHO * s.A, RHO * s.Iz) / 2 / np.pi
    got = f.modes(9)[0]
    i = int(np.argmin(np.abs(got - want)))
    return got[i] / want - 1, i


@pytest.mark.parametrize("k", [1])                                                          # higher ones: the next test
@pytest.mark.parametrize("dim", [2, 3])
def test_fr8_frequencies_as_registered(dim, k):
    """First three bending frequencies with shear and rotary inertia, 24 members, from above."""
    v, _ = above(*supported(dim, 24), k)
    print(dim, k, v)
    assert -1e-9 <= v < 2e-4


@pytest.mark.parametrize("n", [12, 24, 48])
def test_fr8_how_frequencies_depend_on_the_members(n):
    """ω² is too high by (kh)⁴/720 and by (kh)²/12 of the share of shear in the strain energy: the reason for the miss above."""
    L = 500.0
    f, s = supported(2, n)
    for k in (1, 2, 3):
        v, _ = above(f, s, k)
        a, GA, EI = k * np.pi / L, 5 / 6 * G * s.A, E * s.Iz
        w2 = (2 * np.pi * (f.modes(9)[0][above(f, s, k)[1]])) ** 2
        slip = (EI * a * a - RHO * s.Iz * w2) / GA                                    # shear strain over the rotation
        share = GA * slip ** 2 / (GA * slip ** 2 + EI * a * a)
        told = share * (a * L / n) ** 2 / 12 + (a * L / n) ** 4 / 720
        print(n, k, f"measured {2 * v:.2e} told {told:.2e}")
        assert 2 * v == pytest.approx(told, rel=0.15)


@pytest.mark.parametrize("dim", [2, 3])
def test_fr8_in_the_dynamics(dim):
    L = 500.0
    f, s = supported(dim, 24)
    got, shapes = f.modes(8)
    M = f.mass().toarray()
    for i in range(8):
        u = shapes[:, :, i].ravel()
        assert u @ M @ u == pytest.approx(1.0, rel=1e-8)
    model = structural_model(f)
    r = modal_analysis(model, 5)
    np.testing.assert_allclose(r.frequency[:5], got[:5], rtol=1e-7)
    assert r.body.A[0, 0] == pytest.approx(RHO * s.A * L, rel=1e-10)
    slow = f.modes(3)[0]
    assert (np.diff(slow) >= 0).all()


def test_fr8_a_free_frame_and_bodies_on_it():
    f = space_frame(np.random.default_rng(6))
    got, U = f.modes(8)
    assert (got[:6] == 0).all() and got[6] > 0
    big = Frame(*line(900.0, 90, direction=(1, 1, 0.2)), Section.tube(40, 3), METAL)                       # more than 400 unknowns
    free = big.modes(8)[0]
    beam = Section.tube(40, 3)
    assert (free[:6] == 0).all()
    first = 4.730041 ** 2 / 2 / np.pi / 900 ** 2 * math.sqrt(E * beam.Iz / (RHO * beam.A))
    assert 0.97 * first < free[6] < first and free[7] == pytest.approx(free[6], rel=1e-7)                    # two equal ones
    # a mass on a beam without a mass of its own to speak of: ω² = k / m
    L, s, m0 = 300.0, Section.rectangle(10, 10), 5e-3
    c = Frame(*line(L, dim=2), s, METAL).fix(0).mass_at(1, m0)
    k = 1 / (L ** 3 / 3 / E / s.Iz + L / (5 / 6 * G * s.A))
    share = 33 / 140 * RHO * s.A * L
    assert c.modes(1)[0][0] == pytest.approx(math.sqrt(k / (m0 + share)) / 2 / np.pi, rel=1e-3)
    held = Frame(*line(L, dim=2), s, METAL).fix(0).spring(1, {"y": 40.0}).force(1, [0, 1.0]).solve()
    assert held.displacement()[1, 1] == pytest.approx(1 / (40.0 + k), rel=1e-10)


def test_fr8_benchmark_b02():
    r = run_benchmark(read_manifest(FOLDER / "B02.yaml"))
    print(r["verdict"], r["message"], [(j["name"], j["difference"]) for j in r["judged"]])
    assert r["verdict"] == "PASS", (r["message"], [j for j in r["judged"] if not j["passed"]])


# ------------------------------------------------------------------------------------------------------ FR9: a solid
def test_fr9_a_short_beam_as_a_solid():
    """L/h = 4 without Poisson's ratio. The root of the solid may warp: it is held on the average only."""
    L, b, h, P = 120.0, 20.0, 30.0, 1e3
    m = ElasticModel(box(24, 4, 6, L, b, h, element="H8"), Elastic(E, 0.0))
    fine = ElasticModel(box(48, 8, 12, L, b, h, element="H8"), Elastic(E, 0.0))
    w = []
    for part in (m, fine):
        part.remote("root", "left", rigid=False).fix_remote("root")
        part.traction("right", lambda x: np.stack([0 * x[:, 0], 0 * x[:, 0], 6 * P / b / h ** 3 * x[:, 2] * (h - x[:, 2])], axis=1))
        s = part.solve()
        face = part.problem.traction(part.facets("right"), np.array([0, 0, 1.0])) / (b * h)
        w.append(float(face @ s.vector()))
    best = w[1] + (w[1] - w[0]) / 3
    s = Section.rectangle(b, h)
    beam = Frame(*line(L), s, Elastic(E, 0.0)).fix(0).force(1, [0, 0, P]).solve().displacement()[1, 2]
    bending = P * L ** 3 / 3 / E / s.Iz
    print("solid", w, best, "beam", beam, "share of shear", 1 - bending / beam)
    assert best == pytest.approx(beam, rel=0.01)
    assert abs(best / bending - 1) > 0.03                                                    # without shear it is far off


# ------------------------------------------------------------------------------------------------------ FR10: as a structure
@pytest.mark.parametrize("kind", ["space", "plane with bars and a hinge"])
def test_fr10_a_structure_like_any_other(kind):
    if kind == "space":
        f = space_frame(np.random.default_rng(7)).fix([0]).fix(3, "x z").gravity([0, 0, -9810.0]).force(5, [100.0, 0, 0], case="push")
    else:
        X = np.array([[0, 0], [0, 400], [300, 500], [600, 400], [600, 0], [300, 400]], float)
        members = [(0, 1), (1, 2), (2, 3), (3, 4), (1, 5), (5, 3), (2, 5)]
        f = Frame(X, members, [Section.rectangle(20, 30), Section(80.0)], METAL, [0, 0, 0, 0, 1, 1, 1], bars=[4, 5, 6]).fix([0, 4], "x y")
        f.hinge(1, 1).line_load([1, 2], [0, -2.0]).force(1, [300.0, 0], case="wind")
    found = check_structure(f)
    print({k: (v.value, v.note) for k, v in found.items()})
    assert not failed_checks(found)
    before = f.fingerprint()
    assert before == f.fingerprint()
    f.force(1, [1.0, 0] if f.plane else [1.0, 0, 0])
    assert f.fingerprint() != before


def open_section(Cw, J=4000.0, **more):
    return Section(1200.0, Iz=4e6, Iy=5e5, J=J, Cw=Cw, Iyz=3e5, shear_centre=(12.0, -7.0), centroid=(3.0, 2.0), **more)


def row(n, section, length=900.0):
    """``n`` members in a row along x, held at the first point."""
    X = np.zeros((n + 1, 3))
    X[:, 0] = np.linspace(0.0, length, n + 1)
    return Frame(X, [[i, i + 1] for i in range(n)], section, Elastic(E=E, nu=NU, rho=RHO), up=(0.0, 1.0, 0.0)).fix(0)


@pytest.mark.parametrize("kl", [0.01, 0.8, 5.0, 60.0])
@pytest.mark.parametrize("n", [1, 5])
def test_fr12_a_torque_and_an_end_that_cannot_warp(kl, n):
    """θ'(x) = T/(GJ) (1 − cosh k(L − x)/cosh kL) for a cantilever with a torque at its end; with both ends held the twist is
    T/(GJ) (L − 2/k tanh(kL/2)); where nothing holds the warping it is T L/(GJ)."""
    L, T, G = 900.0, 1e5, E / (2 * (1 + NU))
    s = open_section(G * 4000.0 / (E * (kl / L) ** 2))
    k, GJ = kl / L, G * s.J
    q = row(n, s).force(n, moment=(T, 0.0, 0.0)).solve()
    assert q.rotation()[n, 0] == pytest.approx(T / GJ * (L - math.tanh(kl) / k), rel=1e-7)
    e, x = n // 2, np.linspace(0.0, L / n, 7)
    at = e * L / n + x
    assert np.allclose(q.along(e, x)[:, 3], T / GJ * (at - (np.sinh(kl) - np.sinh(k * (L - at))) / (k * np.cosh(kl))), rtol=1e-6, atol=1e-9 * T * L / GJ)
    w = q.warping(e, x)
    assert np.allclose(w[:, 0], T / GJ * (1 - np.cosh(k * (L - at)) / np.cosh(kl)), rtol=1e-6, atol=1e-9 * T / GJ)
    assert np.allclose(w[:, 1], T / k * np.sinh(k * (L - at)) / np.cosh(kl), rtol=1e-6, atol=1e-7 * T / k)
    held = row(n, s).fix(n, "x", warping=True).force(n, moment=(T, 0.0, 0.0)).solve()
    assert held.rotation()[n, 0] == pytest.approx(T / GJ * (L - 2 / k * math.tanh(kl / 2)), rel=1e-6)
    f = Frame([[0.0, 0.0, 0.0], [L, 0.0, 0.0]], [[0, 1]], s, Elastic(E=E, nu=NU), up=(0.0, 1.0, 0.0)).fix(0, warping=False)
    assert f.force(1, moment=(T, 0.0, 0.0)).solve().rotation()[1, 0] == pytest.approx(T * L / GJ, rel=1e-7)


@pytest.mark.parametrize("Js", [1.0, 0.1, 30.0])
@pytest.mark.parametrize("kl", [0.01, 0.8, 5.0, 60.0])
def test_fr12_the_shear_of_the_warping(kl, Js):
    """With J_s: θ(L) = T/(G J) (L − μ tanh(κL)/κ), μ = J_s/(J + J_s), κ² = μ G J/(E C_w), for a cantilever with a torque at its end, and
    (L − 2 μ/κ tanh(κL/2)) with both ends held; one member and five; θ′ = T/(G (J + J_s)) at the held end. The work of the torque is the energy."""
    L, T, G, J = 900.0, 1e5, E / (2 * (1 + NU)), 4000.0
    mu = Js / (1 + Js)
    s = open_section(mu * G * J / (E * (kl / L) ** 2), J=J, Js=Js * J)
    k, GJ = kl / L, G * J
    for n in (1, 5):
        q = row(n, s).force(n, moment=(T, 0.0, 0.0)).solve()
        assert q.rotation()[n, 0] == pytest.approx(T / GJ * (L - mu * math.tanh(kl) / k), rel=2e-7)
        e, x = n // 2, np.linspace(0.0, L / n, 7)
        at = e * L / n + x
        size = T / GJ * (1 - np.cosh(k * (L - at)) / np.cosh(kl))
        assert np.allclose(q.warping(e, x)[:, 0], size, rtol=1e-6, atol=1e-9 * T / GJ)
        turn = T / GJ * (at - mu * (np.sinh(kl) - np.sinh(k * (L - at))) / (k * np.cosh(kl)))
        assert np.allclose(q.along(e, x)[:, 3], turn, rtol=1e-6, atol=1e-9 * T * L / GJ)
        held = row(n, s).fix(n, "x", warping=True).force(n, moment=(T, 0.0, 0.0)).solve()
        assert held.rotation()[n, 0] == pytest.approx(T / GJ * (L - 2 * mu / k * math.tanh(kl / 2)), rel=1e-6)
        p, w = np.polynomial.legendre.leggauss(40)
        inside = sum(0.5 * L / n * float(w @ q.energies(i, 0.5 * L / n * (1 + p))[:, [2, 4]].sum(axis=1)) for i in range(n))
        assert inside == pytest.approx(0.5 * T * q.rotation()[n, 0], rel=1e-6)
    turned = np.diff(row(1, s).force(1, moment=(T, 0.0, 0.0)).solve().along(0, [0.0, 1e-3])[:, 3])[0] / 1e-3
    assert turned == pytest.approx(T / (GJ * (1 + Js)), rel=1e-3 + 2 * mu * k * 1e-3)


@pytest.mark.parametrize("kl", [0.02, 0.8, 25.0])
def test_fr12_loads_along_a_member(kl):
    """One member and twelve give the same under a load across that grows and leaves the shear centre aside: its answer between the ends
    is exact, too. And an even torque m along a cantilever against the closed form."""
    L, G = 900.0, E / (2 * (1 + NU))
    s = open_section(G * 4000.0 / (E * (kl / L) ** 2))

    def load(x):
        return (0.0, 1.0 + 2.0 * x / L, -3.0 + x / L)
    one, many = row(1, s).line_load([0], load(0.0), load(L)), row(12, s)
    for i in range(12):
        many.line_load([i], load(i * L / 12), load((i + 1) * L / 12))
    q, r, x = one.solve(), many.solve(), np.arange(13) * L / 12
    for f, tol in (("along", 1e-9), ("warping", 1e-8), ("forces", 1e-9)):
        a = getattr(q, f)(0, x)
        b = np.array([getattr(r, f)(min(i, 11), [0.0 if i < 12 else L / 12])[0] for i in range(13)])
        assert (np.abs(a - b).max(axis=0) <= tol * np.abs(b).max(axis=0) + 1e-12 * np.abs(b).max()).all(), f
    t = Section(1200.0, Iz=4e6, Iy=5e5, J=4000.0, Cw=s.Cw, shear_centre=(-1.0, 0.0), centroid=(-1.0, 0.0))
    got = row(1, t).line_load([0], (0.0, 0.0, 50.0)).solve().rotation()[1, 0]
    k, GJ = kl / L, G * t.J
    want = 50.0 / (GJ * k * k) * (0.5 * kl ** 2 + (kl * math.sinh(kl) + 1) / math.cosh(kl) * (math.cosh(kl) - 1) - kl * math.sinh(kl))
    assert got == pytest.approx(want, rel=1e-6)


def test_fr12_frequencies_of_torsion():
    """ρ I_p θ̈ − ρ C_w θ̈″ = G J θ″ − E C_w θ⁗ on a cantilever whose root cannot warp, against the root of its determinant."""
    s = Section(1200.0, Iz=4e6, Iy=5e5, J=4000.0, Cw=2e9)
    L, G, C = 900.0, E / (2 * (1 + NU)), E * s.Cw

    def determinant(w2):
        b, c = G * s.J - RHO * s.Cw * w2, RHO * (s.Iy + s.Iz) * w2
        d = math.sqrt(b * b + 4 * C * c)
        p, q = math.sqrt((b + d) / (2 * C)), math.sqrt((d - b) / (2 * C))
        ch, sh, co, si = math.cosh(p * L), math.sinh(p * L), math.cos(q * L), math.sin(q * L)                  # cosh px − cos qx, sinh px − p/q sin qx
        bend = (p * p * ch + q * q * co, p * p * sh + p * q * si)
        torque = (C * (p ** 3 * sh - q ** 3 * si) - b * (p * sh + q * si), C * (p ** 3 * ch + p * q * q * co) - b * (p * ch - p * co))
        return bend[0] * torque[1] - bend[1] * torque[0]
    from scipy.optimize import brentq
    f = np.linspace(1.0, 400.0, 2000)
    v = [determinant((2 * math.pi * a) ** 2) for a in f]
    i = next(i for i in range(len(f) - 1) if v[i] * v[i + 1] < 0)
    want = brentq(lambda a: determinant((2 * math.pi * a) ** 2), f[i], f[i + 1])
    off = []
    for n in (1, 2, 4, 8):
        w, U = row(n, s).modes(7)
        turning = np.abs(U[:, 3]).max(axis=0) * 30.0 > np.abs(U[:, :3]).max(axis=(0, 1))
        off.append(float(w[turning][0]) / want - 1)
    print("FR12 torsion at", want, "off", off)
    assert 0 < off[3] < 1e-5 and all(3.2 < math.log2(a / b) < 4.2 for a, b in zip(off[:-1], off[1:], strict=True))


def test_fr12_a_structure_like_any_other():
    f = row(3, open_section(2e9)).force(3, (10.0, -20.0, 30.0), (4e4, 5e4, 6e4)).line_load([1], (0.0, 2.0, 1.0), case="line")
    assert not failed_checks(check_structure(f))
    q = f.solve()
    P = np.array([[150.0, 40.0, 10.0], [400.0, -30.0, 20.0], [890.0, 10.0, -50.0]])
    T, _ = f.carries(P)
    d = np.array([q.along(int(x // 300), [x % 300])[0] for x in P[:, 0]])
    assert np.allclose((T @ q.base.U[:, 0]).reshape(-1, 3), d[:, :3] + np.cross(d[:, 3:], P * [0.0, 1.0, 1.0]), rtol=1e-9)
    # the work of the loads goes into the four parts of the strain energy, and one more: bimoment² / (2 E C_w)
    x, g = np.polynomial.legendre.leggauss(12)
    s, inside = f.sections[0], 0.0
    for e in range(3):
        at = 150.0 * (1 + x)
        w = q.warping(e, at)
        inside += 150.0 * float(g @ (s.energies(q.forces(e, at), f.materials[0]).sum(axis=1) + w[:, 1] ** 2 / (2 * E * s.Cw)))
        T_ = q.forces(e, at) @ s._arms()[3]
        GJ = E / (2 * (1 + NU)) * s.J
        inside += 150.0 * float(g @ (0.5 * GJ * w[:, 0] ** 2 - 0.5 * T_ ** 2 / GJ))                         # only G J θ' of the torque is Saint-Venant's
    assert q.energy() == pytest.approx(inside, rel=1e-9)


def test_fr12_under_the_forces_of_inertia_it_takes_the_shape_of_the_mode():
    s = open_section(2e9)
    w, phi = row(3, s).modes(4, whole=True)
    for i in range(4):
        f = row(3, s)
        q = f.force_on_all((2 * math.pi * w[i]) ** 2 * (f.mass() @ phi[:, i])).solve()
        assert np.allclose(q.base.U[:, 0], phi[:, i], atol=1e-7 * np.abs(phi[:, i]).max())
    with pytest.raises(ModelError, match="unknowns are needed"):
        f.force_on_all(np.zeros(3))


def test_fr12_where_the_warping_goes_on():
    s, m = open_section(2e9), Elastic(E=E, nu=NU)
    bent = [[0.0, 0.0, 0.0], [300.0, 0.0, 0.0], [600.0, 0.0, 50.0], [600.0, 0.0, 400.0]]
    f = Frame(bent, [[0, 1], [1, 2], [2, 3]], s, m, up=(0.0, 1.0, 0.0))
    assert f.n == 24 + 5 and f.warp[0, 1] == f.warp[1, 0] and f.warp[1, 1] != f.warp[2, 0]                   # 9.5 and 80 degrees
    assert f.warping_unknown(1)[0] == f.warp[0, 1]
    with pytest.raises(ModelError, match="each for itself"):
        f.warping_unknown(2)
    two = Frame(bent[:3], [[0, 1], [1, 2]], [s, open_section(5e9)], m, section_of=[0, 1], up=(0.0, 1.0, 0.0))
    assert two.warp[0, 1] != two.warp[1, 0]
    # a section whose warping dies away within a thousandth of its size has no unknown for it, and one without a constant neither
    assert row(2, open_section(1e-3)).n == 18 and row(2, open_section(0.0)).warping_unknown(0) is None
    with pytest.raises(ModelError, match="no derivatives"):
        row(1, s).change_of_members(np.zeros((1, 6, 6)), np.zeros((1, 6, 6)), np.zeros(1))
    with pytest.raises(ModelError, match="cannot take the place"):
        row(1, s).resize(open_section(0.0))
    with pytest.raises(ModelError, match="Cw"):
        open_section(-1.0)


# ------------------------------------------------------------------------------------------------------ FR11: refusals
def lowest_loads(n, section, length, ends, how_many=3):
    """Smallest compressive forces at which a column of ``n`` members turns aside or about itself."""
    f = row(n, section, length)
    if ends == "pinned":
        f = Frame(f.X, f.members, section, f.materials[0], up=(0.0, 1.0, 0.0)).fix([0, n], "y z rx").fix(0, "x")
    red = f.reduce(["load"])
    K, G = (red.reduce_matrix(A).toarray() for A in (f.stiffness(), f.stiffness_of_tension(np.full(n, -1.0))))
    return 1.0 / eigh(-G, K, eigvals_only=True)[-how_many:][::-1]


@pytest.mark.parametrize(("ends", "beta"), [("pinned", 1.0), ("clamped", 0.5)])
@pytest.mark.parametrize(("J", "Cw", "Js"), [(4000.0, 2e9, 0.0), (4000.0, 2e7, 0.0), (100.0, 2e9, 0.0), (4000.0, 2e9, 6000.0)])
def test_fr12_a_column_that_turns_about_itself(ends, beta, J, Cw, Js):
    """Two axes of symmetry, soft in torsion: N = (G J + 1/(1/(E C_w (β π/L)²) + 1/(G J_s))) A/I_p, both ends held against turning, or one held
    altogether."""
    s = Section(1200.0, Iz=4e6, Iy=5e6, J=J, Cw=Cw, ky=1e6, kz=1e6, Js=Js)
    L, G = 1500.0, E / (2 * (1 + NU))
    want = (G * J + 1 / (1 / (E * Cw * (beta * math.pi / L) ** 2) + (1 / (G * Js) if Js else 0.0))) * s.A / (s.Iy + s.Iz)
    off = [lowest_loads(n, s, L, ends)[0] / want - 1 for n in (2, 4, 8, 16)]
    print("FR12 torsional buckling", ends, J, Cw, Js, want, "off", off)
    low, high = (1.8, 2.2) if Js else (3.0, 4.5)                                     # two with shear, as for any beam (FR8), four without
    assert 0 < off[-1] < (4e-4 if Js else 1e-4) and all(low < math.log2(a / b) < high for a, b in zip(off[1:-1], off[2:], strict=True))


@pytest.mark.parametrize("z", [30.0, -55.0])
def test_fr12_a_column_that_bends_and_turns(z):
    """The shear centre beside the centroid on one axis of symmetry: (N_y − N)(N_t − N) = N² z²/i², pinned ends."""
    s = Section(1200.0, Iz=4e5, Iy=5e6, J=4000.0, Cw=2e9, ky=1e6, kz=1e6, shear_centre=(0.0, z))
    L, G, r2 = 1500.0, E / (2 * (1 + NU)), (s.Iy + s.Iz) / s.A + z * z
    b2 = (math.pi / L) ** 2
    sideways, about = E * s.Iz * b2, (G * s.J + E * s.Cw * b2) / r2
    want = float(np.roots([1 - z * z / r2, -(sideways + about), sideways * about]).min())
    off = [lowest_loads(n, s, L, "pinned")[0] / want - 1 for n in (2, 4, 8)]
    print("FR12 bending and turning", z, want, "alone", sideways, about, "off", off)
    assert 0 < off[2] < 1e-4 and off[1] / off[2] > 10 and want < 0.95 * min(sideways, about)


def test_fr12_a_hinge_stops_the_warping():
    """Two members in a row with a hinge between them that lets them bend: each warps for itself there, so the torque is that of two bars that
    are free to warp at the hinge; and what was held at a point stays held for the other one only."""
    s, m = Section(1200.0, Iz=4e6, Iy=5e5, J=4000.0, Cw=2e9), Elastic(E=E, nu=NU)
    L, T, G = 600.0, 1e5, E / (2 * (1 + NU))
    X = np.array([[0.0, 0, 0], [L, 0, 0], [2 * L, 0, 0]])

    def bar():
        return Frame(X, [[0, 1], [1, 2]], s, m, up=(0.0, 1.0, 0.0)).fix(0).fix(2, "y z").force(2, moment=(T, 0.0, 0.0))
    k, whole, cut = math.sqrt(G * s.J / (E * s.Cw)), bar(), bar().hinge(1, 0, axis=(0.0, 1.0, 0.0))
    assert cut.warp[0, 1] != cut.warp[1, 0] and whole.warp[0, 1] == whole.warp[1, 0]
    a, b = whole.solve().rotation()[2, 0], cut.solve().rotation()[2, 0]
    assert a == pytest.approx(T / (G * s.J) * (2 * L - math.tanh(2 * k * L) / k), rel=1e-7)
    assert b == pytest.approx(T / (G * s.J) * (2 * L - math.tanh(k * L) / k), rel=1e-7) and b > 2 * a
    held = bar().fix(1, "x y z rx ry rz")
    n = len(held.rows)
    assert len(held.hinge(1, 0, axis=(0.0, 1.0, 0.0)).rows) == n + 2 and held.warping_unknown(1)[0] == held.warp[0, 1]
    end = Frame(X[:2], [[0, 1]], s, m, up=(0.0, 1.0, 0.0)).fix(0)
    n = len(end.rows)
    assert len(end.hinge(0, 0, axis=(0.0, 1.0, 0.0)).rows) == n + 1 and end.warping_unknown(0) is None


def test_fr11_refusals():
    s, X = Section.rectangle(20, 30), np.array([[0, 0, 0], [100.0, 0, 0], [100, 100, 0]])
    m = [(0, 1), (1, 2)]
    for bad, words in (
            (lambda: Frame(X, [(0, 0)], s, METAL), "no length"), (lambda: Frame(X, [(0, 3)], s, METAL), "pairs of point numbers"),
            (lambda: Frame(X, m, s, METAL, up=(1, 0, 0)), "up is parallel"), (lambda: Frame(X[:, :1], m, s, METAL), "points must be"),
            (lambda: Frame(X, m, [s, s], METAL, section_of=[0, 2]), "section_of"), (lambda: Frame(X, m, Section(100.0), METAL), "needs Iy, Iz and J"),
            (lambda: Frame(X[:, :2], m, Section(100.0), METAL), "needs Iz"), (lambda: Frame(X, m, s, Elastic(D=np.eye(6))), "not a matrix D"),
            (lambda: Frame(X[:, :2], m, s, METAL, up=(0, 0, 1)), "up is not needed"),
            (lambda: Section(-1.0), "A, ky, kz > 0"), (lambda: Section(1.0, 1.0, 1.0, 1.0, Iyz=2.0), "Iyz"),
            (lambda: Section.tube(10, 6), "0 < t"), (lambda: Section.box(10, 10, 5), "2t"), (lambda: Section.polygon([(0, 0), (1, 1)], 1), "three points"),
            (lambda: Section.polygon([(0, 0), (1, 1), (2, 2)], 1), "no area")):
        with pytest.raises(ModelError, match=words):
            bad()
    f = Frame(X, m, s, METAL, bars=[1])
    for bad, words in (
            (lambda: f.fix(5), "numbered from"), (lambda: f.fix(0, "xy"), "components"), (lambda: f.force(1, [0, 1.0]), "3 components|has 3"),
            (lambda: f.hinge(1, 0), "is a bar"), (lambda: f.hinge(5, 0), "number of a member"), (lambda: f.line_load(0, [0, 1, 0], axes="own"), "axes"),
            (lambda: f.line_load(0, [0, 1.0]), "3 components"), (lambda: f.line_load(9, [0, 1.0, 0]), "numbered from"),
            (lambda: f.spring(0, {"x": -1.0}), "stiffness > 0"), (lambda: f.mass_at(0, -1.0), "mass"),
            (lambda: Frame(X, m, s, Elastic(E, NU)).gravity([0, 0, 1.0]), "density"), (lambda: Frame(X, m, s, Elastic(E, NU)).modes(), "density"),
            (lambda: Frame(X, m, s, Elastic(E, NU)).temperature(0, 1.0), "thermal expansion")):
        with pytest.raises(ModelError, match=words):
            bad()
    f.fix(0).force(2, [1.0, 0, 0])
    with pytest.raises(MechanismError, match="without strain"):                                    # the bar swings about its end
        f.solve()
    with pytest.raises(MechanismError):
        Frame(X, m, s, METAL).fix(0, "x y z").force(2, [0, 0, 1.0]).solve()
    four = Frame([[0, 0], [100, 10], [110, 90], [5, 100]], [(0, 1), (1, 2), (2, 3), (3, 0)], s, METAL, bars=range(4))
    with pytest.raises(MechanismError, match=r"move inside without strain, most of all displacement [xy] at"):
        four.fix([0, 1], "x y").force(2, [1.0, 0]).solve()                                              # no diagonal
    truss = Frame(X[:, :2], m, s, METAL, bars=[0, 1]).fix([0, 2], "x y")
    with pytest.raises(ModelError, match="only bars meet"):
        truss.force(1, moment=[1.0]).solve()
    r = Frame(X, m, s, METAL).fix(0).force(2, [1.0, 0, 0]).solve()
    with pytest.raises(ModelError, match="long"):
        r.forces(0, [101.0])
    with pytest.raises(ValueError, match="no load case"):
        r.displacement("wind")
    bare = Section(100.0, 1e4, 1e4, 2e4)
    b = Frame(X, m, bare, METAL).fix(0).force(2, [1.0, 0, 0]).solve()
    with pytest.raises(ModelError, match="say where"):
        b.stress(0)
    with pytest.raises(ModelError, match="Wt"):
        b.torsion_stress(0)
    twice = Frame(X, m, s, METAL).hinge(0, 1)
    with pytest.raises(ModelError, match="already"):
        twice.hinge(0, 1)
    hinged = Frame(X, m, s, METAL).fix(0).hinge(1, 0, axis=(0, 0, 1)).fix(2, "x y z")
    slow = hinged.modes(2)[0]                                   # refused by the dynamics until 27 Dec 2026 (FD_D01)
    assert slow[0] > 0
    np.testing.assert_allclose(modal_analysis(structural_model(hinged), 2).frequency[:2], slow, rtol=1e-9)
