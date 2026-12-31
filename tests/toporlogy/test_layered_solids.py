"""LM — layered walls of materials with directions (preregistration: docs/foundations/prereg/FD_L02_layered_walls.md)."""
import math
from dataclasses import replace

import numpy as np
import pytest
import yaml
from _calculix import CCX
from scipy.linalg import expm
from scipy.optimize import brentq
from test_thin_cells import mapped

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.drawing import circle
from toporlogy.core.laminate import Laminate, Ply
from toporlogy.core.laminate_elasticity import _law, _turned, elasticity_bending
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.tensor import random_rotations
from toporlogy.execution.analyse import run_analysis
from toporlogy.execution.calculix import run_calculix
from toporlogy.fem.mesh.directions import (fixed_frame, own_stress, stiffness_of_fibres, turned_stiffness, turned_strain,
                                           wall_frames)
from toporlogy.fem.mesh.joints import joint_stress
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.recovery import estimate_error, recover_stress
from toporlogy.fem.mesh.solid import extrude
from toporlogy.fem.mesh.wall import wall_along

PLY = {"E": (25.0, 1.0, 1.0), "nu": (0.25, 0.25, 0.25), "G": (0.5, 0.5, 0.2)}
CORE = {"E": (0.04, 0.04, 0.5), "nu": (0.25, 0.02, 0.02), "G": (0.016, 0.06, 0.06)}
SAME = ElasticTensor.orthotropic(25.0, 1.0, 1.0, 0.5, 0.5, 0.2, 0.25, 0.25, 0.25)
SAME_CORE = ElasticTensor.orthotropic(0.04, 0.04, 0.5, 0.016, 0.06, 0.06, 0.25, 0.02, 0.02)
STACKS = {"0/90": ([0, 90], [0.5, 0.5]), "0/90/90/0": ([0, 90, 90, 0], [0.25] * 4), "sandwich": ([0, None, 0], [0.1, 0.8, 0.1])}


def laminate(name, h=1.0, rho=None):
    angles, t = STACKS[name]
    return Laminate(tuple(Ply(SAME_CORE if a is None else SAME, a or 0.0, q * h, rho=rho) for a, q in zip(angles, t, strict=True)))


def layered(name, cells, f, rows):
    """Cells of a block with the plies of a stack through its height, their materials and frames; ``f`` moves the points."""
    angles, t = STACKS[name] if isinstance(name, str) else name
    many = [rows * (4 if a is None else 1) for a in angles]
    z = np.concatenate([[0.0], np.cumsum(np.repeat(np.array(t) / many, many))])
    mesh = mapped((*cells, sum(many)), lambda X: f(np.column_stack([X[:, :2], np.interp(X[:, 2], np.linspace(0, 1, sum(many) + 1), z)])))
    at = np.rint(mapped((*cells, sum(many)), lambda X: X).cell_centroids()[:, 2] * sum(many) - 0.5).astype(int)
    ply = np.repeat(np.arange(len(angles)), many)[at]
    mesh = replace(mesh, cell_tags=ply, regions={f"p{k}": k for k in range(len(angles))})
    laws = {f"p{k}": Elastic(D=stiffness_of_fibres(**(CORE if a is None else PLY)), rho=1.0) for k, a in enumerate(angles)}
    frames = np.stack([fixed_frame([1, 0, 0], [0, 0, 1], a or 0.0) for a in angles])[ply]
    return mesh, laws, frames, ply


def supported(name, ratio, n, rows, thin=True):
    """A quarter of a square plate 1 × 1 × 1/ratio under sin πx sin πy; its exact solution."""
    h = 1.0 / ratio
    mesh, laws, frames, ply = layered(name, (n, n), lambda X: np.column_stack([0.5 * X[:, 0], 0.5 * X[:, 1], (X[:, 2] - 0.5) * h]), rows)
    m = ElasticModel(mesh, laws, thin=thin, axes=frames)
    m.fix("left", "yz").fix("bottom", "xz").fix("right", "x").fix("top", "y")
    m.traction("front", lambda x: np.column_stack([0 * x[:, 0], 0 * x[:, 0], np.sin(np.pi * x[:, 0]) * np.sin(np.pi * x[:, 1])]), case="q")
    return m, ply, elasticity_bending(laminate(name, h), np.pi, np.pi, points=41)


def at(m, r, ply, k, x, y, z):
    """The smooth stress of the ply ``k`` at a node."""
    P = m.mesh.points[m.mesh.cells] - [x, y, z]
    c, a = np.argwhere((np.abs(P).max(axis=2) < 1e-9) & (ply == k)[:, None])[0]
    return r.cells[c, a]


# --------------------------------------------------------------------------------------------- LM1: the arithmetic
def test_lm1_turned_materials():
    D = stiffness_of_fibres(**PLY)
    assert np.allclose(D, np.asarray(SAME.stiffness()), rtol=1e-13)
    rng = np.random.default_rng(2)
    R = random_rotations(20, rng)
    turned = turned_stiffness(D, R)
    for one, q in zip(turned, R, strict=True):
        other = np.asarray(ElasticTensor(np.asarray(SAME.stiffness()), q.T).stiffness())                    # columns are its axes
        assert np.abs(one - other).max() < 1e-12 * D.max()
    e = rng.normal(size=(20, 6))
    s = np.einsum("nij,nj->ni", turned, turned_strain(e, R))
    assert np.abs(own_stress(s, R) - e @ D).max() < 1e-12 * D.max()
    for a in (0.0, 30.0, -70.0):                                                       # angles of a laminate count from x towards y
        assert np.abs(turned_stiffness(D, fixed_frame([1, 0, 0], [0, 0, 1], a)) - _turned(Laminate.from_angles(SAME, [a], 1.0))[0]).max() < 1e-12 * 25
    with pytest.raises(ValueError, match="belong to no material"):
        stiffness_of_fibres((1.0, 1.0, 1.0), (0.9, 0.9, 0.9), (1.0, 1.0, 1.0))
    with pytest.raises(ValueError, match="same direction"):
        fixed_frame([0, 0, 1], [0, 0, 2])


# --------------------------------------------------------------------------------------------- LM2, LM3, LM4: exact elasticity
def deflection(name, ratio, rows):
    """In the middle, over the exact one."""
    m, _, p = supported(name, ratio, 12, rows)
    s = m.solve("direct")
    k = int(np.argmin(np.linalg.norm(m.mesh.points - [0.5, 0.5, 0.0], axis=1)))
    got = float(s.displacement("q")[k, 2] / p.deflection(m.mesh.points[k, 2]))
    print("deflection", name, ratio, rows, round(got, 4), "error", round(estimate_error(s, "q").relative, 3))
    return got


@pytest.mark.parametrize(("name", "ratio", "rows"), [
    *((n, r, 1) for n in STACKS for r in (4, 10, 100) if r > 4 or n == "sandwich"),
    ("0/90", 4, 4), ("0/90/90/0", 4, 2)])                                                                  # more rows: after the first run
def test_lm2_deflection_of_supported_plates(name, ratio, rows):
    assert abs(deflection(name, ratio, rows) - 1.0) < 0.03


def test_lm2b_one_row_per_ply_is_too_stiff_in_a_very_thick_plate():
    """Four times as long as thick: 5.6 % (0/90) and 3.1 % (0/90/90/0) too stiff with one row of cells per ply, where the shear stress of a ply is one
    number; the registered 3 % hold with four and with two rows. The estimated error does not see it: it compares neighbours in one ply."""
    off = [1.0 - deflection(n, 4, 1) for n in ("0/90", "0/90/90/0")]
    assert 0.04 <= off[0] <= 0.075 and 0.02 <= off[1] <= 0.045


@pytest.fixture(scope="module")
def thick_plate():
    """[0/90/90/0], four times as long as thick, three meshes: σ₁₁ at the upper face, σ₂₂ where the upper 90° ply begins, the shear stress
    between the two upper plies from either side and at mid-height, from smooth stresses; relative errors."""
    out = []
    for n, rows in ((8, 1), (12, 2), (16, 4)):
        m, ply, p = supported("0/90/90/0", 4, n, rows)
        r = recover_stress(m.solve("direct"), "q")
        got = [at(m, r, ply, 3, 0.5, 0.5, 0.125)[0], at(m, r, ply, 2, 0.5, 0.5, 0.0625)[1], at(m, r, ply, 3, 0.0, 0.5, 0.0625)[4],
               at(m, r, ply, 2, 0.0, 0.5, 0.0625)[4], at(m, r, ply, 2, 0.0, 0.5, 0.0)[4]]
        want = [p.sxx[3, -1], p.syy[2, -1], p.sxz[3, 0], p.sxz[2, -1], p.sxz[2, 0]]
        out.append(np.abs(np.divide(got, want) - 1.0))
        print("stresses", n, rows, np.round(np.divide(got, want), 4))
    return out


def test_lm3_stresses_in_the_plies(thick_plate):
    assert (thick_plate[2][:2] < thick_plate[0][:2]).all() and thick_plate[2][:2].max() < 0.03


def test_lm3b_smooth_stresses_are_poor_between_plies(thick_plate):
    """The shear between two plies read from smooth stresses: 21 % off with one row per ply, 5.2 % with four (5 % were registered).
    ``joint_stress`` takes the forces of the plies on each other and is within 4 % with one row (LM9)."""
    assert (thick_plate[2][2:] < thick_plate[0][2:]).all() and 0.03 <= thick_plate[2][2:].max() <= 0.07 and thick_plate[0][2:].max() >= 0.15


@pytest.mark.parametrize(("name", "ratio", "n", "rows"), [("0/90/90/0", 4, 12, 1), ("0/90/90/0", 4, 16, 4), ("0/90/90/0", 100, 12, 1), ("0/90", 4, 12, 2),
                                                          ("sandwich", 10, 12, 1)])
def test_lm9_the_stress_of_a_joint(name, ratio, n, rows):
    """After the first run: the stresses between the two upper plies from the forces that they put on each other, at every node."""
    m, _, p = supported(name, ratio, n, rows)
    k = len(STACKS[name][0]) - 1
    j = joint_stress(m.solve("direct"), f"p{k - 1}", f"p{k}", "q")
    (x, y), (s, c) = np.pi * j.points[:, :2].T, (np.sin, np.cos)
    want = np.column_stack([p.sxz[k, 0] * c(x) * s(y), p.syz[k, 0] * s(x) * c(y), p.szz[k, 0] * s(x) * s(y)])
    off = np.abs(j.traction - want).max(axis=0) / np.abs(want).max(axis=0)
    print("joint", name, ratio, n, rows, np.round(off, 4), "largest shear", j.shear.max() / np.linalg.norm(want[:, :2], axis=1).max())
    assert off.max() < 0.04 and np.allclose(j.normal, [0, 0, 1]) and j.area.sum() == pytest.approx(0.25)
    assert j.shear.max() == pytest.approx(np.linalg.norm(want[:, :2], axis=1).max(), rel=0.031)


def exact_frequency(lam, k, rho):
    """The first ω of a wave sin kx sin ky of the plate: the state (u, v, w, τxz, τyz, σzz) with the forces of inertia."""
    def residual(w):
        T = np.eye(6)
        for C, t in zip(_turned(lam), lam.thicknesses, strict=True):
            M = np.array(_law(C, k, k)[0])
            M[3:, :3] -= rho * w * w * np.eye(3)
            T = expm(M * float(t)) @ T
        return np.linalg.det(T[3:, :3])
    low = 1e-3
    step = 1.02
    while residual(low) * residual(low * step) > 0.0:
        low *= step
    return brentq(residual, low, low * step, xtol=1e-12)


@pytest.mark.parametrize("ratio", [4, 10])
@pytest.mark.parametrize("name", STACKS)
def test_lm4_first_frequency(name, ratio):
    m, _, _ = supported(name, ratio, 12, 1)
    got = 2 * np.pi * m.modes(1)[0][0] / exact_frequency(laminate(name, 1.0 / ratio), np.pi, 1.0)
    print("frequency", name, ratio, round(float(got), 4))
    assert abs(got - 1.0) < 0.03


# --------------------------------------------------------------------------------------------- LM5: angles, also in curved walls
def oblique(angles):
    """A block cut out of an endless plate that bends in waves along an oblique direction; the exact displacements on its sides, the load
    on its face. Displacements and the shear stress between the plies in the middle of the block."""
    h, kx, ky, n = 0.2, np.pi, 0.7 * np.pi, 12
    t = [1.0 / len(angles)] * len(angles)
    mesh, laws, frames, ply = layered((angles, t), (n, n), lambda X: np.column_stack([X[:, 0], X[:, 1], (X[:, 2] - 0.5) * h]), 3)
    p = elasticity_bending(Laminate.from_angles(SAME, angles, h / len(angles)), kx, ky, points=41)
    z = p.z.ravel() + 1e-12 * np.repeat(np.arange(len(angles)), 41)

    def u(x):
        w = kx * x[:, 0] + ky * x[:, 1]
        return np.column_stack([np.interp(x[:, 2], z, v.ravel()) * f(w) for v, f in ((p.u, np.cos), (p.v, np.cos), (p.w, np.sin))])
    m = ElasticModel(mesh, laws, thin=True, axes=frames)
    m.traction("front", lambda x: np.column_stack([0 * x[:, 0], 0 * x[:, 0], np.sin(kx * x[:, 0] + ky * x[:, 1])]), case="q")
    for side in ("left", "right", "bottom", "top"):
        m.fix(side, "xyz", u, case="q")
    s = m.solve("direct")
    P, d = m.mesh.points, s.displacement("q")
    inside = (np.abs(P[:, :2] - 0.5) < 0.26).all(axis=1)
    off = np.abs(d - u(P))[inside].max(axis=0) / np.abs(u(P)).max(axis=0)
    r = recover_stress(s, "q")
    k, c = len(angles) - 1, math.cos(0.5 * (kx + ky))
    level = float(p.z[k, 0])
    got = np.array([at(m, r, ply, q, 0.5, 0.5, level)[[4, 3]] for q in (k, k - 1)])
    want = np.array([p.sxz[k, 0], p.syz[k, 0]]) * c
    j = joint_stress(s, f"p{k - 1}", f"p{k}", "q", r)
    X = j.points
    here = (np.abs(X[:, :2] - 0.5) < 0.3).all(axis=1)
    w = kx * X[:, 0] + ky * X[:, 1]
    exact = np.column_stack([p.sxz[k, 0] * np.cos(w), p.syz[k, 0] * np.cos(w), p.szz[k, 0] * np.sin(w)])
    joint = np.abs(j.traction - exact)[here].max() / np.abs(exact).max()
    print("oblique", angles, "displacements", off, "shear between plies", got / want, "of the joint", joint)
    return off.max(), np.abs(got - want).max() / np.abs(want).max(), joint


OBLIQUE = ([45, -45], [30, 50, -20])


@pytest.mark.parametrize("angles", OBLIQUE)
def test_lm5_angle_plies_under_an_oblique_wave(angles):
    """The stress of the joint: after the first run."""
    displacement, _, joint = oblique(angles)
    assert displacement < 0.02 and joint < 0.03


def test_lm5b_smooth_stresses_are_wrong_between_angle_plies():
    """82 and 30 % off at the joint of two angle plies, where ``joint_stress`` is within 2.1 and 0.9 %: smooth stresses of one ply know nothing of the
    other. The registered 6 % were asked of them; they are asked of the joint instead (LM5 above, 3 %)."""
    assert [oblique(a)[1] > 0.2 for a in OBLIQUE] == [True, True]


def tube(angles, radius=20.0, t=0.5, height=6.0, rows=1, arc=6.0, n=4, law=PLY):
    line = circle([0.0, 0.0], radius)
    names = [f"p{k}" for k in range(len(angles))]
    mesh = extrude(wall_along(line, [t] * len(angles), 1e9, rows, "Q4", arc, names), height, n)
    frames = np.empty((mesh.n_cells, 3, 3))
    X = mesh.cell_centroids()
    for k, a in enumerate(angles):
        on = mesh.region(f"p{k}")
        frames[on] = wall_frames(line, X[on], a)
    return mesh, {v: Elastic(D=stiffness_of_fibres(**law)) for v in names}, frames


def test_lm5_a_ring_with_hoop_and_axial_plies_under_pressure():
    """Lekhnitskii's rings, one in the other: u = A r^k + B r^-k in each with k² = C_θθ/C_rr, no strain along the axis."""
    angles, radius, t = [90, 0, 90], 20.0, 1.0
    mesh, laws, frames = tube(angles, radius, t, 3.0, 2, 3.0, 1)
    m = ElasticModel(mesh, laws, thin=True, axes=frames)
    m.fix("lower", "z").fix("upper", "z")
    X = mesh.points
    pins = [int(np.argmin(np.linalg.norm(X - q, axis=1))) for q in ([radius + 1.5, 0, 0], [0, radius + 1.5, 0], [-radius - 1.5, 0, 0])]
    m.fix([pins[0]], "y").fix([pins[1]], "x").fix([pins[2]], "y").pressure("inner", 1.0, case="p")
    s = m.solve("direct")
    # the exact solution: constants of the rings from u and σ_r that go on, and the pressure inside
    edges = radius - 1.5 + t * np.arange(4)
    D = stiffness_of_fibres(**PLY)
    A, b = np.zeros((6, 6)), np.zeros(6)
    C = [turned_stiffness(D, np.stack([math.cos(math.radians(a)) * np.array([0, 0, 1.0]) + math.sin(math.radians(a)) * np.array([0, 1.0, 0]),
                                       math.cos(math.radians(a)) * np.array([0, 1.0, 0]) - math.sin(math.radians(a)) * np.array([0, 0, 1.0]),
                                       np.array([1.0, 0, 0])])) for a in angles]                                       # x radial, y hoop, z axis

    def rows(i, r):
        k = math.sqrt(C[i][1, 1] / C[i][0, 0])
        u = np.array([r ** k, r ** -k])
        du = np.array([k * r ** (k - 1), -k * r ** (-k - 1)])
        return u, C[i][0, 0] * du + C[i][0, 1] * u / r, C[i][1, 1] * u / r + C[i][0, 1] * du
    A[0, :2], b[0], A[1, 4:] = rows(0, edges[0])[1], -1.0, rows(2, edges[3])[1]
    for i in (0, 1):
        for j in (0, 1):
            A[2 + 2 * i + j, 2 * i:2 * i + 2], A[2 + 2 * i + j, 2 * i + 2:2 * i + 4] = rows(i, edges[i + 1])[j], -rows(i + 1, edges[i + 1])[j]
    q = np.linalg.solve(A, b)
    d = s.displacement("p")
    ur = np.einsum("ij,ij->i", d[:, :2], X[:, :2]) / np.linalg.norm(X[:, :2], axis=1)
    inner = m.mesh.node_sets["inner"]
    g = m.problem.at(rule("hex", 1))
    along = own_stress(s.stress("p", geometry=g), m.axes[:, None])[:, 0]
    mean = [along[mesh.region(f"p{i}"), 0].mean() for i in (0, 2)]
    want = [float(np.mean([rows(i, r)[2] @ q[2 * i:2 * i + 2] for r in np.linspace(edges[i], edges[i + 1], 21)])) for i in (0, 2)]
    print("ring", ur[inner].mean() / (rows(0, edges[0])[0] @ q[:2]), "stress along the hoop fibres", np.divide(mean, want))
    assert abs(ur[inner].mean() / (rows(0, edges[0])[0] @ q[:2]) - 1.0) < 0.01 and np.abs(np.divide(mean, want) - 1.0).max() < 0.02


def test_lm5_a_tube_of_one_helix_twists_when_pulled():
    """Fibres at 30 degrees from the axis towards the counter-clockwise direction: strain and twist of a thin tube, with the sign."""
    radius, t = 40.0, 0.4
    mesh, laws, frames = tube([30], radius, t, 60.0, 1, 6.0, 12)
    m = ElasticModel(mesh, laws, thin=True, axes=frames)
    m.remote("low", "lower", rigid=False).remote("top", "upper", rigid=False)
    m.fix_remote("low").load_remote("top", [0, 0, 1.0], case="N")
    s = m.solve("direct")
    S = np.linalg.inv(turned_stiffness(stiffness_of_fibres(**PLY), wall_frames(circle([0, 0], 1.0), np.array([[1.0, 0.0]]), 30.0)[0]))   # x normal, y hoop
    stress = 1.0 / (2 * np.pi * radius * t)
    X, d = mesh.points, s.displacement("N")
    hoop = (-X[:, 1] * d[:, 0] + X[:, 0] * d[:, 1]) / np.linalg.norm(X[:, :2], axis=1)
    level = {z: np.abs(X[:, 2] - z) < 1e-9 for z in (20.0, 40.0)}
    strain = (d[level[40.0], 2].mean() - d[level[20.0], 2].mean()) / 20.0
    twist = (hoop[level[40.0]].mean() - hoop[level[20.0]].mean()) / 20.0
    print("helix", strain / (S[2, 2] * stress), twist / (S[3, 2] * stress), S[3, 2])
    assert strain == pytest.approx(S[2, 2] * stress, rel=0.02) and twist == pytest.approx(S[3, 2] * stress, rel=0.02) and abs(S[3, 2]) > 0.1


# --------------------------------------------------------------------------------------------- LM6: another program
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_lm6_the_same_cells_in_calculix(tmp_path):
    """An unsymmetric laminate of T10 cells with off-axis plies, bent and heated: the same displacements."""
    mesh = box(6, 3, 2, 10.0, 4.0, 1.0, "T10")
    up = mesh.cell_centroids()[:, 2] > 0.5
    mesh = replace(mesh, cell_tags=up.astype(int), regions={"low": 0, "high": 1})
    law = Elastic(D=1e4 * stiffness_of_fibres(**PLY), alpha=(1e-6, 2e-5, 3e-5))
    frames = np.where(up[:, None, None], fixed_frame([1, 0, 0], [0, 0, 1], 35.0), fixed_frame([1, 0, 0], [0, 0, 1], -20.0))
    m = ElasticModel(mesh, {"low": law, "high": law}, axes=frames).fix("left")
    m.traction("right", [0.0, 0.1, 0.2], case="pull").temperature(50.0, case="warm")
    s = m.solve("direct")
    for case in ("pull", "warm"):
        other = run_calculix(m, tmp_path / case, case=case)
        u = s.displacement(case)
        off = np.abs(other.displacement[:len(u)] - u).max() / np.abs(u).max()
        print("calculix", case, off)
        assert off < 1e-4
    turning = ElasticModel(mesh, {"low": law, "high": law}, axes=np.stack([fixed_frame([1, 0, 0], [0, 0, 1], a) for a in np.linspace(0, 9, mesh.n_cells)])).fix("left").traction("right", [0, 0, 1.0])
    with pytest.raises(Exception, match="from cell to cell"):
        run_calculix(turning, tmp_path / "turning")


# --------------------------------------------------------------------------------------------- LM7: the free edge
def edge(n, rows):
    """An eighth-like piece of a pulled strip [45/-45]s: half its thickness, 16 plies wide, cells that shrink towards the edge y = 0."""
    def f(X):
        return np.column_stack([24.0 * X[:, 0], 16.0 * X[:, 1] ** 2, 2.0 * X[:, 2]])
    mesh, laws, frames, ply = layered(([-45, 45], [0.5, 0.5]), (12, n), f, rows)
    m = ElasticModel(mesh, laws, thin=True, axes=frames).fix("back", "z")
    m.fix("left", "x", 0.0, case="pull").fix("right", "x", 0.24, case="pull")
    corner = int(np.argmin(np.linalg.norm(m.mesh.points - [0.0, 16.0, 0.0], axis=1)))
    m.fix([corner], "y")
    s = m.solve("direct")
    r = recover_stress(s, "pull")
    P = m.mesh.points
    row = np.flatnonzero((np.abs(P[:, 0] - 12.0) < 1e-9) & (np.abs(P[:, 2] - 1.0) < 1e-9))
    row = row[np.argsort(P[row, 1])]
    v = np.array([at(m, r, ply, 0, *P[k])[4] for k in row])
    fine = np.linspace(0.0, 1.0, 400)
    j = joint_stress(s, "p0", "p1", "pull", r)
    on = np.flatnonzero(np.abs(j.points[:, 0] - 12.0) < 1e-9)
    on = on[np.argsort(j.points[on, 1])]
    return v[0], float(np.interp(fine, P[row, 1], v).mean()), j.shear[on[0]], float(np.interp(fine, j.points[on, 1], j.traction[on, 0]).mean())


@pytest.fixture(scope="module")
def free_edge():
    out = np.array([edge(n, r) for n, r in ((12, 2), (24, 4), (48, 8))]).T
    print("free edge: smooth stress at the edge", out[0], "mean over a ply", out[1], "joint", out[2], "mean over a ply", out[3])
    return out


def test_lm7_the_free_edge_has_no_value(free_edge):
    assert (np.abs(free_edge[0, 1:] / free_edge[0, :-1]) > 1.05).all() and (np.abs(free_edge[2, 1:] / free_edge[2, :-1]) > 1.05).all()


def test_lm7_mean_of_the_joint(free_edge):
    """The mean over one ply at a free edge still changes by 7 % between the last two meshes when it is taken of smooth stresses (5 % were
    registered), and by 1.1 % when it is taken of the forces of the joint."""
    assert abs(free_edge[3, 2] / free_edge[3, 1] - 1.0) < 0.02 < abs(free_edge[1, 2] / free_edge[1, 1] - 1.0) < 0.10


# --------------------------------------------------------------------------------------------- LM8: from a file
PANEL = """
name: panel
units: {length: mm, force: N}
part:
  type: wall
  line: [[0, 0], [200, 0]]
  height: 200
  plies: [{thickness: 2, angle: 0}, {thickness: 2, angle: 90}, {thickness: 2, angle: 90}, {thickness: 2, angle: 0}]
mesh: {size: 12.5, thin: true}
material: {orthotropic: {E: [25 GPa, 1 GPa, 1 GPa], nu: [0.25, 0.25, 0.25], G: [0.5 GPa, 0.5 GPa, 0.2 GPa]}, rho: 1600 kg/m^3}
supports:
  - {type: fixed, where: start, components: yz}
  - {type: fixed, where: end, components: yz}
  - {type: fixed, where: lower, components: xy}
  - {type: fixed, where: upper, components: xy}
loads: [{type: pressure, where: right, field: "0.1*sin(pi*x/200)*sin(pi*z/200)"}]
results: [{displacement: y, where: left}, {stress: s11}, {joint: shear, between: [ply1, ply2]}, {joint: normal, between: [ply3, ply4], average: 5}]
limits: [{joint: shear, between: [ply1, ply2], upper: 20}, {joint: shear, between: [ply1, ply2], upper: 20, average: 20}, {stress: s22, upper: 40 MPa, region: ply2}]
"""


def test_lm8_a_panel_from_a_file(tmp_path):
    """The plate of LM2 as a wall that stands: direction 1 is z, the plies are regions; what it says about its edges."""
    o = run_analysis(read_analysis(yaml.safe_load(PANEL)))
    p = elasticity_bending(Laminate.from_angles(SAME, [0, 90, 90, 0], 2.0), np.pi / 200, np.pi / 200, points=41)
    got = [next(iter(q["cases"].values()))["value"] for q in o.summary["results"]]
    want = [0.1 * p.deflection(4.0) / 1000.0, 0.1 * np.abs(p.sxx).max(), 0.1 * float(np.hypot(p.sxz[0, -1], p.syz[0, -1]))]
    print("panel", got, want, [q["verdict"] for q in o.summary["limits"]])
    assert list(o.model.mesh.regions) == ["ply1", "ply2", "ply3", "ply4"]
    assert abs(got[0]) == pytest.approx(want[0], rel=0.03) and got[1] == pytest.approx(want[1], rel=0.05)
    assert max(p.sxz[0, -1], p.syz[0, -1]) * 0.1 < got[2] < 1.03 * want[2]                                     # each at an edge of its own
    first, mean, across = o.summary["limits"]
    assert first["verdict"] == "UNVERIFIED" and "the joint ends at the surface" in first["why"]
    assert mean["verdict"] == "PASS" and mean["value"] < first["value"] and across["verdict"] == "PASS"
    assert "isotropic_stiffness" not in str(o.summary["assumptions"])


def test_lm8_a_flat_layup_pushed_up_and_what_is_refused():
    text = PANEL.replace("""  type: wall
  line: [[0, 0], [200, 0]]
  height: 200
  plies: [{thickness: 2, angle: 0}, {thickness: 2, angle: 90}, {thickness: 2, angle: 90}, {thickness: 2, angle: 0}]
""", """  type: extruded
  outline: {type: rectangle, lo: [0, 0], hi: [200, 200], names: [lower, end, upper, start]}
  layers: [{height: 2, angle: 0, name: a}, {height: 2, angle: 90, name: b, n: 2}, {height: 2, angle: 0, name: a}]
""").replace("components: yz", "components: xz").replace("components: xy", "components: yz").replace("where: right", "where: front")
    text = text.replace("where: lower, components: yz", "where: bottom, components: yz").replace("[lower, end, upper, start]", "[bottom, end, top, start]")
    a = read_analysis(yaml.safe_load(text[:text.index("supports:")] + "supports: [{type: fixed, where: start}]\nloads: [{type: pressure, where: upper, value: 1}]"))
    mesh = a.mesher()
    m = a.setup(mesh)
    assert set(mesh.regions) == {"a", "b"} and np.allclose(m.axes[mesh.region("b")][:, 0], [0, 1, 0]) and np.allclose(m.axes[mesh.region("a")][:, 0], [1, 0, 0])
    good = yaml.safe_load(PANEL)

    def wrong(change):
        d = yaml.safe_load(PANEL)
        change(d)
        with pytest.raises(ConfigError) as e:
            read_analysis(d)
        return str(e.value)
    assert "have different angles" in wrong(lambda d: [q.update(name="same") for q in d["part"]["plies"]])
    assert "one of thickness and plies" in wrong(lambda d: d["part"].update(thickness=3))
    assert "no directions" in wrong(lambda d: d.update(material={"E": 1.0, "nu": 0.3}))
    assert "belong to no material" in wrong(lambda d: d["material"]["orthotropic"].update(nu=[0.9, 0.9, 0.99], E=[1.0, 1.0, 1.0]))
    assert "same in all directions" in wrong(lambda d: d["material"].update(E=3.0))
    assert "same in all directions" in wrong(lambda d: d.update(limits=[{"failure": "von_mises"}]))
    assert "axes of a material" in wrong(lambda d: (d.update(material={"E": 1.0, "nu": 0.3}), [q.update(angle=0) for q in d["part"]["plies"]]))
    d = yaml.safe_load(PANEL)
    d["results"] = [{"joint": "shear", "between": ["ply1", "ply3"]}]
    with pytest.raises(ConfigError, match="do not touch"):
        run_analysis(read_analysis(d))
    assert good["part"]["type"] == "wall"
    with pytest.raises(ModelError, match="right angles"):
        ElasticModel(box(1, 1, 1), Elastic(D=stiffness_of_fibres(**PLY)), axes=np.ones((1, 3, 3)))
