"""Heat between faces that see each other, to surroundings and across joints.
Registered in docs/foundations/prereg/FD_H03_radiation.md (RD1 to RD16)."""
import math
from pathlib import Path

import numpy as np
import pytest
import yaml
from _calculix import CCX, deck, run
from _radiation_references import (SIGMA, crossed_strings, fin, grey_strips, past_a_square, past_a_strip, patches, strips,
                                   tubes)

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.core.heat_transfer import (Enclosure, view_factor_parallel_rectangles, view_factor_perpendicular_rectangles)
from toporlogy.execution.analyse import analyse, run_analysis
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.model import ModelError
from toporlogy.fem.mesh.problem import HeatProblem
from toporlogy.fem.mesh.radiation import SurfaceExchange, view_factors
from toporlogy.fem.mesh.solid import joined
from toporlogy.fem.steady_heat import Film, SteadyHeat, exposed_faces

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "analysis" / "heat_shield.yaml"
UP, DOWN = np.array([0.0, 1.0]), np.array([0.0, -1.0])


def total(v, one, other):
    """From a group of facets to another one."""
    return float((v.area[one, None] * v.F[np.ix_(one, other)]).sum() / v.area[one].sum())


def test_rd1_view_factors_in_the_plane():
    n = 10
    a, b = np.arange(n), np.arange(n, 2 * n)
    for gap, shift in ((1.0, 0.0), (0.2, 0.0), (0.5, 0.7)):
        X = strips(n, ((0, 0), (1, 0)), ((shift, gap), (1 + shift, gap)))
        v = view_factors(X, np.repeat([UP, DOWN], n, axis=0), closed=False)
        exact = crossed_strings((0, 0), (1, 0), (shift, gap), (1 + shift, gap))
        print("RD1 opposite", gap, shift, exact, total(v, a, b) / exact - 1)
        assert abs(total(v, a, b) / exact - 1) < 1e-3
    X = strips(n, ((0, 0), (1, 0)), ((0, 0), (0, 0.6)))
    v = view_factors(X, np.repeat([UP, (1.0, 0.0)], n, axis=0), closed=False)
    exact = 0.5 * (1.6 - math.hypot(1.0, 0.6))
    print("RD1 corner", exact, total(v, a, b) / exact - 1)
    assert abs(total(v, a, b) / exact - 1) < 1e-3
    for lo, hi in ((0.3, 0.6), (-0.5, 0.4)):
        X = strips(n, ((0, 0), (1, 0)), ((0, 1), (1, 1)), ((lo, 0.4), (hi, 0.4)), ((lo, 0.4), (hi, 0.4)))
        v = view_factors(X, np.repeat([UP, DOWN, UP, DOWN], n, axis=0), closed=False)
        exact = past_a_strip(1.0, 0.4, lo, hi)
        print("RD1 past a strip", exact, total(v, a, b) / exact - 1, v.hidden)
        assert abs(total(v, a, b) / exact - 1) < 1e-3 and v.hidden > 0


@pytest.mark.parametrize("triangles", [False, True])
def test_rd2_view_factors_in_space(triangles):
    n, m = 4, 32 if triangles else 16
    a, b = np.arange(m), np.arange(m, 2 * m)
    low = patches(n, (0, 0, 0), (1, 0, 0), (0, 1, 0), triangles)
    for gap in (1.0, 0.25):
        X = np.concatenate([low, patches(n, (0, 0, gap), (1, 0, 0), (0, 1, 0), triangles)])
        v = view_factors(X, np.repeat([(0, 0, 1.0), (0, 0, -1.0)], m, axis=0), closed=False)
        exact = view_factor_parallel_rectangles(1.0, 1.0, gap)
        print("RD2 opposite", triangles, gap, exact, total(v, a, b) / exact - 1)
        assert abs(total(v, a, b) / exact - 1) < 1e-3
    X = np.concatenate([low, patches(n, (0, 0, 0), (0, 1, 0), (0, 0, 0.5), triangles)])
    v = view_factors(X, np.repeat([(0, 0, 1.0), (1.0, 0, 0)], m, axis=0), closed=False)
    exact = view_factor_perpendicular_rectangles(1.0, 1.0, 0.5)
    print("RD2 corner", triangles, exact, total(v, a, b) / exact - 1)
    assert abs(total(v, a, b) / exact - 1) < 1e-3


def test_rd3_shadow_in_space():
    exact, off = past_a_square(1.0, 0.5, 0.2, 0.7), []
    for n in (4, 8):
        m, k = n * n, 9
        X = np.concatenate([patches(n, (0, 0, 0), (1, 0, 0), (0, 1, 0)), patches(n, (0, 0, 1), (1, 0, 0), (0, 1, 0)),
                            *[patches(3, (0.2, 0.2, 0.5), (0.5, 0, 0), (0, 0.5, 0))] * 2])
        N = np.concatenate([np.tile((0, 0, 1.0), (m, 1)), np.tile((0, 0, -1.0), (m, 1)), np.tile((0, 0, 1.0), (k, 1)), np.tile((0, 0, -1.0), (k, 1))])
        v = view_factors(X, N, closed=False)
        off.append(total(v, np.arange(m), np.arange(m, 2 * m)) / exact - 1)
    print("RD3", exact, view_factor_parallel_rectangles(1.0, 1.0, 1.0), off, v.hidden)
    assert abs(off[1]) < 0.02 and v.hidden > 0


def test_rd4_rooms_are_closed():
    L = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
    raw = []
    for n in (4, 16):
        X = strips(n, *zip(L, L[1:] + L[:1], strict=True))
        t = X[:, 1] - X[:, 0]
        v = view_factors(X, np.stack([-t[:, 1], t[:, 0]], axis=1))
        A = v.area[:, None] * v.F
        raw.append((v.raw["row"], v.raw["reciprocity"]))
        assert np.abs(v.F.sum(axis=1) - 1).max() < 1e-12 and np.abs(A - A.T).max() < 1e-12 * A.max() and v.hidden > 0 and not v.outside.any()
    p = perturb(box(3, 2, 2, 1.0, 0.7, 0.5, "T4"), 0.1, 3)
    f = p.boundary_facets()
    for element, m in (("H8", box(4, 3, 3, 1.0, 0.7, 0.5)), ("T4", p)):
        f = m.boundary_facets()
        X, c = m.points[m.facet_nodes(f)], m.cell_centroids()[f[:, 0]]
        n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
        n *= np.sign(np.einsum("ij,ij->i", c - X.mean(axis=1), n))[:, None]                                 # into the box
        v = view_factors(X, n)
        A = v.area[:, None] * v.F
        raw.append((v.raw["row"], v.raw["reciprocity"]))
        assert np.abs(v.F.sum(axis=1) - 1).max() < 1e-12 and np.abs(A - A.T).max() < 1e-12 * A.max() and v.hidden == 0, element
    print("RD4", raw)
    assert max(r[0] for r in raw) < 0.05 and raw[1][0] < raw[0][0]


def two_strips(n, gap, element="Q4"):
    """Bodies above and below a gap; the faces that see each other are ``low`` and ``high``."""
    m = joined(rectangle(n, 1, 1.0, 0.1, element, (0.0, -0.1)), rectangle(n, 1, 1.0, 0.1, element, (0.0, gap)))
    return m, m.facets_where(lambda x: np.abs(x[:, 1]) < 1e-9), m.facets_where(lambda x: np.abs(x[:, 1] - gap) < 1e-9)


def test_rd5_two_grey_plates():
    T, around = (1000.0, 500.0), 300.0
    for eps in ((0.8, 0.3), (1.0, 1.0), (1.0, 0.05)):
        exact, off = grey_strips(0.4, eps, T, around), []
        for n in (4, 8, 16, 32):
            m, low, high = two_strips(n, 0.4)
            x = SurfaceExchange(HeatProblem(m), np.concatenate([low, high]), np.repeat(eps, n), around)
            t = np.where(m.points[:, 1] < 0.2, *T)
            got = [-x.into(t, np.arange(n)), -x.into(t, np.arange(n, 2 * n))]
            off.append(max(abs(g - e) for g, e in zip(got, exact, strict=True)) / abs(exact[0]))
        rate = [math.log2(a / b) for a, b in zip(off, off[1:], strict=False)]
        print("RD5", eps, exact, off, rate)
        assert off[1] < 0.02 and off[3] < 1e-3
        if eps[0] < 1.0:
            assert rate[-1] > 1.8
        F = crossed_strings((0, 0), (1, 0), (0, 0.4), (1, 0.4))
        if eps == (1.0, 1.0):
            black = SIGMA * (T[0] ** 4 - F * T[1] ** 4 - (1 - F) * around ** 4)
            assert abs(exact[0] / black - 1) < 1e-9


def ring(r0, r1, nr, nt, element="Q9"):
    m = rectangle(nt, nr, 2.0, 1.0, element)

    def half(first):
        a, r = np.pi * (first + m.points[:, 0] / 2.0), r0 + (r1 - r0) * m.points[:, 1]
        return Mesh(np.column_stack([r * np.sin(a), r * np.cos(a)]), m.cells, element)
    return joined(half(0.0), half(1.0))


def test_rd6_tubes_and_the_view_past_the_inner_one():
    r, off = (0.04, 0.05, 0.08, 0.09), []
    exact = tubes(r, 2.0, (0.7, 0.4), 900.0, 300.0)
    for nt in (6, 12, 24):
        m = joined(ring(r[0], r[1], 1, nt), ring(r[2], r[3], 1, nt))
        at = lambda R, m=m: m.facets_where(lambda x: np.abs(np.hypot(*x.T) - R) < 1e-6)
        h = HeatModel(m, 2.0).held(at(r[0]), 900.0, "hot").held(at(r[3]), 300.0, "cold").enclosure([(at(r[1]), 0.7), (at(r[2]), 0.4)])
        s = h.solve()
        view = np.array(h.rooms()["enclosure"]["view"])
        off.append(s.power["hot"] / exact - 1)
        print("RD6", nt, exact, off[-1], view[1, 1], view[0], s.balance)
    assert abs(off[-1]) < 0.02 and abs(off[-1]) < abs(off[0]) and s.balance < 1e-5
    assert abs(view[1, 1] - (1 - r[1] / r[2])) < 0.01 and abs(view[0, 0]) < 1e-12


def test_rd6_a_cube_in_a_room():
    inner, outer = box(2, 2, 2, 0.4, 0.4, 0.4, origin=(0.3, 0.2, 0.35)), box(4, 4, 4)
    X, N = [], []
    for m, sign in ((inner, 1.0), (outer, -1.0)):
        f = m.boundary_facets()
        V = m.points[m.facet_nodes(f)]
        n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
        n *= (sign * np.sign(np.einsum("ij,ij->i", V.mean(axis=1) - m.cell_centroids()[f[:, 0]], n)))[:, None]
        X.append(V)
        N.append(n)
    v = view_factors(np.concatenate(X), np.concatenate(N))
    a, b = np.arange(24), np.arange(24, 24 + 96)
    print("RD6 cube", total(v, a, b), total(v, b, a), 0.16, v.raw, v.hidden)
    assert abs(total(v, a, b) - 1) < 1e-12 and abs(total(v, b, a) - 0.16) < 1e-12 and v.raw["row"] < 0.05


def test_rd7_slab_and_fin():
    m = rectangle(4, 1, 0.1, 0.02)                                                                          # NAFEMS T2
    s = HeatModel(m, 55.6).held("left", 1000.0).radiation("right", 0.98, 300.0).solve()
    T = s.T[m.points[:, 0] > 0.0999].mean()
    left = 55.6 * (1000.0 - T) / 0.1 / (0.98 * SIGMA * (T ** 4 - 300.0 ** 4)) - 1
    print("RD7 slab", T, left, s.power, s.balance)
    assert abs(T - 927.0) < 0.1 and abs(left) < 1e-9 and s.balance < 1e-9
    celsius = HeatModel(m, 55.6, zero=273.15).held("left", 726.85).radiation("right", 0.98, 26.85).solve()
    assert np.abs(celsius.T + 273.15 - s.T).max() < 1e-8
    q, tip = fin(200.0, 1e-3, 0.9, 0.1, 800.0)
    m = rectangle(40, 1, 0.1, 1e-3, "Q9")
    s = HeatModel(m, 200.0).held("left", 800.0).radiation(lambda x: (x[:, 1] < 1e-9) | (x[:, 1] > 1e-3 - 1e-9), 0.9, 0.0, "sides").solve()
    end = s.T[m.points[:, 0] > 0.0999].mean()
    print("RD7 fin", s.power["left"] / q - 1, end - tip, tip)
    assert abs(s.power["left"] / q - 1) < 1e-3 and abs(end / tip - 1) < 1e-3


def test_rd8_cooling_in_time():
    T0, eps, C = 1200.0, 0.8, 4.0e6
    m = box(1, 1, 1, 0.02, 0.02, 0.02)
    h = HeatModel(m, 1.0e6, capacity=C).radiation(m.boundary_facets(), eps, 0.0, "all")
    t = 200.0
    exact = T0 * (1.0 + 3.0 * eps * SIGMA * 6 / 0.02 * T0 ** 3 * t / C) ** (-1.0 / 3.0)
    r = h.march(T0, 2.0, {"end": t})
    off = r.last.T.mean() - exact
    print("RD8", exact, off, r.time_error["end"], max(q["balance"] for q in r.log))
    assert abs(off) < 0.01 * T0 and abs(abs(off) / r.time_error["end"] - 1) < 0.2
    shone = sum(q["radiation"] for q in r.log)
    assert abs(shone / (C * 0.02 ** 3 * (r.last.T.mean() - T0)) - 1) < 1e-6


def test_rd9_tangent():
    rng = np.random.default_rng(1)
    m, low, high = two_strips(5, 0.3, "Q9")
    p = HeatProblem(m)
    T = rng.uniform(300.0, 900.0, m.n_nodes)
    v = rng.normal(size=m.n_nodes)
    for x in (SurfaceExchange(p, np.concatenate([low, high]), rng.uniform(0.2, 1.0, 10), 280.0),
              HeatModel(m, 1.0).radiation(low, 0.7, 280.0)._shine[0][1]):
        num = (x.flow(T + 1e-3 * v) - x.flow(T - 1e-3 * v)) / 2e-3
        off = np.abs(x.tangent(T) @ v - num).max() / np.abs(num).max()
        print("RD9", off)
        assert off < 1e-6


def closed_box(n):
    """A block in the hollow of a square ring; every face of the hollow sees the block or another side past it."""
    parts = [rectangle(4 * n, n, 4.0, 1.0, "Q4", (0.0, -1.0)), rectangle(4 * n, n, 4.0, 1.0, "Q4", (0.0, 2.0)),
             rectangle(n, 2 * n, 1.0, 2.0, "Q4", (0.0, 0.0)), rectangle(n, 2 * n, 1.0, 2.0, "Q4", (3.0, 0.0))]
    m = joined(joined(parts[0], parts[2]), joined(parts[1], parts[3]))
    m = joined(m, rectangle(n, n, 0.8, 0.8, "Q4", (1.5, 0.7)))
    e = 1e-9
    inside = m.facets_where(lambda x: (x[:, 0] > 1 - e) & (x[:, 0] < 3 + e) & (x[:, 1] > -e) & (x[:, 1] < 2 + e))
    return m, inside, m.points[:, 0], m.points[:, 1]


def test_rd10_nothing_is_lost():
    m, inside, x, y = closed_box(3)
    block = (x > 1.49) & (x < 2.31) & (y > 0.69) & (y < 1.51)
    C = 3.0e4
    h = HeatModel(m, 40.0, capacity=C).enclosure([(inside, 0.6)])
    r = h.march(np.where(block, 1200.0, 300.0), 50.0, {"early": 500.0, "end": 2.0e5}, check=False)
    mixed = (0.64 * 1200.0 + 12.0 * 300.0) / 12.64
    size = C * 0.64 * 900.0
    lost = abs(sum(q["stored"] for q in r.log)) / size
    print("RD10", lost, mixed, r.last.T.min() - mixed, r.last.T.max() - mixed, r.states["early"].T[block].mean(), len(r.log))
    assert lost < 1e-5 and np.abs(r.last.T - mixed).max() < 1e-3 * mixed
    assert 400.0 < r.states["early"].T[block].mean() < 1190.0
    with pytest.raises(ModelError, match="no steady temperature"):
        h.solve()


def test_rd11_joints():
    m = joined(rectangle(3, 4, 0.3, 0.1, "Q4"), rectangle(2, 7, 0.2, 0.1, "Q4", (0.3, 0.0)), 0.0)
    at = lambda i: m.boundary_facets()[(np.abs(m.points[m.facet_nodes(m.boundary_facets())][..., 0] - 0.3) < 1e-9).all(axis=1) & ((m.boundary_facets()[:, 0] < 12) == (i == 0))]
    k1, k2, H = 15.0, 200.0, 500.0
    m = Mesh(m.points, m.cells, "Q4", (np.arange(m.n_cells) >= 12).astype(int), m.facet_sets, m.node_sets, {"a": 0, "b": 1})
    h = HeatModel(m, {"a": k1, "b": k2}, 0.01).held(lambda x: x[:, 0] < 1e-9, 400.0, "hot").held(lambda x: x[:, 0] > 0.5 - 1e-9, 300.0, "cold")
    s = h.joint(at(0), at(1), H, "joint").solve()
    A = 0.1 * 0.01
    q = 100.0 * A / (0.3 / k1 + 1 / H + 0.2 / k2)
    x, right = m.points[:, 0], np.zeros(m.n_nodes, bool)
    right[m.cells[12:]] = True
    exact = np.where(right, 300.0 + q / A * (0.5 - x) / k2, 400.0 - q / A * x / k1)
    j = s.joints()["joint"]
    print("RD11 slabs", np.abs(s.T - exact).max(), s.power["hot"] / q - 1, j)
    assert np.abs(s.T - exact).max() < 1e-9 * 400 and abs(j["heat"] / -q - 1) < 1e-9 and abs(j["drop"] * H * A / -q - 1) < 1e-9
    assert abs(j["resistance"] * H * A - 1) < 1e-12 and s.balance < 1e-10
    a, b = rectangle(6, 2, 0.02, 0.01, "Q9", (0.03, 0.0)), rectangle(5, 3, 0.03, 0.01, "Q9", (0.05, 0.0))
    m = joined(a, b, 0.0)
    f = m.boundary_facets()
    seam = (np.abs(m.points[m.facet_nodes(f)][..., 0] - 0.05) < 1e-9).all(axis=1)
    h = HeatModel(m, 30.0, around=True).held(lambda x: x[:, 0] < 0.03 + 1e-9, 500.0, "hot").held(lambda x: x[:, 0] > 0.08 - 1e-9, 300.0, "cold")
    s = h.joint(f[seam & (f[:, 0] < 12)], f[seam & (f[:, 0] >= 12)], 900.0).solve()
    q = 200.0 * 2 * math.pi * 0.01 / (math.log(5 / 3) / 30.0 + 1 / (900.0 * 0.05) + math.log(8 / 5) / 30.0)
    print("RD11 tubes", s.power["hot"] / q - 1)
    assert abs(s.power["hot"] / q - 1) < 1e-5


def test_rd12_same_as_the_grid_and_scikit_fem():
    d = Domain((12, 7), h=0.05, thickness=0.02)
    film = Film(h=12.0, T_inf=280.0, emissivity=0.7, T_env=230.0)
    X = d.node_coords()
    edge = np.flatnonzero(np.isclose(X[:, 0], X[:, 0].max()))
    grid = SteadyHeat(d, [(np.flatnonzero(X[:, 0] == 0), 310.0)], [exposed_faces(d, film, edge, "fixed")])
    T = grid.solve_numpy(np.full(d.n_active, 3.0), np.ones(grid.n_weights), np.zeros(d.nn))[:, 0]
    m = rectangle(12, 7, 0.6, 0.35)
    s = HeatModel(m, 3.0, 0.02).held("left", 310.0).convection("right", 12.0, 280.0).radiation("right", 0.7, 230.0).solve()
    order = [int(np.argmin(np.linalg.norm(m.points - x, axis=1))) for x in X]
    print("RD12 grid", np.abs(s.T[order] - T).max())
    assert np.abs(s.T[order] - T).max() < 1e-8
    fem = pytest.importorskip("skfem", reason="scikit-fem (dev extra) is the independent reference")
    from scipy.sparse.linalg import spsolve
    from skfem.helpers import dot, grad
    m = perturb(rectangle(6, 5, 0.6, 0.5, "T3"), 0.02, 4)
    e = 1e-9
    s = HeatModel(m, 3.0).held("left", 700.0).radiation("right", 0.7, 230.0, "a").radiation("top", 0.4, 500.0, "b").solve()
    M = fem.MeshTri(m.points.T, m.cells.T)
    V = fem.Basis(M, fem.ElementTriP1(), intorder=3)
    K = fem.BilinearForm(lambda u, v, w: 3.0 * dot(grad(u), grad(v))).assemble(V)
    sides = [(fem.FacetBasis(M, fem.ElementTriP1(), facets=M.facets_satisfying(lambda x: x[0] > 0.6 - e, True), intorder=6), 0.7, 230.0),
             (fem.FacetBasis(M, fem.ElementTriP1(), facets=M.facets_satisfying(lambda x: x[1] > 0.5 - e, True), intorder=6), 0.4, 500.0)]
    u = np.full(V.N, 700.0)
    free = np.flatnonzero(m.points[:, 0] > e)
    for _ in range(30):
        R, J = K @ u, K.copy()
        for B, eps, Ta in sides:
            t = B.interpolate(u)
            R = R + fem.LinearForm(lambda v, w, c=eps * SIGMA, a=Ta: c * (w["T"] ** 4 - a ** 4) * v).assemble(B, T=t)
            J = J + fem.BilinearForm(lambda p, v, w, c=eps * SIGMA: 4 * c * w["T"] ** 3 * p * v).assemble(B, T=t)
        step = spsolve(J.tocsr()[free][:, free].tocsc(), R[free])
        u[free] -= step
        if np.abs(step).max() < 1e-11:
            break
    print("RD12 scikit-fem", np.abs(s.T - u).max())
    assert np.abs(s.T - u).max() < 1e-8


def test_rd13_network():
    m = box(2, 2, 2)
    hollow = joined(box(6, 6, 1, 3.0, 3.0, 0.5, origin=(-1.0, -1.0, -0.5)), box(6, 6, 1, 3.0, 3.0, 0.5, origin=(-1.0, -1.0, 1.0)))
    for lo, size in (((-1.0, -1.0), (1.0, 3.0)), ((1.0, -1.0), (1.0, 3.0)), ((0.0, -1.0), (1.0, 1.0)), ((0.0, 1.0), (1.0, 1.0))):
        hollow = joined(hollow, box(round(2 * size[0]), round(2 * size[1]), 2, *size, 1.0, origin=(*lo, 0.0)))
    e = 1e-9
    faces = [hollow.facets_where(lambda x, i=i, v=v: (np.abs(x[:, i] - v) < e) & (x > -e).all(axis=1) & (x < 1 + e).all(axis=1))
             for i in range(3) for v in (0.0, 1.0)]
    assert [len(f) for f in faces] == [4] * 6
    F = np.where(np.eye(6, dtype=bool), 0.0, view_factor_perpendicular_rectangles(1.0, 1.0, 1.0))
    for i in range(6):
        F[i, i ^ 1] = view_factor_parallel_rectangles(1.0, 1.0, 1.0)
    T = np.array([900.0, 300.0, 600.0, 450.0, 700.0, 350.0])
    for eps in (np.ones(6), np.array([0.9, 0.2, 0.5, 0.7, 0.3, 0.8])):
        h = HeatModel(hollow, 1.0).enclosure([(f, v) for f, v in zip(faces, eps, strict=True)])
        room = h.rooms()["enclosure"]
        G = np.array(room["conductors"])
        x = h._shine[0][1]
        t = np.zeros(hollow.n_nodes)
        q = []
        for i in range(6):                                       # every face with its own temperature, also at the edges
            x.emitted = lambda t, T=np.repeat(T, 4): SIGMA * T ** 4
            q.append(-x.into(t, np.arange(4 * i, 4 * i + 4)))
        net = (G[:, :6] * SIGMA * (T[:, None] ** 4 - T ** 4)).sum(axis=1)
        whole = Enclosure(np.ones(6), eps, F)
        lumped = whole.exchange_areas()
        np.fill_diagonal(lumped, 0.0)
        off = np.abs(G[:, :6] - lumped).max() / lumped.max()
        print("RD13", eps[1], np.abs(net - q).max() / np.abs(q).max(), np.abs(np.array(room["view"]) - F).max(), off, abs(sum(q)) / np.abs(q).max())
        assert np.abs(net - q).max() < 1e-10 * np.abs(q).max() and np.abs(np.array(room["view"]) - F).max() < 2e-3
        assert np.abs(G[:, :6] - G[:, :6].T).max() < 1e-12 and not G[:, 6].any() and off < (2e-3 if eps[1] == 1.0 else 0.02)
    assert m.n_cells == 8


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_rd14_calculix(tmp_path):
    from toporlogy.fem.mesh.files import _SIDES
    n, gap, k = 6, 0.5, 30.0
    m = joined(box(n, n, 1, 1.0, 1.0, 0.1, origin=(0.0, 0.0, -0.1)), box(n, n, 1, 1.0, 1.0, 0.1, origin=(0.0, 0.0, gap)))
    low, high = (m.facets_where(lambda x, z=z: np.abs(x[:, 2] - z) < 1e-9) for z in (0.0, gap))
    cold, hot = (m.nodes_where(lambda x, z=z: np.abs(x[:, 2] - z) < 1e-9) for z in (gap + 0.1, -0.1))
    s = HeatModel(m, k).held(hot, 1000.0, "hot").held(cold, 400.0, "cold").enclosure([(low, 0.8), (high, 0.5)], 300.0).solve()
    number = [[frozenset(v) for v in _SIDES["hex"]].index(frozenset(f)) + 1 for f in m.ref.facets]
    shine = "\n".join(f"{c + 1}, R{number[f]}CR, 300., {e}" for F, e in ((low, 0.8), (high, 0.5)) for c, f in F.tolist())
    held = "\n".join(f"{i + 1}, 11, 11, {t}" for N, t in ((hot, 1000.0), (cold, 400.0)) for i in N)
    model = (f"*MATERIAL, NAME=M\n*CONDUCTIVITY\n{k}\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n*PHYSICAL CONSTANTS, ABSOLUTE ZERO=0., "
             f"STEFAN BOLTZMANN={SIGMA}\n*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, 700.")
    step = f"*STEP, INC=100\n*HEAT TRANSFER, STEADY STATE\n1., 1.\n*BOUNDARY\n{held}\n*RADIATE\n{shine}\n*NODE PRINT, NSET=NALL\nNT\n*END STEP"
    there = next(v for t, v in run(deck(tmp_path, m, model=model, step=step)).items() if t.startswith("temperatures"))[:, 1]
    ours, theirs = (np.array([T[np.unique(m.facet_nodes(f))].mean() for f in (low, high)]) for T in (s.T, there))
    print("RD14", ours, theirs, np.abs(s.T - there).max(), s.power)
    assert np.abs(ours - theirs).max() < 0.02 * (1000.0 - ours[0])
    assert ours[0] < 960.0


def analysis(text):
    return read_analysis(yaml.safe_load(text), EXAMPLE.parent)


def test_rd15_analysis_file(tmp_path):
    text = EXAMPLE.read_text(encoding="utf-8")
    out, _, _ = analyse(EXAMPLE, tmp_path, say=lambda s: None)
    h = out.summary["heat"]
    value = lambda s, name: next(next(iter(q["cases"].values()))["value"] for q in s["results"] if q["name"] == name)
    room, foot = h["rooms"]["room"], h["joints"]["foot"]
    power = 2.5e6 * 0.08 * 0.01 * 0.3 * 1e3                                                                # in N mm/s
    left = -(h["heat into the part"]["base.bottom"] + h["heat into the part"]["air"] + h["heat into the part"]["hall"])
    print("RD15", h["hottest"], [value(out.summary, k) for k in ("lid", "shield")], power, left, foot, room)
    assert abs(left / power - 1) < 1e-6 and abs(foot["heat"] / h["heat into the part"]["base.bottom"] - 1) < 1e-6
    assert room["closed"] and room["hidden"] > 0 and np.allclose(np.sum(room["view"], axis=1), 1.0)
    bare = run_analysis(analysis(text.replace("emissivity: 0.1}", "emissivity: 1.0}")))
    lid = [value(s, "lid") for s in (out.summary, bare.summary)]
    print("RD15 lid", lid)
    assert lid[0] < lid[1] - 1.0
    names = {q["name"]: q for q in out.summary["assumptions"]}
    assert {"grey_diffuse_faces", "clear_between_faces", "joint_conducts_evenly"} <= set(names)
    page = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "view of box.inside" in page and "resistance" in page
    metres = (text.replace("length: mm", "length: m").replace("temperature: degC", "temperature: K").replace("size: 8", "size: 0.008").replace("thickness: 300", "thickness: 0.3")
              .replace("20 degC", "293.15 K").replace("25 degC", "298.15 K").replace("100 degC", "373.15 K"))
    for old, new in (("[160, 100]", "[0.16, 0.1]"), ("[4, 4]", "[0.004, 0.004]"), ("[4, 4, 4, 4]", "[0.004, 0.004, 0.004, 0.004]"), ("[156, 96]", "[0.156, 0.096]"), ("[40, 25]", "[0.04, 0.025]"), ("[120, 35]", "[0.12, 0.035]"),
                     ("[20, 70]", "[0.02, 0.07]"), ("[140, 72]", "[0.14, 0.072]"), ("[0, -10]", "[0, -0.01]"), ("[160, 0]", "[0.16, 0]")):
        assert old in metres
        metres = metres.replace(old, new)
    si = run_analysis(analysis(metres)).summary["heat"]
    print("RD15 units", si["hottest"] - 273.15 - h["hottest"])
    assert abs(si["hottest"] - 273.15 - h["hottest"]) < 1e-6


def test_rd16_refusals():
    m, low, high = two_strips(4, 0.4)
    h = HeatModel(m, 1.0)
    with pytest.raises(ModelError, match="do not close a room"):
        h.enclosure([(low, 0.8), (high, 0.5)])
    for eps in (0.0, 1.2):
        with pytest.raises(ModelError, match="emissivity"):
            h.radiation(low, eps, 300.0)
        with pytest.raises(ModelError, match="emissivity"):
            h.enclosure([(low, eps), (high, 0.5)], 300.0)
    with pytest.raises(ModelError, match="below absolute zero"):
        h.radiation(low, 0.5, -5.0)
    with pytest.raises(ModelError, match="no facet twice"):
        h.enclosure([(low, 0.5), (low, 0.5)], 300.0)
    with pytest.raises(ModelError, match="body of revolution"):
        HeatModel(m, 1.0, around=True).enclosure([(low, 0.8), (high, 0.5)], 300.0)
    with pytest.raises(ModelError, match="apart"):
        h.joint(low, high, 100.0)
    text = EXAMPLE.read_text(encoding="utf-8")
    for old, new, says in (("units: {length: mm, force: N, temperature: degC}\n", "", "needs the section units"),
                           ("emissivity: 0.9}", "emissivity: 1.9}", "emissivity"),
                           ("surroundings: 25 degC", "surroundings: -300 degC", "below the absolute zero"),
                           ("h: 3000 W/m^2/K, ", "", "h")):
        assert old in text
        with pytest.raises(ConfigError, match=says):
            analysis(text.replace(old, new, 1))
