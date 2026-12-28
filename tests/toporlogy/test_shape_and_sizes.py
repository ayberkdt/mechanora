"""The outline of a part and the sections of a frame as a design.

Registered in docs/foundations/prereg/FD_O02_shape_and_sizes.md (SZ1 to SZ7, SH1 to SH7)."""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.optimize import brentq, minimize
import torch

from toporlogy.core.drawing import polygon, spline
from toporlogy.fem.elements import D_plane_stress
from toporlogy.fem.frame import Frame, ModelError, Section
from toporlogy.fem.mesh import ElasticProblem, Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.optimization.compose import Displacement
from toporlogy.optimization.contract import _slope, check_responses
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.responses import Compliance
from toporlogy.optimization.shape import (BadShape, ShapeModel, ShapeStress, ShapeVolume, motion_field, pressure_work,
                                          shape_energy, shape_study)
from toporlogy.optimization.sizing import (FAMILIES, Family, FrameFrequency, FrameMass, FrameStress, SizedFrame,
                                           SizedGroup, sizing_study)
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.optimizers.mma import MMA

STEEL = Elastic(210e3, 0.3, rho=7.85e-9, alpha=1.2e-5)


# ================================================================================================ sections of a frame
@pytest.mark.parametrize("name", FAMILIES)
def test_sz1_section_values(name):
    f, rng = FAMILIES[name], np.random.default_rng(1)
    worst = 0.0
    for _ in range(20):
        x = rng.uniform(5.0, 50.0, len(f.sizes))
        if "t" in f.sizes:
            x[-1] = rng.uniform(0.05, 0.45) * x[:-1].min()
        v, corners = f.values(torch.from_numpy(x))
        s = f.section(*x)
        want = np.array([s.A, s.Iz, s.Iy, s.J, s.ky, s.kz])
        worst = max(worst, np.abs(v.numpy() / want - 1).max(), np.abs(corners.numpy() - np.array(s.corners)).max() / x[0])
    print("SZ1", name, worst)
    assert worst < 1e-13


def some_frame(dim, shear, bars=(3,)):
    X = np.array([[0, 0, 0], [400, 0, 0], [800, 100, 0], [800, 100, 500], [0, 0, 500]], float)[:, :dim]
    if dim == 2:
        X[3], X[4] = [800, 600], [0, 500]
    f = Frame(X, [[0, 1], [1, 2], [2, 3], [4, 1]], [Section.rectangle(10, 20)] * 2, [STEEL, Elastic(70e3, 0.33, rho=2.7e-9)],
              section_of=[0, 0, 1, 1], material_of=[0, 1, 0, 0], bars=bars, shear=shear)
    f.fix([0, 4])
    f.force(3, [100.0, -50.0, 30.0][:dim], case="tip")
    f.line_load([0, 1], [0.0, -0.5, 0.2][:dim], [0.0, -0.1, 0.4][:dim], case="wind")
    f.gravity([0.0, -9810.0 * 50, 0.0][:dim], case="own")
    f.temperature([1, 3], 40.0, 0.5 if dim == 2 else [0.5, -0.3], case="heat")
    return f


@pytest.mark.parametrize("dim", [2, 3])
@pytest.mark.parametrize("shear", [True, False])
def test_sz2_change_of_members(dim, shear):
    f = some_frame(dim, shear)
    m = SizedFrame(f, [SizedGroup("a", "rectangle", [0, 1], {"b": (5, 40), "h": (5, 60)}),
                       SizedGroup("b", "box", [2, 3], {"b": (20, 40), "t": (1, 5)}, {"h": 35.0})])
    p = np.array([14.0, 31.0, 27.0, 2.5])
    exact = m.changes(p)

    def all_of(q):
        fr = m.resize(q)
        return np.concatenate([fr.K_local.ravel(), fr.M_local.ravel(),
                               np.stack([fr._member_loads(c) for c in m.cases]).ravel()])
    cut = np.cumsum([f.K_local.size, f.M_local.size])
    worst = 0.0
    for j in range(4):
        h = 0.02 * p[j] * 2.0 ** -np.arange(5)
        e = np.eye(4)[j]
        up, down = (np.stack([all_of(p + s * t * e) for t in h]) for s in (1.0, -1.0))
        now = all_of(p)
        got = np.concatenate([v.ravel() for v in exact[j]])
        fd = np.array([_slope(h, up[:, i], down[:, i]) for i in np.flatnonzero(np.ptp(up, axis=0) > 0)])
        i = np.flatnonzero(np.ptp(up, axis=0) > 0)
        still = np.setdiff1d(np.arange(len(got)), i)
        assert not np.abs(got[still]).max(initial=0.0) > 1e-9 * np.abs(got).max()
        for part in np.split(np.arange(len(got)), cut):
            k = np.isin(i, part)
            worst = max(worst, np.abs(fd[k] - got[i[k]]).max() / max(np.abs(now[part]).max() / p[j], 1e-300))
    print("SZ2", dim, shear, worst)
    assert worst < 1e-7


def test_sz3_every_response():
    f = some_frame(3, True)
    f.mass_at(3, 1e-3)
    m = SizedFrame(f, [SizedGroup("a", "box", [0, 1], {"b": (20, 60), "h": (30, 90), "t": (1.5, 6)}),
                       SizedGroup("b", "tube", [2], {"d": (20, 60), "t": (1, 5)}),
                       SizedGroup("rod", "rod", [3], {"d": (4, 20)})])
    st = sizing_study(m, FrameMass(1e-4), [
        Constraint(Compliance(), 1.0), Constraint(Displacement([6 * 3 + 1, 6 * 2 + 3], case=2), 1.0),
        Constraint(Aggregated(FrameStress(200.0, (0.0, 0.4, 1.0)), "pnorm", 10.0), 1.0),
        Constraint(FrameFrequency(5.0, 4), 1.0)], MMA())
    x = np.array([0.4, 0.6, 0.5, 0.45, 0.6, 0.5])
    found = check_responses(st, x, directions=3, span=2e-2)
    for c in found:
        print("SZ3", c.name, c.value, c.error, c.order, c.label, c.verdict)
        assert c.verdict in ("as described", "wrong derivative") and c.label == "smooth"
        assert c.error < (1e-5 if c.name == "frequency_ratio" else 1e-6)
    # the numbers themselves against the frame's own results
    p = st.interp(torch.from_numpy(x)).numpy()
    s = m.resize(p).solve()
    big = max(np.abs(s.stress(e, [0.0, 0.4 * f.L[e], f.L[e]], c)).max() for e in range(4) for c in m.cases) / 200.0
    with torch.no_grad():
        ctx = st.context(torch.from_numpy(x), True)
        v = FrameStress(200.0, (0.0, 0.4, 1.0))(ctx)
    mass = f.mass().toarray()
    print("SZ3 largest stress", float(v.max()) / big - 1, "mass", found[0].value - 1e-4)
    assert abs(float(v.max()) / big - 1) < 1e-9
    one = np.zeros(f.n)
    one[0::6] = 1.0
    assert abs((one @ mass @ one - 1e-3) / (found[0].value - 1e-4) - 1) < 1e-10


def test_sz4_the_cantilever_of_svanberg():
    """Five hollow squares with a thin wall: weight 4 t x, I = 2/3 t x³. min Σx for Σ c_j/x_j³ <= 1."""
    t, E, F, L = 1.0, 1000.0, 2.0, 1.0

    def values(x):
        A, I = 4.0 * t * x[0], 2.0 / 3.0 * t * x[0] ** 3
        k = torch.full((), 5.0 / 6.0, dtype=torch.float64)
        return torch.stack([A, I, I, 2.0 * I, k, k]), torch.zeros((1, 2), dtype=torch.float64)
    thin = Family(("x",), values, lambda x: Section(4 * t * x, 2 / 3 * t * x ** 3, 2 / 3 * t * x ** 3, 4 / 3 * t * x ** 3))
    f = Frame([[k * L, 0.0] for k in range(6)], [[k, k + 1] for k in range(5)], [Section.rectangle(1, 1)] * 1,
              Elastic(E, 0.0, rho=1.0 / (4 * t)), shear=False).fix(0).force(5, [0.0, -F])
    m = SizedFrame(f, [SizedGroup(f"s{k}", thin, [k], {"x": (1.0, 10.0)}) for k in range(5)])
    limit = F * L ** 3 / (3 * E * 2 / 3 * t)                                         # so that the constraint is Σ c/x³ <= 1
    st = sizing_study(m, FrameMass(), [Constraint(Displacement([3 * 5 + 1], [-1.0]), limit, name="tip")], MMA())
    r = st.run(np.full(5, 5.0 / 9.0), max_iter=200, kkt_tol=1e-6)
    p = st.interp(torch.from_numpy(r.x)).numpy()
    c = np.array([61.0, 37.0, 19.0, 7.0, 1.0])
    want = c ** 0.25 * (c ** 0.25).sum() ** (1 / 3)
    print("SZ4", r.termination, r.iterations, p, want, r.objective * 0.0624, 0.0624 * want.sum())
    assert r.termination == "kkt" and np.abs(p / want - 1).max() < 1e-4 and abs(r.objective / want.sum() - 1) < 1e-4
    assert f"{0.0624 * r.objective:.3f}" == "1.340"


def test_sz5_every_step_at_its_limit():
    n, L, F, b, limit = 4, 100.0, 500.0, 10.0, 200.0
    f = Frame([[k * L, 0.0] for k in range(n + 1)], [[k, k + 1] for k in range(n)], Section.rectangle(1, 1), STEEL)
    f.fix(0).force(n, [0.0, -F])
    m = SizedFrame(f, [SizedGroup(f"s{k}", "rectangle", [k], {"h": (2.0, 60.0)}, {"b": b}) for k in range(n)])
    st = sizing_study(m, FrameMass(), [Constraint(Aggregated(FrameStress(limit, (0.0,), [k]), "max", name=f"m{k}"), 1.0)
                                       for k in range(n)], MMA())
    r = st.run(np.full(n, 0.6), max_iter=300, kkt_tol=1e-6)
    h = st.interp(torch.from_numpy(r.x)).numpy()
    want = np.sqrt(6.0 * F * L * (n - np.arange(n)) / (b * limit))
    print("SZ5", r.termination, r.iterations, h / want - 1)
    assert r.termination == "kkt" and np.abs(h / want - 1).max() < 1e-3


def test_sz6_a_frequency():
    def study():
        f = Frame([[k * 200.0, 0.0] for k in range(7)], [[k, k + 1] for k in range(6)], Section.rectangle(1, 1), STEEL)
        f.fix(0).mass_at(6, 2e-4).force(6, [0.0, 1.0])
        m = SizedFrame(f, [SizedGroup(f"s{k}", "rectangle", [2 * k, 2 * k + 1], {"h": (5.0, 60.0)}, {"b": 20.0})
                           for k in range(3)])
        return sizing_study(m, FrameMass(), [Constraint(FrameFrequency(25.0, 1), 1.0)], MMA())
    st = study()
    r = st.run(np.full(3, 0.6), max_iter=300, kkt_tol=1e-6)
    f = lambda x: st.evaluate(x, gradients=False)                                                          # noqa: E731
    s = minimize(lambda x: 1e4 * f(x).f0, np.full(3, 0.6), method="SLSQP", bounds=[(0, 1)] * 3,
                 options={"ftol": 1e-10, "maxiter": 200}, constraints=[{"type": "ineq", "fun": lambda x: -f(x).g[0]}])
    print("SZ6", r.termination, r.iterations, r.objective, 1e4 * r.objective / s.fun - 1, r.x, s.x, s.success)
    assert r.termination == "kkt" and s.success and abs(1e4 * r.objective / s.fun - 1) < 1e-4


def test_sz7_mistakes():
    f = some_frame(3, True)
    g = SizedGroup("a", "rectangle", [0, 1, 2, 3], {"b": (5, 40), "h": (5, 60)})
    with pytest.raises(ValueError, match="belongs to no group"):
        SizedFrame(f, [SizedGroup("a", "rectangle", [0, 1], g.ranges)])
    with pytest.raises(ValueError, match="belongs to one group"):
        SizedFrame(f, [g, SizedGroup("b", "rod", [3], {"d": (1, 2)})])
    with pytest.raises(ValueError, match="designed or given, once"):
        SizedFrame(f, [SizedGroup("a", "rectangle", [0, 1, 2, 3], {"b": (5, 40)})])
    with pytest.raises(ValueError, match="none of"):
        SizedFrame(f, [SizedGroup("a", "I beam", [0, 1, 2, 3], {"b": (5, 40)})])
    with pytest.raises(ValueError, match="no size is designed"):
        SizedFrame(f, [SizedGroup("a", "rod", [0, 1, 2, 3], {}, {"d": 4.0})])
    with pytest.raises(ModelError, match="sections for a frame with"):
        f.resize([Section.rectangle(1, 1)] * 5)
    st = sizing_study(SizedFrame(some_frame(3, True), [g]), FrameMass(), [Constraint(Compliance(), 1.0)], MMA())
    st.physics.model.frame.hinge(1, 0)
    with pytest.raises(ValueError, match="hinges"), torch.no_grad():
        FrameFrequency(1.0)(st.context(torch.full((2,), 0.5, dtype=torch.float64), False))


# ================================================================================================ shapes
def bent(mesh, by=0.08):
    """Straight sides made curved."""
    P = mesh.points.copy()
    P[:, 0] += by * np.sin(2.0 * P[:, 1] + 0.3)
    P[:, -1] += by * np.cos(1.7 * mesh.points[:, 0])
    return Mesh(P, mesh.cells, mesh.element, node_sets=dict(mesh.node_sets), facet_sets=dict(mesh.facet_sets))


def small(element):
    m = rectangle(3, 2, 1.5, 1.0, element) if element in ("T3", "T6", "Q4", "Q9") else box(2, 2, 2, 1.0, 1.0, 1.0, element)
    return bent(m)


def law(dim):
    if dim == 2:
        return 200.0 * D_plane_stress(0.3)
    E, nu = 200.0, 0.3
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    D = np.diag([2 * mu] * 3 + [mu] * 3).astype(float)
    D[:3, :3] += lam
    return D


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_sh1_the_same_integrals(element):
    m = small(element)
    D, t = law(m.dim), 0.7 if m.dim == 2 else 1.0
    prob = ElasticProblem(m, D, thickness=t)
    rng = np.random.default_rng(0)
    u, v = rng.standard_normal((2, m.n_nodes * m.dim, 2))
    K = prob.pattern.assemble(np.asarray(prob.element_stiffness()))
    X = torch.from_numpy(m.points)
    a = float(shape_energy(m, prob.rule, torch.from_numpy(D), X, torch.from_numpy(u), torch.from_numpy(v), t))
    want = float((v * (K @ u)).sum())
    f = m.facet_sets["right"]
    s = ShapeModel(m, D, [0], {"x": np.zeros_like(m.points)}, 0.0, 1.0, pressure=[[(f, 1.0)]])
    w = pressure_work(m, f, s.pressure[0][0][1], X, torch.from_numpy(u), 2 * m.ref.degree + 1).numpy()
    load = ElasticProblem(m, D).pressure(f, 1.0, 2 * m.ref.degree + 1) @ u
    print("SH1", element, a / want - 1, np.abs(w / load - 1).max())
    assert abs(a / want - 1) < 1e-11 and np.abs(w / load - 1).max() < 1e-11


def moving(element, pressure=True):
    """A part held on the left; its right face, with a pressure on it, and its upper one bulge and move."""
    m = small(element)
    right, top = m.node_sets["right"], m.node_sets["top"]
    y = m.points[:, 1]
    bulge = np.zeros((len(right), m.dim))
    bulge[:, 0] = np.sin(2.0 * y[right]) + 0.4
    up = np.zeros((len(top), m.dim))
    up[:, m.dim - 1] = m.points[top, 0]
    fields = {"bulge": motion_field(m, {"right": bulge}, ["left"]), "lift": motion_field(m, {"top": up}, ["left"]),
              "all": 0.2 * m.points @ np.array([[1.0, 0.3, 0.0], [-0.2, 1.0, 0.1], [0.0, 0.1, 1.0]])[:m.dim, :m.dim]}
    fixed = (m.dim * m.node_sets["left"][:, None] + np.arange(m.dim)).ravel()
    D = law(m.dim)
    load = [[(m.facet_sets["right"], 3.0)], [(m.facet_sets["top"], -1.0)]] if pressure else None
    model = ShapeModel(m, D, fixed, fields, -0.2, 0.2, 0.7 if m.dim == 2 else 1.0, load)
    F = np.zeros((m.n_nodes * m.dim, 2))
    F[m.dim * right[0] + 1, 1] = 2.0
    cells = np.arange(m.n_cells)[1:]
    return shape_study(model, F, Compliance(), [
        Constraint(Displacement([m.dim * right[-1], m.dim * top[1] + 1], [1.0, -0.5], case=1), 1.0),
        Constraint(ShapeVolume(), 1.0), Constraint(ShapeVolume(rho=np.linspace(1, 2, m.n_cells)), 1.0),
        Constraint(Aggregated(ShapeStress(30.0, cells), "pnorm", 8.0, weighted=True), 1.0)], GCMMA())


@pytest.mark.parametrize("element", ["T3", "T6", "Q9", "T10", "H8"])
def test_sh2_derivatives(element):
    for c in check_responses(moving(element), np.array([0.55, 0.4, 0.6]), directions=2, span=5e-2):
        print("SH2", element, c.name, c.value, c.error, c.order, c.label, c.verdict)
        assert c.verdict == "as described" and c.error < 1e-6


def test_sh3_moving_and_enlarging_the_whole():
    m = small("T6")
    fixed = (2 * m.node_sets["left"][:, None] + np.arange(2)).ravel()
    fields = {"x": np.tile([1.0, 0.0], (m.n_nodes, 1)), "y": np.tile([0.0, 1.0], (m.n_nodes, 1)), "size": m.points.copy()}
    F = np.zeros(2 * m.n_nodes)
    F[2 * m.node_sets["right"] + 1] = 1.0
    st = shape_study(ShapeModel(m, law(2), fixed, fields, -0.5, 0.5), F, Compliance(), [Constraint(ShapeVolume(), 1.0)],
                     GCMMA())
    e = st.evaluate(np.full(3, 0.5))
    print("SH3", e.df0 / e.f0, e.dg[0], 2 * e.values["volume"])
    assert np.abs(e.df0).max() < 1e-9 * e.f0
    assert abs(e.dg[0][2] / (2 * e.values["volume"]) - 1) < 1e-10 and np.abs(e.dg[0][:2]).max() < 1e-12


W = 20.0


def plate(hole, nt=12, nr=16):
    """Quarter of a plate of half width W; ``hole(θ)``: (n, 2) places on the edge of the hole. Cells of nine nodes."""
    m = rectangle(nt, nr, 1.0, 1.0, "Q9")
    a, s = 0.5 * np.pi * (1.0 - m.points[:, 0]), m.points[:, 1]
    g = (np.exp(3.6 * s) - 1.0) / (math.exp(3.6) - 1.0)
    c = np.stack([np.cos(a), np.sin(a)], axis=1)
    outer = W * c / np.abs(c).max(axis=1, keepdims=True)
    return Mesh((1.0 - g)[:, None] * hole(a) + g[:, None] * outer, m.cells, "Q9", node_sets=dict(m.node_sets),
                facet_sets=dict(m.facet_sets)), a


def ellipse_of(a, b):
    return lambda t: np.stack([a * np.cos(t), b * np.sin(t)], axis=1)


def pulled(mesh, sx=2.0, sy=1.0):
    prob = ElasticProblem(mesh, law(2))
    P = mesh.points
    top = mesh.facet_sets["top"]
    F = np.zeros(2 * mesh.n_nodes)
    mid = P[mesh.cells[top[:, 0]][:, [2, 3]]].mean(axis=1)
    F += prob.traction(top[mid[:, 0] > mid[:, 1]], [sx, 0.0]) + prob.traction(top[mid[:, 0] < mid[:, 1]], [0.0, sy])
    fixed = np.r_[2 * np.flatnonzero(np.abs(P[:, 0]) < 1e-9), 2 * np.flatnonzero(np.abs(P[:, 1]) < 1e-9) + 1]
    return prob, F, fixed


HOLE: dict = {}


def the_hole(tol=1e-6, terms=6, finer=1):
    key = tol, terms, finer
    if key not in HOLE:
        m, angle = plate(ellipse_of(1.0, 1.0), 12 * finer, 16 * finer)
        inner = m.node_sets["bottom"]
        rays = {0: np.flatnonzero(np.abs(m.points[:, 0]) < 1e-9), 1: np.flatnonzero(np.abs(m.points[:, 1]) < 1e-9)}
        fields = {}
        for k in range(terms):
            r = np.cos(2 * k * angle[inner])[:, None] * np.stack([np.cos(angle[inner]), np.sin(angle[inner])], axis=1)
            fields[f"cos{2 * k}"] = motion_field(m, {"bottom": r}, ["top"], rays)
        _, F, fixed = pulled(m)
        model = ShapeModel(m, law(2), fixed, fields, -0.6, 0.6)
        full = W * W - np.pi / 4
        st = shape_study(model, F, Compliance(), [Constraint(ShapeVolume(), full, 1.0 / (np.pi / 4))], GCMMA())
        r = st.run(np.full(terms, 0.5), max_iter=200, kkt_tol=tol)
        HOLE[key] = {"study": st, "result": r, "mesh": model.mesh(st.interp(torch.from_numpy(r.x)).numpy()),
                     "inner": inner}
    return HOLE[key]


def hoop(mesh, u):
    """Stress along the edge of the hole at the corners of the cells beside it, from the strains of their edges."""
    P, out = mesh.points, []
    for e in np.unique(mesh.facet_sets["bottom"][:, 0]):
        n = mesh.cells[e]
        for xi in (-1.0, 1.0):
            dN = mesh.ref.grad(np.array([[xi, -1.0]]))[0]
            H = np.linalg.solve(P[n].T @ dN, np.eye(2)).T @ dN.T @ u.reshape(-1, 2)[n]
            H = H.T
            s = law(2) @ np.array([H[0, 0], H[1, 1], H[0, 1] + H[1, 0]])
            t = P[n].T @ dN[:, 0]
            t /= np.linalg.norm(t)
            out.append(t @ np.array([[s[0], s[2]], [s[2], s[1]]]) @ t)
    return np.array(out)


@pytest.mark.parametrize("tol,terms,finer,even", [
    pytest.param(1e-6, 6, 1, 0.04, id="SH4", marks=pytest.mark.xfail(strict=True, reason=(
        "missed as registered: the hoop stress is even to 4.07 % (limit 4 %), six cosines are too few; SH4c"))),
    pytest.param(1e-9, 6, 1, 0.015, id="SH4b", marks=pytest.mark.xfail(strict=True, reason=(
        "missed as registered: a smaller residual changes nothing (4.08 %, limit 1.5 %), six cosines are too few; SH4c"))),
    pytest.param(1e-4, 8, 2, 0.015, id="SH4c")])
def test_sh4_the_hole_of_even_stress(tol, terms, finer, even):
    q = the_hole(tol, terms, finer)
    r, m = q["result"], q["mesh"]
    P = m.points[q["inner"]]
    a, b = P[:, 0].max(), P[:, 1].max()
    exact, _ = plate(ellipse_of(math.sqrt(2.0), math.sqrt(0.5)), 12 * finer, 16 * finer)
    prob, F, fixed = pulled(exact)
    U = np.zeros(prob.ndof)
    free = np.setdiff1d(np.arange(prob.ndof), fixed)
    U[free] = prob.factorize(prob.pattern.assemble(np.asarray(prob.element_stiffness())), free).solve(F[free]).ravel()
    s = hoop(m, r.U[:, 0])
    print("SH4", r.termination, r.iterations, a, b, a / b, "start", r.history["f0"][0] / (F @ U) - 1, "end",
          r.objective / (F @ U) - 1, "hoop", s.min(), s.max(), "exact", hoop(exact, U).min(), hoop(exact, U).max(),
          "off the ellipse", np.abs((P[:, 0] / a) ** 2 + (P[:, 1] / b) ** 2 - 1).max())
    assert r.converged and abs(a / b / 2.0 - 1) < 0.03
    assert s.max() / s.min() - 1 < even and abs(s.mean() / 3.0 - 1) < 0.03
    assert r.objective / (F @ U) - 1 < 1e-4


def test_sh7_the_same_outline_meshed_anew():
    q = the_hole()
    P = q["mesh"].points[q["inner"]]
    P = P[np.argsort(np.arctan2(P[:, 1], P[:, 0]))]                                              # from (a, 0) to (0, b)
    P[0, 1] = P[-1, 0] = 0.0
    a, b = P[0, 0], P[-1, 1]
    sides = polygon([(a, 0.0), (W, 0.0), (W, W), (0.0, W), (0.0, b)], ["foot", "right", "top", "side", "cut"])
    edge = spline([tuple(v) for v in P[::-1]], "hole", start=(1.0, 0.0), end=(0.0, -1.0))
    mesh = mesh_outline_of([*sides[:4], *edge], b / 24)
    part = ElasticModel(mesh, Elastic(200.0, 0.3))
    part.fix("foot", "y").fix("side", "x").traction("right", [2.0, 0.0]).traction("top", [0.0, 1.0])
    s = part.solve()
    F = part.loads()[1][:, 0]
    c = float(F @ s.U[:, 0])
    edge_nodes = np.unique(np.concatenate([mesh.cells[e][list(mesh.ref.facets[k])] for e, k in mesh.facet_sets["hole"]]))
    T = recover_stress(s).nodal()[edge_nodes]
    top = np.linalg.eigvalsh(np.stack([T[:, 0], T[:, 2], T[:, 2], T[:, 1]], axis=1).reshape(-1, 2, 2)).max(axis=1)
    print("SH7", mesh.n_cells, c / q["result"].objective - 1, len(edge_nodes), top.min(), top.max())
    assert abs(c / q["result"].objective - 1) < 1e-3 and abs(top.max() / 3.0 - 1) < 0.03


def mesh_outline_of(sides, size):
    from toporlogy.core.drawing import Outline
    return mesh_outline(Outline(sides), lambda X: size + 0.12 * np.maximum(np.linalg.norm(X, axis=1) - 1.5, 0.0), "T6")


# ------------------------------------------------------------------------------------------------ SH5: Lamé
def ring(a, b, moves, pressure, limit, nr=6):
    """Quarter of a ring under inner pressure (plane stress), the thinnest one; ``moves``: which radius is designed."""
    nt = nr
    m = rectangle(nt, nr, 1.0, 1.0, "Q9")
    t, s = 0.5 * np.pi * (1.0 - m.points[:, 0]), m.points[:, 1]
    c = np.stack([np.cos(t), np.sin(t)], axis=1)
    m = Mesh((a + (b - a) * s)[:, None] * c, m.cells, "Q9", node_sets=dict(m.node_sets), facet_sets=dict(m.facet_sets))
    field = (s if moves == "outer" else 1.0 - s)[:, None] * c
    P = m.points
    fixed = np.r_[2 * np.flatnonzero(np.abs(P[:, 0]) < 1e-9), 2 * np.flatnonzero(np.abs(P[:, 1]) < 1e-9) + 1]
    model = ShapeModel(m, law(2), fixed, {"radius": field}, -0.45, 0.45, pressure=[[(m.facet_sets["bottom"], pressure)]])
    inner = np.unique(m.facet_sets["bottom"][:, 0])
    st = shape_study(model, None, ShapeVolume(), [Constraint(Aggregated(ShapeStress(limit, inner), "max"), 1.0)], GCMMA())
    r = st.run(np.array([0.5]), max_iter=100, kkt_tol=1e-6)
    move = float(st.interp(torch.from_numpy(r.x))[0])
    return r, (a, b + move) if moves == "outer" else (a + move, b), nr


def off_lame(moves, nr, p=100.0, limit=250.0):
    """Relative difference between the designed radius and that of Lamé's formula at the same points."""
    r, (a, b), _ = ring(1.0, 1.6, moves, p, limit, nr)

    def mises(a, b):
        """Largest von Mises stress at the first points of the cells beside the bore."""
        at = a + (b - a) * 0.5 * (1.0 - math.sqrt(0.6)) / nr
        k = p * a * a / (b * b - a * a)
        sr, st = k * (1 - (b / at) ** 2), k * (1 + (b / at) ** 2)
        return math.sqrt(sr * sr - sr * st + st * st)
    want = brentq(lambda v: mises(1.0, v) - limit, 1.05, 3.0) if moves == "outer" else brentq(
        lambda v: mises(v, 1.6) - limit, 0.4, 1.55)
    got = b if moves == "outer" else a
    print("SH5", moves, nr, r.termination, r.iterations, got, want, got / want - 1, mises(a, b) / limit - 1)
    assert r.termination == "kkt"
    return abs(got / want - 1)


@pytest.mark.parametrize("moves,nr,tol", [
    pytest.param("outer", 6, 1e-3, id="SH5-outer"),
    pytest.param("inner", 6, 1e-3, id="SH5-inner", marks=pytest.mark.xfail(strict=True, reason=(
        "missed as registered: 1.0005e-3 (limit 1e-3), the error of six cells across the wall; SH5c"))),
    *(pytest.param(q, 12, 1e-4, id=f"SH5b-{q}", marks=pytest.mark.xfail(strict=True, reason=(
        "missed as registered: 3.2e-4 with twelve cells (limit 1e-4), the error of the mesh; SH5c")))
      for q in ("outer", "inner"))])
def test_sh5_lame(moves, nr, tol):
    assert off_lame(moves, nr) < tol


@pytest.mark.parametrize("moves", ["outer", "inner"])
def test_sh5c_the_miss_is_that_of_the_mesh(moves):
    off = np.array([off_lame(moves, n) for n in (6, 12, 24)])
    print("SH5c", moves, off, np.log2(off[:-1] / off[1:]))
    assert np.all(np.log2(off[:-1] / off[1:]) > 1.5) and off[-1] < 1.5e-4


def test_sh6_folded_cells():
    m = perturb(rectangle(6, 3, 2.0, 1.0, "T6"), 0.05, seed=1)
    top = m.node_sets["top"]
    field = np.zeros_like(m.points)
    field[top, 1] = -1.0                                                          # the edge alone: its cells fold soon
    fixed = (2 * m.node_sets["left"][:, None] + np.arange(2)).ravel()
    F = np.zeros(2 * m.n_nodes)
    F[2 * m.node_sets["right"]] = 1.0
    model = ShapeModel(m, law(2), fixed, {"press": field}, 0.0, 0.9)
    with pytest.raises(BadShape, match="mean ratio"):
        model.mesh([0.8])
    st = shape_study(model, F, ShapeVolume(), [Constraint(Compliance(), 1e9)], GCMMA())
    r = st.run(np.array([0.05]), max_iter=30, tol=1e-3)
    p = st.interp(torch.from_numpy(r.x)).numpy()
    print("SH6", p, st.n_unsolved, r.termination, float(model.quality(p).mean_ratio_min.min()))
    assert st.n_unsolved > 0 and float(model.quality(p).mean_ratio_min.min()) >= model.least_quality
    with pytest.raises(ValueError, match="lower < upper"):
        ShapeModel(m, law(2), fixed, {"press": field}, 0.5, 0.5)
    with pytest.raises(ValueError, match="no load was given"):
        shape_study(model, None, ShapeVolume(), [Constraint(Compliance(), 1.0)], GCMMA())
