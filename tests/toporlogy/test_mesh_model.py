"""GA4: supports, connections and loads on general meshes (docs/foundations/prereg/GA4_boundary_conditions.md)."""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from scipy.spatial import cKDTree

from _calculix import CCX, deck, run
from toporlogy.core.drawing import Outline, circle, path, polygon
from toporlogy.core.tensor import rotation_from_rotvec
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh import Dirichlet, box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError, cut_open, interface_facets
from toporlogy.fem.mesh.mortar import clip_convex
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.problem import rigid_modes
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.fem.mesh.sections import linearized
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined, revolve

STEEL = Elastic(E=200.0, nu=0.3, rho=7.8, alpha=1.2e-3)
BALANCED = 1e-10


def unmoved(mesh, u):
    """``u`` without its rigid motion: the supports below differ from the exact solutions by one."""
    R = rigid_modes(mesh.points, mesh.dim)
    return u - (R @ np.linalg.lstsq(R, u.ravel(), rcond=None)[0]).reshape(u.shape)


def solved(model, method="auto"):
    r = model.solve(method)
    for name in r.names:
        b = r.balance(name)
        assert b["force error"] < BALANCED and b["moment error"] < BALANCED, (name, b)
    return r


def bar(element, n=(4, 2, 2)):
    L = (4.0, 1.0, 0.6)
    if element in ("T6", "Q9", "T3", "Q4"):
        return rectangle(n[0], n[1], L[0], L[1], element, origin=(0.0, -0.5))
    return box(*n, *L, element, origin=(0.0, -0.5, -0.3))


def free_end(m):
    """Holds the plane x = 0 so that the exact beam solutions fit: u_x = 0 there, one node held across, no turning."""
    X = m.mesh.points
    m.fix("left", "x")
    mid = int(np.argmin(np.linalg.norm(X, axis=1)))
    m.fix(np.array([mid]), "xyz"[1:m.dim])
    if m.dim == 3:
        up = int(np.argmin(np.linalg.norm(X - [0, 0.5, 0], axis=1)))
        m.fix(np.array([up]), "z")
    return m


@pytest.mark.parametrize("element", ["T6", "Q9", "T10", "H8"])
def test_bc1_tension_and_bending(element):
    mesh = bar(element, (4, 2, 2) if element != "H8" else (5, 3, 2))
    m = free_end(ElasticModel(mesh, STEEL))
    dim, b, h = mesh.dim, 1.0, 1.0 if mesh.dim == 2 else 0.6
    A = b * h
    F = np.eye(dim)[0] * 3.0
    m.force("right", F, case="tension")
    if element != "H8":
        M = np.array([0.5]) if dim == 2 else np.array([0.0, 0.0, 0.5])
        m.force("right", moment=M, case="bending")
        if dim == 3:
            m.force("right", moment=[0.0, 0.4, 0.0], case="flat")
    r = solved(m)
    X, nu, E = mesh.points, 0.3, 200.0
    s = 3.0 / A
    want = -nu * s / E * X
    want[:, 0] = s / E * X[:, 0]
    assert np.abs(unmoved(mesh, r.displacement("tension") - want)).max() < 1e-9 * np.abs(want).max()
    assert np.abs(r.stress("tension")[..., 0] - s).max() < 1e-9 * s
    if element == "H8":
        return
    k = 0.5 / (E * h * b ** 3 / 12.0)                                                  # curvature, u_x = −k x y
    x, y = X[:, 0], X[:, 1]
    z = X[:, 2] if dim == 3 else 0.0 * x
    want = np.stack([-k * x * y, k / 2 * (x ** 2 + nu * (y ** 2 - z ** 2))] + ([k * nu * y * z] if dim == 3 else []), axis=1)
    assert np.abs(unmoved(mesh, r.displacement("bending") - want)).max() < 1e-9 * np.abs(want).max()
    if dim == 3:
        k = 0.4 / (E * b * h ** 3 / 12.0)                                              # about y: u_x = k x z
        want = np.stack([k * x * z, -k * nu * y * z, -k / 2 * (x ** 2 + nu * (z ** 2 - y ** 2))], axis=1)
        got = r.displacement("flat")
        assert np.abs(unmoved(mesh, got - want)).max() < 1e-9 * np.abs(want).max()


def test_bc1_torque_on_a_round_shaft():
    p = mesh_outline(Outline(circle((0, 0), 1.0, "rim")), 0.5, "T6", arc=22.5)
    mesh = extrude(p, 3.0, 4)
    r = solved(ElasticModel(mesh, STEEL).fix("lower").force("upper", moment=[0, 0, 2.0]))
    theta = 2.0 * 3.0 / (200.0 / 2.6 * np.pi / 2)
    top = mesh.node_sets["upper"]
    X, U = mesh.points[top], r.displacement()[top]
    turn = (X[:, 0] * U[:, 1] - X[:, 1] * U[:, 0]).sum() / (X[:, :2] ** 2).sum()
    assert turn == pytest.approx(theta, rel=5e-3)


def turned(mesh, R, t):
    return replace(mesh, points=mesh.points @ R.T + t, facet_sets=dict(mesh.facet_sets), node_sets=dict(mesh.node_sets))


def test_bc2_oblique_rollers():
    mesh = perturb(box(3, 3, 3, 1.0, 1.2, 0.8, "T10"), 0.05, seed=1)
    R = rotation_from_rotvec([0.4, -0.7, 0.3])
    t = np.array([3.0, -1.0, 2.0])
    out = []
    for m in (mesh, turned(mesh, R, t)):
        model = ElasticModel(m, STEEL).roller("left").roller("bottom").roller("back").pressure("right", -2.0)
        model.pressure("top", lambda x, m=m: 1.0 + 0.0 * x[:, 0], case="other")
        out.append(solved(model))
    for case in ("load", "other"):
        a, b = out[0].displacement(case), out[1].displacement(case)
        assert np.abs(b - a @ R.T).max() < 1e-10 * np.abs(a).max()
        fa, fb = out[0].reaction("left", case)[0], out[1].reaction("left", case)[0]
        assert np.allclose(fb, R @ fa, atol=1e-10)
    # a sector of a thick ring between two guides that meet at 40 degrees, against the exact ring
    c, s = np.cos(np.radians(40)), np.sin(np.radians(40))
    o = Outline(path((1.0, 0.0), {"to": (2.0, 0.0), "name": "low"}, {"to": (2 * c, 2 * s), "centre": (0, 0), "name": "outer"},
                     {"to": (c, s), "name": "high"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "inner"}))
    mesh = mesh_outline(o, 0.15, "T6", arc=6.0)
    r = solved(ElasticModel(mesh, STEEL, plane="strain").roller("low").roller("high").pressure("inner", 1.0))
    X = mesh.points[mesh.node_sets["outer"]]
    ur = (r.displacement()[mesh.node_sets["outer"]] * X).sum(axis=1) / 2.0
    exact = (1.3 / 200.0) * (0.4 * 2.0 + 4.0 / 2.0) / 3.0
    assert np.abs(ur / exact - 1.0).max() < 1e-4
    held = r.reaction("low")[0]                                                       # hoop force of half a thick ring: p a
    assert held[1] == pytest.approx(-1.0, rel=1e-4) and abs(held[0]) < 1e-10


def test_bc3_elastic_foundation():
    mesh = perturb(box(3, 2, 2, 1.0, 1.0, 0.5, "T10"), 0.04, seed=2)
    R = rotation_from_rotvec([0.2, 0.5, -0.4])
    for Q in (np.eye(3), R):
        m = ElasticModel(turned(mesh, Q, 0.0), Elastic(E=1.0, nu=0.0)).springs("back", normal=50.0, tangential=20.0)
        m.traction("front", Q @ [0, 0, -3.0], case="down").traction("back", Q @ [1.5, 0, 0], case="along")
        r = solved(m)
        back = mesh.node_sets["back"]
        assert np.allclose(r.displacement("down")[back] @ Q, [0, 0, -3.0 / 50.0], atol=1e-10)
        assert np.allclose(r.displacement("along") @ Q, [1.5 / 20.0, 0, 0], atol=1e-10)
        assert np.allclose(r.reaction("springs", "down")[0], Q @ [0, 0, 3.0], atol=1e-9)


@pytest.mark.parametrize("element", ["T6", "T10"])
def test_bc4_reference_points(element):
    mesh = bar(element)
    dim = mesh.dim
    F = np.array([0.3, -0.7, 0.2])[:dim]
    M = np.array([0.4]) if dim == 2 else np.array([0.1, -0.2, 0.4])
    at = np.array([5.0, 0.8, -0.4])[:dim]
    m = ElasticModel(mesh, STEEL).fix("left").remote("p", "right", at=at).load_remote("p", F, M)
    r = solved(m)
    q = r.remote("p")
    n = mesh.node_sets["right"]
    arm = mesh.points[n] - at
    turn = np.stack([-arm[:, 1], arm[:, 0]], axis=1) * q[2] if dim == 2 else np.cross(np.broadcast_to(q[3:], arm.shape), arm)
    assert np.abs(r.displacement()[n] - q[:dim] - turn).max() < 1e-11 * np.abs(q).max()
    assert q @ np.concatenate([F, M]) == pytest.approx(2 * r.energy(), rel=1e-10)
    soft = ElasticModel(mesh, STEEL).fix("left").remote("p", "right", at=at, rigid=False).load_remote("p", F, M)
    same = ElasticModel(mesh, STEEL).fix("left").force("right", F, M, about=at)
    a, b = solved(soft), solved(same)
    assert np.abs(a.displacement() - b.displacement()).max() < 1e-10 * np.abs(b.displacement()).max()
    assert a.remote("p") @ np.concatenate([F, M]) == pytest.approx(2 * a.energy(), rel=1e-10)
    assert a.energy() > r.energy()                                                    # the free face is softer
    held = ElasticModel(mesh, STEEL).force("left", F, about=np.zeros(dim)).remote("p", "right", at=at, rigid=False)
    r = solved(held.fix_remote("p"))
    f, mom = r.reaction("fix p", about=at)
    assert np.allclose(f, -F, atol=1e-10) and np.abs(r.remote("p")).max() < 1e-12
    spring = ElasticModel(mesh, STEEL).remote("p", "left").load_remote("p", F)
    spring.fix_remote("p", ["ux"]).spring_remote("p", {"uy": 7.0, "rz": 3.0, **({"uz": 5.0, "rx": 1.0, "ry": 1.0} if dim == 3 else {})})
    assert solved(spring).remote("p")[1] == pytest.approx(F[1] / 7.0, rel=1e-9)


def two_blocks(element, n1, n2):
    a = box(*n1, 1.0, 1.0, 1.0, element)
    b = box(*n2, 1.0, 1.0, 1.0, element, origin=(1.0, 0.0, 0.0))
    for m, side in ((a, "a"), (b, "b")):
        for sets in (m.facet_sets, m.node_sets):
            for k in list(sets):
                sets[f"{side}_{k}"] = sets.pop(k)
    b.points[:, 0] += 1e-3                                                               # nodes of the two do not merge
    m = joined(a, b, tol=1e-9)
    m.points[a.n_nodes:, 0] -= 1e-3
    return m


@pytest.mark.parametrize("element", ["T4", "T10", "H8"])
def test_bc5_tie(element):
    """A constant stress passes: tension across the tie, and shear along it."""
    def bar_of_two(k, method):
        mesh = two_blocks(element, (2 * k, 2 * k, 2 * k), (3 * k, 3 * k, 3 * k))
        m = ElasticModel(mesh, STEEL).tie("b_left", "a_right", method=method).roller("a_left").roller("a_bottom")
        m.roller("a_back").roller("b_bottom").roller("b_back").force("b_right", [2.0, 0, 0])
        return mesh, solved(m)
    mesh, r = bar_of_two(1, "mortar")
    assert np.abs(r.stress() - np.array([2.0, 0, 0, 0, 0, 0])).max() < 1e-9
    assert np.abs(r.displacement() - mesh.points * np.array([1.0, -0.3, -0.3]) * 0.01).max() < 1e-11
    worst = [np.abs(bar_of_two(k, "nodes")[1].stress()[..., 0] - 2.0).max() / 2.0 for k in (1, 2)]
    assert min(worst) > 0.02, worst                                              # the simple tie does not get better
    G = np.array([[1.0, 2.0, 0.5], [0.3, -1.0, 0.7], [0.2, 0.4, 0.6]]) * 1e-3
    b = np.unique(mesh.facet_nodes(mesh.boundary_facets()))
    b = b[(np.abs(mesh.points[b, 0]) < 1e-9) | (np.abs(mesh.points[b, 0] - 2.0) < 1e-9)]
    S = np.asarray(STEEL.matrix(3, "stress")) @ np.array([G[0, 0], G[1, 1], G[2, 2], G[1, 2] + G[2, 1], G[0, 2] + G[2, 0],
                                                          G[0, 1] + G[1, 0]])
    s = np.array([[S[0], S[5], S[4]], [S[5], S[1], S[3]], [S[4], S[3], S[2]]])
    m = ElasticModel(mesh, STEEL).tie("b_left", "a_right").fix(b, value=lambda x: x @ G.T)
    for side in "ab":
        for name, n in (("bottom", [0, -1, 0]), ("top", [0, 1, 0]), ("back", [0, 0, -1]), ("front", [0, 0, 1])):
            m.traction(f"{side}_{name}", s @ np.array(n, float))
    r = solved(m)
    assert np.abs(r.displacement() - mesh.points @ G.T).max() < 1e-11 and np.abs(r.stress() - S).max() < 1e-9


@pytest.mark.parametrize("element", ["Q4", "Q9", "T3", "T6"])
def test_bc5_tie_in_the_plane_and_part_of_a_face(element):
    a = rectangle(3, 2, 1.0, 1.0, element)
    b = rectangle(4, 5, 1.0, 0.6, element, origin=(1.0, 0.2))
    b.facet_sets = {f"b_{k}": v for k, v in b.facet_sets.items()}
    b.node_sets = {f"b_{k}": v for k, v in b.node_sets.items()}
    b.points[:, 0] += 1e-3
    mesh = joined(a, b, tol=1e-9)
    mesh.points[a.n_nodes:, 0] -= 1e-3
    for slave, master in (("right", "b_left"), ("b_left", "right")):
        m = ElasticModel(mesh, STEEL).tie(slave, master).fix("left").force("b_right", [0.0, 1.0]).force("b_right", [1.0, 0], case="x")
        r = solved(m)
        assert np.allclose(r.reaction("left")[0], [0, -1.0], atol=1e-10)
        jump = r.displacement()[mesh.node_sets["b_left"], 1].mean() - r.displacement()[
            np.flatnonzero((np.abs(mesh.points[:, 0] - 1.0) < 1e-9) & (np.abs(mesh.points[:, 1] - 0.5) < 0.31))[: a.n_nodes], 1].mean()
        assert abs(jump) < 0.05 * np.abs(r.displacement()[:, 1]).max()
    fine = rectangle(2, 10, 1.0, 1.0, element)
    fine.facet_sets["middle"] = fine.facets_where(lambda x: (x[:, 0] < 1e-9) & (np.abs(x[:, 1] - 0.5) < 0.21))
    m = ElasticModel(joined(fine, turned(rectangle(2, 4, 1.0, 0.4, element), np.eye(2), np.array([-1.0 - 1e-6, 0.3])), tol=1e-9), STEEL)
    m.tie(lambda x: np.abs(x[:, 0]) < 1e-9, lambda x: np.abs(x[:, 0] + 1e-6) < 1e-9)
    assert any("do not lie on the master" in n for n in m.notes)


def test_clipping():
    rng = np.random.default_rng(3)
    from scipy.spatial import ConvexHull, HalfspaceIntersection
    P, Q = rng.normal(size=(300, 3, 2)), rng.normal(size=(300, 4, 2)) * 0.3
    P = np.where((np.cross(np.pad(P[:, 1] - P[:, 0], ((0, 0), (0, 1))), np.pad(P[:, 2] - P[:, 0], ((0, 0), (0, 1))))[:, 2] < 0)[
        :, None, None], P[:, ::-1], P)
    w = np.sort(rng.uniform(0, 2 * np.pi, (300, 4)), axis=1)
    Q = np.stack([np.cos(w), np.sin(w)], axis=2) * 0.8                                  # convex, counter-clockwise
    R, n = clip_convex(P, Q)
    for i in range(300):
        half = np.vstack([np.column_stack([ConvexHull(p).equations]) for p in (P[i], Q[i])])
        got = 0.0 if n[i] < 3 else abs(sum(np.cross(np.append(R[i, k], 0), np.append(R[i, (k + 1) % n[i]], 0))[2] for k in range(n[i]))) / 2
        from scipy.optimize import linprog
        lp = linprog([0, 0, -1], A_ub=np.column_stack([half[:, :2], np.ones(len(half))]), b_ub=-half[:, 2], bounds=[(None, None)] * 2 + [(0, None)])
        if lp.status != 0 or lp.x[2] < 1e-9:
            assert got < 1e-9
        else:
            assert got == pytest.approx(ConvexHull(HalfspaceIntersection(half, lp.x[:2]).intersections).volume, rel=1e-9, abs=1e-12)


def ring(element, fit=True):
    c, s = np.cos(np.radians(45)), np.sin(np.radians(45))
    a = np.radians(22.5)
    o = Outline(path((1.0, 0.0), {"to": (2.0, 0.0), "name": "low"}, {"to": (2 * c, 2 * s), "centre": (0, 0), "name": "outer"},
                     {"to": (c, s), "name": "high"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "inner"}))
    o.hole(circle((1.5 * np.cos(a), 1.5 * np.sin(a)), 0.2, "hole"))
    return mesh_outline(o, 0.12, element, near=None if fit else {"low": 0.05})


def test_bc6_a_sector_of_a_ring():
    sector = ring("T6")
    full = sector
    for k in range(1, 8):
        w = np.radians(45.0 * k)
        R = np.array([[np.cos(w), -np.sin(w)], [np.sin(w), np.cos(w)]])
        full = joined(full, turned(sector, R, 0.0), tol=1e-9)
    assert full.n_nodes == 8 * (sector.n_nodes - len(sector.node_sets["low"]))
    spin = 3.0
    part = ElasticModel(sector, STEEL).cyclic("low", "high", 45.0).spin(spin)
    part.fix(np.array([sector.node_sets["low"][0]]), "y")                                 # against turning as a whole
    a = part.solve().displacement()
    whole = ElasticModel(full, STEEL).spin(spin).fix("inner", "x", 0.0)
    whole = ElasticModel(full, STEEL).spin(spin)
    hold = sector.node_sets["low"][0]
    far = int(np.argmin(np.linalg.norm(full.points - np.array([-full.points[hold, 1], full.points[hold, 0]]), axis=1)))
    b = solved(whole.fix(np.array([hold]), "y").fix(np.array([far]), "x").fix(
        np.array([int(np.argmin(np.linalg.norm(full.points + full.points[hold], axis=1)))]), "y")).displacement()
    assert np.abs(a - b[:sector.n_nodes]).max() < 1e-9 * np.abs(a).max()
    loose = ring("T6", fit=False)
    c = ElasticModel(loose, STEEL).cyclic("low", "high", 45.0).spin(spin).fix(np.array([loose.node_sets["low"][0]]), "y")
    c = c.solve().displacement()
    ur = [np.linalg.norm(m.points[m.node_sets["outer"]] + u[m.node_sets["outer"]], axis=1).mean() - 2.0
          for m, u in ((sector, a), (loose, c))]
    assert ur[1] == pytest.approx(ur[0], rel=0.01)


def test_bc7_bolt():
    p = mesh_outline(Outline(circle((0, 0), 0.5, "rim")), 0.3, "T6", arc=30.0)
    rod = extrude(p, [SweepLayer(1.0, 2), SweepLayer(2.0, 3)])
    rod = replace(rod, regions={"low": 1, "high": 2}, cell_tags=np.where(rod.cell_centroids()[:, 2] < 1.0, 1, 2))
    mesh = cut_open(rod, interface_facets(rod, "low", "high"), "bolt")
    assert mesh.n_nodes == rod.n_nodes + len(mesh.node_sets["bolt_a"])
    A = ElasticModel(rod, STEEL).problem.facet_geometry(rod.facet_sets["lower"])[0].dS.sum()

    def held():
        m = ElasticModel(mesh, STEEL).fix("lower", "z").fix("upper", "z")
        c = int(np.argmin(np.linalg.norm(mesh.points, axis=1)))
        e = int(np.argmin(np.linalg.norm(mesh.points - [0.5, 0, 0], axis=1)))
        return m.fix(np.array([c]), "xy").fix(np.array([e]), "y")
    r = solved(held().pretension("bolt", force=7.0))
    delta, force = r.remote("bolt")
    assert force == pytest.approx(7.0, rel=1e-10) and delta == pytest.approx(7.0 * 3.0 / (200.0 * A), rel=1e-10)
    assert np.abs(r.stress()[..., 2] - 7.0 / A).max() < 1e-9
    r = solved(held().pretension("bolt", shortening=0.01))
    delta, force = r.remote("bolt")
    assert delta == pytest.approx(0.01, rel=1e-12) and force == pytest.approx(200.0 * A * 0.01 / 3.0, rel=1e-10)
    with pytest.raises(ModelError, match="does not separate"):
        z = rod.cell_centroids()[:, 2]
        f = interface_facets(rod, "low", "high")
        cut_open(rod, f[:len(f) // 2], "half")
        del z
    with pytest.raises(ModelError, match="facets inside"):
        cut_open(rod, rod.facet_sets["lower"], "end")


def test_bc8_loads():
    o = Outline(polygon([(0, 0), (4, 0), (4, 2), (0, 2)], ["bottom", "right", "top", "left"])).hole(circle((2.5, 1.0), 0.5, "bore"))
    mesh = extrude(mesh_outline(o, 0.4, "T6"), 0.7, 2)
    m = ElasticModel(mesh, STEEL).fix("left")
    vol = float(m.problem.geom.dV.sum())
    m.bearing("bore", [3.0, 1.0, 0.0], case="pin").hydrostatic("top", 2.0, 9.0, 5.0, up=[0, 1, 0], case="water")
    m.gravity([0, 0, -9.81], case="weight").spin(2.0, [0, 1, 0], case="spin")
    r = solved(m)
    assert np.allclose(r.reaction("left", "pin")[0], [-3.0, -1.0, 0.0], atol=2e-3)
    water = 2.0 * 9.0 * (5.0 - 2.0) * 4.0 * 0.7
    assert np.allclose(r.reaction("left", "water")[0], [0, water, 0], atol=1e-9)
    assert np.allclose(r.reaction("left", "weight")[0], [0, 0, 9.81 * 7.8 * vol], atol=1e-8)
    X = m.problem.geom.x.reshape(-1, 3)
    c = (X * m.problem.geom.dV.reshape(-1, 1)).sum(axis=0) / vol
    assert np.allclose(r.reaction("left", "spin")[0], -4.0 * 7.8 * vol * c * [1, 0, 1], rtol=1e-6, atol=1e-6)
    free = ElasticModel(mesh, STEEL).temperature(50.0)
    k = [int(np.argmin(np.linalg.norm(mesh.points - p, axis=1))) for p in ([0, 0, 0], [4, 0, 0], [0, 2, 0])]
    free.fix(np.array(k[:1])).fix(np.array(k[1:2]), "yz").fix(np.array(k[2:]), "z")
    r = solved(free)
    assert np.abs(r.stress()).max() < 1e-9 and np.allclose(r.displacement(), 1.2e-3 * 50.0 * mesh.points, atol=1e-10)
    assert abs(r.energy()) < 1e-9
    held = ElasticModel(box(4, 2, 2, 4.0, 1.0, 1.0, "H8"), STEEL).roller("left").roller("right").roller("bottom").roller("back")
    r = solved(held.temperature(lambda x: 50.0 + 0.0 * x[:, 0]))
    assert np.allclose(r.stress()[..., 0], -200.0 * 1.2e-3 * 50.0, rtol=1e-10) and np.abs(r.stress()[..., 1:]).max() < 1e-9
    assert r.energy() == pytest.approx(0.5 * 200.0 * 0.06 ** 2 * 4.0, rel=1e-10)
    flat = ElasticModel(rectangle(3, 3, element="Q4"), STEEL, plane="strain").roller("left").roller("bottom").temperature(10.0)
    r = solved(flat)                                                                 # plane strain: (1 + nu) alpha
    assert np.allclose(r.displacement(), 1.3 * 1.2e-2 * flat.mesh.points, atol=1e-12) and np.abs(r.stress()).max() < 1e-10


def test_bc8_heated_in_plane_strain():
    """Across its plane a part in plane strain cannot grow: σ_zz = ν (σ_xx + σ_yy) − E α ΔT. Before 26 December 2026 the second
    term was missing in the von Mises stress: 0 instead of E α ΔT for a part that is free in the plane."""
    E, nu, a, T = 200.0, 0.3, 1.2e-3, 50.0
    hot, mesh = E * a * T, rectangle(3, 3, 2.0, 1.0, "T6")
    ends = [np.array([int(np.argmin(np.linalg.norm(mesh.points - x, axis=1)))]) for x in ([0, 0], [2, 0])]
    free = solved(ElasticModel(mesh, STEEL, plane="strain").fix(ends[0]).fix(ends[1], "y").temperature(T))
    held = solved(ElasticModel(rectangle(3, 3, 2.0, 1.0, "Q9"), STEEL, plane="strain").roller("left").roller("right").roller("bottom").roller("top")
                  .temperature(T))
    for r, inside, across, mises, energy in ((free, 0.0, -hot, hot, 0.5 * hot * a * T * 2.0),
                                             (held, -hot / (1 - 2 * nu), -hot / (1 - 2 * nu), 0.0, 1.5 * hot / (1 - 2 * nu) * a * T * 2.0)):
        s, smooth = r.full_stress(), recover_stress(r)
        assert s.shape[-1] == 4 and r.stress().shape[-1] == 3
        assert np.allclose(s, [inside, inside, across, 0.0], atol=1e-10 * hot) and np.allclose(smooth.full, [inside, inside, across, 0.0], atol=1e-10 * hot)
        assert smooth.von_mises() == pytest.approx(np.full(smooth.cells.shape[:2], mises), abs=1e-9 * hot)
        assert r.energy() == pytest.approx(energy, rel=1e-10)
        assert linearized(r, [1.0, 0.0], [1.0, 1.0]).membrane[2, 2] == pytest.approx(across, rel=1e-10)
    # a slab between two planes, one cell thick, is the same calculation in space
    flat, slab = rectangle(6, 3, 6.0, 2.0, "Q4"), box(6, 3, 1, 6.0, 2.0, 0.5, "H8")
    x = lambda X: 10.0 + 7.0 * X[:, 0] ** 2 * (1.0 + X[:, 1])                                                                       # noqa: E731
    p = solved(ElasticModel(flat, STEEL, plane="strain", thickness=0.5).fix("left").pressure("top", 0.3).temperature(x))
    q = solved(ElasticModel(slab, STEEL).fix("left").pressure("top", 0.3).temperature(x).roller("front").roller("back"))
    near = cKDTree(slab.cell_centroids()[:, :2]).query(flat.cell_centroids())[1]
    s, t = p.full_stress(degree=1)[:, 0], q.stress(degree=1)[near, 0][:, [0, 1, 2, 5]]
    assert np.abs(s - t).max() < 1e-10 * np.abs(t).max() and p.energy() == pytest.approx(q.energy(), rel=1e-10)


def test_bc8_thermostat_strip():
    """Two strips of equal thickness: curvature 24 Δα ΔT / (h (12 + (1 + n)² … )) of Timoshenko [timoshenko_1925], here with n = E1/E2."""
    L, h = 20.0, 1.0
    mesh = rectangle(40, 4, L, h, "Q9")
    mesh = replace(mesh, regions={"low": 1, "high": 2}, cell_tags=np.where(mesh.cell_centroids()[:, 1] < 0.5, 1, 2))
    low, high = Elastic(E=100.0, nu=0.3, alpha=2e-3), Elastic(E=200.0, nu=0.3, alpha=1e-3)
    m = ElasticModel(mesh, {"low": low, "high": high}).fix("left", "x").temperature(1.0)
    r = solved(m.fix(np.array([int(np.argmin(np.linalg.norm(mesh.points, axis=1)))]), "y"))
    n = 100.0 / 200.0                                                                 # E of the hotter over the other
    curvature = 6 * 1e-3 * 4 / (h * (12.0 + (1 + n) * (1 + 1 / n)))
    top = np.flatnonzero(np.abs(mesh.points[:, 1]) < 1e-12)
    top = top[np.argsort(mesh.points[top, 0])]
    x, v = mesh.points[top, 0], r.displacement()[top, 1]
    mid = (x > 0.2 * L) & (x < 0.8 * L)
    assert abs(2 * np.polyfit(x[mid], v[mid], 2)[0]) == pytest.approx(curvature, rel=0.01)


def test_bc9_reactions():
    mesh = rectangle(24, 4, 6.0, 1.0, "Q9")
    X = mesh.points
    at = {n: np.array([int(np.argmin(np.linalg.norm(X - p, axis=1)))]) for n, p in (("a", [0, 0]), ("b", [4, 0]), ("tip", [6, 1]))}
    mesh.node_sets.update(at)
    m = ElasticModel(mesh, STEEL).fix("a").fix("b", "y").force("tip", [0, -2.0]).force("tip", [1.0, 0.0], case="pull")
    r = solved(m)
    assert np.allclose(r.reaction("a")[0], [0, -1.0], atol=1e-10) and np.allclose(r.reaction("b")[0], [0, 3.0], atol=1e-10)
    assert np.allclose(r.reaction("a", "pull")[0], [-1.0, -0.25], atol=1e-10)
    m = ElasticModel(mesh, STEEL).fix("left").fix("bottom", "y", value=0.0).pressure("top", 1.0)
    r = solved(m)                                                                      # corner node in two supports
    total = r.reaction()[0]
    assert np.allclose(total, [0, 6.0], atol=1e-10)
    assert np.allclose(r.reaction("left")[0] + r.reaction("bottom")[0], total, atol=1e-10)
    r = solved(ElasticModel(mesh, STEEL).fix("left").fix("right", "x", value=0.03).force("top", [0, 1.0], case="other"))
    assert r.names == ["load", "other"] and r.reaction("right", "other")[0][0] != pytest.approx(r.reaction("right")[0][0])
    assert np.allclose(r.displacement("load")[mesh.node_sets["right"], 0], 0.03)
    assert np.abs(r.displacement("other")[mesh.node_sets["right"], 0]).max() == 0.0


def test_bc10_natural_frequencies():
    rod = Elastic(E=200.0, nu=0.0, rho=2.0)
    mesh = box(12, 1, 1, 6.0, 0.4, 0.4, "T10")
    c = np.sqrt(200.0 / 2.0)
    side = {"back": "z", "bottom": "y", "front": "z", "top": "y"}

    def held():
        m = ElasticModel(mesh, rod).fix("left")
        for k, v in side.items():
            m.fix(k, v)
        return m
    f, U = held().modes(3)
    assert np.allclose(f, c / (4 * 6.0) * np.array([1, 3, 5]), rtol=1e-3)
    m = held().remote("end", "right", rigid=True).mass_remote("end", 6.0 * 0.16 * 2.0)          # as heavy as the rod
    beta = 0.8603335890193798                                                            # β tan β = 1
    assert m.modes(1)[0][0] == pytest.approx(c * beta / (2 * np.pi * 6.0), rel=1e-3)
    free = ElasticModel(box(3, 2, 2, 1.0, 0.7, 0.5, "H8"), STEEL).modes(8)[0]
    assert (free[:6] < 1e-4 * free[6]).all() and free[6] > 0
    M = held().mass()
    u = U.reshape(-1, 3)
    assert np.allclose([u[:, i] @ (M @ u[:, i]) for i in range(3)], 1.0, rtol=1e-9)
    beam = ElasticModel(rectangle(40, 2, 10.0, 0.25, "Q9"), rod).fix("left").modes(2)[0]
    k = np.array([1.875104, 4.694091]) / 10.0
    assert np.allclose(beam, k ** 2 / (2 * np.pi) * np.sqrt(200.0 * 0.25 ** 2 / 12 / 2.0), rtol=0.01)


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_bc11_calculix(tmp_path):
    mesh = perturb(box(3, 2, 2, 2.0, 1.0, 0.8, "T10"), 0.06, seed=5)
    mat = Elastic(E=1000.0, nu=0.3, rho=2.5, alpha=1e-4)
    m = ElasticModel(mesh, mat, degree=2).fix("left").gravity([0, 0, -9.81], case="g").spin(3.0, "z", [0, 0.5, 0], case="w")
    m.temperature(lambda x: 20.0 + 5.0 * x[:, 0], case="t").pressure("top", 2.0, case="p")
    r = solved(m)
    X = mesh.points
    temp = "\n".join(f"{i + 1}, {20.0 + 5.0 * x!r}" for i, x in enumerate(X[:, 0].tolist()))
    model = ("*MATERIAL, NAME=M\n*ELASTIC\n1000., 0.3\n*DENSITY\n2.5\n*EXPANSION, ZERO=0.\n1.E-4\n*SOLID SECTION, ELSET=EVERY, "
             "MATERIAL=M\n*BOUNDARY\nleft, 1, 3")
    steps = {"g": "*DLOAD\nEVERY, GRAV, 9.81, 0., 0., -1.", "w": "*DLOAD\nEVERY, CENTRIF, 9., 0., 0.5, 0., 0., 0., 1.",
             "t": f"*TEMPERATURE\n{temp}", "p": "*DSLOAD\ntop, P, 2."}
    for case, text in steps.items():
        start = "\n*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, 0." if case == "t" else ""
        table = run(deck(tmp_path, mesh, model=model + start, name=f"job_{case}", step=f"*STEP\n*STATIC\n{text}\n*NODE PRINT, NSET=NALL\n"
                         "U\n*NODE PRINT, NSET=left, TOTALS=ONLY\nRF\n*END STEP"))
        u = table["displacements (vx,vy,vz) for set NALL"][:, 1:]
        mine = r.displacement(case)
        if case == "w":                                                      # the program integrates this load with four points
            assert 1e-5 < np.abs(u - mine).max() / np.abs(u).max() < 2e-3
            f = m.problem.body_force(lambda x: 9.0 * 2.5 * (x - [0, 0.5, 0]) * [1, 1, 0], degree=2)
            mine = m.problem.solve(f, Dirichlet([(mesh.dofs(mesh.node_sets["left"]), 0.0)])).u.reshape(-1, 3)
        assert np.abs(u - mine).max() < 1e-5 * np.abs(u).max(), case
        rf = next(v for k, v in table.items() if k.startswith("total force"))[0]
        F = r.F[:, r.names.index(case)]                                       # RF there: reaction and load of the nodes
        want = r.reaction("left", case)[0] + (case != "t") * F.reshape(-1, 3)[mesh.node_sets["left"]].sum(axis=0)
        assert np.abs(rf - want).max() < (1e-5 if case != "w" else 1e-3) * max(np.abs(F).sum(), 1.0), (case, rf, want)


def test_bc12_refusals_and_free_motions():
    mesh = rectangle(4, 2, 2.0, 1.0, "Q4")
    M = lambda: ElasticModel(mesh, STEEL)                                               # noqa: E731
    for make, match in ((lambda: M().fix("left", "y").pressure("top", 1.0), "slides along x"),
                        (lambda: M().fix(np.array([0])).pressure("top", 1.0), r"turns about the point \(0, 0\)"),
                        (lambda: M().pressure("top", 1.0), "3 ways"),
                        (lambda: M().fix("left").remote("p", "right", rigid=False).pressure("top", 1.0).remote("q", "left"), None)):
        if match is None:
            make().solve()
        else:
            with pytest.raises(MechanismError, match=match):
                make().solve()
    solid = ElasticModel(box(2, 2, 2), STEEL)
    pin = [int(np.argmin(np.linalg.norm(solid.mesh.points - p, axis=1))) for p in ([0, 0, 0], [0, 0, 1])]
    with pytest.raises(MechanismError, match=r"turns about the axis through \(0, 0, 0\.5\) along z"):
        solid.fix(np.array(pin[:1])).fix(np.array(pin[1:]), "xy").pressure("top", 1.0).solve()
    two = joined(box(1, 1, 1), box(1, 1, 1, origin=(3.0, 0.0, 0.0)))
    with pytest.raises(MechanismError, match="piece 1"):
        ElasticModel(two, STEEL).fix(lambda x: x[:, 0] < 1e-9).pressure(lambda x: x[:, 2] > 1 - 1e-9, 1.0).solve()
    for make, match in (
            (lambda: M().fix("lefft"), "no set 'lefft'"), (lambda: M().pressure("nowhere", 1.0), "no face 'nowhere'"),
            (lambda: M().fix("left", "z"), "components"), (lambda: M().fix("left").solve(), "no load"),
            (lambda: M().force("left", [1, 2, 3]), "2 components"), (lambda: M().springs("left"), "not both zero"),
            (lambda: M().gravity([0, -1]) and ElasticModel(mesh, Elastic()).gravity([0, -1]), "density"),
            (lambda: ElasticModel(mesh, Elastic()).temperature(1.0), "thermal expansion"),
            (lambda: ElasticModel(mesh, {"steel": STEEL}), "no region 'steel'"), (lambda: ElasticModel(mesh, STEEL, "axis"), r"stress \| strain"),
            (lambda: M().bearing("left", [-1.0, 0.0]), "only press"), (lambda: M().bearing("left", [0, 0]), "not zero"),
            (lambda: M().load_remote("p", [1, 0]), "no reference point"), (lambda: M().tie("left", "right"), "do not lie on each other"),
            (lambda: M().remote("p", "left").remote("p", "right"), "exists already"), (lambda: M().solve("magic"), "method"),
            (lambda: M().remote("p", "left").fix_remote("p", "rx"), "motions"), (lambda: M().pretension("x"), "force or a shortening"),
            (lambda: M().fix("left").fix("left", value=0.1).pressure("top", 1.0).solve(), "contradicts")):
        with pytest.raises(ValueError, match=match):
            make()
    r = M().fix("left").pressure("top", 1.0).solve()
    for make, match in ((lambda: r.displacement("x"), "no load case 'x'"), (lambda: r.reaction("right"), "no support 'right'")):
        with pytest.raises(ModelError, match=match):
            make()


def test_revolved_and_drawn_bodies_together():
    """A shaft with a shoulder: axial pull on the head, held at the base by its area; section force."""
    o = Outline(polygon([(0, 0), (1, 0), (1, 0.5), (0.5, 0.5), (0.5, 2), (0, 2)], ["base", "rim", "shoulder", "neck", "head", "axis"],
                        [0, 0, 0, 0.1, 0, 0], ["", "", "", "fillet", "", ""]))
    mesh = revolve(mesh_outline(o, 0.3, "T6"), 90.0, 4)
    m = ElasticModel(mesh, STEEL).fix("base", "z").roller("start").roller("end").pressure("head", -4.0)
    r = solved(m)
    assert r.reaction("base")[0][2] == pytest.approx(-np.pi * 0.25 / 4 * 4.0, rel=1e-3)
    assert r.reaction("start")[0][0] == pytest.approx(0.0, abs=1e-8)
