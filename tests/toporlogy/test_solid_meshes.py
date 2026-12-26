"""GA3: swept plane meshes and tetrahedra inside a shape (docs/foundations/prereg/GA3_solid_meshes.md)."""
from __future__ import annotations

import numpy as np
import pytest

from toporlogy.core.drawing import Outline, circle, polygon, slot
from toporlogy.fem.elements import D_iso
from toporlogy.fem.mesh import Dirichlet, ElasticProblem, box
from toporlogy.fem.mesh.creases import cell_shape
from toporlogy.fem.mesh.planar import MeshingError, mesh_outline
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined, revolve
from toporlogy.fem.mesh.stuffing import dihedral_angles, tetrahedra
from toporlogy.geometry import Ball, Box, Cylinder, HalfSpace
from toporlogy.solids import Blended, Hollow, Torus, moved, turned

NAMES = ["front", "right", "back", "left"]


def problem(m, degree=4):
    return ElasticProblem(m, D_iso(0.3), degree=degree)


def volume(m, cells=None):
    w = problem(m).geom.dV
    return float((w if cells is None else w[cells]).sum())


def surface(m, name):
    fg, _ = problem(m).facet_geometry(m.facet_sets[name], 10)
    return float(fg.dS.sum())


def assert_conforming(m, closed=True):
    pairs, keys = m._all_facets()
    uniq, count = np.unique(keys, axis=0, return_counts=True)
    assert count.max() <= 2
    if closed:                                                        # every edge of the boundary has an even number of facets
        F = uniq[count == 1]
        k = F.shape[1]
        ring = F if k == 3 else m.facet_nodes(m.boundary_facets())[:, :4]
        E = np.sort(np.concatenate([ring[:, [i, (i + 1) % k]] for i in range(k)]), axis=1)
        assert (np.unique(E, axis=0, return_counts=True)[1] % 2 == 0).all()


def patch(m, tol=1e-10):
    pr = problem(m)
    G = np.arange(1.0, 10.0).reshape(3, 3) * 1e-3
    u = m.points @ G.T
    b = np.unique(m.facet_nodes(m.boundary_facets()))
    s = pr.solve(np.zeros(pr.ndof), Dirichlet([(m.dofs(b, c), u[b, c]) for c in range(3)]))
    assert np.abs(s.u.reshape(-1, 3) - u).max() < tol * np.abs(u).max()


def plate(element, size=0.3):
    o = Outline(polygon([(0, 0), (3, 0), (3, 1), (0, 1)], NAMES), "plate").hole(circle((0.7, 0.5), 0.2, "bore"))
    o.inside(circle((2.0, 0.5), 0.3, "boss_side"), "boss").inside(slot((1.1, 0.8), (1.4, 0.8), 0.08, "pocket_side"), "pocket")
    return mesh_outline(o.point((2.8, 0.5), "load"), size, element)


@pytest.mark.parametrize("element", ["T3", "T6", "Q4"])
def test_sm1_layers(element):
    p = plate(element)
    A = ElasticProblem(p, np.eye(3), degree=4).geom.dV.sum(axis=1)
    part = {r: float(A[p.region(r)].sum()) for r in p.regions}
    m = extrude(p, [SweepLayer(0.1, 1), SweepLayer(0.2, 2, ("plate", "boss")), SweepLayer(0.5, 3, ("boss",))])
    assert m.element == {"T3": "T4", "T6": "T10", "Q4": "H8"}[element]
    want = 0.1 * sum(part.values()) + 0.2 * (part["plate"] + part["boss"]) + 0.5 * part["boss"]
    assert volume(m) == pytest.approx(want, rel=1e-12)
    assert volume(m, m.region("boss")) == pytest.approx(0.8 * part["boss"], rel=1e-12)
    assert_conforming(m)
    assert surface(m, "lower") == pytest.approx(sum(part.values()), rel=1e-12)
    assert surface(m, "upper") == pytest.approx(part["boss"], rel=1e-12)
    assert surface(m, "step_1") == pytest.approx(part["pocket"], rel=1e-12)             # the floor of the pocket
    assert surface(m, "step_2") == pytest.approx(part["plate"], rel=1e-12)              # the plate around the boss
    free = {tuple(f) for f in m.boundary_facets().tolist()}
    named = {tuple(f) for k, v in m.facet_sets.items() for f in v.tolist()}
    assert free <= named                                                             # every free facet has a name
    top = {tuple(f) for f in m.facet_sets["boss_side"].tolist()} & free
    z = m.points[m.facet_nodes(np.array(sorted(top)))][..., 2]
    assert z.min() == pytest.approx(0.3) and z.max() == pytest.approx(0.8)
    assert sorted(np.round(m.points[m.node_sets["load"], 2], 12)) == ([0.0, 0.1, 0.2, 0.3] if element != "T6" else
                                                                    [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3])
    patch(m)


def test_sm2_turned_bodies():
    ring = Outline(polygon([(1.0, 0.0), (1.4, 0.0), (1.4, 0.5), (1.0, 0.8)], ["base", "rim", "cone", "bore"]))
    r_area = 0.0                                                        # ∫ r dA of the polygon, for Pappus' theorem
    P = np.array([(1.0, 0.0), (1.4, 0.0), (1.4, 0.5), (1.0, 0.8)])
    for a, b in zip(P, np.roll(P, -1, axis=0), strict=True):
        r_area += (a[0] * b[1] - b[0] * a[1]) * (a[0] + b[0]) / 6.0
    for element in ("T3", "Q4"):
        p = mesh_outline(ring, 0.2, element)
        for angle, n in ((360.0, 12), (75.0, 4), (180.0, 1)):
            if angle == 180.0:
                with pytest.raises(ValueError, match="at least three"):
                    revolve(p, 181.0, 2)
                continue
            m = revolve(p, angle, n)
            d = np.radians(angle) / n
            # sections at the ends of a step are d apart: the prism between them has sin(d)/d of the volume of revolution
            assert volume(m) == pytest.approx(r_area * n * np.sin(d), rel=2e-2 if element == "Q4" else 1e-12)
            assert_conforming(m)
            assert set(m.facet_sets) == {"base", "rim", "cone", "bore"} | (set() if angle == 360.0 else {"start", "end"})
            patch(m)
    solid = Outline(polygon([(0, 0), (1, 0), (1, 0.3), (0.4, 0.3), (0.4, 1), (0, 1)],
                            ["base", "rim", "shoulder", "neck", "head", "axis"]))
    exact = np.pi * 0.3 + np.pi * 0.16 * 0.7
    p = mesh_outline(solid, 0.25, "T6")
    e = [abs(volume(revolve(p, 360.0, n)) / exact - 1.0) for n in (8, 16)]
    assert abs(np.log2(e[0] / e[1]) - 4) < 0.4, e
    m = revolve(p, 90.0, 4)
    assert volume(m) == pytest.approx(exact / 4, rel=2e-4)
    assert np.abs(np.hypot(*m.points[m.node_sets["rim"]][:, :2].T) - 1.0).max() < 1e-14
    assert np.abs(m.points[m.node_sets["axis"]][:, :2]).max() == 0.0
    assert np.abs(m.points[m.node_sets["start"]][:, 1]).max() < 1e-14
    assert np.abs(m.points[m.node_sets["end"]][:, 0]).max() < 1e-14
    assert_conforming(m)
    patch(m)


def test_joined():
    a, b = box(2, 2, 2, 1.0, 1.0, 1.0, "T10"), box(2, 2, 2, 1.0, 1.0, 1.0, "T10", origin=(1.0, 0.0, 0.0))
    a.regions, a.cell_tags = {"steel": 4}, np.full(a.n_cells, 4)
    b.regions, b.cell_tags = {"copper": 4}, np.full(b.n_cells, 4)
    m = joined(a, b)
    assert m.n_nodes == 2 * a.n_nodes - 25 and volume(m) == pytest.approx(2.0, rel=1e-12)
    assert volume(m, m.region("copper")) == pytest.approx(1.0, rel=1e-12) and len(m.facet_sets["top"]) == 16
    assert_conforming(m)
    patch(m)
    with pytest.raises(ValueError, match="several nodes"):
        joined(a, b, tol=0.6)
    with pytest.raises(ValueError, match="do not go into one mesh"):
        joined(a, box(1, 1, 1))


def random_body(rng):
    def one():
        c, k = rng.uniform(-0.4, 0.4, 3), int(rng.integers(4))
        if k == 0:
            half = rng.uniform(0.3, 0.7, 3)
            return turned(Box(c - half, c + half), float(rng.uniform(0, 90)), rng.normal(size=3))
        if k == 1:
            return Ball(c, float(rng.uniform(0.35, 0.7)))
        if k == 2:
            d = rng.normal(size=3)
            return Cylinder(c, c + 0.9 * d / np.linalg.norm(d), float(rng.uniform(0.25, 0.5)))
        return Torus(c, rng.normal(size=3), float(rng.uniform(0.45, 0.7)), float(rng.uniform(0.2, 0.3)))
    out = one()
    for _ in range(int(rng.integers(0, 3))):
        b = one()
        out = out | b if rng.random() < 0.6 else out - moved(b, rng.uniform(0.3, 0.6, 3))
    return out


@pytest.mark.parametrize("seed", range(6))
def test_sm4_random_bodies(seed):
    rng = np.random.default_rng(50 + seed)
    for _ in range(10):
        s, h, fit = random_body(rng), float(rng.uniform(0.09, 0.16)), bool(rng.random() < 0.5)
        try:
            m = tetrahedra(s, h, "T4", sharp=None, fit=fit, pieces="all", max_loss=0.3)
        except MeshingError as e:
            assert "inside the lattice" in str(e) or "of a volume" in str(e)
            continue
        assert_conforming(m)
        b = np.unique(m.facet_nodes(m.boundary_facets()))
        assert np.abs(s.sdf(m.points[b])).max() < 1e-6 * h
        A = dihedral_angles(m)
        low, high = (8.0, 163.0) if fit else (9.32, 161.64)
        assert low - 1e-2 < A.min() and A.max() < high + 1e-2, (A.min(), A.max(), fit)
        inner = m.points[np.setdiff1d(np.arange(m.n_nodes), b)]
        assert not len(inner) or s.sdf(inner).max() < 1e-6 * h


def faces_met(s, m, h):
    """Part of the boundary facets whose centre lies on the surface (bodies with plane faces)."""
    c = m.points[m.facet_nodes(m.boundary_facets())[:, :3]].mean(axis=1)
    return float((np.abs(s.sdf(c)) < 1e-6 * h).mean())


PLATES = Box([0, 0, 0], [2, 0.5, 1]) | Box([0, 0, 0], [0.5, 2, 1])
EDGED = {"box": (turned(Box([0, 0, 0], [1, 0.8, 0.6]), 33.0, [1, 2, 3]), 0.48, 0.1, False),
         "angle": (PLATES, 1.75, 0.13, False), "angle fit": (PLATES, 1.75, 0.13, True),
         "turned angle": (turned(PLATES, 25.0, [0, 1, 1]), 1.75, 0.12, False),
         "notched": (turned(Box([0, 0, 0], [1, 1, 1]) - Box([0.5, 0.5, 0.5], [2, 2, 2]), 50.0, [3, 1, 1]), 0.875, 0.1, False)}


@pytest.mark.parametrize("name", ["box", "angle", *(pytest.param(n, marks=pytest.mark.slow) for n in
                                                    ("angle fit", "turned angle", "notched"))])
def test_sm11_sharp_edges(name):
    s, exact, h, fit = EDGED[name]
    raw, m = (tetrahedra(s, h, "T4", sharp=a, fit=fit) for a in (None, 40.0))
    assert_conforming(m)
    assert faces_met(s, m, h) > 0.985 and faces_met(s, raw, h) < 0.96
    assert abs(volume(m) / exact - 1.0) < 1e-3 and cell_shape(m.points, m.cells).min() > 0.12
    assert dihedral_angles(m).min() > 5.0


def test_sm11_round_edges():
    s = turned(Cylinder([0, 0, 0], [0, 0, 1], 0.4), 40.0, [1, 1, 0])
    e = [abs(volume(tetrahedra(s, h, "T10", fit=False)) / (0.16 * np.pi) - 1.0) for h in (0.2, 0.1)]
    assert e[1] < 2e-4 and e[0] / e[1] > 6, e


@pytest.mark.parametrize("seed", [0, *(pytest.param(k, marks=pytest.mark.slow) for k in (1, 2, 3))])
def test_sm11_random_bodies_with_sharp_edges(seed):
    rng = np.random.default_rng(80 + seed)
    for _ in range(6):
        s, h = random_body(rng), float(rng.uniform(0.09, 0.14))
        try:
            raw = tetrahedra(s, h, "T4", sharp=None, pieces="all", max_loss=0.3)
        except MeshingError:
            continue
        m = tetrahedra(s, h, "T4", pieces="all", max_loss=0.3)
        assert_conforming(m)
        assert cell_shape(m.points, m.cells).min() > min(0.119, 0.999 * cell_shape(raw.points, raw.cells).min())
        b = np.unique(m.facet_nodes(m.boundary_facets()))
        assert np.abs(s.sdf(m.points[b])).max() < 2e-4 * h
        assert volume(m) > 0.0 and m.components()[0] <= raw.components()[0]


def test_sm5_ball_and_patch_test():
    s = Ball([0.1, 0.2, 0.3], 1.0)
    for element, low, high in (("T4", 1.7, 2.3), ("T10", 3.0, 9.0)):
        e = [abs(volume(tetrahedra(s, h, element)) / (4 * np.pi / 3) - 1.0) for h in (0.4, 0.2, 0.1)]
        order = np.polyfit(np.log([0.4, 0.2, 0.1]), np.log(e), 1)[0]                 # the position on the lattice scatters
        assert low < order < high, (element, e, order)
    body = Box([0, 0, 0], [2, 1, 0.6]) - Cylinder([0.7, 0.5, -1], [0.7, 0.5, 2], 0.25)
    for element in ("T4", "T10"):
        m = tetrahedra(body, 0.2, element, named={"bore": Cylinder([0.7, 0.5, -1], [0.7, 0.5, 2], 0.25),
                                                  "left": HalfSpace([0, 0, 0], [-1, 0, 0]), "top": lambda x: x[:, 2] > 0.6 - 1e-9})
        r = np.hypot(*(m.points[m.node_sets["bore"]][:, :2] - [0.7, 0.5]).T)
        assert np.abs(r - 0.25).max() < (1e-6 if element == "T4" else 2e-2)                  # chords where a cell would fold
        assert (np.abs(r - 0.25) < 1e-4).mean() > 0.9
        assert surface(m, "left") == pytest.approx(0.6, rel=1e-10) and np.ptp(m.points[m.node_sets["top"]][:, 2]) < 1e-9
        patch(m)


def test_sm6_thick_sphere():
    """Lamé: pressure p inside; u_r = p a³/(b³ − a³) · ((1 − 2ν) r + (1 + ν) b³/(2 r²)) for E = 1."""
    a, b, nu, p = 1.0, 2.0, 0.3, 1.0
    s = Ball([0, 0, 0], b) - Ball([0, 0, 0], a)
    for cut in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):
        s = s - HalfSpace([0, 0, 0], cut)                                            # an eighth of it
    m = tetrahedra(s, 0.2, "T10", named={"inner": Ball([0, 0, 0], a), "outer": Ball([0, 0, 0], b),
                                         **{f"plane_{i}": HalfSpace([0, 0, 0], np.eye(3)[i]) for i in range(3)}},
                   bounds=([0.0] * 3, [2.0] * 3))
    pr = problem(m, degree=2)
    f = pr.pressure(m.facet_sets["inner"], p)
    u = pr.solve(f, Dirichlet([(m.dofs(m.node_sets[f"plane_{i}"], i), 0.0) for i in range(3)])).u.reshape(-1, 3)
    for name, r in (("inner", a), ("outer", b)):
        X = m.points[m.node_sets[name]]
        ur = (u[m.node_sets[name]] * X).sum(axis=1) / np.linalg.norm(X, axis=1)
        want = p * a ** 3 / (b ** 3 - a ** 3) * ((1 - 2 * nu) * r + (1 + nu) * b ** 3 / (2 * r * r))
        assert np.abs(ur / want - 1.0).max() < 5e-3, (name, np.abs(ur / want - 1.0).max())


def test_sm9_refusals():
    p = mesh_outline(Outline(polygon([(0, 0), (1, 0), (1, 1), (0, 1)], NAMES)), 0.5, "Q4")
    for make, match in (
            (lambda: revolve(p, 90.0, 3), "would be wedges"), (lambda: revolve(p, 0.0), "angle in"),
            (lambda: revolve(mesh_outline(Outline(circle((0, 0), 1.0)), 0.5)), "crosses the axis"),
            (lambda: extrude(p, 0.0), "positive height"), (lambda: extrude(p, [SweepLayer(1.0, 0)]), "at least one row"),
            (lambda: extrude(p, [SweepLayer(1.0, 1, ("nothing",))]), "no region 'nothing'"),
            (lambda: extrude(box(1, 1, 1), 1.0), "can be swept"),
            (lambda: extrude(mesh_outline(Outline(polygon([(0, 0), (1, 0), (0, 1)], "lower")), 0.5), 1.0), "a side 'lower'"),
            (lambda: tetrahedra(Hollow(Ball([0, 0, 0], 1.0), 0.05), 0.2), "thinner than a cell|inside the lattice"),
            (lambda: tetrahedra(HalfSpace([0, 0, 0], [0, 0, 1]), 0.2), "finite box"),
            (lambda: tetrahedra(Ball([0, 0, 0], 1.0), 1e-3), "asks for"),
            (lambda: tetrahedra(Ball([0, 0, 0], 1.0), -1.0), "size must be positive"),
            (lambda: tetrahedra(Ball([0, 0, 0], 1.0), 0.3, "H8"), "T4 or T10"),
            (lambda: tetrahedra(Ball([0, 0, 0], 1.0), 0.3, pieces="some"), "largest or all"),
            (lambda: tetrahedra(Ball([0, 0, 0], 1.0), 0.3, named={"far": Ball([5, 0, 0], 1.0)}), "no facet of the mesh lies on 'far'")):
        with pytest.raises(ValueError, match=match):
            make()
    two = Ball([0, 0, 0], 0.5) | Ball([2, 0, 0], 0.4)
    assert tetrahedra(two, 0.2, "T4", max_loss=0.5).points[:, 0].max() < 1.0
    assert tetrahedra(two, 0.2, "T4", pieces="all").components()[0] == 2
    m = tetrahedra(Blended(Box([0, 0, 0], [1, 1, 0.3]), Box([0.35, 0.35, 0], [0.65, 0.65, 1.0]), 0.2), 0.1)
    assert_conforming(m)
