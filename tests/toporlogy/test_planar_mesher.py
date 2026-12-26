"""GA2: meshes of plane parts drawn with lines and arcs (docs/foundations/prereg/GA2_planar_mesher.md)."""
from __future__ import annotations

import numpy as np
import pytest

from toporlogy.core.drawing import DrawingError, Outline, Side, circle, path, polygon, slot
from toporlogy.fem.elements import D_plane_strain
from toporlogy.fem.mesh import Dirichlet, ElasticProblem, straighten
from toporlogy.fem.mesh.planar import MeshingError, SizeField, mesh_outline, quadratic, quadrilaterals

RECT = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (0.0, 1.0)]
NAMES = ["bottom", "right", "top", "left"]


def problem(m, degree=6):
    return ElasticProblem(m, D_plane_strain(0.3), degree=degree)


def area(m):
    return float(problem(m).geom.dV.sum())


def side_length(m, name):
    return float(problem(m).facet_geometry(m.facet_sets[name], 12)[0].dS.sum())


def angles(m):
    V, out = m.points[m.cells[:, :3]], []
    for i in range(3):
        u, v = V[:, (i + 1) % 3] - V[:, i], V[:, (i + 2) % 3] - V[:, i]
        c = (u * v).sum(axis=1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
        out.append(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))))
    return np.stack(out, axis=1)


def edges(m):
    """(pairs of vertices, number of cells at each)."""
    f = m._all_facets()[1]
    return np.unique(f, axis=0, return_counts=True)


def test_pm1_areas_and_lengths():
    o = Outline(polygon(RECT, NAMES)).hole(polygon([(0.5, 0.3), (1.0, 0.4), (0.7, 0.8)], "tri"))
    for element in ("T3", "T6", "Q4", "Q9"):
        m = mesh_outline(o, 0.25, element)
        assert area(m) == pytest.approx(o.area, rel=1e-12) and o.area == pytest.approx(3.0 - 0.115, rel=1e-14)
        assert side_length(m, "right") == pytest.approx(1.0, rel=1e-12)
    ring = Outline(circle((0.2, -0.1), 1.0, "outer")).hole(circle((0.2, -0.1), 0.5, "inner"))
    assert ring.area == pytest.approx(0.75 * np.pi, rel=1e-14)
    for element in ("T3", "T6", "Q4", "Q9"):
        m = mesh_outline(ring, 0.3, element)
        want = ring.area                                                        # known from the pieces that the arcs have
        for name, r, sign in (("outer", 1.0, -1.0), ("inner", 0.5, 1.0)):
            f = m.facet_nodes(m.facet_sets[name])
            assert np.abs(np.linalg.norm(m.points[f] - [0.2, -0.1], axis=2) - r).max() < 1e-14
            half = np.arcsin(np.linalg.norm(m.points[f[:, 1]] - m.points[f[:, 0]], axis=1) / (2 * r))
            assert 2 * half.sum() == pytest.approx(2 * np.pi, rel=1e-12)
            lens = r * r * (half - np.sin(half) * np.cos(half))                  # between arc and chord
            if m.ref.degree == 2:                                              # the parabola covers 2/3 · chord · sagitta
                lens = lens - 4.0 / 3.0 * r * r * np.sin(half) * (1.0 - np.cos(half))
            want += sign * lens.sum()
        assert area(m) == pytest.approx(want, rel=1e-12)
        assert abs(area(m) / ring.area - 1.0) < (2e-5 if m.ref.degree == 2 else 1.2e-2)


def drawing(rng):
    """A star-shaped polygon with n corners, sometimes with rounded corners, holes and a region inside."""
    n = int(rng.integers(3, 11))
    phi = np.sort(rng.uniform(0.0, 2 * np.pi, n))
    while np.diff(np.append(phi, phi[0] + 2 * np.pi)).max() > 2.6 or np.diff(phi).min(initial=9.0) < 0.15:
        phi = np.sort(rng.uniform(0.0, 2 * np.pi, n))
    r = rng.uniform(0.5, 1.5, n)
    P = np.stack([r * np.cos(phi), r * np.sin(phi)], axis=1)
    u, v = np.roll(P, 1, axis=0) - P, np.roll(P, -1, axis=0) - P
    c = (u * v).sum(axis=1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)
    if np.degrees(np.arccos(np.clip(c, -1, 1))).min() < 12.0:
        return drawing(rng)
    radii = 0.05 * (rng.random(n) < 0.3)
    try:
        o = Outline(polygon(P, [f"s{i}" for i in range(n)], radii, [f"c{i}" for i in range(n)]), "body")
    except DrawingError:
        return drawing(rng)
    if rng.random() < 0.5:
        o.hole(circle(rng.uniform(-0.05, 0.05, 2), 0.08, "bore"))
    elif rng.random() < 0.5:
        o.inside(circle((0.0, 0.0), 0.09, "face"), "core")
    try:
        o.check()
    except DrawingError:
        return drawing(rng)
    return o


def corners_below(o, degrees):
    out = []
    for loop in o.loops:
        for a, b in zip([loop.sides[-1], *loop.sides[:-1]], loop.sides, strict=True):
            u, v = a.at(1 - 1e-6)[0] - np.array(a.b), b.at(1e-6)[0] - np.array(b.a)
            if np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))) < degrees:
                out.append(b.a)
    return np.array(out).reshape(-1, 2)


@pytest.mark.parametrize("seed", range(10))
def test_pm2_random_drawings(seed):
    rng = np.random.default_rng(1000 + seed)
    for _ in range(15):
        o = drawing(rng)
        size = float(rng.uniform(0.1, 0.5))
        m = mesh_outline(o, size, "T3", layers=float(rng.integers(0, 3)))
        pair, count = edges(m)
        assert count.max() <= 2
        named = [np.sort(m.facet_nodes(f), axis=1) for f in m.facet_sets.values()]
        named = np.unique(np.concatenate(named), axis=0)
        free = pair[count == 1]
        key = {tuple(p) for p in named.tolist()}
        inner = {tuple(np.sort(p)) for p in m.facet_nodes(m.facet_sets["face"]).tolist()} if "face" in m.facet_sets else set()
        assert {tuple(p) for p in free.tolist()} == key - inner
        euler = m.n_nodes - len(pair) + m.n_cells
        assert euler == 1 - sum(p.kind == "hole" for p in o.loops)                       # one piece with its holes
        A = angles(m)
        thin = A.min(axis=1) < 28.0 - 1e-9
        if thin.any():
            sharp = corners_below(o, 60.0 + 1e-6)
            assert len(sharp)
            V = m.points[m.cells[thin]]
            d = np.linalg.norm(V[:, :, None] - sharp[None, None], axis=3).min(axis=(1, 2))
            long = np.linalg.norm(V - np.roll(V, 1, axis=1), axis=2).max(axis=1)
            assert (d <= 1.2 * size + 1.01 * long).all()                              # at the sharp corner, not elsewhere
        assert A.max() < 180.0 - 2 * min(28.0, A.min()) + 1e-9
        if "core" in m.regions:
            r = np.linalg.norm(m.cell_centroids(), axis=1)
            assert (r[m.region("core")] < 0.09).all() and (r[m.region("body")] > 0.09 * np.cos(np.pi / 24)).all()
        if all(s.centre is None for s in o.sides):
            assert area(m) == pytest.approx(o.area, rel=1e-12)


def test_pm3_sizes():
    o = Outline(polygon(RECT, NAMES)).hole(circle((0.7, 0.5), 0.2, "bore"))
    m = mesh_outline(o, 0.15, near={"bore": 0.02, "right": 0.05}, growth=0.25)
    E, _ = edges(m)
    X = m.points
    L = np.linalg.norm(X[E[:, 0]] - X[E[:, 1]], axis=1)
    mid = X[E].mean(axis=1)
    want = np.minimum.reduce([np.full(len(E), 0.15), 0.02 + 0.25 * np.abs(np.linalg.norm(mid - [0.7, 0.5], axis=1) - 0.2),
                              0.05 + 0.25 * np.abs(3.0 - mid[:, 0])])
    assert (1.7 * 1.15 * want > L).all()
    for name, h in (("bore", 0.02), ("right", 0.05)):
        f = m.facet_nodes(m.facet_sets[name])
        le = np.linalg.norm(X[f[:, 0]] - X[f[:, 1]], axis=1)
        assert 0.45 * h < le.min() and le.max() < 1.0001 * h             # rounded up, and perhaps halved once
    wall = mesh_outline(Outline(polygon(RECT, NAMES)).hole(polygon([(0.1, 0.1), (2.9, 0.1), (2.9, 0.96), (0.1, 0.96)])), 0.5)
    c = wall.cell_centroids()
    top = wall.points[wall.cells][(c[:, 1] > 0.96) & (np.abs(c[:, 0] - 1.5) < 1.3)]
    assert np.ptp(top[..., 0], axis=1).max() < 1.7 * 0.03                              # a wall of 0.04 with two layers
    for deg in (45.0, 10.0):
        ring = mesh_outline(Outline(circle((0, 0), 1.0, "rim")), 9.0, arc=deg, layers=0.0)
        assert len(ring.facet_sets["rim"]) >= 360.0 / deg - 1e-9
    field = SizeField(lambda x: 0.05 + 0.1 * np.abs(x[:, 0] - 1.5), 0.3)
    m = mesh_outline(Outline(polygon(RECT, NAMES)), field)
    mean = [np.sqrt(np.median(problem(m).geom.dV.sum(axis=1)[np.abs(m.cell_centroids()[:, 0] - x) < 0.1])) for x in (0.1, 1.5)]
    assert 2.5 < mean[0] / mean[1] < 5.0                                             # wanted 0.19 / 0.05


def test_pm4_materials_points_and_curved_sides():
    o = Outline(polygon(RECT, NAMES), "steel").inside(circle((1.5, 0.5), 0.25, "face"), "copper")
    o.inside(slot((0.4, 0.5), (0.8, 0.5), 0.1, "insert"), "copper").point((2.5, 0.25), "load").point((3.0, 1.0), "corner")
    for element in ("T3", "T6", "Q4", "Q9"):
        m = mesh_outline(o, 0.2, element)
        assert m.regions == {"steel": 1, "copper": 2} and m.element == element
        A = problem(m).geom.dV.sum(axis=1)
        exact = np.pi * 0.25 ** 2 + np.pi * 0.01 + 0.4 * 0.2
        assert A[m.region("copper")].sum() == pytest.approx(exact, rel=2e-2 if element in ("T3", "Q4") else 2e-4)
        assert A.sum() == pytest.approx(3.0, rel=1e-12)
        assert np.array_equal(m.points[m.node_sets["load"]], [[2.5, 0.25]])
        assert np.array_equal(m.points[m.node_sets["corner"]], [[3.0, 1.0]])
        r = np.linalg.norm(m.points[m.node_sets["face"]] - [1.5, 0.5], axis=1)
        assert np.abs(r - 0.25).max() < 1e-14
        both = m.cell_tags[m.facet_sets["face"][:, 0]]
        assert len(set(m.facet_sets["face"][:, 0].tolist())) == len(both)


def lame(nu, a, b, p):
    """Displacement and its gradient of a thick cylinder (plane strain, E = 1) with the pressure ``p`` inside."""
    A, B = p * a * a / (b * b - a * a), p * a * a * b * b / (b * b - a * a)
    c1, c2 = (1 + nu) * (1 - 2 * nu) * A, (1 + nu) * B

    def u(x):
        r2 = (x * x).sum(axis=1)
        return x * (c1 + c2 / r2)[:, None]

    def g(x):
        r2 = (x * x).sum(axis=1)
        return (c1 + c2 / r2)[:, None, None] * np.eye(2) - 2 * (c2 / r2 ** 2)[:, None, None] * x[:, :, None] * x[:, None, :]
    return u, g


def quarter():
    return Outline(path((1.0, 0.0), {"to": (2.0, 0.0), "name": "bottom"}, {"to": (0.0, 2.0), "centre": (0, 0), "name": "outer"},
                        {"to": (0.0, 1.0), "name": "left"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "inner"}))


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T6 straight"])
def test_pm5_thick_cylinder(element):
    """Orders in the number of nodes, a line through five meshes: single pairs of unstructured meshes scatter."""
    u, g = lame(0.3, 1.0, 2.0, 1.0)
    rows = []
    for h in (0.1, 0.0707, 0.05, 0.0354, 0.025):
        m = mesh_outline(quarter(), h, element[:2], arc=1.02 * np.degrees(h), layers=0.0)
        m = straighten(m) if "straight" in element else m
        pr = ElasticProblem(m, D_plane_strain(0.3), degree=2 * m.ref.degree + 2)
        bc = Dirichlet([(m.dofs(m.node_sets["bottom"], 1), 0.0), (m.dofs(m.node_sets["left"], 0), 0.0)])
        e = pr.errors(pr.solve(pr.pressure(m.facet_sets["inner"], 1.0), bc).u[:, 0], u, g)
        rows.append([m.n_nodes, e["energy"], e["l2"]])
    n, energy, l2 = np.log(np.array(rows)).T
    order = [-2 * np.polyfit(n, e, 1)[0] for e in (energy, l2)]
    k = 2 if element[1] in "69" else 1
    assert abs(order[0] - k) < 0.15, order
    if "straight" in element:                                        # the corners cut off the arc: the displacement pays
        assert order[1] < 2.3, order
    else:
        assert abs(order[1] - (k + 1)) < 0.2, order


def test_pm7_refusals():
    rect = polygon(RECT, NAMES)
    for make, match in (
            (lambda: mesh_outline(Outline(rect).hole(circle((0.1, 0.5), 0.2)), 0.2), "crosses or touches itself"),
            (lambda: mesh_outline(Outline(rect).hole(circle((0.2, 0.5), 0.2)), 0.2), "crosses or touches itself"),
            (lambda: mesh_outline(Outline(rect).hole(circle((5.0, 0.5), 0.2)), 0.2), "outside the part"),
            (lambda: mesh_outline(Outline(polygon([(0, 0), (1, 1), (1, 0), (0, 1.2)])), 0.2), "crosses or touches itself"),
            (lambda: mesh_outline(Outline(rect).point((9.0, 0.0), "far"), 0.2), "'far' is not in the part"),
            (lambda: mesh_outline(Outline(rect).hole(circle((1, 0.5), 0.2)).point((1.0, 0.5), "mid"), 0.2), "'mid' is not in"),
            (lambda: mesh_outline(Outline(rect), 0.2, near={"botom": 0.1}), "no side or point 'botom'"),
            (lambda: mesh_outline(Outline(rect), 1e-5), "asks for about"),
            (lambda: polygon([(0, 0), (1, 0)]), "three points"), (lambda: polygon(RECT, ["a", "b"]), "4 sides but 2 names"),
            (lambda: polygon(RECT, radii=0.6), "do not fit"), (lambda: polygon(RECT, radii=[0, -1, 0, 0]), "cannot be rounded"),
            (lambda: circle((0, 0), 0.0), "radius"), (lambda: slot((0, 0), (0, 0), 1.0), "two different points"),
            (lambda: path((0, 0), {"to": (1, 0)}, {"to": (1, 1)}), "not closed"),
            (lambda: path((0, 0), {"to": (1, 0), "radius": 0.3}, {"to": "start"}), "no arc of radius 0.3"),
            (lambda: path((0, 0), {"to": (1, 0), "centre": (0.4, 0)}, {"to": "start"}), "away from its centre"),
            (lambda: path((0, 0), {"to": (1, 0), "through": (0.5, 0)}, {"to": "start"}), "lie on a line"),
            (lambda: path((0, 0), {"to": (1, 0), "centre": (0.5, 0), "radius": 0.5}), "one of 'centre'"),
            (lambda: path((0, 0), {"to": (0, 0), "centre": (0.5, 0)}), "full circle"),
            (lambda: path((0, 0), {"to": (np.nan, 0)}), "not finite"),
            (lambda: Outline([Side((0, 0), (1, 0)), Side((1, 0.1), (0, 0))]), "no closed chain"),
            (lambda: Outline(polygon([(0, 0), (1, 0), (2, 0)])), "encloses nothing")):
        with pytest.raises((DrawingError, MeshingError), match=match):
            make()
    for make, match in ((lambda: mesh_outline(Outline(rect), 0.2, "Q8"), "T3, T6, Q4 or Q9"),
                        (lambda: mesh_outline(Outline(rect), 0.2, min_angle=40.0), "between 0 and 33"),
                        (lambda: mesh_outline(Outline(rect), -1.0), "must be positive"),
                        (lambda: SizeField(1.0, 0.0), "growth"), (lambda: SizeField(1.0, 0.3, [[0, 0]], [0.0]), "sources"),
                        (lambda: quadratic(mesh_outline(Outline(rect), 0.5, "Q4")), "takes T3 or T4"),
                        (lambda: quadrilaterals(mesh_outline(Outline(rect), 0.5, "Q4")), "takes T3 or T6"),
                        (lambda: quadratic(mesh_outline(Outline(rect), 0.5), np.array([[0, 2]]), np.zeros((1, 2))), "no edge")):
        with pytest.raises(ValueError, match=match):
            make()


def test_pm8_reproducible_and_independent_of_the_frame():
    def draw(f):
        o = Outline(polygon([f(p) for p in RECT], NAMES)).hole(polygon([f(p) for p in [(1, 0.3), (1.6, 0.4), (1.2, 0.8)]]))
        return o
    a, b = (mesh_outline(draw(np.array), 0.15) for _ in range(2))
    assert np.array_equal(a.points, b.points) and np.array_equal(a.cells, b.cells)
    c, s = np.cos(0.4), np.sin(0.4)
    m = mesh_outline(draw(lambda p: 1e3 * np.array([c * p[0] - s * p[1], s * p[0] + c * p[1]]) + 5e4), 150.0)
    assert angles(m).min() > 28.0 - 1e-9 and 0.8 < m.n_cells / a.n_cells < 1.25
    assert area(m) == pytest.approx(1e6 * area(a), rel=1e-9)


@pytest.mark.parametrize("seed", range(4))
def test_an14_same_mesh_in_every_unit(seed):
    """Metres instead of millimetres, or another place of the origin: the same cells, the points to round-off."""
    rng = np.random.default_rng([14, seed])
    for _ in range(8):
        w, h, x = np.round(rng.uniform(50, 120)), np.round(rng.uniform(40, 90)), np.round(rng.uniform(4, 9, 3), 1)
        move = np.round(rng.uniform(-300, 300, 2))

        def part(f, by=(0.0, 0.0), w=w, h=h, x=x):
            at = lambda *p: tuple(f * (np.array(p) + by))
            o = Outline(polygon([at(0, 0), at(w, 0), at(w, h), at(0, h)], ["low", "right", "top", "left"], [0, x[0] * f, 0, x[1] * f]))
            return o.hole(circle(at(w / 2, h / 2), x[2] * f, "bore")).point(at(w / 4, h / 4), "p")
        element = str(rng.choice(["T3", "T6", "Q9"]))
        a, b, c = (mesh_outline(part(f, by), 8.0 * f, element, near={"bore": 3.0 * f}) for f, by in ((1.0, (0, 0)), (1e-3, (0, 0)), (1.0, move)))
        assert np.array_equal(a.cells, b.cells) and np.array_equal(a.cells, c.cells)
        assert np.abs(a.points - 1e3 * b.points).max() < 1e-12 * w and np.abs(a.points - c.points + move).max() < 1e-12 * 300
        for m, f, by in ((a, 1.0, np.zeros(2)), (b, 1e-3, np.zeros(2)), (c, 1.0, move)):
            assert (m.points[m.node_sets["left"], 0] == f * by[0]).all() and (m.points[m.node_sets["p"][0]] == f * (np.array([w / 4, h / 4]) + by)).all()
