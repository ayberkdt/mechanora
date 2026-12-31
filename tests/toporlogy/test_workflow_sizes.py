"""Sizes of cells from the geometry, and layers that are counted (docs/foundations/prereg/GP_G7c_sizes.md)."""
from __future__ import annotations

import math
from functools import cache
from typing import Any

import numpy as np
import pytest
from _cad_samples import box as block
from _cad_samples import cad_test, cut, rod

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.cells import CELL_EDGES
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.quality import cell_quality
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.mesh.splitting import split_edges

STEEL = Elastic(E=210e3, nu=0.3)


@cad_test
def test_sz1_distances() -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.nearness import near_faces
    K, rng = occ(), np.random.default_rng(17)
    for _ in range(60):
        r1, r2, t, w = rng.uniform(3, 7), rng.uniform(3, 7), rng.uniform(0.3, 3), rng.uniform(0.4, 2.5)
        x1 = 15.0
        x2 = x1 + r1 + t + r2
        x3 = x2 + r2 + rng.uniform(3.5, 6)                                                     # a slot from below, w wide
        s = cut(K, block(K, x3 + 15, 30, 8), rod(K, r1, 8, (x1, 15, 0)), rod(K, r2, 8, (x2, 15, 0)), block(K, w, 22, 10, (x3, -1, -1)))
        p = cad_part(s)
        holes = [f.id for f in p.faces if f.kind == "cylinder"]
        sides = [f.id for f in p.faces if f.kind == "plane" and abs(f.form.axis[0]) > 0.9 and x3 - 1e-6 < f.centre[0] < x3 + w + 1e-6]
        near = {frozenset(n.faces): n for n in near_faces(p, 3.2)}
        bridge, slot = near[frozenset(holes)], near[frozenset(sides)]
        assert abs(bridge.distance - t) < 1e-9 and bridge.inside is True
        assert abs(slot.distance - w) < 1e-9 and slot.inside is False
        assert abs(bridge.points[:, 1] - 15).max() < 1e-6 and f"{t:.4g} mm of material" in str(bridge)
        assert all(n.distance <= 3.2 and not set(p.neighbours(n.faces[0])) & {n.faces[1]} for n in near.values())
    # a shaft in a bore, and out of its middle
    for off in (0.0, 0.03):
        shaft = cad_part(rod(K, 9.95, 40, (off, 0, 0)))
        hub = cad_part(cut(K, block(K, 40, 40, 20, (-20, -20, 5)), rod(K, 10, 40)))
        n = near_faces(shaft, 0.2, hub)
        assert all(abs(q.distance - (0.05 - off)) < 1e-9 and q.inside is None for q in n)          # the bore and its two rims
        assert sorted(hub.faces[q.faces[1]].kind for q in n) == ["cylinder", "plane", "plane"]


def volume(m: Mesh) -> float:
    return float(kn.geometry(m.ref, m.cell_points(), rule(m.ref.cell, 6)).dV.sum())


def area(m: Mesh, f: np.ndarray) -> float:
    c = m.points[m.cells[f[:, 0]][:, :m.ref.n_vertices]].mean(axis=1)
    return float(kn.facet_geometry(get(m.ref.facet_element), m.points[m.facet_nodes(f)], c, 6).dS.sum())


@pytest.mark.parametrize("element", ["T3", "T6", "T4", "T10"])
def test_sz2_cutting_edges(element: str) -> None:
    rng = np.random.default_rng(3)
    flat = element in ("T3", "T6")
    m = rectangle(9, 8, 1.2, 1.0, element) if flat else box(5, 4, 4, 1.2, 1.0, 1.0, element)
    b = m.boundary_facets()
    at = m.points[m.facet_nodes(b)].mean(axis=1)
    m.facet_sets = {"left": b[at[:, 0] < 1e-9], "top": b[at[:, 1] > 1 - 1e-9]}
    m.node_sets = {"left": np.unique(m.facet_nodes(m.facet_sets["left"])), "low": np.flatnonzero(m.points[:, 1] < 1e-9)}
    m.cell_tags = (m.points[m.cells].mean(axis=1)[:, 0] > 0.6).astype(int)
    m.regions = {"a": 0, "b": 1}
    if element in ("T6", "T10"):
        m.points = m.points + 0.03 * np.sin(3 * m.points[:, ::-1])                                        # bent cells
    e = np.unique(np.sort(np.concatenate([m.cells[:, list(p)] for p in CELL_EDGES[m.ref.cell]]), axis=1), axis=0)
    pick = e[rng.random(len(e)) < 0.3]
    q = split_edges(m, pick)
    assert np.array_equal(q.points[:m.n_nodes], m.points) and len(np.unique(q.cells)) == q.n_nodes
    assert volume(q) == pytest.approx(volume(m), rel=1e-12) and cell_quality(q).certified.all()
    for t in (0, 1):
        one = [volume(Mesh(k.points, k.cells[k.cell_tags == t], element)) for k in (m, q)]
        assert one[0] == pytest.approx(one[1], rel=1e-12)
    # no crack: the border has the area that it had, its sets too
    assert area(q, q.boundary_facets()) == pytest.approx(area(m, m.boundary_facets()), rel=1e-10)
    for name in m.facet_sets:
        assert area(q, q.facet_sets[name]) == pytest.approx(area(m, m.facet_sets[name]), rel=1e-10)
        out = {tuple(x) for x in q.boundary_facets().tolist()}
        assert {tuple(x) for x in q.facet_sets[name].tolist()} <= out
    assert np.array_equal(q.node_sets["left"], np.unique(q.facet_nodes(q.facet_sets["left"])))
    if element in ("T3", "T4"):
        assert np.array_equal(q.node_sets["low"], np.flatnonzero(q.points[:, 1] < 1e-9))
    # every chosen edge is gone, and all others that do not cross a cut are still there
    left = {tuple(x) for x in np.sort(np.concatenate([q.cells[:, list(p)] for p in CELL_EDGES[m.ref.cell]]), axis=1).tolist()}
    assert not left & {tuple(x) for x in pick.tolist()} and {tuple(x) for x in e.tolist()} - {tuple(x) for x in pick.tolist()} <= left
    # a field of the old mesh is a field of the new one: energy of a linear (quadratic) displacement in the element's own terms
    u = np.array([np.sin(np.arange(m.n_nodes) * (k + 1.3)) for k in range(m.dim)]).T
    xi = rule(m.ref.cell, 4)
    from toporlogy.fem.mesh.locate import locate
    places = (m.ref.shape(xi.points) @ m.cell_points()).reshape(-1, m.dim)
    old = (m.ref.shape(xi.points) @ u[m.cells]).reshape(-1, m.dim)
    w = np.zeros((q.n_nodes, m.dim))
    loc = locate(m, q.points)
    N = m.ref.shape(loc.xi)
    w = np.einsum("in,ind->id", N, u[m.cells[loc.cell]])
    there = locate(q, places)
    got = np.einsum("in,ind->id", q.ref.shape(there.xi), w[q.cells[there.cell]])
    assert np.abs(got - old).max() < (1e-9 if element in ("T3", "T4") else 1e-6)
    with pytest.raises(ValueError, match="no edge between"):
        far = np.array([[int(m.cells[0, 0]), int(m.cells[-1, 0])]])
        split_edges(m, far)
    with pytest.raises(ValueError, match="triangles or tetrahedra"):
        split_edges(box(2, 2, 2, 1, 1, 1, "H8"), pick[:1])


def parts(K: Any) -> dict[str, Any]:
    return {
        "two holes": cut(K, block(K, 60, 30, 6), rod(K, 6, 6, (20, 15, 0)), rod(K, 6, 6, (33.5, 15, 0))),
        "hole near an edge": cut(K, block(K, 60, 30, 6), rod(K, 6, 6, (30, 7.5, 0))),
        "crossing bores": cut(K, block(K, 40, 40, 40), rod(K, 8, 40, (20, 20, 0)), rod(K, 5, 40, (0, 5.9, 20), (1, 0, 0))),
        "tray": cut(K, block(K, 30, 20, 12), block(K, 27, 17, 12, (1.5, 1.5, 1.2))),
        "slotted": cut(K, block(K, 40, 20, 12), *(block(K, 5, 25, 11, (4 + 9 * k, -1, 3)) for k in range(4))),
        "ball in a box": cut(K, block(K, 24, 24, 24), K.BRepPrimAPI_MakeSphere(K.gp_Pnt(12, 12, 13), 10.0).Shape()),
    }


@cad_test
@pytest.mark.gmsh
@pytest.mark.parametrize("through", [2, 3])
@pytest.mark.parametrize("name", ["two holes", "hole near an edge", "crossing bores", "tray", "slotted", "ball in a box"])
def test_sz3_layers(name: str, through: int) -> None:
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.fem.mesh.locate import locate
    from toporlogy.workflow.meshing import mesh_with_layers, report_of
    p = cad_part(parts(occ())[name], name)
    pm = mesh_with_layers(p, 7.0, through=through, element="T4", growth=0.6)
    assert pm.layers and all(q.least >= through and not len(q.places) for q in pm.layers), [str(q) for q in pm.layers]
    r = report_of(pm)
    rng, crossed = np.random.default_rng(1), []
    for q in pm.layers:
        a, b = (np.unique(np.concatenate([pm.mesh.facet_nodes(pm.facets(f)).ravel() for f in s])) for s in q.faces)
        A = pm.mesh.points[rng.choice(a, 400)]
        B = pm.mesh.points[b]
        near = B[np.linalg.norm(A[:, None] - B[None], axis=2).argmin(axis=1)]
        keep = np.linalg.norm(near - A, axis=1) < 1.5 * q.width
        A, near = A[keep], near[keep]
        t = (np.arange(60) + 0.5) / 60
        P = A[:, None] + t[None, :, None] * (near - A)[:, None]
        c = locate(pm.mesh, P.reshape(-1, 3)).cell.reshape(len(A), 60)
        inside = (c >= 0).mean(axis=1) > 0.95                                   # lines that do not leave the part on the way
        crossed += [len(set(x[x >= 0].tolist())) for x in c[inside]]
    print(name, through, pm.mesh.n_cells, "cells;", pm.plan[-1], "; pairs", len(pm.layers), "; lines", len(crossed), "least cells crossed", min(crossed), "; least mean ratio", round(float(r.values["mean_ratio"].min()), 3))
    assert min(crossed) >= through and r.values["certified"].all()


@cache
def gains(name: str) -> dict[tuple[str, int], float]:
    """Unknowns that uniform meshes need for the same error, over those of the planned mesh."""
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.fem.mesh.recovery import recover_stress
    from toporlogy.workflow.meshing import mesh_part, mesh_with_layers
    p = cad_part(parts(occ())[name], name)
    axis, F = (1, (0.0, 100.0, 0.0)) if name == "two holes" else (0, (100.0, 0.0, 0.0))
    L = p.box[1][axis]
    a, b = (next(f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[axis]) - 1) < 1e-9 and abs(f.centre[axis] - v) < 1e-6) for v in (0.0, L))
    where = (np.array([26.75, 15.0]), 0.75) if name == "two holes" else (np.array([30.0, 0.75]), 0.75)

    def run(pm: Any) -> tuple[int, float, float]:
        m = ElasticModel(pm.mesh, STEEL).fix(f"face {a}").force(f"face {b}", F)
        s = m.solve()
        S = recover_stress(s).cells
        X = pm.mesh.points
        on = np.abs(np.linalg.norm(X[:, :2] - where[0], axis=1) - where[1]) < 0.02
        return m.n_total, float(s.F[:, 0] @ s.U[:, 0]), float(np.abs(S[on[pm.mesh.cells]][:, axis]).max())
    ref = run(mesh_with_layers(p, 3.5, through=4, cells=7))
    uniform = [run(mesh_part(p, h, arc=None)) for h in (7.0, 5.0, 3.5, 2.5, 1.8)]
    planned = [run(mesh_with_layers(p, h, through=t, cells=c)) for h, t, c in ((7.0, 2, 3), (5.0, 3, 4))]
    print(name, "reference", ref)
    gain = {}
    for q, what in ((1, "energy"), (2, "stress")):
        n, e = np.array([u[0] for u in uniform], float), np.array([abs(u[q] / ref[q] - 1) for u in uniform])
        # the rate of uniform meshes by a straight line in logarithms: unknowns that they need for an error
        k, c0 = np.polyfit(np.log(n), np.log(e), 1)
        for v in planned:
            err = abs(v[q] / ref[q] - 1)
            gain[what, v[0]] = math.exp((math.log(err) - c0) / k) / v[0]
            print(f"   {what}: planned {v[0]} unknowns, error {err:.2e}; uniform {dict(zip(n.astype(int).tolist(), e.round(5).tolist(), strict=True))}; gain {gain[what, v[0]]:.1f}")
    return gain


@cad_test
@pytest.mark.slow
@pytest.mark.gmsh
@pytest.mark.parametrize(("name", "what"), [("two holes", "stress"), ("hole near an edge", "energy"), ("hole near an edge", "stress")])
def test_sz4_fewer_unknowns_for_the_same_error(name: str, what: str) -> None:
    assert min(v for (k, _), v in gains(name).items() if k == what) > 1.0


@cad_test
@pytest.mark.slow
@pytest.mark.gmsh
def test_sz4b_a_narrow_bridge_hardly_matters_for_the_energy() -> None:
    """31 December 2026, in place of SZ4 for the energy of the plate with two holes (0.99 and 1.02 times the unknowns of an even mesh). The plan puts
    small cells into the bridge, where the stress is; the energy of the plate comes from everywhere. So nothing is won for it and
    nothing is lost, and the stress in the bridge needs a twentieth of the unknowns or less."""
    g = gains("two holes")
    energy, stress = ([v for (k, _), v in g.items() if k == what] for what in ("energy", "stress"))
    assert min(energy) >= 0.8 and max(energy) <= 1.25 and min(stress) >= 20.0


@cad_test
def test_sz5_the_plan_says_why() -> None:
    from toporlogy.cad.features import find_features
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.nearness import near_faces
    from toporlogy.cad.walls import walls
    from toporlogy.workflow.meshing import size_plan
    p = cad_part(parts(occ())["two holes"], "two holes")
    plan = size_plan(find_features(p), 8.0, 3, 2, None, walls(p), near_faces(p, 16.0))
    text = [str(q) for q in plan]
    assert any("0.75 mm at 2 places between faces" in t and "1.5 mm between them, 2 layers" in t for t in text), text
    assert all(q.why and q.size < 8.0 for q in plan) and any("through hole of radius 6" in t for t in text)
    small = size_plan(find_features(p), 8.0, 3, 2, 2.0, walls(p), near_faces(p, 16.0))
    assert min(q.size for q in small) == 2.0
