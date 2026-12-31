"""One report on the quality of a mesh, with places (docs/foundations/prereg/GP_G7b_mesh_report.md)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
from _cad_samples import cad_test
from test_mixed_cells import grid, inside, raised

from toporlogy.fem.mesh.blocks import BlockMesh
from toporlogy.fem.mesh.cells import cell_kind
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.mesh_report import BadMesh, interpolation_constant, mesh_report, skewness
from toporlogy.fem.mesh.quality import determinant_bound, ideal_jacobian, quality_from_nodes

FLAT = ("T3", "T6", "Q4", "Q8", "Q9")
SOLID = ("T4", "T10", "W6", "W15", "W18", "P5", "P13", "P14", "H8", "H20", "H27")


def regular(kind: str) -> np.ndarray:
    e = cell_kind(kind)
    return np.asarray(e.nodes @ ideal_jacobian(e).T)


def some(kind: str, n: int, move: float, rng: Any) -> np.ndarray:
    """Regular cells with moved nodes, turned and scaled."""
    e = cell_kind(kind)
    X = regular(kind)[None] + rng.uniform(-move, move, (n, e.n_nodes, e.dim))
    Q = np.linalg.qr(rng.normal(size=(n, e.dim, e.dim)))[0]
    Q[np.linalg.det(Q) < 0, :, 0] *= -1
    return np.asarray(X @ Q * rng.uniform(0.1, 10, (n, 1, 1)))


def test_qr1_regular_cells_and_closed_forms() -> None:
    for k in (*FLAT, *SOLID):
        q = quality_from_nodes(cell_kind(k), regular(k)[None])
        assert q.mean_ratio_min[0] == pytest.approx(1.0, abs=1e-12) and q.certified[0], k
        assert skewness(cell_kind(k), regular(k)[None])[0] < 1e-12
        if k not in ("T4", "T10", "T3", "T6", "W6", "W15", "W18"):
            assert q.scaled_jacobian_min[0] == pytest.approx(1.0, abs=1e-12)
    # triangles: right 45-45-90: (90 − 60)/120 and (60 − 45)/60; flat with the height a over the base 1
    T = cell_kind("T3")
    assert skewness(T, np.array([[[0, 0], [1, 0], [0, 1]]], float))[0] == pytest.approx(0.25, abs=1e-12)
    a = 0.05
    top = 180 - 2 * math.degrees(math.atan(2 * a))
    assert skewness(T, np.array([[[0, 0], [1, 0], [0.5, a]]], float))[0] == pytest.approx(
        max((top - 60) / 120, 1 - (180 - top) / 2 / 60), abs=1e-12)
    # a sheared square and brick: angles 90° ± φ; the normal of the sheared face against the line of the middles
    phi = math.radians(25)
    m = rectangle(4, 4, 1.0, 1.0, "Q4")
    m.points[:, 0] += math.tan(phi) * m.points[:, 1]
    r = mesh_report(m)
    assert np.allclose(r.values["skewness"], 25 / 90, atol=1e-12)
    b = box(4, 4, 4, 1.0, 1.0, 1.0, "H8")
    assert np.allclose(mesh_report(b).values["orthogonality"], 1.0, atol=1e-12)
    b.points[:, 0] += math.tan(phi) * b.points[:, 1]
    r = mesh_report(b)
    assert np.allclose(r.values["orthogonality"], math.cos(phi), atol=1e-12) and np.allclose(r.values["skewness"], 25 / 90, atol=1e-12)
    assert np.allclose(r.values["scaled_jacobian"], math.cos(phi), atol=1e-12)


@pytest.mark.parametrize("kind", [*FLAT, *SOLID])
def test_qr2_the_constant_of_interpolation(kind: str) -> None:
    from itertools import combinations_with_replacement

    from toporlogy.fem.mesh.mesh_report import _interpolation
    from toporlogy.fem.mesh.quadrature import rule
    rng, e = np.random.default_rng(6), cell_kind(kind)
    d, r = e.dim, e.degree
    straight = some(kind, 6, 0.0, rng) @ (np.eye(d) + 0.4 * rng.uniform(-1, 1, (6, d, d)))
    for X, degree in ((straight, 2 * r + 3), (some(kind, 6, 0.15 if r == 1 else 0.05, rng), 4 * r + 2)):
        C = interpolation_constant(e, X)
        q = rule(e.cell, degree)                             # affine cells: exact, by other points; the others: the same
        powers = [np.array([c.count(i) for i in range(d)]) for k in (r, r + 1) for c in combinations_with_replacement(range(d), k)]
        for P, c in zip(X, C, strict=True):
            P = P - P.mean(axis=0)
            J = np.einsum("ni,qnj->qij", P, e.grad(q.points))
            w = np.abs(np.linalg.det(J)) * q.weights
            G = np.einsum("qnj,qji->qni", e.grad(q.points), np.linalg.inv(J))
            x, V = e.shape(q.points) @ P, w.sum()
            h = V ** (1 / d)
            E = []
            for p in powers:
                own = np.einsum("n,qni->qi", np.prod(P ** p, axis=1), G)
                g = np.stack([p[i] * np.prod(x ** np.maximum(p - np.eye(d, dtype=int)[i], 0), axis=1) for i in range(d)], axis=1)
                E.append(g - own)
            A = np.einsum("kqi,lqi,q->kl", E, E, w)
            # u = Σ c_p x^p: Σ_k h^(2k−2) |D^k u(0)|² = Σ_p h^(2|p|−2) |p|!/p! (p! c_p)²
            s = np.array([V * h ** (2 * p.sum() - 2) * math.factorial(p.sum()) * np.prod([math.factorial(v) for v in p]) for p in powers])
            v = rng.normal(size=(2000, len(powers))) / np.sqrt(s)
            assert np.sqrt(np.einsum("ni,ij,nj->n", v, A, v) / (v ** 2 @ s)).max() <= c * (1 + 1e-9)
            top = np.linalg.eigvalsh(A / np.sqrt(np.outer(s, s)))[-1]
            assert math.sqrt(top) == pytest.approx(c, rel=1e-9)
    fine = _interpolation(e, X, 10 * r)
    print(kind, "largest change by finer points", np.abs(C / fine - 1).max())
    assert np.allclose(C, fine, rtol=1e-4, atol=0)
    if kind in ("Q4", "H8"):
        assert interpolation_constant(e, regular(kind)[None])[0] == pytest.approx(1 / math.sqrt(12), rel=1e-12)


@pytest.mark.parametrize("kind", [*FLAT, *SOLID])
def test_qr3_the_certificate(kind: str) -> None:
    rng, e = np.random.default_rng(8), cell_kind(kind)
    X = some(kind, 200, 0.45 if e.degree == 1 else 0.2, rng)
    if e.cell == "tri":
        x = rng.dirichlet([1, 1, 1], 4000)[:, 1:]
    else:
        x = inside(e.cell, 4000, rng)
    det = np.linalg.det(np.einsum("eni,qnj->eqij", X, e.grad(x)))
    size, really, counts = np.abs(det).max(axis=1), det.min(axis=1) > 0, []
    for levels in (0, 1, 2, 3):
        low = determinant_bound(e, X, levels)
        assert np.all(low <= det.min(axis=1) + 1e-12 * size) and not np.any((low > 0) & ~really)
        counts.append(int((low > 0).sum()))
    print(kind, f"{really.sum()} of 200 cells positive at all places; certified without cuts and with 1, 2, 3: {counts}")
    assert counts == sorted(counts)


def test_qr4_against_vtk() -> None:
    vtk = pytest.importorskip("vtk")
    from toporlogy.fem.mesh.files import _VTK
    rng = np.random.default_rng(12)
    setter = {"T3": "SetTriangleQualityMeasureTo", "Q4": "SetQuadQualityMeasureTo", "T4": "SetTetQualityMeasureTo",
              "H8": "SetHexQualityMeasureTo", "W6": "SetWedgeQualityMeasureTo", "P5": "SetPyramidQualityMeasureTo"}
    # (kind, measure of the report, theirs, how theirs reads)
    same: list[tuple[str, str, Any]] = [(k, "skewness", "EquiangleSkew") for k in setter] + [("T4", "mean_ratio", "Shape"), ("T3", "mean_ratio", "Shape"), ("H8", "scaled_jacobian", "ScaledJacobian")]
    same += [(k, "edge_ratio", "EdgeRatio") for k in ("T3", "Q4", "T4", "H8", "W6")]
    for kind, name, theirs in same:
        e = cell_kind(kind)
        X = some(kind, 300, 0.2, rng)
        P = np.zeros((300 * e.n_nodes, 3))
        P[:, :e.dim] = X.reshape(-1, e.dim)
        g, pts = vtk.vtkUnstructuredGrid(), vtk.vtkPoints()
        pts.SetDataTypeToDouble()
        for p in P:
            pts.InsertNextPoint(*p.tolist())
        g.SetPoints(pts)
        for c in range(300):
            ids = vtk.vtkIdList()
            for i in range(e.n_nodes):
                ids.InsertNextId(c * e.n_nodes + i)
            g.InsertNextCell(_VTK[kind], ids)
        f = vtk.vtkMeshQuality()
        f.SetInputData(g)
        getattr(f, setter[kind] + theirs)()
        f.Update()
        v = f.GetOutput().GetCellData().GetArray("Quality")
        its = np.array([v.GetValue(i) for i in range(300)])
        m = BlockMesh(P, {kind: np.arange(len(P)).reshape(300, -1)})
        mine = mesh_report(m).values[name] if name != "scaled_jacobian" else \
            np.array([np.linalg.det(J / np.linalg.norm(J, axis=1, keepdims=True)).min() for J in np.einsum("eni,qnj->eqij", X, e.grad(e.nodes))])
        if kind == "H8" and name == "edge_ratio":     # VTK 9.7: its longest edge is looked for among the first six of twelve
            from toporlogy.fem.mesh.kernels import _CELL_EDGES
            L = np.stack([np.linalg.norm(X[:, a] - X[:, b], axis=1) for a, b in _CELL_EDGES["hex"]], axis=1)
            first = L.argmax(axis=1) < 6
            assert 100 < first.sum() < 200 and np.all(its[~first] < mine[~first] - 1e-6)
            its, mine = its[first], mine[first]
        off = np.abs(mine - its).max()
        print(kind, name, "largest difference", off)
        assert off < 1e-6, (kind, name, mine[:4], its[:4])


@pytest.mark.gmsh
def test_qr4_the_least_determinant_of_gmsh(tmp_path: Any) -> None:
    gmsh = pytest.importorskip("gmsh")
    from toporlogy.fem.mesh.files import _GMSH_CODE, write_blocks
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    rng = np.random.default_rng(14)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        for kind in SOLID:
            e = cell_kind(kind)
            X = some(kind, 60, 0.1, rng)
            m = BlockMesh(X.reshape(-1, 3), {kind: np.arange(X.shape[0] * X.shape[1]).reshape(60, -1)})
            gmsh.open(str(write_blocks(tmp_path / f"{kind}.msh", m)))
            tags, _ = gmsh.model.mesh.getElementsByType(_GMSH_CODE[kind])
            least = np.array(gmsh.model.mesh.getElementQualities(tags, "minDetJac"))
            low = determinant_bound(e, X, 2)
            x = inside(e.cell, 3000, rng)
            its = np.array(gmsh.model.mesh.getJacobians(_GMSH_CODE[kind], x.ravel())[1]).reshape(60, -1)
            size = np.abs(its).max(axis=1)
            assert np.abs(its - np.linalg.det(np.einsum("eni,qnj->eqij", X, e.grad(x)))).max() < 1e-10 * size.max()
            seen = its.min(axis=1)
            print(kind, "bound − gmsh", ((low - least) / size).max(), "gmsh − its own samples", ((least - seen) / size).max())
            assert np.all(low <= seen + 1e-6 * size), kind
            if kind in ("P13", "P14"):             # gmsh 5.0.0: what it calls the least is above its own determinant inside
                assert ((least - seen) / size).max() > 0.01
            else:
                assert np.all(low <= least + 1e-6 * size) and np.all(least <= seen + 1e-6 * size), kind
            gmsh.clear()
    finally:
        gmsh.finalize()


def test_qr5_planted_cells() -> None:
    rng = np.random.default_rng(3)
    m = raised(grid(12, "mixed", 0.05, 2), 1)
    X, cells = m.points.copy(), {k: v.copy() for k, v in m.cells.items()}
    # apart from the mesh: a tetrahedron that is flat with regular faces, a needle, one that is inverted
    far = np.array([5.0, 0, 0])
    flat = np.array([[1, 0, -1e-4], [0, 1, 1e-4], [-1, 0, -1e-4], [0, -1, 1e-4]]) * 0.05 + far
    needle = np.array([[0, 0, 0], [1, 0, 0], [0, 0.002, 0], [0, 0, 0.002]]) + 2 * far
    turned = np.array([[0, 0, 0], [0, 0.1, 0], [0.1, 0, 0], [0, 0, 0.1]]) + 3 * far
    n, n4 = len(X), len(cells["T4"])
    X = np.concatenate([X, flat, needle, turned])
    cells["T4"] = np.concatenate([cells["T4"], n + np.arange(12).reshape(3, 4)])
    q = BlockMesh(X, cells)
    keep = q.points.copy(), {k: v.copy() for k, v in q.cells.items()}
    r = mesh_report(q)
    assert {b.cell for b in r.worst("mean_ratio", 3)} == {n4, n4 + 1, n4 + 2}
    assert r.worst("mean_ratio", 1)[0].cell == n4 + 2 and r.worst("mean_ratio", 1)[0].value < 0 < r.worst("mean_ratio", 2)[1].value
    assert r.worst("edge_ratio", 1)[0].cell == n4 + 1 and r.worst("edge_ratio", 1)[0].value == pytest.approx(500, rel=1e-3)
    assert r.worst("approximation", 1)[0].cell == n4                                      # the flat one, far before the needle
    assert np.allclose(r.worst("approximation", 1)[0].place, far, atol=1e-9)
    assert [b.cell for b in r.beyond("certified", 1.0)] == [n4 + 2]
    assert r.worst("skewness", 3)[0].cell in (n4, n4 + 1) and r.values["skewness"][(r.kinds == "T4") & (r.cells == n4)][0] > 0.99
    assert r.values["scaled_jacobian"][(r.kinds == "T4") & (r.cells == n4)][0] < 1e-3
    with pytest.raises(BadMesh, match=r"3 cell\(s\) with mean_ratio below 0.05: T4 .* at \(15") as err:
        r.require(mean_ratio=0.05, certified=True)
    assert {b.cell for b in err.value.cells} == {n4, n4 + 1, n4 + 2}
    assert r.require(mean_ratio=-1.0) is r
    assert np.array_equal(q.points, keep[0]) and all(np.array_equal(q.cells[k], keep[1][k]) for k in keep[1])
    # one moved node inside the mesh: all its cells come first, at its place
    Y = m.points.copy()
    k = int(np.linalg.norm(Y - 0.5, axis=1).argmin())
    Y[k] += 0.055 * rng.permutation([1.0, 1.0, 0.2])
    r2 = mesh_report(BlockMesh(Y, m.cells))
    own = {(b, int(c)) for b, v in m.cells.items() for c in np.flatnonzero((v == k).any(axis=1))}
    worst = r2.worst("mean_ratio", 3)
    assert all((b.kind, b.cell) in own for b in worst) and np.linalg.norm(np.array(worst[0].place) - Y[k]) < 0.1
    text = "\n".join(r.lines())
    assert "cells: " in text and "mean_ratio" in text and "T4 " in text


def test_qr6_facets_on_a_cylinder() -> None:
    """A tube of H8 and of H27 cells against the cylinder: the sagitta of a chord and of a parabola through three points."""
    n, R = 24, 10.0
    b = box(3, n, 2, 1.0, 1.0, 5.0, "H8")
    t, rad = 0.5 * math.pi * b.points[:, 1], R - 2.0 + 2.0 * b.points[:, 0]
    m = BlockMesh(np.stack([rad * np.cos(t), rad * np.sin(t), b.points[:, 2]], axis=1), {"H8": b.cells})
    assert mesh_report(m).values["certified"].all()

    def true(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        s = np.hypot(X[:, 0], X[:, 1])
        return s - R, np.column_stack([X[:, :2] / s[:, None], np.zeros(len(X))])
    phi = 0.5 * math.pi / n / 2
    m.facet_sets["outside"] = m.facets_where(lambda X: np.abs(np.hypot(X[:, 0], X[:, 1]) - R) < 1e-9)
    r = mesh_report(m, {"outside": true})
    size = math.sqrt(2 * R * math.sin(phi) * 2.5)                                       # one of the places is the middle
    assert r.border["gap"].max() == pytest.approx(R * (1 - math.cos(phi)) / size, rel=1e-3)
    assert np.all(r.border["tilt"] < math.degrees(phi)) and np.all(r.border["tilt"] > 0.6 * math.degrees(phi))
    q = m.second_degree()
    on = np.unique(np.concatenate([x.ravel() for x in (q.nodes_on(q.facet_sets["outside"]),)]))
    s = np.hypot(q.points[on, 0], q.points[on, 1])
    q.points[on, :2] *= (R / s)[:, None]
    r2 = mesh_report(q, {"outside": true})
    assert r2.border["gap"].max() < 0.02 * r.border["gap"].max() and r2.border["tilt"].max() < 0.1 * r.border["tilt"].max()


@cad_test
@pytest.mark.gmsh
def test_qr6_facets_and_the_cad_faces() -> None:
    from _cad_samples import box as block
    from _cad_samples import cut, rod

    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.workflow.meshing import mesh_part, report_of
    K = occ()
    part = cad_part(cut(K, block(K, 40, 30, 10), rod(K, 6.0, 10, (20, 15, 0))))
    gaps = {}
    for element in ("T4", "T10"):
        pm = mesh_part(part, 4.0, element=element, arc=30.0)
        r = report_of(pm)
        gaps[element] = float(r.border["gap"].max())
        assert r.values["certified"].all() and "gap" in "\n".join(r.lines())
    print("largest distance over size", gaps)
    assert 1e-3 < gaps["T4"] < 0.2 and gaps["T10"] < 0.1 * gaps["T4"]
    # a node moved off the surface
    k = int(pm.mesh.facet_nodes(pm.facets(0))[7][0])
    pm.mesh.points[k] += 0.3
    r2 = report_of(pm)
    assert r2.worst("gap", 1)[0].value > 10 * gaps["T10"] and np.linalg.norm(np.array(r2.worst("gap", 1)[0].place) - pm.mesh.points[k]) < 4.0
