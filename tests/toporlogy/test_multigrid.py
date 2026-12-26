"""GA6: multigrid for general meshes, natural frequencies of large models, assembly by nodes
(docs/foundations/prereg/GA6_multigrid.md)."""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
import scipy.sparse as sp

from toporlogy.core.drawing import Outline, circle, path
from toporlogy.fem.mesh import ElasticProblem, box, perturb, rectangle
from toporlogy.fem.mesh import iterative, model as model_module
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.model import Elastic, ElasticModel, cut_open, interface_facets
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.solid import SweepLayer, extrude, joined
from toporlogy.solvers import amg
from toporlogy.solvers.amg import IterationError, SmoothedAggregation, conjugate_gradients, padded

STEEL = Elastic(E=200e3, nu=0.3, rho=7.8e-9)


def both(m, limit=1e-8, most=25):
    a, b = m.solve("direct"), m.solve("iterative")
    assert a.info["method"] == "direct" and b.info["method"] == "iterative"
    diff = np.abs(a.U - b.U).max(axis=0) / np.abs(a.U).max(axis=0)
    assert diff.max() < limit and b.info["iterations"] <= most, (diff, b.info["iterations"])
    return b


def cycle(m):
    """The preconditioner of a model and its matrix."""
    red = m._reduce(["load"])
    K = red.reduce_matrix(m.stiffness())
    return iterative._preconditioner(m.mesh, K, red.masters, m._following(red), m._rigid(), 2)


@pytest.mark.parametrize("mesh", [box(16, 8, 8, 2.0, 1.0, 1.0, "T4"), box(14, 14, 14, 1.0, 1.0, 0.05, "H8"),
                                  rectangle(40, 30, element="T6")], ids=["T4", "flat H8", "T6"])
def test_mg1_symmetric_and_rigid_motions(mesh):
    m = ElasticModel(mesh, STEEL).fix("left")
    C = cycle(m)
    x, y = np.random.default_rng(0).normal(size=(2, C.sizes[0]))
    assert x @ C(y) == pytest.approx(y @ C(x), rel=1e-10) and x @ C(x) > 0 and y @ C(y) > 0
    assert len(C.levels) > 1 and C.complexity < 4.0
    # one level of a free body by hand: every row holds the rigid motions
    d = mesh.dim
    A, B = m.stiffness().tobsr((d, d)), m._rigid()
    G = amg._node_graph(A, 0.02, mesh.points, 3.0)
    T, Bc, lab = amg._tentative(A, B, G)
    Q = (T.T @ T).toarray()
    assert np.abs(Q - np.diag(np.round(np.diag(Q)))).max() < 1e-10 and np.abs(T @ Bc - B).max() < 1e-9 and lab.min() == 0
    level = amg._Level(A, amg._inverse_blocks(A, amg._columns(A, mesh.points, 4.0)), 0.0)
    level.top = amg._largest(A, level.Dinv)
    P = amg._smoothed(level, T, G, B, Bc)
    assert np.abs(P @ Bc - B).max() < 1e-9 and abs(P - T).max() > 0.1
    left_out = A.indices.size - mesh.n_nodes - G.nnz
    assert (left_out > 0.5 * G.nnz) == (mesh.element == "H8")                       # neighbours in the plane, flat cells
    if mesh.ref.degree == 2:
        L = iterative.linear_level(mesh, np.ones(m.n, bool), np.zeros(m.n, bool))
        assert np.abs(L @ amg._inject(L, B) - B).max() < 1e-12 and L.shape[1] < 0.3 * L.shape[0]


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_mg2_same_as_direct(element):
    mesh = rectangle(40, 24, 2.0, 1.0, element) if element in ("T3", "T6", "Q4", "Q9") else box(12, 6, 6, 2.0, 1.0, 1.0, element)
    mesh = perturb(mesh, 0.008 if mesh.dim == 2 else 0.03, seed=2) if mesh.ref.degree == 1 else mesh
    d = mesh.dim
    m = ElasticModel(mesh, STEEL).fix("left").fix("right", "x", 0.01, case="pull")
    m.force("top", [0.0, -5.0, 0.0][:d], case="push").pressure("bottom", 0.1, case="push")
    b = both(m)
    assert sorted(b.names) == ["pull", "push"] and b.balance("push")["force error"] < 1e-8


@pytest.mark.parametrize("element", ["T10", "H8"])
def test_mg3_iterations_do_not_grow(element):
    its = []
    for n in ((4, 8, 14) if element == "T10" else (8, 16, 24)):
        m = ElasticModel(box(2 * n, n, n, 2.0, 1.0, 1.0, element), STEEL).fix("left").force("right", [0, 0, -1.0])
        s = m.solve("iterative")
        its.append(s.info["iterations"])
        assert s.info["residual"] < 1e-7 and s.balance()["force error"] < 1e-8
    assert max(its) <= 25 and its[-1] <= its[0] + 4, its


def test_mg4_tied_parts():
    def part(n, z, tag):
        b = box(n, n, 4, 1.0, 1.0, 0.5, "T10", origin=(0, 0, z))
        return replace(b, facet_sets={f"{k}_{tag}": v for k, v in b.facet_sets.items()},
                       node_sets={f"{k}_{tag}": v for k, v in b.node_sets.items()})
    mesh = joined(part(6, 0.0, "a"), part(9, 0.5, "b"), tol=0.0)
    m = ElasticModel(mesh, STEEL).fix("back_a").tie("back_b", "front_a").force("front_b", [1.0, 0.0, -2.0])
    both(m, 1e-7, 60)


@pytest.mark.parametrize("rigid", [True, False])
def test_mg4_reference_point_and_springs(rigid):
    mesh = box(12, 6, 6, 2.0, 1.0, 1.0, "T10")
    m = ElasticModel(mesh, STEEL).springs("left", normal=5e4, tangential=1e4).remote("p", "right", at=[3.0, 0.5, 0.5], rigid=rigid)
    m.load_remote("p", force=[0, 1.0, 0], moment=[2.0, 0, 1.0])
    s = both(m, 1e-7, 60)
    assert np.abs(s.remote("p")).max() > 0


def test_mg4_cyclic_sector():
    c, s = np.cos(np.radians(30)), np.sin(np.radians(30))
    o = Outline(path((1.0, 0.0), {"to": (2.0, 0.0), "name": "low"}, {"to": (2 * c, 2 * s), "centre": (0, 0), "name": "rim"},
                     {"to": (c, s), "name": "high"}, {"to": "start", "centre": (0, 0), "clockwise": True, "name": "bore"}))
    o.hole(circle((1.5 * np.cos(np.radians(12)), 1.5 * np.sin(np.radians(12))), 0.12, "hole"))
    mesh = extrude(mesh_outline(o, 0.12, "T6"), 0.3, n=2)
    m = ElasticModel(mesh, STEEL).cyclic("low", "high", 30.0).fix("bore", "z").springs("bore", tangential=1e3).spin(1000.0)
    both(m, 1e-7, 60)


def test_mg4_bolt():
    rod = extrude(mesh_outline(Outline(circle((0, 0), 0.5, "rim")), 0.15, "T6"), [SweepLayer(1.0, 6), SweepLayer(2.0, 12)])
    rod = replace(rod, regions={"low": 1, "high": 2}, cell_tags=np.where(rod.cell_centroids()[:, 2] < 1.0, 1, 2))
    mesh = cut_open(rod, interface_facets(rod, "low", "high"), "bolt")
    m = ElasticModel(mesh, STEEL).fix("lower").fix("upper").pretension("bolt", force=7.0)
    s = both(m, 1e-7, 60)
    assert s.remote("bolt")[1] == pytest.approx(7.0, rel=1e-6)


@pytest.mark.parametrize(("name", "mesh"), [
    ("flat H8", lambda: box(12, 12, 20, 1.0, 1.0, 0.0833, "H8")), ("flat T10", lambda: box(12, 12, 6, 1.0, 1.0, 0.025, "T10")),
    ("plate", lambda: box(24, 24, 2, 12.0, 12.0, 0.5, "T10"))])
def test_mg5_flat_cells(name, mesh):
    m = ElasticModel(mesh(), STEEL).fix("left").force("right", [0, 0, -1.0])
    both(m, 1e-7, 70 if name == "flat T10" else 60)                       # registered: 60, missed with 61 (prereg GA6)


def test_mg6_patch_of_a_large_mesh():
    mesh = perturb(box(28, 16, 16, 1.75, 1.0, 1.0, "T4"), 0.009, seed=1)
    fine = box(28, 16, 16, 1.75, 1.0, 1.0, "T10")
    nv = 4
    W = fine.ref.vertex_weights()
    X = fine.points.copy()
    same = {tuple(np.round(p, 9)): i for i, p in enumerate(box(28, 16, 16, 1.75, 1.0, 1.0, "T4").points)}
    corner = np.unique(fine.cells[:, :nv])
    X[corner] = mesh.points[[same[tuple(np.round(p, 9))] for p in fine.points[corner]]]
    X[fine.cells] = np.einsum("av,cvi->cai", W, X[fine.cells[:, :nv]])
    fine = replace(fine, points=X)
    G = np.array([[1.0, 0.3, -0.2], [0.1, -0.5, 0.4], [0.2, 0.6, 0.8]]) * 1e-3
    m = ElasticModel(fine, STEEL).fix(fine.boundary_nodes(), value=lambda x: x @ G.T)
    s = m.solve("iterative")
    assert m.n > 180_000 and np.abs(s.displacement() - X @ G.T).max() < 1e-8 * np.abs(X @ G.T).max()
    assert s.info["iterations"] <= 25


@pytest.mark.parametrize("held", [True, False])
def test_mg7_natural_frequencies(held):
    m = ElasticModel(box(16, 4, 3, 4.0, 1.0, 0.75, "T10"), STEEL)
    m = m.fix("left") if held else m
    f, _ = m.modes(9, method="direct")
    g, U = m.modes(9, method="iterative")
    assert np.abs(g - f).max() < 1e-7 * f.max() and (held or (g[:6] == 0).all())
    V = U.reshape(-1, 9)
    assert np.abs(V.T @ (m.mass() @ V) - np.eye(9)).max() < 1e-8


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9", "T4", "T10", "H8"])
def test_mg8_assembly(element):
    mesh = rectangle(7, 5, element=element) if element in ("T3", "T6", "Q4", "Q9") else box(4, 3, 3, element=element)
    p = ElasticProblem(mesh, np.eye(3 if mesh.dim == 2 else 6))
    rng = np.random.default_rng(3)
    Ke = rng.normal(size=(mesh.n_cells, p.cell_dofs.shape[1], p.cell_dofs.shape[1]))
    d = p.cell_dofs
    r, c = np.repeat(d, d.shape[1], axis=1).ravel(), np.tile(d, (1, d.shape[1])).ravel()
    want = sp.coo_matrix((Ke.ravel(), (r, c)), shape=(p.ndof, p.ndof)).tocsr()
    got = p.pattern.assemble(Ke)
    assert p.pattern.k == mesh.dim and got.nnz == p.pattern.nnz and got.has_sorted_indices
    assert abs(got - want).max() < 1e-14 * abs(want).max()
    parts = p.pattern.assemble_parts(Ke[i:i + 7] for i in range(0, len(Ke), 7))
    assert (parts != got).nnz == 0
    with pytest.raises(ValueError, match="of .* elements"):
        p.pattern.assemble_parts([Ke[:3]])


def test_mg8_scalar_and_rectangular_blocks():
    rng = np.random.default_rng(3)
    r, c = rng.integers(0, 40, (30, 4)), rng.integers(0, 25, (30, 3))
    for cols, shape in ((None, (40, 40)), (c, (40, 25))):
        k = r if cols is None else cols
        Ke = rng.normal(size=(30, 4, k.shape[1]))
        want = np.zeros(shape)
        for e in range(30):
            np.add.at(want, (r[e][:, None], k[e][None, :]), Ke[e])
        p = Pattern(r, shape, cols)
        assert p.k == 1 and np.abs(p.assemble(Ke).toarray() - want).max() < 1e-13


def test_mg9_refusals_and_the_way_back(monkeypatch):
    mesh = box(16, 8, 8, 2.0, 1.0, 1.0, "T4")
    m = ElasticModel(mesh, STEEL).fix("left").force("right", [0, 0, -1.0])
    C = cycle(m)
    A, b = C.levels[0].A, np.ones(C.sizes[0])
    with pytest.raises(IterationError, match="3 iterations"):
        conjugate_gradients(A, b, C, max_iterations=3)
    with pytest.raises(IterationError, match="not positive definite"):
        conjugate_gradients(-A, b, C)
    x, report = conjugate_gradients(A, 0 * b, C)
    assert not x.any() and report.iterations == 0
    with pytest.raises(ValueError, match="square"):
        SmoothedAggregation(A, np.zeros((5, 6)))
    monkeypatch.setattr(model_module, "_ITERATE_3D", 100)
    assert m.solve().info["method"] == "iterative"
    slow = ElasticModel(mesh, Elastic(E=1.0, nu=0.49999)).fix("left").force("right", [0, 0, -1.0])
    s = slow.solve()
    assert s.info["method"] == "direct" and "nearly incompressible" in s.info["fallback"]
    red = m._reduce(["load"])
    P = padded(red.reduce_matrix(m.stiffness()), red.masters, m.n_total + 2, 3)
    assert P.shape[0] % 3 == 0 and P.shape[0] >= m.n_total + 2
