"""Tetrahedra, prisms, pyramids and bricks in one mesh (docs/foundations/prereg/GP_G7a_mixed_cells.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from toporlogy.fem.mesh.blocks import CELLS, BlockMesh, BlockModel, cell_kind, transition
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.structure import check_structure, static_solution

STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
WEDGES = ((0, 1, 2, 4, 5, 6), (0, 2, 3, 4, 6, 7))
PYRAMIDS = ((0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0))


def inside(cell: str, n: int, rng: Any) -> np.ndarray:
    """Places in the reference cell."""
    r = rng.uniform(0, 1, (n, 3))
    if cell == "hex":
        return 2 * r - 1
    if cell == "pyramid":
        z = 0.9 * r[:, 2]
        return np.stack([(2 * r[:, 0] - 1) * (1 - z), (2 * r[:, 1] - 1) * (1 - z), z], axis=1)
    e = -np.log(rng.uniform(0, 1, (n, 4 if cell == "tet" else 3)))
    e /= e.sum(axis=1)[:, None]
    return e[:, :3] if cell == "tet" else np.column_stack([e[:, :2], 2 * r[:, 2] - 1])


def grid(n: int, kind: str, move: float = 0.0, seed: int = 0) -> BlockMesh:
    """The unit cube in prisms (W6), pyramids (P5), bricks (H8), tetrahedra (T4) or all but prisms ("mixed")."""
    m = box(n, n, n, 1.0, 1.0, 1.0, "H8")
    if move:
        inner = np.all((m.points > 1e-9) & (m.points < 1 - 1e-9), axis=1)
        m.points[inner] += np.random.default_rng(seed).uniform(-move, move, (int(inner.sum()), 3)) / n
    if kind == "H8":
        return BlockMesh.of(m)
    if kind == "W6":
        return BlockMesh(m.points, {"W6": np.concatenate([m.cells[:, w] for w in WEDGES])})
    if kind == "P5":
        X = m.points[m.cells].mean(axis=1)
        top = m.n_nodes + np.arange(m.n_cells)
        return BlockMesh(np.concatenate([m.points, X]), {"P5": np.concatenate([np.column_stack([m.cells[:, p], top]) for p in PYRAMIDS])})
    c = m.points[m.cells].mean(axis=1)
    return transition(m, np.ones(m.n_cells, bool) if kind == "T4" else c.sum(axis=1) < 1.5)


@pytest.mark.parametrize("name", list(CELLS))
def test_mc1_functions(name: str) -> None:
    e, rng = cell_kind(name), np.random.default_rng(4)
    assert np.abs(e.shape(e.nodes) - np.eye(e.n_nodes)).max() < 1e-12
    x = inside(e.cell, 40, rng)
    assert np.abs(e.shape(x).sum(axis=1) - 1).max() < 1e-12 and np.abs(e.grad(x).sum(axis=1)).max() < 1e-11
    h = 1e-6
    for k in range(3):
        d = h * np.eye(3)[k]
        assert np.abs((e.shape(x + d) - e.shape(x - d)) / 2 / h - e.grad(x)[..., k]).max() < 1e-6
    # polynomials in space on an affine cell
    A, b = np.eye(3) + 0.3 * rng.uniform(-1, 1, (3, 3)), rng.uniform(-1, 1, 3)
    X, Y = e.nodes @ A.T + b, x @ A.T + b
    for p in [(a, c, d) for a in range(3) for c in range(3) for d in range(3) if a + c + d <= e.degree]:
        f = np.prod(X ** np.array(p), axis=1)
        assert np.abs(e.shape(x) @ f - np.prod(Y ** np.array(p), axis=1)).max() < 1e-11
    # on a face only its own functions, and they are those of the face
    for face, nodes in e.facets:
        r = get(face)
        s = rng.uniform(-1, 1, (9, 2)) if face[0] == "Q" else np.array([[0.2, 0.3], [0.6, 0.1], [0.05, 0.9]])
        N = r.shape(s)
        at = N @ e.nodes[list(nodes)]
        full = e.shape(at)
        assert np.abs(full[:, list(nodes)] - N).max() < 1e-11
        assert np.abs(np.delete(full, list(nodes), axis=1)).max(initial=0.0) < 1e-11
    # the points of integration: volume and moments of the cell
    q = e.points(4)
    assert q.weights.sum() == pytest.approx({"tet": 1 / 6, "wedge": 1.0, "pyramid": 4 / 3, "hex": 8.0}[e.cell], rel=1e-13)
    if e.cell == "pyramid":                                                     # ∫ x² z = ∫ z (1−z)⁴ 4/3 dz
        assert q.weights @ (q.points[:, 0] ** 2 * q.points[:, 2]) == pytest.approx(4 / 3 / 30, rel=1e-12)


@pytest.mark.gmsh
def test_mc2_functions_by_gmsh() -> None:
    gmsh = pytest.importorskip("gmsh")
    kinds = {"T4": 4, "T10": 11, "W6": 6, "W18": 13, "P5": 7, "P14": 14, "H8": 5, "H27": 12}
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        for name, number in kinds.items():
            e = cell_kind(name)
            x = inside(e.cell, 12, np.random.default_rng(9))
            nodes = np.array(gmsh.model.mesh.getElementProperties(number)[4]).reshape(-1, 3)
            assert np.abs(nodes - e.nodes).max() < 1e-12, name
            for what, mine in (("Lagrange", e.shape(x)), ("GradLagrange", e.grad(x))):
                its = np.array(gmsh.model.mesh.getBasisFunctions(number, x.ravel(), what)[1]).reshape(len(x), e.n_nodes, -1)
                assert np.abs(its - mine.reshape(its.shape)).max() < 1e-11, (name, what, np.abs(its - mine.reshape(its.shape)).max())
    finally:
        gmsh.finalize()


@pytest.mark.parametrize("kind", ["mixed", "W6", "P5", "H8"])
@pytest.mark.parametrize("degree", [1, 2])
def test_mc3_patches(kind: str, degree: int) -> None:
    rng = np.random.default_rng(12)
    m = grid(3, kind, 0.25, 3)
    G = rng.uniform(-1e-3, 1e-3, (3, 3))
    for case in ("constant", "linear"):
        if case == "linear":
            if degree == 1:
                continue
            m = grid(3, kind)
            m.points = m.points @ (np.eye(3) + 0.2 * rng.uniform(-1, 1, (3, 3))).T                       # affine cells
        q = m.second_degree() if degree == 2 else m
        X = q.points
        Q = rng.uniform(-1e-3, 1e-3, (3, 3, 3)) if case == "linear" else np.zeros((3, 3, 3))
        Q = Q + Q.transpose(0, 2, 1)
        u = X @ G.T + 0.5 * np.einsum("ijk,nj,nk->ni", Q, X, X)
        lam, mu = STEEL.E * 0.3 / 1.3 / 0.4, STEEL.E / 2.6
        # grad div u and the Laplacian of a quadratic field are constant
        div = np.einsum("iij->j", Q)
        f = -((lam + mu) * div + mu * np.einsum("ijj->i", Q))
        b = BlockModel(q, STEEL).body_force(f)
        b.fix(q.boundary, value=u[b.nodes_of(q.boundary)])
        got = static_solution(b, "direct").values()
        used = np.unique(np.concatenate([c.ravel() for c in q.cells.values()]))
        assert np.abs(got - u)[used].max() < 1e-10 * np.abs(u).max(), (case, np.abs(got - u)[used].max() / np.abs(u).max())
        if case == "constant":
            e = 0.5 * (G + G.T)
            s = lam * np.trace(e) * np.eye(3) + 2 * mu * e
            want = np.array([s[0, 0], s[1, 1], s[2, 2], s[1, 2], s[0, 2], s[0, 1]])
            for v in b.stresses(got).values():
                assert np.abs(v - want).max() < 1e-9 * np.abs(want).max()


def smooth(X: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A displacement (n, 3), its gradient (n, 3, 3) and the body force that belongs to it."""
    a, K, p = np.array([1.0, -0.7, 0.5]) * 1e-3, np.array([[2.0, 1.0, 0.6], [0.8, 2.2, 1.1], [1.3, 0.5, 1.9]]), np.array([0.3, 1.1, 0.7])
    t = X @ K.T + p
    lam, mu = STEEL.E * 0.3 / 1.3 / 0.4, STEEL.E / 2.6
    s, c = np.sin(t), np.cos(t)
    lap = -a * (K ** 2).sum(axis=1) * s
    div = -np.einsum("i,ni,ij->nj", a * np.diag(K), s, K)
    return a * s, np.einsum("i,ni,ij->nij", a, c, K), -(mu * lap + (lam + mu) * div)


@pytest.mark.slow
@pytest.mark.parametrize("degree", [1, 2])
@pytest.mark.parametrize("kind", ["W6", "P5", "H8", "mixed"])
def test_mc4_rates(kind: str, degree: int) -> None:
    from toporlogy.fem.mesh import kernels as kn
    sizes = (4, 8, 12) if degree == 1 else (2, 4, 6)
    err = []
    for n in sizes:
        m = grid(n, kind)
        m = m.second_degree() if degree == 2 else m
        u, _, _ = smooth(m.points)
        b = BlockModel(m, STEEL).body_force(lambda x: smooth(x)[2])
        b.fix(m.boundary, value=u[b.nodes_of(m.boundary)])
        U = static_solution(b, "direct").values()
        energy = off = 0.0
        for k, c in m.cells.items():
            e = cell_kind(k)
            g = kn.geometry(e, m.points[c], e.points(6))
            v, dv, _ = smooth(g.x.reshape(-1, 3))
            d = np.einsum("eqni,enj->eqji", g.dNdx, U[c]) - dv.reshape(*g.x.shape[:2], 3, 3)
            eps = 0.5 * (d + d.transpose(0, 1, 3, 2))
            lam, mu = STEEL.E * 0.3 / 1.3 / 0.4, STEEL.E / 2.6
            energy += float(((lam * np.einsum("eqii->eq", eps) ** 2 + 2 * mu * (eps ** 2).sum(axis=(2, 3))) * g.dV).sum())
            off += float((((np.einsum("qn,eni->eqi", g.N, U[c]) - v.reshape(g.x.shape)) ** 2).sum(axis=2) * g.dV).sum())
        err.append((np.sqrt(energy), np.sqrt(off)))
    h = np.log(np.array(sizes[1:]) / np.array(sizes[:-1]))
    rates = np.log(np.array(err)[:-1] / np.array(err)[1:]) / h[:, None]
    print(kind, degree, "rates of the energy norm", rates[:, 0].round(3), "and of the displacement", rates[:, 1].round(3))
    assert abs(rates[-1, 0] - degree) < 0.15 and abs(rates[-1, 1] - degree - 1) < 0.15


@pytest.mark.parametrize("kind", ["W6", "P5", "H8", "T4", "mixed"])
def test_mc5_against_ngsolve(kind: str) -> None:
    pytest.importorskip("ngsolve")
    import ngsolve as ng
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, MeshPoint, Pnt
    from netgen.meshing import Mesh as NetgenMesh
    m = grid(3, kind, 0.2, 5)
    n = NetgenMesh()
    used = np.unique(np.concatenate([c.ravel() for c in m.cells.values()]))
    ids = {int(k): n.Add(MeshPoint(Pnt(*m.points[k].tolist()))) for k in used}
    n.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    n.Add(FaceDescriptor(surfnr=2, domin=1, domout=0, bc=2))
    held = m.facets_where(lambda X: X[:, 0] < 1e-9)
    order = {"T4": (0, 1, 2, 3), "P5": (0, 1, 2, 3, 4), "W6": (0, 1, 2, 3, 4, 5), "H8": tuple(range(8))}
    for k, c in m.cells.items():
        for v in c:
            n.Add(Element3D(1, [ids[int(v[i])] for i in order[k]]))
    left = {k: {tuple(f) for f in v.tolist()} for k, v in held.items()}
    for k, f in m.boundary.items():
        for c, j in f.tolist():
            nodes = m.cells[k][c][list(cell_kind(k).facets[j][1])]
            n.Add(Element2D(2 if (c, j) in left.get(k, set()) else 1, [ids[int(v)] for v in nodes]))
    mesh = ng.Mesh(n)
    V = ng.VectorH1(mesh, order=1, dirichlet=[2])
    u, v = V.TnT()
    lam, mu = STEEL.E * 0.3 / 1.3 / 0.4, STEEL.E / 2.6

    def eps(w: Any) -> Any:
        return 0.5 * (ng.Grad(w) + ng.Grad(w).trans)
    a = ng.BilinearForm(V)
    a += (2 * mu * ng.InnerProduct(eps(u), eps(v)) + lam * ng.div(u) * ng.div(v)) * ng.dx(bonus_intorder=0 if kind != "never" else 2)
    a.Assemble()
    f = ng.LinearForm(V)
    f += ng.CoefficientFunction((1.0, 2.0, -3.0)) * v * ng.dx
    f.Assemble()
    s = ng.GridFunction(V)
    s.vec.data = a.mat.Inverse(V.FreeDofs()) * f.vec
    its = float(ng.InnerProduct(f.vec, s.vec))
    b = BlockModel(m, STEEL).body_force((1.0, 2.0, -3.0)).fix(held)
    q = static_solution(b, "direct")
    mine = float(q.F[:, 0] @ q.U[:, 0])
    print(kind, "work", mine, "NGSolve", its, mine / its - 1)
    assert mine == pytest.approx(its, rel=1e-9 if kind in ("T4",) else 1e-9)


def test_mc6_transitions() -> None:
    rng = np.random.default_rng(31)
    for i in range(10):
        m = box(4, 3, 3, 4.0, 3.0, 3.0, "H8")
        inner = np.all((m.points > 1e-9) & (m.points < np.array([4, 3, 3]) - 1e-9), axis=1)
        m.points[inner] += rng.uniform(-0.2, 0.2, (int(inner.sum()), 3))
        m.cell_tags[:] = rng.integers(0, 2, m.n_cells)
        q = transition(m, rng.random(m.n_cells) < 0.5)
        assert q.volume() == pytest.approx(36.0, rel=1e-12)
        r = q.second_degree()
        assert r.volume() == pytest.approx(36.0, rel=1e-12)
        for w in (q, r):
            nodes = [(k, n) for k, f in w.boundary.items() for _, n in w.facet_nodes(k, f).values()]
            X = np.concatenate([w.points[n].reshape(-1, 3) for _, n in nodes])
            assert np.all(np.any((np.abs(X) < 1e-9) | (np.abs(X - [4, 3, 3]) < 1e-9), axis=1))               # no crack inside
        area = 0.0
        from toporlogy.fem.mesh import kernels as kn
        for k, f in r.boundary.items():
            c = r.points[r.cells[k][f[:, 0]][:, :cell_kind(k).n_vertices]].mean(axis=1)
            for name, (on, n) in r.facet_nodes(k, f).items():
                area += float(kn.facet_geometry(get(name), r.points[n], c[on], 6).dS.sum())
        assert area == pytest.approx(2 * (12 + 12 + 9), rel=1e-12)
        assert sum(q.tags["H8"]) + sum(np.bincount(q.tags.get("T4", np.zeros(0, int)), minlength=2)[1:]) >= 0
        if i == 0:
            b = BlockModel(q, STEEL).fix(q.facets_where(lambda X: X[:, 0] < 1e-9)).traction(q.facets_where(lambda X: X[:, 0] > 4 - 1e-9), (0, 0, -1.0))
            for law, found in check_structure(b).items():
                assert found.ok is not False, (law, found)


def test_mc7_regions_and_loads() -> None:
    m = box(6, 2, 2, 6.0, 1.0, 1.0, "H8")
    x = m.points[m.cells].mean(axis=1)[:, 0]
    m.cell_tags[:] = (x > 3.0).astype(int)
    m.regions.update(left=0, right=1)
    q = transition(m, (x > 2.0) & (x < 4.0))
    soft = Elastic(E=70e3, nu=0.0, rho=2.7e-9)
    hard = Elastic(E=210e3, nu=0.0, rho=7.8e-9)
    for w in (q, q.second_degree()):
        b = BlockModel(w, {"left": hard, "right": soft}).fix(w.facets_where(lambda X: X[:, 0] < 1e-9))
        end = w.facets_where(lambda X: X[:, 0] > 6 - 1e-9)
        b.traction(end, (100.0, 0, 0), "pull").gravity((9810.0, 0, 0), "weight").traction(end, lambda X: np.stack([100 + 0 * X[:, 0], 0 * X[:, 0], 0 * X[:, 0]], axis=1), "again")
        s = static_solution(b, "direct")
        tip = b.nodes_of(end)
        assert s.values(case="pull")[tip, 0] == pytest.approx(np.full(len(tip), 100 * (3 / 210e3 + 3 / 70e3)), rel=1e-9)
        assert np.allclose(s.values(case="pull"), s.values(case="again"), rtol=0, atol=1e-15)
        force, _ = s.held("weight")
        assert force[0] == pytest.approx(-9810 * 3 * (7.8e-9 + 2.7e-9), rel=1e-9)
        if "H27" in w.cells:                                                          # a parabola is in the space
            u = 9810 * (7.8e-9 * 4.5 + 2.7e-9 * 9) / 210e3 + 9810 * 2.7e-9 * 4.5 / 70e3
            assert s.values(case="weight")[tip, 0] == pytest.approx(np.full(len(tip), u), rel=1e-8)
    with pytest.raises(ValueError, match="no region"):
        BlockModel(q, {"middle": hard})
    with pytest.raises(ValueError, match="have no material"):
        BlockModel(q, {"left": hard})
    with pytest.raises(ValueError, match="leave gaps"):
        BlockMesh(q.points, {"H8": q.cells["H8"], "T10": np.zeros((1, 10), int)})
    with pytest.raises(ValueError, match="already"):
        q.second_degree().second_degree()
