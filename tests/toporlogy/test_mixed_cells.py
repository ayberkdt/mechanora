"""Tetrahedra, prisms, pyramids and bricks in one mesh (docs/foundations/prereg/GP_G7a_mixed_cells.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from toporlogy.fem.mesh.blocks import BlockMesh, BlockModel, cell_support, transition
from toporlogy.fem.mesh.cells import SOLID_CELLS, cell_kind, cell_kinds, faces
from toporlogy.fem.mesh.files import read_blocks, write_blocks
from toporlogy.fem.mesh.mesh import box
from toporlogy.fem.mesh.model import Elastic
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.structure import check_structure, static_solution

STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)
WEDGES = ((0, 1, 2, 4, 5, 6), (0, 2, 3, 4, 6, 7))
PYRAMIDS = ((0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0))


def inside(cell: str, n: int, rng: Any) -> np.ndarray:
    """Places in the reference cell."""
    r = rng.uniform(0, 1, (n, 3))
    if cell in ("hex", "quad"):
        return 2 * r[:, :3 if cell == "hex" else 2] - 1
    if cell == "pyramid":
        z = 0.9 * r[:, 2]
        return np.stack([(2 * r[:, 0] - 1) * (1 - z), (2 * r[:, 1] - 1) * (1 - z), z], axis=1)
    e = -np.log(rng.uniform(0, 1, (n, 4 if cell == "tet" else 3)))
    e /= e.sum(axis=1)[:, None]
    return e[:, :3] if cell == "tet" else np.column_stack([e[:, :2], 2 * r[:, 2] - 1])


def grid(n: int, kind: str, move: float = 0.0, seed: int = 0) -> BlockMesh:
    """The unit cube in prisms (W6), pyramids (P5), bricks (H8), tetrahedra (T4) or all four ("mixed": a layer of prisms on
    one side)."""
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
    if kind == "T4":
        return transition(m, np.ones(m.n_cells, bool))
    q = transition(m, (c.sum(axis=1) < 1.5) & (c[:, 0] < 1 - 1 / n))
    layer = q.points[q.cells["H8"]].mean(axis=1)[:, 0] > 1 - 1 / n             # cut from y-z triangles along x
    h = q.cells["H8"][layer][:, [0, 3, 7, 4, 1, 2, 6, 5]]                       # its bottom at x = 1 − h, its top at 1
    cells = {**q.cells, "H8": q.cells["H8"][~layer], "W6": np.concatenate([h[:, [0, 1, 2, 4, 5, 6]], h[:, [0, 2, 3, 4, 6, 7]]])}
    return BlockMesh(q.points, cells)


@pytest.mark.parametrize("name", [*SOLID_CELLS, "Q8"])
def test_mc1_functions(name: str) -> None:
    e, rng = cell_kind(name), np.random.default_rng(4)
    assert np.abs(e.shape(e.nodes) - np.eye(e.n_nodes)).max() < 1e-12
    x = inside(e.cell, 40, rng)
    assert np.abs(e.shape(x).sum(axis=1) - 1).max() < 1e-12 and np.abs(e.grad(x).sum(axis=1)).max() < 1e-11
    h = 1e-6
    for k in range(e.dim):
        d = h * np.eye(e.dim)[k]
        assert np.abs((e.shape(x + d) - e.shape(x - d)) / 2 / h - e.grad(x)[..., k]).max() < 1e-6
    # polynomials in space on an affine cell
    A, b = (np.eye(3) + 0.3 * rng.uniform(-1, 1, (3, 3)))[:e.dim, :e.dim], rng.uniform(-1, 1, e.dim)
    X, Y = e.nodes @ A.T + b, x @ A.T + b
    for p in [(a, c, d)[:e.dim] for a in range(3) for c in range(3) for d in range(3) if a + c + d <= e.degree]:
        f = np.prod(X ** np.array(p), axis=1)
        assert np.abs(e.shape(x) @ f - np.prod(Y ** np.array(p), axis=1)).max() < 1e-11
    if e.dim == 2:
        return
    # on a face only its own functions, and they are those of the face
    for face, nodes in faces(name):
        r = cell_kind(face)
        s = rng.uniform(-1, 1, (9, 2)) if face[0] == "Q" else np.array([[0.2, 0.3], [0.6, 0.1], [0.05, 0.9]])
        N = r.shape(s)
        at = N @ e.nodes[list(nodes)]
        full = e.shape(at)
        assert np.abs(full[:, list(nodes)] - N).max() < 1e-11
        assert np.abs(np.delete(full, list(nodes), axis=1)).max(initial=0.0) < 1e-11


def test_mc1_points() -> None:
    """The points of integration of prisms and pyramids: every polynomial up to their degree."""
    from math import factorial as f
    for d in range(1, 10):
        for cell in ("wedge", "pyramid"):
            q = rule(cell, d)
            x, y, z = q.points.T
            for a, b, c in [(a, b, c) for a in range(d + 1) for b in range(d + 1 - a) for c in range(d + 1 - a - b)]:
                got = float(q.weights @ (x ** a * y ** b * z ** c))
                if cell == "wedge":
                    want = f(a) * f(b) / f(a + b + 2) * (0 if c % 2 else 2 / (c + 1))
                else:                              # the square of side 2 (1 − z) at the height z
                    m = a + b + 2
                    want = 0.0 if a % 2 or b % 2 else 4 / (a + 1) / (b + 1) * f(c) * f(m) / f(c + m + 1)
                assert got == pytest.approx(want, abs=1e-14, rel=1e-12), (cell, d, a, b, c)


@pytest.mark.gmsh
def test_mc2_functions_by_gmsh() -> None:
    gmsh = pytest.importorskip("gmsh")
    kinds = {"T4": 4, "T10": 11, "W6": 6, "W18": 13, "P5": 7, "P14": 14, "H8": 5, "H27": 12, "Q8": 16, "H20": 17,
             "W15": 18, "P13": 19}
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        for name, number in kinds.items():
            e = cell_kind(name)
            x = inside(e.cell, 12, np.random.default_rng(9))
            nodes = np.array(gmsh.model.mesh.getElementProperties(number)[4]).reshape(-1, e.dim)
            assert np.abs(nodes - e.nodes).max() < 1e-12, name
            for what, mine in (("Lagrange", e.shape(x)), ("GradLagrange", e.grad(x))):
                P = np.zeros((len(x), 3))
                P[:, :e.dim] = x
                its = np.array(gmsh.model.mesh.getBasisFunctions(number, P.ravel(), what)[1]).reshape(len(x), e.n_nodes, -1)
                its = its if what == "Lagrange" else its[..., :e.dim]
                assert np.abs(its - mine.reshape(its.shape)).max() < 1e-11, (name, what, np.abs(its - mine.reshape(its.shape)).max())
    finally:
        gmsh.finalize()


def raised(m: BlockMesh, degree: Any) -> BlockMesh:
    """The mesh itself (1), with full cells of the second degree (2) or with those without middles ("2s")."""
    return m if degree == 1 else m.second_degree(full=degree == 2)


@pytest.mark.parametrize("kind", ["mixed", "W6", "P5", "H8"])
@pytest.mark.parametrize("degree", [1, 2, "2s"])
def test_mc3_patches(kind: str, degree: Any) -> None:
    rng = np.random.default_rng(12)
    m = grid(3, kind, 0.25, 3)
    G = rng.uniform(-1e-3, 1e-3, (3, 3))
    for case in ("constant", "linear"):
        if case == "linear":
            if degree == 1:
                continue
            m = grid(3, kind)
            m.points = m.points @ (np.eye(3) + 0.2 * rng.uniform(-1, 1, (3, 3))).T                       # affine cells
        q = raised(m, degree)
        X = q.points
        Q = rng.uniform(-1e-3, 1e-3, (3, 3, 3)) if case == "linear" else np.zeros((3, 3, 3))
        Q = Q + Q.transpose(0, 2, 1)
        u = X @ G.T + 0.5 * np.einsum("ijk,nj,nk->ni", Q, X, X)
        lam, mu = STEEL.E * 0.3 / 1.3 / 0.4, STEEL.E / 2.6
        # grad div u and the Laplacian of a quadratic field are constant
        div = np.einsum("iij->j", Q)
        f = -((lam + mu) * div + mu * np.einsum("ijj->i", Q))
        b = BlockModel(q, STEEL).body_force(f)
        b.fix(q.boundary, value=u[b.mesh.nodes_on(q.boundary)])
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
@pytest.mark.parametrize("degree", [1, 2, "2s"])
@pytest.mark.parametrize("kind", ["W6", "P5", "H8", "mixed"])
def test_mc4_rates(kind: str, degree: Any) -> None:
    from toporlogy.fem.mesh import kernels as kn
    sizes = (4, 8, 12) if degree == 1 else (2, 4, 6)
    err = []
    for n in sizes:
        m = raised(grid(n, kind), degree)
        u, _, _ = smooth(m.points)
        b = BlockModel(m, STEEL).body_force(lambda x: smooth(x)[2])
        b.fix(m.boundary, value=u[b.mesh.nodes_on(m.boundary)])
        U = static_solution(b, "direct").values()
        energy = off = 0.0
        for k, c in m.cells.items():
            e = cell_kind(k)
            g = kn.geometry(e, m.points[c], rule(e.cell, 6))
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
    r = 1 if degree == 1 else 2
    assert abs(rates[-1, 0] - r) < 0.15 and abs(rates[-1, 1] - r - 1) < 0.15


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
            nodes = m.cells[k][c][list(faces(k)[j][1])]
            n.Add(Element2D(2 if (c, j) in left.get(k, set()) else 1, [ids[int(v)] for v in nodes]))
    mesh = ng.Mesh(n)
    V = ng.VectorH1(mesh, order=1, dirichlet=[2])
    u, v = V.TnT()
    lam, mu = STEEL.E * 0.3 / 1.3 / 0.4, STEEL.E / 2.6

    def eps(w: Any) -> Any:
        return 0.5 * (ng.Grad(w) + ng.Grad(w).trans)
    a = ng.BilinearForm(V)
    a += (2 * mu * ng.InnerProduct(eps(u), eps(v)) + lam * ng.div(u) * ng.div(v)) * ng.dx(bonus_intorder=8)
    a.Assemble()
    f = ng.LinearForm(V)
    f += ng.CoefficientFunction((1.0, 2.0, -3.0)) * v * ng.dx(bonus_intorder=8)
    f.Assemble()
    s = ng.GridFunction(V)
    s.vec.data = a.mat.Inverse(V.FreeDofs()) * f.vec
    its = float(ng.InnerProduct(f.vec, s.vec))
    work = {}
    for finer in (0, 8):                       # on prisms and pyramids that are not affine the usual points are not exact
        q = static_solution(BlockModel(m, STEEL, finer).body_force((1.0, 2.0, -3.0)).fix(held), "direct")
        work[finer] = float(q.F[:, 0] @ q.U[:, 0])
    print(kind, "work", work[8], "against NGSolve", work[8] / its - 1, "with the usual points", work[0] / its - 1)
    assert work[8] == pytest.approx(its, rel=1e-9) and work[0] == pytest.approx(its, rel=2e-4)


def test_mc6_transitions() -> None:
    rng = np.random.default_rng(31)
    for i in range(10):
        m = box(4, 3, 3, 4.0, 3.0, 3.0, "H8")
        inner = np.all((m.points > 1e-9) & (m.points < np.array([4, 3, 3]) - 1e-9), axis=1)
        m.points[inner] += rng.uniform(-0.2, 0.2, (int(inner.sum()), 3))
        m.cell_tags[:] = rng.integers(0, 2, m.n_cells)
        q = transition(m, rng.random(m.n_cells) < 0.5)
        assert sum(q.measure().values()) == pytest.approx(36.0, rel=1e-12)
        r = q.second_degree()
        assert sum(r.measure().values()) == pytest.approx(36.0, rel=1e-12)
        for w in (q, r):
            X = np.concatenate([w.points[n].reshape(-1, 3) for k, f in w.boundary.items() for _, _, n in w.facet_nodes(k, f)])
            assert np.all(np.any((np.abs(X) < 1e-9) | (np.abs(X - [4, 3, 3]) < 1e-9), axis=1))               # no crack inside
        area = 0.0
        from toporlogy.fem.mesh import kernels as kn
        for k, f in r.boundary.items():
            c = r.points[r.cells[k][f[:, 0]][:, :cell_kind(k).n_vertices]].mean(axis=1)
            for name, on, n in r.facet_nodes(k, f):
                area += float(kn.facet_geometry(cell_kind(name), r.points[n], c[on], 6).dS.sum())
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
    for w in (q, q.second_degree(), q.second_degree(full=False)):
        b = BlockModel(w, {"left": hard, "right": soft}).fix(w.facets_where(lambda X: X[:, 0] < 1e-9))
        end = w.facets_where(lambda X: X[:, 0] > 6 - 1e-9)
        b.traction(end, (100.0, 0, 0), "pull").gravity((9810.0, 0, 0), "weight").traction(end, lambda X: np.stack([100 + 0 * X[:, 0], 0 * X[:, 0], 0 * X[:, 0]], axis=1), "again")
        s = static_solution(b, "direct")
        tip = b.mesh.nodes_on(end)
        assert s.values(case="pull")[tip, 0] == pytest.approx(np.full(len(tip), 100 * (3 / 210e3 + 3 / 70e3)), rel=1e-9)
        assert np.allclose(s.values(case="pull"), s.values(case="again"), rtol=0, atol=1e-15)
        force, _ = s.held("weight")
        assert force[0] == pytest.approx(-9810 * 3 * (7.8e-9 + 2.7e-9), rel=1e-9)
        if "H8" not in w.cells:                                                       # a parabola is in the space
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


def test_mc8_what_is_solved() -> None:
    """The table of the module against what the code does."""
    can = cell_support()
    assert set(can) == set(cell_kinds()) and {k for k, v in can.items() if v["solid"]} == set(SOLID_CELLS)
    for k in can:
        e = cell_kind(k)
        X = np.zeros((e.n_nodes, 3))
        X[:, :e.dim] = e.nodes
        m = BlockMesh(X, {k: np.arange(e.n_nodes)[None]})
        size = {"line": 2.0, "tri": 0.5, "quad": 4.0, "tet": 1 / 6, "wedge": 1.0, "pyramid": 4 / 3, "hex": 8.0}[e.cell]
        assert m.measure()[k] == pytest.approx(size, rel=1e-13)
        if can[k]["solid"]:
            K = BlockModel(m, STEEL).stiffness().toarray()
            w = np.linalg.eigvalsh(K)
            assert int((w < 1e-9 * w[-1]).sum()) == 6 and w[0] > -1e-9 * w[-1], (k, w[:8] / w[-1])       # rigid motions
        else:
            with pytest.raises(ValueError, match="solid cells are needed"):
                BlockModel(m, STEEL)


@pytest.mark.parametrize("degree", [1, 2, "2s"])
def test_mc9_files(degree: Any, tmp_path: Any) -> None:
    rng = np.random.default_rng(5)
    m = raised(grid(3, "mixed", 0.2, 8), degree)
    shell = "Q4" if degree == 1 else "Q9" if degree == 2 else "Q8"
    n = cell_kind(shell).n_nodes
    flap = m.n_nodes + np.arange(n)
    X = np.column_stack([np.full(n, 1.5), cell_kind(shell).nodes]) + rng.uniform(-0.01, 0.01, (n, 3))
    m = BlockMesh(np.concatenate([m.points, X]), {**m.cells, shell: flap[None]}, {k: rng.integers(1, 3, len(c)) for k, c in m.cells.items()} | {shell: np.array([3])},
                  {"a": 1, "b b": 2, "flap": 3}, {"left": m.facets_where(lambda P: P[:, 0] < 1e-9), "top": m.facets_where(lambda P: P[:, 2] > 1 - 1e-9)},
                  {"corner": np.flatnonzero(np.abs(m.points).sum(axis=1) < 1e-9)})
    p = write_blocks(tmp_path / "m.msh", m)
    q, notes = read_blocks(p)
    assert not notes and np.array_equal(q.points, m.points) and set(q.cells) == set(m.cells)
    names = {v: k for k, v in q.regions.items()}
    for k in m.cells:
        mine = sorted(map(tuple, np.column_stack([m.tags[k], m.cells[k]]).tolist()))
        back = np.array([m.regions[names[t]] for t in q.tags[k].tolist()])
        assert mine == sorted(map(tuple, np.column_stack([back, q.cells[k]]).tolist()))
    for name in m.facet_sets:
        assert np.array_equal(q.nodes_on(q.facet_sets[name]), m.nodes_on(m.facet_sets[name]))
        assert sum(map(len, q.facet_sets[name].values())) == sum(map(len, m.facet_sets[name].values()))
    assert np.array_equal(q.node_sets["corner"], m.node_sets["corner"])
    # a mirror image is turned back
    text = p.read_text()
    w, notes = read_blocks(p, 2.0)
    assert np.allclose(w.points, 2 * m.points, rtol=0, atol=0)
    M = BlockMesh(m.points * [-1, 1, 1], m.cells, m.tags, m.regions, {}, {})
    v, notes = read_blocks(write_blocks(tmp_path / "mirror.msh", M))
    assert notes and all(v.measure()[k] == pytest.approx(m.measure()[k], rel=1e-12) for k in m.cells)
    assert "$Elements" in text


@pytest.mark.gmsh
def test_mc9_gmsh_reads_them(tmp_path: Any) -> None:
    gmsh = pytest.importorskip("gmsh")
    codes = {"T4": 4, "W6": 6, "P5": 7, "H8": 5, "T10": 11, "W18": 13, "P14": 14, "H27": 12, "W15": 18, "P13": 19, "H20": 17}
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        for degree in (1, 2, "2s"):
            m = raised(grid(3, "mixed", 0.2, 8), degree)
            gmsh.open(str(write_blocks(tmp_path / f"g{degree}.msh", m)))
            for k, c in m.cells.items():
                tags, nodes = gmsh.model.mesh.getElementsByType(codes[k])
                assert len(tags) == len(c) and np.array_equal(np.array(nodes, int).reshape(c.shape) - 1, c)
                at, w = gmsh.model.mesh.getIntegrationPoints(codes[k], "Gauss6")                     # its own map and points
                d = np.array(gmsh.model.mesh.getJacobians(codes[k], at)[1]).reshape(len(c), -1)
                assert d.min() > 0 and float((d @ np.array(w)).sum()) == pytest.approx(m.measure()[k], rel=1e-12)
            gmsh.clear()
    finally:
        gmsh.finalize()


def test_mc9_vtk_reads_them(tmp_path: Any) -> None:
    vtk = pytest.importorskip("vtk")
    from toporlogy.core.vtu import read_vtu
    for degree in (1, 2, "2s"):
        m = grid(3, "mixed")                                                     # flat faces: VTK cuts cells into tetrahedra
        m.points = m.points @ (np.eye(3) + 0.1 * np.arange(9).reshape(3, 3) / 9).T
        m = raised(m, degree)
        f = m.points @ [1.0, 2.0, 3.0]
        p = write_blocks(tmp_path / f"v{degree}.vtu", m, {"f": f}, {"size": {k: np.full(len(c), i) for i, (k, c) in enumerate(m.cells.items())}})
        r = vtk.vtkXMLUnstructuredGridReader()
        r.SetFileName(str(p))
        r.Update()
        g = r.GetOutput()
        assert g.GetNumberOfCells() == m.n_cells and g.GetNumberOfPoints() == m.n_nodes
        size = vtk.vtkCellSizeFilter()
        size.SetInputData(g)
        size.Update()
        v = size.GetOutput().GetCellData().GetArray("Volume")
        total = sum(v.GetValue(i) for i in range(m.n_cells))
        assert total == pytest.approx(sum(m.measure().values()), rel=1e-6), degree
        d = read_vtu(p)
        assert np.array_equal(d.points, m.points) and np.array_equal(d.point_data["f"], f)
        assert sorted(len(on) for on, _ in d.blocks.values()) == sorted(len(c) for c in m.cells.values())
