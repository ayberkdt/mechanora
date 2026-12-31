"""GP_G9a, second table: plane parts of mixed cells and what solids of mixed cells take from files of other programs
(docs/foundations/prereg/GP_G9a_triangle_shell.md, TS13 to TS17)."""
from __future__ import annotations

import numpy as np
import pytest

from toporlogy.fem.mesh.blocks import BlockMesh, BlockModel, FlatModel
from toporlogy.fem.mesh.cells import cell_kind
from toporlogy.fem.mesh.mesh import box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.structure import static_solution

STEEL = Elastic(210e3, 0.3, rho=7.85e-9, alpha=1.2e-5)
PLY = Elastic(D=np.array([[150.0, 5.0, 4.0, 0, 0, 0], [5.0, 12.0, 3.0, 0, 0, 0], [4.0, 3.0, 9.0, 0, 0, 0],
                          [0, 0, 0, 3.0, 0, 0], [0, 0, 0, 0, 4.0, 0], [0, 0, 0, 0, 0, 5.0]]) * 1e3,
              rho=1.6e-9, alpha=(1e-7, 3e-5, 2.5e-5))


def moved(n: int, size: float, move: float, seed: int = 2) -> np.ndarray:
    """Corners of an n × n grid over a square of side ``size``, the inner ones moved by ``move`` of a cell."""
    g = np.linspace(0.0, size, n + 1)
    X = np.stack(np.meshgrid(g, g), -1).reshape(-1, 2)
    inner = ((X > 1e-9) & (size - 1e-9 > X)).all(axis=1)
    X[inner] += move * size / n * np.random.default_rng(seed).uniform(-1, 1, (int(inner.sum()), 2))
    return X


def flat_mesh(n: int, size: float, move: float, degree: int, full: bool = True) -> BlockMesh:
    """A square with triangles in some places and quadrilaterals in the others."""
    i = np.arange(n * n)
    a = i // n * (n + 1) + i % n
    Q = np.stack([a, a + 1, a + n + 2, a + n + 1], 1)
    tri = i % 3 == 0
    T = np.concatenate([Q[tri][:, [0, 1, 2]], Q[tri][:, [0, 2, 3]]])
    X = np.column_stack([moved(n, size, move), np.zeros((n + 1) ** 2)])
    m = BlockMesh(X, {"T3": T, "Q4": Q[~tri]})
    return m if degree == 1 else m.second_degree(full)


@pytest.mark.parametrize("plane", ["stress", "strain"])
@pytest.mark.parametrize("degree, full", [(1, True), (2, False), (2, True)], ids=["T3 Q4", "T6 Q8", "T6 Q9"])
def test_ts13_patch(degree, full, plane):
    m = flat_mesh(4, 2.0, 0.25, degree, full)
    part = FlatModel(m, STEEL, plane, thickness=0.5)
    X = m.points[:, :2]
    grad = np.array([[1e-3, 4e-4], [-2e-4, 5e-4]])
    rim = np.flatnonzero((np.abs(X - 1.0) > 1.0 - 1e-9).any(axis=1))
    for c in range(2):
        for k in rim:
            part.fix([k], (c,), float(X[k] @ grad[c]))
    u = static_solution(part).values("displacement")
    want = X @ grad.T
    assert np.abs(u - want).max() <= 1e-10 * np.abs(want).max()
    e = np.array([grad[0, 0], grad[1, 1], grad[0, 1] + grad[1, 0]])
    v = want.ravel()
    assert v @ (part.stiffness() @ v) == pytest.approx(e @ STEEL.matrix(2, plane) @ e * 4.0 * 0.5, rel=1e-10)
    val = np.linalg.eigvalsh(part.stiffness().toarray())
    assert np.abs(val[:3]).max() <= 1e-10 * val[-1] < val[3]


@pytest.mark.parametrize("element", ["T3", "T6", "Q4", "Q9"])
@pytest.mark.parametrize("plane", ["stress", "strain", "axisymmetric"])
def test_ts13_the_same_matrices(element, plane):
    m = rectangle(3, 2, 3.0, 2.0, element)
    m.points[:, 0] += 1.0
    m.points[:, 1] += 0.1 * m.points[:, 0]
    a = ElasticModel(m, STEEL, plane)
    b = FlatModel(BlockMesh(np.column_stack([m.points, np.zeros(m.n_nodes)]), {element: m.cells}), STEEL, plane)
    for one, two in ((a.stiffness(), b.stiffness()), (a.mass(), b.mass())):
        assert abs(one - two).max() <= 1e-12 * abs(one).max()


def test_ts14_tube_and_disc():
    a, b, p, E, nu = 20.0, 50.0, 100.0, 210e3, 0.3
    m = rectangle(8, 1, b - a, 4.0, "Q4")
    m.points[:, 0] += a
    flat = BlockMesh(np.column_stack([m.points, np.zeros(m.n_nodes)]), {"Q4": m.cells},
                     facet_sets={k: {"Q4": v} for k, v in m.facet_sets.items()}).second_degree(False)
    assert set(flat.cells) == {"Q8"}
    X = flat.points
    low, high = np.flatnonzero(X[:, 1] < 1e-9), np.flatnonzero(X[:, 1] > 4.0 - 1e-9)
    tube = FlatModel(flat, STEEL, "axisymmetric").fix(low, (1,)).fix(high, (1,))       # long: plane strain
    tube.pressure(flat.facet_sets["left"], p)
    u = static_solution(tube).values("displacement")[:, 0]
    r = X[:, 0]
    q = p * a ** 2 / (b ** 2 - a ** 2)
    want = (1 + nu) / E * q * ((1 - 2 * nu) * r + b ** 2 / r)
    e1 = np.abs(u / want - 1).max()
    w = 1000.0                                                                          # rad/s, a thin disc: free ends
    rho = 7.85e-9
    disc = FlatModel(flat, STEEL, "axisymmetric").fix(low, (1,))
    disc.acceleration(lambda x: np.column_stack([w ** 2 * x[:, 0], 0 * x[:, 0]]))
    u = static_solution(disc).values("displacement")
    k = rho * w ** 2 / 8.0

    def ring(r):
        sr = (3 + nu) * k * (a ** 2 + b ** 2 - a ** 2 * b ** 2 / r ** 2 - r ** 2)
        st = k * ((3 + nu) * (a ** 2 + b ** 2 + a ** 2 * b ** 2 / r ** 2) - (1 + 3 * nu) * r ** 2)
        return r / E * (st - nu * sr)
    mean = 0.5 * (u[low][np.argsort(r[low])][:, 0] + u[high][np.argsort(r[high])][:, 0])
    # the plane stress solution leaves out terms of the order (thickness / radius)²: 4 mm on 50 mm
    e2 = np.abs(mean / ring(np.sort(r[low])) - 1).max()
    print(f"TS14: tube {e1:.1e}, disc {e2:.1e}")
    assert e1 <= 1e-4 and e2 <= 1e-4 + (4.0 / 50.0) ** 2 * nu


def solid_mesh(kind: str = "H8", n: int = 2, move: float = 0.1) -> BlockMesh:
    m = box(n, n, n, 2.0, 3.0, 4.0, "H8")
    X = m.points
    inner = ((X > 1e-9) & (np.array([2.0, 3.0, 4.0]) - 1e-9 > X)).all(axis=1)
    X[inner] += move * np.random.default_rng(5).uniform(-1, 1, (int(inner.sum()), 3))
    b = BlockMesh(X, {"H8": m.cells}, facet_sets={k: {"H8": v} for k, v in m.facet_sets.items()})
    return b if kind == "H8" else b.second_degree(kind == "H27")


@pytest.mark.parametrize("kind", ["H8", "H20", "H27"])
def test_ts15_pressure_and_rotation(kind):
    m = solid_mesh(kind)
    a, b = BlockModel(m, STEEL), BlockModel(m, STEEL)
    a.pressure(m.facet_sets["right"], 7.0)
    b.traction(m.facet_sets["right"], (-7.0, 0.0, 0.0))
    fa, fb = a.loads()[1], b.loads()[1]
    assert np.abs(fa - fb).max() <= 1e-10 * np.abs(fb).max()
    w = np.array([0.0, 0.0, 30.0])
    c = BlockModel(m, STEEL)
    c.acceleration(lambda X: np.cross(w, np.cross(X, w)))
    F = c.loads()[1].reshape(-1, 3).sum(axis=0)
    assert pytest.approx(STEEL.rho * 24.0 * 900.0 * np.array([1.0, 1.5, 0.0]), rel=1e-10, abs=1e-10 * F.max()) == F


def turned(angle: float, axis: tuple[float, float, float], n: int) -> np.ndarray:
    a = np.asarray(axis) / np.linalg.norm(axis)
    S = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    R = np.eye(3) + np.sin(angle) * S + (1 - np.cos(angle)) * S @ S
    return np.broadcast_to(R.T, (n, 3, 3)).copy()


@pytest.mark.parametrize("kind, soft", [("H8", ()), ("H8", ("H8",)), ("H20", ())], ids=["H8", "H8 with modes", "H20"])
def test_ts15_free_warmth_leaves_no_stress(kind, soft):
    m = solid_mesh(kind)
    R = turned(0.7, (1.0, 2.0, 0.5), len(m.cells[kind]))
    part = BlockModel(m, PLY, axes={kind: R}, incompatible=soft)
    part.warmth(np.full(m.n_nodes, 80.0))
    X = m.points
    corner = [int(np.argmin(np.abs(X - np.array(p)).sum(axis=1))) for p in ((0, 0, 0), (2, 0, 0), (0, 3, 0))]
    part.fix(corner[:1], (0, 1, 2)).fix(corner[1:2], (1, 2)).fix(corner[2:], (2,))
    u = static_solution(part).values("displacement")
    e = R[0].T @ np.diag(80.0 * np.array(PLY.alpha)) @ R[0]
    grad = np.linalg.lstsq(np.column_stack([X, np.ones(len(X))]), u, rcond=None)[0][:3].T
    assert np.abs(0.5 * (grad + grad.T) - e).max() <= 1e-10 * np.abs(e).max()
    s = part.stresses(u.ravel(), np.full(m.n_nodes, 80.0))[kind]
    assert np.abs(s).max() <= 1e-10 * 150e3 * 80.0 * 3e-5


def test_ts15_a_held_bar():
    m = solid_mesh("H20")
    part = BlockModel(m, STEEL).warmth(np.full(m.n_nodes, 50.0))
    for name in ("left", "right"):
        part.fix(m.facet_sets[name], (0,))
    X = m.points
    part.fix([int(np.argmin(np.abs(X).sum(axis=1)))], (1, 2))
    part.fix([int(np.argmin(np.abs(X - np.array([0, 3.0, 0])).sum(axis=1)))], (2,))
    u = static_solution(part).values("displacement")
    s = part.stresses(u.ravel(), np.full(m.n_nodes, 50.0))["H20"]
    want = np.array([-210e3 * 1.2e-5 * 50.0, 0, 0, 0, 0, 0])
    assert np.abs(s - want).max() <= 1e-9 * 126.0


@pytest.mark.parametrize("kind", ["H8", "H20", "H27"])
def test_ts16_spin_of_a_stressed_body(kind):
    m = solid_mesh(kind)
    part = BlockModel(m, STEEL)
    rng = np.random.default_rng(4)
    X = m.points
    u = (X @ (1e-3 * rng.normal(size=(3, 3))) + 1e-4 * np.sin(X[:, [1, 2, 0]])).ravel()
    f = (part.stiffness() @ u).reshape(-1, 3)                                    # the inner forces of this stress
    A = rng.normal(size=(3, 3))
    W = 0.5 * (A - A.T)
    Ks = part.stress_stiffness(u)
    assert abs(Ks - Ks.T).max() <= 1e-12 * abs(Ks).max()
    got, want = (Ks @ (X @ W.T).ravel()).reshape(-1, 3), f @ W.T
    rel = np.abs(got - want).max() / np.abs(want).max()
    print(f"TS16 {kind}: {rel:.1e}")
    assert rel <= 1e-10


def test_ts17_incompatible_modes():
    E, L, h, b, M = 210e3, 60.0, 10.0, 5.0, 1000.0
    m = box(6, 1, 1, L, b, h, "H8")
    k = BlockMesh(m.points, {"H8": m.cells}, facet_sets={n: {"H8": v} for n, v in m.facet_sets.items()})
    out = {}
    for soft in (("H8",), ()):
        part = BlockModel(k, Elastic(E, 0.0), incompatible=soft)
        part.fix(k.facet_sets["left"])
        part.traction(k.facet_sets["right"], lambda X: np.column_stack(
            [12.0 * M / (b * h ** 3) * (X[:, 2] - 0.5 * h), 0 * X[:, 0], 0 * X[:, 0]]))
        u = static_solution(part).values("displacement")
        end = np.flatnonzero(m.points[:, 0] > L - 1e-9)
        out[soft] = -float(u[end, 2].mean()) / (M * L ** 2 / (2.0 * E * b * h ** 3 / 12.0))
    print("TS17", out)
    assert out[("H8",)] == pytest.approx(1.0, abs=1e-9) and out[()] < 0.75
    m2 = solid_mesh("H8", 3, 0.15)
    part = BlockModel(m2, STEEL, incompatible=("H8",))
    X = m2.points
    G = 1e-3 * np.random.default_rng(8).normal(size=(3, 3))
    rim = np.flatnonzero(((X < 1e-9) | (np.array([2.0, 3.0, 4.0]) - 1e-9 < X)).any(axis=1))
    for j in rim:
        for c in range(3):
            part.fix([int(j)], (c,), float(X[j] @ G[c]))
    u = static_solution(part).values("displacement")
    assert np.abs(u - X @ G.T).max() <= 1e-9 * np.abs(X @ G.T).max()
    assert cell_kind("H8").n_nodes == 8
