"""Fields from one mesh to another (docs/foundations/prereg/GP_G7e_carrying.md)."""
from __future__ import annotations


import numpy as np
import pytest

from toporlogy.fem.mesh.carrying import _On, carry_cells, carry_field, carry_forces
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle

FLAT, SOLID = ("T3", "T6", "Q4", "Q9"), ("T4", "T10", "H8")


def pair(a: str, b: str, n: int = 5) -> tuple[Mesh, Mesh]:
    if a in FLAT:
        return perturb(rectangle(n, n, 1.2, 1.0, a), 0.15 / n, 1), perturb(rectangle(n + 2, n - 1, 1.2, 1.0, b), 0.12 / n, 2)
    m = max(2, n // 2)
    return perturb(box(m, m, m, 1.2, 1.0, 1.0, a), 0.1 / m, 1), perturb(box(m + 1, m, m + 1, 1.2, 1.0, 1.0, b), 0.1 / m, 2)


def aligned(a: str, b: str) -> tuple[Mesh, Mesh]:
    """Meshes with different cells and one interface, x = 0.6."""
    from toporlogy.fem.mesh.mesh import straighten
    out = []
    for e, n, amp in ((a, (4, 4, 3), 0.05), (b, (6, 3, 4), -0.04)):
        m = rectangle(n[0], n[1], 1.2, 1.0, e) if e in FLAT else box(*n, 1.2, 1.0, 1.0, e)
        X = m.points.copy()
        m.points[:, 0] += amp * np.sin(np.pi * X[:, 0] / 0.6) * (1 + X[:, 1])
        m.points[:, 1] += amp * np.sin(np.pi * X[:, 1]) * np.cos(2 * X[:, 0])
        out.append(straighten(m))
    return out[0], out[1]


def halves(m: Mesh) -> np.ndarray:
    """A density that jumps at half the width."""
    return np.where(m.points[m.cells[:, :m.ref.n_vertices]].mean(axis=1)[:, 0] < 0.6, 1.0, 7.0)


@pytest.mark.parametrize(("a", "b"), [(a, b) for k in (FLAT, SOLID) for a in k for b in k])
def test_cf1_integrals_stay(a: str, b: str) -> None:
    rng, (old, new) = np.random.default_rng(4), pair(a, b)
    u = rng.normal(size=(old.n_nodes, 3))
    for w in (None, (halves(old), halves(new)), (3.0, rng.uniform(1, 2, new.n_cells))):
        c = carry_field(old, u, new, "mass", w)
        h = _On(old, 6, None if w is None else w[0])
        size = float(np.einsum("eq,eqc->", h.dV, np.abs(h.at(u))))
        assert np.abs(c.integral[1] - c.integral[0]).max() < 1e-11 * size
        assert np.abs(c.moment[1] - c.moment[0]).max() < 1e-11 * size
        # not by the numbers of the answer alone: once more with other points
        g = _On(new, 7, None if w is None else w[1])
        assert np.abs(g.integrals(g.at(c.values))[0] - h.integrals(h.at(u))[0]).max() < 1e-11 * size
        assert c.outside == 0 and "integral" in str(c)


@pytest.mark.parametrize(("a", "b"), [("T3", "Q4"), ("T6", "T6"), ("Q9", "T6"), ("T4", "H8"), ("T10", "T10")])
def test_cf2_its_own_fields(a: str, b: str) -> None:
    old, new = aligned(a, b)

    def f(X: np.ndarray) -> np.ndarray:
        v = 1 + X @ np.arange(1.0, X.shape[1] + 1)
        return np.asarray(v + (X[:, 0] ** 2 - 3 * X[:, 0] * X[:, 1] if a in ("T6", "Q9", "T10") else 0.0))
    for way in ("nodes", "mass", "bounded"):
        if way == "bounded" and new.ref.degree > 1:
            continue
        c = carry_field(old, f(old.points), new, way, (halves(old), halves(new)))
        assert np.abs(c.values - f(new.points)).max() < 1e-10, way
        assert c.distance < 1e-10 and c.mass[1] == pytest.approx(c.mass[0], rel=1e-12) and "differ" not in str(c)
    # an interface that lies elsewhere in the new cells: the weights differ, and the answer says so
    old, new = pair(a, b)
    c = carry_field(old, f(old.points), new, "mass", (halves(old), halves(new)))
    assert abs(c.mass[1] / c.mass[0] - 1) > 1e-3 and "the weights of the two meshes differ by" in str(c)


@pytest.mark.parametrize(("element", "sizes"), [("T3", (8, 16, 32)), ("Q4", (8, 16, 32)), ("T6", (4, 8, 16)), ("T4", (3, 5, 8))])
def test_cf3_rates(element: str, sizes: tuple[int, ...]) -> None:
    def f(X: np.ndarray) -> np.ndarray:
        return np.asarray(np.sin(3 * X[:, 0] + 0.5) * np.cos(2 * X[:, 1]) + (X[:, 2] ** 2 if X.shape[1] > 2 else 0.0))
    err: dict[str, list[float]] = {"nodes": [], "mass": []}
    lost = []
    for n in sizes:
        if element in FLAT:
            old, new = perturb(rectangle(n, n, 1.0, 1.0, element), 0.2 / n, 1), perturb(rectangle(n + 1, n, 1.0, 1.0, element), 0.2 / n, 2)
        else:
            old, new = perturb(box(n, n, n, 1.0, 1.0, 1.0, element), 0.1 / n, 1), perturb(box(n + 1, n, n, 1.0, 1.0, 1.0, element), 0.1 / n, 2)
        o = _On(new, 7, None)
        true = f(o.x.reshape(-1, new.dim)).reshape(o.dV.shape)
        for way in err:
            c = carry_field(old, f(old.points), new, way)
            err[way].append(float(np.sqrt((o.dV * (o.at(c.values.reshape(-1, 1))[..., 0] - true) ** 2).sum())))
            if way == "nodes":
                lost.append(abs(float((c.integral[1] - c.integral[0])[0])))
    rate = {k: np.log(np.array(v[:-1]) / np.array(v[1:])) / np.log(np.array(sizes[1:]) / np.array(sizes[:-1])) for k, v in err.items()}
    print(element, "rates", {k: v.round(2).tolist() for k, v in rate.items()}, "integral lost by nodes", [f"{v:.1e}" for v in lost], "errors", {k: [f"{x:.1e}" for x in v] for k, v in err.items()})
    r = 3 if element == "T6" else 2
    assert all(abs(v[-1] - r) < 0.25 for v in rate.values())


@pytest.mark.parametrize(("a", "b"), [("T3", "T3"), ("Q4", "T3"), ("T6", "Q4"), ("T4", "H8")])
def test_cf4_bounds(a: str, b: str) -> None:
    rng, (old, new) = np.random.default_rng(9), pair(a, b, 7)
    over = 0.0
    for _ in range(50):
        d, s = rng.normal(size=old.dim), rng.uniform(0.2, 0.8)
        X = old.points @ d
        u = (np.quantile(X, s) < X).astype(float)
        c = carry_field(old, u, new, "bounded")
        assert c.values.min() >= 0.0 and c.values.max() <= 1.0
        assert abs(c.integral[1] - c.integral[0])[0] < 1e-11
        v = carry_field(old, u, new, "mass").values
        over = max(over, float(v.max() - 1), float(-v.min()))
    print(a, b, "without bounds the values go beyond by up to", over)
    assert over > 0.01


def test_cf5_to_and_fro() -> None:
    a, b = perturb(rectangle(20, 20, 1.0, 1.0, "T3"), 0.2 / 20, 1), perturb(rectangle(20, 20, 1.0, 1.0, "T3"), 0.2 / 20, 2)
    r2 = ((a.points - [0.5, 0.5]) ** 2).sum(axis=1)
    u0 = np.exp(-r2 / 0.02)
    left = {}
    for way in ("nodes", "mass", "bounded"):
        u, whole = u0, None
        for _ in range(20):
            c = carry_field(a, u, b, way)
            whole = whole or (float(c.square[0][0]), float(c.integral[0][0]))
            c = carry_field(b, c.values, a, way)
            u = c.values
        left[way] = (float(c.square[1][0]) / whole[0], float(c.integral[1][0]) / whole[1], float(u.max()))
    print("after 40 times: (square, integral, highest value) over the first", left)
    assert 1 - left["mass"][0] < 0.2 * (1 - left["nodes"][0])
    assert abs(left["mass"][1] - 1) < 1e-10 and abs(left["bounded"][1] - 1) < 1e-10


def test_cf6_momentum_and_energy() -> None:
    old, new = aligned("T6", "T6")
    rho = halves(old), halves(new)
    X = old.points
    v = np.column_stack([1.0 - 2 * X[:, 1], 0.5 + 2 * X[:, 0]]) + 0.4 * np.column_stack([np.sin(9 * X[:, 1]), np.cos(8 * X[:, 0])])
    for way in ("mass", "nodes"):
        c = carry_field(old, v, new, way, rho)
        p = np.abs(c.integral[1] - c.integral[0]).max() / np.abs(c.integral[0]).max()
        turn = [float(m[0, 1] - m[1, 0]) for m in c.moment]
        energy = float(c.square[1].sum() / c.square[0].sum() - 1)
        print(way, "momentum", p, "moment of momentum", turn[1] / turn[0] - 1, "kinetic energy", energy, "distance", c.distance)
        if way == "mass":
            assert p < 1e-11 and abs(turn[1] / turn[0] - 1) < 1e-11 and energy < 1e-6


def test_cf7_cells() -> None:
    rng = np.random.default_rng(2)
    old = perturb(rectangle(16, 12, 1.2, 1.0, "T3"), 0.01, 1)
    for fine, element in ((1, "Q4"), (3, "T3"), (0.4, "T3")):
        new = perturb(rectangle(max(2, round(13 * fine)), max(2, round(11 * fine)), 1.2, 1.0, element), 0.01 / fine, 2)
        x = rng.integers(0, 2, (old.n_cells, 2)).astype(float)
        c = carry_cells(old, x, new)
        assert np.abs(c.integral[1] - c.integral[0]).max() < 1e-12
        assert c.values.min() >= 0.0 and c.values.max() <= 1.0 and c.values.shape == (new.n_cells, 2)
        print("cells", old.n_cells, "->", new.n_cells, "distance", round(c.distance, 3))
    a, b = pair("T4", "H8", 6)
    c = carry_cells(a, rng.uniform(0.1, 0.9, a.n_cells), b)
    assert abs(c.integral[1] - c.integral[0])[0] < 1e-12


@pytest.mark.parametrize(("a", "b"), [("T3", "T6"), ("T6", "T3"), ("T4", "T10"), ("H8", "T4")])
def test_cf8_forces(a: str, b: str) -> None:
    rng, (old, new) = np.random.default_rng(3), pair(a, b)
    f = rng.normal(size=(old.n_nodes, old.dim)) * (rng.random(old.n_nodes) < 0.5)[:, None]
    g = carry_forces(old, f, new)
    assert np.abs(g.sum(axis=0) - f.sum(axis=0)).max() < 1e-12 * np.abs(f).sum()
    cross = [float((x[:, 0] * q[:, 1] - x[:, 1] * q[:, 0]).sum()) for x, q in ((old.points, f), (new.points, g))]
    assert abs(cross[1] - cross[0]) < 1e-12 * np.abs(f).sum()
    for _ in range(5):
        u = rng.normal(size=(new.n_nodes, new.dim))
        at = carry_field(new, u, old, "nodes").values
        assert float((g * u).sum()) == pytest.approx(float((f * at).sum()), abs=1e-11 * np.abs(f).sum())


def test_cf9_refused() -> None:
    old, new = pair("T3", "T6")
    u = old.points[:, 0]
    with pytest.raises(ValueError, match="is not bounded by its values at the nodes"):
        carry_field(old, u, new, "bounded")
    with pytest.raises(ValueError, match="meshes of dimension"):
        carry_field(old, u, box(2, 2, 2, 1, 1, 1, "T4"))
    with pytest.raises(ValueError, match="nodes, mass or bounded"):
        carry_field(old, u, new, "best")
    with pytest.raises(ValueError, match="no field within"):
        carry_field(old, u, pair("T3", "T3")[1], "bounded", bounds=(0.0, 0.1))
    with pytest.raises(ValueError, match="finite rows"):
        carry_field(old, u[:-1], new)
    far = rectangle(4, 4, 1.0, 1.0, "T3")
    far.points += 5.0
    with pytest.raises(ValueError, match="not of the same part"):
        carry_field(old, u, far)
