"""Triangles that follow a direction (docs/foundations/prereg/GP_G7d_metric.md)."""
from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pytest

from toporlogy.core.drawing import Outline, polygon
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.adaptivity import newest_vertex_labelling, solve_adaptive_poisson
from toporlogy.fem.mesh.locate import locate
from toporlogy.fem.mesh.mesh import Mesh, perturb, rectangle
from toporlogy.fem.mesh.metric import _area, _quality, adapt_by_metric, follow_metric, hessian_of, metric_lengths, metric_of
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.problem import Dirichlet, HeatProblem
from toporlogy.fem.mesh.quadrature import rule

Field = Callable[[np.ndarray], np.ndarray]


def poisson(m: Mesh, f: Field | float, g: Field | None) -> np.ndarray:
    p, b = HeatProblem(m, 1.0), m.boundary_nodes()
    return np.asarray(p.solve(p.body_force(f, degree=8), Dirichlet([(b, np.zeros(len(b)) if g is None else g(m.points[b]))])).u[:, 0])


def errors(m: Mesh, u: np.ndarray, g: Field, dg: Field) -> tuple[float, float]:
    """Of the gradient and of the value in L2."""
    q = kn.geometry(m.ref, m.cell_points(), rule("tri", 9))
    x = q.x.reshape(-1, 2)
    G = np.einsum("eqni,en->eqi", q.dNdx, u[m.cells]) - dg(x).reshape(*q.dV.shape, 2)
    v = np.einsum("qn,en->eq", q.N, u[m.cells]) - g(x).reshape(q.dV.shape)
    return float(np.sqrt(((G ** 2).sum(axis=2) * q.dV).sum())), float(np.sqrt((v ** 2 * q.dV).sum()))


def test_mt1_second_derivatives() -> None:
    rng = np.random.default_rng(2)
    for stretch in (1.0, 30.0):
        m = perturb(rectangle(9, 8, 1.0, 1.0, "T3"), 0.03, 1)
        m.points = m.points * [1.0, 1.0 / stretch]
        H = rng.normal(size=(2, 2))
        H = (H + H.T) * [[1, stretch], [stretch, stretch ** 2]]
        u = 1 + m.points @ rng.normal(size=2) + 0.5 * np.einsum("ni,ij,nj->n", m.points, H, m.points)
        got = hessian_of(m, u)
        assert np.abs((got - H) / [[1, stretch], [stretch, stretch ** 2]]).max() < 1e-7


def test_mt2_the_best_shape_for_a_parabola() -> None:
    def g(X: np.ndarray) -> np.ndarray:
        return np.asarray(0.5 * (X[:, 0] ** 2 + 100 * X[:, 1] ** 2))

    def dg(X: np.ndarray) -> np.ndarray:
        return X * [1.0, 100.0]
    m = rectangle(20, 20, 1.0, 1.0, "T3")
    out = {}
    for name, H in (("isotropic", np.eye(2)), ("followed", np.diag([1.0, 100.0]))):
        q = follow_metric(m, metric_of(m, np.tile(H, (m.n_nodes, 1, 1)), 1500, growth=None))
        out[name] = (q.n_nodes, errors(q, g(q.points), g, dg)[1])
    n = [v[0] for v in out.values()]
    gain = out["isotropic"][1] * n[0] / (out["followed"][1] * n[1])
    print("nodes and L2 errors", out, "gain at the same number of nodes", gain, "theory", 101 / 20)
    assert gain == pytest.approx(101 / 20, rel=0.15)


def metrics() -> dict[str, Field]:
    t = 0.5
    R = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
    M0 = R @ np.diag([1 / 0.2 ** 2, 1 / 0.02 ** 2]) @ R.T

    def across(h: np.ndarray, n: np.ndarray, wide: float) -> np.ndarray:
        return np.asarray(np.where((h < wide)[:, None, None], (1 / h ** 2 - 1 / wide ** 2)[:, None, None] * n[:, :, None] * n[:, None, :], 0.0) + np.eye(2) / wide ** 2)

    def ring(X: np.ndarray) -> np.ndarray:
        r = np.maximum(np.hypot(*X.T), 1e-12)
        return across(0.004 + 0.3 * np.abs(r - 0.7), X / r[:, None], 0.12)

    def two(X: np.ndarray) -> np.ndarray:
        e = np.tile([1.0, 0.0], (len(X), 1))
        return across(0.003 + 0.25 * np.minimum(X[:, 0], 1 - X[:, 0]), e, 0.1)
    return {"tilted": lambda X: np.tile(M0, (len(X), 1, 1)), "wall": lambda X: across(0.002 + 0.25 * X[:, 1], np.tile([0.0, 1.0], (len(X), 1)), 0.1),
            "two walls": two, "ring": ring, "corner": lambda X: np.eye(2)[None] / (0.001 + 0.25 * np.hypot(*(X - 0.5).T))[:, None, None] ** 2}


def tagged() -> Mesh:
    m = rectangle(10, 10, 1.0, 1.0, "T3")
    m.cell_tags = (m.points[m.cells].mean(axis=1)[:, 0] > 0.5).astype(int)
    m.regions = {"a": 0, "b": 1}
    b = m.boundary_facets()
    mid = m.points[m.facet_nodes(b)].mean(axis=1)
    m.facet_sets = {"left": b[mid[:, 0] < 1e-9], "half of the top": b[(mid[:, 1] > 1 - 1e-9) & (mid[:, 0] < 0.5)]}
    m.node_sets = {"left": np.unique(m.facet_nodes(m.facet_sets["left"])), "sensor": np.array([int(np.linalg.norm(m.points - [0.7, 0.3], axis=1).argmin())])}
    return m


@pytest.mark.parametrize("name", ["tilted", "wall", "two walls", "ring", "corner"])
def test_mt3_mt4_a_unit_mesh(name: str) -> None:
    m, at = tagged(), metrics()[name]
    q = follow_metric(m, at)
    M = at(q.points)
    L, good = metric_lengths(q, M), _quality(q.points, M, q.cells)
    share = float(((1 / math.sqrt(2) - 1e-9 <= L) & (math.sqrt(2) + 1e-9 >= L)).mean())
    print(name, q.n_nodes, "nodes; share of good edges", round(share, 3), "quantiles", np.quantile(L, [0, 0.05, 0.5, 0.95, 1]).round(2), "quality", good.min().round(3), good.mean().round(3))
    assert share >= 0.88 and good.min() > 0.15 and (_area(q.points, q.cells) > 0).all()
    # the geometry
    for t in (0, 1):
        assert _area(q.points, q.cells[q.cell_tags == t]).sum() == pytest.approx(0.5, rel=1e-12)
    for s, want in (("left", 1.0), ("half of the top", 0.5)):
        X = q.points[q.facet_nodes(q.facet_sets[s])]
        assert np.linalg.norm(X[:, 1] - X[:, 0], axis=1).sum() == pytest.approx(want, rel=1e-12)
        assert {tuple(f) for f in q.facet_sets[s].tolist()} <= {tuple(f) for f in q.boundary_facets().tolist()}
    assert np.array_equal(q.node_sets["left"], np.unique(q.facet_nodes(q.facet_sets["left"])))
    assert np.allclose(q.points[q.node_sets["sensor"]], m.points[m.node_sets["sensor"]], rtol=0, atol=0)
    e = np.sort(np.concatenate([q.cells[:, [0, 1]], q.cells[:, [1, 2]], q.cells[:, [2, 0]]]), axis=1)
    side = q.points[e][..., 0]
    assert not ((side[:, 0] < 0.5 - 1e-9) & (side[:, 1] > 0.5 + 1e-9)).any()                             # no edge crosses it
    assert q.regions == m.regions and len(q.boundary_nodes()) == len(q.boundary_facets())


def test_mt4_a_curved_side() -> None:
    n = 12
    t = np.linspace(0, math.pi / 2, n + 1)
    o = Outline(polygon([(0, 0), *[(math.cos(a), math.sin(a)) for a in t]]))
    m = mesh_outline(o, 0.12, "T3")
    b = m.boundary_facets()
    X = m.points[m.facet_nodes(b)]
    m.facet_sets = {"arc": b[(np.abs(X).min(axis=(1, 2)) > 1e-9) | (np.hypot(*np.moveaxis(X, 2, 0)).min(axis=1) > 0.98)]}
    m.points[np.unique(m.facet_nodes(m.facet_sets["arc"]))] /= np.hypot(*m.points[np.unique(m.facet_nodes(m.facet_sets["arc"]))].T)[:, None]

    def on_circle(P: np.ndarray) -> np.ndarray:
        return np.asarray(P / np.hypot(*P.T)[:, None])

    def at(P: np.ndarray) -> np.ndarray:
        r = np.maximum(np.hypot(*P.T), 1e-9)
        h = np.minimum(0.004 + 0.3 * np.abs(1 - r), 0.05)
        e = P / r[:, None]
        return np.asarray((1 / h ** 2 - 1 / 0.05 ** 2)[:, None, None] * e[:, :, None] * e[:, None, :] + np.eye(2) / 0.05 ** 2)
    q = follow_metric(m, at, shape={"arc": on_circle})
    arc = np.unique(q.facet_nodes(q.facet_sets["arc"]))
    assert np.abs(np.hypot(*q.points[arc].T) - 1).max() < 1e-12 and len(arc) > 25
    assert _area(q.points, q.cells).min() > 0
    k = len(arc) - 1
    assert _area(q.points, q.cells).sum() == pytest.approx(math.pi / 4, rel=2 * (math.pi / 2 / k) ** 2 / 6)


A = 60.0


def front(X: np.ndarray) -> np.ndarray:
    return np.asarray(np.arctan(A * (np.hypot(*(X + 0.05).T) - 0.7)))


def front_slope(X: np.ndarray) -> np.ndarray:
    d = X + 0.05
    r = np.hypot(*d.T)
    return np.asarray((A / (1 + (A * (r - 0.7)) ** 2) / r)[:, None] * d)


def front_source(X: np.ndarray) -> np.ndarray:
    r = np.hypot(*(X + 0.05).T)
    s = A * (r - 0.7)
    return np.asarray(-(A / (1 + s * s) / r - 2 * A * A * s / (1 + s * s) ** 2))


@pytest.mark.slow
def test_mt5_a_front() -> None:
    m = rectangle(12, 12, 1.0, 1.0, "T3")
    bis = [(lv.mesh.n_nodes, errors(lv.mesh, lv.u, front, front_slope)[0]) for lv in solve_adaptive_poisson(
        newest_vertex_labelling(m), front_source, 1.0, (front, front_slope), max_dofs=30_000, max_iterations=40).levels]
    own = []
    for n in (300, 1200, 4800):
        lv = adapt_by_metric(lambda q: poisson(q, front_source, front), m, n, rounds=5, p=math.inf)[-1]
        own.append((lv.mesh.n_nodes, errors(lv.mesh, lv.u, front, front_slope)[0]))
    N, e = np.array(own).T
    rate = np.log(e[:-1] / e[1:]) / np.log(N[1:] / N[:-1])
    b = np.array(bis)
    b = b[b[:, 0] > 400]
    k, c = np.polyfit(np.log(b[:, 0]), np.log(b[:, 1]), 1)
    gain = np.exp((np.log(e) - c) / k) / N
    print("metric", own, "rates", rate.round(3), "; bisection", [(int(n), f"{v:.3g}") for n, v in b[::3]], "rate", round(-k, 3), "; nodes of bisection over those of the metric", gain.round(1))
    assert abs(rate[-1] - 0.5) < 0.08 and rate.min() > 0.42 and gain.min() >= 3 and abs(N / [300, 1200, 4800] - 1).max() < 0.1


def corner(X: np.ndarray) -> np.ndarray:
    t = np.arctan2(X[:, 1], X[:, 0])
    return np.asarray(np.hypot(*X.T) ** (2 / 3) * np.sin(2 / 3 * np.where(t < 0, t + 2 * np.pi, t)))


def corner_slope(X: np.ndarray) -> np.ndarray:
    r, t = np.maximum(np.hypot(*X.T), 1e-300), np.arctan2(X[:, 1], X[:, 0])
    t = np.where(t < 0, t + 2 * np.pi, t)
    return np.asarray(2 / 3 * (r ** (-1 / 3))[:, None] * np.stack([-np.sin(t / 3), np.cos(t / 3)], axis=1))


@pytest.mark.slow
def test_mt6_a_corner() -> None:
    m = mesh_outline(Outline(polygon([(-1, -1), (0, -1), (0, 0), (1, 0), (1, 1), (-1, 1)])), 0.25, "T3")
    bis = [(lv.mesh.n_nodes, errors(lv.mesh, lv.u, corner, corner_slope)[0]) for lv in solve_adaptive_poisson(
        newest_vertex_labelling(m), 0.0, 1.0, (corner, corner_slope), max_dofs=9000, max_iterations=40).levels]
    own = []
    for n in (200, 800, 3200):
        lv = adapt_by_metric(lambda q: poisson(q, 0.0, corner), m, n, rounds=8, p=math.inf, smallest=1e-7)[-1]
        own.append((lv.mesh.n_nodes, errors(lv.mesh, lv.u, corner, corner_slope)[0]))
    N, e = np.array(own).T
    rate = np.log(e[:-1] / e[1:]) / np.log(N[1:] / N[:-1])
    b = np.array(bis)[4:]
    k, c = np.polyfit(np.log(b[:, 0]), np.log(b[:, 1]), 1)
    gain = np.exp((np.log(e) - c) / k) / N
    print("metric", own, "rates", rate.round(3), "; bisection rate", round(-k, 3), "; nodes of bisection over those of the metric", gain.round(2))
    assert abs(rate[-1] - 0.5) < 0.1 and rate.min() > 0.4 and gain.min() >= 0.4


@pytest.mark.slow
def test_mt7_a_goal() -> None:
    c0, R0, w = np.array([0.27, 0.27]), 0.15, 0.012
    lo, hi = np.array([0.70, 0.70]), np.array([0.90, 0.85])

    def u(X: np.ndarray) -> np.ndarray:
        return np.asarray(np.sin(3 * X[:, 0]) * np.sin(2.5 * X[:, 1]) + np.exp(-((np.hypot(*(X - c0).T) - R0) / w) ** 2))

    def f(X: np.ndarray) -> np.ndarray:
        r = np.maximum(np.hypot(*(X - c0).T), 1e-12)
        z = (r - R0) / w
        return np.asarray(15.25 * np.sin(3 * X[:, 0]) * np.sin(2.5 * X[:, 1]) - np.exp(-z * z) * ((4 * z * z - 2) / w ** 2 - 2 * z / w / r))

    def box(X: np.ndarray) -> np.ndarray:
        return np.asarray(((lo < X) & (hi > X)).all(axis=1) / np.prod(hi - lo))
    x, v = np.polynomial.legendre.leggauss(80)
    P = np.stack(np.meshgrid(*(0.5 * (a + b) + 0.5 * (b - a) * x for a, b in zip(lo, hi, strict=True)), indexing="ij"), axis=-1).reshape(-1, 2)
    W = np.outer(v, v).ravel() / 4

    def mean(m: Mesh, q: np.ndarray) -> float:
        at = locate(m, P)
        return float(W @ (np.column_stack([1 - at.xi.sum(axis=1), at.xi]) * q[m.cells[at.cell]]).sum(axis=1))
    true, off = float(W @ u(P)), {}
    for name, dual in (("field", None), ("goal", lambda q: poisson(q, box, None))):
        off[name] = []
        for n in (200, 300, 450, 700, 1000, 1500, 2300):
            lv = adapt_by_metric(lambda q: poisson(q, f, u), rectangle(24, 24, 1.0, 1.0, "T3"), n, rounds=5, dual=dual)[-1]
            off[name].append(abs(mean(lv.mesh, lv.u) - true))
    ratio = np.exp(np.mean(np.log(np.array(off["field"]) / np.array(off["goal"]))))
    print("errors of the mean", {k: [f"{v:.1e}" for v in e] for k, e in off.items()}, "field over goal", round(float(ratio), 1))
    assert ratio >= 3


def test_mt_refused() -> None:
    m = rectangle(4, 4, 1.0, 1.0, "Q4")
    with pytest.raises(ValueError, match="triangles T3"):
        hessian_of(m, np.zeros(m.n_nodes))
    m = rectangle(4, 4, 1.0, 1.0, "T3")
    with pytest.raises(ValueError, match="values, got"):
        hessian_of(m, np.zeros(3))
    with pytest.raises(ValueError, match="finite and positive"):
        follow_metric(m, np.full((m.n_nodes, 2, 2), np.nan))
    flat = metric_of(m, np.zeros((m.n_nodes, 2, 2)), 100, largest=0.3)
    assert np.allclose(flat, np.eye(2) / 0.09)
