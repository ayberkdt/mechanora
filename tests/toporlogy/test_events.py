"""Smooth, kinked and jumping responses told apart; jumps inside a load history refused
(docs/foundations/prereg/SC4_events.md, EV1-EV8)."""
from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from toporlogy.core.constitutive import TimeStep
from toporlogy.core.creep import NortonCreep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.regions import MaterialRegions
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoplastic import DruckerPrager, PhysicalJ2
from toporlogy.fem.elements import D_iso, D_plane_strain
from toporlogy.fem.mesh.contact import node_pairs, solve_contact
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.interface import split_mesh
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem
from toporlogy.optimization import history_adjoint as H
from toporlogy.optimization.events import CLASSES, DerivativeRefused, classify, region_of
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity

K, G, SY, HARD = 160e9, 80e9, 400e6, 8e9


# ---------------------------------------------------------------------------------------------- EV1: known functions
def sample(kind: str, rng: np.random.Generator) -> Callable[[float], float]:
    a, b, c, d = rng.normal(size=4)
    s = 0.5 + abs(d)

    def smooth(x: float) -> float:
        return float(3.0 * c + a * math.sin(0.7 * x + b) + c * math.exp(0.4 * x) + 0.3 * d * x ** 2)
    sign = 1.0 if rng.random() < 0.5 else -1.0
    side = 1.0 if rng.random() < 0.5 else -1.0
    extra: dict[str, Callable[[float], float]] = {
        "smooth": lambda x: 0.0,
        "directional": lambda x: sign * s * max(side * x, 0.0),
        "discontinuous": lambda x: sign * s * float(side * x >= 0.0),
        "undefined": lambda x: sign * s * math.sqrt(max(side * x, 0.0)) if d > 0 else
        s * x * math.sin(2.3 * math.log(abs(x) + 1e-300))}
    return lambda x: smooth(x) + extra[kind](x)


@pytest.mark.parametrize("kind", ["smooth", "directional", "discontinuous", "undefined"])
def test_ev1_random_functions(kind: str) -> None:
    rng = np.random.default_rng(1)
    got = [classify(sample(kind, rng), 0.2).label for _ in range(200)]
    print(f"EV1 {kind}: {({k: got.count(k) for k in CLASSES if k in got})}")
    assert got.count(kind) == 200


def test_ev1_noise_regions_and_input() -> None:
    rng = np.random.default_rng(2)
    noisy = [classify(lambda x: math.sin(x) + 1e-7 * rng.normal(), 0.2, noise=5e-7).label for _ in range(100)]
    assert set(noisy) == {"smooth"}
    near = classify(lambda x: max(x - 0.05, 0.0), 0.2, pieces=lambda x: region_of([x > 0.05]))
    assert near.label == "piecewise smooth" and near.derivative == 0.0
    assert classify(lambda x: max(x - 0.05, 0.0), 0.2).label == "smooth"                    # nothing told it of the border
    assert classify(lambda x: x * x, 0.2).derivative == pytest.approx(0.0, abs=1e-12)
    for bad in ({"span": 0.0}, {"span": 1.0, "levels": 3}):
        with pytest.raises(ValueError, match="span > 0"):
            classify(math.sin, **bad)                                                           # type: ignore[arg-type]
    with pytest.raises(ValueError, match="not finite"):
        classify(lambda x: math.inf if x > 0 else 0.0, 1.0)
    with pytest.raises(DerivativeRefused, match="directional"):
        classify(abs, 0.2).derivative                                                           # noqa: B018


# ---------------------------------------------------------------------------------------------- the events
def cell(law: Any, load: float | None = None, stretch: float | None = None, scale: float = 1.0) -> H.SolvedHistory:
    """One cell under uniaxial strain, pulled by a force or by a displacement, in one step."""
    m = rectangle(1, 1, 1.0, 1.0)
    left, right = np.flatnonzero(m.points[:, 0] < 0.5), np.flatnonzero(m.points[:, 0] > 0.5)
    hold = np.concatenate([2 * left, 2 * np.arange(4) + 1])
    f = np.zeros(8)
    value = np.zeros(len(hold))
    if load is not None:
        f[2 * right] = load / 2
    else:
        hold, value = np.concatenate([hold, 2 * right]), np.concatenate([value, np.full(2, stretch)])
    return H.SolvedHistory(HistoryProblem(m, law, on_outside="ignore"), [H.HistoryStep(TimeStep(0.0, 1.0), f, (hold, value))],
                           np.full(1, scale), tol=1e-13)


METAL = PhysicalJ2(K, G, SY, HARD)
M = K + 4 * G / 3
M_FLOW = M - 4 * G ** 2 / (3 * G + HARD)                                                  # uniaxial strain, while flowing
LOAD = 5e8
W_YIELD = LOAD * 2 * G / (M * SY)                                                          # the cell just yields
E0_CRACK, STRENGTH = 3e6 / 30e9, 3e6
CRACK = IsotropicDamage(30e9 / 3, 30e9 / 2, STRENGTH, 0.5 * 5 * E0_CRACK * STRENGTH, 1.0)     # softens to 5 times that strain


def elongation(h: H.HistoryView) -> Any:
    return h.u[-1].max()


def plastic(h: H.HistoryView) -> Any:
    return h.state("alpha").mean()


def contact(p: float) -> float:
    """Compliance of two blocks of modulus p; the traction on the left one closes a gap of 1e-3 at p = 1000."""
    sm = split_mesh(rectangle(8, 2, 2.0, 0.5), 0, 1.0)
    pr, P = node_pairs(sm), sm.mesh.points
    f = np.zeros(2 * sm.mesh.n_nodes)
    f[2 * pr.minus] = pr.weight
    ends: list[tuple[Any, Any]] = [(2 * np.flatnonzero(P[:, 0] < 1e-12), 0.0), (2 * np.flatnonzero(P[:, 0] > 2.0 - 1e-12), 0.0),
                                   (2 * np.arange(sm.mesh.n_nodes) + 1, 0.0)]
    r = solve_contact(ElasticProblem(sm.mesh, p * D_plane_strain(0.0)), f, Dirichlet(ends), pr, np.full(len(pr.minus), 1e-3))
    return float(f @ np.asarray(r.u).ravel())


def column(h: float) -> np.ndarray:
    """Two lowest eigenvalues of a column of section (1 + h) × 1."""
    m = box(6, 2, 2, 8.0, 1.0 + h, 1.0)
    dom = MeshDomain(m)
    left = np.flatnonzero(m.points[:, 0] < 1e-9)
    phys = MeshModal(MeshElasticity(dom, D_iso(0.3), (3 * left[:, None] + np.arange(3)).ravel()), repeated="ignore")
    return phys.modes_numpy(np.ones(dom.n_design), np.ones(dom.n_design), 2)[0]


def arch(h: float) -> float:
    """Displacement of an arch of stiffness 1 + h under the largest load it carries for h = 0, coming from zero load."""
    top = 1.0 - math.sqrt(0.2)
    P = (top ** 3 - 3 * top ** 2 + 2.4 * top) / (1.0 + h)
    if h == 0.0:
        return top
    r = np.roots([1.0, -3.0, 2.4, -P])
    return float(np.sort(r[np.abs(r.imag) < 1e-9].real)[0])


def test_ev2_six_events() -> None:
    d = {"contact, compliance": classify(lambda h: contact(1e3 * (1 + h)), 0.1),
         "yield, displacement": classify(lambda h: cell(METAL, LOAD, scale=W_YIELD * (1 + h)).value(elongation), 0.05),
         "yield, plastic strain": classify(lambda h: cell(METAL, LOAD, scale=W_YIELD * (1 + h)).value(plastic), 0.05),
         "damage, stress": classify(lambda h: cell(CRACK, stretch=E0_CRACK * (1 + h)).value(lambda v: v.stress()[..., 0].mean()), 0.1),
         "crossing, smaller eigenvalue": classify(lambda h: column(h)[0], 0.1, noise=1e-13),
         "crossing, KS of both": classify(lambda h: -np.logaddexp(*(-2e3 * column(h))) / 2e3, 0.1, noise=1e-13),
         "limit point, displacement": classify(arch, 0.1)}
    for k, r in d.items():
        print(f"EV2 {k}: {r.label}, left {r.left:.6g}, right {r.right:.6g}, jump {r.jump:.3g}")
    assert [r.label for r in d.values()] == ["directional"] * 5 + ["smooth", "discontinuous"]
    want = {"contact, compliance": (-2.5e-4, -5e-4),
            "yield, displacement": (-LOAD / W_YIELD / M_FLOW, -LOAD / W_YIELD / M),
            "yield, plastic strain": (-2 * G / (3 * G + HARD) * LOAD / W_YIELD / M_FLOW, 0.0),
            "damage, stress": (STRENGTH, -STRENGTH / 4)}
    for k, (left, right) in want.items():
        size = max(abs(left), abs(right))
        assert abs(d[k].left - left) <= 1e-3 * size and abs(d[k].right - right) <= 1e-3 * size, k
    assert d["limit point, displacement"].jump < -1.0 and math.isnan(d["limit point, displacement"].right)   # vertical


def test_ev3_the_adjoint_gives_one_side() -> None:
    """A billionth on either side of the first yielding: closed forms of both derivatives."""
    left = -LOAD / W_YIELD ** 2 / M_FLOW
    want = {elongation: (left, -LOAD / W_YIELD ** 2 / M), plastic: (2 * G / (3 * G + HARD) * left, 0.0)}
    for f, sides in want.items():
        for e, exact in zip((-1e-9, 1e-9), sides, strict=True):
            _, (g,) = cell(METAL, LOAD, scale=W_YIELD * (1 + e)).gradients([f])
            assert abs(g.scale[0] - exact) <= 1e-6 * abs(sides[0]) and g.near_switch == 4 and g.label == "directional"
    _, (g,) = cell(METAL, LOAD, scale=1.01 * W_YIELD).gradients([elongation])
    assert g.label == "smooth"


def test_ev4_a_central_difference_confirms_a_wrong_derivative() -> None:
    def f(h: float) -> float:
        return cell(METAL, LOAD, scale=W_YIELD * (1 + h)).value(elongation)
    r = classify(f, 0.05)
    mean = 0.5 * (r.left + r.right)
    central = (f(1e-5) - f(-1e-5)) / 2e-5
    assert abs(central / mean - 1) <= 1e-3                                                    # looks like a success
    assert min(abs(mean / r.left - 1), abs(mean / r.right - 1)) >= 0.1 and r.label == "directional"


# ---------------------------------------------------------------------------------------------- EV5: jumps of a path
def bar(elastic: int, levels: tuple[float, ...], scale: Any = None, check: bool = True) -> H.SolvedHistory:
    """One weak cell in series with ``elastic`` sound ones, pulled at the end; ``levels`` in units of the displacement at the
    peak. Softening to five times the strain at the peak, so more than four sound cells make the load drop at once."""
    h, n = 0.1, elastic + 1
    m = rectangle(n, 1, n * h, h)
    weak = m.points[m.cells].mean(axis=1)[:, 0] < h
    law = MaterialRegions.of_cells([PhysicalJ2(30e9 / 3, 30e9 / 2, 1e15), IsotropicDamage(
        30e9 / 3, 30e9 / 2, STRENGTH, 0.5 * 5 * E0_CRACK * h * STRENGTH, h)], weak.astype(int), 4)
    left, right = np.flatnonzero(m.points[:, 0] < 1e-12), np.flatnonzero(m.points[:, 0] > n * h - 1e-12)
    dofs = np.concatenate([2 * left, 2 * right, 2 * np.arange(m.n_nodes) + 1])
    path = [H.HistoryStep(TimeStep(k, 1.0), None, (dofs, np.concatenate([
        np.zeros(len(left)), np.full(len(right), x * n * h * E0_CRACK), np.zeros(m.n_nodes)]))) for k, x in enumerate(levels)]
    return H.SolvedHistory(HistoryProblem(m, law, on_outside="ignore"), path, scale, check=check, tol=1e-12)


def test_ev5_no_derivative_through_a_jump() -> None:
    long = bar(8, (0.5, 0.9, 6.0))
    assert long.problem.store.committed["damage"][0] > 0.99                                      # it stepped over the drop
    with pytest.raises(DerivativeRefused, match="step 3, between 0") as e:
        long.gradients([H.external_work])
    print(f"EV5: {e.value}; softening in the steps {list(long.softening)}")
    assert list(long.softening) == [2] and set(long.softening[2]) == {0, 1, 2, 3}                 # the weak cell
    _, (g,) = bar(8, (0.5, 0.9, 6.0), check=False).gradients([H.external_work])
    assert np.isfinite(g.scale).all()
    with pytest.raises(StepRejected):                                                           # small steps find the end
        bar(8, (0.5, 0.9, 0.98, 1.02))


def test_ev5_a_gradual_softening_is_accepted() -> None:
    levels = (0.5, 0.9, 1.1, 1.3, 1.6)                                  # run 2 ended behind the complete failure at 1.67
    rng = np.random.default_rng(3)
    w, d = rng.uniform(0.9, 1.1, 3), rng.normal(size=3)
    run = bar(2, levels, w)
    _, (g,) = run.gradients([H.external_work])
    slope = float(g.scale @ d)
    central = min(abs((bar(2, levels, w + h * d).value(H.external_work) - bar(2, levels, w - h * d).value(H.external_work))
                      / (2 * h) - slope) for h in (1e-3, 1e-4, 1e-5))
    print(f"EV5: gradual softening in the steps {sorted(run.softening)}, central difference {central / abs(slope):.1e}")
    assert central <= 1e-6 * abs(slope) and sorted(run.softening) == [2, 3, 4]


# ---------------------------------------------------------------------------------------------- EV6: no false alarm
def beam(m: Mesh, law: Any, levels: Any, dt: float = 1.0) -> H.SolvedHistory:
    dim, L = m.dim, float(m.points[:, 0].max())
    left, end = np.flatnonzero(m.points[:, 0] < 1e-9), np.flatnonzero(m.points[:, 0] > L - 1e-9)
    fixed = (dim * left[:, None] + np.arange(dim)).ravel()
    f = np.zeros(m.n_nodes * dim)
    f[dim * end + 1] = -1.0 / len(end)
    path = [H.HistoryStep(TimeStep(n * dt, dt), x * f, (fixed, np.zeros(len(fixed)))) for n, x in enumerate(levels)]
    return H.SolvedHistory(HistoryProblem(m, law, on_outside="ignore"), path, tol=1e-11)


PATHS: dict[str, Callable[[], H.SolvedHistory]] = {
    "one step far into the plastic range": lambda: beam(rectangle(8, 3, 2.0, 1.0, element="T6"), PhysicalJ2(K, G, SY, 1e9), [6.5e7]),
    "to the collapse load and back": lambda: beam(rectangle(8, 3, 2.0, 1.0, element="T6"), PhysicalJ2(K, G, SY, 5e8),
                                                  [2e7, 4e7, 5e7, 6e7, 6.5e7, 7e7, 0.0]),
    "full reversals in one step": lambda: beam(perturb(rectangle(6, 3, 2.0, 1.0, element="T6"), 0.04, seed=5), Chaboche(
        K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0), [5e7, -5.5e7, 6e7, -6.5e7]),
    "Drucker-Prager, 3-D": lambda: beam(box(5, 2, 2, 2.0, 1.0, 1.0), DruckerPrager(K, G, 0.3, SY, hardening=4e9, a_flow=0.1),
                                        [2e7, 4e7, 5e7, 2e7]),
    "creep at constant load": lambda: beam(rectangle(8, 3, 2.0, 1.0, element="T6"), NortonCreep(K, G, 1e-6, 1e8, 4.0),
                                           [1e7] * 8, 400.0),
    "viscoelastic, loaded and released": lambda: beam(rectangle(8, 3, 2.0, 1.0), GeneralizedMaxwell(
        PronySeries(1e6, [2e6, 3e6], [1.0, 100.0]), PronySeries(5e6, [4e6], [10.0])), [1e3, 1e3, 0.0, 0.0], 20.0)}


@pytest.mark.parametrize("name", list(PATHS))
def test_ev6_continuous_paths_pass(name: str) -> None:
    run = PATHS[name]()
    run.gradients([H.end_compliance])
    print(f"EV6 {name}: points that soften {({n: len(v) for n, v in run.softening.items()})}")
    assert name.startswith("Drucker") or not run.softening


# ---------------------------------------------------------------------------------------------- EV7: the trace itself
def test_ev7_trace() -> None:
    run = PATHS["to the collapse load and back"]()
    before = {k: v.copy() for k, v in run.problem.store.committed.items()}, run.problem.u.copy(), list(run.problem.times)
    for n in range(len(run.path)):
        t = run.trace(n)
        assert t.continuous and t.share <= 0.25 and 0.0 <= t.start < t.end <= 1.0
    after = run.problem.store.committed
    assert all(np.array_equal(before[0][k], after[k]) for k in after)
    assert np.array_equal(before[1], run.problem.u) and before[2] == run.problem.times                # it left no trace
    t = bar(8, (0.5, 0.9, 6.0)).trace(2)
    peak = (1.0 - 0.9) / (6.0 - 0.9)
    print(f"EV7: jump at {peak:.4f} of the step, found between {t.start:.4f} and {t.end:.4f}: {t.reason[:60]}")
    assert not t.continuous and t.start <= peak <= t.end and t.end - t.start <= 2.0 ** -9


def test_ev8_the_check_can_be_left_out() -> None:
    a, b = (PATHS["to the collapse load and back"]() for _ in range(2))
    b.check = False
    assert np.array_equal(a.gradients([H.external_work])[1][0].scale, b.gradients([H.external_work])[1][0].scale)
