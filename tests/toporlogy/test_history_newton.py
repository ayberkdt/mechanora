"""Time steps of the history solver: start, line search, step control
(docs/foundations/prereg/SE3_history_newton.md, HN1-HN14), and equilibrium at the level of rounding
(docs/foundations/prereg/SE8_rounding_level.md, RL1-RL4)."""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

from toporlogy.core.constitutive import ConstitutiveFailure, LinearElastic, MaterialResponse, TimeStep
from toporlogy.core.cyclic_plasticity import Chaboche
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.linear_elastic import isotropic_stiffness
from toporlogy.core.porous_plasticity import GTN
from toporlogy.core.regions import MaterialRegions
from toporlogy.core.viscoelastic import GeneralizedMaxwell, PronySeries
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected, _Free, _StepProblem
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle

K, G, SY = 160e9, 80e9, 400e6                               # synthetic metal [Pa]
OLD: dict[str, Any] = {"start": "boundary", "line_search": False}      # default of ``step`` until 24 Dec 2026


def j2() -> PhysicalJ2:
    return PhysicalJ2(K, G, SY, hardening=2e9)


def finite_j2() -> FiniteJ2Hencky:
    return FiniteJ2Hencky(K, G, SY, hardening=2e9)


def chaboche() -> Chaboche:
    return Chaboche(K, G, SY, C=(60e9, 10e9), gamma=(600.0, 60.0), Q=60e6, b=8.0)


def bar(n: int, element: str = "H8", ratio: int = 4) -> tuple[Mesh, np.ndarray, Callable[[float], np.ndarray]]:
    """Bar ratio × 1 × 1, clamped at x = 0, end displacement along x: mesh, prescribed DOFs, values at a nominal
    strain."""
    m = box(ratio * n, n, n, float(ratio), 1.0, 1.0, element=element)
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > ratio - 1e-9)
    pd = np.concatenate([m.dofs(a), 3 * b])
    return m, pd, lambda e: np.concatenate([np.zeros(3 * len(a)), np.full(len(b), ratio * e)])


def old_step(p: HistoryProblem, step: TimeStep, f_ext: np.ndarray | None, prescribed: tuple[Any, Any], tol: float = 1e-10,
             max_iter: int = 25) -> dict[str, Any]:
    """The loop of ``HistoryProblem.step`` before this slice, transcribed."""
    f = np.zeros(p.ndof) if f_ext is None else np.asarray(f_ext, float).reshape(p.ndof)
    pd, pv = np.asarray(prescribed[0], np.int64), np.asarray(prescribed[1], float)
    free = np.setdiff1d(np.unique(p.cell_dofs), pd)
    u = p.u.copy()
    u[pd] = pv
    scale_f = max(float(np.abs(f).max()), 1e-300)
    for it in range(max_iter + 1):
        r = p._evaluate(u, step, energy=p.measure == "finite")
        fint, Ke = p._internal(r, u)
        res = fint - f
        rmax = float(np.abs(res[free]).max())
        scale_f = max(scale_f, float(np.abs(fint).max()))
        if rmax <= tol * scale_f:
            break
        if it == max_iter:
            raise StepRejected("old loop: no convergence")
        Kt = p.pattern.assemble(Ke).tocsr()
        u[free] += p.factorize(Kt, free).solve(-res[free])
    p.store.set_trial(r.trial_state)
    p.store.commit()
    p.u = u
    return {"u": u.copy(), "stress": r.stress.reshape(p.ne, p.nq, p.k).copy(), "reactions": res[pd].copy(),
            "iterations": it}


HN1 = {
    "J2 H8": (j2, "H8", (0.002, 0.004, 0.003)), "J2 Q4": (j2, "Q4", (0.002, 0.004, 0.003)),
    "finite J2 H8": (finite_j2, "H8", (0.002, 0.004)),
    "generalised Maxwell H8": (lambda: GeneralizedMaxwell(PronySeries(0.4 * G, np.array([0.3 * G, 0.3 * G]),
                                                                       np.array([0.2, 2.0])),
                                                          PronySeries(K, np.array([]), np.array([]))), "H8",
                               (0.002, 0.004, 0.001)),
    "GTN H8": (lambda: GTN(K, G, SY, 1.5, 1.0, 2.25, 0.01, hardening=5e8), "H8", (2e-4, 5e-4, 3e-4)),
}


@pytest.mark.parametrize("name", HN1)
def test_hn1_the_old_start_is_unchanged(name: str) -> None:
    make, element, strains = HN1[name]
    if element == "Q4":
        m = rectangle(8, 2, 4.0, 1.0)
        a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 4.0 - 1e-9)
        pd = np.concatenate([m.dofs(a), 2 * b])

        def pv(e: float) -> np.ndarray:
            return np.concatenate([np.zeros(2 * len(a)), np.full(len(b), 4.0 * e)])
    else:
        m, pd, pv = bar(2)
    new, old = HistoryProblem(m, make()), HistoryProblem(m, make())
    its = []
    for k, e in enumerate(strains):
        step = TimeStep(0.5 * k, 0.5)
        try:
            r = new.step(step, prescribed=(pd, pv(e)), **OLD)
        except StepRejected:                                 # then the old loop rejects it too (run 1: it cannot unload)
            with pytest.raises((StepRejected, ConstitutiveFailure)), np.errstate(all="ignore"):
                old_step(old, step, None, (pd, pv(e)))
            assert np.array_equal(new.u, old.u)
            its.append(None)
            continue
        o = old_step(old, step, None, (pd, pv(e)))
        its.append(r.iterations)
        assert r.iterations == o["iterations"] and r.start == "boundary"
        assert np.array_equal(r.u, o["u"]) and np.array_equal(r.stress, o["stress"])
        assert np.array_equal(r.reactions, o["reactions"])
        assert all(np.array_equal(new.store.committed[f], old.store.committed[f]) for f in new.store.fields)
    print(f"HN1 {name}: iterations {its} (None: rejected by both), bit for bit")
    assert its[0] is not None


def test_hn2_j2_bar_of_the_finding() -> None:
    m, pd, pv = bar(8)
    p = HistoryProblem(m, j2())
    its = [p.step(TimeStep(float(k), 1.0), prescribed=(pd, pv(e)), start="auto", line_search=True)
           for k, e in enumerate((0.002, 0.004))]
    print(f"HN2 {p.ndof} unknowns: iterations {[r.iterations for r in its]}, starts {[r.start for r in its]}, "
          f"factorisations {p.cost.factorizations}, methods {p.cost.methods}")
    q = HistoryProblem(m, j2())
    q.step(TimeStep(0.0, 1.0), prescribed=(pd, pv(0.002)), **OLD)
    with pytest.raises(StepRejected):
        q.step(TimeStep(1.0, 1.0), prescribed=(pd, pv(0.004)), **OLD)


@pytest.mark.parametrize("element", ["H8", "T10"])
def test_hn3_an_elastic_step_needs_no_correction(element: str) -> None:
    m, pd, pv = bar(1 if element == "T10" else 3, element)
    for model in (j2(), LinearElastic(isotropic_stiffness(200e9, 0.3))):
        r = HistoryProblem(m, model).step(TimeStep(0.0, 1.0), prescribed=(pd, pv(5e-4)), start="tangent")
        print(f"HN3 {element} {model.name}: {r.iterations} corrections, residual {r.record.residuals[-1]:.1e}")
        assert r.iterations == 0
    if element == "T10":
        with pytest.raises(StepRejected):
            HistoryProblem(m, j2()).step(TimeStep(0.0, 1.0), prescribed=(pd, pv(5e-4)), **OLD)


@pytest.mark.parametrize("name", ["J2", "Chaboche", "finite J2"])
def test_hn4_the_state_does_not_depend_on_the_start(name: str) -> None:
    make = {"J2": j2, "Chaboche": chaboche, "finite J2": finite_j2}[name]
    m, pd, pv = bar(2)
    out = {}
    for start in ("boundary", "tangent", "secant", "auto"):
        p = HistoryProblem(m, make())
        out[start] = [p.step(TimeStep(float(k), 1.0), prescribed=(pd, pv(e)), start=start, line_search=True)
                      for k, e in enumerate((0.002, 0.004, 0.001))]
    worst_u = worst_s = 0.0
    for start in ("tangent", "secant", "auto"):
        for a, b in zip(out[start], out["boundary"], strict=True):
            worst_u = max(worst_u, float(np.abs(a.u - b.u).max() / np.abs(b.u).max()))
            worst_s = max(worst_s, float(np.abs(a.stress - b.stress).max() / SY))
    print(f"HN4 {name}: u {worst_u:.1e}, stress {worst_s:.1e} of the yield stress; starts "
          f"{ {s: [r.start for r in v] for s, v in out.items()} }")
    assert worst_u <= 1e-8 and worst_s <= 1e-7


def _notched() -> tuple[Any, ...]:
    m = box(24, 6, 3, 4.0, 1.0, 0.5)
    X = m.points.copy()
    X[:, 1] = 0.5 + (X[:, 1] - 0.5) * (1.0 - 0.4 * np.exp(-((X[:, 0] - 2.0) / 0.3) ** 2))
    m = Mesh(X, m.cells, "H8")
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 4.0 - 1e-9)
    pd = np.concatenate([m.dofs(a), 3 * b])
    return m, j2(), [(None, (pd, np.concatenate([np.zeros(3 * len(a)), np.full(len(b), 4.0 * e)])), 1.0)
                     for e in (0.001, 0.002, 0.004, 0.006, 0.004, 0.0)]


def _cantilever(element: str = "H8", forces: tuple[float, ...] = (8e6, 12e6, 14e6, 7e6, 0.0, -12e6)) -> tuple[Any, ...]:
    m = box(12, 3, 3, 6.0, 1.0, 1.0) if element == "H8" else box(8, 2, 2, 6.0, 1.0, 1.0, element=element)
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 6.0 - 1e-9)
    steps = []
    for P in forces:
        f = np.zeros(3 * m.n_nodes)
        f[3 * b + 2] = P / len(b)
        steps.append((f, (m.dofs(a), np.zeros(3 * len(a))), 1.0))
    return m, j2(), steps


def _torsion() -> tuple[Any, ...]:
    m = box(4, 4, 8, 1.0, 1.0, 2.0)
    a, b = m.nodes_where(lambda X: X[:, 2] < 1e-9), m.nodes_where(lambda X: X[:, 2] > 2.0 - 1e-9)
    Y = m.points[b] - np.array([0.5, 0.5, 2.0])
    pd = np.concatenate([m.dofs(a), 3 * b, 3 * b + 1])
    return m, chaboche(), [(None, (pd, np.concatenate([np.zeros(3 * len(a)), -t * Y[:, 1], t * Y[:, 0]])), 1.0)
                           for t in (0.01, 0.02, 0.0, -0.02)]


def _punch(element: str) -> tuple[Any, ...]:
    m = rectangle(16, 8, 2.0, 1.0, element=element) if element == "Q4" else rectangle(8, 4, 2.0, 1.0, element=element)
    low = m.nodes_where(lambda X: X[:, 1] < 1e-9)
    top = m.nodes_where(lambda X: (X[:, 1] > 1.0 - 1e-9) & (X[:, 0] < 0.5 + 1e-9))
    pd = np.concatenate([m.dofs(low), 2 * top + 1])
    law = DruckerPrager(K, G, 0.3, SY, hardening=2e9, a_flow=0.05)
    return m, law, [(None, (pd, np.concatenate([np.zeros(2 * len(low)), np.full(len(top), -d)])), 1.0)
                    for d in (0.001, 0.002, 0.004, 0.008)]


def _upsetting() -> tuple[Any, ...]:
    m = box(6, 6, 6, 1.0, 1.0, 1.0)
    a, b = m.nodes_where(lambda X: X[:, 2] < 1e-9), m.nodes_where(lambda X: X[:, 2] > 1.0 - 1e-9)
    pd = np.concatenate([m.dofs(a), 3 * b, 3 * b + 1, 3 * b + 2])
    return m, finite_j2(), [(None, (pd, np.concatenate([np.zeros(3 * len(a) + 2 * len(b)), np.full(len(b), -d)])), 1.0)
                            for d in np.linspace(0.025, 0.2, 8)]


def _relaxation() -> tuple[Any, ...]:
    m, pd, pv = bar(3)
    return m, Perzyna(K, G, SY, 2e9, 1.0, SY, 5.0), [(None, (pd, pv(e)), dt) for e, dt in
                                                      ((0.004, 1e-3), (0.004, 1.0), (0.004, 100.0), (0.0, 1e-3))]


HN5: dict[str, Callable[[], tuple[Any, ...]]] = {
    "notched bar": _notched, "cantilever": _cantilever, "torsion": _torsion, "punch Q4": lambda: _punch("Q4"),
    "punch T6": lambda: _punch("T6"), "upsetting": _upsetting, "relaxation": _relaxation,
    # post hoc: the registered cantilever never yields (H8 locks in bending); M_p / L = 16.7 MN for this section
    "cantilever T10, yielding": lambda: _cantilever("T10", (10e6, 13e6, 15e6, 7e6, 0.0, -14e6))}


@pytest.mark.parametrize("name", HN5)
def test_hn5_problems_that_were_not_explored(name: str) -> None:
    m, model, steps = HN5[name]()

    flow: list[float] = []

    def run(**options: Any) -> list[Any]:
        p, t, out = HistoryProblem(m, model), 0.0, []
        for f, prescribed, dt in steps:
            try:
                with np.errstate(all="ignore"):
                    r = p.step(TimeStep(t, dt), f, prescribed, **options)
                out.append(f"{r.iterations}{r.start[0]}")
                flow.append(float(np.mean(r.diagnostics["plastic"])) if "plastic" in r.diagnostics else 0.0)
            except StepRejected:
                out.append("x")
                break
            t += dt
        return out
    new, old = run(start="auto", line_search=True), run(**OLD)
    print(f"HN5 {name} ({3 * m.n_nodes if m.dim == 3 else 2 * m.n_nodes} unknowns): {' '.join(new)}   old start: "
          f"{' '.join(old)}; largest share of points that flow {max(flow):.2f}")
    assert "x" not in new


def test_hn6_gtn_step() -> None:
    m = box(6, 2, 2, 6.0, 2.0, 2.0)
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 6.0 - 1e-9)
    pd = np.concatenate([m.dofs(a), m.dofs(b)])
    tip = np.zeros((len(b), 3))
    tip[:, 0] = 6.0 * 1e-2
    p = HistoryProblem(m, GTN(K, G, SY, 1.5, 1.0, 2.25, 0.01, hardening=5e8))
    r = p.step(TimeStep(0.0, 1.0), prescribed=(pd, np.concatenate([np.zeros(3 * len(a)), tip.ravel()])), start="auto",
               line_search=True)
    print(f"HN6 GTN, one step of 1 %: {r.iterations} iterations, step lengths {r.record.step_lengths}")


def test_hn7_line_search_on_unloading() -> None:
    m, pd, pv = bar(2)
    for search in (False, True):
        p = HistoryProblem(m, j2())
        for k, e in enumerate((0.003, 0.006)):
            p.step(TimeStep(float(k), 1.0), prescribed=(pd, pv(e)), start="auto", line_search=search)
        if not search:                                                # "tangent" meets the end at once since SE10
            with pytest.raises(StepRejected):
                p.step(TimeStep(2.0, 1.0), prescribed=(pd, pv(0.003)), start="boundary", line_search=False)
        else:
            r = p.step(TimeStep(2.0, 1.0), prescribed=(pd, pv(0.003)), start="boundary", line_search=True)
            print(f"HN7 with line search: {r.iterations} iterations, step lengths {r.record.step_lengths}")


def test_hn8_rollback_and_repetition() -> None:
    m, pd, pv = bar(2)
    kw: dict[str, Any] = {"start": "auto", "line_search": True}
    p, q = HistoryProblem(m, j2()), HistoryProblem(m, j2())
    for h in (p, q):
        for k, e in enumerate((0.002, 0.004)):
            h.step(TimeStep(float(k), 1.0), prescribed=(pd, pv(e)), **kw)
    before = (p.u.copy(), {f: v.copy() for f, v in p.store.committed.items()}, p._last, list(p.times), p.store.n_commits)
    with pytest.raises(StepRejected) as e:
        p.step(TimeStep(2.0, 1.0), prescribed=(pd, pv(0.006)), max_iter=1, **kw)
    assert e.value.record is not None and e.value.cost is not None and e.value.cost.evaluations >= 2
    assert np.array_equal(p.u, before[0]) and p._last is before[2] and p.times == before[3]
    assert p.store.n_commits == before[4] and p.store.trial is None and p.n_rejected == 1
    assert all(np.array_equal(p.store.committed[f], before[1][f]) for f in before[1])
    a, b = (h.step(TimeStep(2.0, 1.0), prescribed=(pd, pv(0.006)), **kw) for h in (p, q))
    assert np.array_equal(a.u, b.u) and np.array_equal(a.stress, b.stress) and a.start == b.start == "secant"
    assert all(np.array_equal(p.store.committed[f], q.store.committed[f]) for f in p.store.fields)


def test_hn9_step_control() -> None:
    m, pd, pv = bar(2)

    def loads(t: float) -> tuple[None, tuple[np.ndarray, np.ndarray]]:
        return None, (pd, pv(0.01 * t))
    p = HistoryProblem(m, j2())
    path = p.advance(1.0, 1.0, loads, max_iter=3)            # three iterations are not enough for the whole step
    print(f"HN9: {path.rejected} rejected, times {[round(t, 6) for t in path.times]}")
    dts = np.diff([0.0, *path.times])
    assert path.ok and path.rejected >= 1 and path.times[-1] == 1.0 and np.all(dts > 0.0)
    assert len(path.records) == len(path.results) + path.rejected and path.t == 1.0
    q = HistoryProblem(m, j2())
    t = 0.0
    for t1 in path.times:
        q.step(TimeStep(t, t1 - t), prescribed=(pd, pv(0.01 * t1)), start="auto", line_search=True)
        t = t1
    assert np.array_equal(p.u, q.u) and all(np.array_equal(p.store.committed[f], q.store.committed[f])
                                            for f in p.store.fields)
    assert path.cost.evaluations == p.cost.evaluations and p.n_rejected == path.rejected
    z = HistoryProblem(m, j2())
    stop = z.advance(1.0, 1.0, loads, dt_min=0.2, max_iter=1)
    assert not stop.ok and stop.reason.startswith("step to t =") and stop.t == (z.times[-1] if z.times else 0.0)
    last = HistoryProblem(m, j2()).advance(2.0, 0.5, loads, keep="last")
    assert last.ok and len(last.results) == 1 and last.times[-1] == 2.0 and len(last.times) == 4


class _TooStiff:
    """J2 whose tangent is 5 % too stiff: the negative control of the tangent check."""

    def __init__(self) -> None:
        self.m = j2()

    def __getattr__(self, name: str) -> Any:
        return getattr(self.m, name)

    def evaluate(self, *a: Any) -> MaterialResponse:
        r = self.m.evaluate(*a)
        r.tangent = 1.05 * r.tangent
        return r


def test_hn10_tangent_check() -> None:
    m = box(4, 2, 2, 2.0, 1.0, 1.0)
    rng = np.random.default_rng(11)
    noise = 1e-4 * rng.standard_normal(m.points.shape)
    laws = {"J2": (j2(), 4e-3), "finite J2": (finite_j2(), 2e-2),
            "Drucker-Prager": (DruckerPrager(K, G, 0.3, SY, hardening=2e9, a_flow=0.05), 6e-3), "too stiff": (_TooStiff(), 4e-3)}
    best = {}
    for name, (law, size) in laws.items():
        E = size * rng.standard_normal((3, 3))
        E -= np.eye(3) * (np.trace(E) + size) / 3.0
        p = HistoryProblem(m, law)
        c = p.tangent_check((m.points @ E.T + noise).reshape(-1), TimeStep(0.0, 1.0))
        best[name] = c
        print(f"HN10 {name}: best {c.best:.1e}, asymmetry {c.asymmetry:.1e}, errors "
              f"{' '.join(f'{e:.0e}' for e in c.errors)}")
    assert max(best[n].best for n in ("J2", "finite J2", "Drucker-Prager")) <= 1e-6
    assert best["Drucker-Prager"].asymmetry > 1e-3 and best["too stiff"].best > 1e-2


def test_hn11_negative_eigenvalues_of_a_perfect_column() -> None:
    m = box(12, 2, 2, 8.0, 1.0, 1.0)
    a, b = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 8.0 - 1e-9)
    pd = np.concatenate([m.dofs(a), 3 * b])
    p = HistoryProblem(m, FiniteJ2Hencky(K, G, 1e13))           # elastic in this range
    free = np.setdiff1d(np.arange(p.ndof), pd)
    seen = []
    for k in range(10):
        pv = np.concatenate([np.zeros(3 * len(a)), np.full(len(b), -8.0 * 0.005 * (k + 1))])
        r = p.step(TimeStep(float(k), 1.0), prescribed=(pd, pv), start="auto", line_search=True, stability=True)
        # the tangent at the converged state, from the state committed before the step (the law is elastic here)
        Kt = p.linearize(r.u, TimeStep(float(k), 1.0))[1].toarray()[np.ix_(free, free)]
        dense = int((np.linalg.eigvalsh(0.5 * (Kt + Kt.T)) < 0.0).sum())
        seen.append((r.negative, dense))
    print("HN11 end shortening 0.5 ... 5 %: negative eigenvalues (factorisation, dense)", seen)
    assert all(x == y for x, y in seen) and seen[0][0] == 0 and seen[-1][0] >= 1


def test_hn12_cost_and_record() -> None:
    m, pd, pv = bar(2)
    p = HistoryProblem(m, finite_j2())
    r1 = p.step(TimeStep(0.0, 1.0), prescribed=(pd, pv(0.01)), start="auto")
    r2 = p.step(TimeStep(1.0, 1.0), prescribed=(pd, pv(0.02)), start="auto")
    print(f"HN12 residuals {[f'{x:.0e}' for x in r1.record.residuals]}, orders {r1.record.order}, {r2.record.order}")
    assert r1.start == "tangent" and r2.start == "secant"
    assert r1.cost.evaluations == r1.iterations + 3 and r1.cost.factorizations == r1.iterations + 1      # one probe
    assert r2.cost.evaluations == r2.iterations + 1 and r2.cost.factorizations == r2.iterations
    assert p.cost.factorizations == r1.cost.factorizations + r2.cost.factorizations
    assert sum(p.cost.methods.values()) == p.cost.factorizations and p.cost.material_s > 0.0 and p.cost.factor_s > 0.0
    assert max(o for o in (r1.record.order, r2.record.order) if o is not None) >= 1.7


def test_hn13_energy_balance() -> None:
    m, pd, pv = bar(2)
    miss = []
    for n in (4, 8, 16, 32):
        p = HistoryProblem(m, j2())
        work = store = diss = 0.0
        R, u, psi, worst = np.zeros(len(pd)), np.zeros(p.ndof), 0.0, 0.0
        for k in range(n):
            r = p.step(TimeStep(k / n, 1.0 / n), prescribed=(pd, pv(0.008 * (k + 1) / n)), start="auto", line_search=True,
                       energy=True)
            du = r.u - u
            work += 0.5 * float((R + r.reactions) @ du[pd])
            de = np.einsum("eqkj,ej->eqk", p.B, du[p.cell_dofs])
            end, inner = float(r.reactions @ du[pd]), p.integrate(np.einsum("eqk,eqk->eq", r.stress, de))
            worst = max(worst, abs(end - inner) / abs(end))
            diss += p.integrate(r.diagnostics["dissipation"])
            psi, R, u = p.integrate(r.diagnostics["energy"]), r.reactions, r.u
        store = psi
        miss.append(abs(work - store - diss) / work)
        assert worst <= 1e-10, worst
    orders = [float(np.log2(a / b)) for a, b in zip(miss[:-1], miss[1:], strict=True)]
    print(f"HN13 work {work:.4e} J, stored {store:.4e}, dissipated {diss:.4e}; mismatch "
          f"{' '.join(f'{x:.1e}' for x in miss)}, orders {' '.join(f'{o:.2f}' for o in orders)}; virtual work {worst:.0e}")
    assert min(orders) >= 0.9


def test_hn14_refusals() -> None:
    m, pd, pv = bar(1)
    p = HistoryProblem(m, j2())
    with pytest.raises(ValueError, match="start:"):
        p.step(TimeStep(0.0, 1.0), prescribed=(pd, pv(1e-3)), start="guess")
    with pytest.raises(ValueError, match="solver:"):
        HistoryProblem(m, j2(), solver="fastest")
    with pytest.raises(ValueError, match="t_end"):
        p.advance(0.0, 1.0, lambda t: (None, (pd, pv(0.0))))
    with pytest.raises(ValueError, match="keep"):
        p.advance(1.0, 1.0, lambda t: (None, (pd, pv(0.0))), keep="some")
    # no support in y and z: the tangent is singular; the step is rejected, not a bare RuntimeError
    x0, x1 = m.nodes_where(lambda X: X[:, 0] < 1e-9), m.nodes_where(lambda X: X[:, 0] > 4.0 - 1e-9)
    loose = np.concatenate([3 * x0, 3 * x1])
    v = np.concatenate([np.zeros(len(x0)), np.full(len(x1), 4e-2)])
    before = p.u.copy()
    try:
        r = p.step(TimeStep(0.0, 1.0), prescribed=(loose, v), start="auto", line_search=True)
        print(f"HN14 body that can move: accepted with |u| = {np.abs(r.u).max():.1e}")
    except StepRejected as e:
        print(f"HN14 body that can move: {str(e)[:110]}")
        assert np.array_equal(p.u, before)


# ---------------------------------------------------------------------------------------------- SE8: rounding level
def torn(tol: float = 1e-10) -> tuple[HistoryProblem, list[Any], np.ndarray]:
    """Bar of nine cells of 0.1 m, pulled in one step beyond the complete failure of its first cell and then further.
    Displacements in units of the one at the peak."""
    E, s0, h = 30e9, 3e6, 0.1
    m = rectangle(9, 1, 0.9, h)
    weak = m.points[m.cells].mean(axis=1)[:, 0] < h
    law = MaterialRegions.of_cells([PhysicalJ2(E / 3, E / 2, 1e15), IsotropicDamage(
        E / 3, E / 2, s0, 0.5 * 5 * s0 / E * h * s0, h)], weak.astype(int), 4)
    p = HistoryProblem(m, law, on_outside="ignore")
    a, b = np.flatnonzero(m.points[:, 0] < 1e-12), np.flatnonzero(m.points[:, 0] > 0.9 - 1e-12)
    pd = np.concatenate([2 * a, 2 * b, 2 * np.arange(m.n_nodes) + 1])
    ends = np.array([0.9, 6.0, 6.5, 7.0, 8.0]) * 0.9 * s0 / E
    out = [p.step(TimeStep(float(n), 1.0), None, (pd, np.concatenate([np.zeros(2), np.full(2, x), np.zeros(m.n_nodes)])),
                  tol=tol) for n, x in enumerate(ends)]
    return p, out, ends


def test_rl1_a_torn_bar_can_be_pulled_further() -> None:
    p, out, ends = torn()
    k = 1e-6                                                                          # residual stiffness of the law
    for r, x in zip(out[1:], ends[1:], strict=True):
        opening = r.u[2 * np.flatnonzero(np.isclose(p.mesh.points[:, 0], 0.1))]
        assert np.abs(opening / (x / (1 + 8 * k)) - 1).max() <= 1e-8
        assert float(r.reactions[2:4].sum()) == pytest.approx(k * 30e9 * x / (1 + 8 * k), rel=1e-6)
    notes = [n for r in out for n in r.record.notes]
    print(f"RL1: {len(notes)} of 5 steps at the rounding level; {notes[-1] if notes else ''}")
    assert notes and all("rounding level" in n for n in notes) and not out[0].record.notes


@pytest.mark.parametrize("law", [j2, chaboche, finite_j2])
def test_rl2_ordinary_steps_do_not_use_it(law: Callable[[], Any]) -> None:
    m, pd, pv = bar(2)
    p = HistoryProblem(m, law(), on_outside="ignore")
    for n, e in enumerate((1e-3, 3e-3, 6e-3, 2e-3)):
        r = p.step(TimeStep(float(n), 1.0), prescribed=(pd, pv(e)))
        assert not r.record.notes and r.record.residuals[-1] <= 1e-10


def test_rl3_an_unsolved_state_is_not_accepted() -> None:
    """The solution, displaced by a millionth of a millionth of the largest displacement."""
    m, pd, pv = bar(2)
    p = HistoryProblem(m, j2(), on_outside="ignore")
    p.step(TimeStep(0.0, 1.0), prescribed=(pd, pv(1e-3)))
    u = p.step(TimeStep(1.0, 1.0), prescribed=(pd, pv(1.2e-3)), tol=1e-13).u
    free = np.setdiff1d(np.arange(p.ndof), pd)
    prob = _StepProblem(p, TimeStep(2.0, 1.0), np.zeros(p.ndof), _Free(free, u, pd), False, p.cost, 1e-16)
    x = u[free]
    good = prob.measure(prob.linearize(x), x)[1]
    off = x + 1e-12 * np.abs(u).max() * np.random.default_rng(1).choice([-1.0, 1.0], len(x))
    bad = prob.measure(prob.linearize(off), off)[1]
    print(f"RL3: residual over |K||u| {good:.1e} at the solution, {bad:.1e} beside it")
    assert bad >= 100 * 8 * np.finfo(float).eps


def test_rl4_a_tolerance_out_of_reach() -> None:
    m, pd, pv = bar(2)
    runs = []
    for tol in (1e-12, 1e-30):
        p = HistoryProblem(m, chaboche(), on_outside="ignore")
        runs.append([p.step(TimeStep(float(n), 1.0), prescribed=(pd, pv(e)), tol=tol) for n, e in enumerate((1e-3, 4e-3, 1e-3))])
    worst = max(float(np.abs(a.u - b.u).max() / np.abs(a.u).max()) for a, b in zip(*runs, strict=True))
    print(f"RL4: displacements differ by {worst:.1e}; {[len(r.record.notes) for r in runs[1]]}")
    assert worst <= 1e-12 and all(r.record.notes for r in runs[1])
