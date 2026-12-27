"""AJ — gradients of the history of a part (preregistration: docs/foundations/prereg/FD_S07_adjoint_of_parts.md)."""
import math
from dataclasses import replace

import numpy as np
import pytest

from toporlogy.core.update_derivative import DerivativeUnavailable
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.mesh.mesh import Mesh, box, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, cut_open, interface_facets
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.optimization.history_adjoint import SolvedHistory, StateMismatch, end_compliance

E, NU, SY, H = 200000.0, 0.3, 250.0, 8000.0
UP = Course([0.0, 1.0], [0.0, 1.0])


def law(sy=SY, h=H):
    return PhysicalJ2(E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU)), sy, hardening=h)


def tied(p=1.0):
    """Two blocks whose meshes do not fit, held below, loaded at a reference point beside the upper one, on a spring."""
    a, b = box(3, 2, 2, 12.0, 8.0, 6.0, "T10"), box(2, 2, 2, 12.0, 8.0, 6.0, "T10")
    mesh = Mesh(np.vstack([a.points, b.points + [0.0, 0.0, 6.0]]), np.vstack([a.cells, b.cells + a.n_nodes]), "T10")
    f = mesh.boundary_facets()
    c, low = mesh.points[mesh.facet_nodes(f)].mean(axis=1), f[:, 0] < a.n_cells
    m = ElasticModel(mesh, Elastic(E, NU)).fix(lambda x: x[:, 2] < 1e-9)
    m.tie(f[low & (np.abs(c[:, 2] - 6.0) < 1e-9)], f[~low & (np.abs(c[:, 2] - 6.0) < 1e-9)])
    m.remote("P", f[~low & (np.abs(c[:, 2] - 12.0) < 1e-9)], [6.0, 4.0, 20.0]).spring_remote("P", {"ux": 3e4})
    return m.load_remote("P", force=[2600.0 * p, 700.0 * p, 5000.0 * p], case="load")


def oblique(p=1.0):
    """Notched block in plane strain on a roller at 30 degrees, volume averaged in the cells."""
    m = rectangle(8, 6, 20.0, 12.0, "T6")
    x = m.points
    x = np.column_stack([x[:, 0] * (1.0 - 0.35 * np.exp(-((x[:, 1] - 6.0) / 2.5) ** 2)), x[:, 1]])
    t = math.radians(30.0)
    mesh = replace(m, points=x @ np.array([[math.cos(t), math.sin(t)], [-math.sin(t), math.cos(t)]]))
    e = ElasticModel(mesh, Elastic(E, NU), plane="strain").roller("bottom").fix(np.array([0]))
    return e.traction("top", 290.0 * p * np.array([-math.sin(t), math.cos(t)]), case="load")


def ring(p=1.0):
    m = rectangle(5, 3, 5.0, 3.0, "Q9")
    e = ElasticModel(replace(m, points=m.points + [6.0, 0.0]), Elastic(E, NU), plane="axisymmetric").fix("bottom", "y")
    return e.pressure("left", 170.0 * p, case="load")


def warm(p=1.0):
    e = ElasticModel(rectangle(5, 4, 10.0, 8.0, "Q9"), Elastic(E, NU, alpha=1.2e-5), plane="strain").fix("left").fix("right", "x")
    return e.temperature(lambda x: 60.0 + 9.0 * x[:, 1], case="heat").traction("top", [0.0, 120.0 * p], case="load")


CASES = {"tied": tied, "oblique": oblique, "ring": ring, "warm": warm}
WAYS = {"heat": Course([0.0, 0.4, 1.0], [0.0, 1.0, 1.0]), "load": Course([0.0, 0.8, 1.0], [0.0, 1.0, 0.7])}


def solved(name, sy=SY, h=H, p=1.0, steps=0.1, **options):
    m = CASES[name](p)
    part = PartHistory(m, law(sy, h))
    part.run({c: WAYS[c] for c in part.cases}, steps, {"end": 1.0}, tol=1e-12)
    return part, SolvedHistory.of_part(part, tol=1e-12, **options)


def test_aj1_an_elastic_part():
    m = tied()
    part = PartHistory(m, law(1e9))
    s = part.run({"load": UP}, 0.5, {"end": 1.0}, tol=1e-13)
    run = SolvedHistory.of_part(part, tol=1e-13)
    v, (g,) = run.gradients([end_compliance])
    by = run.by_case(g)["load"] @ np.array([UP(q.step.t_next) for q in run.path])
    u = s.U[:, -1]
    cells = np.einsum("eqk,eqk,eq->e", run._strain(u), run._ours(run._respond(1).stress).reshape(run._shape), run._dVs)
    print("AJ1", by / (2.0 * v[0]) - 1.0, np.abs(g.scale + cells).max() / np.abs(cells).max())
    assert by == pytest.approx(2.0 * v[0], rel=1e-9)
    np.testing.assert_allclose(g.scale, -cells, atol=1e-9 * np.abs(cells).max())


def answer(view):
    """Something of everything: displacements, the largest stress in the mean, plastic strain, supports."""
    s = view.stress(-1)
    return 1e3 * (view.u[-1] ** 2).sum() + 1e-3 * (view.volume[..., None] * s ** 2).sum() + 1e5 * (
        view.volume * view.state("alpha", 5)).sum() + 1e-6 * (view.reactions(-1) ** 2).sum()


@pytest.mark.parametrize("name", CASES)
def test_aj2_parts_that_yield(name):
    part, run = solved(name)
    v, (g,) = run.gradients([answer])
    share = float((part._plastic() > 0.0).mean())
    ways = np.array([[WAYS[c](q.step.t_next) for q in run.path] for c in part.cases])
    exact = {"sy": g.parameters["yield_stress"] * SY, "h": g.parameters["hardening"] * H,
             "p": run.by_case(g)["load"] @ ways[part.cases.index("load")]}
    base = {"sy": SY, "h": H, "p": 1.0}

    def at(k, d):
        return solved(name, **{k: base[k] * (1.0 + d)})[1].value(answer)
    for k in exact:
        d = 1e-5
        diff = (at(k, d) - at(k, -d)) / (2.0 * d)
        steps = 0.01 * 0.5 ** np.arange(6)
        rest = np.array([abs(at(k, q) - v[0] - q * exact[k]) for q in steps])
        order = np.median(np.log2(rest[:-1] / rest[1:]))
        print("AJ2", name, k, f"yielded {share:.2f}", exact[k], diff / exact[k] - 1.0, "order", order, g.near_switch)
        assert diff == pytest.approx(exact[k], rel=1e-6)
        assert order > 1.9
    assert share > 0.05


def test_aj3_memory():
    m = tied()
    part = PartHistory(m, law())
    part.run({"load": WAYS["load"]}, 0.025, {"end": 1.0})
    runs = {k: SolvedHistory.of_part(part, every=k) for k in (1, 4, 7)}
    out = {k: r.gradients([answer])[1][0] for k, r in runs.items()}
    print("AJ3", {k: r.kept_bytes / 1e6 for k, r in runs.items()}, len(runs[1].path))
    for k in (4, 7):
        assert runs[k].marks == runs[1].marks and runs[k].digests == runs[1].digests
        assert out[k].parameters == out[1].parameters
        np.testing.assert_array_equal(out[k].scale, out[1].scale)
        np.testing.assert_array_equal(np.array(out[k].loads), np.array(out[1].loads))
    assert runs[7].kept_bytes < 0.35 * runs[1].kept_bytes


@pytest.mark.parametrize("name", CASES)
def test_aj4_the_same_states(name):
    m = CASES[name]()
    part = PartHistory(m, law())
    s = part.run({c: WAYS[c] for c in part.cases}, 0.1, {"half": 0.5, "end": 1.0})
    run = SolvedHistory.of_part(part)
    t = [round(q.step.t_next, 9) for q in run.path]
    assert run.digests[t.index(0.5)] == s.state("half").digest and run.digests[-1] == s.state("end").digest


class Forgetful(PhysicalJ2):
    """Yields earlier with every call, and says nothing of it."""

    calls = 0

    def evaluate(self, kinematics, fields, state, request):
        self.calls += 1
        self.sy = SY * (1.0 - 1e-6 * self.calls)
        return super().evaluate(kinematics, fields, state, request)


def test_aj5_a_hidden_memory():
    part = PartHistory(oblique(), law())
    part.run({"load": WAYS["load"]}, 0.1, {"end": 1.0})
    part.hp.model.sy                                                                # the law itself
    bad = Forgetful(E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU)), SY, hardening=H)
    q = PartHistory(oblique(), bad)
    q.run({"load": WAYS["load"]}, 0.1, {"end": 1.0})
    run = SolvedHistory.of_part(q, every=5)
    with pytest.raises(StateMismatch, match="remembers something"):
        run.gradients([answer])


def test_aj6_rejected_steps():
    m = oblique(1.35)
    part = PartHistory(m, law(h=500.0))
    s = part.run({"load": UP}, 1.0, {"end": 1.0}, max_iter=4)
    rejected = sum(q["rejected"] for q in s.log)
    run = SolvedHistory.of_part(part, max_iter=4)
    v, (g,) = run.gradients([answer])
    print("AJ6", rejected, len(s.log), run.digests[-1] == s.state("end").digest)
    assert rejected > 0 and run.digests[-1] == s.state("end").digest

    def at(d):
        """The same steps with another yield stress."""
        other = PartHistory(oblique(1.35), law(SY * (1.0 + d), 500.0))
        return SolvedHistory(other.hp, run.path, energy=True, max_iter=30, tol=1e-12).value(answer)
    d = 1e-5
    fine = SolvedHistory(PartHistory(oblique(1.35), law(h=500.0)).hp, run.path, energy=True, max_iter=30, tol=1e-12)
    exact = fine.gradients([answer])[1][0].parameters["yield_stress"] * SY
    print("AJ6", (at(d) - at(-d)) / (2 * d) / exact - 1.0, g.parameters["yield_stress"] * SY / exact - 1.0)
    assert (at(d) - at(-d)) / (2 * d) == pytest.approx(exact, rel=1e-5)


def test_aj7_a_law_found_from_the_test_of_a_part():
    """Load and way of a notched bar, made with 250 MPa and 8 GPa; started from 200 MPa and 20 GPa."""
    def curve(sy, h):
        m = rectangle(8, 6, 20.0, 12.0, "T6")
        x = m.points
        mesh = replace(m, points=np.column_stack([x[:, 0] * (1.0 - 0.35 * np.exp(-((x[:, 1] - 6.0) / 2.5) ** 2)), x[:, 1]]))
        e = ElasticModel(mesh, Elastic(E, NU), plane="strain").fix("bottom", "y").fix(np.array([0]))
        e.fix("top", "y", value=0.05, case="pull")
        part = PartHistory(e, law(sy, h))
        part.run({"pull": UP}, 0.1, {"end": 1.0}, tol=1e-12)
        top = 2 * mesh.nodes_on("top") + 1 if hasattr(mesh, "nodes_on") else 2 * np.flatnonzero(np.abs(mesh.points[:, 1] - 12.0) < 1e-9) + 1
        run = SolvedHistory.of_part(part, tol=1e-12)
        J = [lambda view, n=n: view.reactions(n)[top].sum() for n in range(10)]
        v, g = run.gradients(J)
        return v, np.array([[q.parameters["yield_stress"], q.parameters["hardening"]] for q in g])
    seen, _ = curve(SY, H)
    p = np.array([200.0, 20000.0])
    for i in range(12):
        v, A = curve(*p)
        step = np.linalg.lstsq(A * p, seen - v, rcond=None)[0]
        p = p * (1.0 + np.clip(step, -0.5, 0.5))
        print("AJ7", i, p, np.abs(seen - v).max() / np.abs(seen).max())
        if np.abs(step).max() < 1e-9:
            break
    np.testing.assert_allclose(p, [SY, H], rtol=1e-5)


def test_aj8_refused():
    mesh = box(2, 2, 4, 4.0, 4.0, 20.0, "H8")
    mesh = replace(mesh, cell_tags=(mesh.cell_centroids()[:, 2] > 10.0).astype(int), regions={"low": 0, "high": 1})
    cut = cut_open(mesh, interface_facets(mesh, "low", "high"), "bolt")
    m = ElasticModel(cut, Elastic(E, NU)).fix("back").fix("front").pretension("bolt", force=500.0, case="load")
    part = PartHistory(m, law())
    with pytest.raises(ValueError, match="no steps yet"):
        SolvedHistory.of_part(part)
    part.run({"load": UP}, 0.5, {"end": 1.0})
    with pytest.raises(DerivativeUnavailable, match="keeps its length"):
        SolvedHistory.of_part(part)
    thin = PartHistory(ElasticModel(box(4, 4, 1, 10.0, 10.0, 0.2, "H8"), Elastic(E, NU), thin=True).fix("left").pressure("front", 1e-4), law())
    thin.run({"load": UP}, 1.0, {"end": 1.0})
    with pytest.raises(DerivativeUnavailable, match="thin cells"):
        SolvedHistory.of_part(thin)
    before = PartHistory(oblique(), law(), residual=lambda x, c: np.zeros((*x.shape[:2], 6)) + [1.0, 1.0, 0.6, 0, 0, 0])
    before.run({"load": UP}, 0.5, {"end": 1.0})
    with pytest.raises(ValueError, match="before the loads"):
        SolvedHistory.of_part(before)
    _, run = solved("warm")
    assert set(run.by_case(run.gradients([end_compliance])[1][0])) == {"load"}
    with pytest.raises(ValueError, match="not made from a part"):
        SolvedHistory(PartHistory(oblique(), law()).hp, run.path[:0] or [replace(run.path[0], f_ext=None, conditions=None, free_strain=None)]).by_case(None)
