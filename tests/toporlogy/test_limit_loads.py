"""S04 of the foundation plan: what a history does at a limit load (``docs/foundations/prereg/FD_S04_limit_loads.md``).

* LL1: huge displacements are no excuse for forces that are out of balance.
* LL2: collapse pressures of tubes and of a sphere, every cell with a projected change of volume.
* LL3: the same cells without it know no limit load.
* LL4: a strip with two deep notches, (2 + π)/√3 σ_y on the ligament.
* LL5: projected cells in elasticity: constant strains, nearly incompressible tube.
* LL6: the plain cells in plasticity against CalculiX; what is refused.
"""
from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from _calculix import CCX, beside, run_history
from toporlogy.core.constitutive import LinearElastic, TimeStep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.plane_stress import PlaneStress
from toporlogy.core.viscoplastic import PhysicalJ2
from toporlogy.fem.elements import D_iso
from toporlogy.fem.mesh.findings import check_history
from toporlogy.fem.mesh.history import HistoryProblem, StepRejected
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.part_history import Course, PartHistory
from toporlogy.solvers.newton import EXCUSED, Linearization, NewtonSettings, newton

E, NU, SY = 210e3, 0.3, 240.0
K, G = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
STEEL, IDEAL = Elastic(E, NU), PhysicalJ2(K, G, SY)
SHEAR = SY / math.sqrt(3.0)                                                                                 # yield stress in shear


def around_a_corner(mesh, a=10.0):
    """A mesh in (radius - a, angle) in its place."""
    r, w = mesh.points[:, 0] + a, mesh.points[:, 1]
    X = np.column_stack([r * np.cos(w), r * np.sin(w), *mesh.points.T[2:]])
    X[np.abs(X) < 1e-12] = 0.0
    return replace(mesh, points=X)


def body(kind, element, n):
    """(model with an inner pressure of its limit load, 10 inside and 20 outside)."""
    tube, sphere = 2.0 * SHEAR * math.log(2.0), 2.0 * SY * math.log(2.0)
    if kind == "tube around":
        m = ElasticModel(rectangle(n, 1, 10.0, 1.0, element, (10.0, 0.0)), STEEL, plane="axisymmetric").fix("bottom", "y").fix("top", "y")
    elif kind == "tube across":
        m = ElasticModel(around_a_corner(rectangle(n, n, 10.0, math.pi / 2, element)), STEEL, plane="strain").roller("bottom").roller("top")
    elif kind == "sphere around":
        m = ElasticModel(around_a_corner(rectangle(n, n, 10.0, math.pi / 2, element)), STEEL, plane="axisymmetric").roller("bottom")
    else:
        m = ElasticModel(around_a_corner(box(n, n, 1, 10.0, math.pi / 2, 2.5, element)), STEEL).roller("bottom").roller("top").roller("front").roller("back")
    return m.pressure("left", sphere if kind == "sphere around" else tube, case="p")


def last_load(m, dilatation, most=1.3, step=0.05, smallest=1e-3):
    """The largest factor of the load that was reached, and the history."""
    s = PartHistory(m, IDEAL, dilatation=dilatation).run({"p": Course([0, most], [0, most])}, step, {"end": most}, smallest)
    return s.log[-1]["t"], s


# ------------------------------------------------------------------------------------------------------ LL1
class Yielding:
    """A soft spring that carries less than 1 beside a stiff one: R = (tanh x - load, 1e6 (y - x))."""

    conservative = False

    def __init__(self, load):
        self.load = load

    def linearize(self, x):
        t = math.tanh(x[0])
        K_ = np.array([[1.0 - t * t + 1e-15, 0.0], [-1e6, 1e6]])
        return Linearization(np.array([t - self.load, 1e6 * (x[1] - x[0])]), K_, float(np.abs(K_).sum(axis=0).max()))

    def solve(self, lin, rhs):
        return np.linalg.solve(lin.matrix, rhs)


def test_ll1_newton_and_a_load_that_nothing_carries():
    settings = NewtonSettings(rtol=1e-10, eta_tol=1e-13, max_iter=40)
    good, bad = newton(Yielding(0.9), np.zeros(2), 1.0, settings), newton(Yielding(1.05), np.zeros(2), 1.0, settings)
    print(good.record.iterations, bad.record.code, bad.record.residuals[-1], bad.record.backward_errors[-1])
    assert good.converged and good.x == pytest.approx([math.atanh(0.9)] * 2, rel=1e-6)                                     # rounding of the stiff spring
    assert not bad.converged and min(bad.record.backward_errors) < 1e-13 and min(bad.record.residuals) > 0.04               # that would have been enough
    assert EXCUSED == 1e-6


def test_ll1_a_tube_beyond_its_limit_load():
    m = body("tube across", "T6", 4)
    part = PartHistory(m, IDEAL)
    s = part.run({"p": Course([0, 1.3], [0, 1.3])}, 0.05, {"end": 1.3}, 1e-3)
    size = float(np.ptp(m.mesh.points, axis=0).max())
    print(s.log[-1]["t"], s.log[-1]["displacement"], max(q["residual"] for q in s.log))
    assert s.stopped and max(q["residual"] for q in s.log) <= EXCUSED and s.log[-1]["displacement"] < size
    with pytest.raises(StepRejected):
        part.hp.step(TimeStep(part.t, 0.1), **part._at([Course([0], [1.1])], 0.0))


# ------------------------------------------------------------------------------------------------------ LL2
CASES = [("tube around", e, n) for e in ("T3", "Q4", "T6", "Q9") for n in (4, 8)] + [("tube across", e, n) for e in ("Q4", "T6", "Q9") for n in (4, 8)] + \
    [("sphere around", e, n) for e in ("Q4", "T6", "Q9") for n in (4, 8)] + [("tube in space", "H8", 5), ("tube in space", "T10", 3)]


@pytest.mark.parametrize(("kind", "element", "n"), CASES)
def test_ll2_collapse_pressures(kind, element, n):
    load, s = last_load(body(kind, element, n), "auto")
    print(kind, element, n, load, s.part.hp.nq, "points, projected to degree", s.part.hp.soft)
    assert s.stopped and (0.99 <= load <= 1.01 if element in ("T6", "Q9", "T10") else 0.99 <= load <= 1.03)


# ------------------------------------------------------------------------------------------------------ LL3
@pytest.mark.parametrize(("kind", "element", "n"), [("tube around", "T6", 8), ("tube around", "Q9", 8), ("tube around", "Q4", 8), ("tube across", "Q4", 8), ("tube across", "Q9", 8),
                                                    ("sphere around", "T6", 8), ("tube in space", "H8", 5), ("tube in space", "T10", 3)])
def test_ll3_plain_cells_know_no_limit_load(kind, element, n):
    load, s = last_load(body(kind, element, n), "full")
    print(kind, element, n, "plain:", load, "largest displacement", s.log[-1]["displacement"])
    assert load == 1.3 and not s.stopped


# ------------------------------------------------------------------------------------------------------ LL4
def notched(element, n, W=10.0, b=1.0, H=10.0):
    """A quarter of a strip with two deep notches: ligament 0 ≤ x ≤ b on y = 0, cells of size b/n at the tip, growing by 1.25."""
    def steps(total, first):
        h, x = first, [0.0]
        while x[-1] < total:
            x.append(x[-1] + h)
            h *= 1.25
        return np.array(x) * total / x[-1]
    h = b / n
    inner = b - steps(b, h)[::-1]
    x = np.concatenate([inner, b + steps(W - b, h)[1:]])
    y = steps(H, h)
    mesh = rectangle(len(x) - 1, len(y) - 1, float(len(x) - 1), float(len(y) - 1), element)
    P = np.column_stack([np.interp(mesh.points[:, 0], np.arange(len(x)), x), np.interp(mesh.points[:, 1], np.arange(len(y)), y)])
    mesh = replace(mesh, points=P)
    m = ElasticModel(mesh, STEEL, plane="strain").roller("left").fix(np.flatnonzero((P[:, 1] == 0.0) & (P[:, 0] <= b + 1e-9)), "y")
    return m.fix("top", "y", 1.0, case="pull")


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6"])
def test_ll4_a_strip_with_two_deep_notches(element):
    """The end is pulled until the force stays; the force is the reaction there. In the first run the pull was a fourth of this and the
    force still grew."""
    found = []
    for n in (4, 8):
        m = notched(element, n)
        s = PartHistory(m, IDEAL).run({"pull": Course([0, 1], [0, 0.12])}, 0.025, {"end": 1.0})
        force = np.array([q["reactions"]["top"][1] for q in s.log])
        found.append(force[-1] / (2.0 * SHEAR * (1.0 + math.pi / 2)))
        print(element, n, "cells", m.mesh.n_cells, "force over the exact one", found[-1], "still growing by", force[-1] / force[-4] - 1.0, s.stopped)
        assert not s.stopped and force[-1] / force[-4] - 1.0 < 0.005
    assert 0.99 < found[1] < 1.05 and found[1] < found[0] + 1e-3


# ------------------------------------------------------------------------------------------------------ LL5
def hooke(nu):
    return LinearElastic(1000.0 * D_iso(nu))


@pytest.mark.parametrize(("element", "plane"), [("Q4", "strain"), ("Q9", "strain"), ("T3", "axisymmetric"), ("T6", "axisymmetric"), ("Q4", "axisymmetric"), ("Q9", "axisymmetric"), ("H8", "3d"), ("T10", "3d")])
def test_ll5_constant_strains(element, plane):
    """Displacements that are linear in the place on the whole surface: linear inside, constant stress. The change of volume of such a
    motion is constant, so nothing is lost by the projection."""
    rng = np.random.default_rng(1)
    mesh = perturb(box(3, 3, 3, 2.0, 1.0, 1.0, element) if plane == "3d" else rectangle(4, 4, 2.0, 1.0, element, (1.0, 0.0)), 0.15, seed=4)
    if element == "T10":                                                                    # curved cells: more points than a polynomial has terms
        mesh = replace(mesh, points=mesh.points + 0.02 * np.sin(3.0 * mesh.points[:, [1, 2, 0]]))
    dim = mesh.dim
    A = 1e-3 * rng.standard_normal((dim, dim)) if plane != "axisymmetric" else 1e-3 * np.diag([1.0, -0.4])
    hp = HistoryProblem(mesh, hooke(0.4999), plane="strain" if plane == "3d" else plane, dilatation="projected", on_outside="ignore")
    u = (mesh.points @ A.T).ravel()
    edge = np.unique(np.concatenate([mesh.facet_nodes(f).ravel() for f in mesh.facet_sets.values()]))
    dofs = (dim * edge[:, None] + np.arange(dim)).ravel()
    r = hp.step(TimeStep(0.0, 1.0), prescribed=(dofs, u[dofs]))
    s = r.stress.reshape(-1, r.stress.shape[-1])
    print(element, plane, hp.soft, np.abs(r.u - u).max() / np.abs(u).max(), np.ptp(s, axis=0).max() / np.abs(s).max())
    assert hp.soft is not None and np.abs(r.u - u).max() < 1e-9 * np.abs(u).max() and np.ptp(s, axis=0).max() < 1e-7 * np.abs(s).max()


@pytest.mark.parametrize("element", ["Q4", "Q9", "T6"])
def test_ll5_a_tube_that_hardly_changes_its_volume(element):
    """ν = 0.4999, plane strain, pressure inside: u = p a² (1 + ν)/(E (b² - a²)) ((1 - 2 ν) r + b²/r)."""
    nu, a, b, p = 0.4999, 10.0, 20.0, 1.0
    exact = lambda r: p * a * a * (1 + nu) / (1000.0 * (b * b - a * a)) * ((1 - 2 * nu) * r + b * b / r)                               # noqa: E731
    out = {}
    for how in ("projected", "full"):
        errors = []
        for n in (4, 8):
            m = ElasticModel(around_a_corner(rectangle(n, n, 10.0, math.pi / 2, element)), Elastic(1000.0, nu), plane="strain").roller("bottom").roller("top").pressure("left", p)
            hp = HistoryProblem(m.mesh, hooke(nu), plane="strain", dilatation=how, on_outside="ignore")
            hp.in_space = hp.soft is None
            red = m.reduce(["load"])
            u = hp.step(TimeStep(0.0, 1.0), m.loads()[1][:, 0], conditions=(red.T, red.masters, red.u0[:, 0])).u.reshape(-1, 2)
            i = m.mesh.node_sets["left"]
            errors.append(abs(np.linalg.norm(u[i], axis=1).mean() / exact(a) - 1.0))
        out[how] = errors
    print(element, out)
    assert out["projected"][1] < 0.02 and out["projected"][1] < 0.6 * out["projected"][0] + 1e-4
    assert element != "Q4" or out["full"][1] > 0.3


# ------------------------------------------------------------------------------------------------------ LL6
@pytest.mark.parametrize("element", [pytest.param(e, marks=[pytest.mark.calculix, pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")]) for e in ("H8", "Q4")])
def test_ll6_plain_cells_in_calculix(element, tmp_path):
    if element == "H8":
        m = ElasticModel(perturb(box(6, 2, 2, 60.0, 20.0, 20.0, element), 0.1, seed=3), STEEL).fix("left").traction("right", [0.0, -20.0, 6.0], case="F").pressure("top", 5.0, case="F")
    else:
        m = ElasticModel(perturb(rectangle(12, 4, 60.0, 20.0, element), 0.1, seed=3), STEEL, plane="strain").fix("left").traction("right", [0.0, -20.0], case="F").pressure("top", 5.0, case="F")
    s = PartHistory(m, PhysicalJ2(K, G, SY, 2000.0), dilatation="full").run({"F": Course([0, 1, 2], [0, 1, 0])}, 0.1, {"loaded": 1.0, "released": 2.0})
    there = run_history(m, tmp_path, "F", [1.0, 0.0], 10, plastic=[(240.0, 0.0), (2240.0, 1.0)])
    for k, name in enumerate(s.names):
        r = beside(s, name, there[k])
        print(element, name, {a: f"{v:.1e}" for a, v in r.items()}, "plastic strain", s.log[-1]["plastic strain"])
        assert max(r.values()) < 1e-5, r


def test_ll6_refusals():
    q = rectangle(2, 2, 1.0, 1.0, "Q4")
    for law, plane, how, words in ((IDEAL, "strain", "half", r"full \| projected"), (PlaneStress(IDEAL), "stress", "projected", "in space, in plane strain and around"),
                                   (FiniteJ2Hencky(K, G, SY), "strain", "projected", "small strains")):
        with pytest.raises(ValueError, match=words):
            HistoryProblem(q, law, plane=plane, dilatation=how)
    # what "auto" means: projected where a law yields, unless the cell has no more points than such a polynomial has terms
    flat, ring = rectangle(2, 2, 1.0, 1.0, "T6"), rectangle(2, 2, 1.0, 1.0, "T6", (1.0, 0.0))
    for mesh, plane, law, soft in ((flat, "strain", IDEAL, None), (ring, "axisymmetric", IDEAL, 1), (q, "strain", IDEAL, 0), (q, "strain", None, None), (q, "stress", IDEAL, None)):
        m = ElasticModel(mesh, STEEL, plane=plane).fix("bottom").pressure("top", 1.0)
        assert PartHistory(m, law).hp.soft == soft
    # the page says it where a cell still cannot flow
    codes = {}
    for element in ("T3", "Q4", "T6"):
        for large in (False, True):
            m = ElasticModel(rectangle(4, 4, 1.0, 1.0, element), STEEL, plane="strain").fix("bottom").fix("top", "y", 0.0).fix("top", "x", 0.02, case="push")
            s = PartHistory(m, (FiniteJ2Hencky if large else PhysicalJ2)(K, G, SY), large=large).run({"push": Course([0, 1], [0, 1])}, 0.25, {"end": 1.0})
            codes[element, large] = "cells_that_cannot_flow" in [f.code for f in check_history(s)]
    assert codes == {("T3", False): True, ("T3", True): True, ("Q4", False): False, ("Q4", True): True, ("T6", False): False, ("T6", True): False}
