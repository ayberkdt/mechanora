"""C03 of the foundation plan: bodies of revolution on a plane mesh (``docs/foundations/prereg/FD_C03_revolution.md``).

The twelve checks of an element run in ``test_element_checks.py`` (cases ``mesh:… axisymmetric``). Here:

* AX1: the rule of the triangle that treats its corners alike.
* AX2: the same matrices in another program (scikit-fem).
* AX3: tubes under pressure, of isotropic material and of one that is stiffer around, on three meshes.
* AX4: a sphere under pressure, from the axis to the equator.
* AX5: a spinning cylinder with its axis.
* AX6: a hot tube: conduction and stresses.
* AX7: NAFEMS LE11 from a file, and a sphere in CalculiX.
* AX8: forces, weights and masses of the whole turn.
* AX9: glued rings with meshes that do not fit, and a bolt.
* AX10: frequencies, multigrid, the model as a structure.
* AX11: error estimate and refinement.
* AX12: what is refused; formulas and files.
"""
from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
from _calculix import CCX, deck, run

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.formulas import Formula
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.conformance import failed_checks
from toporlogy.core.drawing import Outline, circle, path, polygon
from toporlogy.execution.analyse import run_analysis
from toporlogy.execution.independent_codes import scikit_fem_elasticity
from toporlogy.fem.mechanisms import MechanismError
from toporlogy.fem.mesh.constraints import ConstraintError
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.kernels import InvertedElementError
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelError, cut_open, interface_facets
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem
from toporlogy.fem.mesh.quadrature import rule, symmetric_rule
from toporlogy.fem.mesh.recovery import estimate_error, recover_stress
from toporlogy.fem.mesh.solid import joined
from toporlogy.fem.modal_analysis import structural_model
from toporlogy.fem.structure import check_structure

E, NU, RHO = 210e3, 0.3, 7.85e-9
STEEL = Elastic(E, NU, rho=RHO, alpha=1.2e-5)
FILES = Path(__file__).resolve().parents[2] / "examples" / "analysis"
CELLS = ("T3", "T6", "Q4", "Q9")


def tube(element: str, n: int, a: float = 50.0, b: float = 100.0, H: float = 40.0, uneven: float = 0.0, up: int | None = None):
    m = rectangle(n, n if up is None else up, b - a, H, element, (a, 0.0))
    return perturb(m, uneven, seed=n) if uneven else m


# ------------------------------------------------------------------------------------------------------ AX1
def test_ax1_a_rule_that_can_be_turned():
    q = symmetric_rule("tri", 4)
    x, y = q.points.T
    for i in range(5):
        for j in range(5 - i):
            want = math.factorial(i) * math.factorial(j) / math.factorial(i + j + 2)
            assert (q.weights * x ** i * y ** j).sum() == pytest.approx(want, rel=1e-14)
    turned = np.column_stack([y, 1 - x - y])
    key = lambda P: P[np.lexsort(np.round(P, 12).T)]
    np.testing.assert_allclose(key(turned), key(q.points), atol=1e-15)
    assert (q.weights > 0).all() and (q.points > 0).all()
    assert symmetric_rule("quad", 5) is rule("quad", 5) and symmetric_rule("tri", 2) is rule("tri", 2)
    for cell, degree in (("tri", 5), ("tet", 6)):
        with pytest.raises(ValueError, match="no symmetric rule"):
            symmetric_rule(cell, degree)


# ------------------------------------------------------------------------------------------------------ AX2
@pytest.mark.parametrize("name", CELLS)
@pytest.mark.parametrize("start", [0.0, 0.7], ids=["from the axis", "away from it"])
def test_ax2_the_same_matrices_in_scikit_fem(name, start):
    pytest.importorskip("skfem")
    m = perturb(rectangle(4, 3, 1.2, 0.9, name, (start, 0.0)), 0.06, seed=11)
    D = Elastic(1.0, 0.3).matrix(2, "axisymmetric")
    held, body = m.nodes_where(lambda X: X[:, 1] < 1e-9), np.array([0.7, 1.4])
    there, K, version = scikit_fem_elasticity(m, D, body, held, around=True)
    mine = ElasticProblem(m, D, around=True)
    here = mine.solve(mine.body_force(body), Dirichlet.fixed(m.dofs(held))).u[:, 0].reshape(-1, 2)
    off = float(np.abs(here - there).max() / np.abs(there).max()), float(sp.linalg.norm(mine.K - K) / sp.linalg.norm(K))
    print(name, version, off)
    assert off[0] < 1e-10 and off[1] < 1e-12


# ------------------------------------------------------------------------------------------------------ AX3
def lame(a: float, b: float, p: float):
    """σr = A − B/r², σθ = A + B/r²; plane strain: u = (1+ν)/E ((1−2ν) A r + B/r)."""
    A, B = p * a ** 2 / (b ** 2 - a ** 2), p * a ** 2 * b ** 2 / (b ** 2 - a ** 2)
    return A, B, lambda r: (1 + NU) / E * ((1 - 2 * NU) * A * r + B / r)


@pytest.mark.parametrize("name", CELLS)
def test_ax3_tube_under_pressure(name):
    """Held along the axis. Radial displacement and hoop stress at the bore, on three uneven meshes, and the force of the ends."""
    a, b, p = 50.0, 100.0, 80.0
    A, B, u = lame(a, b, p)
    sizes = (8, 16, 32) if name in ("T3", "Q4") else (3, 6, 12)
    err = []
    for n in sizes:
        m = tube(name, n, uneven=3.0 / n)
        s = ElasticModel(m, STEEL, "axisymmetric").fix("bottom", "y").fix("top", "y").pressure("left", p).solve()
        got, X = s.displacement(), m.points
        err.append(float(np.sqrt(np.mean((got[:, 0] - u(X[:, 0])) ** 2 + got[:, 1] ** 2)) / u(a)))
        F, M = s.reaction("top")
        assert abs(F[1]) == pytest.approx(2 * NU * A * math.pi * (b ** 2 - a ** 2), rel=0.02) and F[0] == 0.0 and M[0] == 0.0
        assert max(s.balance()["force error"], s.balance()["moment error"]) < 1e-10
    order = float(np.polyfit(np.log(sizes), np.log(err), 1)[0])
    r = recover_stress(s).nodal()
    bore = m.nodes_where(lambda X: X[:, 0] < a + 1e-9)
    hoop, radial = r[bore, 2].mean(), r[bore, 0].mean()
    print(name, err, "order", -order, "hoop", hoop / (A + B / a ** 2) - 1, "radial", radial / -p - 1)
    assert -order > (1.8 if name in ("T3", "Q4") else 2.8) and err[-1] < 0.01
    assert hoop == pytest.approx(A + B / a ** 2, rel=0.01)


def test_ax3_a_tube_that_is_stiffer_around():
    """D_rr u″ + D_rr u′/r − D_θθ u/r² = 0: u = C₁ rᵏ + C₂ r⁻ᵏ with k² = D_θθ/D_rr. It tells the four axes of D apart."""
    a, b, p = 50.0, 100.0, 80.0
    D = np.array([[12e3, 3e3, 4e3, 0], [3e3, 20e3, 5e3, 0], [4e3, 5e3, 90e3, 0], [0, 0, 0, 4e3]])          # x, y, around, xy
    k = math.sqrt(D[2, 2] / D[0, 0])
    row = lambda r: [D[0, 0] * k * r ** (k - 1) + D[0, 2] * r ** (k - 1), -D[0, 0] * k * r ** (-k - 1) + D[0, 2] * r ** (-k - 1)]
    C = np.linalg.solve([row(a), row(b)], [-p, 0.0])
    m = tube("Q9", 10)
    s = ElasticModel(m, Elastic(D=D), "axisymmetric").fix("bottom", "y").fix("top", "y").pressure("left", p).solve()
    x = m.points[:, 0]
    want = C[0] * x ** k + C[1] * x ** -k
    assert np.abs(s.displacement()[:, 0] - want).max() < 1e-4 * np.abs(want).max()
    r = recover_stress(s).nodal()
    around = D[0, 2] * k * (C[0] * x ** (k - 1) - C[1] * x ** (-k - 1)) + D[2, 2] * (C[0] * x ** (k - 1) + C[1] * x ** (-k - 1))
    assert np.abs(r[:, 2] - around).max() < 0.02 * np.abs(around).max()


# ------------------------------------------------------------------------------------------------------ AX4
def quarter_of_a_sphere(a: float, b: float, size: float, element: str = "T6"):
    o = Outline(path((a, 0.0), {"to": (b, 0.0), "name": "equator"}, {"to": (0.0, b), "centre": (0.0, 0.0), "name": "outside"},
                     {"to": (0.0, a), "name": "on the axis"}, {"to": "start", "centre": (0.0, 0.0), "clockwise": True, "name": "inside"}))
    return mesh_outline(o, size, element)


def test_ax4_sphere_under_pressure():
    """Exact at every place, also on the axis, where the two directions across it are the same."""
    a, b, p = 50.0, 80.0, 60.0
    c = p * a ** 3 / (b ** 3 - a ** 3)
    m = quarter_of_a_sphere(a, b, 4.0)
    s = ElasticModel(m, STEEL, "axisymmetric").roller("equator").pressure("inside", p).solve()
    R = np.linalg.norm(m.points, axis=1)
    e = m.points / R[:, None]
    u = c * R / E * ((1 - 2 * NU) + (1 + NU) * b ** 3 / (2 * R ** 3))
    got = s.displacement()
    assert np.abs(got - u[:, None] * e).max() < 1e-3 * u.max()
    r = recover_stress(s).nodal()
    normal, side = c * (1 - b ** 3 / R ** 3), c * (1 + b ** 3 / (2 * R ** 3))
    axis = np.flatnonzero(m.points[:, 0] < 1e-9)
    assert len(axis) > 5
    want = np.column_stack([normal * e[:, 0] ** 2 + side * e[:, 1] ** 2, normal * e[:, 1] ** 2 + side * e[:, 0] ** 2, side,
                            (normal - side) * e[:, 0] * e[:, 1]])
    top = side.max()
    off = np.abs(r - want).max(axis=1) / top
    print("largest error of a stress: all", off.max(), "on the axis", off[axis].max(), m.n_cells, "cells")
    assert off.max() < 0.02 and off[axis].max() < 0.02
    assert np.abs(r[axis, 0] - r[axis, 2]).max() < 0.02 * top and np.abs(got[axis, 0]).max() == 0.0
    # half of the sphere is held at its equator by the force of the pressure on the section
    assert s.reaction("equator")[0][1] == pytest.approx(-p * math.pi * a ** 2, rel=1e-4)


# ------------------------------------------------------------------------------------------------------ AX5
@pytest.mark.parametrize("name", ["Q9", "T6"])
def test_ax5_spinning_cylinder(name):
    """A solid cylinder that keeps its length: σr = c (3−2ν)(b² − r²), σθ = c ((3−2ν) b² − (1+2ν) r²), c = ρω²/(8(1−ν))."""
    b, w = 60.0, 1000.0
    m = perturb(rectangle(8, 4, b, 20.0, name), 1.0, seed=3)
    s = ElasticModel(m, STEEL, "axisymmetric").fix("bottom", "y").fix("top", "y").spin(w).solve()
    x, c = m.points[:, 0], RHO * w ** 2 / (8 * (1 - NU))
    r = recover_stress(s).nodal()
    normal, around = c * (3 - 2 * NU) * (b ** 2 - x ** 2), c * ((3 - 2 * NU) * b ** 2 - (1 + 2 * NU) * x ** 2)
    top, axis = around.max(), x < 1e-9
    print(name, np.abs(r[:, 0] - normal).max() / top, np.abs(r[:, 2] - around).max() / top)
    assert np.abs(r[:, 0] - normal).max() < 0.01 * top and np.abs(r[:, 2] - around).max() < 0.01 * top
    np.testing.assert_allclose(r[axis][:, [0, 2]], top, rtol=0.01)
    u = (1 + NU) * x / E * ((1 - NU) * around - NU * normal)
    assert np.abs(s.displacement()[:, 0] - u).max() < 1e-3 * u.max()


# ------------------------------------------------------------------------------------------------------ AX6
def test_ax6_hot_tube():
    """Conduction through the wall and the stresses of it, the ends held: closed forms with logarithms."""
    a, b, H, hot, k = 50.0, 100.0, 40.0, 120.0, 45.0
    m = tube("Q9", 8)
    heat = HeatModel(m, k, around=True).held("left", hot).held("right", 0.0).solve()
    x, ln = m.points[:, 0], math.log(b / a)
    T = hot * np.log(b / x) / ln
    assert np.abs(heat.T - T).max() < 1e-4 * hot
    assert heat.power["left"] == pytest.approx(2 * math.pi * k * H * hot / ln, rel=1e-5) and heat.balance < 1e-12
    s = ElasticModel(m, STEEL, "axisymmetric").fix("bottom", "y").fix("top", "y").temperature(heat.T).solve()
    c, q = E * STEEL.alpha * hot / (2 * (1 - NU) * ln), a ** 2 / (b ** 2 - a ** 2) * ln
    normal, around = c * (-np.log(b / x) - q * (1 - b ** 2 / x ** 2)), c * (1 - np.log(b / x) - q * (1 + b ** 2 / x ** 2))
    along = NU * (normal + around) - E * STEEL.alpha * T
    r = recover_stress(s).nodal()
    top = np.abs(along).max()
    off = [float(np.abs(r[:, i] - v).max() / top) for i, v in ((0, normal), (2, around), (1, along))]
    print("radial, around, along", off)
    assert max(off) < 0.01
    film = HeatModel(m, k, around=True).held("left", hot).convection("right", 0.9, 0.0).solve()          # the wall and a film in a row
    want = hot / (ln / (2 * math.pi * k * H) + 1 / (0.9 * 2 * math.pi * b * H))
    assert -film.power["right"] == pytest.approx(want, rel=1e-5) and film.estimate_error().relative < 0.01


# ------------------------------------------------------------------------------------------------------ AX7
def test_ax7_nafems_le11_from_a_file():
    o = run_analysis(read_analysis(FILES / "nafems_le11_axisymmetric.yaml"))
    v = o.summary["results"][0]["cases"]["hot"]["value"] / 1e6
    print("LE11", v, "MPa, against NGSolve", v / -105.669 - 1, o.summary["mesh"])
    assert v == pytest.approx(-105.669, rel=0.005) and v == pytest.approx(-105.0, rel=0.015)
    assert o.summary["cases"]["hot"]["balance error"] < 1e-9


@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_ax7_a_sphere_in_calculix(tmp_path):
    """The same triangles (CAX6). CalculiX makes a wedge of 2° of every one, with its own points."""
    a, b, p = 50.0, 80.0, 60.0
    m = quarter_of_a_sphere(a, b, 6.0)
    s = ElasticModel(m, STEEL, "axisymmetric").roller("equator").pressure("inside", p).solve()
    low, axis = m.nodes_where(lambda X: X[:, 1] < 1e-9) + 1, m.nodes_where(lambda X: X[:, 0] < 1e-9) + 1
    faces = "\n".join(f"{c + 1}, P{f + 1}, {p}" for c, f in m.facet_sets["inside"])
    d = deck(tmp_path, m, f"*STEP\n*STATIC\n*DLOAD\n{faces}\n*NODE PRINT, NSET=NALL\nU\n*END STEP",
             f"*MATERIAL, NAME=M\n*ELASTIC\n{E}, {NU}\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n*BOUNDARY\n"
             + "\n".join([f"{n}, 2" for n in low] + [f"{n}, 1" for n in axis]), "CAX6")
    there = next(v for k, v in run(d).items() if k.startswith("displacements"))
    got = np.zeros((m.n_nodes, 2))
    for row in there:
        if int(row[0]) <= m.n_nodes:
            got[int(row[0]) - 1] = row[1:3]
    off = float(np.abs(got - s.displacement()).max() / np.abs(got).max())
    print("CalculiX: largest difference of the displacements", off)
    assert off < 2e-3


# ------------------------------------------------------------------------------------------------------ AX8
def test_ax8_the_whole_turn():
    """Volume after Pappus, weight, a force on a ring, a liquid, springs: all of the whole body."""
    corners = [(20.0, 0.0), (60, 0), (45, 50), (20, 30)]
    o = Outline(polygon(corners, names=["base", "flank", "slope", "bore"]))
    x, y = np.array(corners).T
    c = x * np.roll(y, -1) - np.roll(x, -1) * y
    V = 2 * math.pi * abs(((x + np.roll(x, -1)) * c).sum()) / 6
    for name in ("T6", "Q4"):
        m = ElasticModel(mesh_outline(o, 6.0, name), STEEL, "axisymmetric").roller("base")
        m.gravity([0, -9810.0], case="weight").force("slope", [0, -5e3], case="push").hydrostatic("flank", 1e-9, 9810.0, 40.0, case="sea")
        s = m.solve()
        assert float(m.mass().sum()) / 2 == pytest.approx(RHO * V, rel=1e-12)                       # both components
        assert s.reaction("base", "weight")[0][1] == pytest.approx(RHO * V * 9810.0, rel=1e-10)
        assert s.reaction("base", "push")[0][1] == pytest.approx(5e3, rel=1e-10)
        # the liquid presses the flank down with the weight of what stands on it, up to its level
        r_at = lambda h: 60 - 15 * h / 50
        over = math.pi * (60 ** 2 * 40 - 40 / 3 * (60 ** 2 + 60 * r_at(40) + r_at(40) ** 2))
        assert s.reaction("base", "sea")[0][1] == pytest.approx(1e-9 * 9810 * over, rel=2e-2)
        assert max(max(s.balance(k)["force error"], s.balance(k)["moment error"]) for k in s.names) < 1e-10
    # a plate on springs: force per area × area
    d = ElasticModel(rectangle(6, 2, 30.0, 5.0, "Q9"), STEEL, "axisymmetric").springs("bottom", normal=2.0).pressure("top", 3.0).solve()
    assert d.reaction("springs")[0][1] == pytest.approx(3.0 * math.pi * 900, rel=1e-10)
    assert d.displacement()[:, 1].mean() == pytest.approx(-1.5, rel=2e-3)


# ------------------------------------------------------------------------------------------------------ AX9
def beside(**parts):
    """Two meshes in one, without common nodes; the names of their faces begin with the name of the part."""
    a, b = (replace(m, facet_sets={f"{k}.{n}": v for n, v in m.facet_sets.items()}, node_sets={f"{k}.{n}": v for n, v in m.node_sets.items()})
            for k, m in parts.items())
    return joined(a, b, tol=0.0)


@pytest.mark.parametrize("method, cell", [("mortar", "Q4"), ("mortar", "T3"), ("mortar", "Q9"), ("mortar", "T6"), ("nodes", "Q4")])
def test_ax9_glued_rings_pass_a_constant_stress(method, cell):
    """Pressed from all sides around the axis, or along it, across a joint whose meshes do not fit."""
    p = 40.0
    tubes = beside(**{"in": rectangle(4, 5, 10.0, 30.0, cell, (10.0, 0.0)), "out": rectangle(3, 8, 15.0, 30.0, cell, (20.0, 0.0))})
    m = ElasticModel(tubes, STEEL, "axisymmetric")
    for face in ("in.bottom", "in.top", "out.bottom", "out.top"):
        m.fix(face, "y")
    s = m.pressure("in.left", p).pressure("out.right", p).tie("in.right", "out.left", method=method).solve()
    a = np.abs(s.stress()[..., [0, 2, 3]] - [-p, -p, 0]).max() / p
    discs = beside(low=rectangle(5, 3, 30.0, 10.0, cell), high=rectangle(8, 4, 30.0, 12.0, cell, (0.0, 10.0)))
    m = ElasticModel(discs, STEEL, "axisymmetric").fix("low.bottom", "y").pressure("high.top", p)
    t = m.tie("high.bottom", "low.top", method=method).solve()
    b = np.abs(t.stress() - [0, -p, 0, 0]).max() / p
    print(method, a, b)
    if method == "mortar":
        assert max(a, b) < 1e-9
    else:
        assert max(a, b) > 1e-3                                                                 # the reason for the other method
    assert t.reaction("low.bottom")[0][1] == pytest.approx(p * math.pi * 900, rel=1e-9)


def test_ax9_a_bolt():
    """A round bar in two regions, held at both ends and tightened: σ = F / A everywhere, shortening F L / (E A)."""
    F, R, L = 2e4, 8.0, 50.0
    m = rectangle(4, 10, R, L, "Q9")
    m = replace(m, regions={"foot": 0, "shank": 1}, cell_tags=(m.cell_centroids()[:, 1] > 20.0).astype(np.int64))
    cut = cut_open(m, interface_facets(m, "shank", "foot"), "bolt")
    b = ElasticModel(cut, {"foot": STEEL, "shank": STEEL}, "axisymmetric").fix("bottom", "y").fix("top", "y").pretension("bolt", force=F)
    s = b.solve()
    A = math.pi * R * R
    assert np.abs(s.stress() - [0, F / A, 0, 0]).max() < 1e-8 * F / A
    shortening, force = s.remote("bolt")
    assert force == pytest.approx(F, rel=1e-10) and abs(shortening) == pytest.approx(F * L / (E * A), rel=1e-9)


# ------------------------------------------------------------------------------------------------------ AX10
def test_ax10_frequencies():
    """A slender free cylinder moves along its axis like a rod; the first value is the motion without strain."""
    R, L = 5.0, 300.0
    m = ElasticModel(rectangle(2, 40, R, L, "Q9"), STEEL, "axisymmetric")
    f, U = m.modes(4)
    rod = np.arange(1, 4) / (2 * L) * math.sqrt(E / RHO)
    love = 1 / np.sqrt(1 + (NU * np.arange(1, 4) * math.pi * R / L) ** 2 / 2)                       # sideways motion of the rod
    print(f, f[1:] / (rod * love) - 1)
    assert f[0] == 0.0 and np.allclose(f[1:], rod * love, rtol=2e-4)
    u = U[:, :, 1].ravel()
    assert u @ (m.mass() @ u) == pytest.approx(1.0, rel=1e-8)
    with pytest.raises(ValueError, match="axisymmetric part"):
        structural_model(m)


def test_ax10_multigrid_gives_the_same():
    m = quarter_of_a_sphere(50.0, 80.0, 2.0)
    make = lambda: ElasticModel(m, STEEL, "axisymmetric").roller("equator").pressure("inside", 60.0)
    direct, iterative = make().solve("direct"), make().solve("iterative")
    u, v = direct.displacement(), iterative.displacement()
    print(iterative.info["iterations"], "iterations", np.abs(u - v).max() / np.abs(u).max())
    assert np.abs(u - v).max() < 1e-6 * np.abs(u).max() and iterative.info["iterations"] < 80


@pytest.mark.parametrize("name", ["T6", "Q4"])
def test_ax10_a_structure_like_any_other(name):
    s = ElasticModel(quarter_of_a_sphere(50.0, 80.0, 12.0, name), STEEL, "axisymmetric").roller("equator").pressure("inside", 60.0)
    s.gravity([0, -9810.0], case="weight")
    found = check_structure(s)
    print({k: (v.value, v.note) for k, v in found.items()})
    assert not failed_checks(found)
    flat = ElasticModel(tube("Q4", 3), STEEL)
    assert flat.fingerprint() != ElasticModel(tube("Q4", 3), STEEL, "axisymmetric").fingerprint()


# ------------------------------------------------------------------------------------------------------ AX11
@pytest.mark.parametrize("name", CELLS)
def test_ax11_estimated_error(name):
    """The estimate against the true error in the energy norm of the tube under pressure."""
    a, b, p = 50.0, 100.0, 80.0
    A, B, u = lame(a, b, p)
    m = tube(name, 12, uneven=0.4)
    s = ElasticModel(m, STEEL, "axisymmetric").fix("bottom", "y").fix("top", "y").pressure("left", p).solve()

    def exact(X):
        return np.stack([u(X[:, 0]), 0 * X[:, 0]], axis=1)

    def slope(X):
        r = X[:, 0]
        G = np.zeros((len(X), 2, 2))
        G[:, 0, 0] = (1 + NU) / E * ((1 - 2 * NU) * A - B / r ** 2)
        return G
    true, e = s.model.problem.errors(s.vector(), exact, slope)["energy"], estimate_error(s)
    print(name, "true", true, "estimated", e.relative, "ratio", e.relative / true)
    assert 0.7 < e.relative / true < 1.4


def test_ax11_refined_from_a_file(tmp_path):
    f = tmp_path / "vessel.yaml"
    f.write_text("""
name: vessel
units: {length: mm, force: N}
plane: axisymmetric
part:
  type: drawing
  outline:
    type: path
    start: [50, 0]
    moves:
      - {to: [58, 0], name: cut}
      - {to: [58, 60], name: shell}
      - {to: [0, 118], centre: [0, 60], name: dome}
      - {to: [0, 110], name: axis}
      - {to: [50, 60], centre: [0, 60], clockwise: true, name: under the dome}
      - {to: start, name: wall}
mesh: {size: 8, element: T6}
material: {E: 210 GPa, nu: 0.3, yield: 355 MPa}
supports: [{type: roller, where: cut}]
loads: {inside: [{type: pressure, where: [wall, under the dome], value: 10 MPa}]}
solve: {error: 0.02}
results:
  - {stress: zz, where: {y: 0}, take: mean, name: around}
  - {reaction: cut}
limits: [{stress: von_mises, upper: 355 MPa, safety: 1.5}]
""")
    o = run_analysis(read_analysis(f))
    s = o.summary
    print(s["refinement"]["rounds"][-1], s["results"][0], s["limits"][0]["value"], s["limits"][0]["verdict"])
    assert s["refinement"]["reached"] and s["cases"]["inside"]["energy error"] < 0.02
    A, B, _ = lame(50.0, 58.0, 10.0)                                                       # far from the dome: hoop A + B/r²
    assert s["results"][0]["cases"]["inside"]["value"] == pytest.approx(A + B * (1 / 50 ** 2 + 1 / 58 ** 2) / 2, rel=0.05)
    assert s["results"][1]["cases"]["inside"]["value"][1] == pytest.approx(-10 * math.pi * 2500, rel=1e-6)
    point, cell = o.fields()
    assert point["inside stress"].shape[1] == 4 and np.isfinite(point["inside von Mises"]).all()
    from toporlogy.execution.analysis_report import write_analysis_report
    write_analysis_report(tmp_path / "report.html", o)
    assert "body of revolution" in (tmp_path / "report.html").read_text()


# ------------------------------------------------------------------------------------------------------ AX12
def test_ax12_refusals():
    m = tube("Q4", 3)
    new = lambda mesh=m, **k: ElasticModel(mesh, STEEL, "axisymmetric", **k).fix("bottom", "y")
    for bad, words in (
            (lambda: new(thickness=2.0), "no thickness"), (lambda: ElasticModel(box(1, 1, 1), STEEL, "axisymmetric"), "plane mesh"),
            (lambda: ElasticModel(m, STEEL, "round"), "stress | strain | axisymmetric"), (lambda: new().remote("p", "top"), "same all the way"),
            (lambda: new().bearing("left", [1.0, 0]), "same all the way"), (lambda: new().cyclic("bottom", "top", 90), "same all the way"),
            (lambda: new().force("top", [1.0, 0]), r"\[0, F\]"), (lambda: new().force("top", [0, 1.0], moment=1.0), r"\[0, F\]"),
            (lambda: new().gravity([1.0, 0]), "same all the way"), (lambda: new().spin(1.0, axis="x"), "same all the way"),
            (lambda: new().spin(1.0, point=[1.0, 0]), "same all the way"), (lambda: new().hydrostatic("left", 1.0, 1.0, 1.0, up=[1, 0]), "along y"),
            (lambda: ElasticModel(m, Elastic(D=np.eye(3)), "axisymmetric"), r"\(4, 4\)"),
            (lambda: ElasticModel(tube("Q4", 3, a=0.0), STEEL, "axisymmetric").force("left", [0, 1.0]), "on the axis")):
        with pytest.raises(ModelError, match=words):
            bad()
    with pytest.raises(InvertedElementError, match="over the axis"):
        ElasticModel(tube("Q4", 3, a=-1.0), STEEL, "axisymmetric")
    with pytest.raises(MechanismError, match="slides along y"):
        ElasticModel(m, STEEL, "axisymmetric").pressure("left", 1.0).solve()
    solid = ElasticModel(tube("Q4", 3, a=0.0), STEEL, "axisymmetric").fix("bottom", "y")
    with pytest.raises(ConstraintError, match="axis"):
        solid.fix("left", "x", 0.1).solve()
    held = ElasticModel(m, STEEL, "axisymmetric").fix("bottom", "y").pressure("left", 1.0).solve()          # one support is enough
    assert held.displacement()[:, 0].min() > 0


def test_ax12_formulas_and_files(tmp_path):
    X = np.array([[3.0, 4.0]])
    assert Formula("r", 2)(X)[0] == 5.0 and Formula("r", 2, around=True)(X)[0] == 3.0
    part = "part: {type: rectangle, size: [10, 5], cells: [2, 1], origin: [20, 0]}\nmaterial: {E: 1000, nu: 0.3}\n" \
           "supports: [{type: fixed, where: bottom, components: y}]\n"
    f = tmp_path / "ring.yaml"
    for text, place, words in (
            (part + "plane: axisymmetric\nthickness: 2\nloads: [{type: pressure, where: left, value: 1}]\n", "thickness", "has none"),
            (part + "plane: round\nloads: [{type: pressure, where: left, value: 1}]\n", "plane", "axisymmetric")):
        f.write_text("name: ring\n" + text)
        with pytest.raises(ConfigError) as e:
            read_analysis(f)
        assert any(place in p and words in w for p, w in e.value.errors), e.value.errors
    f.write_text("name: ring\n" + part + "plane: axisymmetric\nloads: [{type: force, where: left, force: [3, 0]}]\n")
    with pytest.raises(ConfigError, match="along the axis"):
        run_analysis(read_analysis(f))
    f.write_text("name: ring\n" + part + "plane: axisymmetric\nloads: [{type: pressure, where: left, field: 0.1 * r}]\n")
    o = run_analysis(read_analysis(f))
    u = o.solution.displacement()[:, 0]
    f.write_text("name: ring\n" + part + "plane: axisymmetric\nloads: [{type: pressure, where: left, value: 2}]\n")
    np.testing.assert_allclose(run_analysis(read_analysis(f)).solution.displacement()[:, 0], u, rtol=1e-12)


def test_ax12_a_hole_beside_the_axis_is_a_ring():
    """Not a mistake, but worth a look: a circle in the section is a channel around the body, and its pressure is all inside."""
    o = Outline(polygon([(10, 0), (50, 0), (50, 40), (10, 40)], names=["low", "out", "high", "in"])).hole(circle((30, 20), 8, name="channel"))
    m = mesh_outline(o, 4.0, "T6")
    s = ElasticModel(m, STEEL, "axisymmetric").fix("low", "y").pressure("channel", 5.0).solve()
    assert np.abs(s.reaction("low")[0]).max() < 1e-6 * 5.0 * 4 * math.pi ** 2 * 30 * 8
