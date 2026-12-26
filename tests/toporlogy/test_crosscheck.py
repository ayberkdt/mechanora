"""V03 of the foundation plan: the same part in CalculiX (``docs/foundations/prereg/FD_V03_other_program.md``).

* OP1: cells with the same equations agree in all printed digits.
* OP2: the others agree within the error of the mesh, and better on a finer one.
* OP3: supports and connections that are handed over as equations; a material with 21 constants.
* OP4: errors that are put into the input file are found and named.
* OP5: natural frequencies.
* OP6: a file through the command, digests, exit codes.
* OP7: what cannot be compared is NOT VERIFIED.
* OP8: numbers with many characters.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

from toporlogy.execution import calculix
from toporlogy.execution.calculix import run_calculix, with_its_points
from toporlogy.execution.cli import main
from toporlogy.execution.crosscheck import AGREES, DIFFERS, NOT_VERIFIED, compare_solutions, crosscheck, likely_cause, other_points, same_cells
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.core.drawing import Outline, polygon
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.planar import mesh_outline
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.mesh.solid import joined, revolve

try:
    calculix.calculix_program()
    HERE = True
except NotAvailable:
    HERE = False
without = pytest.mark.skipif(not HERE, reason="CalculiX (ccx) not installed")


def needs(test):
    return pytest.mark.calculix(without(test))


STEEL, SOFT = Elastic(210e3, 0.3, rho=7.85e-9, alpha=1.2e-5), Elastic(70e3, 0.33, rho=2.7e-9, alpha=2.3e-5)


def check(m, folder, case, **how):
    s = m.solve()
    r = compare_solutions(s, run_calculix(m, folder / case, case, **how))
    print(m.mesh.element, m.plane if m.dim == 2 else "", case, r["same cells"], [(q["what"][:30], f"{q['difference']:.1e}", f"{q['limit']:.1e}") for q in r["rows"]])
    return r


# ------------------------------------------------------------------------------------------------------ OP1
def two_materials(mesh, plane="strain"):
    """Left half steel, right half aluminium."""
    import dataclasses
    tags = (mesh.cell_centroids()[:, 0] > np.median(mesh.cell_centroids()[:, 0])).astype(int)
    mesh = dataclasses.replace(mesh, cell_tags=tags, regions={"steel": 0, "soft": 1})
    mats = {"steel": STEEL, "soft": SOFT}
    return ElasticModel(mesh, mats, plane) if mesh.dim == 2 else ElasticModel(mesh, mats)


@needs
@pytest.mark.parametrize(("name", "plane"), [("T3", "strain"), ("T6", "strain"), ("Q4", "strain"), ("T4", ""), ("T10", ""), ("H8", ""),
                                             ("T3", "stress"), ("T6", "stress"), ("Q4", "stress")])
def test_op1_same_cells(name, plane, tmp_path):
    if name in ("T4", "T10", "H8"):
        m = two_materials(perturb(box(5, 3, 3, 50.0, 20.0, 20.0, name), 0.9, seed=4)).fix("left")
        m.pressure("top", 3.0, case="p").gravity([1e3, -2e3, -9.81e3], case="g").force("right", [100.0, 1e3, -50.0], [1e4, 0, 2e4], case="f")
    else:
        m = two_materials(perturb(rectangle(8, 4, 40.0, 20.0, name, (10.0, 0.0)), 0.8, seed=4), plane).fix("bottom")
        m.pressure("left", 3.0, case="p").gravity([1e3, -9.81e3], case="g").force("top", [100.0, 1e3], 2e3, case="f")
    m.temperature(lambda X: 20.0 + X[:, 0], case="t")
    m.spin(100.0, "z", [0, 10, 0][:m.mesh.dim], case="w")
    for case in m.cases:
        if case == "t" and name in ("Q4", "H8"):
            assert not same_cells(m, case)[0]
            continue
        r = check(m, tmp_path, case)
        assert r["same cells"] and r["verdict"] == AGREES, r
        assert bool(r["points"]) == (case == "w" and name not in ("Q4", "H8")), r
    twice = with_its_points(with_its_points(m))
    assert np.abs(twice.loads()[1] - with_its_points(m).loads()[1]).max() == 0.0 and m.mass_degree is None


# ------------------------------------------------------------------------------------------------------ OP2
@needs
@pytest.mark.parametrize("plane", [pytest.param("stress", marks=pytest.mark.xfail(strict=True, reason="missed as registered: its cells for "
                                   "plane stress are solids that feel the thickness; the difference stays at 0.2 %")), "axisymmetric"])
def test_op2_cells_that_are_not_the_same(plane, tmp_path):
    """With its own cells for plane stress. The comparison of a file uses plane strain with other constants instead (OP1)."""
    off = []
    for n in (4, 8, 16):
        mesh = rectangle(2 * n, n, 40.0, 20.0, "T6", (10.0, 0.0))
        m = ElasticModel(mesh, STEEL, plane, 1.0 if plane == "axisymmetric" else 4.0).fix("bottom").pressure("left", 3.0, case="p")
        u, there = m.solve().displacement("p"), run_calculix(m, tmp_path / str(n), "p", own_plane_stress=True)
        off.append(np.abs(there.displacement - u).max() / np.abs(u).max())
        if plane == "axisymmetric":
            r = compare_solutions(m.solve(), there)
            assert not r["same cells"] and r["verdict"] == AGREES and len(r["rows"]) == 3, r
    print(plane, "differences", off)
    assert off[2] < off[0] / 6


@needs
def test_op2_the_thickness_is_what_its_plane_stress_feels(tmp_path):
    off = []
    for t in (4.0, 0.4, 0.04):
        m = ElasticModel(rectangle(16, 8, 40.0, 20.0, "T6"), STEEL, "stress", t).fix("bottom").pressure("left", 3.0, case="p")
        u = m.solve().displacement("p")
        off.append(np.abs(run_calculix(m, tmp_path / str(t), "p", own_plane_stress=True).displacement - u).max() / np.abs(u).max())
    print("thickness 4, 0.4, 0.04", off)
    assert off[0] > 1e-3 and off[2] < off[0] / 5


@needs
def test_op2_curved_cells(tmp_path):
    """Found with the examples of this library: CalculiX has four points in every T10, we take more in a curved one; and a mean over
    points has to be one over the same points."""
    o = Outline(polygon([(20, 0), (30, 0), (30, 10), (20, 10)], names=["low", "out", "top", "in"]))
    m = ElasticModel(revolve(mesh_outline(o, 5.0, "T6"), 90.0, 6), STEEL).roller("start").roller("end").fix("low", "z")
    m.pressure("in", 5.0, case="p").spin(100.0, case="w").gravity([0, 0, -9810.0], case="g")
    for case in m.cases:
        r = check(m, tmp_path, case)
        assert "curved cells" in r["points"] and r["verdict"] == AGREES, r
        assert 1e-5 < r["change by points"] < 1e-2


# ------------------------------------------------------------------------------------------------------ OP3
@needs
def test_op3_equations(tmp_path):
    a, b = box(4, 2, 2, 30.0, 20.0, 20.0, "T10"), box(5, 3, 3, 30.0, 20.0, 20.0, "T10", (30.0, 0, 0))
    there = lambda name: b.facet_sets[name] + [a.n_cells, 0]
    m = ElasticModel(joined(a, b, tol=0), STEEL).fix(a.facet_sets["left"]).tie(there("left"), a.facet_sets["right"])
    m.remote("arm", there("right"), at=(80.0, 30.0, 5.0)).load_remote("arm", [10.0, 200.0, -30.0], [1e3, 0, 2e3], case="arm")
    m.pressure(there("top"), 2.0, case="p")
    for case in ("arm", "p"):
        r = check(m, tmp_path, case)
        assert r["verdict"] == AGREES and r["same cells"], r
    # a wedge on an oblique plane, pushed along it by a given motion
    turn = np.array([[np.cos(0.5), -np.sin(0.5)], [np.sin(0.5), np.cos(0.5)]])
    import dataclasses
    flat = rectangle(6, 4, 30.0, 20.0, "T6")
    m = ElasticModel(dataclasses.replace(flat, points=flat.points @ turn.T), STEEL, "strain").roller("bottom").roller("left", offset=-0.02, case="push")
    m.pressure("top", 5.0, case="push")
    r = check(m, tmp_path, "push")
    assert r["verdict"] == AGREES and r["same cells"], r


@needs
def test_op3_a_material_with_21_constants(tmp_path):
    rng = np.random.default_rng(5)
    A = rng.normal(size=(6, 6))
    D = 50e3 * (np.eye(6) + 0.15 * (A @ A.T))
    m = ElasticModel(perturb(box(4, 3, 3, 40.0, 20.0, 20.0, "T10"), 0.8, seed=1), Elastic(D=D, alpha=(1e-5, 2e-5, 3e-5), rho=2e-9)).fix("left")
    m.force("right", [100.0, 300.0, -200.0], [1e3, 2e3, 3e3], case="f").temperature(40.0, case="t")
    for case in ("f", "t"):
        r = check(m, tmp_path, case)
        assert r["verdict"] == AGREES and r["same cells"], r


# ------------------------------------------------------------------------------------------------------ OP4
def swap(pattern, new, count=1):
    """An edit of an input file that has to find its place."""
    def edit(text):
        out, n = re.subn(pattern, new, text, count=count, flags=re.M)
        assert n, pattern
        return out
    return edit


def times(card, k):
    """The first number after a card, times k."""
    return lambda text: re.sub(rf"(\*{card}[^\n]*\n)([-\d.e+]+)", lambda q: q.group(1) + f"{float(q.group(2)) * k:.12e}", text, count=1)


def drop_held(keep):
    """Leave out those lines under *BOUNDARY for which ``keep(node, component)`` is false."""
    def edit(text):
        head, rest = text.split("*BOUNDARY\n")
        n = next(i for i, line in enumerate(rest.splitlines()) if line.startswith("*"))
        lines = rest.splitlines()
        held = [v for v in lines[:n] if keep(int(v.split(",")[0]) - 1, int(v.split(",")[1]) - 1)]
        assert len(held) < n
        return head + "*BOUNDARY\n" + "\n".join(held + lines[n:]) + "\n"
    return edit


@needs
def test_op4_errors_are_found_and_named(tmp_path):
    m = ElasticModel(box(6, 3, 3, 60.0, 20.0, 20.0, "T10"), STEEL).fix("left").pressure("top", 3.0, case="p").gravity([0, 0, -9810.0], case="g")
    s, X = m.solve(), m.mesh.points
    corner = set(np.flatnonzero((X[:, 0] == 0) & (X[:, 1] < 10)).tolist())
    end = np.flatnonzero(X[:, 0] == 60.0)
    more = "".join(f"{i + 1}, 2, 2, 0.\n" for i in end)
    errors = {
        "E in Pa": ("p", times("ELASTIC", 1e6), r"^the part there is 1e\+06 times \(10\^6: another unit\?\) as stiff"),
        "load in kPa": ("p", lambda t: re.sub(r"(, P\d, )([-\d.e+]+)", lambda q: q.group(1) + f"{float(q.group(2)) * 1e3:.12e}", t),
                        r"^the loads there are 1000 times \(10\^3: another unit\?\) ours"),
        "weight upwards": ("g", swap(r"-1.000000000000e\+00$", "1.0"), "^the loads there act in the opposite direction"),
        "support missing at a corner": ("p", drop_held(lambda n, c: n not in corner), r"^supports: \d+ node\(s\) about \(0, .* are held along x here and move there"),
        "support without y": ("p", drop_held(lambda n, c: c != 1), "held along y here and move there"),
        "support too many": ("p", swap(r"^\*BOUNDARY\n", "*BOUNDARY\n" + more), r"^supports: \d+ node\(s\) about \(60, 10, 10\) are held along y there and move here"),
        "nu 0.4": ("p", swap("3.000000000000e-01", "0.4"), None),
        "no density": ("g", swap(r"^\*DENSITY\n[^\n]*\n", "*DENSITY\n1.E-30\n"), "loads there are|nothing moves there"),
        "one side without pressure": ("p", swap(r"^\d+, P\d, 3.0[^\n]*\n", "", 6), None),
    }
    for name, (case, edit, cause) in errors.items():
        r = compare_solutions(s, run_calculix(m, tmp_path / name.replace(" ", "_"), case, edit=edit))
        print(name, "→", r["verdict"], r["cause"])
        assert r["verdict"] == DIFFERS and r["cause"], name
        assert cause is None or re.search(cause, r["cause"]), (name, r["cause"])
    plate = ElasticModel(rectangle(8, 4, 40.0, 20.0, "T6"), STEEL, "stress", 4.0).fix("left").pressure("right", -3.0, case="p")
    thin = run_calculix(plate, tmp_path / "thin", "p", edit=swap(r"^4.000000000000e\+00$", "2.0"))
    r = compare_solutions(plate.solve(), thin)
    print("half the thickness →", r["verdict"], r["cause"])
    assert r["verdict"] == DIFFERS and re.search("same displacements with 0.5 times our forces.*thickness", r["cause"])


def test_op4_causes_without_the_program():
    X = np.random.default_rng(1).uniform(size=(30, 3))
    u, f = np.sin(X @ np.diag([1.0, 2, 3])), np.cos(X)
    held = np.zeros((30, 3), bool)
    held[:4] = True
    u[held] = 0.0
    say = lambda v, g: likely_cause(X, u, v, f, g, held)
    assert say(u * 1e-3, f) == "the part there is 1000 times (10^3: another unit?) as stiff: Young's modulus, or a thickness or length"
    assert say(2.5 * u, 2.5 * f) == "the loads there are 2.5 times ours" and "opposite" in say(-u, -f)
    assert "same displacements with 3 times" in say(u, 3 * f) and "more than one thing" in say(2 * u, 3 * f)
    assert say(0 * u, 0 * f).startswith("nothing moves")
    loose = u.copy()
    loose[0, 2] = 0.7
    assert re.match(r"supports: 1 node\(s\) about \(.*\) are held along z here and move there$", say(loose, f))
    assert say(u * (1 + 1e-4 * (X[:, :1] > 0.9)), f).startswith("nearly the same")
    assert "neither one factor nor a support" in say(u + 0.3 * np.where(held, 0.0, np.sin(9 * X)), f)


# ------------------------------------------------------------------------------------------------------ OP5
def uneven(name):
    if name in ("T4", "T10", "H8"):
        return ElasticModel(perturb(box(5, 3, 3, 50.0, 20.0, 20.0, name), 0.9, seed=4), STEEL).fix("left")
    return ElasticModel(perturb(rectangle(8, 4, 40.0, 20.0, name), 0.8, seed=4), STEEL, "strain").fix("left")


@needs
@pytest.mark.parametrize(("name", "limit"), [
    pytest.param("T4", 1e-5, marks=pytest.mark.xfail(strict=True, reason="missed as registered: 3 %; CalculiX integrates the mass of this "
                                                     "cell with one point")), ("T10", 5e-3)])
def test_op5_frequencies(name, limit, tmp_path):
    m = uneven(name)
    here, _ = m.modes(5)
    there = run_calculix(m, tmp_path, modes=5).frequencies
    print(name, there / here - 1)
    assert np.abs(there / here - 1).max() < limit


@needs
@pytest.mark.parametrize(("name", "points"), [("T3", 1), ("T4", 1), ("T6", 3), ("T10", 4), ("Q4", 4), ("H8", 8)])
def test_op5_the_mass_is_the_only_difference(name, points, tmp_path):
    """With as many points as CalculiX has for the mass our frequencies are its frequencies. Q4 and H8: that is what we have."""
    m = uneven(name)
    there = run_calculix(m, tmp_path, modes=4).frequencies
    P, mesh = m.problem, m.mesh
    q = next(q for q in (rule(mesh.ref.cell, k) for k in range(1, 6)) if len(q.weights) == points)
    M = P.pattern.assemble(kn.mass(kn.geometry(mesh.ref, mesh.cell_points(), q), STEEL.rho, P.ncomp, 1.0))
    free = np.setdiff1d(np.arange(P.ndof), (P.ncomp * m.nodes("left")[:, None] + np.arange(P.ncomp)).ravel())
    w = eigsh(sp.csc_matrix(P.K[free][:, free]), 4, sp.csc_matrix(M[free][:, free]), sigma=0)[0]
    here = np.sqrt(np.sort(w)) / (2 * np.pi)
    print(name, points, there / here - 1)
    assert np.abs(there / here - 1).max() < 1e-5
    np.testing.assert_allclose(with_its_points(m).modes(4)[0], here, rtol=1e-8)
    assert other_points(m, None) == ([] if name in ("Q4", "H8") else ["mass"])


# ------------------------------------------------------------------------------------------------------ OP6
FILE = """
name: arm
units: {length: mm, force: N}
part: {type: box, size: [60, 20, 20], cells: [6, 3, 3]}
mesh: {element: T10}
material: {E: 210 GPa, nu: 0.3, rho: 7850 kg/m^3}
supports: [{type: fixed, where: left}]
loads:
  own weight: [{type: gravity, acceleration: [0, 0, -9.81 m/s^2]}]
  pull: [{type: force, where: right, force: [500, 0, 100]}, {type: pressure, where: top, value: 2 MPa}]
modes: 2
"""


@needs
def test_op6_a_file(tmp_path, capsys):
    f = tmp_path / "arm.yaml"
    f.write_text(FILE)
    assert main(["crosscheck", str(f), "--out", str(tmp_path / "one")]) == 0
    text = capsys.readouterr().out
    assert "AGREES" in text and "force as forces at the nodes" in text and "natural frequencies" in text
    r = json.loads(next((tmp_path / "one").rglob("crosscheck.json")).read_text())
    assert r["verdict"] == AGREES and [c["case"] for c in r["cases"]] == ["own weight", "pull", "natural frequencies"]
    assert re.match(r"2\.\d+", r["version"]) and set(r["digests"]["cases"]) == {"own weight", "pull"}
    for c in r["cases"]:
        assert {"job.inp", "job.dat", "ccx.log"} <= set(c["files"]) and all(re.fullmatch("[0-9a-f]{16}", v) for v in c["files"].values())
    page = next((tmp_path / "one").rglob("crosscheck.html")).read_text()
    assert "arm: AGREES" in page and r["cases"][0]["files"]["job.inp"] in page
    again, _, code = crosscheck(f, tmp_path / "two", ["pull"], lambda s: None)
    assert code == 0 and len(again["cases"]) == 2 and again["cases"][0]["files"]["job.inp"] == r["cases"][1]["files"]["job.inp"]
    assert again["digests"] == r["digests"]
    bad, folder, code = crosscheck(f, tmp_path / "three", ["pull"], lambda s: None, edit=times("ELASTIC", 1e-3))
    assert code == 1 and bad["verdict"] == DIFFERS and "0.001 times" in bad["cases"][0]["cause"] and "DIFFERS" in (folder / "crosscheck.html").read_text()
    assert "0.001 times" in bad["cases"][1]["cause"]
    assert main(["crosscheck", str(f), "--case", "push"]) == 2 and "own weight, pull" in capsys.readouterr().err


# ------------------------------------------------------------------------------------------------------ OP7
def test_op7_without_the_program(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("CCX", "no-such-program")
    f = tmp_path / "arm.yaml"
    f.write_text(FILE)
    assert main(["crosscheck", str(f), "--out", str(tmp_path / "out")]) == 1
    assert "NOT VERIFIED: CalculiX is not installed (no program 'no-such-program')" in capsys.readouterr().out
    r = json.loads(next((tmp_path / "out").rglob("crosscheck.json")).read_text())
    assert r["verdict"] == NOT_VERIFIED and "not installed" in r["why"] and r["cases"] == []


def test_op7_what_cannot_be_handed_over(tmp_path):
    solid = box(3, 2, 2, 30.0, 20.0, 20.0, "T10")
    for m, words in ((ElasticModel(solid, STEEL).fix("left").springs("bottom", 1.0).pressure("top", 1.0), "springs"),
                     (ElasticModel(solid, STEEL).fix("left").remote("p", "right").mass_remote("p", 1.0).pressure("top", 1.0), "bodies at points"),
                     (ElasticModel(rectangle(3, 2, 30.0, 20.0, "Q9"), STEEL).fix("left").pressure("top", 1.0), "no element like Q9"),
                     (ElasticModel(rectangle(3, 2, 30.0, 20.0, "T6"), Elastic(D=np.eye(3))).fix("left").pressure("top", 1.0), "reduced matrix")):
        with pytest.raises(NotAvailable, match=words):
            calculix.hand_over(m, tmp_path)


@needs
def test_op7_the_program_stops(tmp_path):
    m = ElasticModel(box(3, 2, 2, 30.0, 20.0, 20.0, "T10"), STEEL).fix("left").pressure("top", 1.0)
    with pytest.raises(NotAvailable, match=r"gave no result: \*ERROR"):
        run_calculix(m, tmp_path, edit=swap(r"^\*STATIC$", "*STATIK\n*CLOAD\n1, 99, a"))
    with pytest.raises(NotAvailable, match="did not finish"):
        run_calculix(m, tmp_path / "slow", timeout=1e-4)


# ------------------------------------------------------------------------------------------------------ OP8
@needs
def test_op8_numbers_with_many_characters(tmp_path):
    import dataclasses
    mesh = perturb(box(3, 2, 2, 3e-5, 2e-5, 2e-5, "T10"), 1e-6, seed=2)
    assert max(len(repr(v)) for v in mesh.points.ravel().tolist()) > 21
    m = ElasticModel(dataclasses.replace(mesh), Elastic(210e9, 0.3)).fix("left").pressure("top", 1e6)
    r = check(m, tmp_path, "load")
    assert r["verdict"] == AGREES, r
    lines = (tmp_path / "load" / "job.inp").read_text().split("*ELEMENT")[0].splitlines()
    assert max(len(v.strip()) for line in lines for v in line.split(",")) <= 20
