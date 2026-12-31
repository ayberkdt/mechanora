"""A finished part in other hands (docs/foundations/prereg/GP_G17b_second_opinion.md): Netgen and NGSolve against closed
forms, and Netgen's mesh in our own solver."""
from __future__ import annotations

import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from _cad_samples import box, cad_test, cut, here, rod

from toporlogy.fem.mesh.model import Elastic, ElasticModel

E, RHO = 70e3, 2.7e-9
SOFT = Elastic(E, 0.0, rho=RHO)


def drawn(make):                                                                            # noqa: ANN001, ANN202
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()                                                                               # before netgen: SO6
    here("ngsolve")
    return cad_part(make(K), "part")


def volumes(mesh):                                                                          # noqa: ANN001, ANN202
    return ElasticModel(mesh, SOFT).problem.geom.dV.sum(axis=1)


def end(part, axis: int, low: bool) -> int:                                                 # noqa: ANN001
    at = [f.centre[axis] for f in part.faces]
    return int(np.argmin(at) if low else np.argmax(at))


@cad_test
def test_bar_and_two_bars_exactly():
    """SO1"""
    from toporlogy.execution.second_opinion import SecondOpinion
    part = drawn(lambda K: box(K, 40, 6, 5))
    r = {"foot": [end(part, 0, True)], "top": [end(part, 0, False)], "side": [end(part, 2, False)]}
    o = SecondOpinion(part, r, SOFT, 4.0).solve(("foot",), {"pull": (("top", (900.0, 0, 0)),), "both": (("top", (500.0, 0, 0)), ("top", (400.0, 0, 0)))})
    A = 30.0
    assert o.compliance["pull"] == pytest.approx(900.0 ** 2 * 40 / (E * A), rel=1e-9)
    assert o.compliance["both"] == pytest.approx(o.compliance["pull"], rel=1e-12)
    g = SecondOpinion(part, r, Elastic(E, 0.3), 4.0).solve(("foot",), {"pull": (("top", (900.0, 0, 0)),)}, {"top": "yz", "side": "z"})
    P = np.array([[40.0, 3.0, 2.5], [40.0, 1.0, 4.0]])
    assert all(abs(float(g.states["pull"](g.mesh(*p))[k])) < 1e-15 for p in P for k in (1, 2))                      # guided: along x only
    assert 0.8 < g.compliance["pull"] / o.compliance["pull"] < 1.0
    w = SecondOpinion(part, r, SOFT, 4.0).solve(("foot", "top"), {}, moved={"way": {"top": (0.01, 0, 0)}})
    np.testing.assert_allclose(w.reaction["way"]["top"], [E * A * 0.01 / 40, 0, 0], atol=1e-7)
    np.testing.assert_allclose(w.von_mises("way", np.array([[20.0, 3.0, 2.5]])), E * 0.01 / 40, rtol=1e-8)
    with pytest.raises(ValueError, match="held"):
        SecondOpinion(part, r, SOFT, 6.0).solve(("foot",), {}, moved={"way": {"top": (0.01, 0, 0)}})
    assert o.volume == pytest.approx(1200.0, rel=1e-12) and o.mass == pytest.approx(1200.0 * RHO, rel=1e-12)
    P = np.random.default_rng(3).uniform(0.05, 0.95, (20, 3)) * (40, 6, 5) + part.box[0]
    np.testing.assert_allclose(o.von_mises("pull", P), 30.0, rtol=1e-8)
    np.testing.assert_allclose(o.displacement("pull", P), 30.0 / E * (P[:, 0] - part.box[0][0]), rtol=1e-8)

    def two(K):                                                                              # noqa: ANN001, ANN202
        from _cad_samples import compound
        return compound(K, box(K, 40, 6, 5), box(K, 25, 6, 5, (40, 0, 0)))
    pair = drawn(two)
    x = [s.centre[0] for s in pair.solid_volumes]
    mats = [Elastic(E if q < 40 else 3 * E, 0.0) for q in x]
    ends = {"foot": [end(pair, 0, True)], "top": [end(pair, 0, False)]}
    o = SecondOpinion(pair, ends, mats, 4.0).solve(("foot",), {"pull": (("top", (900.0, 0, 0)),)})
    assert o.compliance["pull"] == pytest.approx(900.0 ** 2 / A * (40 / E + 25 / (3 * E)), rel=1e-9)
    mesh, where, solid = o.as_mesh()                                                         # SO5
    V = volumes(mesh)
    for i, v in enumerate(pair.solid_volumes):
        assert V[solid == i].sum() == pytest.approx(v.mass, rel=1e-9)
        assert np.ptp(mesh.cell_centroids()[solid == i][:, 0]) < (40 if x[i] < 40 else 25)
    assert set(where) == {"foot", "top"}


@cad_test
def test_slender_beam():
    """SO2"""
    from toporlogy.execution.second_opinion import SecondOpinion
    part = drawn(lambda K: box(K, 100, 5, 5))
    r = {"foot": [end(part, 0, True)], "top": [end(part, 0, False)]}
    m = Elastic(E, 0.3, rho=RHO)
    o = SecondOpinion(part, r, m, 2.5).solve(("foot",), {"across": (("top", (0, 0, 10.0)),), "press": (("top", (-1.0, 0, 0)),)})
    A, J, L, G = 25.0, 5.0 ** 4 / 12, 100.0, E / 2.6
    k = 10 * 1.3 / (12 + 11 * 0.3)
    assert o.compliance["across"] == pytest.approx(100 * (L ** 3 / (3 * E * J) + L / (k * G * A)), rel=0.01)
    f = [b ** 2 / (2 * math.pi) * math.sqrt(E * J / (RHO * A * L ** 4)) for b in (1.8751040687, 4.6940911330)]
    got = o.frequencies(4)
    assert got[:2] == pytest.approx([f[0]] * 2, rel=0.01)
    assert got[2:] == pytest.approx([f[1]] * 2, rel=0.015)                             # shear and turning take a little off
    assert o.buckling("press") == pytest.approx(math.pi ** 2 * E * J / (4 * L ** 2), rel=0.01)
    c = SecondOpinion(part, r, m, 2.5).solve(("foot", "top"), {}, moved={"press": {"top": (-1e-3, 0, 0)}})
    load = -c.reaction["press"]["top"][0] * c.buckling("press")
    euler = 4 * math.pi ** 2 * E * J / L ** 2                                                                       # both ends held
    assert load == pytest.approx(euler / (1 + euler / (k * G * A)), rel=0.01)                                       # and shear


@cad_test
def test_names_are_no_patterns_and_strangers_are_refused():
    """SO3"""
    from dataclasses import replace

    from toporlogy.execution.second_opinion import SecondOpinion
    part = drawn(lambda K: box(K, 40, 6, 5))
    names = {"a": [end(part, 0, True)], "ab": [end(part, 0, False)], ".*": [end(part, 1, True)], "a|b": [end(part, 1, False)]}
    o = SecondOpinion(part, names, SOFT, 6.0).solve(("a",), {"ab": (("ab", (900.0, 0, 0)),)})
    assert o.compliance["ab"] == pytest.approx(900.0 ** 2 * 40 / (E * 30), rel=1e-9)
    _, where, _ = o.as_mesh()
    all_ = np.concatenate([v[:, 0] * 10 + v[:, 1] for v in where.values()])
    assert len(np.unique(all_)) == len(all_) and all(len(v) for v in where.values())
    moved = replace(part, faces=tuple(replace(f, centre=(f.centre[0] + 1.0, *f.centre[1:])) if f.id == 0 else f for f in part.faces))
    with pytest.raises(ValueError, match="did not arrive"):
        SecondOpinion(moved, {"x": [0]}, SOFT, 6.0)
    with pytest.raises(ValueError, match="materials"):
        SecondOpinion(part, names, [SOFT, SOFT], 6.0)
    with pytest.raises(ValueError, match="order 2"):
        SecondOpinion(part, names, SOFT, 6.0, order=3).as_mesh()


def same_mesh(part, r, load, size):                                                       # noqa: ANN001, ANN202
    """Volume, areas and compliances of our solver on Netgen's mesh, over those of NGSolve on it, less one."""
    import ngsolve as ng

    from toporlogy.execution.second_opinion import SecondOpinion
    m = Elastic(E, 0.33, rho=RHO)
    o = SecondOpinion(part, r, m, size).solve(("foot",), load)
    mesh, where, solid = o.as_mesh()
    own = ElasticModel(mesh, m)
    assert mesh.element == "T10" and set(solid) == {0} and own.problem.geom.dV.min() > 0.0
    own.fix(where["foot"])
    for case, loads in load.items():
        for k, F in loads:
            own.force(where[k], F, case=case)
    s = own.solve()
    area = [float(ng.Integrate(ng.CoefficientFunction(1.0), o.mesh, definedon=o.mesh.Boundaries(o.word[k]))) for k in r]
    return (abs(own.problem.geom.dV.sum() / o.volume - 1),
            max(abs(own.problem.facet_geometry(where[k])[0].dS.sum() / a - 1) for k, a in zip(r, area)),
            max(abs(2.0 * s.energy(c) / o.compliance[c] - 1) for c in load))


@cad_test
def test_mesh_of_netgen_in_our_solver():
    """SO4"""
    step = drawn(lambda K: cut(K, box(K, 60, 30, 16), box(K, 25, 30, 10, (35, 0, 6)), box(K, 10, 8, 16, (0, 11, 0))))
    r = {"foot": [end(step, 0, True)], "top": [end(step, 0, False)]}
    load = {"pull": (("top", (500.0, 0, 0)),), "bend": (("top", (0, 10.0, 40.0)),)}
    assert max(same_mesh(step, r, load, 6.0)) < 1e-8
    part = drawn(lambda K: cut(K, box(K, 60, 30, 6), rod(K, 7.0, 20.0, (35, 15, -10)), rod(K, 6.0, 20.0, (60, 0, -10)),
                               rod(K, 6.0, 20.0, (60, 30, -10))))
    r = {"foot": [end(part, 0, True)], "top": [end(part, 0, False)], "above": [end(part, 2, False)],
         "hole": [f.id for f in part.faces if f.kind == "cylinder" and abs(f.centre[0] - 35) < 1]}
    load["bend"] = (("top", (0, 0, 40.0)), ("hole", (0, 30.0, 0)))
    coarse, fine = (same_mesh(part, r, load, h) for h in (6.0, 3.0))
    assert max(coarse) < 1e-3 and max(fine) < 1e-4
    print(coarse, fine)


@cad_test
def test_two_kernels_in_the_wrong_order_are_noticed():
    """SO6"""
    here("ngsolve")
    code = ("import os, netgen\n"
            "from toporlogy.cad.kernel import NoCadKernel, occ\n"
            "try:\n    K = occ()\nexcept NoCadKernel as e:\n    print('REFUSED', e, flush=True)\n    os._exit(0)\n"
            "from toporlogy.cad.model import cad_part\n"
            "print('FACES', len(cad_part(K.BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Shape()).faces), flush=True)\nos._exit(0)\n")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)
    said = r.stdout.strip().splitlines()[-1]
    assert ("REFUSED" in said and "before importing" in said) if "FACES" not in said else said == "FACES 6"


@cad_test
def test_the_suite_loads_our_kernel_first():
    """Some test files import NGSolve while they are collected. conftest.py loads our kernel before it; without that the
    kernel refuses its work in every run of the whole suite, and the process crashes at its end."""
    here("ngsolve")
    code = (f"import sys\nsys.path.insert(0, {str(Path(__file__).parent)!r})\nimport conftest, ngsolve, netgen.occ\n"
            "from toporlogy.cad.kernel import occ\nK = occ()\n"
            "from toporlogy.cad.model import cad_part\nprint(len(cad_part(K.BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Shape(), 'box').faces))")
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)
    assert (p.returncode, p.stdout.strip().splitlines()[-1:]) == (0, ["6"]), p.stderr[-2000:]


@cad_test
def test_cells_that_netgen_has_folded():
    """Found by demonstrator D1 (docs/foundations/prereg/GP_G17_demonstrators.md): two cells beside a round root of the bracket were inside out."""
    from _cad_samples import cut, rod

    from toporlogy.execution.second_opinion import SecondOpinion
    from toporlogy.fem.mesh.quality import cell_quality
    part = drawn(lambda K: cut(K, rod(K, 10, 20), rod(K, 8.6, 30, (0, 0, -5))))
    own = math.pi * (10.0 ** 2 - 8.6 ** 2) * 20.0
    for size, some in ((6.0, True), (3.0, False)):
        o = SecondOpinion(part, {}, Elastic(E, 0.3), size)
        mesh, _, _ = o.as_mesh()
        off = volumes(mesh).sum() / own - 1
        print("folded", size, len(mesh.cells), "moved", o.moved, "volume", off)
        assert cell_quality(mesh).scaled_jacobian_min.min() > 0.0 and (o.moved > 0) is some
        assert abs(off) < (0.05 if some else 1e-3)
