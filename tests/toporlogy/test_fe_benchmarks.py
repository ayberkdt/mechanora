"""GA10: NAFEMS benchmarks and other codes (docs/foundations/prereg/GA10_benchmarks.md)."""
from __future__ import annotations

from pathlib import Path

import _ngsolve_benchmarks as other
import numpy as np
import pytest
import scipy.sparse as sp
from _calculix import CCX, deck, run
from scipy.sparse.linalg import eigsh

from toporlogy.configuration.analysis import read_analysis
from toporlogy.execution.analyse import run_analysis
from toporlogy.fem.mesh import box
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.files import _SIDES
from toporlogy.fem.mesh.heat_model import HeatModel
from toporlogy.fem.mesh.model import Elastic, ElasticModel
from toporlogy.fem.mesh.quadrature import rule

FILES = Path(__file__).resolve().parents[2] / "examples" / "analysis"
# file → published target, largest difference to it, value by NGSolve or a series, largest difference to that
VALUES = {"nafems_le1": (92.7e6, 0.005, 92.6582e6, 0.003), "nafems_le10": (-5.38e6, 0.03, -5.38e6, 0.03),
          "nafems_le11": (-105.0e6, 0.015, -105.669e6, 0.01), "nafems_t4": (18.25, 0.002, 18.25375653713422, 0.001)}
FREQUENCIES = (44.623, 130.03, 162.70, 246.05, 379.90, 391.44)
FREQUENCIES_NGSOLVE = (44.61716, 130.00991, 162.68894, 245.98637, 379.71745, 391.40471)


@pytest.mark.parametrize("name", list(VALUES))
def test_bm1_to_bm4_nafems_stress_and_temperature(name):
    o = run_analysis(read_analysis(FILES / f"{name}.yaml"))
    value = next(iter(o.summary["results"][0]["cases"].values()))["value"]
    target, near, exact, nearer = VALUES[name]
    assert value == pytest.approx(target, rel=near)
    assert value == pytest.approx(exact, rel=nearer)
    if name == "nafems_le1":
        assert o.adapted.reached


def test_bm5_nafems_frequencies():
    f = [v["frequency"] for v in run_analysis(read_analysis(FILES / "nafems_fv32.yaml")).summary["frequencies"]]
    assert np.allclose(f, FREQUENCIES, rtol=1.5e-3)
    assert np.allclose(f, FREQUENCIES_NGSOLVE, rtol=1.5e-3) and (np.array(f) > FREQUENCIES_NGSOLVE).all()      # from above


@pytest.mark.ngsolve
@pytest.mark.parametrize("name", ["le1", "le10", "le11", "fv32"])
def test_bm6_references_by_ngsolve(name):
    pytest.importorskip("ngsolve", reason="NGSolve not installed")
    got = getattr(other, name)()
    want, near = {"le1": (92.6582, 1e-5), "le10": (-5.3845, 1e-3), "le11": (-105.669, 1e-5), "fv32": (FREQUENCIES_NGSOLVE, 1e-5)}[name]
    assert np.allclose(got, want, rtol=near)


def irregular(size=0.06, seed=5):
    m = box(3, 2, 2, 2.0, 1.0, 0.8, "T10")
    nv = 4
    corner = np.unique(m.cells[:, :nv])
    lo, hi = m.points.min(axis=0), m.points.max(axis=0)
    inside = ((m.points[corner] > lo + 1e-9) & (m.points[corner] < hi - 1e-9)).all(axis=1)
    X = m.points.copy()
    X[corner[inside]] += np.random.default_rng(seed).uniform(-size, size, (int(inside.sum()), 3))
    for a, b, k in ((e[0], e[1], nv + i) for i, e in enumerate(m.ref._edges)):                # straight edges again
        X[m.cells[:, k]] = (X[m.cells[:, a]] + X[m.cells[:, b]]) / 2.0
    m.points = X
    return m


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
@pytest.mark.parametrize("film", [False, True])
def test_bm7_heat_in_calculix(tmp_path, film):
    mesh = irregular()
    sides = [frozenset(s) for s in _SIDES["tet"]]
    number = [sides.index(frozenset(f[:3])) + 1 for f in mesh.ref.facets]
    faces = lambda name, label, rest: "\n".join(f"{c + 1}, {label}{number[f]}, {rest}" for c, f in mesh.facet_sets[name].tolist())
    h = HeatModel(mesh, 45.0).held("left", 0.0).flux("right", 3e4)
    if film:
        h.convection("top", 20.0, 30.0)
    T = h.solve().T
    model = ("*MATERIAL, NAME=M\n*CONDUCTIVITY\n45.\n*DENSITY\n1.\n*SPECIFIC HEAT\n1.\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n"
             "*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, 0.")
    step = ("*STEP\n*HEAT TRANSFER, STEADY STATE\n1., 1.\n*BOUNDARY\nleft, 11, 11, 0.\n*DFLUX\n" + faces("right", "S", "3.E4")
            + ("\n*FILM\n" + faces("top", "F", "30., 20.") if film else "") + "\n*NODE PRINT, NSET=NALL\nNT\n*END STEP")
    table = run(deck(tmp_path, mesh, model=model, step=step))
    there = next(v for k, v in table.items() if k.startswith("temperatures"))[:, 1]
    assert np.abs(there - T).max() < (2e-3 if film else 2e-6) * np.abs(T).max()          # film: three points per face there


@pytest.mark.calculix
@pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not installed")
def test_bm8_frequencies_in_calculix(tmp_path):
    """The same mesh. CalculiX integrates the mass of these cells with four points, this library exactly."""
    mesh = irregular()
    m = ElasticModel(mesh, Elastic(E=1000.0, nu=0.3, rho=2.5), degree=2).fix("left")
    f, _ = m.modes(6)
    model = "*MATERIAL, NAME=M\n*ELASTIC\n1000., 0.3\n*DENSITY\n2.5\n*SOLID SECTION, ELSET=EVERY, MATERIAL=M\n*BOUNDARY\nleft, 1, 3"
    table = run(deck(tmp_path, mesh, model=model, step="*STEP\n*FREQUENCY\n6\n*NODE PRINT, NSET=left\nU\n*END STEP"))
    there = next(v for v in table.values() if v.shape == (6, 5))[:, 3]
    assert np.allclose(there, f, rtol=2e-3)
    P = m.problem
    M = P.pattern.assemble(kn.mass(kn.geometry(mesh.ref, mesh.cell_points(), rule("tet", 2)), 2.5, 3, 1.0))
    free = np.setdiff1d(np.arange(P.ndof), (3 * m.nodes("left")[:, None] + np.arange(3)).ravel())
    w = eigsh(sp.csc_matrix(P.K[free][:, free]), 6, sp.csc_matrix(M[free][:, free]), sigma=0)[0]
    assert np.allclose(there, np.sqrt(np.sort(w)) / (2 * np.pi), rtol=2e-6)
