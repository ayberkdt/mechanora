"""Cylinders in axial compression: bifurcation and the loss by an imperfection (docs/foundations/prereg/SD12_cylinder.md)."""
from __future__ import annotations

import json
import sys
import types
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _laminate_closed_forms import cross_ply
from scipy.optimize import brentq
from test_laminate_study import held
from test_laminated_shell import QUARTER, section, surface

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.laminate_build import resolve_laminate
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.core.material import OrthotropicStrength
from toporlogy.execution.runner import run_setup
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import parametric_surface
from toporlogy.optimization.design_space import DesignVariable
from toporlogy.optimization.imperfect_panel import imperfect_panel, sp8007_knockdown
from toporlogy.optimization.laminate_design import DesignLayer, LaminateModel, LayUp, PlyMaterial, laminate_study
from toporlogy.optimization.laminate_responses import ply_constraints
from toporlogy.optimization.responses import Compliance
from toporlogy.optimizers.gcmma import GCMMA


# ------------------------------------------------------------------------------------------------- CY1
@pytest.mark.parametrize("angles", [[0, 90, 90, 0], [0, 90], [90, 0]], ids=str)
def test_cy1_bifurcation_of_laminated_cylinders(angles: list[float]) -> None:
    """Quarter of a cylinder, R/h = 100, under an even axial force: lowest of all waves of the closed form."""
    a, b, s = 0.6, np.pi / 2, section(angles, 0.01)
    mesh = surface(a, b, 28, 72, 0.0, 1.0)
    shell = LaminatedShell(mesh, s, held(mesh, QUARTER))
    fe = float(shell.buckling(N=np.tile([-1.0, 0.0, 0.0], (mesh.ne, 1)), k=2)[0][0])
    exact = {(m, n): cross_ply(s.matrix, a, b, m, n, R=1.0).buckling(1.0, 0.0) for m in range(1, 16) for n in range(1, 25)}
    at = min(exact, key=exact.__getitem__)
    flat = min(cross_ply(s.matrix, a, b, m, n).buckling(1.0, 0.0) for m in range(1, 16) for n in range(1, 25))
    print("CY1", angles, "waves", at, "deviation", fe / exact[at] - 1, "share of the plate without curvature", flat / exact[at])
    assert abs(fe / exact[at] - 1) <= 0.02 and flat < 0.5 * exact[at]


# ------------------------------------------------------------------------------------------------- CY2, CY3 Koiter
def one_wave(d: float, nu: float) -> float:
    """Load over the classical one at which a cylinder with the axisymmetric imperfection d·t·cos αx, α² = 2c/(Rt), tips
    into the wave cos(αx/2) cos(αy/2); c = √(3(1 − ν²)). Galerkin's method with this one wave in Donnell's equations about
    the axisymmetric state with the amplitude d t/(1 − λ) (derivation in the record):

        (1 − λ)² − c d (1 + λ/2) + 0.52 c² d²/(1 − λ) = 0 ;   for small d Koiter's law (1 − λ)² = (3/2) c d λ."""
    c = np.sqrt(3 * (1 - nu ** 2))
    return float(brentq(lambda x: (1 - x) ** 2 - c * d * (1 + x / 2) + 0.52 * (c * d) ** 2 / (1 - x), 0.05, 1 - 0.6 * c * d))


def cell(n: int, nu: float, nz: int = 10, thin: float = 0.02) -> tuple[Any, np.ndarray, float]:
    """A quarter of a cylinder with the thickness 1 and 4n² = 2cR/t, one wave of the imperfection long, planes of symmetry on
    all edges. The last thin row is stiff in shear, so that the loaded end stays a plane. Study, imperfection of the size 1
    (outward at both ends), classical force per length."""
    E, c = 7e4, np.sqrt(3 * (1 - nu ** 2))
    R = 4 * n * n / (2 * c)
    L, load = np.pi * R / n, E / (R * c)

    def z(s: Any) -> Any:
        k = nz / (nz + 1)
        return np.where(np.asarray(s) <= k + 1e-12, s / k * L * (1 - thin), L * (1 - thin) + (s - k) / (1 - k) * L * thin)
    mesh = parametric_surface(lambda s, r: (R * np.cos(np.pi / 2 * s), R * np.sin(np.pi / 2 * s), z(r)), 5 * n, nz + 1)
    X, tol = mesh.nodes, 1e-9 * R
    planes = ((X[:, 2] < tol, (2, 3, 4)), (X[:, 2] > L - tol, (3, 4)), (np.abs(X[:, 1]) < tol, (1, 3, 5)), (np.abs(X[:, 0]) < tol, (0, 4, 5)))
    fix = sorted({6 * int(k) + d for on, dofs in planes for k in np.flatnonzero(on) for d in dofs})
    never, G = OrthotropicStrength(1e9, 1e9, 1e9, 1e9, 1e9, S23=1e9), E / 2 / (1 + nu)
    wall = PlyMaterial(ElasticTensor.isotropic(E, nu), None, None, never)
    end = PlyMaterial(ElasticTensor.orthotropic(E, E, E, 1e4 * G, G, G, nu, nu, nu), None, None, never)
    zone = (X[mesh.facets].mean(axis=1)[:, 2] > L * (1 - thin)).astype(int)
    m = LaminateModel(mesh, [LayUp((DesignLayer(w, 0.0, "t"),)) for w in (wall, end)], [DesignVariable("t", 0.5, 1.5)], fix, zone,
                      start=[1.0], axis=(0.0, 0.0, 1.0))
    F = m.shell.line_load(np.flatnonzero(planes[1][0]), (0, 0, -load * np.pi / 2 * R))
    w0 = np.zeros((mesh.nn, 6))
    w0[:, :2] = (np.cos(2 * n / R * X[:, 2]) / R)[:, None] * X[:, :2]
    return laminate_study(m, F, Compliance(), ply_constraints(m, "hashin", 1.0, zones=[0]), GCMMA()), w0, load


@pytest.mark.parametrize(("n", "nu", "d"), [(8, 0.3, 0.01), (8, 0.3, 0.1), (10, 0.25, 0.03), (6, 0.3, 0.15)])
def test_cy2_koiters_cylinder(n: int, nu: float, d: float) -> None:
    st, w0, _ = cell(n, nu)
    r = imperfect_panel(st, [1.0], 0, d, upto=1.0, steps=20, shape=-w0)
    exact, c = one_wave(d, nu), np.sqrt(3 * (1 - nu ** 2))
    law = 1 + 0.75 * c * d - np.sqrt((1 + 0.75 * c * d) ** 2 - 1)
    share = r.factor / r.bifurcation
    print("CY2", n, nu, d, "bifurcation", r.bifurcation, "share", share, "one wave", exact, share / exact - 1, "Koiter's law", law, r.ended)
    assert r.ended == "equilibrium" and r.first is None and abs(share / exact - 1) <= 0.025 and abs(r.bifurcation - 1) <= 0.03


def test_cy3_the_sign_of_the_imperfection() -> None:
    """Control: moved by half a wave, the same imperfection does not fit this buckling wave and costs less."""
    st, w0, _ = cell(6, 0.3)
    a, b = (imperfect_panel(st, [1.0], 0, 0.15, upto=1.0, steps=20, shape=s * w0) for s in (-1, 1))
    print("CY3", a.factor, b.factor)
    assert b.factor >= 1.08 * a.factor


# ------------------------------------------------------------------------------------------------- CY4 the design rule
def test_cy4_the_rule_is_asked_for_and_kept_apart(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    name = "uncertis.engineering.aerospace.shell_buckling"
    for k in ("uncertis", "uncertis.engineering", "uncertis.engineering.aerospace"):
        monkeypatch.setitem(sys.modules, k, types.ModuleType(k))
    monkeypatch.setitem(sys.modules, name, None)                                                     # type: ignore[arg-type]
    assert sp8007_knockdown(100.0, 1.0) is None
    ply = {"E": [171420, 9080, 9080], "G": [5290, 5290, 3130], "nu": [0.32, 0.32, 0.45], "rho": 1.57e-9,
           "strength": {"Xt": 2326.2, "Xc": 1200.1, "Yt": 62.3, "Yc": 199.8, "S12": 92.3, "S23": 80}}
    held_ = [{"set": "bottom", "fix": ["u", "v", "w"]}, *({"set": k, "fix": ["u", "v"]} for k in ("top", "start", "end"))]
    cfg = {"domain": {"type": "laminate", "surface": "cylinder", "radius": 200, "length": 150, "angle": 40, "n": [10, 8]},
           "materials": {"ply": ply}, "variables": {"t": [0.2, 1.0, 0.5]}, "supports": held_,
           "layup": {"symmetric": True, "layers": [["ply", 0, "t"], ["ply", 90, 0.2]]}, "optimizer": "gcmma", "run": {"max_iter": 2},
           "load_cases": [{"name": "axial", "loads": [{"set": "top", "force": [0, 0, -20000], "distribute": "traction"}]}],
           "constraints": [{"type": "buckling", "load_factor": 1.5}, {"type": "strength", "factor": 1.5}],
           "post": [{"type": "imperfect", "amplitude": 0.3, "steps": 15}]}
    out = {}
    for k, module in (("without", None), ("with", types.SimpleNamespace(SP8007_MAX_RADIUS_TO_THICKNESS=1500.0,
                                                                         sp8007_axial_knockdown=lambda R, t: 0.5))):
        monkeypatch.setitem(sys.modules, name, module)                                               # type: ignore[arg-type]
        s = run_setup(build_setup(resolve_laminate(cfg), []), tmp_path / k)
        out[k] = json.loads((tmp_path / k / "imperfect.json").read_text(encoding="utf-8"))
        print("CY4", k, s["post"]["imperfect"]["summary"])
        assert ("not known" in s["post"]["imperfect"]["summary"]) == (module is None)
    assert sp8007_knockdown(1500.0, 1.0) is None and sp8007_knockdown(100.0, 1.0) == 0.5
    a, b = out["without"], out["with"]
    assert (a.pop("sp8007"), b.pop("sp8007")) == (None, 0.5) and a == b
    assert a["share_of_bifurcation"] == pytest.approx(a["factor"] / a["bifurcation"], rel=1e-12) and a["share_of_bifurcation"] < 1
