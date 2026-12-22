"""Lattices: FFT homogenisation, stiffness laws, interpolation and graded infill. Preregistration:
docs/foundations/prereg/TMD_T10_lattice.md (LT1-LT10)."""
from __future__ import annotations

import copy
import json
import math
from typing import Any

import numpy as np
import pytest
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.core.lattice import (
    LATTICE_TABLE, LATTICES, LatticeLaw, cubic_moduli, lattice_cell, lattice_field, lattice_level,
)
from toporlogy.core.micromechanics import IsoPhase, hs_bounds
from toporlogy.design.interp import LatticeInterpolation
from toporlogy.fem.homogenization import homogenize_elasticity
from toporlogy.fem.homogenization_fft import homogenize_fft
from toporlogy.fem.lattice import lattice_stiffness


@pytest.mark.parametrize("shape", [(9, 6), (6, 5, 4)])
def test_lt1_fft_against_the_direct_solver(shape: tuple[int, ...]) -> None:
    rng = np.random.default_rng(4)
    E = np.where(rng.random(shape) < 0.4, 1e-3, rng.uniform(0.2, 1.0, shape))
    dim = len(shape)
    A = rng.normal(size=(3 * dim - 3,) * 2)
    D = A @ A.T + 2 * np.eye(len(A))                                         # any anisotropic elasticity
    e1 = np.abs(homogenize_fft(E, 0.27, rtol=1e-11).C - homogenize_elasticity(Domain(shape), E.ravel(), 0.27).C).max()
    ref = homogenize_elasticity(Domain(shape), E.ravel(), D=D).C
    e2 = np.abs(homogenize_fft(E, D=D, rtol=1e-11).C - ref).max() / np.abs(ref).max()
    print(f"\nLT1 {dim}-D: isotropic {e1:.1e}, anisotropic {e2:.1e}")
    assert e1 <= 1e-9 and e2 <= 1e-9


def test_lt1b_iterations_do_not_grow_with_the_grid() -> None:
    its = [max(homogenize_fft(1e-4 + lattice_cell("gyroid_sheet", 0.3, n, 1), cases=(0, 3)).iterations) for n in (12, 24)]
    one = homogenize_fft(np.full((4, 4, 4), 2.0), 0.3)
    print(f"\nLT1b iterations {its} on 12³ and 24³")
    assert its[1] <= 1.3 * its[0] and max(one.iterations) == 0
    assert np.allclose(one.C, homogenize_elasticity(Domain((4, 4, 4)), np.full(64, 2.0), 0.3).C)
    with pytest.raises(ValueError, match="positive moduli"):
        homogenize_fft(np.zeros((4, 4)))
    with pytest.raises(RuntimeError, match="after 2 iterations"):
        homogenize_fft(1e-6 + lattice_cell("octet", 0.3, 8, 1), max_iter=2)


def test_lt2_levels_and_densities() -> None:
    """G, D and P change sign under a shift by half a cell (or an inversion): the level 0 halves the cell."""
    half = {n: float((lattice_field(f"{n}_network", *np.meshgrid(*[(np.arange(64) + 0.5) / 64] * 3, indexing="ij")) <= 0).mean())
            for n in ("gyroid", "diamond", "primitive")}
    err = 0.0
    for name in LATTICES:
        t = (np.arange(50) + 0.37) / 50                                      # other points than those the level came from
        f = lattice_field(name, t[:, None, None], t[None, :, None], t[None, None, :])
        for r in (0.15, 0.4, 0.8):
            err = max(err, abs(float((f <= lattice_level(name, r)).mean()) - r))
        assert abs(lattice_cell(name, 0.3, 16).mean() - 0.3) <= 1e-4
        assert np.allclose(lattice_field(name, 0.2, 0.7, 0.4), lattice_field(name, 1.2, -0.3, 2.4))
    print(f"\nLT2 level 0: {half}; density off by at most {err:.4f}")
    assert max(abs(v - 0.5) for v in half.values()) <= 1e-3 and err <= 0.01


@pytest.mark.parametrize("name", ["gyroid_sheet", "diamond_network", "octet"])
def test_lt3_cubic_symmetry(name: str) -> None:
    C = lattice_stiffness(name, 0.3, 16, full=True)
    a, b, c = C[0, 0], C[0, 1], C[3, 3]
    want = np.zeros((6, 6))
    want[:3, :3] = b
    want[range(3), range(3)], want[range(3, 6), range(3, 6)] = a, c
    print(f"\nLT3 {name}: largest deviation from cubic {np.abs(C - want).max() / a:.1e}")
    assert np.abs(C - want).max() <= 2e-2 * a


def test_lt4_bulk_modulus_below_the_hashin_shtrikman_bound() -> None:
    K0, G0 = 1 / (3 * (1 - 0.6)), 1 / 2.6
    worst = {}
    for name, rows in LATTICE_TABLE.items():
        q = []
        for r, c in rows.items():
            top = hs_bounds([r, 1 - r], [IsoPhase(K0, G0), IsoPhase(0.0, 0.0)])
            q.append(float(cubic_moduli(*c)["K"]) / float(np.asarray(top.K_upper).reshape(-1)[0]))
        worst[name] = max(q)
    print("\nLT4 largest K / bound: " + ", ".join(f"{k} {v:.3f}" for k, v in worst.items()))
    assert max(worst.values()) <= 1.0 + 1e-3


def test_lt5_grid_refinement() -> None:
    a, b = lattice_stiffness("gyroid_sheet", 0.3, 24), lattice_stiffness("gyroid_sheet", 0.3, 48)
    print(f"\nLT5 gyroid sheet, 24³ against 48³: {np.round(a / b - 1, 4)}")
    assert np.abs(a / b - 1).max() <= 0.05


def test_lt6_table_is_what_the_code_computes() -> None:
    c = lattice_stiffness("diamond_sheet", 0.3, 48)
    e = np.abs(c / np.array(LATTICE_TABLE["diamond_sheet"][0.3]) - 1).max()
    print(f"\nLT6 recomputed entry {e:.1e}")
    assert e <= 1e-5 and set(LATTICE_TABLE) == set(LATTICES)


@pytest.mark.parametrize("name", LATTICES)
def test_lt7_law(name: str) -> None:
    law, r = LatticeLaw.fit(name), np.linspace(min(LATTICE_TABLE[name]), 1.0, 400)
    v = law(r)
    n = np.gradient(np.log(v), np.log(r))
    print(f"\nLT7 {name}: fit {law.error:.1%}, exponent {n[0]:.2f} (thin) … {n[-1]:.2f}, Zener {law.zener[0]:.2f} … {law.zener[1]:.2f}")
    assert law.error <= 0.05 and np.all(np.diff(v) > 0) and v[-1] == 1.0 and np.all(v <= r * 1.02)
    t = torch.tensor(r)
    assert np.abs(law(t).numpy() - v).max() <= 1e-14


def test_lt8_interpolation() -> None:
    d = Domain((3, 1, 1))
    m = LatticeInterpolation(d, "gyroid_sheet", E0=7.0, rho_min=0.2)
    x = torch.tensor([[[0.1]], [[0.35]], [[0.9]]], dtype=torch.float64, requires_grad=True)
    (g,) = torch.autograd.grad(m(x).sum(), x)
    h = 1e-6
    fd = np.array([float(m(x.detach() + h * s).sum() - m(x.detach() - h * s).sum()) / (2 * h)
                   for s in torch.eye(3, dtype=torch.float64).reshape(3, 3, 1, 1)])
    e = np.abs(g.numpy().ravel() / fd - 1).max()

    def at(v: float) -> float:
        return float(m(torch.full((3, 1, 1), v, dtype=torch.float64))[0, 0, 0])
    print(f"\nLT8 derivative {e:.1e}; E(1) {at(1.0):.6g}")
    assert e <= 1e-7 and math.isclose(at(1.0), 7.0, rel_tol=1e-12) and abs(at(0.2 + 1e-12) - at(0.2 - 1e-12)) <= 1e-9
    assert at(0.0) == pytest.approx(7e-6) and torch.isfinite(torch.autograd.grad(m(x * 0).sum(), x)[0]).all()
    with pytest.raises(ValueError, match="far from isotropic"):
        LatticeInterpolation(d, "simple_cubic")
    LatticeInterpolation(d, "simple_cubic", anisotropic=True)


def test_lt9_octet_against_the_slender_strut_model() -> None:
    """Deshpande, Fleck & Ashby (2001) for slender pin-ended struts: E₁₀₀ = ρ E_s/9 (from memory)."""
    r = min(LATTICE_TABLE["octet"])
    q = float(cubic_moduli(*LATTICE_TABLE["octet"][r])["E100"]) / (r / 9)
    print(f"\nLT9 octet at density {r}: E100 / (ρ/9) = {q:.3f}")
    assert 0.65 <= q <= 1.35


def _cfg(**kw: Any) -> dict[str, Any]:
    return {"domain": {"type": "box", "shape": [16, 8, 8], "h": 1.0}, "material": {"E0": 1.0, "nu": 0.3},
            "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
            "load_cases": [{"loads": [{"type": "surface_force", "where": {"type": "plane", "axis": "x", "at": "max"},
                                       "force": [0.0, 0.0, -1.0]}]}],
            "chain": [{"type": "density_filter", "rmin": 2.0}],
            "interpolation": {"type": "lattice", "cell": "gyroid_sheet", "rho_min": 0.2}, "objective": "compliance",
            "constraints": [{"response": "volume", "upper": 0.4}], "optimizer": "mma", "run": {"max_iter": 15}, **kw}


def test_lt10_graded_infill_of_an_optimised_part(tmp_path: Any) -> None:
    pytest.importorskip("pyvista")
    st = build_setup(_cfg(post=[{"type": "lattice_infill", "cell_size": 4.0, "points_per_cell": 20}]))
    res = st.study.run(max_iter=15)
    out = st.post[0][1](res, st.study, tmp_path)
    rec = json.loads((tmp_path / "lattice.json").read_text(encoding="utf-8"))
    x = np.asarray(res.xphys)
    print(f"\nLT10 {out['summary']}; per cell: mean {out['block_error_mean']:.3f}, largest {out['block_error_max']:.3f}; "
          f"densities {x.min():.2f} … {x.max():.2f}")
    assert out["passed"] and rec["triangles"] == out["triangles"] and (tmp_path / "lattice.stl").stat().st_size > 1e5
    assert abs(out["solid_fraction"] - out["design_fraction"]) <= 0.02 and out["block_error_mean"] <= 0.03
    assert out["bodies"] == 1 and out["loose_share_removed"] <= 0.01

    def error(**kw: Any) -> str:
        c = copy.deepcopy(_cfg())
        c.update(kw)
        with pytest.raises(ConfigError) as e:
            build_setup(c)
        return str(e.value)
    post = {"type": "lattice_infill", "cell_size": 4.0}
    assert "far from isotropic" in error(interpolation={"type": "lattice", "cell": "primitive_network"})
    assert "one of gyroid_sheet" in error(interpolation={"type": "lattice", "cell": "kelvin"})
    assert "smaller than two elements" in error(post=[{**post, "cell_size": 1.0}])
    assert "give cell and rho_min" in error(interpolation="simp", post=[post])
    assert "formats" in error(post=[{**post, "formats": ["step"]}])
