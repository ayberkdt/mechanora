"""The bracket laid out for an overload (examples/foundations/overload_bracket.py,
docs/foundations/prereg/SC6_overload_bracket.md, OB1-OB6). The full comparison is the slow test."""
from __future__ import annotations

import runpy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import torch

from toporlogy.design.interp import SIMP
from toporlogy.optimization.history_adjoint import SolvedHistory

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "foundations" / "overload_bracket.py"


@pytest.fixture(scope="module")
def ex() -> dict[str, Any]:
    return runpy.run_path(str(EXAMPLE))


def check(result: dict[str, Any], where: str, peak: float, sag: float) -> None:
    a, b = result[where]["elastic"], result[where]["overload"]
    print(f"{where}: peak {a['peak_mm']:.3f} and {b['peak_mm']:.3f} mm, sag {a['sag_mm']:.4f} and {b['sag_mm']:.4f} mm, volume "
          f"{a['volume']:.4f} and {b['volume']:.4f}")
    assert b["peak_mm"] <= peak * a["peak_mm"] and b["sag_mm"] <= sag * a["sag_mm"]


def test_ob1_and_ob6_on_a_coarse_mesh(ex: dict[str, Any]) -> None:
    b = ex["Bracket"](20)
    elastic, overload, study = ex["designs"](b, 30)
    simp = SIMP(b.domain, penal=3.0, emin_ratio=1e-6)
    w = {k: simp(torch.tensor(r.xphys)).numpy() for k, r in (("elastic", elastic), ("overload", overload))}
    check({"design": {k: ex["judge"](b, v) for k, v in w.items()}}, "design", 0.9, 0.5)
    assert overload.feasible and elastic.feasible
    e = study.evaluate(overload.x)
    d = np.random.default_rng(1).normal(size=len(overload.x)) * ((overload.x > 0.05) & (overload.x < 0.95))
    slope = float(e.df0 @ d)
    central = min(abs((study.evaluate(overload.x + h * d, False).f0 - study.evaluate(overload.x - h * d, False).f0) / (2 * h) - slope)
                  for h in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7)) / abs(slope)       # a point may switch within 1e-5 of the design
    print(f"OB6: central difference {central:.1e}")
    assert central <= 1e-5


@pytest.mark.slow
def test_ob1_to_ob5_the_full_comparison(ex: dict[str, Any]) -> None:
    r = ex["compare"](30, 60)
    check(r, "design", 0.9, 0.5)
    check(r, "cut_out", 0.95, 0.7)
    low, h, cut = r["below_yield"], r["hardening"], r["cut_out"]
    print(f"OB3 at a fifth of the load {low}; OB4 {h}; OB5 buckling {[v['buckling_factor'] for v in cut.values()]}; plastic strain "
          f"{[v['plastic_strain'] for v in cut.values()]}")
    assert low["elastic"] <= 1.001 * low["overload"]
    assert all(h["overload"][k] < h["elastic"][k] for k in ("0.5", "2.5"))
    assert min(v["buckling_factor"] for v in cut.values()) >= 2.0
    assert abs(cut["overload"]["volume"] / cut["elastic"]["volume"] - 1) <= 0.03


def test_the_load_and_the_part(ex: dict[str, Any]) -> None:
    b = ex["Bracket"](10)
    assert b.force.sum() == pytest.approx(-1.0, rel=1e-12) and b.domain.cell_volume.sum() == pytest.approx(0.0064, rel=1e-12)
    assert len(b.tip) == 3 and np.isclose(b.mesh.points[b.tip // 2, 0], 0.1).all()
    solid = np.ones(b.mesh.n_cells)
    whole = ex["cut_out"](b, solid, 20)
    assert whole.mesh.n_cells == 4 * b.mesh.n_cells
    half = solid.copy()
    half[b.domain.centroids[:, 1] < 0.02] = 0.0
    part = ex["cut_out"](b, half, 20)
    assert part.domain.cell_volume.sum() == pytest.approx(half @ b.domain.cell_volume, rel=1e-12)
    run = SolvedHistory(ex["HistoryProblem"](b.mesh, b.law, on_outside="ignore"), b.path(load=1e5))
    assert run.value(b.sag) == pytest.approx(0.0, abs=1e-9) and run.value(b.peak) > 0.1
