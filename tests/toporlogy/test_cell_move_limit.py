"""Move limit per projection stage and the reported constraint violation of ``optimize_cell``
(docs/foundations/prereg/TMD_P1_portability.md, "Cells whose load path breaks"). Synthetic, dimensionless."""
from __future__ import annotations

import warnings
from typing import Any

import numpy as np
import pytest
from test_cell_topology import EMIN, NU, PENAL, square

from toporlogy.fem.elements import D_plane_stress
from toporlogy.optimization.cell_topology import CellConstraintWarning, CellOptimizeResult, optimize_cell


def _start(m: Any) -> np.ndarray:
    c = m.cell_centroids()
    return 0.4 + 0.2 * np.cos(2 * np.pi * c[:, 0]) * np.cos(2 * np.pi * c[:, 1])


def _run(**kw: Any) -> CellOptimizeResult:
    m, L = square(12)
    kw = {"projection": (0.5, (1.0, 4.0)), "stage_iter": 5, "x0": _start(m), "penal": PENAL, "emin": EMIN} | kw
    return optimize_cell(m, L, D_plane_stress(NU), 0.4, 0.15, **kw)


def test_one_limit_and_the_same_limit_per_stage_are_the_same_run() -> None:
    a, b = _run(move=0.2), _run(move=[0.2, 0.2])
    assert np.array_equal(a.x, b.x) and np.array_equal(a.C, b.C) and a.history["change"] == b.history["change"]


def test_each_stage_keeps_its_limit() -> None:
    r = _run(move=[0.2, 0.05])
    change, beta = np.array(r.history["change"]), np.array(r.history["beta"])
    assert 0.05 < change[beta == 1.0].max() <= 0.2 + 1e-12
    assert change[beta == 4.0].max() <= 0.05 + 1e-12


@pytest.mark.parametrize("move", [0.0, 1.5, float("nan"), [], [0.2], [0.2, 0.2, 0.2], [0.2, 0.0]])
def test_invalid_limits_are_refused(move: Any) -> None:
    with pytest.raises(ValueError, match="move must be one limit"):
        _run(move=move)


def test_a_cell_that_misses_its_bound_is_reported() -> None:
    with pytest.warns(CellConstraintWarning, match="violates its constraints"):
        r = _run(objective="poisson_stress", min_E1=0.9)                   # above the Voigt bound 0.4 of this volume
    e1 = 1.0 / np.linalg.inv(r.C)[0, 0]
    assert e1 < 0.4 and r.violation == pytest.approx(1.0 - e1 / 0.9, rel=1e-12)


def test_a_feasible_cell_gives_no_warning() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error", CellConstraintWarning)
        r = _run(stage_iter=20)
    assert 0.0 <= r.violation <= 1e-2
