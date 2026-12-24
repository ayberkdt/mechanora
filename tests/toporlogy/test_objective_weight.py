"""MMA and GCMMA when the first value of the objective is close to zero
(docs/foundations/prereg/SC5_objective_weight.md, OW1-OW6)."""
from __future__ import annotations

import importlib.util
import warnings
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from toporlogy.optimizers.base import ObjectiveWeightWarning
from toporlogy.optimizers.gcmma import GCMMA
from toporlogy.optimizers.mma import MMA

P21 = Path(__file__).resolve().parents[2] / "docs/advanced_mechanics_materials_research/prototypes/p21_optimiser_comparison.py"


def prototype() -> Any:
    """The problems and starts of the prototype that found the fault."""
    spec = importlib.util.spec_from_file_location("p21_optimiser_comparison", P21)
    assert spec is not None and spec.loader is not None
    m = importlib.util.module_from_spec(spec)
    with warnings.catch_warnings():                                       # the script switches all warnings off
        spec.loader.exec_module(m)
    return m


def inverter(make: Callable[[], Any], seed: int, iterations: int) -> tuple[Any, float]:
    p = prototype()
    study = p.study_from_dict(p.config("inverter", "MMA"))
    study.optimizer = make()
    x0 = p.start(tuple(study.domain.shape), p.VOL["inverter"], seed)
    return study.run(x0, max_iter=iterations, tol=1e-6), float(study.evaluate(x0).f0)


@pytest.mark.parametrize("make", [MMA, GCMMA])
def test_ow1_the_start_that_ended_infeasible(make: Callable[[], Any]) -> None:
    with pytest.warns(ObjectiveWeightWarning, match="reached the penalty"):
        r, first = inverter(make, 3, 200 if make is MMA else 60)
    print(f"OW1 {make.__name__}: first value {first:.2e}, objective {r.objective:.3f}, violation {r.max_violation:.1e}, weight "
          f"{r.settings['objective_weight']:.0e}, stationarity {r.stationarity:.1e}")
    assert abs(first) < 1e-3 and r.feasible and r.max_violation <= 1e-3 and r.objective <= -1.0


@pytest.mark.parametrize("make", [MMA, GCMMA])
def test_ow2_other_starts_are_left_alone(make: Callable[[], Any]) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error", ObjectiveWeightWarning)
        r, _ = inverter(make, 0, 25)
    assert "objective_weight" not in r.settings


# ---------------------------------------------------------------------------------------------- closed form
def quadratic(size: float, shift: float) -> Callable[[np.ndarray], tuple[float, np.ndarray, np.ndarray, np.ndarray]]:
    """size·|x − t|² + shift under two sums; the solution is the projection of t."""
    t = np.array([0.9, 0.7, 0.9, 0.5, 0.4, 0.2])
    A = np.array([[1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0]], float)
    b = np.array([0.8, 1.0])
    return lambda x: (float(size * np.sum((x - t) ** 2) + shift), 2 * size * (x - t), A @ x / b - 1.0, A / b[:, None])


BEST = np.array([0.5, 0.3, 0.7, 0.3, 0.4, 0.2])


def drive(opt: Any, fun: Any, x: np.ndarray, n: int) -> np.ndarray:
    opt.value_fn = lambda z: (fun(z)[0], fun(z)[2])
    for _ in range(n):
        f0, df0, g, dg = fun(x)
        x = opt.step(x, f0, df0, g, dg)
    return x


@pytest.mark.parametrize("make", [lambda: MMA(move=0.1), lambda: MMA(move=0.1, normalise="current"), lambda: GCMMA(move=0.2)],
                         ids=["MMA", "MMA, current", "GCMMA"])
def test_ow3_the_optimum_does_not_depend_on_the_first_value(make: Callable[[], Any]) -> None:
    x0 = np.full(6, 0.35)
    size = 3.0
    at0 = quadratic(size, 0.0)(x0)[0]
    out = []
    for first in (1.0, 1e-7):
        opt = make()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            x = drive(opt, quadratic(size, first - at0), x0, 80)
        said = sum(issubclass(k.category, ObjectiveWeightWarning) for k in w)
        out.append((float(np.abs(x - BEST).max()), float(opt.weight.value), said))
    print(f"OW3 {make().name}: error {out[0][0]:.1e} from a first value of 1, {out[1][0]:.1e} from 1e-7 with weight {out[1][1]:.0e}")
    assert out[0][0] <= 2e-2 and out[1][0] <= 2e-2 and out[1][1] < 1.0 and out[1][2] >= 1
    assert make().name != "MMA" or out[0][1] == 1.0


def test_ow4_constraints_that_cannot_be_met_change_nothing() -> None:
    """From a full design a volume of 0.2 is several steps away; two bounds may exclude each other."""
    g = np.ones((1, 20)) / 20
    for opt in (MMA(move=0.05), GCMMA(move=0.05, max_inner=0)):
        x = np.ones(20)
        with warnings.catch_warnings():
            warnings.simplefilter("error", ObjectiveWeightWarning)
            for _ in range(20):
                x = opt.step(x, float(np.sum((x - 1) ** 2)) + 1.0, 2 * (x - 1), np.array([x.mean() / 0.2 - 1.0]), g / 0.2)
        assert opt.weight.value == 1.0 and x.mean() == pytest.approx(0.2, abs=1e-3)
    x, opt2 = np.full(20, 0.5), MMA(move=0.1)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ObjectiveWeightWarning)
        for _ in range(5):                                                           # mean at most 0.3 and at least 0.7
            x = opt2.step(x, 1.0, np.ones(20), np.array([x.mean() / 0.3 - 1.0, 1.0 - x.mean() / 0.7]), np.vstack([g / 0.3, -g / 0.7]))
    assert opt2.weight.value == 1.0


def test_ow4_a_constraint_without_influence_changes_nothing() -> None:
    """Added after run 3: a volume that does not depend on the design variables stands exactly at its bound."""
    for opt in (MMA(move=0.1), GCMMA(move=0.1, max_inner=0)):
        x, t = np.full(6, 0.5), np.array([0.9, 0.1, 0.7, 0.3, 0.6, 0.4])
        with warnings.catch_warnings():
            warnings.simplefilter("error", ObjectiveWeightWarning)
            for _ in range(60):
                x = opt.step(x, float(np.sum((x - t) ** 2)) + 1e-6, 2 * (x - t), np.array([2e-16]), np.zeros((1, 6)))
        assert opt.weight.value == 1.0


def test_ow5_the_multipliers_refer_to_the_weighted_objective() -> None:
    """At the optimum weight·scale·∇f + λ·∇g = 0 for the variables between their bounds."""
    x0 = np.full(6, 0.35)
    opt = MMA(move=0.1)
    fun = quadratic(3.0, 1e-7 - quadratic(3.0, 0.0)(x0)[0])
    with pytest.warns(ObjectiveWeightWarning):
        x = drive(opt, fun, x0, 80)
    f0, df0, _, dg = fun(x)
    lam = opt.kkt_multipliers()
    assert lam is not None
    rest = opt.objective_scale(f0) * df0 + lam @ dg
    assert np.abs(rest).max() <= 0.1 * np.abs(opt.objective_scale(f0) * df0).max()


def test_ow6_without_scaling_nothing_is_touched() -> None:
    x0 = np.full(6, 0.35)
    opt = MMA(move=0.1, normalise=None)
    with warnings.catch_warnings():
        warnings.simplefilter("error", ObjectiveWeightWarning)
        x = drive(opt, quadratic(3e7, 0.0), x0, 80)
    assert opt.weight.value == 1.0 and max(quadratic(1.0, 0.0)(x)[2]) > 0.1            # the user's weight, the user's result
