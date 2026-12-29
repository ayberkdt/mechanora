"""GP_G12a: tolerances as random geometry (docs/foundations/prereg/GP_G12a_tolerances.md)."""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.stats import norm

from _cad_samples import cad_test
from _cad_templates import DESIGNS, P, box, cut, rod
from _part_problems import ALU
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.parameters import TemplateDesign
from toporlogy.core.limits_and_fits import (DRILLS, GRADES, RANGES, SHEETS, deviations, grade_formula, grade_width, next_size)
from toporlogy.optimization.uq import exceedance_probability
from toporlogy.workflow.reshape import Duty
from toporlogy.workflow.tolerances import Tolerance, first_order, random_dimensions, through_tolerances


def test_tl1_grades_and_zones() -> None:
    off = [grade_width(r, g) / grade_formula(r, g) - 1.0 for g in GRADES for r in RANGES]
    print("TL1", min(off), max(off))
    assert max(map(abs, off)) < 0.16
    assert deviations(30.0, "H7") == pytest.approx((0.0, 0.021), abs=1e-15)
    assert deviations(20.0, "h6") == pytest.approx((-0.013, 0.0), abs=1e-15)
    assert deviations(8.0, "js9") == pytest.approx((-0.018, 0.018), abs=1e-15)
    assert grade_width(3.0, 7) == 0.010 and grade_width(3.01, 7) == 0.012                       # the ends of a range belong to it
    for bad in ("g6", "H", "H21"):
        with pytest.raises(ValueError):
            deviations(10.0, bad)
    with pytest.raises(ValueError, match="250"):
        grade_width(300.0, 7)
    assert next_size(7.33, DRILLS) == 7.4 and next_size(7.33, DRILLS, up=False) == 7.3 and next_size(7.4, DRILLS) == 7.4
    assert next_size(3.2, SHEETS) == 4.0
    with pytest.raises(ValueError, match="no size above"):
        next_size(31.0, SHEETS)


def _sum_of_uniforms(x: float, widths: np.ndarray) -> float:
    """P(Σ w_i U_i <= x) for U uniform in 0 to 1: Σ over subsets (-1)^|S| (x − w(S))₊ⁿ / (n! Π w)."""
    n = len(widths)
    total = 0.0
    for s in range(1 << n):
        on = [i for i in range(n) if s >> i & 1]
        total += (-1) ** len(on) * max(x - widths[on].sum(), 0.0) ** n
    return total / (math.factorial(n) * widths.prod())


@pytest.mark.parametrize("spread", ["uniform", "normal"])
def test_tl2_a_stack_in_a_gap(spread: str) -> None:
    gap, parts = 40.0, [12.0, 9.0, 11.0, 7.75]                                                       # 0.25 of room as drawn
    zones = [Tolerance("gap", -0.1, 0.1, spread)] + [Tolerance(f"p{i}", -w, w, spread) for i, w in enumerate((0.1, 0.08, 0.12, 0.09))]
    half = np.array([z.high for z in zones])
    room = gap - sum(parts)
    if spread == "uniform":
        exact = _sum_of_uniforms(half.sum() - room, 2 * half)                                    # P(sum of deviations < −room)
    else:                                              # a sum of normals that end at three sigma: by convolution on a fine grid
        x = np.linspace(-0.6, 0.6, 24001)
        f = np.zeros_like(x)
        f[len(x) // 2] = 1.0
        for z in zones:
            q = np.where(np.abs(x) <= z.high, norm.pdf(x, scale=z.high / 3.0), 0.0)
            f = np.convolve(f, q / q.sum(), mode="same")
        exact = float(f[x < -room].sum())
    d = TemplateDesign(lambda **v: None, [P("gap", gap)] + [P(f"p{i}", v) for i, v in enumerate(parts)])          # type: ignore[arg-type, return-value]
    inside = 0
    for seed in range(40):
        s = random_dimensions(d, {}, zones).sample(4000, "mc", seed)
        e = exceedance_probability(s.values[:, 1:].sum(axis=1) - s.values[:, 0], 0.0)
        inside += e.ci_low <= exact <= e.ci_high
    sigma = math.sqrt(sum(z.sigma ** 2 for z in zones))
    print("TL2", spread, "exact", exact, "inside", inside, "of 40; by a normal sum", norm.cdf(-room / sigma))
    assert inside >= 35
    values = random_dimensions(d, {}, zones).sample(4000, "mc", 1).values
    assert np.abs(values.std(axis=0) / [z.sigma for z in zones] - 1.0).max() < 0.05


def test_tl3_a_bolt_that_does_not_go_in() -> None:
    """Hole 9, bolt 8.6, both axes meet but for a misalignment: it goes in if the axes are not farther apart than 0.2."""
    pytest.importorskip("OCP")
    from toporlogy.cad.queries import common_part

    def plate(x: float, y: float) -> CadPart:
        K = occ()
        return cad_part(cut(K, box(K, (-15, -15, 0), (15, 15, 6)), rod(K, (x, y, -1), (0, 0, 1), 4.5, 8)), "plate")
    K = occ()
    bolt = cad_part(rod(K, (0, 0, -2), (0, 0, 1), 4.3, 10), "bolt")
    d = TemplateDesign(plate, [P("x", 0.0, "mm", -1.0, 1.0), P("y", 0.0, "mm", -1.0, 1.0)])
    sigma = 0.12
    zones = [Tolerance(q, -5 * sigma, 5 * sigma, reach=5.0) for q in "xy"]

    def in_the_way(made: object) -> float:
        c = common_part(made.part(), bolt)                                                                    # type: ignore[attr-defined]
        return 0.0 if c is None else c.volume
    r = through_tolerances(d, {}, zones, in_the_way, 400, "mc", 5)
    e = r.beyond(1e-9)
    exact = math.exp(-0.2 ** 2 / (2 * sigma ** 2))
    print("TL3", e.value, (e.ci_low, e.ci_high), "exact", exact, "refused", len(r.refused))
    assert e.ci_low <= exact <= e.ci_high and not r.refused
    apart = np.hypot(*r.values.T)
    assert ((r.responses > 1e-9) == (apart > 0.2)).all()                                       # the kernel agrees part by part


def test_tl4_points_that_know_each_other() -> None:
    names = "abcde"
    d = TemplateDesign(lambda **v: None, [P(n, 10.0 + i) for i, n in enumerate(names)])                   # type: ignore[arg-type, return-value]
    space = random_dimensions(d, {}, [Tolerance(n, -0.3, 0.2 + 0.1 * i, "normal" if i % 2 else "uniform") for i, n in enumerate(names)])

    def f(v: np.ndarray) -> np.ndarray:
        return np.asarray(v[:, 0] ** 2 * v[:, 1] / (v[:, 2] * np.sqrt(v[:, 3])) + 0.2 * v[:, 4])
    ref = f(space.sample(1 << 18, "sobol", 99).values)
    limit = float(np.quantile(ref, 0.97))
    out = {}
    for n in (64, 512, 4096):
        for m in ("mc", "sobol"):
            y = [f(space.sample(n, m, s).values) for s in range(30)]
            out[n, m] = (float(np.sqrt(np.mean([(q.mean() - ref.mean()) ** 2 for q in y]))),
                         float(np.sqrt(np.mean([((q > limit).mean() - 0.03) ** 2 for q in y]))))
    print("TL4", {k: tuple(float(f"{v:.3g}") for v in q) for k, q in out.items()})
    assert out[4096, "mc"][0] / out[4096, "sobol"][0] > 10.0 and out[4096, "mc"][1] / out[4096, "sobol"][1] > 1.5


@cad_test
@pytest.mark.slow
def test_tl5_spread_by_derivatives_and_by_parts() -> None:
    pytest.importorskip("gmsh")
    from toporlogy.workflow.part_study import PartStudy
    d = DESIGNS["hanger"]
    s = PartStudy(d, Duty(("root",), {"pull": (("bore", (6000.0, 1500.0, 0.0)),)}, ALU), 7.0, {"compliance": 1000.0}, finer=1.0)
    made = d.make()
    zones = [Tolerance("thickness", -0.3, 0.3), Tolerance("hole", 0.0, 0.4), Tolerance("at", -0.8, 0.8, "uniform"), Tolerance("width", -0.4, 0.4)]
    seen = s.judge(made.part())
    mass, used = s.slopes(made, seen)
    for what, nominal, slope, ask in (("mass", seen.mass, mass, lambda m: m.part().volume * ALU.rho),
                                      ("compliance", seen.used["compliance"], used["compliance"], lambda m: s.judge(m.part()).used["compliance"])):
        a = first_order(nominal, slope, zones)
        r = through_tolerances(d, made.values, zones, ask, 64, "sobol", 2)
        print("TL5", what, "spread", a.spread / nominal, r.spread / nominal, "mean", a.mean / nominal, r.mean / nominal, "shares", a.shares,
              r.shares)
        assert abs(a.spread / r.spread - 1.0) < 0.12 and abs(a.mean / r.mean - 1.0) < 2e-3
        assert max(abs(a.shares[k] - r.shares[k]) for k in a.shares) < 0.08


@cad_test
def test_tl6_parts_that_cannot_be_made() -> None:
    def ring(outer: float, inner: float) -> CadPart:
        K = occ()
        return cad_part(cut(K, rod(K, (0, 0, 0), (0, 0, 1), outer, 5), rod(K, (0, 0, -1), (0, 0, 1), inner, 7)), "ring")
    d = TemplateDesign(ring, [P("outer", 10.0, "mm", 9.0, 11.0), P("inner", 9.9, "mm", 1.0, 9.9)])
    r = through_tolerances(d, {}, [Tolerance("outer", -0.3, 0.3, "uniform"), Tolerance("inner", -0.3, 0.3, "uniform")],
                           lambda m: 1.0 / m.part().volume, 128, "sobol", 1)
    gone = r.values[:, 1] >= r.values[:, 0]
    print("TL6 refused", len(r.refused), "of 128", sorted(set(r.refused.values()))[:3], r.beyond(1e6).value)
    assert set(r.refused) == set(np.flatnonzero(gone)) and all(r.refused.values()) and r.beyond(1e6).value == gone.mean()
    with pytest.raises(ValueError, match="free dimensions"):
        random_dimensions(d, {}, [Tolerance("middle", -1.0, 1.0)])
    with pytest.raises(ValueError, match="low < high"):
        Tolerance("outer", 0.1, 0.1)
    with pytest.raises(ValueError, match="no slope"):
        first_order(1.0, {}, [Tolerance("outer", -1.0, 1.0)])
