"""Lamination parameters, stacking sequences with a bound, steered fibres (docs/foundations/prereg/SD6_laminate_optimization.md)."""
from __future__ import annotations

from collections.abc import Sequence
from itertools import product
from typing import Any

import numpy as np
import pytest
import torch
from test_laminate_study import CFRP, _differences, held

from toporlogy.core.laminate import Laminate, Ply, abd_matrix
from toporlogy.core.lamination import (LaminationParameters, distance_to_laminates, lamination_parameters,
                                       laminate_stiffness, support)
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.fiber_steering import AngleGrid, SteeredLayer, SteeredModel, TurningIndex, trace_path
from toporlogy.optimization.laminate_design import laminate_study
from toporlogy.optimization.laminate_responses import BucklingRatio, FrequencyRatio, LaminateMass, PlyIndex
from toporlogy.optimization.local import Aggregated
from toporlogy.optimization.stacking import (Catalogue, StackingRules, StackingSearch, broken_rules, plate_check,
                                             shell_check)
from toporlogy.optimization.study import Constraint
from toporlogy.optimizers.gcmma import GCMMA

PSI = 6894.757293168
FOUR = ((0.0,), (45.0,), (-45.0,), (90.0,))
PLY = Ply(CFRP.stiffness, 0.0, 0.125, CFRP.alpha, CFRP.rho)


# ------------------------------------------------------------------------------------------------- LO1, LO2
def test_lo1_stiffness_from_twelve_numbers() -> None:
    rng, worst = np.random.default_rng(2), 0.0
    for _ in range(40):
        n = int(rng.integers(1, 12))
        a, t = rng.uniform(-90, 90, n), rng.uniform(0.05, 0.4, n)
        lam = Laminate(tuple(Ply(CFRP.stiffness, float(x), float(y)) for x, y in zip(a, t, strict=True)))
        ref = np.asarray(abd_matrix(lam.Qbar, lam.thicknesses))
        got = laminate_stiffness(lamination_parameters(a, t), CFRP.stiffness, float(t.sum()))
        h = float(t.sum())
        size = np.abs(ref[:3, :3]).max() * np.block([[np.full((3, 3), 1.0), np.full((3, 3), h)], [np.full((3, 3), h), np.full((3, 3), h * h)]])
        worst = max(worst, float((np.abs(got - ref) / size).max()))
    print("LO1", worst)
    assert worst <= 1e-13


def test_lo2_the_set_of_all_laminates() -> None:
    rng = np.random.default_rng(5)
    inside = max(distance_to_laminates(lamination_parameters([*a, *a[::-1]])) for a in rng.uniform(-90, 90, (20, 5)))
    # single components: ¼(ξᴬ + 1)³ − 1 ≤ ξᴰ ≤ ¼(ξᴬ − 1)³ + 1, reached by 0° and 90° plies in two blocks
    worst = 0.0
    for x in (-0.6, 0.1, 0.7):
        out, inn = (lamination_parameters([p, q, q, p], [f, 1 - f, 1 - f, f]) for p, q, f in
                    ((0.0, 90.0, 0.5 * (1 + x)), (90.0, 0.0, 0.5 * (1 - x))))
        worst = max(worst, abs(out.A[0] - x), abs(inn.A[0] - x), abs(out.D[0] - (0.25 * (x - 1) ** 3 + 1)),
                    abs(inn.D[0] - (0.25 * (x + 1) ** 3 - 1)))
        for s in (1.0, -1.0):                                              # the support function touches both ends
            lam = 3.0 * (0.5 * (1 - s * x)) ** 2
            v = support([-s * lam, 0, 0, 0], [s, 0, 0, 0], (0.0, 90.0), 2000)
            worst = max(worst, 1e-2 * abs(v - (s * (0.25 * (x - s) ** 3 + s) - s * lam * x)))
    zero = np.zeros(4)
    beyond = distance_to_laminates(LaminationParameters(np.array([0.5, -0.8, 0, 0]), zero, np.array([0.5, -0.8, 0, 0])))
    print("LO2 stacks", inside, "bounds", worst, "a point outside", beyond)
    assert inside <= 1e-3 and worst <= 1e-5 and beyond >= 0.05


# ------------------------------------------------------------------------------------------------- LO3 published problem
def _published(ratio: float) -> StackingSearch:
    """64 plies of graphite/epoxy, 0.127 mm, 0.508 m long, N_x = N_y = 1 N/m, stacks of 0₂, ±45, 90₂."""
    m = ElasticTensor.orthotropic(18.5e6 * PSI, 1.89e6 * PSI, 1.89e6 * PSI, 0.93e6 * PSI, 0.93e6 * PSI, 0.5e6 * PSI, 0.3, 0.3,
                                  0.45)
    return StackingSearch(Catalogue(Ply(m, 0.0, 0.127e-3), ((0.0, 0.0), (45.0, -45.0), (90.0, 90.0))), 16,
                          StackingRules(balanced=False), plate_check(0.508, 0.508 / ratio, [(1.0, 1.0, 1.0)]))


@pytest.mark.parametrize("ratio, published", [(1.0, 242823.1), (2.0, 695781.3)])
def test_lo3_the_best_of_43_million_sequences(ratio: float, published: float) -> None:
    s = _published(ratio)
    r = s.run()
    # every sequence: λ is the smallest of linear functions of the sums over the slots, split into two halves of eight
    c = [c for c in s.check(s.section(s.first()))[1]]
    part = np.array([np.einsum("skij,ij->sk", s.parts, x.G) / x.g for x in c])                       # (modes, 16, 3)
    idx = np.array(list(product(range(3), repeat=8)))
    a, b = (part[:, k][:, np.arange(8), idx].sum(-1) for k in (slice(0, 8), slice(8, 16)))           # (modes, 6561)
    best = 0.0
    for i in range(0, idx.shape[0], 81):
        low = np.full((81, idx.shape[0]), np.inf)
        for q in range(len(part)):
            np.minimum(low, a[q, i:i + 81, None] + b[q][None], out=low)
        best = max(best, float(low.max()))
    print("LO3", ratio, "margin", r.margin, "bound", r.bound, "mixtures", r.relaxed, "all", 3 ** 16, "sequences", best, r.half[::2])
    assert r.proven and abs(r.margin / best - 1) <= 1e-9 and abs(r.margin / published - 1) <= 1e-7
    assert -1e-12 <= r.relaxed / r.margin - 1 <= 1e-3


# ------------------------------------------------------------------------------------------------- LO4, LO5 rules
RULES = {"free": StackingRules(balanced=False), "balanced": StackingRules(),
         "workshop": StackingRules(True, 0.1, 2, 45.0, (45.0, -45.0)), "runs": StackingRules(True, 0.0, 3, None, None),
         "shares": StackingRules(True, 0.24, None, None, (0.0,))}


@pytest.mark.parametrize("name", RULES)
def test_lo4_rules_against_all_65536_sequences(name: str) -> None:
    rules, slots = RULES[name], 8
    s = StackingSearch(Catalogue(PLY, FOUR), slots, rules, plate_check(300.0, 170.0, [(60.0, 20.0, 1.0), (0.0, 50.0, 1.0)]))
    r = s.run()
    cuts = s.check(s.section(s.first()))[1]
    every = np.array(list(product(range(4), repeat=slots)))
    margin = np.min([(np.einsum("skij,ij->sk", s.parts, c.G)[np.arange(slots), every].sum(-1)) / c.g for c in cuts], axis=0)
    order = np.argsort(-margin)
    ang = np.array([v[0] for v in FOUR])
    best = next(k for k in order if not broken_rules(ang[every[k]], rules, s.catalogue.directions))
    print("LO4", name, r.half, r.margin, "all", margin[best], ang[every[best]], "mixtures", r.relaxed)
    assert r.proven and not r.broken and abs(r.margin / margin[best] - 1) <= 1e-9 and r.bound <= r.relaxed * (1 + 1e-9)


def _shell(n: int = 12) -> LaminatedShell:
    mesh = flat_rectangle(300.0, 200.0, n, 8)
    fix = held(mesh, {"left": (2, 3), "right": (2, 3), "bottom": (2, 4), "top": (2, 4)}) + [0, 1, 6 * n + 1]
    return LaminatedShell(mesh, StackingSearch(Catalogue(PLY, FOUR), 4, StackingRules(), plate_check(1, 1, [(1, 1, 1)])).section(
        [0, 1, 2, 3]), sorted(set(fix)))


def test_lo5_finite_elements_against_all_sequences() -> None:
    """Five slots with the twist coupling and the shear of the real laminates: buckling and frequency."""
    sh = _shell()
    check = shell_check(sh, [((-30.0, 0.0, 8.0), 1.0)], 100.0)
    rules = StackingRules(True, 0.0, 2, None, None)
    s = StackingSearch(Catalogue(PLY, FOUR), 5, rules, check)
    r = s.run()
    rows = []
    for k in product(range(4), repeat=5):
        if not broken_rules(s.angles(k), rules, s.catalogue.directions):
            rows.append((min(check(s.section(k))[0].values()), s.angles(k)))
    best = max(rows)
    print("LO5", r.half, r.margin, "bound", r.bound, "checked", r.checked, "of", len(rows), "best of all", best, r.margins)
    assert r.proven and r.checked < 0.25 * len(rows) and r.margin / best[0] - 1 >= -1e-3 and r.bound / best[0] - 1 >= -1e-3


def test_lo6_the_thinnest_laminate_and_the_price_of_whole_plies() -> None:
    sh, rules = _shell(), StackingRules(True, 0.1, 4, 45.0, (45.0, -45.0))
    check = shell_check(sh, [((-120.0, 0.0, 0.0), 1.5), ((0.0, 0.0, 90.0), 1.5)], 250.0)
    found, below = None, None
    for slots in range(6, 16):
        s = StackingSearch(Catalogue(PLY, FOUR), slots, rules, check)
        r = s.run(enough=1.0)
        if r.margin >= 1.0:
            found = r
            break
        assert r.bound < 1.0                                                           # no sequence of this length does it
        below = r
    assert found is not None and below is not None
    # again, without the search: rules ply by ply, requirements from a new shell with the final laminate
    new = _shell()
    margins, _ = shell_check(new, [((-120.0, 0.0, 0.0), 1.5), ((0.0, 0.0, 90.0), 1.5)], 250.0)(
        StackingSearch(Catalogue(PLY, FOUR), len(found.half), rules, check).section([FOUR.index((a,)) for a in found.half]))
    print("LO6", 2 * len(found.half), "plies", found.half, found.margins, "two plies fewer: at most", below.bound,
          "mixtures", found.relaxed)
    assert not broken_rules(found.half, rules, (0.0, 45.0, -45.0, 90.0)) and min(margins.values()) >= 1.0
    assert abs(min(margins.values()) / found.margin - 1) <= 1e-9 and len(found.half) == len(below.half) + 1


# ------------------------------------------------------------------------------------------------- LO7 steered fibres
def _panel(n: int = 16, cells: int = 4, side: float = 300.0) -> tuple[SteeredModel, np.ndarray]:
    mesh = flat_rectangle(side, side, n, n)
    fix = held(mesh, {"left": (2, 3), "right": (2, 3), "bottom": (2, 4), "top": (2, 4)}) + \
        [6 * k + i for k, x in enumerate(mesh.nodes) for i in (0, 1) if abs(x[i] - side / 2) < 1e-9]
    half = [SteeredLayer(CFRP, 0.25, "f", s) for s in (1.0, -1.0, -1.0, 1.0)]
    m = SteeredModel(mesh, half + half[::-1], AngleGrid((0.0, 0.0), (side, side), cells, cells), sorted(set(fix)))
    P = 100.0 * side
    return m, m.shell.line_load(mesh.node_sets["left"], (P, 0, 0)) + m.shell.line_load(mesh.node_sets["right"], (-P, 0, 0))


def test_lo7_curvature_of_the_paths() -> None:
    """The formula against the curvature of traced fibres, both signs; derivatives of the responses."""
    m, F = _panel(8, 3)
    p = np.random.default_rng(3).uniform(20, 70, m.space.dim)
    worst = 0.0
    for layer in (0, 1):
        for start in ((60.0, 50.0), (150.0, 160.0), (240.0, 90.0)):
            x = trace_path(m, p, start, layer, 0.25)
            d1, d2 = (x[2:] - x[:-2]) / 0.5, (x[2:] - 2 * x[1:-1] + x[:-2]) / 0.25 ** 2
            k = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
            q = x[1:-1]
            on = (np.abs(np.mod(q / 100.0 + 0.5, 1.0) - 0.5) > 0.01).all(axis=1)                      # away from the grid lines
            N, dN = m.grid.basis(q)
            s = [1.0, -1.0][layer]
            th, g = s * np.deg2rad(N @ p), s * np.deg2rad(dN @ p)
            worst = max(worst, float(np.abs(k - np.cos(th) * g[:, 0] - np.sin(th) * g[:, 1])[on].max()) / np.abs(k).max())
    study = laminate_study(m, F, LaminateMass(), [Constraint(Aggregated(TurningIndex(600.0), "pnorm", 10.0), 1.0), Constraint(
        BucklingRatio(1.0, 4), 1.0), Constraint(FrequencyRatio(50.0, 4), 1.0)], GCMMA())
    x = (p - m.lower) / (m.upper - m.lower)
    ev, fd = study.evaluate(x), _differences(study, x, 1e-4)[1:]
    err = np.abs(ev.dg - fd).max(axis=1) / np.abs(fd).max(axis=1)
    print("LO7 traced paths", worst, "derivatives", err)
    assert worst <= 1e-3 and err.max() <= 1e-6
    with pytest.raises(ValueError, match="ply by ply"):
        laminate_study(m, F, LaminateMass(), [Constraint(Aggregated(PlyIndex(), "pnorm", 10.0), 1.0)], GCMMA()).evaluate(x)


@pytest.mark.slow
def test_lo8_the_price_of_a_turning_radius() -> None:
    m, F = _panel()
    out: dict[float | None, tuple[float, float, float]] = {}
    start = np.full(m.space.dim, 0.5 + 40.0 / 180.0) + 0.02 * np.random.default_rng(1).normal(size=m.space.dim)
    for R in (None, 635.0):
        b = BucklingRatio(1.0, 4, 8.0)
        c = [Constraint(LaminateMass(), 1.0)]
        if R is not None:
            c.append(Constraint(Aggregated(TurningIndex(R), "pmean", 20.0, adaptive=0.5), 1.0))
        study = laminate_study(m, F, b, c, GCMMA())
        res = study.run(start, max_iter=80, tol=1e-5)
        p = np.asarray(study.interp(torch.tensor(np.asarray(res.x))))
        study.evaluate(np.asarray(res.x), gradients=False)
        out[R] = (float(b.last[0][0]), 1.0 / float(np.abs(m.curvature(p, 9)).max()), float(np.abs(m.divergence(p)).max()))
    straight = 0.0
    for a in np.arange(0.0, 91.0, 5.0):
        b = BucklingRatio(1.0, 4, 8.0)
        laminate_study(m, F, b, [Constraint(LaminateMass(), 1.0)], GCMMA()).evaluate((np.full(m.space.dim, a) + 90) / 180,
                                                                                    gradients=False)
        straight = max(straight, float(b.last[0][0]))
    free, held_ = out[None], out[635.0]
    print("LO8 factor, smallest radius, divergence: free", free, "with 635 mm", held_, "best straight fibres", straight,
          "price", 1 - held_[0] / free[0])
    assert held_[1] >= 0.98 * 635.0 and free[1] < 635.0 and straight * 0.999 <= held_[0] < free[0]


# ------------------------------------------------------------------------------------------------- LO9
def test_lo9_refusals_and_the_rule_checker() -> None:
    d: Sequence[float] = (0.0, 45.0, -45.0, 90.0)
    assert broken_rules([45, -45, 0, 90], StackingRules(True, 0.25, 2, 45.0, (45.0,)), d) == ["neighbours turned by 90°"]
    assert broken_rules([45, -45, 90, 0], StackingRules(True, 0.25, 1), d) == ["2 equal plies in a row"]
    assert not broken_rules([45, -45, 90, 0], StackingRules(True, 0.25, 1), d, middle=False)
    assert broken_rules([0, 45, 0, 90], StackingRules(True, 0.25, None, None, (45.0,)), d) == [
        "1 plies of +45° and 0 of −45°", "0 of 4 plies at -45°, less than 25%", "outer ply at 0°"]
    one = plate_check(100.0, 100.0, [(1.0, 0.0, 1.0)])
    with pytest.raises(ValueError, match="same number of plies"):
        Catalogue(PLY, ((0.0,), (45.0, -45.0)))
    with pytest.raises(ValueError, match="single plies"):
        StackingSearch(Catalogue(PLY, ((0.0, 0.0), (45.0, -45.0))), 4, StackingRules(max_run=4), one)
    for rules in (StackingRules(True, 0.25), StackingRules(max_run=1)):       # too few plies; the middle ply is doubled
        with pytest.raises(ValueError, match="satisfies the rules"):
            StackingSearch(Catalogue(PLY, FOUR), 3, rules, one).run()
    with pytest.raises(ValueError, match="does not compress"):
        plate_check(100.0, 100.0, [(-1.0, 0.0, 1.0)])(StackingSearch(Catalogue(PLY, FOUR), 2, StackingRules(), one).section([0, 0]))
    with pytest.raises(ValueError, match="buckling load or a frequency"):
        shell_check(_shell())
    with pytest.raises(ValueError, match="flat mesh"):
        mesh: Any = flat_rectangle(10.0, 10.0, 2, 2)
        mesh.nodes[0, 2] = 1.0
        SteeredModel(mesh, [SteeredLayer(CFRP, 0.25, "f")], AngleGrid((0.0, 0.0), (10.0, 10.0), 1, 1))
