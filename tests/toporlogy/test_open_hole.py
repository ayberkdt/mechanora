"""Notched strength of laminates and the first comparisons with measured data
(docs/foundations/prereg/SB5_measured_data.md, OH1-OH9, VO1-VO5)."""
from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.laminate import Laminate
from toporlogy.core.linear_elastic import ElasticTensor
from toporlogy.fem.mesh.interface import CohesiveProblem, InterfaceElements
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.open_hole import (OpenHole, OpenHoleResult, calibrate_flaw, calibrate_point, edge_strength,
                                          flaw_strength, layup_toughness, point_strength, strip_concentration, strip_mesh)
from toporlogy.optimization.measured_data import read_measured

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "examples" / "foundations" / "measured"
E, NU = 60e9, 0.3
QI = np.array([[E, NU * E, 0.0], [NU * E, E, 0.0], [0.0, 0.0, 0.5 * (1.0 - NU) * E]]) / (1.0 - NU ** 2)


# ------------------------------------------------------------------------------------------------ the solver
@pytest.mark.parametrize("ratio", [1.0 / 6.0, 0.2, 0.4])
def test_oh1_stress_concentration(ratio: float) -> None:
    s = OpenHole(QI, 6e-3, 6e-3 / ratio, first=2.5e-5, around=48).edge_concentration()
    print(f"OH1 d/w = {ratio:.3f}: {s:.4f}, handbook fit {strip_concentration(ratio):.4f}")
    assert abs(s / strip_concentration(ratio) - 1.0) <= 0.01


def two_halves(d: float, w: float, first: float) -> tuple[Mesh, InterfaceElements, dict[str, np.ndarray]]:
    """The strip of :func:`strip_mesh` and its mirror image, joined by interface elements."""
    m, line = strip_mesh(d, w, 2.0 * w, first)
    P, C, n = m.points, m.cells, m.n_nodes
    both = Mesh(np.vstack([P * [1.0, -1.0], P]), np.vstack([C[:, ::-1], C + n]), "Q4")
    faces = np.stack([line[:-1], line[1:]], axis=1)
    owner = {tuple(sorted(c[[0, 1]])): k for k, c in enumerate(C)}
    cen = P[C[[owner[tuple(sorted(f))] for f in faces]]].mean(axis=1)
    it = InterfaceElements(both, faces, faces + n, cen * [1.0, -1.0], cen)
    Q = both.points
    return both, it, {"side": np.flatnonzero(np.abs(Q[:, 0]) < 1e-12), "top": np.flatnonzero(Q[:, 1] > w - 1e-9),
                      "bottom": np.flatnonzero(Q[:, 1] < -w + 1e-9)}


def test_oh2_condensed_solver_against_the_general_one() -> None:
    d, w, N, G = 4e-3, 24e-3, 845.1e6, 49.65e3
    hole = OpenHole(QI, d, w, first=1e-4)
    k = 200.0 * N * N / G
    r = hole.solve(N, G, steps=10)
    mesh, it, b = two_halves(d, w, 1e-4)
    D = np.array([[QI[1, 1], QI[0, 1], 0.0], [QI[0, 1], QI[0, 0], 0.0], [0.0, 0.0, QI[2, 2]]])
    pb = CohesiveProblem(mesh, D, it, CohesiveLaw(k, N, N, G, G, 1.0))
    dofs = np.concatenate([2 * b["side"], 2 * b["bottom"] + 1, 2 * b["top"] + 1])
    peak, worst = int(r.stress.argmax()), 0.0
    use = [i for i in range(1, peak + 1) if r.displacement[i] > r.displacement[:i].max()]
    for i in use:
        end = r.displacement[i]
        s = pb.step((dofs, np.concatenate([np.zeros(len(b["side"])), np.full(len(b["bottom"]), -0.5 * end),
                                           np.full(len(b["top"]), 0.5 * end)])), tol=1e-11, max_iter=60)
        worst = max(worst, abs(float(s.reactions[2 * b["top"] + 1].sum()) / (0.5 * w) - r.stress[i]) / r.strength)
    print(f"OH2: {len(use)} loads up to the largest stress {r.strength / 1e6:.1f} MPa, difference {worst:.1e}")
    assert len(use) >= 10 and worst <= 1e-7


@lru_cache(maxsize=1)
def limits() -> tuple[float, float, int]:
    """Strength with a small toughness over the edge strength, with a large one over the net section, cells in the zone."""
    d, w, N = 6e-3, 36e-3, 800e6
    brittle = OpenHole(QI, d, w, first=1e-5, growth=1.08).solve(N, 1e-4 * N * N / E)           # E G/N² = 0.1 mm
    tough = OpenHole(QI, d, w).solve(N, 50.0 * N * N * d / E)
    a, b = brittle.strength / edge_strength(N, d, w), tough.strength / (N * (1.0 - d / w))
    print(f"OH3: brittle {a:.4f} of the edge strength ({brittle.cells} cells in the zone), tough {b:.4f} of the net section")
    return a, b, brittle.cells


@pytest.mark.xfail(strict=True, reason="pre-registered OH3 failed (24 Dec 2026): 0.9991 of the edge strength; the lower bound "
                   "1 left no room for the accuracy of the edge stress, which is 0.5 to 1 % (OH1)")
def test_oh3_limits_of_the_toughness() -> None:
    a, b, cells = limits()
    assert 1.0 <= a <= 1.10 and 0.98 <= b <= 1.0 and cells >= 5


def test_oh3b_post_hoc_limits_with_the_accuracy_of_the_edge_stress() -> None:
    a, b, cells = limits()
    assert 0.99 <= a <= 1.10 and 0.98 <= b <= 1.0 and cells >= 5
    with pytest.raises(ValueError, match="do not resolve"):
        OpenHole(QI, 6e-3, 36e-3, first=5e-5).solve(800e6, 1e-4 * 800e6 ** 2 / E)


def test_oh4_similar_strips_have_the_same_strength() -> None:
    a = OpenHole(QI, 4e-3, 24e-3, first=4e-5).solve(800e6, 40e3)
    b = OpenHole(QI, 12e-3, 72e-3, first=12e-5).solve(800e6, 120e3)
    print(f"OH4: {abs(a.strength / b.strength - 1):.1e}")
    assert abs(a.strength / b.strength - 1.0) <= 1e-8


def test_oh5_numerical_choices() -> None:
    base = OpenHole(QI, 6e-3, 36e-3).solve(845.1e6, 49.65e3)
    k = 200.0 * 845.1e6 ** 2 / 49.65e3
    other = {"half the cell size": OpenHole(QI, 6e-3, 36e-3, first=2.5e-5, growth=1.025, around=56).solve(845.1e6, 49.65e3),
             "twice the steps": OpenHole(QI, 6e-3, 36e-3).solve(845.1e6, 49.65e3, steps=120),
             "four times the penalty": OpenHole(QI, 6e-3, 36e-3).solve(845.1e6, 49.65e3, penalty=4.0 * k),
             "twice the length": OpenHole(QI, 6e-3, 36e-3, 144e-3).solve(845.1e6, 49.65e3)}
    for name, r in other.items():
        print(f"OH5 {name}: {100 * (r.strength / base.strength - 1):+.3f} %")
        assert abs(r.strength / base.strength - 1.0) <= 5e-3
    assert base.complete and base.cells >= 10


@lru_cache(maxsize=1)
def ply() -> ElasticTensor:
    p = read_measured(DATA / "im7_8552_ply_camanho_2007")
    E1, E2, G12, nu = (p.value(k) for k in ("E1", "E2", "G12", "nu12"))
    return ElasticTensor.orthotropic(E1, E2, E2, G12, G12, 3.0e9, nu, nu, 0.45)              # 23 does not enter A


SET1, SET2 = [90, 0, 45, -45] * 3 + [-45, 45, 0, 90] * 3, [45, 90, -45, 0] * 4 + [0, -45, 90, 45] * 4


@lru_cache(maxsize=4)
def stiffness(which: int) -> np.ndarray:
    lam = Laminate.from_angles(ply(), SET1 if which == 1 else SET2, 0.131e-3 if which == 1 else 0.125e-3)
    return np.asarray(lam.A) / lam.thickness


def toughness(which: int, fibre: float | None = None) -> tuple[float, float]:
    p = read_measured(DATA / "im7_8552_ply_camanho_2007")
    return layup_toughness(SET1 if which == 1 else SET2, p.value("G_fibre_tension") if fibre is None else fibre,
                           p.value("G_opening"), p.value("G_sliding"))


@lru_cache(maxsize=16)
def hole(which: int, d: float, w: float) -> OpenHole:
    return OpenHole(stiffness(which), d, w, 2.0 * w if which == 1 else 20.0 * d)


def test_oh6_the_prototype_again() -> None:
    """P13 solved the same equations with the general solver, load steps of 2 % and a penalty of 1e15 Pa/m."""
    old = json.loads((ROOT / "docs/advanced_mechanics_materials_research/prototypes/results/p13_open_hole_against_tests.json")
                     .read_text(encoding="utf-8"))
    N, worst = 845.1e6, 0.0
    lo, hi = toughness(1)
    assert abs(lo / old["G_kJm2"]["low"] / 1e3 - 1.0) <= 1e-9 and abs(hi / old["G_kJm2"]["high"] / 1e3 - 1.0) <= 1e-9
    for row in old["holes"]:
        d = row["d_mm"] * 1e-3
        for G, key in ((lo, "C_low_MPa"), (hi, "C_high_MPa")):
            s = hole(1, d, 6.0 * d).solve(N, G).strength / 1e6
            worst = max(worst, abs(s / row[key] - 1.0))
            print(f"OH6 d = {row['d_mm']} mm, {key}: {s:.2f}, prototype {row[key]:.2f}")
        assert abs(edge_strength(N, d, 6.0 * d) / 1e6 / row["A_edge_MPa"] - 1.0) <= 1e-9
    a0 = calibrate_point(N, 6e-3, 36e-3, 438.7e6)
    assert abs(a0 * 1e3 / old["a0_mm"] - 1.0) <= 1e-9
    print(f"OH6: {worst:.1e}; point-stress distance {a0 * 1e3:.4f} mm")
    assert worst <= 5e-3


def test_oh7_closed_forms() -> None:
    N, d, w = 800e6, 6e-3, 36e-3
    assert abs(point_strength(N, d, w, 0.0) / edge_strength(N, d, w) - 1.0) <= 1e-14
    assert abs(point_strength(N, d, 1e3 * d, 1e3 * d) / N - 1.0) <= 2e-3                                    # far from the hole
    # one long crack through the hole: intensity factor 1; a short one at the edge: 3 times that of an edge crack, 1.1215
    assert abs(flaw_strength(N, 1e-9, 1.0, 1e-3) / N - 1.0) <= 1e-3
    assert abs(N / flaw_strength(N, d, 1e3 * d, 1e-12) - 3.0 * 1.1215) <= 3e-3 * 3.36
    assert strip_concentration(0.0) == 3.0 and strip_concentration(0.0, 4.1) == pytest.approx(4.1)
    for cal, use in ((calibrate_point, point_strength), (calibrate_flaw, flaw_strength)):
        a = cal(N, d, w, 420e6)
        assert abs(use(N, d, w, a) / 420e6 - 1.0) <= 1e-12
        with pytest.raises(ValueError, match="no length"):
            cal(N, d, w, 100e6)


def test_oh8_toughness_of_a_layup() -> None:
    Gf, G1, G2 = 80e3, 0.3e3, 0.8e3
    assert layup_toughness([0], Gf, G1, G2) == (Gf, Gf)
    assert layup_toughness([90], Gf, G1, G2) == (G1, G1)
    lo, hi = layup_toughness([90, 0, 45, -45], Gf, G1, G2)
    assert lo == pytest.approx((G1 + Gf + 2 * G2) / 4, rel=1e-14)
    assert hi == pytest.approx((G1 + Gf + 2 * G2 + 2 * Gf * math.sqrt(0.5)) / 4, rel=1e-14)
    assert layup_toughness([135, 180, 225], Gf, G1, G2) == pytest.approx(layup_toughness([-45, 0, 45], Gf, G1, G2))
    with pytest.raises(ValueError):
        layup_toughness([], Gf, G1, G2)


def test_oh9_refusals() -> None:
    for args in ((6e-3, 5e-3), (0.0, 36e-3), (6e-3, 36e-3, 36e-3)):
        with pytest.raises(ValueError):
            OpenHole(QI, *args)
    A = QI.copy()
    A[0, 2] = A[2, 0] = 0.1 * E
    with pytest.raises(ValueError, match="coupling"):
        OpenHole(A, 6e-3, 36e-3)


# ------------------------------------------------------------------------------------------------ against tests
@lru_cache(maxsize=2)
def comparison(which: int) -> dict[float, dict[str, float]]:
    """diameter → measured mean and scatter, five estimates and the scatter of the cohesive one from its inputs [Pa]."""
    first, second = (read_measured(DATA / f"im7_8552_open_hole_{k}") for k in ("camanho_2007", "wisnom_2010"))
    data = first if which == 1 else second
    N = float(data.column("strength", "input")[0])
    N1, (cal,) = float(first.column("strength", "input")[0]), first.rows("calibration")
    d1, w1, s1 = (float(first.column(k)[cal]) for k in ("diameter", "width", "strength"))
    point, flaw = calibrate_point(N1, d1, w1, s1), calibrate_flaw(N1, d1, w1, s1)
    cvN = float(second.column("cv", "input")[0])                   # the first paper prints none: that of the second
    p = read_measured(DATA / "im7_8552_ply_camanho_2007")
    Gf, i = p.value("G_fibre_tension"), p.text("quantity").index("G_fibre_tension")
    cvG = float(p.column("sd")[i]) / Gf
    lo, hi = toughness(which)
    out = {}
    for row in data.rows():
        d, w, mean = (float(data.column(k)[row]) for k in ("diameter", "width", "strength"))
        if d == 0.0:
            continue
        sd = float(data.column("sd")[row]) if which == 1 else mean * float(data.column("cv")[row])
        h = hole(which, d, w)
        high = h.solve(N, hi).strength
        dN = (h.solve(N * (1.0 + cvN), hi).strength - h.solve(N * (1.0 - cvN), hi).strength) / 2.0
        dG = (h.solve(N, toughness(which, Gf * (1.0 + cvG))[1]).strength
              - h.solve(N, toughness(which, Gf * (1.0 - cvG))[1]).strength) / 2.0
        out[d] = {"measured": mean, "sd": sd, "edge": edge_strength(N, d, w), "point": point_strength(N, d, w, point),
                  "flaw": flaw_strength(N, d, w, flaw), "low": h.solve(N, lo).strength, "high": high,
                  "model sd": math.hypot(dN, dG)}
    return out


MODELS = ("edge", "point", "flaw", "low", "high")


def test_vo1_table() -> None:
    for which, name in ((1, "Camanho 2007, [90/0/45/-45]3s"), (2, "Wisnom 2010, [45/90/-45/0]4s")):
        print(f"VO1 {name}\n{'d mm':>7s}{'test':>8s}{'sd':>6s}" + "".join(f"{m:>17s}" for m in MODELS) + f"{'2 s':>8s}")
        rows = comparison(which)
        for d, r in rows.items():
            band = 2.0 * math.hypot(r["sd"], r["model sd"])
            print(f"{1e3 * d:7.3f}{r['measured'] / 1e6:8.1f}{r['sd'] / 1e6:6.1f}" + "".join(
                f"{r[m] / 1e6:8.1f} ({100 * (r[m] / r['measured'] - 1):+5.1f}%)" for m in MODELS) + f"{band / 1e6:8.1f}")
        err = {m: float(np.mean([abs(r[m] / r["measured"] - 1.0) for r in rows.values()])) for m in MODELS}
        print("VO1 mean absolute error: " + ", ".join(f"{m} {100 * e:.1f} %" for m, e in err.items()))
        assert all(r[m] > 0.0 for r in rows.values() for m in MODELS)


def test_vo2_the_tests_lie_between_the_two_toughness_values() -> None:
    for r in comparison(2).values():
        assert r["low"] - 2.0 * r["sd"] <= r["measured"] <= r["high"] + 2.0 * r["sd"]


def test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage() -> None:
    d, r = max(comparison(2).items())
    assert d == pytest.approx(25.4e-3)
    assert abs(r["high"] - r["measured"]) <= 2.0 * math.hypot(r["sd"], r["model sd"])


SMALLEST = pytest.param(3.175, marks=pytest.mark.xfail(strict=True, reason="pre-registered VO4 failed on the first run (24 "
                        "Dec 2026), as expected there: +9.5 % (45.6 MPa against a band of 40.8 MPa); the paper reports "
                        "pull-out for the small specimens, which the straight crack does not have"))


@pytest.mark.parametrize("d", [SMALLEST, 6.35, 12.7])
def test_vo4_smaller_holes_agree_as_well(d: float) -> None:
    r = comparison(2)[min(comparison(2), key=lambda x: abs(x - 1e-3 * d))]
    assert abs(r["high"] - r["measured"]) <= 2.0 * math.hypot(r["sd"], r["model sd"])


@pytest.mark.xfail(strict=True, reason="pre-registered VO5 failed on the first run (24 Dec 2026): the lengths calibrated on "
                   "the 6 mm hole of [90/0/45/-45]3s overestimate the 3.175 mm hole of [45/90/-45/0]4s by 24 %")
def test_vo5_calibrated_lengths_carry_over_to_the_other_layup() -> None:
    for r in comparison(2).values():
        assert abs(r["point"] / r["measured"] - 1.0) <= 0.15 and abs(r["flaw"] / r["measured"] - 1.0) <= 0.15


def test_result_type() -> None:
    r = hole(1, 6e-3, 36e-3).solve(845.1e6, 49.65e3)
    assert isinstance(r, OpenHoleResult) and r.stress.max() == r.strength and r.opening[0] == r.stress[0] == 0.0
    assert (np.diff(r.opening) > 0.0).all() and 0.0 < r.zone < 18e-3


def test_vo6_post_hoc_the_card_holds_these_comparisons() -> None:
    """Added after run 1: what the card of the ply says about this comparison is what the calculation gives today."""
    import yaml

    from toporlogy.optimization.material_cards import load_material_card
    card = load_material_card(yaml.safe_load((ROOT / "examples/foundations/materials2/im7_8552_lamina.yaml")
                                             .read_text(encoding="utf-8")))
    rows = list(comparison(2).values())
    assert len(card.comparisons) == len(rows) == 4 and all(c.preregistered for c in card.comparisons)
    for c, r in zip(card.comparisons, rows, strict=True):
        band = 2.0 * math.hypot(r["sd"], r["model sd"])
        assert abs(c.predicted - r["high"] / 1e6) <= 0.5 and abs(c.band - band / 1e6) <= 0.1
        assert c.measured == pytest.approx(r["measured"] / 1e6)
    assert [c.inside for c in card.comparisons] == [False, True, True, True]
    assert abs(card.model.E1 / 171.42e9 - 1.0) <= 1e-12 and card.label == "with assumptions"
