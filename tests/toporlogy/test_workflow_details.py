"""What a detail is worth to a calculation (docs/foundations/prereg/GP_G5b_details.md)."""
from __future__ import annotations

import json
from dataclasses import replace
from functools import cache
from typing import Any

import numpy as np
import pytest
from _cad_samples import needs_cad
from _detail_cases import GOALS, RESOLVED, answers, details_of, left_out, model_of

from toporlogy.core.fatigue import basquin_life

PARTS = ("angle", "channel", "plate", "tube")
WHOLE = 0.0005
needs = [needs_cad, pytest.mark.cad, pytest.mark.gmsh, pytest.mark.slow,
         pytest.mark.skipif(not RESOLVED.is_file(), reason="the resolved models were not solved")]


def test_wd1_the_two_estimates_and_the_truth_for_the_work_of_the_loads() -> None:
    rng = np.random.default_rng(20261229)

    def spd(n: int, rank: int, size: float) -> np.ndarray:
        q = rng.standard_normal((n, rank))
        return np.asarray(size * q @ q.T / rank)
    seen = [0, 0, 0]
    for trial in range(400):
        n = int(rng.integers(3, 12))
        rest, bare = spd(n, int(rng.integers(1, n + 1)), 1.0) + 1e-3 * np.eye(n), spd(n, n + 2, 1.0)
        kind = trial % 3
        plus, minus = spd(n, 2, rng.uniform(0.01, 3.0)), rng.uniform(0.05, 0.95) * bare
        D = plus if kind == 0 else -minus if kind == 1 else plus - 0.5 * minus
        u0 = rng.standard_normal(n)
        first = -float(u0 @ D @ u0)
        truth = first + float(D @ u0 @ np.linalg.solve(bare + D + rest, D @ u0))
        second = first + float(D @ u0 @ np.linalg.solve(bare + rest, D @ u0))
        # the truth by its definition: the forces of the rest and of the real piece balance the load
        f = (bare + rest) @ u0
        assert truth == pytest.approx(f @ np.linalg.solve(bare + D + rest, f) - f @ u0, rel=1e-6, abs=1e-6)
        small = 1e-9 * (abs(first) + abs(second) + abs(truth))
        assert first <= truth + small and first <= second + small
        if kind == 0:
            assert truth <= second + small
        elif kind == 1:
            assert second <= truth + small
        seen[kind] += 1
    assert min(seen) > 130


@cache
def resolved() -> dict[str, Any]:
    return dict(json.loads(RESOLVED.read_text(encoding="utf-8")))


def truth(name: str, key: str, goal: str) -> tuple[float, float, float]:
    """Change of a goal by a detail, its noise, and the value of the bare part."""
    m = resolved()[name]["models"]
    coarse, fine = (m[key][i][goal] - m["bare"][i][goal] for i in (0, 1))
    return fine, abs(fine - coarse), m["bare"][1][goal]


@cache
def estimated(name: str) -> tuple[Any, ...]:
    """The case, its features, the bare part, a coarse solution of it, the goals and the worth of the details."""
    from toporlogy.cad.simplify import simplify
    from toporlogy.workflow.details import worth
    from toporlogy.workflow.meshing import mesh_part
    case = details_of(name)
    found, ids = left_out(case)
    bare = simplify(found, ids)
    m = model_of(mesh_part(bare.part, 1.6 * case.size).mesh, case.along)
    s, goals, _ = answers(m, case.along)
    return case, found, bare, s, goals, worth(found, bare, s, goals, case="load")


def of_pairs() -> list[tuple[str, int, str, float, float, float, float, float]]:
    """(part, feature, goal, second estimate, doubt, truth, noise, value) of the 28 pairs."""
    out = []
    for name in PARTS:
        for w in estimated(name)[-1]:
            assert w.why_not is None, w
            for g in GOALS:
                t, noise, value = truth(name, str(w.feature), g)
                out.append((name, w.feature, g, w.changes[g], w.doubt(g), t, noise, value))
    return out


class TestAgainstResolvedModels:
    pytestmark = needs

    def test_wd2_the_estimate(self) -> None:
        rows = of_pairs()
        assert len(rows) == 28
        for name, i, g, e, d, t, noise, v in rows:
            print(f"{name:8s} {i} {g:9s} estimate {100 * e / v:+7.3f} % doubt {100 * d / abs(v):6.3f} % truth "
                  f"{100 * t / v:+7.3f} % noise {100 * noise / abs(v):6.3f} %")
        bad = [r for r in rows if abs(r[3] - r[5]) > 0.25 * abs(r[5]) + WHOLE * abs(r[7]) + r[6]]
        assert not bad
        assert not [r for r in rows if abs(r[5]) > 1e-3 * abs(r[7]) and r[3] * r[5] <= 0.0], "the wrong sign"

    def test_wd3_the_doubt(self) -> None:
        rows = of_pairs()
        within = [abs(e - t) <= d + WHOLE * abs(v) + noise for *_, e, d, t, noise, v in rows]
        print("within the doubt:", sum(within), "of", len(within))
        assert sum(within) >= 0.7 * len(within)

    def test_wd4_wd5_stress_and_life_at_the_detail(self) -> None:
        for name in PARTS:
            for w in estimated(name)[-1]:
                fine = resolved()[name]["models"][str(w.feature)][1][f"stress {w.feature}"]
                a, b = (basquin_life(s, 900.0, -0.1).cycles[0] for s in (w.stress, fine))
                print(f"{name:8s} {w.feature} stress {w.stress:.2f} resolved {fine:.2f} ({w.stress / fine - 1:+.1%}) "
                      f"life {a / b:.2f}")
                assert w.stress == pytest.approx(fine, rel=0.08)
                assert 1 / 2.2 < a / b < 2.2

    def test_wd6_two_details_together(self) -> None:
        for name in ("angle", "channel", "plate"):
            for g in GOALS:
                t, noise, v = truth(name, "all", g)
                e = sum(w.changes[g] for w in estimated(name)[-1])
                print(f"{name:8s} {g:9s} sum {100 * e / v:+7.3f} % truth {100 * t / v:+7.3f} %")
                assert abs(e - t) <= 0.25 * abs(t) + WHOLE * abs(v) + noise

    def test_wd7_the_criterion_decides_as_resolved_models_would(self) -> None:
        asked = 0
        for name in PARTS:
            for w in estimated(name)[-1]:
                stress = resolved()[name]["models"][str(w.feature)][1][f"stress {w.feature}"]
                share = max(abs(truth(name, str(w.feature), g)[0] / truth(name, str(w.feature), g)[2]) for g in GOALS)
                for change, top in ((0.002, 1e9), (0.01, 60.0), (0.05, 30.0)):
                    if min(abs(share / change - 1.0), abs(stress / top - 1.0)) < 0.15:
                        continue
                    asked += 1
                    assert w.small(change, top) == (share < change and stress < top), (name, w, change, top)
        print("decisions:", asked)
        assert asked >= 14
        angle = {w.kind: w for w in estimated("angle")[-1]}
        fine = resolved()["angle"]["models"]["all"][1]
        i, j = resolved()["angle"]["features"]
        assert fine[f"stress {i}"] > fine[f"stress {j}"], "the fillet is where the part breaks"
        limit = 0.9 * fine[f"stress {i}"]
        assert not angle["fillet"].small(0.5, limit) and angle["through hole"].small(0.5, limit)

    def test_wd8_the_budget_adds_up(self) -> None:
        from toporlogy.workflow.details import detail_budget, worth
        from toporlogy.workflow.meshing import mesh_part
        case, found, bare, *_ = estimated("angle")
        m = model_of(mesh_part(bare.part, 9.0).mesh, case.along)
        s, goals, value = answers(m, case.along)
        b = detail_budget(s, goals[0], worth(found, bare, s, goals[:1], case="load"))
        size = {q.source: q.size for q in b.shares}
        models = resolved()["angle"]["models"]
        lost, noise, _ = truth("angle", "all", "tip")
        mesh = value["tip"] - models["bare"][1]["tip"]
        whole = value["tip"] - models["all"][1]["tip"]
        print(f"cells {m.mesh.n_cells} geometry {size['geometry']:.3e} ({abs(lost):.3e}) discretization "
              f"{size['discretization']:.3e} ({abs(mesh):.3e}) algebraic {size['algebraic']:.1e} total {b.total:.3e} "
              f"({abs(whole):.3e})")
        assert size["geometry"] == pytest.approx(abs(lost), abs=0.25 * abs(lost) + noise)
        assert 0.5 < size["discretization"] / abs(mesh) < 2.0
        assert b.total == pytest.approx(size["geometry"] + size["discretization"] + size["algebraic"])
        assert b.total > 0.75 * abs(whole)
        assert b.unknown == ("time steps", "input", "measurement", "model form")


@needs_cad
@pytest.mark.cad
@pytest.mark.gmsh
def test_wd9_no_estimate_where_there_is_none() -> None:
    from _cad_samples import box, cut, rod

    from toporlogy.cad.features import find_features
    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    from toporlogy.cad.simplify import simplify
    from toporlogy.fem.mesh.goals import mean_displacement
    from toporlogy.fem.mesh.model import Elastic, ElasticModel
    from toporlogy.workflow.details import detail_budget, worth
    from toporlogy.workflow.meshing import mesh_part
    K = occ()
    part = cad_part(cut(K, box(K, 120, 30, 6), rod(K, 2.0, 20, (8, 15, -5)), rod(K, 2.0, 20, (60, 15, -5)),
                        rod(K, 2.0, 20, (113, 15, -5))), "bar")
    part = part.named({f.id: {0.0: "root", 120.0: "tip"}[round(f.centre[0], 6)] for f in part.faces
                       if round(f.centre[0], 6) in (0.0, 120.0)})
    found = find_features(part)
    bare = simplify(found, [0, 1, 2])
    pm = mesh_part(bare.part, 6.0)
    steel = Elastic(E=210e3, nu=0.3, rho=7.85e-9)

    def solved(m: Any) -> tuple[Any, Any]:
        s = m.fix("root").force("tip", (0.0, 0.0, -10.0)).solve()
        return s, replace(mean_displacement(m, "tip", "z"), name="tip")
    s, goal = solved(ElasticModel(pm.mesh, steel))
    w = worth(found, bare, s, [goal])
    where = [found.items[q.feature].place[0] for q in w]
    for q, x in zip(w, where, strict=True):
        if abs(x - 60.0) < 1e-6:
            assert q.why_not is None and q.small(0.5, 1e9) and not q.small(1e-9, 1e9) and not q.small(0.5, 1e-9)
        else:
            assert q.why_not is not None and "load or a support" in q.why_not and not q.small(1e9, 1e9)
            assert "no estimate" in str(q)
    b = detail_budget(s, goal, w)
    assert "geometry" in b.unknown and b.verdict(upper=1e9)[0] == "UNVERIFIED"
    s, goal = solved(ElasticModel(pm.mesh, steel).gravity((0.0, 0.0, -9810.0)))
    assert all("per volume" in str(q.why_not) for q in worth(found, bare, s, [goal]))
    small = cad_part(cut(K, box(K, 12, 12, 6), rod(K, 2.0, 20, (6, 6, -5))), "block")
    got = find_features(small)
    none = simplify(got, [0])
    m = ElasticModel(mesh_part(none.part, 4.0).mesh, steel)
    m.fix(lambda x: x[:, 0] < 1e-9).force(lambda x: x[:, 0] > 12.0 - 1e-9, (0.0, 0.0, -10.0))
    assert "holds the whole part" in str(worth(got, none, m.solve())[0].why_not)
    with pytest.raises(ValueError, match="two goals of one name"):
        s, goal = solved(ElasticModel(pm.mesh, steel))
        worth(found, bare, s, [goal, goal])
    m = ElasticModel(pm.mesh, replace(steel, alpha=1.2e-5))
    m.fix("root").temperature(50.0)
    with pytest.raises(ValueError, match="warm"):
        worth(found, bare, m.solve())
