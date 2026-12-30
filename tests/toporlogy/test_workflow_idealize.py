"""The simplest model that is good enough (docs/foundations/prereg/GP_G6d_idealization.md)."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from _cad_samples import cad_test

from toporlogy.fem.mesh.model import Elastic
from toporlogy.workflow.idealize import BEAM, CASES, SHELL, WEIGHTS, Question, answer_by, expected, simplest

HERE = Path(__file__).resolve().parents[2] / "docs" / "olcumler"
STEEL = Elastic(E=210e3, nu=0.3, rho=7.85e-9)


def test_im1_ranges() -> None:
    w = {"beam": (0.0, 1.0, 0.0, 0.0, 0.0, 0.0)}["beam"]
    r = {g: {**dict.fromkeys(BEAM, 0.0), "held ends": d} for g, d in (("tip", 0.2), ("f1", 0.3), ("f2", 1.5), ("f3", 0.0))}
    got = expected("beam", {"tip": 10.0, "f1": 100.0, "f2": 200.0, "f3": 300.0}, r, w)
    assert got["tip"] == pytest.approx((8.0, 12.0), rel=1e-12)
    low = sorted((100 / math.sqrt(1.3), 200 / math.sqrt(2.5), 300.0))
    high = sorted((100 / math.sqrt(0.7), math.inf, 300.0))
    for k in range(3):
        assert got[f"f{k + 1}"] == pytest.approx((low[k], high[k]), rel=1e-12)
    # the second mode is worth nothing: the second frequency of the part lies between its lower end and the third mode
    assert got["f2"][0] == pytest.approx(200 / math.sqrt(2.5)) and got["f2"][1] == 300.0
    for kind, names in (("beam", BEAM), ("shell", SHELL)):
        assert len(WEIGHTS[kind]) == len(names) and min(WEIGHTS[kind]) >= 0.0
        d = expected(kind, {"a": 1.0}, {"a": {**dict.fromkeys(names, 0.0), "always": 1.0}})["a"]
        assert d == pytest.approx((1 - WEIGHTS[kind][0], 1 + WEIGHTS[kind][0]), rel=1e-12)


def judged(name: str) -> dict[str, np.ndarray]:
    """{kind: rows (error, doubt, 1 inside)} of a file of the example."""
    out: dict[str, list[tuple[float, float, float]]] = {"beam": [], "shell": []}
    for x in json.loads((HERE / name).read_text(encoding="utf-8")):
        for kind, a in x.get("answers", {}).items():
            if "values" not in a:
                continue
            r = expected(kind, {**a["values"], **a["more"]}, a["reasons"])
            for g, v in a["values"].items():
                t = x["solid"][g]
                out[kind].append((abs(t / v - 1), max(r[g][1] / v - 1, 1 - r[g][0] / v), float(r[g][0] <= t <= r[g][1])))
    return {k: np.array(v) for k, v in out.items()}


def ranks(v: np.ndarray) -> np.ndarray:
    return np.argsort(np.argsort(v))


def table(name: str) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for kind, R in judged(name).items():
        err, doubt = R[:, 0], R[:, 1]
        t = {tol: (int((doubt <= tol).sum()), int((err[doubt <= tol] > tol).sum()), float(err[doubt <= tol].max(initial=0.0))) for tol in (0.02, 0.05, 0.1)}
        out[kind] = {"answers": len(R), "inside": float(R[:, 2].mean()), "correlation": float(np.corrcoef(ranks(doubt), ranks(err))[0, 1]), "accepted": t}
        print(name, kind, f"{len(R)} answers, inside {R[:, 2].mean():.3f}, rank correlation {out[kind]['correlation']:.2f}, largest error {err.max():.3f};",
              "; ".join(f"within {tol:.0%}: {n} accepted ({int((err <= tol).sum())} are that good), {bad} wrong, worst {worst:.3f}" for tol, (n, bad, worst) in t.items()))
    return out


def test_im_training_parts() -> None:
    t = table("GP_G6d_training.json")
    assert sum(1 for _ in json.loads((HERE / "GP_G6d_training.json").read_text(encoding="utf-8"))) == CASES
    assert t["beam"]["inside"] == pytest.approx(0.946, abs=0.005) and t["shell"]["inside"] == pytest.approx(0.973, abs=0.005)


@pytest.mark.parametrize("name", ["GP_G6d_held_back.json", "GP_G6d_unseen.json"])
def test_im2_im3_held_back(name: str) -> None:
    """Parts of the same families (seed 4), and of four that the fit has never seen (seed 1001)."""
    t = table(name)
    for kind in ("beam", "shell"):
        q = t[kind]
        assert q["inside"] >= 0.88, (kind, q)
        for tol, (n, bad, worst) in q["accepted"].items():
            assert bad <= 0.05 * n and worst <= 2 * tol, (kind, tol, q)


@pytest.mark.parametrize(("kind", "least"), [("beam", 0.6), ("shell", 0.4)])
def test_im4_the_doubt_orders_the_errors(kind: str, least: float) -> None:
    assert table("GP_G6d_held_back.json")[kind]["correlation"] >= least


def test_im5_the_rounds_before() -> None:
    """What the first two rounds said, with the weights of today: reported."""
    for name in ("GP_G6d_first_held_back.json", "GP_G6d_second_held_back.json", "GP_G6d_second_unseen.json"):
        assert table(name)["beam"]["answers"] > 0


@cad_test
@pytest.mark.gmsh
def test_im6_the_choice() -> None:
    from _cad_samples import box, cut

    from toporlogy.cad.kernel import occ
    from toporlogy.cad.model import cad_part
    K = occ()

    def ended(shape: Any, name: str, L: float) -> Any:
        p = cad_part(shape, name)
        ends = {at: next(f.id for f in p.faces if f.kind == "plane" and abs(abs(f.form.axis[2]) - 1) < 1e-9 and abs(f.centre[2] - at) < 1e-6) for at in (0.0, L)}
        return p.named({ends[0.0]: "root", ends[L]: "tip"})
    bar = ended(box(K, 8, 12, 260), "bar", 260)
    channel = ended(cut(K, box(K, 40, 50, 220), box(K, 40, 44, 220, (3, 3, 0))), "channel", 220)
    block = ended(box(K, 40, 50, 60), "block", 60)
    for part, F, tol, size, want in ((bar, (0, 50, 0), 0.05, 5.0, "beam"), (channel, (0, 50, 0), 0.05, 6.0, "shell"), (block, (0, 50, 0), 0.03, 12.0, "solid")):
        q = Question(("root",), {"tip": [("tip", F)]}, 1)
        c = simplest(part, STEEL, q, tol, size)
        print(part.name, c.kind, c.answer.values, c.answer.doubt, c.tried)
        assert c.kind == want and len(c.tried) == ("beam", "shell", "solid").index(want)
        if want == "solid":
            assert c.answer.doubt is None
            continue
        t = answer_by("solid", part, STEEL, q, size / 2 if want == "beam" else size)
        for g, v in c.answer.values.items():
            assert abs(t.values[g] / v - 1) <= tol, (part.name, g, v, t.values[g])
    with pytest.raises(ValueError, match="no kind of model is good enough: beam: "):
        simplest(channel, STEEL, Question(("root",), {"tip": [("tip", (0, 50.0, 0))]}, 1), 0.02, 6.0, kinds=("beam",))
