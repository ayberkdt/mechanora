"""VD: six demonstrators (preregistration: docs/foundations/prereg/FD_V08_demonstrators.md; examples/demonstrators). Their targets are judged in
their own reports, which are kept in docs/foundation_plan/demos; here: that a report does not flatter, that no target was moved after the run,
and that the reduced size gives the same in another environment."""
from __future__ import annotations

import hashlib
import json
import math
import runpy
import sys
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[2]
HERE, KEPT = ROOT / "examples" / "demonstrators", ROOT / "docs" / "foundation_plan" / "demos"
NAMES = sorted(p.stem for p in HERE.glob("*.yaml"))
sys.path.insert(0, str(HERE))
import common  # noqa: E402

SEARCHED = {"a_equipment_support": ("lighter", "baseline", "designs looked at", "thickness", "height"), "f_optimized_bracket": ("",)}
"""Numbers that come out of a search, by the beginning of their names."""
ENDS_BY_COUNT = ("f_optimized_bracket",)
"""Designs whose run stops by its number of iterations: with other versions of NumPy and SciPy it stops at another design."""


def one(tmp_path: Path, targets: str, values: dict[str, tuple[Any, ...]], monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    (tmp_path / "x.yaml").write_text(f"title: x\npart: {{E: 70.0e9, name: 1.0e9x}}\nsizes: {{full: {{}}, reduced: {{}}}}\nassumed: [a]\nopen: [b]\ntargets:\n{targets}")
    monkeypatch.setattr(common, "HERE", tmp_path)
    d = common.Demonstrator("x", out=tmp_path / "out")
    for k, v in values.items():
        d.put(k, v[0], "m", error=v[1] if len(v) > 1 else None)
    return d.report() | {"part": d.part}


def test_vd1_a_report_does_not_flatter(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rows = "".join(f"  - {{id: T{i}, what: w, reason: r, {t}}}\n" for i, t in enumerate((
        "value: a, against: b, within: 0.01", "value: a, against: c, within: 0.01", "value: a, against: missing, within: 0.5",
        "value: missing, upper: 1.0", "value: broken, upper: 1.0", "value: blurred, upper: 1.0", "value: blurred, lower: 0.9",
        "value: sharp, upper: 1.0", "value: a, upper: b", "value: broken, against: b, within: 10", "value: nothing, against: nothing, within: 1")))
    r = one(tmp_path, rows, {"a": (1.0,), "b": (1.005,), "c": (1.02,), "broken": (math.nan,), "blurred": (0.95, -0.1), "sharp": (0.95, 0.04),
                             "nothing": (0.0,)}, monkeypatch)
    got = [t["verdict"] for t in r["targets"]]
    print("VD1", got)
    assert got == ["PASS", "FAIL", "NOT VERIFIED", "NOT VERIFIED", "NOT VERIFIED", "FAIL", "FAIL", "PASS", "PASS", "NOT VERIFIED", "NOT VERIFIED"]
    assert r["verdict"] == "FAIL" and r["part"] == {"E": 70e9, "name": "1.0e9x"}
    good = one(tmp_path, "  - {id: T, what: w, reason: r, value: a, upper: 2.0}\n", {"a": (1.0,)}, monkeypatch)
    lost = one(tmp_path, "  - {id: T, what: w, reason: r, value: a, upper: 2.0}\n", {}, monkeypatch)
    assert good["verdict"] == "PASS" and lost["verdict"] == "NOT VERIFIED"
    text = (tmp_path / "out" / "report.md").read_text(encoding="utf-8")
    assert "nothing here clears it for use" in text and "NOT VERIFIED" in text


@pytest.mark.parametrize("name", NAMES)
def test_vd2_no_target_was_moved_after_the_run(name: str) -> None:
    now = hashlib.sha256((HERE / f"{name}.yaml").read_text(encoding="utf-8").encode()).hexdigest()[:16]
    for size in ("full", "reduced"):
        kept = json.loads((KEPT / f"{name}.{size}.json").read_text(encoding="utf-8"))
        assert kept["digest"] == now and kept["reduced"] == (size == "reduced")
        assert len(kept["targets"]) >= 10 and kept["open"] and kept["assumed"]
    said = (KEPT / f"{name}.md").read_text(encoding="utf-8")
    assert now in said and all(t["what"] in said for t in kept["targets"])


@pytest.mark.slow
@pytest.mark.timeout(1200)
@pytest.mark.parametrize("name", NAMES)
def test_vd3_the_reduced_size_again(name: str, tmp_path: Path) -> None:
    kept = json.loads((KEPT / f"{name}.reduced.json").read_text(encoding="utf-8"))
    script = runpy.run_path(str(HERE / f"{name}.py"))
    d = common.Demonstrator(name, True, tmp_path)
    script["run"](d)
    r = d.report()
    worst, missed = ("", 0.0), []
    missed_by = {t["value"] for t in d.frozen["targets"] if isinstance(t.get("upper"), float) and t["upper"] <= 0.01}
    for k, v in kept["values"].items():
        if k in missed_by:                                           # an error is no number to compare; its verdict is, below
            continue
        if k not in r["values"]:
            if not any(s["left out"] for s in r["stages"]):                                         # a program that is not here
                missed.append(f"{k}: {v['value']:.6g}, here none")
            continue
        a, b = v["value"], r["values"][k]["value"]
        off = abs(a - b) / max(abs(a), abs(b), 1e-6)
        searched = any(k.startswith(q) for q in SEARCHED.get(name, ()))
        worst = max(worst, (k, off), key=lambda q: q[1]) if not searched else worst
        if off >= (0.05 if searched else 1e-3 if v["by"] == "another program" else 1e-6):
            missed.append(f"{k}: {a:.6g}, here {b:.6g}")
    verdicts = {t["id"]: t["verdict"] for t in kept["targets"]}
    missed += [f"{t['id']} {verdicts[t['id']]}, here {t['verdict']}" for t in r["targets"]
               if t["verdict"] not in (verdicts[t["id"]], "NOT VERIFIED")]
    print("VD3", name, worst, {k: v for k, v in verdicts.items() if v != "PASS"}, missed)
    if missed and name in ENDS_BY_COUNT and r["made with"] != kept["made with"]:
        pytest.xfail(f"missed as registered with other versions than those of the report, whose run follows the rounding errors: {missed[:3]}")
    assert not missed, missed[:5]
