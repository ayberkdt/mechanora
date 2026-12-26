"""V02 of the foundation plan: benchmarks that are written down before they are run (``docs/foundations/prereg/FD_V02_benchmarks.md``).

* V02-1: files with a mistake are refused, with the place and the reason.
* V02-2: the same benchmark in other units is the same benchmark.
* V02-3: values and dimensions of formulas.
* V02-4: the four metrics on numbers whose result is known.
* V02-5: the first five benchmarks hold their limits.
* V02-6: each of them misses its limits when one number of the calculation is wrong.
* V02-7: runs are kept: failed, stopped, broken down, not available; a run that was changed or taken out shows; a seed.
* V02-8: the command and its exit codes.
* V02-9: the runs kept in the repository belong to the files as they are, and the tasks exist in the plan.
"""
from __future__ import annotations

import copy
import dataclasses
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pytest
import yaml

from toporlogy.configuration.benchmarks import Dimensioned, Judgement, evaluate, read_manifest, read_manifests
from toporlogy.configuration.registry import ConfigError
from toporlogy.configuration.units import _UNITS, _expression
from toporlogy.execution.benchmark_cases import CASES, Calculated
from toporlogy.execution.benchmark_runs import (BrokenRecord, append_run, judge, read_runs, registered_in, run_benchmark,
                                                standing)
from toporlogy.execution.cli import main
from toporlogy.execution.independent_codes import NotAvailable

ROOT = Path(__file__).resolve().parents[2]
FOLDER = ROOT / "science" / "benchmarks"
FIRST = ("B01", "B04", "B05", "B07", "B08")


def written(tmp_path: Path, raw: dict, name: str | None = None) -> Path:
    p = tmp_path / f"{name or raw['benchmark']}.yaml"
    p.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")
    return p


def bar() -> dict:
    return yaml.safe_load((FOLDER / "B01.yaml").read_text(encoding="utf-8"))


def put(*path, value):
    def change(raw: dict) -> None:
        at = raw
        for k in path[:-1]:
            at = at[k]
        if value is None:
            del at[path[-1]]
        else:
            at[path[-1]] = value
    return change


Q = ("quantities", 0)
MISTAKES = {
    "no unit of a quantity": (put(*Q, "unit", value=None), "quantities.0.unit", "is missing"),
    "a length without its unit": (put("geometry", "L", value=1.0), "quantities.0.formula", "is a"),
    "another unit than the quantity": (put(*Q, "value", value="5e-5 s"), "quantities.0.value", "is a time, the quantity a length"),
    "a formula of another dimension": (put(*Q, "formula", value="F * L / E"), "quantities.0.formula", "the quantity a length"),
    "a sum of different things": (put(*Q, "formula", value="L + F"), "quantities.0.formula", "adds a length and a force"),
    "value against formula": (put(*Q, "value", value="5.1e-5 m"), "quantities.0", "value and formula differ"),
    "no reference": (lambda r: (r["quantities"][0].pop("value"), r["quantities"][0].pop("formula")), "quantities.0", "a value or a formula"),
    "an unknown name": (put(*Q, "formula", value="F * L / (E * Area)"), "quantities.0.formula", 'unknown name "Area"'),
    "a limit without a reason": (put(*Q, "reason", value=None), "quantities.0.reason", "expected a sentence"),
    "a limit of zero": (put(*Q, "limit", value=0), "quantities.0.limit", "must be positive"),
    "a limit with the wrong unit": (put("quantities", 2, "limit", value=1e-3), "quantities.2.limit", "for the metric absolute"),
    "a relative difference to zero": (lambda r: r["quantities"][2].update(metric="relative", limit=1e-3), "quantities.2.scale", "needs a scale"),
    "an unknown metric": (put(*Q, "metric", value="relativ"), "quantities.0.metric", 'did you mean "relative"'),
    "more evidence than the reference gives": (put("level", value="E3"), "level", "analytic gives E2 at most"),
    "a measurement with invented material": (put("source", value={"kind": "experimental", "what": "a tensile test of a bar", "read": "read",
                                                                  "where": "a laboratory", "licence": "none given"}), "data", "synthetic"),
    "an outside source without its place": (put("source", value={"kind": "independent_code", "what": "another program", "read": "read"}), "source.where", "expected"),
    "an unknown reading level": (put("source", "read", value="yes"), "source.read", "one of read"),
    "no falsifier": (put("falsifier", value=None), "falsifier", "is missing"),
    "nothing about what it does not show": (put("limits", value=None), "limits", "is missing"),
    "an unknown key": (put("falsifyer", value="something"), "falsifyer", 'did you mean "falsifier"'),
    "no date": (put("registered", value="December"), "registered", "a date like"),
    "an order without two levels": (lambda r: (r["run"].update(levels=[{"cells": 1}]), r["quantities"][0].update(metric="order", limit=2, refine="cells")),
                                    "quantities.0.refine", "at least two levels"),
    "levels with different numbers": (put("run", "levels", value=[{"cells": 1}, {"size": 2}]), "run.levels", "same names"),
    "a budget without end": (put("run", "budget", "seconds", value=-1), "run.budget.seconds", "positive"),
    "a seed that is no number": (put("seed", value="now"), "seed", "whole number"),
    "the same quantity twice": (lambda r: r["quantities"].append(copy.deepcopy(r["quantities"][0])), "quantities", "same name"),
}


@pytest.mark.parametrize("what", MISTAKES)
def test_v02_1_refused(tmp_path, what):
    change, place, message = MISTAKES[what]
    raw = bar()
    read_manifest(written(tmp_path, raw))
    change(raw)
    with pytest.raises(ConfigError) as e:
        read_manifest(written(tmp_path, raw))
    assert any(p.startswith(place) and message in m for p, m in e.value.errors), e.value.errors


def test_v02_1_name_and_several_at_once(tmp_path):
    raw = bar()
    with pytest.raises(ConfigError, match="the name of the file"):
        read_manifest(written(tmp_path, raw, "other"))
    raw["level"], raw["falsifier"] = "E4", "no"
    raw["quantities"][0]["unit"] = "metre"
    with pytest.raises(ConfigError) as e:
        read_manifest(written(tmp_path, raw))
    assert {p for p, _ in e.value.errors} == {"level", "falsifier", "quantities.0.unit"}
    (tmp_path / "other.yaml").unlink()
    with pytest.raises(ConfigError, match=r"B01.yaml: level"):
        read_manifests(tmp_path)


def test_v02_2_units(tmp_path):
    raw = bar()
    a = read_manifest(written(tmp_path, raw))
    raw["geometry"] = {"L": "1000 mm", "A": "1 cm^2"}
    raw["material"]["E"], raw["loads"]["F"] = "200000 N/mm^2", "1 kN"
    raw["quantities"][0].update(unit="mm", value="0.05 mm")
    raw["quantities"][1].update(unit="MPa", value="10 MPa")
    b = read_manifest(written(tmp_path, raw))
    for k, v in a.numbers.items():
        assert b.numbers[k].same(v) and b.numbers[k].si == pytest.approx(v.si, rel=1e-14), k
    for x, y in zip(a.quantities, b.quantities, strict=True):
        assert x.reference.si == pytest.approx(y.reference.si, rel=1e-14) and x.reference.same(y.reference), x.name
    assert a.digest != b.digest
    text = (FOLDER / "B01.yaml").read_text(encoding="utf-8")
    p = tmp_path / "B01.yaml"
    p.write_text("# a remark\n" + text.replace("title: Bar in tension", "title:   Bar in tension   # another"), encoding="utf-8")
    assert read_manifest(p).digest == a.digest == read_manifests(FOLDER)["B01"].digest


def test_v02_3_formulas():
    rng = np.random.default_rng(3)
    names = {"a": Dimensioned(2.5, (1, 0, 0, 0)), "b": Dimensioned(0.3, (1, 0, 0, 0)), "t": Dimensioned(4.0, (0, 0, 1, 0)), "n": Dimensioned(0.7)}
    plain = {k: v.si for k, v in names.items()}
    dims = {k: np.array(v.powers) for k, v in names.items()}

    def grown(depth: int) -> tuple[str, np.ndarray]:
        """A random formula with its dimension."""
        if depth == 0:
            k = str(rng.choice(list(names)))
            return k, dims[k]
        x, dx = grown(depth - 1)
        kind = rng.integers(6)
        if kind == 0:
            return f"({x} + 2 * {x})", dx
        if kind == 1:
            return f"sqrt({x} * {x})", dx
        if kind == 2:
            return f"abs(-{x})", dx
        if kind == 3:
            p = int(rng.integers(-2, 3))
            return f"({x})**{p}", p * dx
        y, dy = grown(depth - 1)
        return (f"{x} * {y}", dx + dy) if kind == 4 else (f"({x}) / ({y})", dx - dy)
    for _ in range(300):
        text, dim = grown(int(rng.integers(1, 5)))
        v = evaluate(text, names)
        want = eval(text, {"sqrt": math.sqrt, "abs": abs, **plain})
        assert v.si == pytest.approx(want, rel=1e-12) and np.allclose(v.powers, dim), text
    for f in ("exp", "log", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh"):
        assert evaluate(f"{f}(n) + pi", names).si == pytest.approx(getattr(math, f)(0.7) + math.pi, rel=1e-15)
        with pytest.raises(ConfigError, match="takes a plain number, not a length"):
            evaluate(f"{f}(a)", names)
    for text, words in {"a + t": "adds a length and a time", "max(a, t)": "compares a length and a time", "a**b": "an exponent is a plain number",
                        "sqrt(-a)": "no real value", "a / (b - b)": "divides by zero", "__import__('os')": "a formula has", "a.real": "a formula has",
                        "[a]": "a formula has", "a if n else b": "a formula has", "log(-n)": "", "a +": "cannot read", "c": 'unknown name "c"'}.items():
        with pytest.raises(ConfigError) as e:
            evaluate(text, names, "place")
        assert words in str(e.value) and e.value.errors[0][0] == "place", text
    assert np.allclose(evaluate("sqrt(a)", names).powers, (0.5, 0, 0, 0)) and evaluate("sqrt(a)", names).dimension == "L^0.5"
    for unit in ("N/mm^2", "W/(m K)", "J", "kg/m^3", "N*s/m"):
        assert evaluate("x", {"x": Dimensioned(1.0, tuple(map(float, _expression(unit, _UNITS)[1])))}).dimension


def quantity(metric: str, ref: float, limit: float, **more) -> Judgement:
    return Judgement("q", "1", Dimensioned(ref), metric, limit, "a reason", **more)


def test_v02_4_metrics():
    one = [{"n": 1.0}]
    assert judge(quantity("relative", 2.0, 0.1), one, [2.1])["difference"] == pytest.approx(0.05)
    assert judge(quantity("relative", 2.0, 0.1), one, [1.7])["passed"] is False
    assert judge(quantity("relative", 0.0, 0.1, scale=10.0), one, [0.5])["difference"] == pytest.approx(0.05)
    assert judge(quantity("absolute", 2.0, 0.1), one, [2.09])["passed"] and not judge(quantity("absolute", 2.0, 0.1), one, [2.11])["passed"]
    assert judge(quantity("exact", 1.0, 0.0), one, [1.0])["passed"] and not judge(quantity("exact", 1.0, 0.0), one, [0.0])["passed"]
    three = [{"n": 1.0}, {"n": 2.0}, {"n": 4.0}]
    assert judge(quantity("relative", 1.0, 0.1), three, [9.0, 9.0, 1.0])["passed"]
    assert not judge(quantity("relative", 1.0, 0.1, every=True), three, [9.0, 1.0, 1.0])["passed"]
    for p in (1.0, 2.0, 3.5):                                                        # an error that falls like n^-p
        r = judge(quantity("order", 5.0, 1.9, refine="n"), three, [5 + 0.3 * lv["n"] ** -p for lv in three])
        assert r["difference"] == pytest.approx(p, rel=1e-9) and r["passed"] is (p >= 1.9)
    for bad in (math.nan, math.inf):
        for metric in ("relative", "absolute", "exact"):
            assert judge(quantity(metric, 1.0, 1.0), one, [bad])["passed"] is False
        assert judge(quantity("order", 1.0, 1.0, refine="n"), three, [3.0, 2.0, bad])["passed"] is False
    for metric in ("relative", "absolute", "exact", "order"):
        assert judge(quantity(metric, 1.0, 1.0, refine="n"), three, [])["passed"] is False


@pytest.mark.parametrize("name", FIRST)
def test_v02_5_first_five(name):
    m = read_manifest(FOLDER / f"{name}.yaml")
    r = run_benchmark(m, FOLDER / f"{name}.yaml")
    print(name, r["verdict"], r["message"], f"{r['seconds']} s", [(j["name"], j["value"], j["difference"]) for j in r["judged"]])
    assert r["verdict"] == "PASS", (r["message"], [j for j in r["judged"] if not j["passed"]])
    assert len(r["levels"]) == len(m.levels) and all(row["model"] for row in r["levels"])
    assert m.data == "synthetic" and m.level == "E2"


FAULTS = {"B01": ("E", 1 + 1e-6, {"elongation", "energy"}), "B04": ("pull", 1.03, {"peak", "opposite"}),
          "B05": ("alpha", 1 + 1e-6, {"held_stress", "free_expansion"}), "B07": ("yield_stress", 1 + 1e-6, {"plateau", "dissipation"}),
          "B08": ("c", 1.001, {"amplitude", "phase", "peak"})}


@pytest.mark.parametrize("name", FIRST)
def test_v02_6_a_wrong_number_shows(name):
    """The calculation gets one number that is not the one of the file; the reference stays."""
    m = read_manifest(FOLDER / f"{name}.yaml")
    what, factor, seen = FAULTS[name]
    wrong = {m.case: lambda p, level, words, rng: CASES[m.case]({**p, what: factor * p[what]}, level, words, rng)}
    r = run_benchmark(m, cases=wrong)
    missed = {j["name"] for j in r["judged"] if not j["passed"]}
    assert r["verdict"] == "FAIL" and seen <= missed, (r["verdict"], r["message"], missed)


def small(tmp_path: Path, case: str = "guess", **more) -> Path:
    raw = {"benchmark": "T1", "title": "A small one", "tasks": ["V02"], "registered": "2026-12-26", "level": "E1", "data": "synthetic",
           "source": {"kind": "analytic", "what": "the number one, written by hand", "read": "derived here"},
           "run": {"case": case, "levels": [{"n": 1}, {"n": 2}, {"n": 3}], "budget": {"seconds": 5}},
           "quantities": [{"name": "x", "unit": "m", "value": "1 m", "metric": "absolute", "limit": "0.1 m", "reason": "written by hand"}],
           "falsifier": "a number that is not one", "limits": ["nothing real"], **more}
    return written(tmp_path, raw)


def test_v02_7_runs_are_kept(tmp_path):
    p = small(tmp_path)
    m = read_manifest(p)

    def gives(x):
        def case(numbers, level, words, rng):
            if isinstance(x, Exception) and level["n"] == 2:
                raise x
            return Calculated({"x": x if isinstance(x, float) else 1.0}, 3, "model")
        return {"guess": case}
    assert standing(m, read_runs(tmp_path, "T1")) == {"verdict": "NOT RUN", "why": "no run", "runs": 0, "not_passed": 0, "last": None}
    seen = []
    for x, verdict in ((2.0, "FAIL"), (ZeroDivisionError("by nothing"), "ERROR"), (NotAvailable("no such program"), "NOT VERIFIED"),
                       (math.nan, "FAIL"), (1.05, "PASS")):
        r = run_benchmark(m, p, gives(x))
        append_run(tmp_path, r)
        seen.append(verdict)
        kept = read_runs(tmp_path, "T1")
        assert [k["verdict"] for k in kept] == seen and standing(m, kept)["verdict"] == verdict
    assert kept[1]["message"] == "ZeroDivisionError: by nothing" and len(kept[1]["levels"]) == 1 and kept[2]["message"] == "no such program"
    assert standing(m, kept)["not_passed"] == 4 and all(k["registered"] is None for k in kept)          # not in a repository
    # one run less, a run made better, the last one taken away
    file = tmp_path / "results" / "T1.json"
    whole = json.loads(file.read_text(encoding="utf-8"))
    for spoil in (lambda r: r.pop(1), lambda r: r[0].update(verdict="PASS"), lambda r: r.pop()):
        bad = copy.deepcopy(whole)
        spoil(bad["runs"])
        file.write_text(json.dumps(bad), encoding="utf-8")
        with pytest.raises(BrokenRecord, match="changed or taken out"):
            read_runs(tmp_path, "T1")
        with pytest.raises(BrokenRecord):
            append_run(tmp_path, r)
    file.write_text(json.dumps(whole), encoding="utf-8")
    # a limit that was moved afterwards: the runs belong to another manifest
    other = read_manifest(small(tmp_path, quantities=[{"name": "x", "unit": "m", "value": "1 m", "metric": "absolute", "limit": "2 m", "reason": "written by hand"}]))
    s = standing(other, read_runs(tmp_path, "T1"))
    assert s["verdict"] == "NOT RUN" and s["why"] == "5 run(s) of another manifest"


def test_v02_7_budget_and_seed(tmp_path):
    p = small(tmp_path, run={"case": "slow", "levels": [{"n": 1}, {"n": 2}, {"n": 3}], "budget": {"seconds": 0.05}})

    def slow(numbers, level, words, rng):
        import time
        time.sleep(0.03)
        return Calculated({"x": 1.0})
    r = run_benchmark(read_manifest(p), cases={"slow": slow})
    assert r["verdict"] == "STOPPED" and len(r["levels"]) == 2 and "before level 3 of 3" in r["message"], r["message"]

    def drawn(numbers, level, words, rng):
        return Calculated({"x": float(rng.normal())})
    m = read_manifest(small(tmp_path, "drawn", seed=11))
    a, b = (run_benchmark(m, cases={"drawn": drawn}) for _ in range(2))
    c = run_benchmark(read_manifest(small(tmp_path, "drawn", seed=12)), cases={"drawn": drawn})
    values = [[row["values"]["x"] for row in r["levels"]] for r in (a, b, c)]
    assert values[0] == values[1] != values[2] and len(set(values[0])) == 3
    with pytest.raises(ConfigError, match="no case"):
        run_benchmark(m, cases={})


def test_v02_7_registered_before_the_run(tmp_path):
    def git(*a):
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", *a], cwd=tmp_path, check=True, capture_output=True)
    p = small(tmp_path)
    git("init", "-q")
    assert registered_in(p) is None
    git("add", "T1.yaml")
    assert registered_in(p) is None                                                       # known to git, in no commit
    git("commit", "-qm", "registered")
    first = registered_in(p)
    assert first is not None and len(first["commit"]) == 40
    p.write_text(p.read_text(encoding="utf-8").replace("0.1 m", "0.2 m"), encoding="utf-8")
    assert registered_in(p) is None                                                       # changed since then
    git("commit", "-qam", "changed")
    assert registered_in(p)["commit"] != first["commit"]


def test_v02_8_command(tmp_path, capsys):
    for n in ("B01", "B08"):
        (tmp_path / f"{n}.yaml").write_text((FOLDER / f"{n}.yaml").read_text(encoding="utf-8"), encoding="utf-8")
    where = ["--folder", str(tmp_path)]
    assert main(["benchmarks", *where]) == 0
    assert capsys.readouterr().out.count("NOT RUN") == 2
    assert main(["benchmarks", "B01", "--run", "--no-record", *where]) == 0 and not (tmp_path / "results").exists()
    assert "elongation" in capsys.readouterr().out
    assert main(["benchmarks", "--run", *where]) == 0 and len(read_runs(tmp_path, "B08")) == 1
    capsys.readouterr()
    assert main(["benchmarks", "B08", *where]) == 0
    text = capsys.readouterr().out
    assert "PASS" in text and "refused_without_damping" in text and "falsifier" in text and text.isascii()
    raw = bar()
    raw["loads"]["F"], raw["quantities"][0]["value"] = "1001 N", "5.005e-5 m"
    for q in raw["quantities"][1:]:
        q.pop("value", None) if "formula" in q else None
    raw["quantities"][1] = {**raw["quantities"][1], "formula": "1.01 * F / A"}                                 # a wrong reference
    written(tmp_path, raw)
    assert main(["benchmarks", "B01", "--run", *where]) == 1
    assert "MISSED" in capsys.readouterr().out and [r["verdict"] for r in read_runs(tmp_path, "B01")] == ["PASS", "FAIL"]
    assert main(["benchmarks", "B2", *where]) == 2 and "no benchmark" in capsys.readouterr().err
    raw["level"] = "E4"
    written(tmp_path, raw)
    assert main(["benchmarks", *where]) == 2 and "B01.yaml: level" in capsys.readouterr().err
    assert main(["benchmarks", "--folder", str(tmp_path / "nowhere")]) == 2


def test_v02_9_runs_in_the_repository():
    tasks = {t["id"] for t in json.loads((ROOT / "docs/foundation_plan/plan/06_BACKLOG/tasks.json").read_text(encoding="utf-8"))["tasks"]}
    ledger = json.loads((ROOT / "docs/vv_kutugu.json").read_text(encoding="utf-8"))
    known = json.dumps(ledger)
    all_ = read_manifests(FOLDER)
    assert set(FIRST) <= set(all_)
    for name, m in all_.items():
        assert set(m.tasks) <= tasks, (name, set(m.tasks) - tasks)
        assert m.case in CASES, name
        s = standing(m, read_runs(FOLDER, name))
        assert s["last"] is not None, (name, s["why"])
        assert s["verdict"] == "PASS" or f"science/benchmarks/{name}.yaml" in known, (name, s["verdict"], s["why"])
        assert s["last"]["registered"], f"{name}: the file was not in a commit when it was run"
    assert {p.stem for p in (FOLDER / "results").glob("*.json")} <= set(all_)
    assert dataclasses.is_dataclass(next(iter(all_.values())))
