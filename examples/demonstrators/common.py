"""What the six demonstrators share: frozen numbers, stages, targets, a report.

A demonstrator is a script with a file of the same name beside it. The file holds the numbers of the part and its loads,
the **targets** (what has to come out, how closely, and why), what is **assumed** and what stays **open**: fields of the
plan that are not calculated, with the reason. It is written before the first run and its digest is in every report.

The script goes through its stages on one part and puts every number that it finds under a name. A target compares two
of them, or one with a limit. A number that is not there, because a program is not installed or a stage was left out,
or that stands beside a zero, makes a target NOT VERIFIED and never PASS. ``by`` says where a number comes from: this
library, a closed form, another program, a measurement. None of the six has a measurement of its own part, and each
report says so.

    python examples/demonstrators/a_equipment_support.py                 # the full size
    python examples/demonstrators/a_equipment_support.py --reduced       # coarser, in about a minute
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import re
import time
from collections.abc import Callable, Iterator, Sequence
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import scipy
import yaml

HERE = Path(__file__).resolve().parent
OURS, CLOSED, OTHER, MEASURED = "this library", "closed form", "another program", "measurement"
PASS, FAIL, UNKNOWN = "PASS", "FAIL", "NOT VERIFIED"


def _numbers(v: Any) -> Any:
    """What was read, with 70.0e9 as a number: without a sign after the e it is a word for YAML."""
    if isinstance(v, dict):
        return {k: _numbers(q) for k, q in v.items()}
    if isinstance(v, list):
        return [_numbers(q) for q in v]
    return float(v) if isinstance(v, str) and re.fullmatch(r"[-+]?\d+\.?\d*[eE]\d+", v) else v


@dataclass(frozen=True)
class Value:
    value: float
    unit: str
    by: str
    stage: str
    error: float | None = None                              # what the number misses itself, such as that of the mesh


class Demonstrator:
    """Numbers and targets of ``<name>.yaml``; what the stages put; the report."""

    def __init__(self, name: str, reduced: bool = False, out: str | Path | None = None, here: Path | None = None
                 ) -> None:
        text = ((here or HERE) / f"{name}.yaml").read_text(encoding="utf-8")
        self.name, self.reduced = name, reduced
        self.frozen: dict[str, Any] = _numbers(yaml.safe_load(text))
        self.digest = hashlib.sha256(text.encode()).hexdigest()[:16]
        self.part: dict[str, Any] = self.frozen["part"]
        self.size: dict[str, Any] = self.frozen["sizes"]["reduced" if reduced else "full"]
        self.values: dict[str, Value] = {}
        self.stages: list[dict[str, Any]] = []
        self.folder = Path(out) if out is not None else Path("runs") / name
        self.folder.mkdir(parents=True, exist_ok=True)
        self._now = ""

    @contextmanager
    def stage(self, name: str) -> Iterator[None]:
        """One step of the demonstration. A program that is not there ends the stage, not the demonstration."""
        self._now, t0, said = name, time.perf_counter(), ""
        try:
            yield
        except NotInstalled as e:
            said = str(e)
        took = round(time.perf_counter() - t0, 1)
        self.stages.append({"stage": name, "seconds": took, "left out": said})
        print(f"[{self.name}] {name}: {took} s{', left out: ' + said if said else ''}", flush=True)

    def put(self, name: str, value: Any, unit: str = "", by: str = OURS, error: Any = None) -> float:
        v = float(value)
        self.values[name] = Value(v, unit, by, self._now, None if error is None else abs(float(error)))
        return v

    def __getitem__(self, name: str) -> float:
        return self.values[name].value

    # ------------------------------------------------------------------------------------------------ the report
    def judge(self) -> list[dict[str, Any]]:
        rows = []
        for t in self.frozen["targets"]:
            v = self.values.get(t["value"])
            row = {"id": t["id"], "what": t["what"], "reason": t["reason"], "value": None if v is None else v.value,
                   "unit": "" if v is None else v.unit, "beside": None, "by": "", "off": None}
            if "against" in t:
                w = self.values.get(t["against"]) if isinstance(t["against"], str) else Value(
                    float(t["against"]), "", CLOSED, "")
                if v is not None and w is not None:                         # beside a zero there is nothing to compare
                    off = v.value / w.value - 1.0 if w.value else math.nan
                    row |= {"beside": w.value, "by": w.by, "off": off if math.isfinite(off) else None}
                row["limit"] = f"within {t['within']:g}"
                ok = None if row["off"] is None else abs(row["off"]) <= t["within"]
            else:
                key = "upper" if "upper" in t else "lower"
                limit = self.values[t[key]].value if isinstance(t[key], str) and t[key] in self.values else t[key]
                row["limit"] = f"{'at most' if key == 'upper' else 'at least'} {float(limit):.6g}"
                room = 0.0 if v is None or v.error is None else v.error
                ok = None if v is None or not math.isfinite(v.value) else (
                    v.value + room <= float(limit) if key == "upper" else v.value - room >= float(limit))
            row["verdict"] = UNKNOWN if ok is None else PASS if ok else FAIL
            rows.append(row)
        return rows

    def report(self) -> dict[str, Any]:
        rows = self.judge()
        out = {"name": self.name, "title": self.frozen["title"], "reduced": self.reduced, "digest": self.digest,
               "made with": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
               "targets": rows, "values": {k: asdict(v) for k, v in self.values.items()}, "stages": self.stages,
               "assumed": self.frozen["assumed"], "open": self.frozen["open"],
               "verdict": FAIL if any(r["verdict"] == FAIL for r in rows) else UNKNOWN if any(
                   r["verdict"] == UNKNOWN for r in rows) else PASS}
        (self.folder / "report.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
        (self.folder / "report.md").write_text(self.text(out), encoding="utf-8")
        count = {k: sum(r["verdict"] == k for r in rows) for k in (PASS, FAIL, UNKNOWN)}
        print(f"[{self.name}] {out['verdict']}: {count}; {self.folder / 'report.md'}")
        for r in rows:
            if r["verdict"] != PASS:
                print(f"    {r['id']} {r['verdict']}: {r['what']}: {r['value']} {r['limit']} {r['beside']}")
        return out

    @staticmethod
    def text(r: dict[str, Any]) -> str:
        def f(v: float | None) -> str:
            return "" if v is None else f"{v:.5g}"
        size = "the reduced size" if r["reduced"] else "the full size"
        lines = [f"# {r['title']}", "", f"Verdict: **{r['verdict']}** · {size} · frozen numbers `{r['digest']}` · "
                 + ", ".join(f"{k} {v}" for k, v in r["made with"].items()), "",
                 "A research demonstration on a synthetic part. No number below was measured on this part, and nothing "
                 "here clears it for use.", "", "| | Target | Found | Beside or limit | By | Off | Verdict |",
                 "|---|---|---|---|---|---|---|"]
        for t in r["targets"]:
            beside = f(t["beside"]) if t["beside"] is not None else t["limit"]
            off = "" if t["off"] is None else format(t["off"], "+.2%" if abs(t["off"]) >= 1e-4 else "+.1e")
            lines.append(f"| {t['id']} | {t['what']} | {f(t['value'])} {t['unit']} | {beside} | {t['by']} | {off} | "
                         f"{t['verdict']} |")
        lines += ["", "## Numbers", "", "| Stage | Number | Value | Error | By |", "|---|---|---|---|---|"]
        lines += [f"| {v['stage']} | {k} | {f(v['value'])} {v['unit']} | {f(v['error'])} | {v['by']} |"
                  for k, v in r["values"].items()]
        left = [s for s in r["stages"] if s["left out"]]
        lines += ["", "## Why these targets", "", *[f"- {t['id']}: {t['limit']}. {t['reason']}" for t in r["targets"]],
                  "", "## Assumed", "", *[f"- {q}" for q in r["assumed"]], "", "## Open", "",
                  *[f"- {q}" for q in r["open"]],
                  *[f"- Left out in this run, {s['stage']}: {s['left out']}" for s in left]]
        return "\n".join(lines) + "\n"


class NotInstalled(RuntimeError):
    """A program that a stage needs is not there."""


def main(name: str, run: Callable[[Demonstrator], None], argv: Sequence[str] | None = None) -> dict[str, Any]:
    p = argparse.ArgumentParser(prog=name)
    p.add_argument("--reduced", action="store_true", help="coarser meshes and fewer steps")
    p.add_argument("--out", help="folder of the report (runs/<name>)")
    a = p.parse_args(argv)
    d = Demonstrator(name, a.reduced, a.out)
    run(d)
    return d.report()


# ---------------------------------------------------------------------------------------------------- shared stages
def in_calculix(file: dict[str, Any], folder: Path, cases: Sequence[str] = ()) -> dict[str, Any]:
    """The same mesh and loads of an analysis in CalculiX: verdict and rows (:mod:`toporlogy.execution.crosscheck`)."""
    from toporlogy.execution.crosscheck import crosscheck
    told, _, _ = crosscheck(file, folder / "calculix", cases, echo=lambda s: None)
    if told["verdict"] == "NOT VERIFIED":
        raise NotInstalled(told["why"])
    return told
