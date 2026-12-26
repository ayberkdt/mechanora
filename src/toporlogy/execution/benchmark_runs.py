"""Runs the benchmarks of ``science/benchmarks``, compares with their references and keeps what came out
(``docs/foundation_plan/adr/ADR-003_benchmark_manifests.md``, ``docs/foundations/prereg/FD_V02_benchmarks.md``).

Results stand beside the manifests in ``results/<name>.json``, one list of runs that only grows: a run that missed a
limit, stopped or broke down stays. Every run carries the digest of its manifest, the commit in which the manifest was
registered (or none), the code, the machine, and the digest of the run before it, so that a run which was taken out or
changed later shows (:func:`read_runs`).

=============  ========================================================================================================
verdict        meaning
=============  ========================================================================================================
PASS           every quantity is within its limit
FAIL           a quantity is not, or is no number
STOPPED        the budget of the manifest was used up before the last level; what was calculated is kept
ERROR          the calculation broke down; the message is kept
NOT VERIFIED   a program or data that the case needs is not on this machine
=============  ========================================================================================================
"""
from __future__ import annotations

import datetime
import json
import math
import subprocess
import time
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.benchmarks import Judgement, Manifest
from toporlogy.configuration.registry import ConfigError, suggest
from toporlogy.core.digest import digest
from toporlogy.execution.benchmark_cases import CASES, Case
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.record import environment, peak_memory

__all__ = ["VERDICTS", "BrokenRecord", "append_run", "judge", "read_runs", "registered_in", "run_benchmark", "standing"]

VERDICTS = ("PASS", "FAIL", "STOPPED", "ERROR", "NOT VERIFIED")
SCHEMA = 1


class BrokenRecord(ValueError):
    """A list of runs in which one was changed or taken out."""


def judge(q: Judgement, levels: Sequence[Mapping[str, float]], values: Sequence[float]) -> dict[str, Any]:
    """The difference of the ``values`` at the levels from the reference, in the metric of ``q``. For ``order``: the
    rate at which it falls between the last two levels."""
    ref = q.reference.si
    apart = [abs(v - ref) for v in values]
    out: dict[str, Any] = {"name": q.name, "unit": q.unit, "metric": q.metric, "reference": ref, "limit": q.limit,
                           "value": values[-1] if len(values) else None}
    if q.metric == "order":
        if len(values) < 2:
            return {**out, "difference": None, "passed": False}
        a, b = apart[-2], apart[-1]
        grown = float(levels[-1][q.refine]) / float(levels[-2][q.refine])
        rate = (math.nan if not (math.isfinite(a) and math.isfinite(b)) else math.inf if b == 0.0 else -math.inf
                if a == 0.0 else math.log(a / b) / math.log(grown))
        return {**out, "difference": rate, "passed": bool(rate >= q.limit)}
    if q.metric == "relative":
        apart = [d / max(abs(ref), q.scale) for d in apart]
    used = apart if q.every else apart[-1:]
    worst = math.nan if not used or any(math.isnan(d) for d in used) else max(used)
    return {**out, "difference": worst, "passed": bool(worst <= q.limit)}


def registered_in(path: str | Path) -> dict[str, str] | None:
    """Commit and date in which the file got its present content; None when it differs from the last commit, or is in
    none."""
    p = Path(path).resolve()

    def git(*a: str) -> str:
        return subprocess.run(["git", *a], cwd=p.parent, capture_output=True, text=True, timeout=20,  # noqa: S603, S607
                              check=True).stdout.strip()
    try:
        if git("status", "--porcelain", "--", p.name):
            return None
        found = git("log", "-1", "--format=%H %cI", "--", p.name).split()
    except (OSError, subprocess.SubprocessError):
        return None
    return {"commit": found[0], "date": found[1]} if len(found) == 2 else None


def run_benchmark(m: Manifest, path: str | Path | None = None, cases: Mapping[str, Case] | None = None,
                  machine: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Calculate all levels of ``m`` and compare; the record of the run (module notes). ``path``: the file of the
    manifest, to find the commit in which it was registered; ``machine``: the environment, when it was read before
    (the record of one run makes the working tree of the next one dirty)."""
    known = CASES if cases is None else cases
    if m.case not in known:
        raise ConfigError(f'no case "{m.case}"{suggest(m.case, list(known))}', "run.case")
    rng = np.random.default_rng(m.seed)
    before = peak_memory() or 0
    t0 = time.perf_counter()
    rows: list[dict[str, Any]] = []
    verdict, message = "", ""
    for i, level in enumerate(m.levels):
        used, more = time.perf_counter() - t0, (peak_memory() or 0) - before
        if used > m.seconds or more > 1e6 * m.megabytes:
            verdict, message = "STOPPED", (f"{used:.1f} s and {more / 1e6:.0f} MB more were used before level {i + 1} "
                                           f"of {len(m.levels)}; the budget is {m.seconds:g} s and {m.megabytes:g} MB")
            break
        t1 = time.perf_counter()
        try:
            r = known[m.case](m.plain(), level, m.options, rng)
        except NotAvailable as e:
            verdict, message = "NOT VERIFIED", str(e)
            break
        except Exception as e:  # noqa: BLE001 - whatever happens is the result of the run
            verdict, message = "ERROR", f"{type(e).__name__}: {e}"
            break
        rows.append({"level": dict(level), "values": {k: float(v) for k, v in r.values.items()},
                     "unknowns": r.unknowns, "model": r.model, "seconds": round(time.perf_counter() - t1, 3),
                     **({"notes": list(r.notes)} if r.notes else {})})
    judged = [judge(q, m.levels, [float(row["values"].get(q.of, math.nan)) for row in rows]) for q in m.quantities]
    if not verdict:
        verdict = "PASS" if all(j["passed"] for j in judged) else "FAIL"
    return {"benchmark": m.benchmark, "manifest": m.digest, "registered": None if path is None else registered_in(path),
            "date": datetime.datetime.now().astimezone().isoformat(timespec="seconds"), "verdict": verdict,
            "message": message, "level_of_evidence": m.level, "judged": judged, "levels": rows,
            "seconds": round(time.perf_counter() - t0, 3), "peak_memory_bytes": peak_memory(),
            "precision": "float64", "seed": m.seed, "environment": environment() if machine is None else dict(machine)}


def _file(folder: str | Path, benchmark: str) -> Path:
    return Path(folder) / "results" / f"{benchmark}.json"


def _digest_of(run: Mapping[str, Any]) -> str:
    return digest(json.dumps(run, sort_keys=True))


def read_runs(folder: str | Path, benchmark: str) -> list[dict[str, Any]]:
    """The runs kept for one benchmark, oldest first; :class:`BrokenRecord` when one was changed or taken out."""
    p = _file(folder, benchmark)
    if not p.is_file():
        return []
    kept = json.loads(p.read_text(encoding="utf-8"))
    runs: list[dict[str, Any]] = kept["runs"]
    last = ""
    for i, r in enumerate(runs):
        if r.get("before") != last:
            raise BrokenRecord(f"{p}: run {i + 1} does not follow the one before it; a run was changed or taken out")
        last = _digest_of(r)
    if kept.get("last") != last:
        raise BrokenRecord(f"{p}: the last run is not the one that was written last; it was changed or taken out")
    return runs


def append_run(folder: str | Path, record: Mapping[str, Any]) -> Path:
    """Add a run to the ones that are kept."""
    name = str(record["benchmark"])
    runs = read_runs(folder, name)
    text = json.loads(json.dumps(_finite(record)))
    runs.append({**text, "before": _digest_of(runs[-1]) if runs else ""})
    p = _file(folder, name)
    p.parent.mkdir(parents=True, exist_ok=True)
    kept = {"schema": SCHEMA, "benchmark": name, "runs": runs, "last": _digest_of(runs[-1])}
    p.write_text(json.dumps(kept, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return p


def _finite(v: Any) -> Any:
    """Numbers that JSON does not know as words."""
    if isinstance(v, Mapping):
        return {str(k): _finite(x) for k, x in v.items()}
    if isinstance(v, list | tuple):
        return [_finite(x) for x in v]
    return str(v) if isinstance(v, float) and not math.isfinite(v) else v


def standing(m: Manifest, runs: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Where a benchmark stands: ``verdict`` of the last run of this very manifest, or ``NOT RUN`` with the reason;
    how many runs are kept, and how many of them did not pass."""
    own = [r for r in runs if r["manifest"] == m.digest]
    missed = sum(r["verdict"] != "PASS" for r in runs)
    if not own:
        why = f"{len(runs)} run(s) of another manifest" if runs else "no run"
        return {"verdict": "NOT RUN", "why": why, "runs": len(runs), "not_passed": missed, "last": None}
    return {"verdict": own[-1]["verdict"], "why": own[-1]["message"], "runs": len(runs), "not_passed": missed,
            "last": own[-1]}
