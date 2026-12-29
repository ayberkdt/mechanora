"""Command line: ``python -m toporlogy <command>``.

Commands: ``run``, ``validate``, ``show``, ``report``, ``compare``, ``list``, ``explore``, ``materials``, ``bench``,
``benchmarks``, ``evidence``, ``assumptions``, ``datasets`` and, for a part instead of a study, ``analyse`` and
``crosscheck`` (the same part in another program); ``python -m toporlogy <command> -h`` tells more.
Exit codes: 0 = ok; 1 = run finished but not converged, a constraint violated or unverified, an objective unverified
or a post step failed (connectivity verdict FAIL, manufacturing checks); 2 = config or input error (incl.
boundary-condition check errors).
Output is plain ASCII (safe on any console code page); errors go to stderr.
"""
from __future__ import annotations

import argparse
import contextlib
import errno
import hashlib
import json
import math
import os
import sys
import time
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.build import Setup, build, build_setup
from toporlogy.configuration.history_build import HistorySetup, is_history_config
from toporlogy.configuration.registry import KINDS, REGISTRY, ConfigError, suggest
from toporlogy.configuration.resolve import (apply_overrides, combination_label, parse_sweep, read_config, resolve,
                                             sweep_combinations)
from toporlogy.configuration.schema import STATUS_OK
from toporlogy.configuration.units import UnitSystem
from toporlogy.core.domain import is_grid
from toporlogy.execution.runner import run_history_setup, run_setup
from toporlogy.core.verdict import PASS, RETURNED_DESIGN, UNVERIFIED
from toporlogy.execution.runs import new_folder, read_run, write_sweep_csv

__all__ = ["main"]

PROG = "python -m toporlogy"
COMMANDS = ("run", "validate", "show", "compare", "list", "explore", "materials", "report", "bench",
            "benchmarks", "evidence", "assumptions", "analyse", "crosscheck", "datasets")
EXIT_OK, EXIT_FAIL, EXIT_CONFIG = 0, 1, 2
LABEL = 14                       # width of the label column of key-value output (fits "CONFIG ERROR")


# ============================================================================================== formatting
def fobj(v: Any) -> str:
    """Objective values: 5 significant digits in scientific notation."""
    return "-" if v is None else f"{float(v):.5e}"


def fval(v: Any) -> str:
    """Constraint values and parameters: 4 significant digits."""
    return "-" if v is None else f"{float(v):.4g}"


def fsec(v: Any) -> str:
    return "-" if v is None else f"{float(v):.1f}"


def fpct(v: Any) -> str:
    return "-" if v is None else f"{100 * float(v):.1f}%"


def kv(label: str, text: str) -> str:
    return f"{label:<{LABEL}}{text}"


def out(line: str = "") -> None:
    print(line, flush=True)


def err(line: str = "") -> None:
    print(line, file=sys.stderr, flush=True)


def table(header: Sequence[str], rows: Sequence[Sequence[str]], numeric: Sequence[bool]) -> list[str]:
    """Aligned columns: text left, numbers right, two spaces between columns."""
    w = [max(len(header[i]), *(len(r[i]) for r in rows)) if rows else len(header[i]) for i in range(len(header))]

    def fmt(cells: Sequence[str]) -> str:
        return "  ".join(c.rjust(w[i]) if numeric[i] else c.ljust(w[i]) for i, c in enumerate(cells)).rstrip()

    return [fmt(header)] + [fmt(r) for r in rows]


def component_str(kind: str, spec: dict[str, Any] | None) -> str:
    """``density_filter(rmin=2)``: the type plus the parameters that differ from their defaults."""
    if spec is None:
        return "none"
    try:
        params = REGISTRY.get(kind, spec["type"]).params
    except ConfigError:
        params = {}
    parts = []
    for k, v in spec.items():
        if k == "type":
            continue
        p = params.get(k)
        if p is not None and not p.required and (v == p.default or (p.nested and isinstance(v, dict)
                                                                     and v.get("type") == p.default)):
            continue
        if isinstance(v, dict) and "type" in v:
            v = component_str(p.nested if p is not None and p.nested else kind, v)
        elif isinstance(v, float):
            v = fval(v)
        parts.append(f"{k}={v}")
    return spec["type"] + (f"({', '.join(parts)})" if parts else "")


def vec(v: Sequence[float]) -> str:
    """Components with 4 significant digits; round-off below 1e-12 of the largest one shown as 0."""
    big = max((abs(float(x)) for x in v), default=0.0)
    return "(" + ", ".join(fval(0.0 if abs(float(x)) <= 1e-12 * big else x) for x in v) + ")"


def report_config_error(e: ConfigError, source: str, command: str) -> int:
    """The problems with their places, and what to do next; ``command`` checks a file without solving."""
    n = len(e.errors)
    err(kv("CONFIG ERROR", f"{source}  ({n} problem{'s' if n != 1 else ''})"))
    w = min(max((len(p) for p, _ in e.errors), default=0), 40)
    for p, m in e.errors:
        err(f"  {p:<{w}}  {m}" if p else f"  {m}")
    if any("unknown" in m for _, m in e.errors):
        err(kv("NEXT", f"{PROG} analyse --keys   (every entry of an analysis with its keys)" if command == "analyse"
               else f"{PROG} list   (registered components and their parameters)"))
    else:
        err(kv("NEXT", f"fix the keys above, then: {PROG} {command} {source}"
               + (" --check" if command == "analyse" else "")))
    return EXIT_CONFIG


def _wrong_command(raw: Any, source: str, part: bool) -> bool:
    """Tell a user who gave a study to ``analyse`` (``part``) or an analysis of a part to a command for studies."""
    keys = raw if isinstance(raw, dict) else {}
    given = "part" in keys or "parts" in keys
    if given == part or ("domain" not in keys and "load_cases" not in keys and not given):
        return False
    what = "study, not the analysis of a part" if part else "part to analyse, not a study"
    err(kv("CONFIG ERROR", f"{source} is a {what}"))
    err(kv("NEXT", f"{PROG} {'run' if part else 'analyse'} {source}"))
    return True


# ============================================================================================== run
MAX_COLUMNS = 7                  # columns of any table (Miller); extra constraint / state columns are dropped


def column_budget(constraints: Sequence[str], state: Sequence[str]) -> tuple[list[str], list[str], int]:
    """Constraint and schedule-state columns that fit next to it, objective, change and s (7 in all).

    The first schedule-state value (beta) is kept; constraints fill the rest. Returns (constraints, state, hidden).
    """
    room = MAX_COLUMNS - 4
    st = list(state)[:1] if room > 1 else []
    cs = list(constraints)[:room - len(st)]
    hidden = len(constraints) - len(cs) + len(state) - len(st)
    return cs, st, hidden


class Progress:
    """One aligned line per iteration: it, objective, constraints, change, schedule state (beta), seconds."""

    def __init__(self, objective: str, constraints: Sequence[str]) -> None:
        self.objective = objective
        self.all_constraints = list(constraints)
        self.cols: list[tuple[str, str, int]] | None = None

    def __call__(self, it: int, row: dict[str, Any]) -> None:
        if self.cols is None:
            state = [k for k in row if k not in ("objective", "change", "seconds") and k not in self.all_constraints]
            cs, st, hidden = column_budget(self.all_constraints, state)
            self.cols = ([("objective", self.objective[:11], 11)] + [(c, c[:10], 10) for c in cs] +
                         [("change", "change", 7)] + [(k, k[:6], 6) for k in st] + [("seconds", "s", 7)])
            head = f"{'it':>5}  " + "  ".join(f"{lab:>{w}}" for _, lab, w in self.cols)
            if hidden:
                head += f"   (+{hidden} more in history.jsonl)"
            out(head)
        cells = []
        for key, _, w in self.cols:
            v = row.get(key)
            s = fobj(v) if key == "objective" else f"{v:.4f}" if key == "change" else fsec(v) if key == "seconds" \
                else fval(v)
            cells.append(f"{s:>{w}}")
        out(f"{it:>5}  " + "  ".join(cells))


def _default_folder(cfg: dict[str, Any], suffix: str = "") -> Path:
    return new_folder(cfg["output"]["folder"], cfg["name"] or "study", suffix)


def _write_manifest(path: Path, manifest: dict[str, Any]) -> None:
    """Atomic: a temporary file next to it, then os.replace (a reader never sees half a file)."""
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(manifest, indent=1, default=repr) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _environment() -> dict[str, Any]:
    from toporlogy.execution.record import environment
    e = environment()
    return {k: e[k] for k in ("python", "numpy", "torch", "platform", "git")}


def _peak_memory() -> int | None:
    from toporlogy.execution.record import peak_memory
    return peak_memory()


def _finished(folder: Path) -> bool:
    return (folder / "summary.json").is_file() or (folder / "result.json").is_file()


def _groups(ph: Any) -> list[Any]:
    """The physics objects behind ``ph`` (one, or one per support set for bc.PerCaseSupports)."""
    return [g for g, _ in ph.groups] if hasattr(ph, "groups") else [ph]


def _free_dofs(ph: Any) -> str:
    """Free unknowns of the state ("?" for a user physics without a ``free`` set)."""
    return " / ".join(str(len(g.free)) if hasattr(g, "free") else "?" for g in _groups(ph))


def _problem_line(s: Setup) -> str:
    st, d = s.study, s.study.domain
    if "variables" in s.info:
        return (f"{s.info['notes'][0].removeprefix('shell: ')} | {d.n_design} variables | "
                f"{_free_dofs(st.physics)} free DOFs | "
                f"{len(s.cases)} load case{'s' if len(s.cases) != 1 else ''} | {st.optimizer.name} | "
                f"{len(st.constraints)} constraint{'s' if len(st.constraints) != 1 else ''} | max "
                f"{s.config['run']['max_iter']} it")
    grid = " x ".join(str(n) for n in d.shape)
    el = (getattr(_groups(st.physics)[0], "element", None) or getattr(getattr(d, "mesh", None), "element", None)
          or {2: "Q4", 3: "H8"}.get(getattr(d, "dim", 0), "?"))
    nc = len(s.cases)
    cases = f"{nc} load case{'s' if nc != 1 else ''}" if nc else str(s.config["physics"]["type"])
    return (f"{grid} {el} | {d.n_design} design elements | {_free_dofs(st.physics)} free DOFs | "
            f"{cases} | {st.optimizer.name} | "
            f"{len(st.constraints)} constraint{'s' if len(st.constraints) != 1 else ''} | "
            f"max {s.config['run']['max_iter']} it")


def _result_line(sm: dict[str, Any]) -> str:
    parts = [sm["status"], f"{sm['objective_name']} {fobj(sm['objective'])}"]
    cs = sm["constraints"]
    if len(cs) > 6:                               # the four closest to their limit; `show` lists all of them
        cs = sorted(cs, key=lambda c: c["value"] / c["upper"] if c["upper"] else c["value"], reverse=True)[:4]
    parts += [f"{c['name']} {fval(c['value'])} <= {fval(c['upper'])}" for c in cs]
    parts += [f"+{len(sm['constraints']) - len(cs)} more"] * (len(cs) < len(sm["constraints"]))
    it = f"{sm['iterations']}/{sm['max_iter']} it" if sm.get("max_iter") else f"{sm['iterations']} it"
    parts += [it, f"{fsec(sm['seconds'])} s", f"grey {fpct(sm['grey_fraction'])}"]
    return " | ".join(parts)


def _next_after_run(sm: dict[str, Any], folder: Path, source: str) -> str:
    if "constraint violated" in sm["status"]:
        return f"{PROG} show {folder}"
    if "not converged" in sm["status"]:
        return f"{PROG} run {source} --set run.max_iter={2 * int(sm.get('max_iter') or 100)}"
    return f"{PROG} show {folder}"


def cmd_run(a: argparse.Namespace) -> int:
    src = a.config
    try:
        raw = read_config(src)
        if _wrong_command(raw, src, part=False):
            return EXIT_CONFIG
        if a.sweep:
            if is_history_config(raw):
                raise ConfigError("--sweep is not supported by the history path (analysis type history) yet", "--sweep")
            return _run_sweep(a, raw)
        setup = build_setup(raw, a.set)
        if isinstance(setup, HistorySetup):       # analysis: history (configuration/history_build.py)
            return _run_history(a, setup, src)
        setup.study.torch_threads = None          # the command set torch's threads once (_with_torch_threads)
    except ConfigError as e:
        return report_config_error(e, src, "validate")
    folder = Path(a.out) if a.out else _default_folder(setup.config)
    resume = bool(getattr(a, "resume", False))
    if resume and not (folder / "checkpoint.ckpt").is_file():
        err(kv("ERROR", f"--resume: {folder} has no checkpoint.ckpt (set run.checkpoint_every > 0 to write one)"))
        return EXIT_CONFIG
    if _finished(folder):
        err(kv("ERROR", f"{folder} already holds a finished run; it is not overwritten"))
        err(kv("NEXT", f"{PROG} run {src} --out <new folder>"))
        return EXIT_CONFIG
    out(kv("RUN", f"{setup.config['name']} -> {folder}"))
    out(kv("problem", _problem_line(setup)))
    for w in setup.warnings:
        out(kv("warning", w))
    prog = None if a.quiet else Progress(setup.study.objective.name, setup.constraint_names)
    sm = run_setup(setup, folder, progress=prog, source=str(src), overrides=a.set, post_progress=_post_line,
                   resume=resume)
    out(kv("RESULT", _result_line(sm)))
    out(kv("NEXT", _next_after_run(sm, folder, src)))
    return EXIT_OK if sm["status"] == STATUS_OK else EXIT_FAIL


def _history_problem_line(s: HistorySetup) -> str:
    m, dm = s.mesh, s.config["domain"]
    free = len(s.structure.free)
    nl = len(s.loads)
    return (f"{' x '.join(str(n) for n in dm['n'])} {m.element} | {s.structure.ne} design elements | "
            f"{free} free DOFs | {len(s.times)} time steps | {s.kind} | {nl} load{'s' if nl != 1 else ''} | mma | "
            f"1 constraint | max {s.options['max_iter']} it")


def _run_history(a: argparse.Namespace, setup: HistorySetup, src: str) -> int:
    """``run`` of an ``analysis: history`` config: the optimisation, then the files of ``run_history_setup``."""
    folder = Path(a.out) if a.out else _default_folder(setup.config)
    if getattr(a, "resume", False):
        err(kv("ERROR", "--resume is not supported by the history path (analysis type history) yet"))
        return EXIT_CONFIG
    if _finished(folder):
        err(kv("ERROR", f"{folder} already holds a finished run; it is not overwritten"))
        err(kv("NEXT", f"{PROG} run {src} --out <new folder>"))
        return EXIT_CONFIG
    out(kv("RUN", f"{setup.config['name']} -> {folder}"))
    out(kv("problem", _history_problem_line(setup)))
    for w in setup.warnings:
        out(kv("warning", w))
    prog = None
    if not a.quiet:
        out(kv("note", "the iteration table is printed after the optimisation (no per-iteration callback)"))
        prog = Progress(setup.objective_name, ["volume"])
    sm = run_history_setup(setup, folder, progress=prog, source=str(src), overrides=a.set, post_progress=_post_line)
    out(kv("RESULT", _result_line(sm)))
    if "not converged" in sm["status"]:
        out(kv("NEXT", f"{PROG} run {src} --set optimizer.max_iter={2 * int(sm.get('max_iter') or 40)}"))
    else:
        out(kv("NEXT", f"{PROG} show {folder}"))
    return EXIT_OK if sm["status"] == STATUS_OK else EXIT_FAIL


def _post_line(name: str, result: dict[str, Any] | None, seconds: float) -> None:
    """One line per post step: the label is printed when the step starts (some take minutes), the result after."""
    if result is None:
        print(kv("post", name), end="", flush=True)
    else:
        print(f"  {result.get('summary', 'done')} | {fsec(seconds)} s", flush=True)


def _run_sweep(a: argparse.Namespace, raw: dict[str, Any]) -> int:
    sweep = parse_sweep(a.sweep)
    combos = sweep_combinations(sweep)
    keys = [k for k, _ in sweep]
    base = apply_overrides(raw, a.set)
    # validate every combination before any solve (a typo in the last value must not cost the first runs)
    problems: list[tuple[str, str]] = []
    for combo in combos:
        try:
            resolve(apply_overrides(base, combo))
        except ConfigError as e:
            label = combination_label(combo)
            problems += [(f"[{label}] {p}", m) for p, m in e.errors]
    if problems:
        raise ConfigError(problems)
    first = resolve(apply_overrides(base, combos[0]))
    root = Path(a.out) if a.out else _default_folder(first, "_sweep")
    n = len(combos)
    width = len(str(n))
    request = {"config": str(a.config), "set": list(a.set), "sweep": [[k, list(v)] for k, v in sweep],
               "base": base}
    digest = hashlib.sha256(json.dumps(request, sort_keys=True, default=repr).encode()).hexdigest()
    folders = [f"{i:0{width}d}_{combination_label(c)}" for i, c in enumerate(combos, 1)]
    manifest_path = root / "sweep_manifest.json"
    resume = bool(getattr(a, "resume", False))
    if resume:
        if not manifest_path.is_file():
            err(kv("ERROR", f"--resume: {root} has no sweep_manifest.json"))
            return EXIT_CONFIG
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if manifest.get("request_sha256") != digest:
            old = manifest.get("request", {})
            diff = [k for k in ("config", "set", "sweep", "base") if old.get(k) != json.loads(
                json.dumps(request[k], default=repr))]
            err(kv("ERROR", f"--resume: {root} holds another sweep (different {', '.join(diff) or 'request'})"))
            return EXIT_CONFIG
    elif root.is_dir() and any(_finished(x) for x in root.iterdir() if x.is_dir()):
        err(kv("ERROR", f"{root} already holds sweep runs; they are not overwritten"))
        err(kv("NEXT", f"{PROG} run {a.config} --sweep ... --out <new folder>  (or --resume to continue it)"))
        return EXIT_CONFIG
    else:
        manifest = {"schema": 1, "request": json.loads(json.dumps(request, default=repr)), "request_sha256": digest,
                    "environment": _environment(),
                    "runs": [{"index": i, "folder": f, "values": dict(c), "status": "pending", "seconds": None,
                              "peak_memory_bytes": None}
                             for i, (f, c) in enumerate(zip(folders, combos, strict=True), 1)]}
    root.mkdir(parents=True, exist_ok=True)
    _write_manifest(manifest_path, manifest)
    out(kv("SWEEP", f"{n} runs over {' x '.join(f'{k} ({len(v)})' for k, v in sweep)} -> {root}"
           + (" (resumed)" if resume else "")))
    rows: list[dict[str, Any]] = []
    worst = EXIT_OK
    for i, combo in enumerate(combos, 1):
        sub = root / folders[i - 1]
        entry = manifest["runs"][i - 1]
        head = f"[{i:>{width}}/{n}] " + "  ".join(f"{k}={v}" for k, v in combo)
        if resume and (sub / "summary.json").is_file():
            sm = json.loads((sub / "summary.json").read_text(encoding="utf-8"))
            print(f"{head}  done before, not re-run  {sm['status']}", flush=True)
            rows.append({"index": i, "folder": sub.name, "values": dict(combo), **sm})
            if sm["status"] != STATUS_OK and worst == EXIT_OK:
                worst = EXIT_FAIL
            continue
        print(head, end="", flush=True)
        try:
            setup = build_setup(base, combo)
            setup.study.torch_threads = None      # set once for the whole sweep (_with_torch_threads)
        except ConfigError as e:
            print(f"  config error: {e}", flush=True)
            rows.append({"index": i, "folder": sub.name, "values": dict(combo), "status": "config error"})
            entry["status"] = "config error"
            _write_manifest(manifest_path, manifest)
            worst = EXIT_CONFIG
            continue
        t0 = time.perf_counter()
        sm = run_setup(setup, sub, source=str(a.config), overrides=[*a.set, *(f"{k}={v}" for k, v in combo)])
        entry.update(status="done", run_status=sm["status"],
                     seconds=time.perf_counter() - t0, peak_memory_bytes=_peak_memory())
        _write_manifest(manifest_path, manifest)
        print(f"  {sm['status']}  {sm['objective_name']} {fobj(sm['objective'])}  {sm['iterations']} it  "
              f"{fsec(sm['seconds'])} s", flush=True)
        rows.append({"index": i, "folder": sub.name, "values": dict(combo), **sm})
        if sm["status"] != STATUS_OK and worst == EXIT_OK:
            worst = EXIT_FAIL
    csv_path = write_sweep_csv(root / "sweep.csv", rows, keys)
    n_ok = sum(r["status"] == STATUS_OK for r in rows)
    ok_rows = [r for r in rows if r["status"] == STATUS_OK]
    best = ""
    if ok_rows:
        b = min(ok_rows, key=lambda r: r["objective"])
        best = f" | best [{b['index']}] {b['objective_name']} {fobj(b['objective'])}"
    out(kv("RESULT", f"{n_ok}/{n} ok{best} | {csv_path}"))
    out(kv("NEXT", f"{PROG} compare {root}"))
    return worst


# ============================================================================================== validate
def cmd_validate(a: argparse.Namespace) -> int:
    src = a.config
    try:
        raw = read_config(src)
        if _wrong_command(raw, src, part=False):
            return EXIT_CONFIG
        s = build_setup(raw, a.set)
    except ConfigError as e:
        return report_config_error(e, src, "validate")
    if isinstance(s, HistorySetup):               # analysis: history (configuration/history_build.py)
        return _validate_history(s, src)
    r, st = s.config, s.study
    d = st.domain
    ph = _groups(st.physics)[0]
    out(kv("CONFIG", f"{src}  valid"))
    if r["domain"].get("type") == "laminate":     # configuration/laminate_build.py
        m = ph.model
        out(kv("shell", s.info["notes"][0].removeprefix("shell: ")))
        for z, y in enumerate(m.layups):
            text = " / ".join(f"{x.material.name} {x.angle} t {x.thickness}" for x in y.listed)
            out(kv(f"layup {z}" if z else "layup", text + (" | mirrored" if y.symmetric else "")))
        out(kv("variables", ", ".join(f"{k} [{fval(a)}, {fval(b)}]" for k, a, b in zip(m.names, m.lower, m.upper,
                                                                                      strict=True))))
        n_act = d.ndof
    elif is_grid(d):
        size = " x ".join(fval(n * d.h) for n in d.shape)
        el = getattr(ph, "element", None) or ("H8" if d.dim == 3 else "Q4")
        out(kv("grid", f"{' x '.join(str(n) for n in d.shape)} elements ({d.dim}-D, {el}), "
                       f"h = {fval(d.h)}, box {size}"))
        out(kv("elements", f"{d.n_active} active | {d.n_design} design | {int(d.keep.sum())} keep | "
                           f"{int(d.void.sum())} void"))
        n_act = len(d.active_dofs)
    elif r["domain"].get("type") == "shell":      # domain type shell (configuration/mesh_build.py)
        out(kv("shell", s.info["notes"][0].removeprefix("shell: ")))
        out(kv("facets", f"{d.mesh.ne} facets | {d.n_design} design | {d.mesh.nn} nodes"))
        n_act = d.ndof
    else:                                         # domain type mesh (configuration/mesh_build.py)
        dm = r["domain"]
        regular = "n" in dm                                          # a drawing or a file has no numbers of cells
        size = dm["size"] if regular else np.ptp(d.mesh.points, axis=0).tolist()
        out(kv("mesh", f"{dm['generator']} {' x '.join(str(n) for n in dm['n']) + ' ' if regular else ''}"
                       f"{d.mesh.element} ({d.dim}-D), size {' x '.join(fval(v) for v in size)}"
                       + (f", perturb {fval(dm['perturb'])}" if regular else "")))
        out(kv("elements", f"{d.mesh.n_cells} cells | {d.n_design} design | {d.mesh.n_nodes} nodes"))
        n_act = d.ndof
    out(kv("DOFs", f"{n_act} in the part | {_free_dofs(st.physics)} free | {len(s.fixed)} fixed "
                   f"({len(r['supports'])} support{'s' if len(r['supports']) != 1 else ''})"))
    out(kv("load cases", str(len(s.cases)) if s.cases else f"none (physics {r['physics']['type']})"))
    for i, c in enumerate(s.cases, 1):
        out(f"  {i}  {c['name']:<10} weight {fval(c['weight'])}  resultant {vec(c['resultant'])}  "
            f"on {c['n_nodes']} node{'s' if c['n_nodes'] != 1 else ''}"
            + ("  (combination)" if c.get("combination") else ""))
    _print_bc(s)
    _print_features(s)
    if "chain" in r:                              # a laminate has neither: its variables are numbers of their own
        out(kv("chain", " -> ".join(component_str("link", lk) for lk in r["chain"])))
        out(kv("interp", component_str("interpolation", r["interpolation"])))
    out(kv("objective", component_str("response", r["objective"])))
    if st.constraints:
        out(kv("constraints", "; ".join(f"{n} <= {fval(c.upper)}" for n, c in zip(s.constraint_names,
                                                                                 st.constraints, strict=True))))
    else:
        out(kv("constraints", "none"))
    out(kv("optimizer", f"{component_str('optimizer', r['optimizer'])} | schedule "
                        f"{component_str('schedule', r['schedule'])}"))
    out(kv("run", f"max_iter {r['run']['max_iter']} | tol {fval(r['run']['tol'])} | output {r['output']['folder']}"))
    if r["post"]:
        out(kv("post", " -> ".join(p["type"] for p in r["post"])))
    for w in s.warnings:
        out(kv("warning", w))
    if getattr(a, "derivatives", False):
        return _check_derivatives(s, src)
    out(kv("NEXT", f"{PROG} run {src}"))
    return EXIT_OK


def _check_derivatives(s: Setup, src: str) -> int:
    """``validate --derivatives``: the gradients of all responses against their values at the start of the run."""
    from toporlogy.execution.runner import response_rows
    from toporlogy.optimization.contract import check_responses
    st = s.study
    units = None if s.config.get("units") is None else UnitSystem.from_config(s.config["units"])
    st.schedule.reset()
    x0 = s.info.get("start_design")
    rng = np.random.default_rng(0)
    x = np.clip((st.default_start() if x0 is None else np.asarray(x0, float)) + rng.uniform(-0.05, 0.05, st.n_var),
                0.02, 0.98)
    found = check_responses(st, x)
    names = [st.objective.name, *s.constraint_names]
    says = response_rows(st, units, s.constraint_names)
    rows = [[n, fval(c.value), q["unit"] or {"1": "-", "": "not known"}.get(q["quantity"], q["quantity"]),
             c.meaning.derivative, "-" if c.verdict == "not offered" else f"{c.error:.1e}",
             "-" if math.isnan(c.order) else f"{c.order:.2f}", c.label, c.verdict]
            for n, c, q in zip(names, found, says, strict=True)]
    for line in table(["response", "value", "unit", "derivative", "error", "order", "here", "verdict"], rows,
                      [False, True, False, False, True, True, False, False]):
        out(line)
    for n, c in zip(names, found, strict=True):
        if c.meaning.where:
            out(kv("note", f"{n}: {'no derivative' if c.meaning.derivative == 'none' else 'two derivatives'} "
                           f"{c.meaning.where}"))
    bad = [n for n, c in zip(names, found, strict=True) if not c.passed]
    if bad:
        out(kv("FAIL", f"the gradient of {', '.join(bad)} is not that of its values"))
        return EXIT_FAIL
    out(kv("NEXT", f"{PROG} run {src}"))
    return EXIT_OK


def _validate_history(s: HistorySetup, src: str) -> int:
    """``validate`` of an ``analysis: history`` config (no solve)."""
    r, st, m = s.config, s.structure, s.mesh
    dm, o = r["domain"], s.options
    out(kv("CONFIG", f"{src}  valid"))
    out(kv("analysis", f"history | {s.kind} | plane strain | thickness {fval(dm['thickness'])}"))
    mat = s.card.model
    if s.kind == "viscoelastic":
        out(kv("material", f"{s.card.name} (generalized_maxwell, {'synthetic' if s.card.synthetic else 'measured'}) | "
                           f"{len(mat.shear.taus)} shear + {len(mat.bulk.taus)} bulk Prony terms"))
    else:
        out(kv("material", f"{s.card.name} (norton, {'synthetic' if s.card.synthetic else 'measured'}) | "
                           f"n {fval(mat.n)} | A {fval(mat.A)} 1/s | sigma_ref {fval(mat.sigma_ref)} Pa"))
    out(kv("mesh", f"rectangle {' x '.join(str(n) for n in dm['n'])} {m.element} (2-D), size "
                   f"{' x '.join(fval(v) for v in dm['size'])}, perturb {fval(dm['perturb'])}"))
    out(kv("elements", f"{m.n_cells} cells | {st.ne} design | {m.n_nodes} nodes"))
    out(kv("DOFs", f"{st.ndof} | {len(st.free)} free | {len(s.fixed)} fixed ({len(r['supports'])} "
                   f"support{'s' if len(r['supports']) != 1 else ''})"))
    out(kv("times", f"{len(s.times)} steps from {fval(s.times[0])} to {fval(s.times[-1])} s"))
    out(kv("loads", str(len(s.loads))))
    for i, ld in enumerate(s.loads, 1):
        out(f"  {i}  {ld['label']:<18} force {vec(ld['resultant'])} N on {ld['nodes']} node"
            f"{'s' if ld['nodes'] != 1 else ''}  time {ld['time']}")
    steps = ", ".join(f"{fval(s.times[k])} s (step {k})" for k in s.steps)
    out(kv("objective", f"{s.objective_name} at {steps}"))
    out(kv("constraints", f"volume <= {fval(o['volume'])}"))
    out(kv("chain", f"density_filter(rmin={fval(o['rmin'])})"))
    out(kv("interp", f"simp(penal={fval(o['penal'])}, emin_ratio={fval(o['emin'])})"))
    out(kv("optimizer", f"mma | max_iter {o['max_iter']} | tol {fval(o['tol'])} | kkt_tol {fval(o['kkt_tol'])} | "
                        f"move {fval(o['move'])}"))
    out(kv("run", f"output {r['output']['folder']}"))
    if r["post"]:
        out(kv("post", " -> ".join(p["type"] for p in r["post"])))
    for n in s.notes:
        out(kv("note", n))
    for w in s.warnings:
        out(kv("warning", w))
    out(kv("NEXT", f"{PROG} run {src}"))
    return EXIT_OK


def _print_bc(s: Setup) -> None:
    """Load / support tables of the boundary conditions and the result of their check (errors never get here)."""
    rep = s.bc_report
    if rep is None:
        return
    n_w = len(rep.warnings)
    out(kv("bc check", f"OK | {len(rep.errors)} errors | {n_w} warning{'s' if n_w != 1 else ''}"))
    describe = getattr(s.study.physics, "describe", None)
    lines = describe() if callable(describe) else s.bc_summary().rstrip().splitlines()
    for line in lines:                              # a scalar physics describes its own sinks, surfaces and sources
        out(("  " + line).rstrip())
    for it in rep.issues:
        out(f"  {it}")


def _print_features(s: Setup) -> None:
    info = s.info
    if info.get("bores"):
        out(kv("bores", info["bores"]))
    rb = info.get("robust")
    if rb:
        size = (f"min solid {fval(rb['solid_size'])} / void {fval(rb['void_size'])} -> rmin {fval(rb['rmin'])} el | "
                if "rmin" in rb else "")
        out(kv("robust", f"{size}eta_e {fval(rb['eta_e'])}, eta_d {fval(rb['eta_d'])}"))
    cb = s.config.get("connectivity")
    if cb is not None:
        ties = (f"ties {info['ties']} cells + {info.get('frozen_interface_cells', 0)} interface cells frozen"
                if "ties" in info else "no ties")
        con = "no constraint" if cb["constraint"] is None else f"{cb['constraint']} constraint"
        gate = "gate" + (f" + {cb['repair']} repair" if cb["repair"] != "none" else "") if cb["gate"] else "no gate"
        out(kv("connectivity", f"{len(s.interfaces)} interfaces | {ties} | {con} | {gate}"))
        out("  " + ", ".join(f"{k} ({v} el)" for k, v in s.interfaces.items()))
    for n in info.get("notes", []):
        out(kv("note", n))


# ============================================================================================== show / compare
def _load_runs(paths: Sequence[str]) -> list[dict[str, Any]]:
    """Run folders; a folder without a run but with run subfolders (a sweep) expands to them."""
    runs = []
    for p in paths:
        f = Path(p)
        if f.is_dir() and not _finished(f):
            subs = sorted(x for x in f.iterdir() if x.is_dir() and _finished(x))
            if subs:
                runs += [read_run(x) for x in subs]
                continue
        runs.append(read_run(f))
    return runs


def cmd_show(a: argparse.Namespace) -> int:
    try:
        s = read_run(a.run_dir)
    except FileNotFoundError as e:
        err(kv("ERROR", str(e)))
        err(kv("NEXT", f"{PROG} run <config>   (creates a run folder)"))
        return EXIT_CONFIG
    it = s.get("iterations")
    mx = s.get("max_iter")
    out(kv("RUN", s["folder"]))
    out(kv("status", f"{s['status']} ({it}{f' of {mx}' if mx else ''} iterations)"))
    osrc = s.get("objective_source")
    out(kv("objective", f"{s['objective_name']} {fobj(s['objective'])}"
                        + ("" if osrc == RETURNED_DESIGN else f"  {UNVERIFIED} ({osrc})")))
    for c in s.get("constraints", []):
        out(kv("constraint", f"{c['name']} {fval(c['value'])} <= {fval(c['upper'])}  {c['verdict']}"
                             + ("" if c["source"] == RETURNED_DESIGN else f" ({c['source']})")))
    out(kv("time", f"{fsec(s.get('seconds'))} s | grey {fpct(s.get('grey_fraction'))}"))
    out(kv("created", f"{s.get('created') or '-'} | git {s.get('git') or 'none'}"))
    hist = s.get("history", [])
    if hist:
        idx = sorted({0, len(hist) // 4, len(hist) // 2, (3 * len(hist)) // 4, len(hist) - 1})
        all_c = [c["name"] for c in s.get("constraints", [])]
        state = [k for k in hist[-1] if k not in ("it", "t", "f0", "change", s["objective_name"], *all_c)]
        cnames, state, _ = column_budget(all_c, state)
        header = ["it", s["objective_name"], *cnames, "change", *state, "s"]
        rows = []
        for i in idx:
            h = hist[i]
            rows.append([str(h.get("it")), fobj(h.get("f0")), *[fval(h.get(n)) for n in cnames],
                         f"{h.get('change', 0):.4f}", *[fval(h.get(k)) for k in state], fsec(h.get("t"))])
        out(kv("history", f"{len(idx)} of {len(hist)} iterations"))
        for line in table(header, rows, [True] * len(header)):
            out("  " + line)
    out(kv("NEXT", f"{PROG} compare {s['folder']} <other run folder>"))
    return EXIT_OK if s["status"] == STATUS_OK else EXIT_FAIL


def cmd_crosscheck(a: argparse.Namespace) -> int:
    from toporlogy.execution.crosscheck import crosscheck
    if _wrong_command(read_config(a.config), a.config, part=True):
        return EXIT_CONFIG
    return crosscheck(a.config, a.out, a.case, out)[2]


def cmd_report(a: argparse.Namespace) -> int:
    from toporlogy.execution.report import write_report
    try:
        p = write_report(a.run_dir, a.out)
    except (FileNotFoundError, ValueError) as e:
        err(kv("ERROR", str(e)))
        err(kv("NEXT", f"{PROG} run <config>   (creates a run folder)"))
        return EXIT_CONFIG
    out(kv("REPORT", f"{p}  ({p.stat().st_size / 1024:.0f} kB, one file, opens in any browser)"))
    return EXIT_OK


def cmd_analyse(a: argparse.Namespace) -> int:
    """A stress analysis from one file (toporlogy.configuration.analysis)."""
    from toporlogy.execution.analyse import analyse, check
    if a.keys is not None or a.config is None:
        from toporlogy.configuration.analysis_reference import keys_text
        text = keys_text(a.keys or "")
        out(text or f'no entry "{a.keys}"; without a word all of them are shown')
        return EXIT_OK if text else EXIT_CONFIG
    if _wrong_command(read_config(a.config), a.config, part=True):
        return EXIT_CONFIG
    if a.check:
        return check(a.config, out)
    _, _, code = analyse(a.config, a.out, out, a.meshes, a.scatter)
    return code


def cmd_calibrate(a: argparse.Namespace) -> int:
    """Tests of a material → the numbers of a law, a material card (toporlogy.execution.calibrate)."""
    from toporlogy.execution.calibrate import write_calibration
    from toporlogy.optimization.calibration import CalibrationError
    try:
        return write_calibration(a.config, a.out, out)[2]
    except CalibrationError as e:
        err(kv("ERROR", str(e)))
        return EXIT_CONFIG


def cmd_explore(a: argparse.Namespace) -> int:
    """Preliminary-design exploration (toporlogy.optimization.exploration; docs/olcumler/kesif_onkayit.md)."""
    import csv

    from toporlogy.execution.exploration_runs import (STANDARD_OUTPUTS, ConfigEvaluator, RunCache, config_hash,
                                                      objectives_from, parse_requirement, parse_variable)
    from toporlogy.optimization.design_space import DesignSpace
    from toporlogy.optimization.exploration import explore

    src = Path(a.config)
    raw = read_config(src)
    if is_history_config(raw):
        raise ConfigError("explore is not supported by the history path (analysis type history) yet", "explore")
    base = apply_overrides(raw, a.set)
    two = a.high_budget > 0
    if (a.low or a.high) and not two:
        raise ConfigError("--low / --high need --high-budget > 0 (two fidelities)", "--low")
    if not a.var:
        raise ConfigError("at least one --var KEY=LOW:HIGH", "--var")
    space = DesignSpace(tuple(parse_variable(t) for t in a.var))
    objectives = objectives_from(a.minimize, a.maximize)
    requirements = tuple(parse_requirement(t) for t in a.require)
    if not objectives and not requirements:
        raise ConfigError("give --minimize / --maximize or --require", "--minimize")
    if len(objectives) > 2:
        raise ConfigError("at most two objectives", "--minimize")
    # everything is checked before the first solve: paths, the corners of the box, output names, budgets
    resolved = resolve(base)
    problems: list[tuple[str, str]] = []
    fid = {"low": list(a.low), "high": list(a.high)}
    for f in (("low", "high") if two else ("high",)):
        for v in space.variables:
            ends = []
            for end in (v.lower, v.upper):
                val = int(end) if v.kind == "integer" else end
                try:
                    ends.append(config_hash(resolve(apply_overrides(base, [*fid[f], f"{v.name}={json.dumps(val)}"]))))
                except ConfigError as e:
                    problems += [(f"[{f} {v.name}={val}] {p}", m) for p, m in e.errors]
            if len(ends) == 2 and ends[0] == ends[1]:
                problems.append(("--var", f'"{v.name}" changes nothing in the resolved config (a raw config path, '
                                          'e.g. chain.0.rmin, is expected)'))
    if problems:
        raise ConfigError(problems)
    known = list(STANDARD_OUTPUTS) + list(build(resolved).constraint_names)
    for name in [o.output for o in objectives] + [r.output for r in requirements]:
        if name not in known:
            raise ConfigError(f'unknown output "{name}" (outputs: {", ".join(known)})', "--minimize/--require")
    explore_budget = a.budget if two else a.budget - a.candidates
    if explore_budget < space.dim + 3 or (two and a.high_budget < a.candidates + 4):
        raise ConfigError(f"budget too small: the exploration needs >= {space.dim + 3} analyses"
                          + (f" and --high-budget >= {a.candidates + 4}" if two else
                             f" plus the {a.candidates} candidate checks"), "--budget")
    root = Path(a.out) if a.out else _default_folder(resolved, "_explore")
    if (root / "exploration.json").is_file():
        err(kv("ERROR", f"{root} already holds an exploration; it is not overwritten"))
        err(kv("NEXT", f"{PROG} explore {a.config} ... --out <new folder>   (finished runs come from the cache)"))
        return EXIT_CONFIG
    cache = RunCache(a.cache or Path(resolved["output"]["folder"]) / "_cache",
                     "any-code" if a.reuse_any_code else "same-code")
    root.mkdir(parents=True, exist_ok=True)
    out(kv("EXPLORE", f"{resolved['name']}: {space.dim} variable{'s' if space.dim != 1 else ''}, budget "
           f"{a.budget}{f' cheap + {a.high_budget} expensive' if two else ''} -> {root}"))
    out(kv("cache", f"{cache.root} ({cache.entries()} finished runs)"))
    goal_names = list(dict.fromkeys([o.output for o in objectives] + [r.output for r in requirements]))
    out(kv("goal", "; ".join([f"{o.sense} {o.output}" for o in objectives] + [r.describe() for r in requirements])))
    count = [0]
    total = a.budget + a.high_budget          # an upper bound: an exploration may stop early
    width = len(str(total))

    def on_run(row: dict[str, Any]) -> None:
        count[0] += 1
        vals = "  ".join(f"{k.split('.')[-1]}={fval(v)}" for k, v in row["point"].items())
        if row["status"] != "ok":
            res = f"FAILED  {row['note']}"
        else:
            o = row["outputs"]
            res = "  ".join(f"{n} {fval(o[n])}" for n in goal_names if n in o)
            res += f"  {row['source']}" + (f" {fsec(row['seconds'])} s" if row["source"] == "run" else "")
            if row["run_status"] != "ok":
                res += f"  ({row['run_status']})"
        out(f"  [{count[0]:>{width}}/{total}] " + (f"{row['fidelity']:<4} " if two else "") + f"{vals}  -> {res}")

    def on_wave(w: dict[str, Any]) -> None:
        if "stage" in w:                       # a surrogate fit starts: seconds without a run line otherwise
            if w["stage"] == "sensitivity":
                out(kv("", "screening: Sobol indices of the surrogates ..."))
                return
            what = {"wave": f"wave {w['wave']}", "bridge": "bridge (co-Kriging)", "final": "final"}[w["stage"]]
            out(kv("", f"{what}: fitting the surrogates on {w['evaluations']} runs ..."))
            return
        q2 = "  ".join(f"Q2({k}) {v['q2']:.3f}" for k, v in w["diagnostics"].items())
        best = w.get("best_feasible_observed")
        line = (f"wave {w['wave']}: NROY {fpct(w['nroy_fraction'])}  {q2}"
                + (f"  best {fval(best)}" if best is not None else ""))
        if w.get("reachable") is False:
            line += f"  requirements look unreachable (min implausibility {w['min_implausibility']:.2f})"
        out(kv("", line))

    ev = ConfigEvaluator(base, cache, fidelity_overrides=fid if two else None, source=str(src), on_run=on_run,
                         workers=a.workers)
    res = explore(space, ev, budget=a.budget, objectives=objectives, requirements=requirements,
                  n_initial=a.initial, batch=a.batch, candidates=a.candidates, high_budget=a.high_budget,
                  seed=a.seed, callback=on_wave)
    (root / "exploration.json").write_text(res.to_json(), encoding="utf-8")
    head, rows = res.table()
    with open(root / "samples.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(head)
        writer.writerows(rows)
    fin = res.final
    runs_line = (f"{ev.stats['runs']} new, {ev.stats['cache']} from the cache"
                 + (f" ({ev.stats['other_code']} made by other code)" if ev.stats["other_code"] else "")
                 + f", {fin['counts']['failed']} failed, {ev.stats['not_ok_status']} with run status not ok"
                 + f"  -> {root / 'samples.csv'}")
    if res.stopped:
        out()
        out(kv("RESULT", f"exploration stopped: {res.stopped}"))
        out(kv("RUNS", runs_line))
        out(kv("NEXT", f"look at the failed runs in {root / 'samples.csv'}, then {PROG} explore {a.config} ... "
               "--out <new folder>   (finished runs come from the cache)"))
        return EXIT_FAIL
    region = fin["region"]
    out()
    out(kv("RANGE", f"not ruled out: {fpct(region['nroy_fraction'])} of the space (implausibility <= 3)"))
    if region.get("nroy_box"):
        trows = []
        for v in space.variables:
            lo, hi = region["nroy_box"][v.name]
            near = region.get("near_optimal_box", {}).get(v.name)
            trows.append([v.name, f"{fval(v.lower)} .. {fval(v.upper)}", f"{fval(lo)} .. {fval(hi)}",
                          "-" if not near else f"{fval(near[0])} .. {fval(near[1])}"])
        for line in table(["variable", "given", "not ruled out", "near optimal"], trows, [False] * 4):
            out("  " + line)
        for name, side in region.get("at_range_edge", []):
            out(kv("warning", f"the near-optimal region reaches the {side} limit of {name}: the best design may "
                   f"lie outside the given range; widen --var {name}"))
    cands = fin["candidates"]
    if cands:
        out(kv("CANDIDATES", f"{len(cands)} run with the {'expensive' if two else 'same'} analysis"))
        name = goal_names[0]
        crows = []
        for i, c in enumerate(cands, 1):
            vals = " ".join(f"{k.split('.')[-1]}={fval(v)}" for k, v in c["values"].items())
            p = c["predicted"][name]
            z = c.get("standardised_error", {}).get(name)
            verdict = "failed" if c["status"] != "ok" else "meets" if c.get("meets_requirements") else "misses"
            crows.append([str(i), vals, f"{fval(p['mean'])} +- {fval(p['sd'])}", fval(c["computed"].get(name)),
                          "-" if z is None else f"{z:+.1f}", verdict])
        for line in table(["#", "values", f"predicted {name}", "computed", "z", "requirements"], crows,
                          [True, False, False, True, True, False]):
            out("  " + line)
        miss = sum(1 for c in cands if c.get("surrogate_miss"))
        if miss:
            out(kv("warning", f"{miss} candidate(s) more than 3 standard deviations from the prediction: the "
                   "surrogate is not reliable there"))
    diag = fin["bridge"]["diagnostics"] if two else fin["exploration"]["diagnostics"]
    out(kv("SURROGATE", "  ".join(f"{k}: Q2 {v['q2']:.3f}{'' if v['trustworthy'] else ' (not trustworthy)'}"
                                  for k, v in diag.items())
           + ("  rho " + " ".join(f"{k} {'-' if r is None else f'{r:.3g}'}" for k, r in fin["bridge"]["rho"].items())
              if two else "")))
    inactive = fin.get("sensitivity", {}).get("inactive")
    if inactive:
        out(kv("SCREENING", f"no visible effect (total Sobol index < 0.01): {', '.join(inactive)}"))
    out(kv("RUNS", runs_line))
    best = fin.get("best_verified")
    if best is None:
        why = ("the requirements look unreachable in this space" if not region.get("reachable")
               else "no verified candidate meets every requirement")
        out(kv("RESULT", f"no verified design: {why}"))
        done = [e for e in res.evaluations if e.status == "ok"]
        for r in requirements:
            seen = [e.outputs[r.output] for e in done if r.output in e.outputs]
            if seen:
                closest = min(seen, key=lambda y: max(0.0, (r.lower if r.lower is not None else y) - y,
                                                      y - (r.upper if r.upper is not None else y)))
                out(kv("", f"closest {r.output} seen: {fval(closest)}  (required {r.describe()})"))
        out(kv("NEXT", f"widen the --var ranges or relax --require, then {PROG} explore {a.config} ..."))
        return EXIT_FAIL
    shown = "  ".join(f"{n} {fval(best['computed'][n])}" for n in goal_names)
    out(kv("RESULT", f"best verified design: {shown}  -> {root / 'exploration.json'}"))
    sets = [f"--set {k}={json.dumps(v)}" for k, v in best["values"].items()] + [f"--set {s}" for s in a.high]
    out(kv("NEXT", f"{PROG} run {a.config} {' '.join(sets)}"))
    return EXIT_OK


def cmd_compare(a: argparse.Namespace) -> int:
    try:
        runs = _load_runs(a.run_dirs)
    except FileNotFoundError as e:
        err(kv("ERROR", str(e)))
        err(kv("NEXT", f"{PROG} show <run folder>   (check that each folder is a finished run)"))
        return EXIT_CONFIG
    onames = {r["objective_name"] for r in runs}
    oname = onames.pop() if len(onames) == 1 else "objective"
    cnames: list[str] = []
    for r in runs:
        for c in r.get("constraints", []):
            if c["name"] not in cnames:
                cnames.append(c["name"])
    feasible = [r for r in runs if r["verdict"] == PASS and r.get("objective") is not None]
    best = min(feasible, key=lambda r: r["objective"]) if feasible else None
    header = ["  run", "status", oname, *cnames, "it", "s", "grey"]
    rows = []
    for r in runs:
        cv = {c["name"]: c["value"] for c in r.get("constraints", [])}
        rows.append([("* " if r is best else "  ") + Path(r["folder"]).name, r["status"], fobj(r.get("objective")),
                     *[fval(cv.get(n)) for n in cnames], str(r.get("iterations")), fsec(r.get("seconds")),
                     fpct(r.get("grey_fraction"))])
    numeric = [False, False, True, *[True] * len(cnames), True, True, True]
    for line in table(header, rows, numeric):
        out(line)
    if best is not None:
        out(f"* lowest {oname} with every constraint {PASS} on the returned design")
    out(kv("NEXT", f"{PROG} show {best['folder'] if best else runs[0]['folder']}"))
    return EXIT_OK


# ============================================================================================== list
def _wrap(prefix: str, items: Sequence[str], width: int = 100) -> list[str]:
    lines, cur = [], prefix
    for it in items:
        if len(cur) + len(it) + 2 > width and cur.strip():
            lines.append(cur.rstrip())
            cur = " " * len(prefix)
        cur += it + "  "
    lines.append(cur.rstrip())
    return lines


def cmd_list(a: argparse.Namespace) -> int:
    kinds = REGISTRY.kinds()
    if a.kind:
        k = a.kind.strip().lower()
        if k.endswith("s") and k[:-1] in kinds:
            k = k[:-1]
        if k not in kinds:
            err(kv("ERROR", f'unknown kind "{a.kind}"{suggest(k, kinds)}'))
            err(kv("NEXT", f"{PROG} list   (kinds: {', '.join(kinds)})"))
            return EXIT_CONFIG
        kinds = [k]
    for kind in kinds:
        nm = REGISTRY.names(kind)
        out(f"{kind}  - {KINDS[kind]} ({len(nm)})")
        w = max((len(n) for n in nm), default=0)
        for n in nm:
            e = REGISTRY.get(kind, n)
            ps = []
            for p in e.params.values():
                dv = "?" if p.required else json.dumps(p.default) if not isinstance(p.default, str) else p.default
                ps.append(f"{p.name}={dv}" + (f" [{p.unit}]" if p.unit else ""))
            for line in _wrap(f"  {n:<{w}}  ", ps or ["(no parameters)"]):
                out(line)
        out()
    out("? = required.  Units: lengths in the unit of h, forces in force units, E0 in force/length^2.")
    out(kv("NEXT", f"{PROG} validate <config>"))
    return EXIT_OK


# ============================================================================================== materials
_SHOW = {"Pa": (1e6, "MPa"), "W/m/K": (1.0, "W/(m K)"), "J/kg/K": (1.0, "J/(kg K)"), "kg/m^3": (1.0, "kg/m^3"),
         "J/m^3/K": (1e6, "MJ/(m^3 K)"), "1/K": (1e-6, "1e-6/K"), "1": (1.0, "")}


def _limits(items: Sequence[str]) -> dict[str, tuple[float | None, float | None]]:
    """``Fty>=250`` and ``rho<=3000`` in the units that ``materials`` prints."""
    from toporlogy.core.material_data import PROPERTY_UNITS
    lim: dict[str, tuple[float | None, float | None]] = {}
    for text in items:
        op = ">=" if ">=" in text else "<=" if "<=" in text else ""
        key, _, value = (t.strip() for t in text.partition(op)) if op else (text, "", "")
        try:
            v = float(value) * _SHOW[PROPERTY_UNITS[key]][0]
        except (KeyError, ValueError):
            raise ConfigError(f'expected <property> >= <number> or <= <number>, got "{text}" (properties: '
                              f"{', '.join(PROPERTY_UNITS)})", "--limit") from None
        lo, hi = lim.get(key, (None, None))
        lim[key] = (v, hi) if op == ">=" else (lo, v)
    return lim


def _show_card(path: str) -> int:
    """``materials --card``: every number of a material card with its class, and the 22 fields of its record."""
    import yaml

    from toporlogy.optimization.material_cards import load_material_card
    try:
        card = load_material_card(yaml.safe_load(Path(path).read_text(encoding="utf-8")))
    except OSError as e:
        err(kv("ERROR", f"cannot read the card {path}: {e.strerror or e}"))
        return EXIT_CONFIG
    except (ValueError, yaml.YAMLError) as e:
        err(kv("ERROR", f"{path}: {e}"))
        return EXIT_CONFIG
    out(kv("CARD", f"{card.name}  (schema {card.schema}, model {card.kind or 'none'})"))
    out(kv("numbers", card.label))
    rows = []
    for key, kind in card.classes().items():
        prop = card.properties.get(key.removeprefix("properties.")) if key.startswith("properties.") else None
        d = prop.datum if prop is not None else card.datum(key)
        of = "" if d is None else f"[{d.source}] {d.where}" if d.source != "NOT RECORDED" else (
            f"calibration {d.calibration}" if d.calibration else d.reason)
        rows.append((key, kind, of))
    for line in table(("number", "class", "from"), rows, (False, False, False)):
        out("  " + line)
    for key, value in card.record().items():
        out(f"  {key:18s} {value}")
    return EXIT_OK


def cmd_materials(a: argparse.Namespace) -> int:
    """List the engineering materials, print one of them with its sources, rank them by a selection index, or show a
    material card."""
    from toporlogy.core.material_data import DATA_SOURCES, ENGINEERING_MATERIALS, PROPERTY_UNITS, engineering_material
    from toporlogy.core.material_selection import SELECTION_INDICES, rank_materials

    def show(m: Any, key: str, T: float | None) -> str:
        try:
            return fval(m.at(key, T) / _SHOW[PROPERTY_UNITS[key]][0])
        except (KeyError, ValueError):
            return "-"
    if a.card:
        return _show_card(a.card)
    if a.indices:
        for line in table(("index", "formula", "goal"), [(i.id, i.formula(), i.goal) for i in
                                                         SELECTION_INDICES.values()], (False, False, False)):
            out(line)
        out(kv("NEXT", f"{PROG} materials --rank light_stiff_beam"))
        return EXIT_OK
    try:
        if a.rank:
            r = rank_materials(a.rank, a.at, _limits(a.limit), a.ids or None)
            keys = [k for k in r.index.powers][:4]
            rows = [(x.material.id, f"{x.relative:.3f}", *(show(x.material, k, None if k == "rho" else a.at)
                                                           for k in keys)) for x in r.ranked]
            where = "room temperature" if a.at is None else f"{a.at:g} K"
            out(kv("INDEX", f"{r.index.formula()}  ({r.index.goal}; largest is best; {where})"))
            for line in table(("material", "relative", *(f"{k} {_SHOW[PROPERTY_UNITS[k]][1]}".strip() for k in keys)),
                              rows, (False, True, *(True for _ in keys))):
                out(line)
            for i, why in r.skipped.items():
                out(kv("skipped", f"{i}: {why}"))
            return EXIT_OK if r.ranked else EXIT_FAIL
        if a.ids:
            for m in [engineering_material(i) for i in a.ids]:
                out(kv("MATERIAL", f"{m.id}  {m.name}"))
                out(kv("condition", m.condition))
                rows = []
                for k in m.properties():
                    if a.at is not None and show(m, k, a.at) == "-":
                        continue
                    rows.append((k, show(m, k, a.at), _SHOW[PROPERTY_UNITS[k]][1], m.source_of(k, a.at)))
                for line in table(("property", "value", "unit", "source"), rows, (False, True, False, False)):
                    out("  " + line)
                for k, law in m.laws.items():
                    out(f"  {k}(T): {law.domain[0]:g} ... {law.domain[1]:g} K")
                if m.note:
                    out(kv("note", m.note))
            for key in sorted({s.split(",")[0].split(":")[0] for i in a.ids for m in [engineering_material(i)]
                               for k in m.properties() if k != "rho_cp" for s in [m.source_of(k)]}):
                src = DATA_SOURCES[key]
                out(kv("source", f"{key}: {src.title}; {src.where}; {src.licence}"))
            out(kv("use", f'in a config with units: "@{engineering_material(a.ids[0]).id}.E"'))
            return EXIT_OK
    except KeyError as e:
        err(kv("ERROR", str(e.args[0])))
        return EXIT_CONFIG
    except ConfigError as e:
        err(kv("ERROR", "; ".join(m for _, m in e.errors)))
        return EXIT_CONFIG
    rows = [(m.id, m.name, show(m, "E", None), show(m, "rho", None), show(m, "Fty", None), show(m, "k", None))
            for m in ENGINEERING_MATERIALS.values()]
    for line in table(("id", "name", "E MPa", "rho kg/m^3", "Fty MPa", "k W/(m K)"), rows,
                      (False, False, True, True, True, True)):
        out(line)
    out("Room temperature (laws at 293 K; '-': not in the sources read or outside a law's interval).")
    out(kv("NEXT", f"{PROG} materials <id> [--at KELVIN]   |   {PROG} materials --indices"))
    return EXIT_OK


# ============================================================================================== evidence
def cmd_assumptions(a: argparse.Namespace) -> int:
    """The register of assumptions, or one of them with everything that rests on it."""
    import textwrap

    from toporlogy.configuration.assumptions import ASSUMPTIONS, OF_AN_ANALYSIS
    from toporlogy.configuration.claims import resting_on, theories_resting_on

    def show(key: str, text: str) -> None:
        print("\n".join(textwrap.wrap(text, 116, initial_indent=f"  {key:14s}", subsequent_indent=" " * 16)))
    if a.name is None:
        for q in ASSUMPTIONS.values():
            print(f"{q.id}  ({q.basis}; {len(resting_on(q.id))} claim(s))")
            print("\n".join(textwrap.wrap(q.says, 112, initial_indent="    ", subsequent_indent="    ")))
        return EXIT_OK
    if a.name not in ASSUMPTIONS:
        print(f"no assumption {a.name!r}{suggest(a.name, tuple(ASSUMPTIONS))}", file=sys.stderr)
        return EXIT_CONFIG
    q = ASSUMPTIONS[a.name]
    print(f"{q.id} ({q.basis})")
    show("says", q.says)
    show("otherwise", q.otherwise)
    for t in q.shown:
        show("measured", t)
    for c in resting_on(q.id):
        show("claim", f"{c.id}: {c.statement}")
    for where in theories_resting_on(q.id):
        show("theory", where)
    if q.id in OF_AN_ANALYSIS:
        show("analysis", "analyse says whether it holds, or leaves it open; section `assumptions` of the file")
    return EXIT_OK


def cmd_evidence(a: argparse.Namespace) -> int:
    """State of the main claims (:mod:`toporlogy.configuration.claims`), the chain of one, the sources of an object."""
    import textwrap

    from toporlogy.configuration import claims as C
    from toporlogy.configuration.assumptions import assumption_text
    from toporlogy.references import REFERENCES
    root, run = C.repository(), C.confirmed_run()
    if a.ykn:
        from toporlogy.configuration.ykn import write_ykn, ykn_notes
        print(f"{write_ykn(Path(a.ykn), ykn_notes(run, root))} notes in {a.ykn}; ykn check --store {a.ykn}")
        return EXIT_OK

    def show(key: str, text: str) -> None:
        print("\n".join(textwrap.wrap(text, 116, initial_indent=f"  {key:14s}", subsequent_indent=" " * 16,
                                      break_on_hyphens=False, break_long_words=False)))

    def chain(c: C.Claim) -> None:
        s = C.claim_state(c, run, root)
        print(f"{c.id}: {C.label(s)}")
        for r in s.reasons:
            show("because", r)
        show("statement", c.statement)
        show("equation", f"{c.equation} ({c.written_in})")
        for x in c.sources:
            show("source", f"{REFERENCES[x.key].format()} {x.read}" + (f": {x.used}" if x.used else ""))
        for name in c.assumptions:
            show("assumed", f"{name}: {assumption_text(name)}")
        show("code", ", ".join(c.code))
        for e in c.evidence:
            show("test", f"{e.test}, {e.kind}: {e.shows}: {e.number} ({e.record})")
        show("shown for", c.scope)
        show("not shown", c.not_shown)
    if a.name is None:
        runs = ", ".join(r.get("date", "?") for r in run["runs"]) or "none"
        print(f"{len(C.CLAIMS)} main claims; confirmed runs of their tests: {runs}\n")
        for c in C.CLAIMS:
            print(f"{c.id:20s} {C.label(C.claim_state(c, run, root))}")
            print("\n".join(textwrap.wrap(c.statement, 112, initial_indent="    ", subsequent_indent="    ")))
        print("\nEverything else: see docs/vv_katalog.md; what stands in neither is NOT VERIFIED.")
        return EXIT_OK
    found = [c for c in C.CLAIMS if a.name == c.id]
    if not found:
        def fits(x: str) -> bool:
            module, _, obj = x.partition(":")
            return a.name in (obj, module, module.removeprefix("toporlogy."), module.rsplit(".", 1)[-1])
        found = [c for c in C.CLAIMS if any(fits(x) for x in c.code)]
    for c in found:
        chain(c)
        print()
    cited = []
    if a.name not in {c.id for c in C.CLAIMS}:
        from toporlogy.configuration.ykn import citations
        cited = [o for o in citations() if o.name == a.name or o.name.endswith(f".{a.name}")]
    for o in cited:
        print(f"{o.name} names as its sources")
        for k in o.keys:
            show("source", REFERENCES[k].format())
    if found or cited:
        return EXIT_OK
    print(f"{a.name}: NOT VERIFIED here: no main claim and no citation names it. docs/vv_katalog.md may know more.")
    return EXIT_FAIL


def cmd_times(a: argparse.Namespace) -> int:
    """Where the time goes for a CAD file, from reading to stresses."""
    from toporlogy.execution.part_times import part_times

    def tell(name: str, v: Mapping[str, Any]) -> None:
        said = v.get("what") or v.get("failed", "")
        print(f"  {name:<16} {v['seconds']:9.3f} s {(v['memory'] or 0) / 1e6:8.0f} MB  {said}", flush=True)
    r = part_times(a.part, a.cells, tell=tell)
    late = max(r["stages"].items(), key=lambda q: q[1].get("seconds", 0.0))
    print(f"{r.get('faces', 0)} faces; the slowest: {late[0]}, {late[1].get('seconds', 0.0):.3g} s")
    if a.out:
        Path(a.out).write_text(json.dumps(r, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return EXIT_FAIL if any("failed" in v for v in r["stages"].values()) else EXIT_OK


def cmd_ladder(a: argparse.Namespace) -> int:
    """``bench --ladder`` (toporlogy.execution.ladder)."""
    from toporlogy.execution.ladder import ladder_table, run_ladder, write_ladder

    def say(r: dict[str, Any]) -> None:
        out(kv("STEP", f"{r['element']} {r['method']}, {r['unknowns']} unknowns: {r['status']}"))
    rec = run_ladder(a.ladder, modes=a.modes, modes_up_to=1e5, say=say, memory=a.memory, timeout=a.timeout)
    head, rows = ladder_table(rec)
    for line in table(head, rows, (False, False, *[True] * (len(head) - 3), False)):
        out(line)
    for path in (a.json, a.csv):
        if path:
            write_ladder(rec, path)
            out(kv("RECORD", str(path)))
    return EXIT_FAIL if any(r["status"].startswith(("failed", "less exact")) for r in rec["steps"]) else EXIT_OK


def cmd_bench(a: argparse.Namespace) -> int:
    from toporlogy.execution import bench
    if a.ladder:
        return cmd_ladder(a)
    if (a.old or a.law != "j2" or a.element != "H8") and not a.bar:
        err(kv("ERROR", "--law, --element and --old belong to --bar N"))
        return EXIT_CONFIG
    before = None
    try:
        if a.compare:
            before = json.loads(Path(a.compare).read_text(encoding="utf-8"))
        parts = [] if a.no_parts else bench.run_parts(a.part or None, a.quick)
    except (ValueError, FileNotFoundError) as e:
        err(kv("ERROR", str(e)))
        return EXIT_CONFIG
    if parts:
        head, rows = bench.part_table(parts)
        for line in table(head, rows, (False, False, True, True, False, True, False)):
            out(line)
    bars: list[dict[str, Any]] = []
    for n in a.bar:
        bars += (bench.bars_against_old(n, a.law, a.element, a.timeout) if a.old else
                 [bench.run_bar(n, a.law, a.element, timeout=a.timeout)])
    if bars:
        head, rows = bench.bar_table(bars)
        for line in table(head, rows, (False, *[True] * (len(head) - 1))):
            out(line)
    rec = bench.record(parts, bars)
    env = rec["environment"]
    out(kv("MACHINE", f"{env['processor']}, {env['cores']} cores, {env['blas']}, threads "
           + (", ".join(f"{k}={v}" for k, v in env["threads"].items() if v) or "not set") + f"; {env['platform']}"))
    if a.json:
        Path(a.json).write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
        out(kv("RECORD", str(a.json)))
    if before is not None:
        worse = bench.compare_records(rec, before, a.worse)
        for w in worse:
            out(kv("WORSE", w))
        if worse:
            return EXIT_FAIL
        out(kv("COMPARE", f"no ratio or count worse by more than a factor {a.worse:g} than in {a.compare}"))
    return EXIT_FAIL if any("failed" in b for b in bars) else EXIT_OK


def cmd_datasets(a: argparse.Namespace) -> int:
    """The measured data sets that are known, one of them, or whether downloaded files are the right ones."""
    from toporlogy.configuration.datasets import check_files, read_datasets
    known = read_datasets(a.file)
    if a.name is None:
        rows = [[e.name, e.family, e.state, e.licence[:28], e.numbers_seen, str(e.checked)] for e in known.values()]
        for line in table(("name", "family", "state", "licence", "numbers seen", "checked"), rows, (False,) * 6):
            out(line)
        return EXIT_OK
    if a.name not in known:
        raise ConfigError(f'no data set "{a.name}"{suggest(a.name, list(known))} in {a.file}')
    e = known[a.name]
    if a.check is not None:
        found = check_files(e, a.check)
        for name, state in found.items():
            out(f"{state:<20}{name}")
        if not found:
            out(f"{e.name} lists no files")
        return EXIT_OK if found and set(found.values()) == {"as listed"} else EXIT_FAIL
    for k in ("title", "link", "licence", "state", "blocker", "read", "specimens", "conditions", "repeats",
              "uncertainty", "numbers_seen", "split", "compare_with", "notes"):
        if getattr(e, k):
            out(kv(k, str(getattr(e, k))))
    out(kv("measured", ", ".join(f"{q} [{u}]" for q, u in e.measured.items())))
    return EXIT_OK


def cmd_benchmarks(a: argparse.Namespace) -> int:
    from toporlogy.configuration.benchmarks import read_manifests
    from toporlogy.execution import benchmark_runs as br
    from toporlogy.execution.record import environment
    try:
        known = read_manifests(a.folder)
        for name in a.name:
            if name not in known:
                raise ConfigError(f'no benchmark "{name}"{suggest(name, list(known))} in {a.folder}')
        chosen = [known[n] for n in a.name] if a.name else list(known.values())
        failed, machine = False, environment() if a.run else None
        for m in chosen if a.run else ():
            r = br.run_benchmark(m, Path(a.folder) / f"{m.benchmark}.yaml", machine=machine)
            failed |= r["verdict"] != "PASS"
            if not a.no_record:
                br.append_run(a.folder, r)
            out(kv(r["verdict"], f"{m.benchmark}  {m.title}  ({r['seconds']:.1f} s)"
                   + (f": {r['message']}" if r["message"] else "")))
            for line in table(*_judged(r)):
                out("  " + line)
        if a.run:
            return EXIT_FAIL if failed else EXIT_OK
        rows = []
        for m in chosen:
            s = br.standing(m, br.read_runs(a.folder, m.benchmark))
            last = s["last"]
            rows.append([m.benchmark, m.title, ",".join(m.tasks), m.level, s["verdict"],
                         last["date"][:10] if last else "-", (last["environment"]["git"] or "-")[:8] if last else "-",
                         str(s["runs"]), str(s["not_passed"]), s["why"]])
            if a.name and last:
                rows[-1][-1] = s["why"] or f"falsifier: {m.falsifier}"
    except br.BrokenRecord as e:
        err(kv("ERROR", str(e)))
        return EXIT_CONFIG
    except ConfigError as e:
        err(kv("CONFIG ERROR", a.folder))
        for where, message in e.errors:
            err(f"  {where}  {message}" if where else f"  {message}")
        return EXIT_CONFIG
    for line in table(("name", "title", "tasks", "level", "state", "date", "code", "runs", "missed", "note"), rows,
                      (False,) * 7 + (True, True, False)):
        out(line)
    for m in chosen if a.name else ():
        last = br.standing(m, br.read_runs(a.folder, m.benchmark))["last"]
        if last:
            out()
            for line in table(*_judged(last)):
                out(line)
    return EXIT_OK


def _judged(run: dict[str, Any]) -> tuple[tuple[str, ...], list[list[str]], tuple[bool, ...]]:
    """The quantities of one run of a benchmark as a table."""
    def number(v: Any) -> str:
        return "-" if v is None else f"{float(v):.6g}"
    head = ("quantity", "value", "reference", "unit", "difference", "metric", "limit", "")
    rows = [[j["name"], number(j["value"]), number(j["reference"]), j["unit"], number(j["difference"]), j["metric"],
             number(j["limit"]), "ok" if j["passed"] else "MISSED"] for j in run["judged"]]
    return head, rows, (False, True, True, False, True, False, True, False)


# ============================================================================================== parser
def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog=PROG, description="Density-based topology optimisation from a YAML/JSON "
                                "config.", epilog=f"example: {PROG} run study.yaml --set run.max_iter=50   "
                                "| exit codes: 0 ok, 1 not converged / constraint violated or unverified / "
                                "objective unverified / post check failed, "
                                "2 config error")
    sub = p.add_subparsers(dest="command", required=True, metavar="command")
    r = sub.add_parser("run", help="run a config (one run folder; with --sweep one subfolder per combination)")
    r.add_argument("config", help="YAML or JSON config file")
    r.add_argument("--out", metavar="DIR", help="run folder (default: <output.folder>/<date-time>_<name>)")
    r.add_argument("--set", action="append", default=[], metavar="KEY.PATH=VALUE",
                   help="override a config value, e.g. --set chain.1.rmin=2.0 (repeatable)")
    r.add_argument("--sweep", action="append", default=[], metavar="KEY.PATH=V1,V2",
                   help="run every combination of the listed values (repeatable: cartesian product)")
    r.add_argument("-q", "--quiet", action="store_true", help="no per-iteration lines")
    r.add_argument("--resume", action="store_true",
                   help="continue in --out: a sweep (same request; finished runs are not re-run) or one run "
                        "from its checkpoint.ckpt (run.checkpoint_every > 0)")
    y = sub.add_parser("analyse", help="stress analysis of a part from one file: mesh, supports, loads, limits, report")
    y.add_argument("config", nargs="?", help="YAML file (docs: toporlogy.configuration.analysis)")
    y.add_argument("--out", metavar="DIR", help="folder for the results (default: <output.folder>/<date-time>_<name>)")
    y.add_argument("--check", action="store_true",
                   help="only read, mesh and check the model; prints the names of its faces and regions")
    y.add_argument("--keys", nargs="?", const="", metavar="WORD",
                   help="show the entries of an analysis file with their keys, all or those with a WORD (load, tie, …)")
    y.add_argument("--meshes", type=int, default=0, metavar="N",
                   help="also on N - 1 coarser meshes (N from 3 on): order of convergence and an error budget")
    y.add_argument("--scatter", action="store_true",
                   help="also with every draw of the numbers in its section scatter: how often limits are missed")
    ca = sub.add_parser("calibrate", help="numbers of a material law from tests, with error bars, what the tests "
                                          "cannot say, tests that were held back, and a material card")
    ca.add_argument("config", help="the file with the tests (examples/calibration)")
    ca.add_argument("--out", default=None, metavar="DIR", help="folder of the results (runs/<file>_calibration)")
    x = sub.add_parser("crosscheck", help="calculate a part here and in CalculiX and compare; without that program: "
                       "NOT VERIFIED")
    x.add_argument("config", help="the file of an analysis")
    x.add_argument("--case", action="append", default=[], metavar="NAME", help="only this load case (repeatable)")
    x.add_argument("--out", metavar="DIR", help="folder for input files, answers and the comparison")
    v = sub.add_parser("validate", help="check a config and print the problem summary (no solve)")
    v.add_argument("config", help="YAML or JSON config file")
    v.add_argument("--set", action="append", default=[], metavar="KEY.PATH=VALUE", help="override (repeatable)")
    v.add_argument("--derivatives", action="store_true",
                   help="also hold the gradients of all responses to their values (about 34 evaluations of the model)")
    s = sub.add_parser("show", help="summary of a finished run")
    s.add_argument("run_dir", help="run folder")
    h = sub.add_parser("report", help="one HTML page about a finished run: design, histories, checks, what is verified")
    h.add_argument("run_dir", help="run folder")
    h.add_argument("--out", metavar="FILE", help="file to write (default: <run folder>/report.html)")
    c = sub.add_parser("compare", help="table of several runs (a sweep folder expands to its runs)")
    c.add_argument("run_dirs", nargs="+", help="run folders or sweep folders")
    e = sub.add_parser("explore", help="explore design variables with a surrogate, narrow their range and verify "
                       "candidates (runs are cached)")
    e.add_argument("config", help="YAML or JSON config file")
    e.add_argument("--var", action="append", default=[], metavar="KEY.PATH=LOW:HIGH[:int][:log]",
                   help="a design variable (repeatable), e.g. --var constraints.0.upper=0.3:0.6")
    e.add_argument("--minimize", action="append", default=[], metavar="OUTPUT",
                   help="output to minimise: objective, a constraint name, seconds, ... (at most two objectives)")
    e.add_argument("--maximize", action="append", default=[], metavar="OUTPUT", help="output to maximise")
    e.add_argument("--require", action="append", default=[], metavar="OUTPUT<=V|OUTPUT>=V|OUTPUT=LO:HI[~SD]",
                   help="a requirement (repeatable); ~SD adds a model discrepancy standard deviation")
    e.add_argument("--budget", type=int, required=True, metavar="N",
                   help="analyses (one fidelity: including the --candidates checks; two: the cheap ones)")
    e.add_argument("--high-budget", type=int, default=0, metavar="N",
                   help="expensive analyses for the bridge and the checks (0 = one fidelity)")
    e.add_argument("--low", action="append", default=[], metavar="KEY.PATH=VALUE",
                   help="override of the cheap analysis, e.g. --low domain.shape=[60,20] (repeatable)")
    e.add_argument("--high", action="append", default=[], metavar="KEY.PATH=VALUE",
                   help="override of the expensive analysis (repeatable)")
    e.add_argument("--initial", type=int, metavar="N", help="initial design size (default 10 x variables, capped)")
    e.add_argument("--batch", type=int, default=4, metavar="N", help="analyses chosen per wave (default 4)")
    e.add_argument("--candidates", type=int, default=3, metavar="N", help="diverse designs verified (default 3)")
    e.add_argument("--seed", type=int, default=0)
    e.add_argument("--set", action="append", default=[], metavar="KEY.PATH=VALUE", help="override (repeatable)")
    e.add_argument("--out", metavar="DIR", help="exploration folder (default: <output.folder>/<date>_<name>_explore)")
    e.add_argument("--cache", metavar="DIR", help="run cache (default: <output.folder>/_cache)")
    e.add_argument("--reuse-any-code", action="store_true",
                   help="reuse cached runs made by another version of the code (counted in the report)")
    e.add_argument("--workers", type=int, default=1, metavar="N",
                   help="processes for the runs of a wave (default 1; each uses TOPORLOGY_TORCH_THREADS threads)")
    li = sub.add_parser("list", help="registered components with their parameters")
    li.add_argument("kind", nargs="?", help=f"one kind: {', '.join(KINDS)}")
    m = sub.add_parser("materials", help="engineering materials with sources; ranking by a selection index")
    m.add_argument("ids", nargs="*", metavar="ID", help="print these materials (or rank only these)")
    m.add_argument("--at", type=float, metavar="KELVIN", help="temperature of the property laws")
    m.add_argument("--rank", metavar="INDEX", help='selection index, or powers as in "E^0.5/rho"')
    m.add_argument("--limit", action="append", default=[], metavar="PROPERTY>=V|<=V",
                   help="with --rank: a limit in the printed units, e.g. --limit Fty>=250 (repeatable)")
    m.add_argument("--indices", action="store_true", help="list the selection indices")
    m.add_argument("--card", metavar="FILE", help="show a material card (YAML): class and source of every number, 22 "
                   "fields of its record")
    q = sub.add_parser("evidence", help="what the main claims of the library rest on, and whether the code on this "
                       "machine is the code that was tested")
    q.add_argument("name", nargs="?", help="a claim, a module or an object, e.g. open_hole_strength or Chaboche")
    q.add_argument("--ykn", metavar="DIR", help="write every citation and claim as notes for YKN")
    q = sub.add_parser("assumptions", help="what the methods of the library take for granted, and what rests on one of "
                       "these assumptions")
    q.add_argument("name", nargs="?", help="an assumption, e.g. small_displacements")
    k = sub.add_parser("times", help="where the time goes for a CAD file, from reading to stresses")
    k.add_argument("part", help="a .step, .iges or .brep file")
    k.add_argument("--cells", type=float, default=20_000, help="about how many tetrahedra (20000)")
    k.add_argument("--out", help="JSON file with the numbers and the machine")
    k = sub.add_parser("benchmarks", help="benchmarks with a reference written down before the run: list, run, keep")
    k.add_argument("name", nargs="*", help="only these, e.g. B01 (default: all)")
    k.add_argument("--folder", default="science/benchmarks", metavar="DIR", help="where the files are "
                   "(default science/benchmarks)")
    k.add_argument("--run", action="store_true", help="calculate and compare; exit code 1 unless all pass")
    k.add_argument("--no-record", action="store_true", help="with --run: do not add the run to the ones that are kept")
    d = sub.add_parser("datasets", help="measurements to compare with: source, licence, state; --check for downloaded "
                       "files")
    d.add_argument("name", nargs="?", help="only this set, with all that is known about it")
    d.add_argument("--file", default="science/datasets.yaml", help="the list (default: %(default)s)")
    d.add_argument("--check", metavar="FOLDER", help="are the files in FOLDER those of the entry?")
    b = sub.add_parser("bench", help="measure ten parts of an analysis against references, and whole problems")
    b.add_argument("--part", action="append", default=[], metavar="NAME", help="only this part (repeatable)")
    b.add_argument("--quick", action="store_true", help="small sizes")
    b.add_argument("--no-parts", action="store_true", help="only the bars of --bar")
    b.add_argument("--bar", type=int, nargs="+", default=[], metavar="N",
                   help="elastic-plastic bar 4N x N x N in two steps, each size in a process of its own "
                        "(N = 8, 14, 20, 27: about 8 000, 38 000, 107 000, 256 000 unknowns)")
    b.add_argument("--law", default="j2", choices=("j2", "finite-j2", "drucker-prager"), help="material of the bar")
    b.add_argument("--element", default="H8", choices=("H8", "T10"))
    b.add_argument("--old", action="store_true", help="the bar also with the element products and the factorisation "
                   "of the library before December 2026 (slow)")
    b.add_argument("--timeout", type=float, metavar="S",
                   help="give up a bar or a step of the ladder after S seconds")
    b.add_argument("--ladder", type=float, nargs="+", default=[], metavar="N",
                   help="only this: a block with stiff cubes at about N unknowns each (1e3 1e4 1e5 1e6), H8 and T10, "
                        "iterative and direct, all to the same accuracy; with --modes, --memory, --csv")
    b.add_argument("--modes", type=int, default=0, metavar="N",
                   help="also N natural frequencies on steps of the ladder with at most 100 000 unknowns")
    b.add_argument("--memory", type=float, metavar="GB", help="a step of the ladder that needs more is blocked")
    b.add_argument("--csv", metavar="FILE", help="the steps of the ladder as a table")
    b.add_argument("--json", metavar="FILE", help="write the record")
    b.add_argument("--compare", metavar="FILE", help="ratios and counts against an earlier record; exit code 1 when "
                   "one is worse by more than --worse")
    b.add_argument("--worse", type=float, default=1.5, metavar="F", help="factor for --compare (default 1.5)")
    return p


def main(argv: Sequence[str] | None = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        with contextlib.suppress(AttributeError, ValueError):
            stream.reconfigure(errors="replace")  # type: ignore[union-attr]
    args = list(sys.argv[1:] if argv is None else argv)
    if args and args[0].lower() in COMMANDS:          # commands are case-insensitive
        args[0] = args[0].lower()
    a = parser().parse_args(args)
    handlers = {"run": cmd_run, "validate": cmd_validate, "show": cmd_show, "compare": cmd_compare,
                "list": cmd_list, "explore": cmd_explore, "materials": cmd_materials, "report": cmd_report,
                "bench": cmd_bench, "benchmarks": cmd_benchmarks, "evidence": cmd_evidence,
                "assumptions": cmd_assumptions, "analyse": cmd_analyse,
                "calibrate": cmd_calibrate, "crosscheck": cmd_crosscheck, "datasets": cmd_datasets,
                "times": cmd_times}
    if a.command in ("run", "explore"):
        return _with_torch_threads(lambda: _dispatch(handlers, a))
    return _dispatch(handlers, a)


def _with_torch_threads(fn: Any) -> int:
    """Set torch's threads once for the whole command (TOPORLOGY_TORCH_THREADS, default 1 = Study.run's default), so
    every Study.run of a sweep finds them set and does not switch; restored afterwards."""
    import torch
    before = torch.get_num_threads()
    n = int(os.environ.get("TOPORLOGY_TORCH_THREADS", "1"))
    if n < 1:
        raise ValueError("TOPORLOGY_TORCH_THREADS must be >= 1")
    torch.set_num_threads(n)
    try:
        out: int = fn()
        return out
    finally:
        torch.set_num_threads(before)


def _dispatch(handlers: dict[str, Any], a: argparse.Namespace) -> int:
    try:
        code: int = handlers[a.command](a)
        sys.stdout.flush()
        return code
    except ConfigError as e:
        again = a.command if a.command in ("analyse", "calibrate", "crosscheck") else "validate"
        return report_config_error(e, getattr(a, "config", ""), again)
    except OSError as e:                    # the reader closed the pipe ("toporlogy list | head"; EINVAL on Windows)
        closed = e.filename is None and e.errno in (errno.EPIPE, errno.EINVAL)
        if not closed or a.command in ("run", "explore", "report"):     # these leave files behind: not a normal end
            raise
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())      # nothing is left to print at exit
        return EXIT_OK
