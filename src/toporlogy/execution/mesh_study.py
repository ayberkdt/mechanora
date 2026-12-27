"""One analysis on several meshes: order of convergence and an error budget for every limit and every number asked for.

``python -m toporlogy analyse FILE --meshes 3`` runs the file as it is and with cells ``ratio`` times, ``ratio``² times
… as large, and hands the numbers to :func:`~toporlogy.core.error_budget.mesh_study`. What the file fixes by numbers of
cells (``cells``, ``n``, ``through``) is divided by the same factor and rounded, so the size of a mesh is taken from
what it became: (volume / cells)^(1/dim). A mesh from a file cannot be made coarser and is refused, and so is
``solve.error``, which makes the meshes itself.

**Shares** of the budget of a limit: the cells from the study; the equations from the balance of the solution; the time
steps of a history from one more run of the coarsest mesh with half the step, twice the difference (backward Euler and
the return to the yield surface are of first order). Scatter of the input, measurements and what the model leaves out
are unknown to a file and are listed as that.

The orders that a smooth solution has with cells of degree k: stresses and strains k to 2k (recovered at the nodes, one
more than the cells give), everything else k + 1 to 2k.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import Analysis, read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.error_budget import ErrorBudget, MeshStudy, Share, mesh_study
from toporlogy.execution.analyse import Outcome, run_analysis

__all__ = ["StudiedMeshes", "coarser", "study_meshes"]

_COUNTS = ("n", "through")
_LOCAL = ("stress", "strain", "failure", "contact", "joint")


def coarser(raw: Mapping[str, Any], factor: float) -> dict[str, Any]:
    """The content of a file with cells ``factor`` times as large."""
    out = copy.deepcopy(dict(raw))

    def fewer(v: Any) -> int:
        return max(1, round(float(v) / factor))

    def part(p: dict[str, Any]) -> None:
        if p.get("type") == "file":
            raise ConfigError("a mesh from a file cannot be made coarser", "part.type")
        if "cells" in p:
            p["cells"] = [fewer(v) for v in p["cells"]]
        for one in (p, *(p.get("layers") or []), *(p.get("plies") or [])):
            for k in _COUNTS:
                if one.get(k):
                    one[k] = fewer(one[k])
        if isinstance(p.get("mesh"), dict):
            mesh(p["mesh"])

    def mesh(m: dict[str, Any]) -> None:
        for k in ("size", "arc"):
            if m.get(k) is not None:
                m[k] = _times(m[k], factor)
        if m.get("near"):
            m["near"] = {k: _times(v, factor) for k, v in m["near"].items()}
        if m.get("layers"):
            m["layers"] = fewer(m["layers"])
    if out.get("part"):
        part(out["part"])
    for p in (out.get("parts") or {}).values():
        part(p)
    if out.get("mesh"):
        mesh(out["mesh"])
    return out


def _times(v: Any, factor: float) -> Any:
    """A number, or a number with its unit in a text, times ``factor``."""
    if not isinstance(v, str):
        return float(v) * factor
    head, *unit = v.split(maxsplit=1)
    return " ".join([repr(float(head) * factor), *unit])


@dataclass
class StudiedMeshes:
    """``runs``: the finest mesh first; ``sizes`` of their cells; ``limits`` and ``results``: one entry for every limit
    and number of the file, as they go into ``results.json``; ``halved``: the run with half the time step."""

    runs: list[Outcome]
    sizes: list[float]
    limits: list[dict[str, Any]]
    results: list[dict[str, Any]]
    halved: Outcome | None = None

    @property
    def told(self) -> dict[str, Any]:
        return {"meshes": [{"cells": o.model.mesh.n_cells, "unknowns": o.summary["mesh"]["unknowns"], "size": h}
                           for o, h in zip(self.runs, self.sizes, strict=True)],
                "limits": self.limits, "results": self.results}


def _formal(kind: str, degree: int) -> tuple[float, float]:
    return (float(degree), 2.0 * degree) if kind in _LOCAL else (float(degree + 1), 2.0 * max(degree, 1))


def study_meshes(a: Analysis, meshes: int = 3, ratio: float = 1.5, say: Callable[[str], None] = lambda s: None
                 ) -> StudiedMeshes:
    """See the module notes. The first run is the file as it is."""
    if meshes < 3 or not ratio > 1.0:
        raise ConfigError("a mesh study needs three meshes or more and a ratio above 1", "solve")
    if a.spec["solve"]["error"] is not None:
        raise ConfigError("makes its own meshes; leave it out for a study on given ones", "solve.error")
    if not a.is_elastic:
        raise ConfigError("a mesh study is about stresses and motions; this file has temperatures only", "heat")
    files = [a, *(read_analysis(coarser(a.raw, ratio ** k), a.folder) for k in range(1, meshes))]
    runs = []
    for one in files:
        runs.append(run_analysis(one, say))
        o = runs[-1]
        if len(o.summary["limits"]) != len(runs[0].summary["limits"]):
            raise ConfigError("the meshes do not answer the same questions", "limits")
    sizes = [(float(o.model.problem.geom.dV.sum()) / o.model.mesh.n_cells) ** (1.0 / o.model.dim) for o in runs]
    if any(y <= 1.02 * x for x, y in zip(sizes, sizes[1:], strict=False)):
        raise ConfigError("the numbers of cells in the file are so small that coarser meshes are the same one",
                          "part.cells" if "cells" in a.parts[0].spec else "mesh.size")
    halved = None
    if a.spec["history"] is not None:
        half = copy.deepcopy(dict(files[-1].raw))
        half["history"]["step"] = _times(half["history"]["step"], 0.5)
        say("half the time step on the coarsest mesh")
        halved = run_analysis(read_analysis(half, a.folder), say)
    degree = runs[0].model.mesh.ref.degree
    out = StudiedMeshes(runs, sizes, [], [], halved)
    for i, q in enumerate(a.spec["limits"]):
        out.limits.append(_limit(out, i, q, degree))
    for i, q in enumerate(a.spec["results"]):
        out.results += _result(out, i, q["kind"], degree)
    return out


def _study(s: StudiedMeshes, values: list[Any], kind: str, degree: int) -> MeshStudy | str:
    if any(v is None or isinstance(v, list) or not np.isfinite(v) for v in values):
        return "not every mesh has a number here"
    return mesh_study(s.sizes, values, _formal(kind, degree))


def _row(what: str, case: str | None, values: list[Any], m: MeshStudy | str) -> dict[str, Any]:
    if isinstance(m, str):
        return {"what": what, "case": case, "values": values, "behaviour": "no number", "order": None, "limit": None,
                "uncertainty": None, "why": m, "notes": []}
    return {"what": what, "case": case, "values": values, "behaviour": m.behaviour, "order": m.order,
            "limit": m.limit, "uncertainty": m.uncertainty, "why": m.why, "notes": list(m.notes)}


def _limit(s: StudiedMeshes, i: int, q: Mapping[str, Any], degree: int) -> dict[str, Any]:
    """The study of a limit, the shares of the error of its number, and the verdict with them."""
    rows = [o.summary["limits"][i] for o in s.runs]
    fine, values = rows[0], [r["value"] for r in rows]
    m = _study(s, values, q["kind"], degree)
    if len({r["case"] for r in rows}) > 1 and q["kind"] != "response":
        m = "the worst case is another one from mesh to mesh: " + ", ".join(str(r["case"]) for r in rows)
    out = _row(fine["what"], fine["case"], values, m)
    if fine["value"] is None:
        return {**out, "shares": [], "verdict": "UNVERIFIED", "verdict why": "there is no number"}
    o, value = s.runs[0], float(fine["value"])
    case = o.summary["cases"].get(fine["case"] or "", {})
    off = max(float(case.get("balance error", 0.0)), float(o.summary["solver"].get("backward_error", 0.0)))
    shares = [Share.unknown("discretization", m) if isinstance(m, str) else m.share,
              Share("algebraic", off * abs(value), "estimate", f"balance of loads and reactions {off:.0e}")]
    if s.halved is not None:
        a, b = rows[-1]["value"], s.halved.summary["limits"][i]["value"]
        shares.append(Share.unknown("time steps", "a run with half the step has no number here")
                      if a is None or b is None else Share("time steps", 2.0 * abs(a - b), "estimate",
                      "twice the change with half the step, on the coarsest mesh"))
    else:
        shares.append(Share("time steps", 0.0, "bound", "the calculation has no time steps"))
    shares += [Share.unknown("input", "the file says nothing of the scatter of its numbers"),
               Share.unknown("measurement", "no measurement was used"),
               Share.unknown("model form", "not compared with a test")]
    b_ = ErrorBudget(abs(value), tuple(shares))
    limit, safety = float(fine["limit"]), float(fine.get("safety", 1.0))
    how = {"lower": limit * safety} if q.get("lower") is not None else {"upper": limit / safety}
    verdict, why = b_.verdict(**how, accepted={k: "a statement about this model only" for k in b_.unknown
                                               if k in ("input", "measurement", "model form")})
    if fine["verdict"] != "PASS" and verdict == "PASS":
        verdict, why = fine["verdict"], fine.get("why") or "the run itself does not decide it"
    return {**out, "shares": [{"source": v.source, "size": v.size, "known": v.known, "basis": v.basis}
                              for v in b_.shares], "total": b_.total, "verdict": verdict, "verdict why": why}


def _result(s: StudiedMeshes, i: int, kind: str, degree: int) -> list[dict[str, Any]]:
    out = []
    first = s.runs[0].summary["results"][i]
    for case, v in first["cases"].items():
        values = [o.summary["results"][i]["cases"].get(case, {}).get("value") for o in s.runs]
        parts = v.get("parts") or [None] * (len(v["value"]) if isinstance(v["value"], list) else 1)
        for k, name in enumerate(parts):
            one = [w[k] if isinstance(w, list) else w for w in values if w is not None]
            text = first["name"] + (f", {name}" if name else f" {k + 1}" if len(parts) > 1 else "")
            size = max((abs(float(w)) for w in one if w is not None), default=0.0)
            whole = max((abs(float(w)) for u in values if isinstance(u, list) for w in u), default=size)
            if len(one) < len(s.runs) or (size <= 1e-9 * whole and len(parts) > 1):               # nothing is there
                continue
            out.append(_row(text, case, one, _study(s, one, kind, degree)))
    return out


def study_file(file: str | Path, meshes: int, say: Callable[[str], None] = print) -> StudiedMeshes:
    """:func:`study_meshes` of a file."""
    return study_meshes(read_analysis(file), meshes, say=say)


def describe_study(t: Mapping[str, Any]) -> list[str]:
    """The study as text for the terminal."""
    out = ["meshes: " + ", ".join(f"{m['cells']} cells of {m['size']:.4g}" for m in t["meshes"])]
    for q in (*t["limits"], *t["results"]):
        values = ", ".join("none" if v is None else f"{v:.6g}" for v in q["values"])
        found = q["why"] if q["uncertainty"] is None else \
            f"{q['behaviour']}" + ("" if q["order"] is None else f" {q['order']:.3g}") + \
            f", +-{q['uncertainty']:.3g}" + ("" if q["limit"] is None or not math.isfinite(q["limit"]) else
                                             f", tends to {q['limit']:.6g}")
        case = f" [{q['case']}]" if q["case"] else ""
        out.append(f"{q['what']}{case}: {values}; {found}" + (
            f"; {q['verdict']}, {q['verdict why']}" if "verdict" in q else ""))
    return out
