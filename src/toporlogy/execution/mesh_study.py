"""One analysis on several meshes: order of convergence and an error budget for every limit and every number asked for.

``python -m toporlogy analyse FILE --meshes 3`` makes a mesh with cells 4 times as large as the file wants, and from it
two more by dividing every cell (:mod:`toporlogy.fem.mesh.nested`), so that the finest one is about that of the file;
with 4 meshes the first one is 8 times as large. The report is that of the finest mesh. What the file fixes by numbers
of cells (``cells``, ``n``, ``through``) is divided and rounded for the first mesh; a mesh from a file is the first one
itself. New nodes on curved sides of a drawing are moved onto them; other curved faces (free solids, CAD, curved walls,
files) keep the shape of the first mesh, and ``notes`` says so. ``solve.error`` makes its own meshes and is refused.

The numbers go to :func:`~toporlogy.core.error_budget.mesh_study`.

**Shares** of the budget of a limit: the cells from the study; the equations from the balance of the solution; the time
steps of a history from two more runs of the coarsest mesh with a half and a quarter of the step, by the same rules as
for the cells: first order is what backward Euler and the return to the yield surface have, and where the numbers do
not follow it the share is unknown; scatter of the input from the draws of ``--scatter``, if they were made.
Measurements and what the model leaves out are unknown to a file and are listed as that.

The orders that a smooth solution has with cells of degree k: stresses and strains k to 2k (recovered at the nodes, one
more than the cells give), everything else k + 1 to 2k.
"""
from __future__ import annotations

import copy
import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import Analysis, read_analysis
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.error_budget import ErrorBudget, MeshStudy, Share, mesh_study
from toporlogy.execution.analyse import Outcome, run_analysis
from toporlogy.execution.part_scatter import ScatterStudy, shares_of_the_input

__all__ = ["StudiedMeshes", "coarser", "study_meshes"]

_COUNTS = ("n", "through")
_LOCAL = ("stress", "strain", "failure", "contact", "joint", "life")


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
    and number of the file, as they go into ``results.json``; ``shorter``: runs with a half and a quarter of the step.
    """

    runs: list[Outcome]
    sizes: list[float]
    limits: list[dict[str, Any]]
    results: list[dict[str, Any]]
    shorter: tuple[Outcome, ...] = ()
    notes: list[str] = field(default_factory=list)

    @property
    def told(self) -> dict[str, Any]:
        return {"meshes": [{"cells": o.model.mesh.n_cells, "unknowns": o.summary["mesh"]["unknowns"], "size": h}
                           for o, h in zip(self.runs, self.sizes, strict=True)],
                "limits": self.limits, "results": self.results, "notes": self.notes}


def _formal(kind: str, degree: int) -> tuple[float, float]:
    return (float(degree), 2.0 * degree) if kind in _LOCAL else (float(degree + 1), 2.0 * max(degree, 1))


def study_meshes(a: Analysis, meshes: int = 3, say: Callable[[str], None] = lambda s: None,
                 drawn: ScatterStudy | None = None) -> StudiedMeshes:
    """See the module notes. ``drawn``: the study of the scatter of the input, for its share."""
    if meshes < 3:
        raise ConfigError("a mesh study needs three meshes or more", "solve")
    if a.spec["solve"]["error"] is not None:
        raise ConfigError("makes its own meshes; leave it out for a study on given ones", "solve.error")
    if not a.is_elastic:
        raise ConfigError("a mesh study is about stresses and motions; this file has temperatures only", "heat")
    first = a if any(p.file is not None for p in a.parts) else read_analysis(
        coarser(a.raw, 2.0 ** (meshes - 1)), a.folder)
    files = [replace(first, halvings=k) for k in reversed(range(meshes))]
    runs = [run_analysis(one, say) for one in files]
    if len({(len(o.summary["limits"]), len(o.summary["results"])) for o in runs}) > 1:
        raise ConfigError("the meshes do not answer the same questions", "limits")
    sizes = [(float(o.model.problem.geom.dV.sum()) / o.model.mesh.n_cells) ** (1.0 / o.model.dim) for o in runs]
    shorter = []
    for part in (0.5, 0.25) if a.spec["history"] is not None else ():
        one_ = copy.deepcopy(dict(files[-1].raw))
        one_["history"]["step"] = _times(one_["history"]["step"], part)
        say(f"{part:g} of the time step on the coarsest mesh")
        shorter.append(run_analysis(read_analysis(one_, a.folder), say))
    degree = runs[0].model.mesh.ref.degree
    kept = [p.path for p in a.parts if p.keeps_its_shape]
    notes = [f"the curved faces of {', '.join(kept)} keep the shape that they have on the coarsest mesh; what that "
             "changes is not in these numbers"] if kept else []
    out = StudiedMeshes(runs, sizes, [], [], tuple(shorter), notes)
    inputs = [None] * len(a.spec["limits"]) if drawn is None else shares_of_the_input(drawn, runs[0].summary["limits"])
    for i, q in enumerate(a.spec["limits"]):
        out.limits.append(_limit(out, i, q, degree, inputs[i]))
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


def _limit(s: StudiedMeshes, i: int, q: Mapping[str, Any], degree: int, scatter: float | None) -> dict[str, Any]:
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
    shares.append(_steps([rows[-1]["value"], *(o.summary["limits"][i]["value"] for o in s.shorter)]))
    shares += [Share.unknown("input", "no study of the scatter of the numbers in the file") if scatter is None else
               Share("input", scatter, "estimate", "95 % of the draws of the numbers that scatter are nearer"),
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


def _steps(values: list[Any]) -> Share:
    """The share of the time steps from the number with the step of the file, a half and a quarter of it."""
    if len(values) == 1:
        return Share("time steps", 0.0, "bound", "the calculation has no time steps")
    if any(v is None for v in values):
        return Share.unknown("time steps", "a run with shorter steps has no number here")
    m = mesh_study((1.0, 0.5, 0.25), values, (1.0, 1.0))
    if m.uncertainty is None:
        return Share.unknown("time steps", "with a half and a quarter of the step: " + m.why)
    return Share("time steps", abs(values[0] - values[-1]) + m.uncertainty, "estimate", "change with a quarter of the "
                 "step and what is left there, on the coarsest mesh")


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


def describe_study(t: Mapping[str, Any]) -> list[str]:
    """The study as text for the terminal."""
    out = ["meshes: " + ", ".join(f"{m['cells']} cells of {m['size']:.4g}" for m in t["meshes"]), *t["notes"]]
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
