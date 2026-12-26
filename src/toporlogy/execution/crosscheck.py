"""``python -m toporlogy crosscheck FILE``: the same part, mesh, material and loads in another program
(``docs/foundations/prereg/FD_V03_other_program.md``).

An analysis file is calculated here and its last mesh is handed over to CalculiX (:mod:`toporlogy.execution.calculix`).
The result is one of

* ``AGREES``: every compared number is within its limit;
* ``DIFFERS``: one is not. :func:`likely_cause` says in words what the pattern of the difference points to: a load or a
  stiffness in another unit, a support that is missing on one side, a reversed direction;
* ``NOT VERIFIED``: the program is not installed, gave no result, or the part has something that cannot be handed over.
  Nothing was compared.

**Limits.** Some cells are the same in both programs (:func:`same_cells`): then everything has to agree up to the seven
digits that CalculiX prints, limit 1e-5. Others are not: its cells for plane stress and for bodies of revolution are
thin solids. Then the two solutions differ by about the error of the mesh, and the limit is twice the estimated error
of ours.

**What agreement means.** Two programs solved the same equations on the same mesh. It says nothing about the model: a
wrong load in the file is wrong in both. What was not calculated independently is listed (``shared``).

The folder holds ``crosscheck.json`` with the digests of the file, of the load cases, of every input file and of
everything that the program wrote, ``crosscheck.html``, and these files themselves.
"""
from __future__ import annotations

import json
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.analysis import read_analysis
from toporlogy.configuration.registry import ConfigError, suggest
from toporlogy.execution.analyse import Outcome, run_analysis
from toporlogy.execution.calculix import OtherRun, cell_means, run_calculix
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.runs import new_folder
from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import estimate_error

__all__ = ["AGREES", "DIFFERS", "NOT_VERIFIED", "compare_solutions", "crosscheck", "likely_cause", "nodal_forces",
           "same_cells"]

AGREES, DIFFERS, NOT_VERIFIED = "AGREES", "DIFFERS", "NOT VERIFIED"
DIGITS = 1e-5
"""Limit for the same cells: seven printed digits, of which the last ones are lost in sums."""


def same_cells(m: ElasticModel, case: str | None) -> tuple[bool, str]:
    """Whether CalculiX has the same discrete equations for a load ``case`` (None: natural frequencies), and why not.
    Found by comparing all of its cells with ours (FD_V03)."""
    if m.dim == 2 and m.plane == "stress":
        return False, "its plane stress cells are thin solids that are free of stress across the plane in the mean"
    if m.around:
        return False, "its axisymmetric cells are wedges of 2°"
    first = m.mesh.element in ("Q4", "H8")
    if case is None:
        return first or m.mesh.element == "T4", "" if first else "it integrates the mass with fewer points"
    if case in m.thermal and first:
        return False, "it takes one mean temperature in a cell of first order"
    if any(a.kind == "spin" and a.case == case for a in m.acts) and not first:
        return False, "it integrates the centrifugal load with fewer points"
    return True, ""


def nodal_forces(solution: ModelSolution, case: str) -> np.ndarray:
    """(nodes, dim) what the cells feel at their nodes: loads, reactions and forces of connections."""
    m = solution.model
    s = solution.stress(case)
    g = m.problem.geom
    w = g.dV * (m.thickness if m.dim == 2 else 1.0)
    B = m.problem.strain_matrix(g)
    fe = np.einsum("eqkj,eqk,eq->ej", B, s, w)
    return np.asarray(np.bincount(m.problem.cell_dofs.ravel(), fe.ravel(), m.n)).reshape(-1, m.dim)


def compare_solutions(solution: ModelSolution, other: OtherRun) -> dict[str, Any]:
    """The differences between a load case here and there: ``verdict``, ``rows`` with what, difference and limit,
    ``same`` cells or why not, the likely ``cause`` of a difference that is too large."""
    m, case = solution.model, other.case
    same, why = same_cells(m, case)
    assert other.displacement is not None and other.nodal_force is not None and other.cell_stress is not None
    u, f, s = solution.displacement(case), nodal_forces(solution, case), cell_means(solution, case)
    volume = m.problem.geom.dV.sum(axis=1)
    rows: list[dict[str, Any]] = []

    def add(what: str, difference: float, limit: float) -> None:
        rows.append({"what": what, "difference": float(difference), "limit": float(limit),
                     "within": bool(difference <= limit)})

    def largest(a: np.ndarray, b: np.ndarray) -> float:
        size = float(np.linalg.norm(b, axis=1).max())
        return float(np.linalg.norm(a - b, axis=1).max()) / size if size > 0.0 else float(np.abs(a).max())

    def mean(a: np.ndarray, b: np.ndarray) -> float:
        size = float(volume @ (b * b).sum(axis=1))
        return float(np.sqrt(volume @ ((a - b) ** 2).sum(axis=1) / size)) if size > 0.0 else float(np.abs(a).max())
    limit = DIGITS
    if not same:
        limit = max(2.0 * float(estimate_error(solution, case).relative), DIGITS)
    add("displacement, largest difference of a node", largest(other.displacement, u), limit)
    if same:
        add("force, largest difference of a node", largest(other.nodal_force, f), limit)
        add("mean stress of a cell, largest difference", largest(other.cell_stress, s), limit)
    else:
        size = float(np.abs(f).sum())
        for a in m.acts:
            if a.kind in ("fix", "roller") and a.nodes is not None and size > 0.0:
                add(f"force on the {len(a.nodes)} nodes of a support ({a.kind})", float(np.linalg.norm(
                    (other.nodal_force - f)[a.nodes].sum(axis=0))) / size, limit)
        add("mean stress of the cells, mean difference", mean(other.cell_stress, s), limit)
    good = all(r["within"] for r in rows)
    held = np.abs(u) == 0.0
    cause = "" if good else likely_cause(m.mesh.points, u, other.displacement, f, other.nodal_force, held)
    return {"case": case, "verdict": AGREES if good else DIFFERS, "same cells": same, "why not": why, "rows": rows,
            "cause": cause}


def _factor(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """(k, what is left of b − k a) for the best k."""
    if not a.any() or not b.any():
        return 0.0, 1.0
    k = float(np.vdot(a, b) / np.vdot(a, a))
    return k, float(np.linalg.norm(b - k * a) / np.linalg.norm(b))


def _times(k: float) -> str:
    text = f"{k:.4g} times"
    if k > 0.0:
        ten = np.log10(k)
        if abs(ten - round(ten)) < 2e-3 and round(ten):
            text += f" (10^{round(ten)}: another unit?)"
    return text


def likely_cause(X: np.ndarray, u: np.ndarray, v: np.ndarray, f: np.ndarray, g: np.ndarray, held: np.ndarray,
                 tol: float = 0.01) -> str:
    """What the difference between two solutions on the same nodes points to. ``u``, ``f`` are displacements and nodal
    forces here, ``v``, ``g`` there, ``held`` (nodes, dim) which displacements are held here."""
    ku, left_u = _factor(u, v)
    kf, left_f = _factor(f, g)
    size = float(np.abs(v).max(initial=0.0))
    axes = "xyz"

    def place(n: np.ndarray) -> str:
        return "(" + ", ".join(f"{c:.4g}" for c in X[n].mean(axis=0)) + ")"
    if size == 0.0:
        return "nothing moves there: no load arrived"
    if left_u < tol and left_f < tol:
        if abs(kf / ku - 1.0) < tol:
            if abs(ku + 1.0) < tol:
                return "the loads there act in the opposite direction"
            return f"the loads there are {_times(ku)} ours"
        if abs(kf - 1.0) < tol:
            return f"the part there is {_times(1.0 / ku)} as stiff: Young's modulus, or a thickness or length"
        if abs(ku - 1.0) < tol:
            return (f"the same displacements with {_times(kf)} our forces: stiffness and loads are both that much "
                    "larger (thickness, unit of force), or Young's modulus where only temperature or a given motion "
                    "acts")
        return f"displacements there are {_times(ku)} ours and forces {_times(kf)}: more than one thing differs"
    out = []
    for c in range(X.shape[1]):
        loose = np.flatnonzero(held[:, c] & (np.abs(v[:, c]) > 1e-3 * size))
        if len(loose):
            out.append(f"{len(loose)} node(s) about {place(loose)} are held along {axes[c]} here and move there")
        there = np.flatnonzero(~held[:, c] & (v[:, c] == 0.0) & (np.abs(u[:, c]) > 1e-3 * np.abs(u).max()))
        if len(there):
            out.append(f"{len(there)} node(s) about {place(there)} are held along {axes[c]} there and move here")
    if out:
        return "supports: " + "; ".join(out)
    total_here, total_there = (np.abs(x).sum() for x in (f, g))
    worst = np.argsort(-np.linalg.norm(g - f, axis=1))[:1]
    return (f"neither one factor nor a support explains it; the forces at the nodes differ most at {place(worst)} "
            f"(their sizes add up to {total_here:.4g} here and {total_there:.4g} there): another load, material or "
            "geometry")


def crosscheck(file: str | Path | Mapping[str, Any], out: str | Path | None = None, cases: Sequence[str] = (),
               echo: Callable[[str], None] = print, edit: Callable[[str], str] | None = None
               ) -> tuple[dict[str, Any], Path, int]:
    """See the module notes: (what ``crosscheck.json`` holds, folder, exit code: 0 for ``AGREES``, else 1). ``cases``:
    only these load cases; ``edit``: changes the text of every input file before the program reads it."""
    a = read_analysis(file)
    known = list(a.spec["loads"])
    for c in cases:
        if c not in known:
            raise ConfigError(f"no load case {c!r}{suggest(c, known)}; there are {', '.join(known) or 'none'}")
    o = run_analysis(a, echo)
    folder = new_folder(out if out is not None else a.folder / "results", f"{a.name}_crosscheck")
    r = _all_cases(o, folder, cases or known, edit)
    (folder / "crosscheck.json").write_text(json.dumps(r, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (folder / "crosscheck.html").write_text(_page(r), encoding="utf-8")
    for line in describe_crosscheck(r):
        echo(line)
    echo(f"written to {folder}")
    return r, folder, 0 if r["verdict"] == AGREES else 1


def _all_cases(o: Outcome, folder: Path, cases: Sequence[str], edit: Callable[[str], str] | None) -> dict[str, Any]:
    r: dict[str, Any] = {"name": o.analysis.name, "program": "CalculiX", "version": None, "verdict": NOT_VERIFIED,
                         "why": "", "digests": o.summary["digests"], "mesh": {
                             "cells": o.model.mesh.n_cells, "element": o.model.mesh.element,
                             "unknowns": o.model.n_total}, "cases": []}
    modes = int(o.analysis.spec["modes"] or 0)
    try:
        if o.solution is not None:
            for case in cases:
                other = run_calculix(o.model, folder / case, case, edit=edit)
                row = compare_solutions(o.solution, other)
                r["cases"].append(row | {"cell": other.cell, "shared": list(other.shared), "files": other.files})
                r["version"] = other.version
        if modes:
            other = run_calculix(o.model, folder / "modes", next(iter(cases), "load"), modes=modes, edit=edit)
            r["cases"].append(_frequencies(o, other) | {"cell": other.cell, "shared": list(other.shared),
                                                        "files": other.files})
            r["version"] = other.version
    except NotAvailable as e:
        r["why"] = str(e)
        return r
    if not r["cases"]:
        r["why"] = "the file has nothing to compare: neither loads nor modes"
        return r
    r["verdict"] = AGREES if all(c["verdict"] == AGREES for c in r["cases"]) else DIFFERS
    return r


def _frequencies(o: Outcome, other: OtherRun) -> dict[str, Any]:
    assert other.frequencies is not None
    here = np.array([q["frequency"] for q in o.summary["frequencies"]])
    error = max((q["error"] for q in o.summary["frequencies"]), default=0.0)
    same, why = same_cells(o.model, None)
    off = float((np.abs(other.frequencies - here) / np.maximum(np.abs(here), 1e-300)).max())
    limit = DIGITS if same else max(2.0 * float(error), 5e-3)
    row = {"what": f"natural frequencies 1 to {len(here)}, largest difference", "difference": off, "limit": limit,
           "within": off <= limit}
    k = float(np.median(other.frequencies / np.maximum(here, 1e-300)))
    cause = "" if off <= limit else f"frequencies there are {_times(k)} ours, so stiffness over mass {_times(k * k)}"
    return {"case": "natural frequencies", "verdict": AGREES if off <= limit else DIFFERS, "same cells": same,
            "why not": why, "rows": [row], "cause": cause}


def describe_crosscheck(r: Mapping[str, Any]) -> list[str]:
    """The result in a few lines."""
    m = r["mesh"]
    lines = [f"{r['name']}: {m['cells']} cells {m['element']}, {m['unknowns']} unknowns, against {r['program']} "
             f"{r['version'] or ''}".rstrip()]
    for c in r["cases"]:
        for q in c["rows"]:
            lines.append(f"{'ok ' if q['within'] else 'NO '} {c['case']}: {q['what']} {q['difference']:.2g} "
                         f"(limit {q['limit']:.2g})")
        if not c["same cells"]:
            lines.append(f"    {c['case']}: not the same cells ({c['why not']}); limit: the error of our mesh")
        if c["shared"]:
            lines.append(f"    {c['case']}: handed over in finished form: {', '.join(c['shared'])}")
        if c["cause"]:
            lines.append(f"    {c['case']}: {c['cause']}")
    lines.append(f"{r['verdict']}{': ' + r['why'] if r['why'] else ''}")
    return lines


def _page(r: Mapping[str, Any]) -> str:
    from toporlogy.execution.report import _CSS, _e

    def table(head: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
        return ("<table><tr>" + "".join(f"<th>{h}</th>" for h in head) + "</tr>"
                + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in q) + "</tr>" for q in rows) + "</table>")
    parts = [f"<h1>{_e(r['name'])}: {_e(r['verdict'])}</h1>",
             f"<p>The same mesh ({r["mesh"]["cells"]} cells {_e(r["mesh"]["element"])}), material and loads here and "
             f"in {_e(r['program'])} {_e(r['version'] or '')}. {_e(r['why'])}</p>",
             "<p>Agreement tells that two programs solved the same equations, not that the model is right.</p>"]
    for c in r["cases"]:
        parts.append(f"<h2>{_e(c['case'])}: {_e(c['verdict'])}</h2>")
        parts.append(table(["compared", "difference", "limit", ""], [
            [_e(q["what"]), f"{q['difference']:.2e}", f"{q['limit']:.2e}", "within" if q["within"] else "too large"]
            for q in c["rows"]]))
        said = [f"Cells there: {c['cell']}."]
        said += [f"Not the same as ours: {c['why not']}."] if not c["same cells"] else []
        said += [f"Handed over in finished form, so not checked: {', '.join(c['shared'])}."] if c["shared"] else []
        said += [f"Likely cause: {c['cause']}."] if c["cause"] else []
        parts.append(f"<p>{_e(' '.join(said))}</p>")
        parts.append(table(["file", "digest"], [[_e(k), f"<code>{v}</code>"] for k, v in c["files"].items()]))
    return ("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>crosscheck</title><style>" + _CSS
            + "</style></head><body><main>" + "\n".join(parts) + "</main></body></html>\n")
