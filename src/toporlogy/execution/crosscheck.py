"""``python -m toporlogy crosscheck FILE``: the same part, mesh, material and loads in another program
(``docs/foundations/prereg/FD_V03_other_program.md``).

An analysis file is calculated here and its last mesh is handed over to CalculiX (:mod:`toporlogy.execution.calculix`).
The result is one of

* ``AGREES``: every compared number is within its limit;
* ``DIFFERS``: one is not. :func:`likely_cause` says in words what the pattern of the difference points to: a load or a
  stiffness in another unit, a support that is missing on one side, a reversed direction;
* ``NOT VERIFIED``: the program is not installed, gave no result, or the part has something that cannot be handed over.
  Nothing was compared.

**Limits.** The cells of both programs are the same but for the number of integration points
(:func:`~toporlogy.execution.calculix.with_its_points`). So the comparison is one of digits: our model with its points
has to agree up to the seven digits that CalculiX prints, limit 1e-5; what the other points change is told beside it.
Two things cannot be made equal (:func:`same_cells`): it makes wedges of 2° of a body of revolution, and takes one mean
temperature in a cell of first order. There the two solutions differ by about the error of the mesh, and the limit is
twice the estimated error of ours.

**Buckling and frequencies under load** are compared for a load case without a reference point, a rotation or a given
displacement (what is left out is said). Pressures keep their direction in the search of CalculiX, so our factors for
such pressures are compared. It takes the stiffness of the part as a case that acts already has changed it; ours leaves
this out, and the limit grows by ten times the largest stress of that case over Young's modulus.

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
from toporlogy.execution.calculix import OtherRun, cell_means, run_calculix, with_its_points
from toporlogy.execution.independent_codes import NotAvailable
from toporlogy.execution.runs import new_folder
from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import estimate_error
from toporlogy.fem.mesh.stability import Buckling, buckling, modes_under

__all__ = ["AGREES", "DIFFERS", "NOT_VERIFIED", "compare_solutions", "crosscheck", "describe_crosscheck",
           "likely_cause", "nodal_forces", "other_points", "same_cells"]

AGREES, DIFFERS, NOT_VERIFIED = "AGREES", "DIFFERS", "NOT VERIFIED"
DIGITS = 1e-5
"""Limit for the same equations: seven printed digits, of which the last ones are lost in sums."""


def same_cells(m: ElasticModel, case: str | None) -> tuple[bool, str]:
    """Whether CalculiX has the same discrete equations as our model with its integration points for a load ``case``
    (None: natural frequencies), and why not. Found by comparing all of its cells with ours (FD_V03)."""
    if m.around:
        return False, "its axisymmetric cells are wedges of 2°"
    if case is not None and case in m.thermal and m.mesh.element in ("Q4", "H8"):
        return False, "it takes one mean temperature in a cell of first order"
    return True, ""


def other_points(m: ElasticModel, case: str | None) -> list[str]:
    """Where our model has more integration points than CalculiX, in words."""
    out, second = [], m.mesh.element in ("T6", "T10")
    if second and m.problem.degree > 2:
        g = m.problem.geom
        J = g.dV / g.rule.weights                                                         # constant in a straight cell
        if float((np.ptp(J, axis=1) / J.max(axis=1)).max()) > 1e-9:
            out.append("curved cells")
    if m.problem.volume is not None:
        out.append("cells that change their volume together")
    if m.problem.thin is not None:
        out.append("cells that bend like shells")
    if case is None and m.mesh.element not in ("Q4", "H8"):
        out.append("mass")
    if any(a.kind == "spin" and a.case == case for a in m.acts) and m.mesh.element not in ("Q4", "H8"):
        out.append("centrifugal load")
    return out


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
    ``same`` cells or why not, ``points`` where ours has more and how much that changes the displacement, and the likely
    ``cause`` of a difference that is too large."""
    m, case = solution.model, other.case
    same, why = same_cells(m, case)
    points = other_points(m, case) if same else []
    assert other.displacement is not None and other.nodal_force is not None and other.cell_stress is not None

    def largest(a: np.ndarray, b: np.ndarray) -> float:
        size = float(np.linalg.norm(b, axis=1).max())
        return float(np.linalg.norm(a - b, axis=1).max()) / size if size > 0.0 else float(np.abs(a).max())
    ours, change = solution, 0.0
    if points:
        ours = with_its_points(m).solve()
        change = largest(ours.displacement(case), solution.displacement(case))
    u, f, s = ours.displacement(case), nodal_forces(ours, case), cell_means(ours, case)
    limit = DIGITS if same else max(2.0 * float(estimate_error(solution, case).relative), DIGITS)
    pairs = [("displacement, largest difference of a node", largest(other.displacement, u))]
    if same:
        pairs += [("force, largest difference of a node", largest(other.nodal_force, f)),
                  ("mean stress of a cell, largest difference", largest(other.cell_stress, s))]
    else:
        size, volume = float(np.abs(f).sum()), m.problem.geom.dV.sum(axis=1)
        for a in m.acts:
            if a.kind in ("fix", "roller") and a.nodes is not None and size > 0.0:
                off = float(np.linalg.norm((other.nodal_force - f)[a.nodes].sum(axis=0))) / size
                pairs.append((f"force on the {len(a.nodes)} nodes of a support ({a.kind})", off))
        total = float(volume @ (s * s).sum(axis=1))
        off = float(np.sqrt(volume @ ((other.cell_stress - s) ** 2).sum(axis=1) / total)) if total > 0.0 else 0.0
        pairs.append(("mean stress of the cells, mean difference", off))
    rows = [{"what": k, "difference": float(v), "limit": limit, "within": bool(v <= limit)} for k, v in pairs]
    good = all(r["within"] for r in rows)
    cause = "" if good else likely_cause(m.mesh.points, u, other.displacement, f, other.nodal_force, u == 0.0)
    return {"case": case, "verdict": AGREES if good else DIFFERS, "same cells": same, "why not": why, "points": points,
            "change by points": change, "rows": rows, "cause": cause}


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
        if abs(ku - 1.0) < tol and abs(kf - 1.0) < tol:
            worst = np.argsort(-np.linalg.norm(v - u, axis=1))[:1]
            return (f"nearly the same (forces within {left_f:.1g}); the displacements differ most at {place(worst)}: a "
                    "small part of a load or a support, or cells that are not the same")
        if abs(kf / ku - 1.0) < tol:
            if abs(ku + 1.0) < tol:
                return "the loads there act in the opposite direction"
            return f"the loads there are {_times(ku)} ours"
        if abs(kf - 1.0) < tol:
            return f"the part there is {_times(1.0 / ku)} as stiff: Young's modulus, or a thickness or length"
        if abs(ku - 1.0) < tol:
            return (f"the same displacements with {_times(kf)} our forces: stiffness and loads have the same factor "
                    "(thickness, unit of force), or Young's modulus where only temperature or a given motion acts")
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
    if a.spec["history"] is not None:
        raise ConfigError("a history is not handed over to another program yet; without this section and the laws the "
                          "linear calculation is", "history")
    known = list(a.spec["loads"])
    for c in cases:
        if c not in known:
            raise ConfigError(f"no load case {c!r}{suggest(c, known)}; there are {', '.join(known) or 'none'}")
    o = run_analysis(a, echo)
    folder = new_folder(out if out is not None else a.folder / "results", f"{a.name}_crosscheck")
    folder.mkdir(parents=True, exist_ok=True)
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
                             "unknowns": o.model.n_total}, "cases": [], "left out": []}
    modes = int(o.analysis.spec["modes"] or 0)
    try:
        if o.solution is not None:
            for case in cases:
                other = run_calculix(o.model, folder / case, case, edit=edit)
                row = compare_solutions(o.solution, other)
                r["cases"].append(row | {"cell": other.cell, "shared": list(other.shared), "files": other.files})
                r["version"] = other.version
        under = o.analysis.spec["modes_under"]
        if modes and (why := "" if under is None else _not_there(o, under)):
            r["left out"].append(f"natural frequencies under {under!r}: {why}")
        elif modes:
            other = run_calculix(o.model, folder / "modes", under or next(iter(cases), "load"), modes=modes, edit=edit,
                                 held=under)
            r["cases"].append(_frequencies(o, other) | {"cell": other.cell, "shared": list(other.shared),
                                                        "files": other.files})
            r["version"] = other.version
        for b in o.buckled:
            if b.case in o.model.cases and b.case not in cases:
                continue
            if why := _not_there(o, b.case, True) or ("" if b.held is None else _not_there(o, b.held, False)):
                r["left out"].append(f"buckling under {b.case!r}: {why}")
            elif len(b.factors):
                other = run_calculix(o.model, folder / f"buckling_{b.case}", b.case, buckling=len(b.straight),
                                     edit=edit, held=b.held)
                r["cases"].append(_factors(o, b, other) | {"cell": other.cell, "shared": list(other.shared),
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


def _not_there(o: Outcome, case: str, grows: bool | None = None) -> str:
    """Why the stability under a load case is another problem in CalculiX; nothing if it is not. ``grows``: in a search
    for buckling, whether it is the case that buckles the part or the one that is held."""
    m = o.model
    if grows is not None and case in m.thermal:
        return "it takes no temperature in a search for buckling" if grows else \
            "in its search for buckling a part that is warm already is another problem"
    if grows is not None and m.mesh.element == "Q4":
        return "its factors for this cell are twice those of the same cells as a slab"
    if case not in m.cases:
        return "a combination is not handed over; give it as a load case"
    if any(a.kind == "spin" and a.case == case for a in m.acts):
        return "whether the centrifugal force grows with the distance from the axis there was not found out"
    if any(not m._is_bolt(k) for k in m.points):
        return "the equations of a face that moves with a point leave out the arm of the load"
    if any(np.any(d) for r in m.rows for c, d in r.d.items() if c == case):
        return "given displacements are not handed over in this search"
    return ""


def _drift(o: Outcome, case: str | None) -> float:
    """CalculiX takes the stiffness of the part as the case that acts already has changed it, which ours leaves out: a
    part of about stress over Young's modulus."""
    if case is None:
        return 0.0
    return 10.0 * o.summary["cases"][case]["largest von Mises stress"] / min(a.E for a in o.model.materials)


def _factors(o: Outcome, b: Buckling, other: OtherRun) -> dict[str, Any]:
    """Buckling factors here and there. Pressures keep their direction there."""
    assert other.factors is not None
    same, why = same_cells(o.model, b.case)
    points = other_points(o.model, b.case) if same else []
    ours = b.straight if not points else buckling(with_its_points(o.model).solve(), b.case, len(b.straight),
                                                  b.held).straight
    n = min(len(ours), len(other.factors))
    off = float((np.abs(other.factors[:n] - ours[:n]) / ours[:n]).max())
    limit = DIGITS + _drift(o, b.held) if same else max(2.0 * float(b.errors.max()), 5e-3)
    note = " (pressures that keep their direction)" if b.turning is not None else ""
    row = {"what": f"buckling factors 1 to {n}{note}, largest difference", "difference": off, "limit": limit,
           "within": off <= limit}
    k = float(np.median(other.factors[:n] / ours[:n]))
    return {"case": f"buckling under {b.case}", "verdict": AGREES if off <= limit else DIFFERS, "same cells": same,
            "why not": why, "points": points, "rows": [row],
            "change by points": float((np.abs(ours[:n] - b.straight[:n]) / b.straight[:n]).max()),
            "cause": "" if off <= limit else f"factors there are {_times(k)} ours"}


def _frequencies(o: Outcome, other: OtherRun) -> dict[str, Any]:
    assert other.frequencies is not None
    under = o.analysis.spec["modes_under"]
    here = np.array([q["frequency"] for q in o.summary["frequencies"]])
    error = max((q["error"] for q in o.summary["frequencies"]), default=0.0)
    same, why = same_cells(o.model, None)
    points = other_points(o.model, None) if same else []
    ours = here if not points else with_its_points(o.model).modes(len(here))[0] if under is None else \
        modes_under(with_its_points(o.model).solve(), under, len(here))[0]

    def largest(a: np.ndarray, b: np.ndarray) -> float:
        return float((np.abs(a - b) / np.maximum(np.abs(b), 1e-300)).max())
    off = largest(other.frequencies, ours)
    limit = DIGITS + _drift(o, under) if same else max(2.0 * float(error), 5e-3)
    row = {"what": f"natural frequencies 1 to {len(here)}, largest difference", "difference": off, "limit": limit,
           "within": off <= limit}
    k = float(np.median(other.frequencies / np.maximum(ours, 1e-300)))
    cause = "" if off <= limit else f"frequencies there are {_times(k)} ours, so stiffness over mass {_times(k * k)}"
    return {"case": "natural frequencies" + ("" if under is None else f" under {under}"),
            "verdict": AGREES if off <= limit else DIFFERS, "same cells": same,
            "why not": why, "points": points, "change by points": largest(ours, here), "rows": [row], "cause": cause}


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
        if c["points"]:
            lines.append(f"    {c['case']}: compared with its integration points for {' and '.join(c['points'])}; ours "
                         f"change the result by {c['change by points']:.1g}")
        if c["shared"]:
            lines.append(f"    {c['case']}: handed over in finished form: {', '.join(c['shared'])}")
        if c["cause"]:
            lines.append(f"    {c['case']}: {c['cause']}")
    lines += [f"not compared: {t}" for t in r["left out"]]
    lines.append(f"{r['verdict']}{': ' + r['why'] if r['why'] else ''}")
    return lines


def _page(r: Mapping[str, Any]) -> str:
    from toporlogy.execution.report import _CSS, _e

    def table(head: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
        return ("<table><tr>" + "".join(f"<th>{h}</th>" for h in head) + "</tr>"
                + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in q) + "</tr>" for q in rows) + "</table>")
    parts = [f"<h1>{_e(r['name'])}: {_e(r['verdict'])}</h1>",
             f"<p>The same mesh ({r['mesh']['cells']} cells {_e(r['mesh']['element'])}), material and loads here and "
             f"in {_e(r['program'])} {_e(r['version'] or '')}. {_e(r['why'])}</p>",
             "<p>Agreement tells that two programs solved the same equations, not that the model is right.</p>"]
    for c in r["cases"]:
        parts.append(f"<h2>{_e(c['case'])}: {_e(c['verdict'])}</h2>")
        parts.append(table(["compared", "difference", "limit", ""], [
            [_e(q["what"]), f"{q['difference']:.2e}", f"{q['limit']:.2e}", "within" if q["within"] else "too large"]
            for q in c["rows"]]))
        said = [f"Cells there: {c['cell']}."]
        said += [f"Not the same as ours: {c['why not']}."] if not c["same cells"] else []
        said += [f"Compared with its integration points for {' and '.join(c['points'])}; ours change the result by "
                 f"{c['change by points']:.1g}."] if c["points"] else []
        said += [f"Handed over in finished form, so not checked: {', '.join(c['shared'])}."] if c["shared"] else []
        said += [f"Likely cause: {c['cause']}."] if c["cause"] else []
        parts.append(f"<p>{_e(' '.join(said))}</p>")
        parts.append(table(["file", "digest"], [[_e(k), f"<code>{v}</code>"] for k, v in c["files"].items()]))
    parts += [f"<p>Not compared: {_e(t)}.</p>" for t in r["left out"]]
    return ("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>crosscheck</title><style>" + _CSS
            + "</style></head><body><main>" + "\n".join(parts) + "</main></body></html>\n")
