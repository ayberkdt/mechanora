"""The usual way of one CAD part from its drawing to numbers, as a :class:`~toporlogy.workflow.thread.DigitalThread`
(``docs/foundations/prereg/GP_G14b_part_thread.md``).

    t = part_thread("store", "bracket.step", {"root": (0, 5, 5), "bore": "hole 1"},
                    Duty(("root",), {"pull": (("bore", (9e3, 0.0, 0.0)),)}, Elastic(E=71e3, nu=0.33, rho=2.8e-9)),
                    size=4.0, repairs={"most": 0.01, "unify": True}, leave_out=("fillet",), below=1.5)
    t.run("report")                    # numbers; t.run("answers") fields; t.run("mesh") the mesh …
    t.given("size", 3.0); t.state()    # which of them are still true
    t.record()                         # what an auditor asks for

=================  ==================================================================================================
``part``           read from the file (its digest is the revision) or drawn from the dimensions of a design
``findings``       what is wrong with it
``roles``          the faces that loads and supports name, remembered with their surroundings
``repaired``       the asked repairs, each with what it did and how far surfaces moved; none if nothing is asked for
``features``       holes, fillets, ribs …, and as a list to keep: ``feature list``
``simplified``     without the asked small features, never one that a role stands on; what left with which volume
``faces``          the roles found again on the shape that is calculated; not found, the thread stops there
``mesh``           with its sizes at small features; ``mesh report``: quality of its cells
``solution``       (in the process only) → ``answers``: displacements, stresses at the points, energies, frequencies
``checks``         findings about mesh, model and solution; what forces are left over
``report``         the numbers of all that
=================  ==================================================================================================

Steps can be added with :meth:`~toporlogy.workflow.thread.DigitalThread.step`, or taken by others through their names.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad.features import Feature, PartFeatures, find_features
from toporlogy.cad.files import read_cad
from toporlogy.cad.findings import CadFinding, examine
from toporlogy.cad.healing import Repaired, repair
from toporlogy.cad.identity import FaceFound, FaceMemory, FacesLost, find_again, remember
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart
from toporlogy.cad.parameters import CadParameter, TemplateDesign
from toporlogy.cad.simplify import Simplified, pick_features, simplify
from toporlogy.fem.mesh.findings import Finding, check_mesh, check_model, check_solution
from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.workflow.meshing import PartMesh, mesh_part, report_of, size_plan
from toporlogy.workflow.reshape import Duty
from toporlogy.workflow.thread import ResultStore, DigitalThread

__all__ = ["part_thread"]


def _read(drawing: Path) -> CadPart:
    return read_cad(drawing).one()


def _distance(part: CadPart, face: int, at: Any) -> float:
    K = occ()
    point = K.BRepBuilderAPI_MakeVertex(K.gp_Pnt(*(float(v) for v in at))).Vertex()
    d = K.BRepExtrema_DistShapeShape(point, part.parts_of_shape["faces"][face])
    return float(d.Value()) if d.IsDone() else float("inf")


def _roles(part: CadPart, places: Mapping[str, Any]) -> FaceMemory:
    """``places``: for each role the name or the number of a face, or a point that lies on it."""
    out: dict[str, int | str] = {}
    for role, at in places.items():
        if isinstance(at, int | str):
            out[role] = at
            continue
        near = sorted((_distance(part, f.id, at), f.id) for f in part.faces)
        if near[0][0] > 1e-3 or (len(near) > 1 and near[1][0] < 1e-3):
            raise FacesLost({role: FaceFound(role, "ambiguous" if near[0][0] <= 1e-3 else "lost", None, (), 0.0,
                                             "geometry", f"{len([d for d, _ in near if d < 1e-3])} faces at {at}, the "
                                             f"nearest is {near[0][0]:.3g} mm away")})
        out[role] = near[0][1]
    return remember(part, out)


def _repaired(part: CadPart, repairs: Mapping[str, Any]) -> Repaired:
    return repair(part, **repairs) if repairs else Repaired(part, (), ())


def _features(repaired: Repaired) -> PartFeatures:
    return find_features(repaired.part)


def _listed(features: PartFeatures) -> tuple[Feature, ...]:
    return features.items


def _simplified(features: PartFeatures, details: Mapping[str, Any], roles: FaceMemory) -> Simplified | None:
    if not details["leave out"]:
        return None
    held = find_again(roles, features.part)
    where = {f.face for f in _all_found(held).values() if f.face is not None}
    gone = [i for i in pick_features(features, *details["leave out"], below=details["below"])
            if not where & set(features.items[i].faces)]
    return simplify(features, gone, protect=sorted(where))


def _all_found(got: Mapping[str, FaceFound]) -> Mapping[str, FaceFound]:
    if any(f.state != "found" for f in got.values()):
        raise FacesLost(got)
    return got


def _calculated(simplified: Simplified | None, repaired: Repaired) -> CadPart:
    return repaired.part if simplified is None else simplified.part


def _faces(roles: FaceMemory, shape: CadPart) -> dict[str, FaceFound]:
    return dict(_all_found(find_again(roles, shape)))


def _mesh(shape: CadPart, size: float, mesher: Mapping[str, Any]) -> PartMesh:
    plan = size_plan(find_features(shape), size, mesher["cells"]) if mesher["cells"] else ()
    return mesh_part(shape, size, mesher["element"], plan, arc=mesher["arc"])


def _mesh_report(mesh: PartMesh) -> Any:
    return report_of(mesh)


def _solution(mesh: PartMesh, faces: Mapping[str, FaceFound], duty: Duty, solver: Mapping[str, Any]) -> ModelSolution:
    m = ElasticModel(mesh.mesh, duty.material)

    def on(role: str) -> np.ndarray:
        return np.asarray(mesh.mesh.facet_sets[f"face {faces[role].face}"])
    for r in duty.held:
        m.fix(on(r))
    for case, loads in duty.cases.items():
        for r, F in loads:
            m.force(on(r), F, case=case)
    return m.solve(solver["method"])


def _answers(solution: ModelSolution, solver: Mapping[str, Any]) -> dict[str, Any]:
    m = solution.model
    n = int(solver["modes"])
    f, V = m.modes(n) if n else (np.zeros(0), np.zeros((0, 3, 0)))
    return {"cases": {c: {"displacement": solution.displacement(c), "stress": solution.full_stress(c),
                          "energy": solution.energy(c), "left over": solution.balance(c)["force error"]}
                      for c in solution.names}, "frequencies": f, "shapes": V,
            "volume": float(m.problem.geom.dV.sum()), "unknowns": m.n_total, "cells": m.mesh.n_cells}


def _checks(solution: ModelSolution) -> tuple[Finding, ...]:
    top = {c: recover_stress(solution, c).largest() for c in solution.names}
    return (*check_mesh(solution.model.mesh), *check_model(solution.model), *check_solution(solution, None, top))


def _report(part: CadPart, findings: Sequence[CadFinding], repaired: Repaired, feature_list: Sequence[Feature],
            simplified: Simplified | None,
            shape: CadPart, faces: Mapping[str, FaceFound], mesh_report: Any, answers: Mapping[str, Any],
            checks: Sequence[Finding], solution: ModelSolution, duty: Duty) -> dict[str, Any]:
    cases = {}
    for c, a in answers["cases"].items():
        top, at = recover_stress(solution, c).largest()
        cases[c] = {"largest displacement": float(np.linalg.norm(a["displacement"], axis=1).max()),
                    "compliance": 2.0 * a["energy"], "largest stress": float(top), "at": [float(v) for v in at],
                    "left over": a["left over"]}
    return {"drawing": {"faces": len(part.faces), "volume": part.volume, "fingerprint": part.fingerprint,
                        "errors": sum(f.level == "error" for f in findings)},
            "repairs": [str(s) for s in repaired.steps],
            "features": dict(sorted(Counter(f.kind for f in feature_list).items())),
            "simplified": None if simplified is None else {
                "features out": len(simplified.removed), "volume": simplified.change.volume,
                "farthest": simplified.change.farthest, "kept": dict(simplified.kept)},
            "calculated": {"faces": len(shape.faces), "volume": shape.volume, "fingerprint": shape.fingerprint,
                           "roles": {k: [f.face, shape.faces[int(f.face or 0)].area, f.confidence]
                                     for k, f in faces.items()}},
            "mesh": {"cells": int(answers["cells"]), "volume": answers["volume"], "unknowns": answers["unknowns"],
                     **{f"worst {k}": mesh_report.worst(k, 1)[0].value for k in ("mean_ratio", "skewness",
                                                                                 "edge_ratio")},
                     "every cell certified": bool(mesh_report.values["certified"].all())},
            "mass": answers["volume"] * float(duty.material.rho), "cases": cases,
            "frequencies": [float(v) for v in answers["frequencies"]],
            "warnings": [f"{f.level} {f.code}: {f.text}" for f in checks]}


def part_thread(store: ResultStore | str | Path, source: str | Path | TemplateDesign, roles: Mapping[str, Any],
                duty: Duty, size: float, *, values: Mapping[str, float] | None = None,
                repairs: Mapping[str, Any] | None = None, leave_out: Sequence[str] = (), below: float | None = None,
                element: str = "T10", cells: int = 3, arc: float | None = 30.0, method: str = "auto", modes: int = 0,
                name: str = "part", say: Callable[[str], None] = lambda s: None) -> DigitalThread:
    """``source``: a CAD file with one part, or a design with ``values`` of its dimensions. ``roles``: {name: face, name
    of a face, or a point on it} for the names in ``duty``. ``repairs``: arguments of
    :func:`~toporlogy.cad.healing.repair`. ``leave_out``: kinds of features to take out, ``below`` a size. ``cells``:
    for a quarter of a small round feature, 0 for the same size everywhere."""
    lost = [r for r in duty.regions if r not in roles]
    if lost:
        raise ValueError(f"roles: no face is given for {', '.join(lost)}")
    t = DigitalThread(store, name, say)
    if isinstance(source, TemplateDesign):
        draw, driven, pieces = source.draw, tuple(sorted(source.driven.items())), source.pieces
        rows: tuple[CadParameter, ...] = tuple(p for p in source.parameters if p.driven_by is None)
        t.given("dimensions", {k: float(v) for k, v in source.make(values).values.items()})

        def drawn(dimensions: dict[str, float]) -> CadPart:
            return TemplateDesign(draw, rows, dict(driven), pieces=pieces).make(dimensions).part()
        t.step("part", drawn, about="drawn from its dimensions")
    else:
        t.file("drawing", source)
        t.step("part", _read, about="read from the file")
    for k, v in {"places": dict(roles), "repairs": dict(repairs or {}), "size": float(size), "duty": duty,
                 "details": {"leave out": tuple(leave_out), "below": below},
                 "mesher": {"element": element, "cells": int(cells), "arc": arc},
                 "solver": {"method": method, "modes": int(modes)}}.items():
        t.given(k, v)
    t.step("findings", examine)
    t.step("roles", _roles)
    t.step("repaired", _repaired)
    t.step("features", _features, keep=False)
    t.step("feature list", _listed)
    t.step("simplified", _simplified)
    t.step("shape", _calculated, about="the part that is calculated")
    t.step("faces", _faces, about="where the roles are on it")
    t.step("mesh", _mesh)
    t.step("mesh report", _mesh_report)
    t.step("solution", _solution, keep=False)
    t.step("answers", _answers)
    t.step("checks", _checks)
    t.step("report", _report, mesh_report="mesh report", feature_list="feature list")
    return t
