"""Studies that somebody set up in FreeCAD with the workbench of Mechanora, read without FreeCAD.

    for s in freecad_studies("bracket.FCStd"):
        file = s.write("calculation")                 # study.yaml and the shapes: python -m toporlogy analyse …

The workbench (``freecad/Mechanora``) keeps a study as objects of the document: the part, its material, supports, loads,
contacts, named faces and mesh sizes, with links to faces. :func:`freecad_studies` reads them from the archive
(:func:`~toporlogy.cad.fcstd.look_into`), finds the faces on the shapes that are stored in it, and makes the same
analysis file that the workbench hands to the solver. Nothing in the document is executed.

Objects of FreeCAD's own FEM workbench (``Fem::…``) are something else. They are listed in ``others`` and not taken for
ours: their loads and supports have other meanings, and nobody has checked a translation."""
from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from toporlogy.cad.fcstd import FcDocument, FcObject, look_into, stored_shapes
from toporlogy.cad.files import write_cad
from toporlogy.cad.model import CadPart, cad_part

__all__ = ["WORKBENCH", "FcStudy", "StudyError", "freecad_studies"]

WORKBENCH = "mechanora_fc.objects.Thing"
_GRAVITY = 9806.65                                                                                       # mm/s²


class StudyError(ValueError):
    """A study in the document is not complete; the message says what is missing."""


@dataclass(frozen=True, eq=False)
class FcStudy:
    """``specification``: the analysis file as plain data (mm, N), or None with ``why_not``; ``bodies``: file name to
    the shape that it names."""

    name: str
    part: str
    specification: Mapping[str, Any] | None
    bodies: Mapping[str, CadPart]
    others: tuple[str, ...] = ()
    why_not: str | None = None

    def write(self, folder: str | Path) -> Path:
        """``study.yaml`` and the shapes in a folder; the path of the file."""
        if self.specification is None:
            raise StudyError(self.why_not or "not complete")
        to = Path(folder)
        to.mkdir(parents=True, exist_ok=True)
        for name, body in self.bodies.items():
            write_cad(body, to / name)
        (to / "study.yaml").write_text(json.dumps(self.specification, indent=1, ensure_ascii=False) + "\n",
                                       encoding="utf-8")
        return to / "study.yaml"


def _kind(o: FcObject) -> str | None:
    said = o.properties.get("Proxy")
    return said[9:] if o.script == WORKBENCH and isinstance(said, str) and said.startswith("Mechanora") else None


def freecad_studies(path: str | Path) -> tuple[FcStudy, ...]:
    """The studies in a document, complete or not (notes of the module)."""
    doc = look_into(path)
    mine = [o for o in doc.objects if _kind(o) == "Study"]
    shapes = {o.name: s for o, s in stored_shapes(path) if s is not None} if mine else {}
    others = tuple(f"{o.name} ({o.kind})" for o in doc.objects if o.kind.startswith("Fem::"))
    out = []
    for s in mine:
        try:
            spec, bodies = _specification(doc, s, shapes)
            out.append(FcStudy(s.name, str(s.properties.get("Part")), spec, bodies, others))
        except StudyError as e:
            out.append(FcStudy(s.name, str(s.properties.get("Part")), None, {}, others, str(e)))
    return tuple(out)


def _numbers(part: CadPart, own: str, links: Sequence[tuple[str, str]] | None, shapes: Mapping[str, CadPart],
             who: FcObject) -> list[int]:
    """Numbers (from 1) of linked faces in the part."""
    if not links:
        raise StudyError(f"{who.label}: no faces are chosen")
    size, out = max(float(math.dist(*part.box)), 1.0), []
    for name, sub in links:
        last = sub.rpartition(".")[2]
        k = int(last[4:]) if last.startswith("Face") and last[4:].isdigit() else 0
        home = shapes.get(name)
        if home is None or not 1 <= k <= len(home.faces):
            raise StudyError(f"{who.label}: {sub or 'nothing'} of {name} is no face in the document")
        if name == own:
            out.append(k)
            continue
        f = home.faces[k - 1]
        near = [g.id + 1 for g in part.faces if math.dist(g.centre, f.centre) < 1e-5 * size
                and abs(g.area - f.area) < 1e-6 * max(g.area, f.area)]
        if len(near) != 1:
            raise StudyError(f"{who.label}: {sub} of {name} is not a face of the part any more; choose it again")
        out.append(near[0])
    return sorted(set(out))


def _specification(doc: FcDocument, study: FcObject, shapes: Mapping[str, CadPart]
                   ) -> tuple[dict[str, Any], dict[str, CadPart]]:
    """The same data as ``mechanora_fc/study.py`` makes inside FreeCAD; a test compares the two."""
    own = str(study.properties.get("Part") or "")
    part = shapes.get(own)
    if part is None or not part.solids:
        raise StudyError(f"{study.label}: the part has no solid in the document")
    by_name = {o.name: o for o in doc.objects}
    group = [by_name[n] for n in study.properties.get("Group") or () if n in by_name]
    of = {k: [o for o in group if _kind(o) == k]
          for k in ("Material", "Support", "Load", "Contact", "Group", "MeshSize")}
    if of["Contact"]:
        if len(part.solids) < 2:
            raise StudyError(f"{study.label}: a contact needs a part with two solids or more")
        bodies = {f"body{i + 1}": cad_part(s, f"body{i + 1}") for i, s in enumerate(part.parts_of_shape["solids"])}
        home = {f + 1: (f"body{i + 1}", k + 1) for i in range(len(part.solids))
                for k, f in enumerate(part.solid_faces(i))}
    else:
        bodies, home = {"": part}, {f.id + 1: ("", f.id + 1) for f in part.faces}
    names: dict[str, dict[str, list[int]]] = {b: {} for b in bodies}

    def faces(o: FcObject, key: str = "Faces", more: str = "") -> Any:
        name, where = o.name.lower() + more, dict[str, list[int]]()
        for k in _numbers(part, own, o.properties.get(key), shapes, o):
            b, i = home[k]
            where.setdefault(b, []).append(i)
        for b, numbers in where.items():
            names[b][name] = numbers
        got = [f"{b}.{name}" if b else name for b in where]
        return got[0] if len(got) == 1 else got
    if len(of["Material"]) != 1:
        raise StudyError(f"{study.label}: one material is needed, there are {len(of['Material'])}")
    m = of["Material"][0].properties
    material = {"E": m["E"] / 1e3, "nu": m["Nu"], "rho": m["Rho"] * 1e-3}                 # FreeCAD: kPa, kg/mm³
    if m["Yield"] > 0:
        material["yield"] = m["Yield"] / 1e3
    supports = []
    for s in of["Support"]:
        w, kind = faces(s), s.properties["Kind"]
        supports.append({"type": "roller", "where": w} if kind == "Roller" else
                        {"type": "fixed", "where": w, **({} if kind == "Fixed" else {"components": kind.lower()})})
    if not supports:
        raise StudyError(f"{study.label}: nothing holds the part; add a support")
    loads: dict[str, list[dict[str, Any]]] = {}
    for q in of["Load"]:
        p, kind = q.properties, q.properties["Kind"]
        if kind == "Weight":
            d = p["Direction"]
            size = math.hypot(*d)
            if size == 0.0:
                raise StudyError(f"{q.label}: a weight needs a direction")
            one = {"type": "gravity", "acceleration": [_GRAVITY * v / size for v in d]}
        elif kind == "Pressure":
            one = {"type": "pressure", "where": faces(q), "value": p["Pressure"] / 1e3}
        else:
            F = [p[c] / 1e3 for c in "XYZ"]                                              # FreeCAD: kg mm/s²
            if not any(F):
                raise StudyError(f"{q.label}: the force is zero")
            one = {"type": kind.lower(), "where": faces(q), "force": F}
        loads.setdefault(str(p["Case"] or "").strip() or "load", []).append(one)
    s_ = study.properties
    if not loads and not s_["Modes"]:
        raise StudyError(f"{study.label}: there is no load, and no frequencies are asked for")
    ties = []
    for c in of["Contact"]:
        ends = {"from": faces(c), "to": faces(c, "Others", "_other")}
        ties.append({"type": "tie", **ends} if c.properties["Glued"] else
                    {"type": "contact", "name": c.name.lower(), "friction": c.properties["Friction"], **ends})
    for g in of["Group"]:
        faces(g)
    near: dict[str, dict[str, float]] = {}
    for g in of["MeshSize"]:
        got = faces(g)
        for w in [got] if isinstance(got, str) else got:
            b, _, n = w.rpartition(".")
            near.setdefault(b, {})[n] = g.properties["Size"]
    files = {b: f"{b or 'part'}.brep" for b in bodies}
    each = {b: {"type": "step", "path": files[b], **({"names": n} if n else {})} for b, n in names.items()}
    mesh: dict[str, Any] = {"size": s_["Size"], "element": s_["Element"]}
    head: dict[str, Any] = {"name": study.name.lower(), "units": {"length": "mm", "force": "N"}}
    if "" in each:
        head["part"] = each[""]
        mesh |= {"near": near[""]} if near else {}
    else:
        head["parts"] = {b: {**v, **({"mesh": {"near": near[b]}} if b in near else {})} for b, v in each.items()}
    out = {**head, "mesh": mesh, "material": material, "supports": supports, "loads": loads}
    if ties:
        out["connections"] = ties
    if s_["Modes"]:
        out["modes"] = s_["Modes"]
    if str(s_["Buckling"] or "").strip():
        out["buckling"] = [{"case": s_["Buckling"].strip()}]
    if s_["Error"] > 0:
        out["solve"] = {"error": s_["Error"]}
    return out, {files[b]: v for b, v in bodies.items()}
