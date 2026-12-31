"""From the objects of a study to an analysis file of Mechanora, and what is missing before it can be solved."""
import hashlib
import json
from pathlib import Path

import FreeCAD as App
import Part

from mechanora_fc.objects import parts_of

GRAVITY = 9806.65                                                                                       # mm/s²


class StudyError(Exception):
    """The study is not complete; the message says what is missing and where."""


def shape_of(study):
    """The shape that is calculated, where it stands in the document."""
    if study.Part is None:
        raise StudyError(f"{study.Label}: say which part is calculated (property Part)")
    s = Part.getShape(study.Part)
    if s.isNull() or not s.Solids:
        raise StudyError(f"{study.Label}: {study.Part.Label} holds no solid")
    return s


def _outwards(f):
    u0, u1, v0, v1 = f.ParameterRange
    return f.normalAt((u0 + u1) / 2, (v0 + v1) / 2)


def _numbers(shape, links, who, part):
    """Numbers of the selected faces in the shape. A face may have been picked on a feature inside the body: it is found
    by its place, its area and its normal, and a face that is not on the part is refused."""
    if not links:
        raise StudyError(f"{who.Label}: no faces are chosen")
    all_, out = [(f.CenterOfMass, f.Area) for f in shape.Faces], []
    for obj, subs in links:
        for sub in [subs] if isinstance(subs, str) else subs:
            if not sub.split(".")[-1].startswith("Face"):
                raise StudyError(f"{who.Label}: {sub} of {obj.Label} is no face")
            f = Part.getShape(obj, sub, needSubElement=True)
            if f.isNull():
                raise StudyError(f"{who.Label}: {sub} of {obj.Label} is gone")
            if obj is part and sub[4:].isdigit() and int(sub[4:]) <= len(all_):
                out.append(int(sub[4:]))
                continue
            c, a = f.CenterOfMass, f.Area
            size = max(shape.BoundBox.DiagonalLength, 1.0)
            near = [i + 1 for i, (d, b) in enumerate(all_)
                    if c.distanceToPoint(d) < 1e-5 * size and abs(a - b) < 1e-6 * max(a, b)]
            if len(near) > 1:                                                          # bodies that touch: which side?
                near = [i for i in near if _outwards(shape.Faces[i - 1]).dot(_outwards(f)) > 0.0]
            if len(near) != 1:
                raise StudyError(f"{who.Label}: {sub} of {obj.Label} is not a face of the part any more; "
                                 "choose it again")
            out.append(near[0])
    return sorted(set(out))


def _in(value, unit):
    return float(value.getValueAs(unit))


def bodies(study, shape):
    """The shapes that are meshed: the whole part, or each of its solids by itself when some of its faces only touch."""
    if not parts_of(study, "Contact"):
        return {"": shape}
    if len(shape.Solids) < 2:
        raise StudyError(f"{study.Label}: a contact needs a part with two solids or more")
    return {f"body{i + 1}": s for i, s in enumerate(shape.Solids)}


def specification(study, shape):
    """The analysis file as plain data. Lengths in mm, forces in N."""
    near, own = {}, bodies(study, shape)
    names = {b: {} for b in own}
    home = {}                                                         # number of a face in the part -> (body, number)
    for b, s in own.items():
        for i, f in enumerate(s.Faces):
            home[next(k + 1 for k, g in enumerate(shape.Faces) if g.isSame(f))] = (b, i + 1)

    def faces(o, links=None, more=""):
        name, where = o.Name.lower() + more, {}
        for k in _numbers(shape, o.Faces if links is None else links, o, study.Part):
            b, i = home[k]
            where.setdefault(b, []).append(i)
        for b, numbers in where.items():
            names[b][name] = numbers
        got = [f"{b}.{name}" if b else name for b in where]
        return got[0] if len(got) == 1 else got
    materials = parts_of(study, "Material")
    if len(materials) != 1:
        raise StudyError(f"{study.Label}: one material is needed, there are {len(materials)}")
    m = materials[0]
    material = {"E": _in(m.E, "MPa"), "nu": float(m.Nu), "rho": _in(m.Rho, "kg/m^3") * 1e-12}
    if _in(m.Yield, "MPa") > 0:
        material["yield"] = _in(m.Yield, "MPa")
    supports = []
    for s in parts_of(study, "Support"):
        w = faces(s)
        supports.append({"type": "roller", "where": w} if s.Kind == "Roller" else
                        {"type": "fixed", "where": w, **({} if s.Kind == "Fixed" else {"components": s.Kind.lower()})})
    if not supports:
        raise StudyError(f"{study.Label}: nothing holds the part; add a support")
    loads = {}
    for q in parts_of(study, "Load"):
        F = [_in(v, "N") for v in (q.X, q.Y, q.Z)]
        if q.Kind == "Weight":
            d = App.Vector(q.Direction)
            if d.Length == 0:
                raise StudyError(f"{q.Label}: a weight needs a direction")
            d.normalize()
            one = {"type": "gravity", "acceleration": [GRAVITY * v for v in d]}
        elif q.Kind == "Pressure":
            one = {"type": "pressure", "where": faces(q), "value": _in(q.Pressure, "MPa")}
        else:
            if not any(F):
                raise StudyError(f"{q.Label}: the force is zero")
            one = {"type": q.Kind.lower(), "where": faces(q), "force": F}
        loads.setdefault(q.Case.strip() or "load", []).append(one)
    if not loads and not study.Modes:
        raise StudyError(f"{study.Label}: there is no load, and no frequencies are asked for")
    ties = []
    for c in parts_of(study, "Contact"):
        ends = {"from": faces(c), "to": faces(c, c.Others, "_other")}
        ties.append({"type": "tie", **ends} if c.Glued else
                    {"type": "contact", "name": c.Name.lower(), "friction": float(c.Friction), **ends})
    for g in parts_of(study, "Group"):
        faces(g)
    for s in parts_of(study, "MeshSize"):
        got = faces(s)
        for w in [got] if isinstance(got, str) else got:
            b, _, n = w.rpartition(".")
            near.setdefault(b, {})[n] = _in(s.Size, "mm")
    part = {b: {"type": "step", "path": f"{b or 'part'}.brep", **({"names": n} if n else {})} for b, n in names.items()}
    mesh = {"size": _in(study.Size, "mm"), "element": study.Element}
    if "" in part:
        shapes = {"part": part[""]}
        mesh |= {"near": near[""]} if near else {}
    else:
        shapes = {"parts": {b: {**v, **({"mesh": {"near": near[b]}} if b in near else {})} for b, v in part.items()}}
    out = {"name": study.Name.lower(), "units": {"length": "mm", "force": "N"}, **shapes, "mesh": mesh,
           "material": material, "supports": supports, "loads": loads}
    if ties:
        out["connections"] = ties
    if study.Modes:
        out["modes"] = int(study.Modes)
    if study.Buckling.strip():
        out["buckling"] = [{"case": study.Buckling.strip()}]
    if study.Error > 0:
        out["solve"] = {"error": float(study.Error)}
    return out


def digest(spec, shape):
    """Of everything that the results depend on: numbers and shape."""
    h = hashlib.sha256(json.dumps(spec, sort_keys=True).encode())
    h.update(shape.exportBrepToString().encode())
    return h.hexdigest()


def current(study):
    """The digest of the study as it is now, or None when it cannot be solved."""
    try:
        s = shape_of(study)
        return digest(specification(study, s), s)
    except StudyError:
        return None


def write(study, folder):
    """``study.yaml`` (JSON is YAML) and the shapes in a folder; the digest of all."""
    folder = Path(folder)
    shape = shape_of(study)
    spec = specification(study, shape)
    for b, s in bodies(study, shape).items():
        s.exportBrep(str(folder / f"{b or 'part'}.brep"))
    (folder / "study.yaml").write_text(json.dumps(spec, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return digest(spec, shape)
