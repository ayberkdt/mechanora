"""Runs inside FreeCAD's own Python (``FreeCADCmd _freecad_worker.py``), never inside the library. The environment
variable ``TOPORLOGY_FREECAD`` names a folder with ``request.json``; the answer goes to ``answer.json`` beside it.

A request is a document (or none) and a list of steps; the answers of the steps come back in the same order. The first
step that fails ends the run and says where. Lengths are in millimetres, angles in degrees, as FreeCAD keeps them."""
import json
import os
import sys
import time
import traceback
import types

import FreeCAD as App
import Part

FOLDER = os.environ.get("TOPORLOGY_FREECAD", "")
UNIT = {"Length": "mm", "Angle": "deg", "": "", "Unit less": ""}
DIMENSIONS = ("App::PropertyLength", "App::PropertyDistance", "App::PropertyAngle", "App::PropertyQuantity",
              "App::PropertyQuantityConstraint", "App::PropertyFloat", "App::PropertyFloatConstraint",
              "App::PropertyInteger", "App::PropertyIntegerConstraint", "App::PropertyPercent")


class Failed(Exception):
    def __init__(self, says, **more):
        super().__init__(says)
        self.more = more


def number(q):
    """(value, unit) of a quantity or a plain number, or None."""
    if isinstance(q, bool):
        return None
    if isinstance(q, (int, float)):
        return float(q), ""
    if hasattr(q, "Value") and hasattr(q, "Unit"):
        kind = getattr(q.Unit, "Type", "")
        return (float(q.Value), UNIT.get(kind, str(kind)))
    return None


def matrix(p):
    m = p.toMatrix() if hasattr(p, "toMatrix") else p
    return [m.A11, m.A12, m.A13, m.A14, m.A21, m.A22, m.A23, m.A24, m.A31, m.A32, m.A33, m.A34, 0.0, 0.0, 0.0, 1.0]


def expressions(o):
    return {path.lstrip("."): text for path, text in getattr(o, "ExpressionEngine", []) or []}


def parameters(doc):
    """Everything that has a name or a dimension and can be set, and what depends on something else."""
    out = []

    def add(target, value, kind, driven=None, note=""):
        got = number(value)
        if got is not None:
            out.append({"target": target, "value": got[0], "unit": got[1], "kind": kind, "driven_by": driven,
                        "note": note})
    for o in doc.Objects:
        ex = expressions(o)
        if o.TypeId == "Spreadsheet::Sheet":
            for cell in o.getNonEmptyCells() if hasattr(o, "getNonEmptyCells") else o.getUsedCells():
                alias = o.getAlias(cell)
                if alias:
                    text = o.getContents(cell)
                    formula = text[1:] if text.startswith("=") else ""
                    free = not formula or number(try_quantity(formula)) is not None
                    add(o.Name + "." + alias, o.get(cell), "cell", None if free else formula)
        elif o.TypeId == "App::VarSet":
            for p in o.PropertiesList:
                if p not in ("ExpressionEngine", "Label", "Label2", "Visibility"):
                    add(o.Name + "." + p, getattr(o, p), "variable", ex.get(p), o.getDocumentationOfProperty(p))
        elif o.TypeId.startswith("Sketcher::"):
            for c in o.Constraints:
                if c.Name and c.Driving:
                    where = "Constraints." + c.Name
                    add(o.Name + "." + where, o.getDatum(c.Name), "dimension", ex.get(where))
        elif o.TypeId.startswith(("Part::", "PartDesign::")):
            for p in o.PropertiesList:
                mode = o.getEditorMode(p)
                if o.getTypeIdOfProperty(p) in DIMENSIONS and "Hidden" not in mode and "ReadOnly" not in mode:
                    add(o.Name + "." + p, getattr(o, p), "property", ex.get(p))
    return out


def try_quantity(text):
    try:
        return App.Units.Quantity(text)
    except Exception:
        return None


def inspect(doc, step):
    objects = []
    for o in doc.Objects:
        shape = getattr(o, "Shape", None)
        objects.append({"name": o.Name, "label": o.Label, "type": o.TypeId, "state": list(o.State),
                        "valid": o.isValid(), "visible": bool(getattr(o, "Visibility", True)),
                        "proxy": type(o.Proxy).__module__ + "." + type(o.Proxy).__name__
                        if getattr(o, "Proxy", None) is not None else None,
                        "placement": matrix(o.Placement) if hasattr(o, "Placement") else None,
                        "solids": len(shape.Solids) if shape is not None and not shape.isNull() else 0,
                        "expressions": expressions(o)})
    return {"name": doc.Name, "label": doc.Label, "objects": objects, "parameters": parameters(doc),
            "materials": materials(doc)}


def materials(doc):
    out = {}
    for o in doc.Objects:
        m = getattr(o, "ShapeMaterial", None)
        if m is not None and getattr(m, "Name", "") not in ("", "Default"):
            d = None
            try:
                q = m.getPhysicalValue("Density")
                d = float(q.getValueAs("kg/m^3").Value) if hasattr(q, "getValueAs") else None
            except Exception:
                d = None
            out[o.Name] = {"name": m.Name, "density": d, "uuid": m.UUID}
    return out


def set_values(doc, step):
    done = {}
    for target, (value, unit) in step["values"].items():
        name, _, rest = target.partition(".")
        o = doc.getObject(name)
        if o is None:
            raise Failed("there is no object " + name, target=target)
        q = App.Units.Quantity(f"{float(value)!r} {unit}") if unit else float(value)
        if o.TypeId == "Spreadsheet::Sheet":
            cell = o.getCellFromAlias(rest)
            if not cell:
                raise Failed(name + " has no cell called " + rest, target=target)
            o.set(cell, f"{float(value)!r} {unit}".strip())
        elif rest.startswith("Constraints."):
            o.setDatum(rest[len("Constraints."):], q)
        elif rest in o.PropertiesList:
            if rest in expressions(o):
                raise Failed(target + " depends on " + expressions(o)[rest], target=target)
            kind = o.getTypeIdOfProperty(rest)
            setattr(o, rest, int(round(float(value))) if "Integer" in kind else q)
        else:
            raise Failed(name + " has no property " + rest, target=target)
        done[target] = value
    return done


def recompute(doc, step):
    t = time.time()
    doc.recompute(None, True, False) if step.get("all") else doc.recompute()
    bad = [{"object": o.Name, "label": o.Label, "type": o.TypeId,
            "says": o.getStatusString() if hasattr(o, "getStatusString") else ""}
           for o in doc.Objects if not o.isValid()]
    empty = [o.Name for o in doc.Objects if o.TypeId == "PartDesign::Body" and o.Tip is not None and o.Shape.isNull()]
    return {"errors": bad, "empty": empty, "seconds": time.time() - t}


def measures(s):
    solids = s.Solids
    rows = []
    for x in solids:
        c, m = x.CenterOfMass, x.MatrixOfInertia
        rows.append({"volume": x.Volume, "area": x.Area, "centre": [c.x, c.y, c.z],
                     "inertia": [m.A11, m.A12, m.A13, m.A21, m.A22, m.A23, m.A31, m.A32, m.A33]})
    return {"solids": rows, "volume": s.Volume, "area": s.Area, "valid": s.isValid(), "faces": len(s.Faces)}


class Shapes:
    """The visible results of a document as a tree; shapes that repeat are written once."""

    def __init__(self, folder, only, show=()):
        self.folder, self.only, self.show, self.parts = folder, only, set(show), {}

    def leaf(self, o, name=None):
        s = Part.getShape(o, "", needSubElement=False, transform=True)
        if s.isNull() or not s.Faces:
            return None
        base = o.getLinkedObject(True) if hasattr(o, "getLinkedObject") else o
        key = base.Name if base is not None else o.Name
        place = s.Placement
        if key not in self.parts:
            own = s.copy(True, False)
            own.Placement = App.Placement()
            f = os.path.join(self.folder, f"{key}.brep")
            own.exportBrep(f)
            mapped = [s.getElementMappedName(f"Face{i + 1}") for i in range(len(s.Faces))]
            self.parts[key] = {"file": f, "label": (base or o).Label, "type": (base or o).TypeId, "names": mapped,
                               "document": (base or o).Document.Name, "measures": measures(own)}
        return {"name": name or o.Label, "object": o.Name, "place": matrix(place), "part": key}

    def node(self, o):
        if self.only is None and not getattr(o, "Visibility", True) and o.Name not in self.show:
            return None
        if o.TypeId in ("App::Part", "Assembly::AssemblyObject") or (
                hasattr(o, "Group") and o.TypeId.startswith("App::DocumentObjectGroup")):
            children = [c for c in (self.node(x) for x in o.Group) if c is not None]
            place = matrix(o.Placement) if hasattr(o, "Placement") else matrix(App.Placement())
            return {"name": o.Label, "object": o.Name, "place": place, "children": children} if children else None
        if o.TypeId == "App::Link":
            scale = o.ScaleVector
            if abs(scale.x - 1) + abs(scale.y - 1) + abs(scale.z - 1) > 1e-12:
                raise Failed(o.Label + " is a link with a scale; that is no rigid motion", object=o.Name)
            linked = o.LinkedObject
            if linked is None:
                raise Failed(o.Label + " links to something that is not there", object=o.Name)
            if o.ElementCount:
                return self.row(o)
            if linked.TypeId in ("App::Part", "Assembly::AssemblyObject"):
                inner = self.node_of(linked)
                if inner is None:
                    return None
                return {"name": o.Label, "object": o.Name, "place": matrix(o.Placement), "children": inner["children"]}
        if hasattr(o, "Shape"):
            return self.leaf(o)
        return None

    def node_of(self, o):
        keep, self.only = self.only, ()
        try:
            return self.node(o)
        finally:
            self.only = keep

    def row(self, o):
        base = self.leaf_of(o.LinkedObject)
        if base is None:
            return None
        children = [{"name": f"{o.Label}_{i}", "object": o.Name, "place": matrix(p), "part": base["part"]}
                    for i, p in enumerate(o.PlacementList)]
        return {"name": o.Label, "object": o.Name, "place": matrix(o.Placement), "children": children}

    def leaf_of(self, o):
        return self.leaf(o)


def used(o, own=()):
    """A shape that another shape was made from is no result of its own. ``own``: objects of studies, which only point."""
    return any(p.TypeId.startswith(("Part::", "PartDesign::", "App::Link")) or getattr(p, "Proxy", None) is not None
               for p in o.InList if p.Name not in own and p.TypeId not in (
                   "App::Part", "Assembly::AssemblyObject", "PartDesign::Body"))


def export(doc, step):
    s = Shapes(step["folder"], step.get("objects"), step.get("show", ()))
    if s.only is not None:
        top = [doc.getObject(n) for n in s.only]
        if None in top:
            raise Failed("there is no object " + s.only[top.index(None)])
    else:
        # a study of our workbench points at the part, which is a result of its own all the same
        own = set(step.get("studies", ()))
        roots = [o for o in doc.Objects if o.Name not in own and all(p.Name in own for p in o.InList)] if own else \
            doc.RootObjects
        top = [o for o in roots if not (o.TypeId.startswith("Part::") and used(o, own))]
    nodes = [n for n in (s.node(o) for o in top) if n is not None]
    return {"tree": nodes, "parts": s.parts}


def bring(doc, step):
    """A STEP, IGES or BREP file by FreeCAD's own import."""
    path = step["path"]
    if path.lower().endswith((".brep", ".brp")):
        shape = Part.Shape()
        shape.importBrep(path)
        o = doc.addObject("Part::Feature", "Shape")
        o.Shape = shape
    else:
        import Import
        Import.insert(path, doc.Name)
    doc.recompute()
    return {"objects": len(doc.Objects)}


def save(doc, step):
    doc.saveAs(step["path"])
    return {"path": step["path"]}


def make(doc, step):
    """Objects from outside: shapes with places, cells, texts, and the raw text of files."""
    made = {}
    groups = {}

    def put(node, parent):
        if node.get("children") is not None:
            g = doc.addObject("App::Part", "Assembly")
            g.Label = node["name"]
            g.Placement = App.Placement(App.Matrix(*node["place"]))
            if parent is not None:
                parent.addObject(g)
            groups[node["name"]] = g.Name
            for c in node["children"]:
                put(c, g)
            return g
        key = node["part"]
        if key not in made:
            o = doc.addObject("Part::Feature", "Part")
            o.Label = key
            shape = Part.Shape()
            shape.importBrep(step["parts"][key]["file"])
            o.Shape = shape
            place = App.Placement(App.Matrix(*node["place"]))
            o.Placement = place.multiply(o.Placement)
            made[key] = o
        else:
            o = doc.addObject("App::Link", "Link")
            o.LinkedObject = made[key]
            o.Label = node["name"]
            o.LinkTransform = False
            o.Placement = App.Placement(App.Matrix(*node["place"]))
        if node["name"] != o.Label and o.TypeId == "Part::Feature":
            o.Label2 = node["name"]
        if parent is not None:
            parent.addObject(o)
        return o
    for node in step.get("tree", []):
        put(node, None)
    if step.get("cells"):
        sheet = doc.addObject("Spreadsheet::Sheet", step.get("sheet", "Mechanora"))
        for i, (name, value, unit, note) in enumerate(step["cells"], 1):
            sheet.set(f"A{i}", name)
            sheet.set(f"B{i}", f"{float(value)!r} {unit}".strip())
            sheet.set(f"C{i}", note)
            try:
                sheet.setAlias(f"B{i}", name)
            except Exception as e:
                raise Failed(f"{name!r} cannot be the name of a cell ({e})") from e
    for name, text in step.get("texts", {}).items():
        t = doc.addObject("App::TextDocument", "Text")
        t.Label, t.Text = name, text
    doc.recompute()
    return {"parts": {k: o.Name for k, o in made.items()}, "groups": groups}


STEPS = {"inspect": inspect, "set": set_values, "recompute": recompute, "export": export, "save": save, "make": make,
         "bring": bring}


def keep_studies():
    """Studies of our workbench go through this process unharmed. The class of their objects lives in an addon that is
    not loaded here, and FreeCAD would save them without it; a class of the same name keeps what it is given."""
    class Thing:
        def loads(self, state):
            self.state = state

        def dumps(self):
            return self.state
    package, module = types.ModuleType("mechanora_fc"), types.ModuleType("mechanora_fc.objects")
    Thing.__module__, Thing.__qualname__ = module.__name__, "Thing"
    vars(module)["Thing"], vars(package)["objects"] = Thing, module
    sys.modules.setdefault("mechanora_fc", package)
    sys.modules.setdefault("mechanora_fc.objects", module)


def _main():
    with open(os.path.join(FOLDER, "request.json"), encoding="utf-8") as fh:
        ask = json.load(fh)
    keep_studies()
    answer = {"version": App.Version()[:3], "kernel": Part.OCC_VERSION, "steps": []}
    at = "open"
    try:
        if ask.get("document"):
            doc = App.openDocument(ask["document"], True)
        elif ask.get("steps"):
            doc = App.newDocument("Mechanora")
        for step in ask.get("steps", []):
            at = step["step"]
            answer["steps"].append(STEPS[at](doc, step))
        answer["ok"] = True
    except Failed as e:
        answer |= {"ok": False, "stage": at, "says": str(e), **e.more}
    except BaseException as e:
        answer |= {"ok": False, "stage": at, "says": f"{type(e).__name__}: {e}",
                   "trace": traceback.format_exc()[-3000:]}
    path = os.path.join(FOLDER, "answer.json")
    with open(path + ".part", "w", encoding="utf-8") as fh:
        json.dump(answer, fh)
    os.replace(path + ".part", path)


if FOLDER:
    _main()
    sys.stdout.flush()
    os._exit(0)
