"""The commands of the workbench. Each works on what is selected: a part for a new study, faces for a support, a load, a
contact, a group or a mesh size."""
from pathlib import Path

import FreeCAD as App
import FreeCADGui as Gui

from mechanora_fc import objects, runner, show
from mechanora_fc.study import StudyError, shape_of, specification

ICONS = Path(__file__).resolve().parents[1] / "resources"


def selected_faces():
    out = []
    for s in Gui.Selection.getSelectionEx("", 0):
        names = tuple(n for n in s.SubElementNames if n.split(".")[-1].startswith("Face"))
        if names:
            out.append((s.Object, names))
    return out


def active_study():
    """The selected study, or the only one, or the one of the selected object."""
    doc = App.ActiveDocument
    if doc is None:
        return None
    for o in Gui.Selection.getSelection():
        for q in (o, *o.InList):
            if objects.kind_of(q) == "Study":
                return q
    all_ = objects.studies(doc)
    return all_[-1] if all_ else None


def tell(text):
    App.Console.PrintWarning(f"Mechanora: {text}\n")


class Command:
    text = tip = icon = ""
    judges = False                                   # whether a missing piece is written into the state of the study

    def GetResources(self):
        return {"MenuText": self.text, "ToolTip": self.tip, "Pixmap": str(ICONS / f"{self.icon}.svg")}

    def IsActive(self):
        return active_study() is not None

    def Activated(self):
        doc = App.ActiveDocument
        doc.openTransaction(self.text)
        try:
            self.do(doc)
            doc.commitTransaction()
        except StudyError as e:
            doc.abortTransaction()
            tell(e)
            if self.judges and active_study() is not None:
                active_study().State = f"not complete: {e}"
        doc.recompute()


class NewStudy(Command):
    text, tip, icon = "New study", "A study of the selected part, with a material", "study"

    def IsActive(self):
        return App.ActiveDocument is not None

    def do(self, doc):
        picked = [o for o in Gui.Selection.getSelection() if objects.kind_of(o) is None and hasattr(o, "Shape")]
        solids = [o for o in doc.Objects if hasattr(o, "Shape") and o.Shape.Solids and not o.InList]
        s = objects.add("Study", doc=doc)
        s.Part = picked[0] if picked else solids[-1] if solids else None
        if s.Part is not None:
            s.Size = max(shape_of(s).BoundBox.DiagonalLength / 15.0, 1e-3)
        objects.add("Material", s)


class OnFaces(Command):
    kind = ""

    def do(self, doc):
        faces = selected_faces()
        if not faces and self.kind != "Load":
            raise StudyError(f"{self.text}: select faces first")
        o = objects.add(self.kind, active_study())
        if faces:
            o.Faces = faces
        self.more(o)

    def more(self, o):
        return None


class Support(OnFaces):
    text, tip, icon, kind = "Support", "Hold the selected faces", "support", "Support"


class Force(OnFaces):
    text, icon, kind = "Force", "load", "Load"
    tip = "A force on the selected faces, along the inner normal of the first one"

    def more(self, o):
        if not o.Faces:
            raise StudyError("Force: select faces first")
        import Part
        part, subs = o.Faces[0]
        f = Part.getShape(part, subs[0], needSubElement=True).Faces[0]
        u, v = f.Surface.parameter(f.CenterOfMass)
        n = f.normalAt(u, v)
        o.X, o.Y, o.Z = (App.Units.Quantity(f"{-100.0 * c} N") for c in n)


class Pressure(OnFaces):
    text, tip, icon, kind = "Pressure", "A pressure on the selected faces", "pressure", "Load"

    def more(self, o):
        if not o.Faces:
            raise StudyError("Pressure: select faces first")
        o.Kind, o.Pressure = "Pressure", "1 MPa"


class Weight(OnFaces):
    text, tip, icon, kind = "Weight", "The weight of the part", "weight", "Load"

    def more(self, o):
        o.Kind, o.Faces = "Weight", []


class Contact(OnFaces):
    text, icon, kind = "Contact", "contact", "Contact"
    tip = "Faces of two bodies that may touch: select one of the first body, then those of the second"

    def more(self, o):
        faces = [(p, s) for p, subs in o.Faces for s in subs]
        if len(faces) < 2:
            raise StudyError("Contact: select a face of each body")
        o.Faces, o.Others = [faces[0]], faces[1:]


class Group(OnFaces):
    text, tip, icon, kind = "Named faces", "Give the selected faces a name", "group", "Group"


class MeshSize(OnFaces):
    text, tip, icon, kind = "Mesh size", "Smaller cells at the selected faces", "meshsize", "MeshSize"

    def more(self, o):
        o.Size = active_study().Size / 4


class Check(Command):
    text, tip, icon, judges = "Check", "Is the study complete?", "check", True

    def do(self, doc):
        s = active_study()
        spec = specification(s, shape_of(s))
        n = sum(len(v) for v in spec["loads"].values())
        s.State = f"complete: {len(spec['supports'])} support(s), {n} load(s) in {len(spec['loads'])} case(s)"


class Solve(Command):
    text, tip, icon, judges = "Solve", "Calculate the study in a process of its own", "solve", True

    def IsActive(self):
        s = active_study()
        return s is not None and runner.running(s) is None

    def do(self, doc):
        run = runner.solve(active_study())
        run.ended.connect(lambda ok: ok and run.study is not None and show.show(run.study))


class Stop(Command):
    text, tip, icon = "Stop", "End the calculation", "stop"

    def IsActive(self):
        s = active_study()
        return s is not None and runner.running(s) is not None

    def do(self, doc):
        run = runner.running(active_study())
        if run is not None:
            run.stop()


class Show(Command):
    text, tip, icon = "Results", "Show the results on the part, or the part again", "result"

    def IsActive(self):
        s = active_study()
        return s is not None and bool(s.Folder)

    def do(self, doc):
        s = active_study()
        r = next(iter(objects.parts_of(s, "Result")), None)
        if r is not None and r.ViewObject.Visibility:
            r.ViewObject.Visibility, s.Part.ViewObject.Visibility = False, True
        elif show.show(s) is None:
            raise StudyError(f"{s.Label}: the results are gone; solve it again")


COMMANDS = [NewStudy, Support, Force, Pressure, Weight, Contact, Group, MeshSize, Check, Solve, Stop, Show]


def register():
    for c in COMMANDS:
        Gui.addCommand(f"Mechanora_{c.__name__}", c())
    return [f"Mechanora_{c.__name__}" for c in COMMANDS]
