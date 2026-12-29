"""The objects of a study in a FreeCAD document. They hold numbers with units and links to faces, and no code of theirs
runs when a document is recomputed."""
import FreeCAD as App

LOADS = ["Force", "Pressure", "Bearing", "Weight"]
SUPPORTS = ["Fixed", "Roller", "X", "Y", "Z"]
ELEMENTS = ["T10", "T4"]

# kind -> (type of the property, name, group, what it is, value of a new object)
PROPERTIES = {
    "Study": [
        ("App::PropertyLink", "Part", "Study", "The part that is calculated", None),
        ("App::PropertyLength", "Size", "Mesh", "Largest edge of a cell", "8 mm"),
        ("App::PropertyEnumeration", "Element", "Mesh", "Cells: quadratic (T10) or linear (T4) tetrahedra", ELEMENTS),
        ("App::PropertyFloat", "Error", "Mesh", "Refine until the estimated error of the stresses is below this share; "
         "0: no refinement", 0.0),
        ("App::PropertyInteger", "Modes", "Study", "How many natural frequencies", 0),
        ("App::PropertyString", "Buckling", "Study", "Load case whose buckling factors are asked for", ""),
        ("App::PropertyString", "State", "Results", "What happened last", "not calculated"),
        ("App::PropertyString", "Digest", "Results", "Digest of the study and shape that the results belong to", ""),
        ("App::PropertyString", "Folder", "Results", "Where the results are", ""),
    ],
    "Material": [
        ("App::PropertyPressure", "E", "Material", "Modulus of elasticity", "210 GPa"),
        ("App::PropertyFloat", "Nu", "Material", "Poisson's ratio", 0.3),
        ("App::PropertyDensity", "Rho", "Material", "Density", "7850 kg/m^3"),
        ("App::PropertyPressure", "Yield", "Material", "Yield stress; 0: not known", "0 MPa"),
    ],
    "Support": [
        ("App::PropertyLinkSubList", "Faces", "Where", "Faces that are held", None),
        ("App::PropertyEnumeration", "Kind", "Support", "Fixed, free to slide on the face, or one direction held",
         SUPPORTS),
    ],
    "Load": [
        ("App::PropertyLinkSubList", "Faces", "Where", "Loaded faces; a weight acts on the whole part", None),
        ("App::PropertyEnumeration", "Kind", "Load", "Force and bearing force are totals over all faces", LOADS),
        ("App::PropertyForce", "X", "Load", "Force along x", "0 N"),
        ("App::PropertyForce", "Y", "Load", "Force along y", "0 N"),
        ("App::PropertyForce", "Z", "Load", "Force along z", "0 N"),
        ("App::PropertyPressure", "Pressure", "Load", "Positive: against the face", "0 MPa"),
        ("App::PropertyVector", "Direction", "Load", "Of the weight", App.Vector(0, 0, -1)),
        ("App::PropertyString", "Case", "Load", "Load case", "load"),
    ],
    "Contact": [
        ("App::PropertyLinkSubList", "Faces", "Where", "Faces of one body", None),
        ("App::PropertyLinkSubList", "Others", "Where", "Faces of the other body", None),
        ("App::PropertyFloat", "Friction", "Contact", "Coefficient of friction", 0.0),
        ("App::PropertyBool", "Glued", "Contact", "The faces stay together", False),
    ],
    "Group": [("App::PropertyLinkSubList", "Faces", "Where", "Faces that have this name", None)],
    "MeshSize": [
        ("App::PropertyLinkSubList", "Faces", "Where", "Faces with smaller cells", None),
        ("App::PropertyLength", "Size", "Mesh", "Largest edge at these faces", "2 mm"),
    ],
    "Result": [
        ("App::PropertyString", "Folder", "Result", "Folder of the results", ""),
        ("App::PropertyString", "Digest", "Result", "Study and shape that it belongs to", ""),
        ("App::PropertyEnumeration", "Shown", "Result", "State or shape that is drawn", ["-"]),
        ("App::PropertyFloat", "Scale", "Result", "Factor of the displacements; 0: chosen for the picture", 0.0),
        ("App::PropertyString", "Largest", "Result", "Largest value of what is drawn, and its place", ""),
    ],
}


class Thing:
    """Proxy of every object: it knows its kind, and gives old documents the properties that came later."""

    def __init__(self, obj, kind):
        self.Type = f"Mechanora{kind}"
        obj.Proxy = self
        self.complete(obj)

    def complete(self, obj):
        for kind, name, group, what, value in PROPERTIES[self.Type[len("Mechanora"):]]:
            if name not in obj.PropertiesList:
                obj.addProperty(kind, name, group, what)
                if value is not None:
                    setattr(obj, name, value)
        for name in ("State", "Digest", "Folder", "Largest"):
            if name in obj.PropertiesList:
                obj.setEditorMode(name, 1)

    def onDocumentRestored(self, obj):
        self.complete(obj)

    def execute(self, obj):
        return None

    def dumps(self):
        return self.Type

    def loads(self, state):
        self.Type = state


def kind_of(obj):
    """Study, Material, … or None for objects of others."""
    t = getattr(getattr(obj, "Proxy", None), "Type", None)
    return t[len("Mechanora"):] if isinstance(t, str) and t.startswith("Mechanora") else None


def add(kind, study=None, doc=None):
    """A new object of a kind, in the group of a study."""
    doc = doc or App.ActiveDocument
    if kind == "Study":
        obj = doc.addObject("App::DocumentObjectGroupPython", "Study")
    else:
        obj = doc.addObject("App::FeaturePython", kind)
    Thing(obj, kind)
    if study is not None:
        study.addObject(obj)
    if App.GuiUp:
        from mechanora_fc import show
        show.dress(obj, kind)
    return obj


def parts_of(study, kind):
    return [o for o in study.Group if kind_of(o) == kind]


def studies(doc):
    return [o for o in doc.Objects if kind_of(o) == "Study"]
