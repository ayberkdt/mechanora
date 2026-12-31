"""Run by FreeCAD itself (``FreeCADCmd _freecad_docs.py``): draws the documents of the tests into the folder that the
environment variable ``TOPORLOGY_DOCS`` names. Every volume that the tests expect is a closed form of the numbers here."""
import os

import FreeCAD as App
import Part

FOLDER = os.environ.get("TOPORLOGY_DOCS", "")
V = App.Vector


def save(doc, name):
    doc.recompute()
    bad = [o.Name for o in doc.Objects if not o.isValid()]
    assert not bad, (name, bad)
    doc.saveAs(os.path.join(FOLDER, name + ".FCStd"))
    App.closeDocument(doc.Name)


def cells(doc, name, rows):
    s = doc.addObject("Spreadsheet::Sheet", name)
    for i, (alias, text) in enumerate(rows, 1):
        s.set(f"A{i}", alias)
        s.set(f"B{i}", text)
        s.setAlias(f"B{i}", alias)
    doc.recompute()
    return s


def on_plane(sketch, body, k):
    """k: 0 to 2 for the planes XY, XZ, YZ of a body."""
    plane = [o for o in body.Origin.OriginFeatures if "Plane" in o.Name][k]
    sketch.AttachmentSupport = [(plane, "")]
    sketch.MapMode = "FlatFace"


def rectangle(sketch, w, d, x0=0.0, y0=0.0):
    import Sketcher
    n = sketch.GeometryCount
    p = [V(x0, y0, 0), V(x0 + w, y0, 0), V(x0 + w, y0 + d, 0), V(x0, y0 + d, 0)]
    for i in range(4):
        sketch.addGeometry(Part.LineSegment(p[i], p[(i + 1) % 4]), False)
    for i in range(4):
        sketch.addConstraint(Sketcher.Constraint("Coincident", n + i, 2, n + (i + 1) % 4, 1))
    for i, t in enumerate(("Horizontal", "Vertical", "Horizontal", "Vertical")):
        sketch.addConstraint(Sketcher.Constraint(t, n + i))
    if x0 == y0 == 0.0:
        sketch.addConstraint(Sketcher.Constraint("Coincident", n, 1, -1, 1))
    named(sketch, Sketcher.Constraint("DistanceX", n, 1, n, 2, w), "width")
    named(sketch, Sketcher.Constraint("DistanceY", n + 1, 1, n + 1, 2, d), "depth")


def named(sketch, constraint, name):
    sketch.renameConstraint(sketch.addConstraint(constraint), name)


def circle(sketch, x, y, r, tag=""):
    import Sketcher
    n = sketch.addGeometry(Part.Circle(V(x, y, 0), V(0, 0, 1), r), False)
    named(sketch, Sketcher.Constraint("Radius", n, r), "radius" + tag)
    named(sketch, Sketcher.Constraint("DistanceX", -1, 1, n, 3, x), "x" + tag)
    named(sketch, Sketcher.Constraint("DistanceY", -1, 1, n, 3, y), "y" + tag)
    return n


def bracket():
    """PartDesign, driven by a spreadsheet: a plate with two holes whose distance depends on the width."""
    doc = App.newDocument("bracket")
    cells(doc, "Sizes", [("width", "=60 mm"), ("depth", "=40 mm"), ("thick", "=8 mm"), ("hole", "=6 mm"),
                         ("pitch", "=width - 20 mm")])
    body = doc.addObject("PartDesign::Body", "Body")
    s = body.newObject("Sketcher::SketchObject", "Outline")
    on_plane(s, body, 0)
    rectangle(s, 60, 40)
    s.setExpression("Constraints.width", "Sizes.width")
    s.setExpression("Constraints.depth", "Sizes.depth")
    pad = body.newObject("PartDesign::Pad", "Pad")
    pad.Profile = s
    pad.setExpression("Length", "Sizes.thick")
    doc.recompute()
    h = body.newObject("Sketcher::SketchObject", "Holes")
    on_plane(h, body, 0)
    circle(h, 10, 20, 3, "1")
    circle(h, 50, 20, 3, "2")
    for k, x in (("1", "Sizes.width / 2 - Sizes.pitch / 2"), ("2", "Sizes.width / 2 + Sizes.pitch / 2")):
        h.setExpression("Constraints.radius" + k, "Sizes.hole / 2")
        h.setExpression("Constraints.x" + k, x)
        h.setExpression("Constraints.y" + k, "Sizes.depth / 2")
    doc.recompute()
    p = body.newObject("PartDesign::Pocket", "Pocket")
    p.Profile = h
    p.Type = "ThroughAll"
    p.Midplane = False
    p.Reversed = True
    doc.recompute()
    save(doc, "bracket")


def block():
    """Part: a box less a rod, dimensions as properties, one of them an expression."""
    doc = App.newDocument("block")
    b, c = doc.addObject("Part::Box", "Box"), doc.addObject("Part::Cylinder", "Rod")
    b.Length, b.Width, b.Height = 30, 20, 10
    c.Radius, c.Height = 4, 30
    c.Placement = App.Placement(V(15, 10, -5), App.Rotation())
    c.setExpression("Height", "Box.Height + 20 mm")
    cut = doc.addObject("Part::Cut", "Cut")
    cut.Base, cut.Tool = b, c
    b.Visibility = c.Visibility = False
    save(doc, "block")


def variables():
    """PartDesign, driven by a set of variables."""
    doc = App.newDocument("variables")
    v = doc.addObject("App::VarSet", "Vars")
    for n, x in (("side", 25.0), ("height", 12.0)):
        v.addProperty("App::PropertyLength", n, "Sizes", n + " of the block")
        setattr(v, n, x)
    v.addProperty("App::PropertyLength", "double", "Sizes", "twice the side")
    v.setExpression("double", "side * 2")
    body = doc.addObject("PartDesign::Body", "Body")
    s = body.newObject("Sketcher::SketchObject", "Outline")
    on_plane(s, body, 0)
    rectangle(s, 25, 50)
    s.setExpression("Constraints.width", "Vars.side")
    s.setExpression("Constraints.depth", "Vars.double")
    pad = body.newObject("PartDesign::Pad", "Pad")
    pad.Profile = s
    pad.setExpression("Length", "Vars.height")
    save(doc, "variables")


def shaft():
    """A half section turned about an axis."""
    doc = App.newDocument("shaft")
    body = doc.addObject("PartDesign::Body", "Body")
    s = body.newObject("Sketcher::SketchObject", "Half")
    on_plane(s, body, 1)
    rectangle(s, 6, 40)
    r = body.newObject("PartDesign::Revolution", "Turned")
    r.Profile = s
    r.ReferenceAxis = (s, ["V_Axis"])
    r.Angle = 360
    save(doc, "shaft")


def ribs():
    """A plate with a row of ribs: a number of copies as a parameter."""
    doc = App.newDocument("ribs")
    v = doc.addObject("App::VarSet", "Vars")
    v.addProperty("App::PropertyInteger", "number", "Sizes", "ribs")
    v.number = 5
    body = doc.addObject("PartDesign::Body", "Body")
    s = body.newObject("Sketcher::SketchObject", "Outline")
    on_plane(s, body, 0)
    rectangle(s, 100, 30)
    pad = body.newObject("PartDesign::Pad", "Pad")
    pad.Profile = s
    pad.Length = 3
    r = body.newObject("Sketcher::SketchObject", "Rib")
    on_plane(r, body, 0)
    rectangle(r, 2, 30, 5, 0)
    import Sketcher
    named(r, Sketcher.Constraint("DistanceX", -1, 1, 0, 1, 5), "start")
    r.addConstraint(Sketcher.Constraint("DistanceY", -1, 1, 0, 1, 0))
    up = body.newObject("PartDesign::Pad", "Up")
    up.Profile = r
    up.Length = 10
    doc.recompute()
    n = body.newObject("PartDesign::LinearPattern", "Row")
    n.Originals = [up]
    n.Direction = (s, ["H_Axis"])
    n.Length = 80
    n.Occurrences = 5
    n.setExpression("Occurrences", "Vars.number")
    body.Tip = n
    save(doc, "ribs")


def rounded():
    """One rounded and one bevelled edge."""
    doc = App.newDocument("rounded")
    body = doc.addObject("PartDesign::Body", "Body")
    s = body.newObject("Sketcher::SketchObject", "Outline")
    on_plane(s, body, 0)
    rectangle(s, 40, 30)
    pad = body.newObject("PartDesign::Pad", "Pad")
    pad.Profile = s
    pad.Length = 10
    doc.recompute()

    def edge(shape, x, y):
        k = next(i + 1 for i, e in enumerate(shape.Edges) if (e.CenterOfMass - V(x, y, 5)).Length < 1e-6)
        return f"Edge{k}"
    f = body.newObject("PartDesign::Fillet", "Fillet")
    f.Base = (pad, [edge(pad.Shape, 0, 0)])
    f.Radius = 4
    doc.recompute()
    c = body.newObject("PartDesign::Chamfer", "Chamfer")
    c.Base = (f, [edge(f.Shape, 40, 30)])
    c.Size = 3
    save(doc, "rounded")


def tray():
    """A box that is hollowed out from above."""
    doc = App.newDocument("tray")
    b = doc.addObject("Part::Box", "Box")
    b.Length, b.Width, b.Height = 50, 40, 20
    doc.recompute()
    t = doc.addObject("Part::Thickness", "Tray")
    k = next(i + 1 for i, f in enumerate(b.Shape.Faces) if abs(f.CenterOfMass.z - 20) < 1e-6)
    t.Faces = (b, [f"Face{k}"])
    t.Value = -2
    t.Join = 2
    b.Visibility = False
    save(doc, "tray")


def primitives():
    """Ball, ring, cone, prism beside each other, each an own part."""
    doc = App.newDocument("primitives")
    for kind, name, at, sizes in (("Part::Sphere", "Ball", 0, {"Radius": 5}), ("Part::Torus", "Ring", 40, {"Radius1": 8, "Radius2": 2}),
                                  ("Part::Cone", "Cone", 80, {"Radius1": 6, "Radius2": 2, "Height": 9}),
                                  ("Part::Prism", "Prism", 120, {"Polygon": 6, "Circumradius": 7, "Height": 11})):
        o = doc.addObject(kind, name)
        for k, x in sizes.items():
            setattr(o, k, x)
        o.Placement = App.Placement(V(at, 0, 0), App.Rotation(V(1, 1, 0), 20))
    save(doc, "primitives")


def angle():
    """A sector of a disc with its angle, and a wedge whose angle is a dimension of a sketch."""
    import Sketcher
    doc = App.newDocument("angle")
    body = doc.addObject("PartDesign::Body", "Body")
    s = body.newObject("Sketcher::SketchObject", "Wedge")
    on_plane(s, body, 0)
    p = [V(0, 0, 0), V(30, 0, 0), V(30, 30 * 0.5773502691896257, 0)]
    for i in range(3):
        s.addGeometry(Part.LineSegment(p[i], p[(i + 1) % 3]), False)
    for i in range(3):
        s.addConstraint(Sketcher.Constraint("Coincident", i, 2, (i + 1) % 3, 1))
    s.addConstraint(Sketcher.Constraint("Coincident", 0, 1, -1, 1))
    s.addConstraint(Sketcher.Constraint("Horizontal", 0))
    s.addConstraint(Sketcher.Constraint("Vertical", 1))
    named(s, Sketcher.Constraint("DistanceX", 0, 1, 0, 2, 30), "length")
    named(s, Sketcher.Constraint("Angle", 0, 1, 2, 2, App.Units.Quantity("30 deg")), "slope")
    pad = body.newObject("PartDesign::Pad", "Pad")
    pad.Profile = s
    pad.Length = 10
    save(doc, "angle")


def machine():
    """Groups in groups, a part that repeats by links, a row of links."""
    doc = App.newDocument("machine")
    plate = doc.addObject("Part::Box", "Plate")
    plate.Length, plate.Width, plate.Height = 40, 30, 5
    plate.Label = "plate"
    pin = doc.addObject("Part::Cylinder", "Pin")
    pin.Radius, pin.Height = 3, 25
    pin.Label = "pin"
    joint = doc.addObject("App::Part", "Joint")
    joint.Label = "joint"
    upper = doc.addObject("App::Link", "Upper")
    upper.LinkedObject, upper.Label = plate, "upper plate"
    upper.Placement = App.Placement(V(0, 0, 20), App.Rotation(V(0, 0, 1), 90))
    for o in (plate, pin, upper):
        joint.addObject(o)
    top = doc.addObject("App::Part", "Machine")
    top.Label = "machine"
    top.addObject(joint)
    second = doc.addObject("App::Link", "Second")
    second.LinkedObject, second.Label = joint, "second joint"
    second.Placement = App.Placement(V(100, 0, 0), App.Rotation(V(1, 2, 3), 40))
    row = doc.addObject("App::Link", "Row")
    row.LinkedObject, row.Label = pin, "row"
    row.ElementCount = 3
    row.PlacementList = [App.Placement(V(10 * i, 60, 0), App.Rotation()) for i in range(3)]
    for o in (second, row):
        top.addObject(o)
    top.Placement = App.Placement(V(1, 2, 3), App.Rotation(V(0, 0, 1), 15))
    save(doc, "machine")


def joined():
    """The assembly workbench: two boxes in an assembly, one of them a link."""
    doc = App.newDocument("joined")
    a = doc.addObject("Assembly::AssemblyObject", "Assembly")
    a.Label = "assembly"
    base = doc.addObject("Part::Box", "Base")
    base.Length, base.Width, base.Height = 20, 20, 5
    a.addObject(base)
    link = doc.addObject("App::Link", "Lid")
    link.LinkedObject = base
    link.Label = "lid"
    link.Placement = App.Placement(V(0, 0, 5), App.Rotation())
    a.addObject(link)
    save(doc, "joined")


class Grower:
    """The class of a scripted object: a box whose height is twice its width."""

    def __init__(self, o):
        o.Proxy = self
        o.addProperty("App::PropertyLength", "Side", "Base")

    def execute(self, o):
        o.Shape = Part.makeBox(o.Side.Value, o.Side.Value, 2 * o.Side.Value)

    def dumps(self):
        return None

    def loads(self, state):
        return None


def scripted():
    doc = App.newDocument("scripted")
    o = doc.addObject("Part::FeaturePython", "Grower")
    Grower(o)
    o.Side = 4
    save(doc, "scripted")


def linked():
    """A link to a part of another file."""
    first = App.newDocument("source")
    b = first.addObject("Part::Box", "Box")
    first.recompute()
    first.saveAs(os.path.join(FOLDER, "source.FCStd"))
    doc = App.newDocument("linked")
    doc.saveAs(os.path.join(FOLDER, "linked.FCStd"))
    x = doc.addObject("App::Link", "Far")
    x.LinkedObject = b
    doc.recompute()
    doc.save()


DOCUMENTS = (bracket, block, variables, shaft, ribs, rounded, tray, primitives, angle, machine, joined, scripted, linked)

if FOLDER:
    import sys
    import traceback
    try:
        for make in DOCUMENTS:
            make()
        print("ALL DRAWN", flush=True)
    except BaseException:
        traceback.print_exc()
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(0)
