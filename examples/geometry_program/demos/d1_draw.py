"""Run by FreeCAD (``FreeCADCmd d1_draw.py``, DEMO_FOLDER names the folder): draws the bracket of D1 as a designer would, a
body from sketches whose dimensions stand in a spreadsheet, and saves ``bracket.FCStd``."""
import os

import FreeCAD as App
import Part
import Sketcher

V, C = App.Vector, Sketcher.Constraint
CELLS = [("base", 80), ("width", 60), ("base_t", 5), ("wall_t", 5), ("height", 70), ("corner", 5), ("rib_t", 4), ("rib_x", 64), ("rib_z", 60),
         ("root", 3), ("bolt", 6.6), ("screw", 5.5), ("x1", 22), ("x2", 66), ("y", 22), ("z1", 30), ("z2", 56)]
doc = App.newDocument("bracket")
sheet = doc.addObject("Spreadsheet::Sheet", "Sizes")
for i, (name, value) in enumerate(CELLS, 1):
    sheet.set(f"A{i}", name)
    sheet.set(f"B{i}", f"={value} mm")
    sheet.setAlias(f"B{i}", name)
doc.recompute()
body = doc.addObject("PartDesign::Body", "Bracket")
D = dict(CELLS)


def sketch(name, plane):
    """plane: 0 to 2 for XY, XZ, YZ."""
    s = body.newObject("Sketcher::SketchObject", name)
    s.AttachmentSupport = [([o for o in body.Origin.OriginFeatures if "Plane" in o.Name][plane], "")]
    s.MapMode = "FlatFace"
    return s


def size(s, constraint, name, formula):
    s.renameConstraint(s.addConstraint(constraint), name)
    s.setExpression("Constraints." + name, formula)


def both_ways(kind, name, profile, length):
    f = body.newObject("PartDesign::" + kind, name)
    f.Profile = profile
    f.Midplane = True
    f.setExpression("Length", length)
    doc.recompute()
    return f


s = sketch("Profile", 1)
b, tb, tw, h, r = (D[k] for k in ("base", "base_t", "wall_t", "height", "corner"))
p = [V(0, 0, 0), V(b, 0, 0), V(b, tb, 0), V(tw + r, tb, 0), V(tw, tb + r, 0), V(tw, h, 0), V(0, h, 0)]
for i in (0, 1, 2):
    s.addGeometry(Part.LineSegment(p[i], p[i + 1]), False)                                          # 0 below, 1 end, 2 top
middle = V(tw + r, tb + r, 0)
s.addGeometry(Part.ArcOfCircle(Part.Circle(middle, V(0, 0, 1), r), 3.141592653589793, 4.71238898038469), False)            # 3, from E to D
for i in (4, 5):
    s.addGeometry(Part.LineSegment(p[i], p[i + 1]), False)                                          # 4 wall, 5 upper end
s.addGeometry(Part.LineSegment(p[6], p[0]), False)                                                  # 6 back
for one, at, two, there in ((0, 2, 1, 1), (1, 2, 2, 1), (4, 2, 5, 1), (5, 2, 6, 1), (6, 2, 0, 1)):
    s.addConstraint(C("Coincident", one, at, two, there))
s.addConstraint(C("Tangent", 2, 2, 3, 2))
s.addConstraint(C("Tangent", 4, 1, 3, 1))
for i in (0, 2, 5):
    s.addConstraint(C("Horizontal", i))
for i in (1, 4, 6):
    s.addConstraint(C("Vertical", i))
s.addConstraint(C("Coincident", 0, 1, -1, 1))
size(s, C("DistanceX", 0, 1, 0, 2, b), "base", "Sizes.base")
size(s, C("DistanceY", 1, 1, 1, 2, tb), "base_t", "Sizes.base_t")
size(s, C("DistanceX", 5, 2, 5, 1, tw), "wall_t", "Sizes.wall_t")
size(s, C("DistanceY", 6, 2, 6, 1, h), "height", "Sizes.height")
size(s, C("Radius", 3, r), "corner", "Sizes.corner")
both_ways("Pad", "Angle", s, "Sizes.width")

t = sketch("RibOutline", 1)
q = [V(tw / 2, tb / 2, 0), V(D["rib_x"], tb / 2, 0), V(tw / 2, D["rib_z"], 0)]
for i in range(3):
    t.addGeometry(Part.LineSegment(q[i], q[(i + 1) % 3]), False)
for i in range(3):
    t.addConstraint(C("Coincident", i, 2, (i + 1) % 3, 1))
t.addConstraint(C("Horizontal", 0))
t.addConstraint(C("Vertical", 2))
size(t, C("DistanceX", -1, 1, 0, 1, tw / 2), "x0", "Sizes.wall_t / 2")
size(t, C("DistanceY", -1, 1, 0, 1, tb / 2), "z0", "Sizes.base_t / 2")
size(t, C("DistanceX", -1, 1, 0, 2, D["rib_x"]), "reach", "Sizes.rib_x")
size(t, C("DistanceY", -1, 1, 1, 2, D["rib_z"]), "rise", "Sizes.rib_z")
rib = both_ways("Pad", "Rib", t, "Sizes.rib_t")
roots = [f"Edge{i}" for i, e in enumerate(rib.Shape.Edges, 1) if all(abs(abs(v.y) - D["rib_t"] / 2) < 1e-6 for v in e.discretize(3))
         and all(min(abs(v.z - tb), abs(v.x - tw), abs(((v.x - middle.x) ** 2 + (v.z - middle.y) ** 2) ** 0.5 - r)) < 1e-6
                 and tw - 1e-6 < v.x and tb - 1e-6 < v.z for v in e.discretize(3))]
assert len(roots) == 6, roots                                              # base, corner and wall on both sides of the rib
round_ = body.newObject("PartDesign::Fillet", "Roots")
round_.Base = (rib, roots)
round_.setExpression("Radius", "Sizes.root")
doc.recompute()


def holes(name, plane, places, radius, length):
    k = sketch(name, plane)
    for i, ((x, fx, sx), (y, fy, sy)) in enumerate(places):
        n = k.addGeometry(Part.Circle(V(sx * x, sy * y, 0), V(0, 0, 1), D[radius] / 2), False)
        size(k, C("Radius", n, D[radius] / 2), f"r{i}", f"Sizes.{radius} / 2")
        for word, value, formula, sign in (("DistanceX", x, fx, sx), ("DistanceY", y, fy, sy)):
            ends = (-1, 1, n, 3) if sign > 0 else (n, 3, -1, 1)
            size(k, C(word, *ends, value), f"{word[-1].lower()}{i}", f"Sizes.{formula}")
    both_ways("Pocket", name + "Cut", k, length)


holes("Bolts", 0, [((D[x], x, 1), (D["y"], "y", s)) for x in ("x1", "x2") for s in (1, -1)], "bolt", "Sizes.base_t * 4")
holes("Screws", 2, [((D["y"], "y", s), (D[z], z, 1)) for z in ("z1", "z2") for s in (1, -1)], "screw", "Sizes.wall_t * 4")
doc.recompute()
bad = [o.Name for o in doc.Objects if not o.isValid()]
assert not bad, bad
doc.saveAs(os.path.join(os.environ["DEMO_FOLDER"], "bracket.FCStd"))
print("DRAWN", body.Shape.Volume, len(body.Shape.Faces), len(body.Shape.Solids))
