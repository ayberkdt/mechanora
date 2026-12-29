"""Run by FreeCAD (``FreeCADCmd d3_draw.py``, DEMO_FOLDER names the folder): draws the joint of D3 as an assembly, a base,
an angle and one bolt that stands in two places, saves ``joint.FCStd`` and writes ``joint.step`` with FreeCAD's exporter."""
import json
import os

import FreeCAD as App
import Import
import Part

D = json.loads(os.environ["DEMO_SIZES"])
V = App.Vector
doc = App.newDocument("joint")
whole = doc.addObject("App::Part", "joint")


def body(name, shape):
    o = doc.addObject("Part::Feature", name)
    o.Shape = shape.removeSplitter()
    whole.addObject(o)
    return o


b, a, s = D["base"], D["angle"], D["bolt"]
at = [V(s["x"], y, 0) for y in (-s["y"], s["y"])]
half = b["width"] / 2


def drilled(shape, low, high):
    for p in at:
        shape = shape.cut(Part.makeCylinder(s["hole"] / 2, high - low + 2, p + V(0, 0, low - 1)))
    return shape


body("base", drilled(Part.makeBox(b["length"], b["width"], b["thick"], V(-b["behind"], -half, -b["thick"])), -b["thick"], 0))
foot, wall, r = a["foot_t"], a["wall_t"], a["corner"]
arc = Part.Arc(V(wall, -half, foot + r), V(wall + r * (1 - 0.5 ** 0.5), -half, foot + r * (1 - 0.5 ** 0.5)), V(wall + r, -half, foot))
p = [V(wall + r, -half, foot), V(a["foot"], -half, foot), V(a["foot"], -half, 0), V(0, -half, 0), V(0, -half, a["height"]), V(wall, -half, a["height"]),
     V(wall, -half, foot + r)]
edges = [arc.toShape()] + [Part.makeLine(p[i], p[i + 1]) for i in range(len(p) - 1)]
body("angle", drilled(Part.Face(Part.Wire(edges)).extrude(V(0, b["width"], 0)), 0, foot))
grip = b["thick"] + foot
bolt = Part.makeCylinder(s["shank"] / 2, grip, V(0, 0, -b["thick"]))
bolt = bolt.fuse([Part.makeCylinder(s["head"] / 2, s["head_t"], V(0, 0, foot)), Part.makeCylinder(s["head"] / 2, s["nut_t"], V(0, 0, -b["thick"] - s["nut_t"]))])
first = body("bolt", bolt)
first.Placement = App.Placement(at[0], App.Rotation())
other = doc.addObject("App::Link", "second")
other.LinkedObject = first
other.LinkTransform = False
other.Placement = App.Placement(at[1], App.Rotation(V(0, 0, 1), 180))
whole.addObject(other)
doc.recompute()
folder = os.environ["DEMO_FOLDER"]
doc.saveAs(os.path.join(folder, "joint.FCStd"))
Import.export([whole], os.path.join(folder, "joint.step"))
print("DRAWN", [o.Name for o in whole.Group])
