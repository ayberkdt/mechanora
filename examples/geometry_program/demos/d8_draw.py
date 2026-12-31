"""Run by FreeCAD (``FreeCADCmd d8_draw.py``, DEMO_FOLDER names the folder): draws the spring clip of D8, a leaf on a pad
with two holes and a round corner between them, sizes in a spreadsheet, and saves ``clip.FCStd``."""
import json
import os

import FreeCAD as App

D = json.loads(os.environ["DEMO_SIZES"])
V = App.Vector
doc = App.newDocument("clip")
sheet = doc.addObject("Spreadsheet::Sheet", "Sizes")
for i, (name, value) in enumerate(D.items(), 1):
    sheet.set(f"A{i}", name)
    sheet.set(f"B{i}", f"={value} mm")
    sheet.setAlias(f"B{i}", name)
doc.recompute()
S = "<<Sizes>>."


def thing(kind, name, **cells):
    o = doc.addObject("Part::" + kind, name)
    for k, v in cells.items():
        o.setExpression("Placement.Base." + k if k in ("x", "y", "z") else k, v)
    return o


pad = thing("Box", "Pad", Length=S + "pad", Width=S + "seat", Height=f"{S}under + {S}thick", x=f"-{S}pad", y=f"-{S}seat / 2", z=f"-{S}under")
leaf = thing("Box", "Leaf", Length=S + "length", Width=S + "width", Height=S + "thick", y=f"-{S}width / 2")
block = thing("Box", "Block", Length=S + "corner", Width=S + "width", Height=S + "corner", y=f"-{S}width / 2", z=f"-{S}corner")
rod = thing("Cylinder", "Rod", Radius=S + "corner", Height=f"{S}width + 2 mm", x=S + "corner", y=f"{S}width / 2 + 1 mm", z=f"-{S}corner")
rod.Placement.Rotation = App.Rotation(V(1, 0, 0), 90)
corner = doc.addObject("Part::Cut", "Corner")
corner.Base, corner.Tool = block, rod
whole = doc.addObject("Part::MultiFuse", "Solid")
whole.Shapes = [pad, leaf, corner]
whole.Refine = True
holes = []
for sign in ("", "-"):
    holes.append(thing("Cylinder", f"Hole{len(holes)}", Radius=S + "hole / 2", Height=f"{S}under + {S}thick + 2 mm", x=f"-{S}pad / 2",
                       y=f"{sign}{S}pitch / 2", z=f"-{S}under - 1 mm"))
both = doc.addObject("Part::MultiFuse", "Holes")
both.Shapes = holes
clip = doc.addObject("Part::Cut", "Clip")
clip.Base, clip.Tool = whole, both
clip.Refine = True
doc.recompute()
doc.saveAs(os.path.join(os.environ["DEMO_FOLDER"], "clip.FCStd"))
print("DRAWN", clip.Shape.Volume, len(clip.Shape.Faces), len(clip.Shape.Solids), clip.Shape.isValid())
