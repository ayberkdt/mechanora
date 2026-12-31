"""Run by FreeCAD (``FreeCADCmd d4_draw.py``, DEMO_FOLDER names the folder): draws the stiffened panel of D4, a skin with
blades between two solid ends, all dimensions in a spreadsheet, and saves ``panel.FCStd``."""
import json
import os

import FreeCAD as App

D = json.loads(os.environ["DEMO_SIZES"])
V = App.Vector
doc = App.newDocument("panel")
sheet = doc.addObject("Spreadsheet::Sheet", "Sizes")
for i, (name, value) in enumerate(D.items(), 1):
    sheet.set(f"A{i}", name)
    sheet.set(f"B{i}", f"={value} mm")
    sheet.setAlias(f"B{i}", name)
doc.recompute()
S = "<<Sizes>>."


def box(name, length, width, height, x, y, z):
    o = doc.addObject("Part::Box", name)
    for k, v in (("Length", length), ("Width", width), ("Height", height)):
        o.setExpression(k, v)
    for k, v in (("x", x), ("y", y), ("z", z)):
        o.setExpression("Placement.Base." + k, v)
    return o


L, W, E, tall = S + "length", S + "width", S + "end", S + "tall"
parts = [box("Skin", f"{L}", f"{W}", S + "skin", "0 mm", f"-{W} / 2", "0 mm"),
         box("Low", E, W, tall, f"-{E}", f"-{W} / 2", f"-{S}below"),
         box("High", E, W, tall, L, f"-{W} / 2", f"-{S}below")]
for i in range(3):
    parts.append(box(f"Blade{i}", L, S + "blade", f"{S}height - {S}skin", "0 mm", f"({i} - 1) * {S}pitch - {S}blade / 2", S + "skin"))
whole = doc.addObject("Part::MultiFuse", "Panel")
whole.Shapes = parts
whole.Refine = True
doc.recompute()
doc.saveAs(os.path.join(os.environ["DEMO_FOLDER"], "panel.FCStd"))
print("DRAWN", whole.Shape.Volume, len(whole.Shape.Faces), len(whole.Shape.Solids), whole.Shape.isValid())
