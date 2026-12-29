"""Run by FreeCAD (``FreeCADCmd d5_draw.py``, DEMO_FOLDER names the folder): draws the sandwich of D5 as an assembly of
three plates whose sizes stand in a spreadsheet, and saves ``sandwich.FCStd``."""
import json
import os

import FreeCAD as App

D = json.loads(os.environ["DEMO_SIZES"])
doc = App.newDocument("sandwich")
sheet = doc.addObject("Spreadsheet::Sheet", "Sizes")
for i, (name, value) in enumerate(D.items(), 1):
    sheet.set(f"A{i}", name)
    sheet.set(f"B{i}", f"={value} mm")
    sheet.setAlias(f"B{i}", name)
doc.recompute()
whole = doc.addObject("App::Part", "sandwich")
S = "<<Sizes>>."
for name, thick, start in (("front", S + "front", "0 mm"), ("core", S + "core", S + "front"), ("back", S + "back", f"{S}front + {S}core")):
    o = doc.addObject("Part::Box", name)
    for k, v in (("Length", S + "span"), ("Width", S + "width"), ("Height", thick), ("Placement.Base.z", start)):
        o.setExpression(k, v)
    whole.addObject(o)
doc.recompute()
doc.saveAs(os.path.join(os.environ["DEMO_FOLDER"], "sandwich.FCStd"))
print("DRAWN", [o.Shape.Volume for o in whole.Group])
