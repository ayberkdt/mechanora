"""Run by FreeCAD (``FreeCADCmd d2_draw.py``, DEMO_FOLDER names the folder): draws the half wing of D2, a skin over the
whole chord with a closed box under it, sizes in a spreadsheet, and saves ``wing.FCStd``. x with the wind, y along the
span, z up; the upper side of the skin is z = 0."""
import json
import os

import FreeCAD as App

D = json.loads(os.environ["DEMO_SIZES"])
doc = App.newDocument("wing")
sheet = doc.addObject("Spreadsheet::Sheet", "Sizes")
for i, (name, value) in enumerate(D.items(), 1):
    sheet.set(f"A{i}", name)
    sheet.set(f"B{i}", f"={value} mm")
    sheet.setAlias(f"B{i}", name)
doc.recompute()
S = "<<Sizes>>."


def wall(name, length, height, x, z):
    o = doc.addObject("Part::Box", name)
    for k, v in (("Length", length), ("Width", S + "span"), ("Height", height), ("Placement.Base.x", x), ("Placement.Base.z", z)):
        o.setExpression(k, v)
    return o


between = f"{S}height - {S}upper - {S}lower"
walls = [wall("Upper", S + "chord", S + "upper", "0 mm", f"-{S}upper"),
         wall("Lower", f"{S}rear - {S}front", S + "lower", S + "front", f"-{S}height"),
         wall("Front", S + "spar", between, S + "front", f"-{S}height + {S}lower"),
         wall("Rear", S + "spar", between, f"{S}rear - {S}spar", f"-{S}height + {S}lower")]
whole = doc.addObject("Part::MultiFuse", "Wing")
whole.Shapes = walls
whole.Refine = True
doc.recompute()
doc.saveAs(os.path.join(os.environ["DEMO_FOLDER"], "wing.FCStd"))
print("DRAWN", whole.Shape.Volume, len(whole.Shape.Faces), len(whole.Shape.Solids), whole.Shape.isValid())
