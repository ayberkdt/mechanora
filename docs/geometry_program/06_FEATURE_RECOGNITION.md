# What a shape is made of

Record: [GP_G4_features](../foundations/prereg/GP_G4_features.md). Code: `cad.sheets`, `cad.features`, `cad.walls`, `cad.patterns`, `cad.suggestions`.

```python
from toporlogy.cad.features import find_features
from toporlogy.cad.suggestions import suggestions_for

found = find_features(part)
for f in found.items: print(f)         # "through hole: diameter 8, depth 6; faces 6"
for s in suggestions_for(found): print(s)    # "4 holes of 9 mm on a circle: M8 screws, medium"
```

| Kind | What is measured |
|:---|:---|
| through, blind, countersunk, counterbored, stepped and tapered holes, dimples | diameter, depth, direction, place, sink and bore |
| slots, pockets, windows, grooves, notches, recesses | width, length, depth, corner radius, area |
| bosses, ribs, flanges, shafts, discs, columns, ring grooves, hollow sections, cavities | sizes and what they stand on |
| fillets, rounds, chamfers | radius or legs, length, between which faces |
| walls (`cad.walls`) | thickness exact between planes, cylinders, cones and spheres; its range and thin places by rays elsewhere |
| patterns (`cad.patterns`) | circles, rows and grids of equal features with pitch and direction |

**Rules, not learning.** Faces of one surface are joined to sheets, roundings are stepped over, and the angles between sheets decide. Every feature has a `confidence`, the distance from the limits of its word (a boss is not higher than 1.5 times its width), and `why`. It says nothing of how often a name is right.

**How good it is.** In 200 random plates, 100 random turned parts and 105 thin sections with 3010 planted features none was missed and none invented, sizes to 1e-14 of the part. That is what rules can do on parts that keep to the rules. On 100 parts of the FreeCAD library 40 of 1114 features were drawn by lot and judged by eye: 31 right, 5 with a wrong name, 4 that cannot be seen in the pictures.

**Suggestions are data.** That a hole looks like one for an M8 screw is a sentence with its reason. No suggestion becomes a bolt, a load or a contact by itself.

**What it does not do.** Holes that are open along their side, threads, gears, freeform pockets. Faces in no feature are listed (`found.rest`); on the foreign parts they were 47 % of all.
