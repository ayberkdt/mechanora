# Exchange of CAD files

Records: [GP_G2_files](../foundations/prereg/GP_G2_files.md). Code: `cad.files`, `cad.triangle_files`, `cad.findings`, `cad.step_text`, `cad.step_measures`. Files of FreeCAD are in [05](05_FREECAD_INTEGRATION.md).

## Before and now

The first line was measured at `742cc92a`, before this programme ([audit](02_CAPABILITY_AUDIT.md)).

| | STEP | IGES | BREP | STL | OBJ | PLY | 3MF | FCStd |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| read, before | solids, faces by number, unit | solids (never tested) | solids | triangles | no | no | no | no |
| read, now | solids, open surfaces, tree, places, names, colours, materials, units | solids, sheets, unit | all shapes | triangles, solids of a file | groups | text and binary | objects, places, units | see 05 |
| written, before | flat facets | no | no | triangles | triangles | triangles | no | no |
| written, now | exact, AP203, AP214 or AP242, with the tree | exact faces | exact | triangles | triangles | triangles | parts with places | see 05 |

No format is supported completely. AP242 has tolerances, notes, kinematics, triangles with their own meaning and tests of its own; they are counted and named in the answer (`assembly.source.left_out`), not read.

## A file from elsewhere

```python
from toporlogy.cad.files import read_cad
from toporlogy.cad.findings import examine

a = read_cad("motor.step", limit=120.0)        # in a process of its own, ended after 120 s
print(a.source.program, a.source.schema, a.source.unit, *a.source.left_out)
for part in a.parts.values():
    for f in examine(part): print(f)           # error, warning or note, place, size, what it means for a mesh
```

* Lengths arrive in millimetres, whatever the file says; `a.source.unit` tells what it said.
* A damaged file is refused with a sentence. The kernel itself crashes or hangs on some: of 120 files damaged at random 11 took the calling program with them before, none does with `limit`.
* Nothing is repaired on the way in. [07](07_GEOMETRIC_HEALING.md) is asked for by name.

## A second reading without the kernel

`step_measures.text_measures` computes areas, volumes, centres and inertias from the numbers in the text of a STEP file: planes, cylinders, cones, spheres, tori, extruded and turned curves and B-spline surfaces between their edges. It shares no line with OpenCASCADE. This is the only check here that would see a mistake of the kernel. On 131 foreign parts the two agree to 5e-14 (median) and 1.2e-6 (largest).

## 171 files of others

Drawn by lot from every category of the FreeCAD library (CC-BY 3.0, no part is copied here). The table with a line for each file is `corpus.json`; the caller never crashed.

| | Files |
|:---|---:|
| read, sound and meshed | 118 |
| read and sound, the mesh was refused (a small curved face lost its area at the size that was tried) | 27 |
| read, with faults that a mesh would inherit: solids that overlap, open or crossing faces | 20 |
| stopped after four minutes | 6 |

## What it does not do

Six files needed more than four minutes, nearly all of it in the search for faces that cross each other. Native formats of other programs (SLDPRT, CATPart, prt) are not read, and will not be: there is no open description of them.
