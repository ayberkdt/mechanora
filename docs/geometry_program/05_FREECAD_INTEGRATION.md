# FreeCAD

Records: [GP_G3_freecad](../foundations/prereg/GP_G3_freecad.md), [GP_G3_identity](../foundations/prereg/GP_G3_identity.md), [GP_G3_workbench](../foundations/prereg/GP_G3_workbench.md). Decision: [ADR-008](adr/ADR-008_freecad.md). Mechanora works without FreeCAD; everything here is an addition.

## Four ways

| | Code | FreeCAD needed? |
|:---|:---|:---|
| Look into a document: objects, dimensions, expressions, stored shapes, what would run code | `cad.fcstd.look_into`, `stored_shapes` | no |
| Read the studies in a document | `cad.freecad_studies.freecad_studies` | no |
| Open, recompute with other values, measure, export, save a copy | `cad.freecad` (`open_freecad`, `FreeCadDesign`, `write_freecad`) | `FreeCADCmd`, no window |
| Set up and solve a study at the drawing | the addon [`freecad/Mechanora`](../../freecad/Mechanora/README.md) | with its window |

```python
from toporlogy.cad.freecad import FreeCadDesign

d = FreeCadDesign("bracket.FCStd", {"width": ("Sizes.width", 40, 90), "hole": ("Sizes.hole", 4, 12)})
made = d.make({"width": 72.0, "hole": 8.0}, save="bracket_72.FCStd")
made.ok, made.why                     # a design that cannot be made is an answer with its reason
made.part().volume, d.history         # the last sound design is kept
```

## Rules

* **The original is never written.** FreeCAD gets a copy; the digest of the original is compared before and after every call.
* **Nothing in a document runs unasked.** A scripted object or a link to another file refuses the document before FreeCAD starts, unless the caller says `allow_code=True`. Objects of our own workbench are the exception: they hold numbers and links, and their class is not loaded.
* FreeCAD runs as a process with a limit of time. When it does not answer it is ended, and the caller gets a sentence.
* A failed recompute is never the old shape. The reasons are read from every object of the document.

## Faces that keep their meaning

`Face7` means another face after a hole was added. FreeCAD's own names (since 1.0) survive most changes and are used where a document has them. `cad.identity` remembers a face by its kind, size, place and neighbours and finds it again in another version of the part, or says that there are several candidates or none. In 800 random changes of eight drawings none of 9800 faces was given to a wrong one; 95.6 % were found.

## The workbench

A study is a group of objects in the document. *Solve* writes an analysis file and the shape and starts Mechanora's own Python; the window goes on answering (longest gap 0.2 s in 15 s), *Stop* ends the solver within 0.1 s. The colours are von Mises stresses, the shape is moved by the displacements, a strip says what the colours mean. A result that no longer belongs to the study says so in the tree and in the picture. The study solved by CalculiX has the same deflection to 2.5e-8.

## What it does not do

* Only FreeCAD 1.1.4 was tried, built here with OpenCASCADE 7.6.3 and without FEM, BIM and CAM. The release 26.3 was not.
* Loads and supports of FreeCAD's FEM workbench are listed, not translated.
* One material, no temperatures and no nonlinear materials in the window; the analysis file can do more.
* Nobody but its author has used the workbench.
