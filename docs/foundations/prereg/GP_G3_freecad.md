# GP_G3: FreeCAD without its window: documents, parameters, exchange, and a look before opening

Geometry programme, tasks G3.1, G3.2, G3.5 and G3.6, and check RT2 of GP_G2. Branch `geometry/program`. Code: `toporlogy.cad` (`freecad`, `_freecad_worker`, `fcstd`, `parameters`). Faces that are found again (G3.3) and the workbench (G3.4) have records of their own.

## Need

The library cannot use a parametric CAD model. A document of FreeCAD can bring code with it.

## Method

ADR-008. The library starts `FreeCADCmd` with a small script of ours, sends one request as JSON and gets one answer; shapes travel as BREP files. Before that, `fcstd.py` reads the archive as data and refuses scripted objects and links to other files unless the caller allows them. FreeCAD works on a copy, in a folder of its own, with empty user settings. Every question starts a new process, so no state is left over from the one before.

A design (`FreeCadDesign`, and `TemplateDesign` for parts that a Python function draws) is asked for the shape that belongs to a set of values. A shape that cannot be made is an answer with its reasons: what FreeCAD says of each object that failed, an empty body, a part in pieces, an error of `findings.py`, a condition of the user.

## Sources

FreeCAD's source code, tag 1.1.4: `App/PropertyPythonObject.cpp` (when a document imports modules), `App/Application.cpp` (options, `FREECAD_USER_HOME`), and the answers of the program itself. Its wiki was not used.

## Known before this commit

Thirteen documents were drawn by FreeCAD with `tests/toporlogy/_freecad_docs.py`, and the adapter was tried on all of them: parameters, trees, volumes to the digits that were printed, refusal of the scripted and of the linked document, 0.3 s for each question. One design was changed (volume right to 1e-13), two failures were tried (a hole larger than the plate, a thickness of zero), and a STEP file went into FreeCAD and back. Not yet run: everything below as a test.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| RT2 | (GP_G2) STEP and BREP files that we wrote, read by FreeCAD (OpenCASCADE 7.6.3): solids, faces, volume, area, centre; the machine: parts, places | 1e-9, 1e-6 on splines and extruded curves; places 1e-9 mm | another build of the kernel; its integration is right to 1e-6 on free surfaces |
| FC1 | the program: version, kernel and workbenches; a path without it, a program that is something else, version 0.21 | named errors | the user must know what is wrong |
| FC2 | eleven documents: volume, area, centre and inertia of every part by FreeCAD, by us and by closed forms | 1e-9 | two versions of one kernel, and formulas |
| FC3 | the tree of two documents with groups, links, a row of links, an assembly: names, uses, places against the numbers of the drawing | 1e-9 mm | the numbers of the drawing |
| FC4 | a scripted object and a link to another file: refused with the reason, and FreeCAD is not started; allowed: the linked box arrives | | code of others |
| FC5 | a document that takes for ever (a pattern of 20 000 copies), limit 6 s | ended after 6 to 12 s, no process left | the limit plus the start of the program |
| FC6 | the original: digest before and after every call of this file; writing over it | equal; refused | a drawing is never lost |
| FC7 | an addon in the user's folder that leaves a file when it is loaded | no file; with `addons=True` a file | that the check can see it |
| FP1 | parameters of ten documents: names, values, units, what depends on what | as drawn | we drew them |
| FP2 | eight documents with four random sets of values each: volume against the closed form of the values | 1e-9 | closed forms of the values |
| FP3 | seven planted failures: fillet too large, thickness 0, hole larger than the plate, a plate cut in two, a division by zero, a negative radius, a condition of the user | each `ok = False` with a reason; the history names the last sound design | a design that cannot be made is a result |
| FP4 | bounds, units (inch, radians), values that are driven, unknown names, broken numbers of ribs | converted to 1e-12, named errors | a factor |
| FP5 | the same values again: the same fingerprint; others: another; a history read from its file | equal | the same input |
| FX1 | an assembly with cells and a report written for FreeCAD and opened again: tree, places, measures, cells, text; an existing file | 1e-9; refused | both ways of the same numbers |
| FT1 | a design drawn by a Python function: values, driven values, a function that fails, a part in two pieces | as FP3 | the same interface |
| FS1 | the look into eleven documents against what FreeCAD says: objects, types, expressions, dimensions, stored shapes | equal, volumes 1e-9 | two readers of one file |
| FS2 | a bomb, a member that points outside, declared entities, no archive, no document in it | refused | a file from outside may be made to do harm |
| FS3 | foreign documents of the FreeCAD library, at least 100, without FreeCAD: objects, scripts, links, shapes | reported; no crash | not ours |

(The reasons of RT2, FC1, FC3, FC5, FC6, FP1, FP2, FP3, FP4, FP5, FX1, FS1, FS2 were written on 29 December 2026, after the first run; no limit was changed.)

## Falsifiers

A value that is set and does not reach the shape. A document that starts a program. A failed recompute that is taken for the old shape.

## What the tests can show

That the adapter works with FreeCAD 1.1.4 as it was built here (OpenCASCADE 7.6.3, Python 3.12), without FEM, BIM and CAM. Not that documents with scripted objects of addons work; those need the addons.

## Result

**First run (`docs/olcumler/GP_G3_ilk_kosu.txt`): 26 passed, 1 failed.** FP3: a division by zero in an expression gives an infinite number, which FreeCAD keeps without a word; the reader of parameters refused the document with a wrong message. Now the design is returned as failed with the reason, and the last sound one is named. All other lines within their limits: volumes, areas, centres and inertias of eleven documents by FreeCAD, by us and by closed forms to 1e-9; eight documents with four random sets of values each to 1e-9; the digest of the original never changed.

FE10 (features of parts drawn by FreeCAD, in the record GP_G4_features) and AD5 (names against the drawing, GP_G3_identity) were added later as evidence by another program.

**FS3, 120 foreign documents without FreeCAD** (`docs/geometry_program/corpus.json`): all were opened; 6867 objects; 46 documents hold scripted objects, which are named and not run; none links to another file; 2373 stored shapes with 6296 solids, 0 could not be read. 3 documents were stopped after 120 s while their shapes were measured. One document held a line of numbers with a hundred digits, on which the kernel's reader never ended; such numbers are shortened now.

**What it does not do.** Only FreeCAD 1.1.4 was tried (built here with OpenCASCADE 7.6.3, without FEM, BIM and CAM); the release 26.3 was not. Scripted objects of addons work only with those addons.
