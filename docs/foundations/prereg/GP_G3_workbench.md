# GP_G3c: a workbench in FreeCAD, and studies that travel both ways

Geometry programme, tasks G3.4 and G3.5. Branch `geometry/program`. Code: `freecad/Mechanora` (the addon), `toporlogy.execution.surface_results` (what it starts and what it reads), `toporlogy.cad.freecad_studies` (its studies read without FreeCAD).

## Need

A part is drawn in FreeCAD, and a study needs its faces: what holds, what loads, where cells are small. To name faces by number in a file is no work for a person. The study belongs beside the drawing, the solver does not belong inside FreeCAD's process, and a study that somebody sends has to be readable without starting anything.

## Method

* The addon keeps a study as objects of the document (part, material, supports, loads, contacts, named faces, mesh sizes) with links to faces. It writes an analysis file and the shapes, and starts `python -m toporlogy.execution.surface_results` as a process of its own (QProcess), with the environment of FreeCAD's own Python taken away. Lines of the solver are shown as they come; *Stop* asks the process to end and kills it after two seconds.
* Results are drawn on the outer triangles of the mesh with the colour of the von Mises stress, moved by the displacement, with a scale. A result knows the digest of the study and of the shape; when either changes it says "out of date" in its name and in the picture.
* `freecad_studies` reads the same objects from the archive, finds the faces on the stored shapes, and makes the same analysis file. Objects of FreeCAD's FEM workbench are listed and not translated.

## Sources

The documentation of FreeCAD's scripted objects, view providers and addon layout as far as it stands in its source code (1.1.4, read here), and Coin's class names as they answer in its Python binding.

## Known before this commit

The addon was driven on a virtual screen three times with the script below while it was written. A plate of 100 × 20 × 10 mm with a hole was drawn, studied, solved (15 s; the longest time the window did not answer was 0.2 s), shown, changed and stopped (0.07 s). Mistakes that this showed and that were mended: the state of an incomplete study was lost with the undone transaction; units in a list instead of names; touching faces of two bodies were taken for one. The pictures were looked at: bending stress with its neutral layer, a hole that disturbs it, a first mode and a buckling shape of a cantilever, two blocks under even pressure, which showed noise in the ninth digit in full colour (now one colour). The analysis file read back from the saved document was equal to the one written inside FreeCAD. No number has been compared with another solution.

## Checks

The script `tests/toporlogy/_workbench_drive.py` runs in a real FreeCAD with its window on a virtual screen (Xvfb) and uses the commands of the workbench; the tests judge what it wrote.

| ID | Check | Limit | Reason |
|---|---|---|---|
| WB1 | the workbench is there with twelve commands; a new study takes the selected part, a material and a size; an incomplete one says what is missing; a new force points along the inner normal | as described | the user must know what to do next |
| WB2 | the study solved: deflection of the plate against the same analysis made by hand with our own functions on the mesh of the same file / against a beam with shear and the hole left out | 1e-9 / 4 % | the same mesh program and sizes / the hole is 8 of 20 mm wide where the moment is small |
| WB3 | what the window holds: points, displacements times the scale, largest stress and its place against `results.json` and the mesh | all points; 1e-3 of the displacement; 1e-6 | single precision in the scene |
| WB4 | the window answers while the solver runs; stopping | longest gap 0.5 s; process gone within 5 s, state says so, earlier results kept | a window that hangs for half a second is felt as dead |
| WB5 | a changed load makes the result old | said in the name | never a stale number without a word |
| WB6 | Poisson's ratio 0.6; a Python that does not exist | a sentence with the place or the remedy | the user must know what to do next |
| WB7 | two blocks that touch, pressed by 50 MPa: shortening, contact pressure | p L/E and p to 1e-3 | a uniform state |
| WB8 | the saved document read without FreeCAD: the same analysis file; a face that is gone, a missing support, an object `Fem::FemAnalysis` planted in the archive, a scripted object of somebody else | equal to 1e-12; a reason; listed, not translated; refused by the adapter as before | the same data read by two programs; what is not understood is said |
| WB9 | the drawing changed by the adapter (`Bar.Length` 100 → 130 mm) and the study read again: which faces hold and load, the deflection | the faces at x = 0 and x = 130; the ratio of a beam to 2 % | the names of FreeCAD must carry the study through a change |
| WB10 | the same study by CalculiX | deflection 1e-6 | the same cells and points in another solver |

## Falsifiers

A result that is shown without a word after the study has changed. A load that lands on another face after a change of the drawing.

## What the tests can show

That the path works in FreeCAD 1.1.4 as it was built here, on Linux with Qt 5 and a software renderer. Not the packaged FreeCAD, not Windows or macOS, not a graphics card, and not how it feels to a user.

## Result

**First run (`docs/olcumler/GP_G3c_ilk_kosu.txt`): 4 passed, 5 failed.**

* WB3: my test compared small components one by one; the coordinates of the scene are in single precision (6e-6 mm at 100 mm). Compared as vectors, as the line says, the difference is below 1e-3 of the displacement.
* WB7: the test looked for the contact in the wrong place of `results.json`. The numbers are within 1e-9 of p L/E and of 50 MPa.
* **WB8 and WB9, two real mistakes.** The adapter did not find the part of a document with a study, because the study points at it and the result hides it; objects of studies are now left out of the question which shapes are results. And FreeCAD without the addon saved the document *without the study*, because it could not find the class of its objects; the worker now holds a class of that name that keeps what it is given.
* **WB10 missed**: 1.8e-6 against 1e-6. CalculiX integrates every cell with four points, we take more in the curved cells at the hole. With its points the difference is 2.5e-8. The test asks both now: 1e-6 with its points, 1e-5 against the number in the window.

**After that all nine tests passed.** Deflection −0.20219 mm; the same analysis by hand gives the same digits; the beam with the hole left out −0.20156 mm. The window answered all the time (longest gap 0.11 to 0.20 s in 13 to 15 s of solving); a stopped solver was gone after 0.09 s. After the change of `Bar.Length` to 130 mm by FreeCAD without a window the supports and loads were on the right faces, and the deflection grew by 2.232 (beam 2.190).

**The pictures were looked at**: the bending stress is highest at the clamped end on both faces and zero in the middle layer, the hole disturbs it on its two sides, the mode and the buckling shape are those of a cantilever, the two blocks are of one colour; a result that is out of date says so in the picture.

**What it does not do.** One material for the whole part; no temperatures, no nonlinear materials, no refinement by a goal (the analysis file can do these, the workbench does not offer them). Contact between bodies needs a compound of solids. Loads of FreeCAD's FEM workbench are listed and not translated; FEM was not part of the FreeCAD that was built here, so its objects were planted by hand. Nobody but its author has used the workbench.
