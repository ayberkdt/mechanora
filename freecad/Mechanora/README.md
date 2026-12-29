# Mechanora for FreeCAD

Stress, vibration and buckling of a part that is drawn in FreeCAD, calculated by Mechanora in a process of its own.

**Needs** FreeCAD 1.1 (tried with 1.1.4 on Linux) and a Python of its own with `toporlogy[mesh]`. That Python is not FreeCAD's.

1. Copy or link this folder to `Mod/Mechanora` in FreeCAD's user folder (*Help, About FreeCAD* names it), or start `FreeCAD -M path/to/freecad/Mechanora`.
2. In *Tools, Edit parameters*, `BaseApp/Preferences/Mod/Mechanora`, set the text `Python` to that other Python, for example `/home/me/venv/bin/python`.
3. Draw a part, choose the workbench *Mechanora*.

| Command | Select first | What it does |
|---|---|---|
| New study | a part | a study with a material and a cell size |
| Support, Force, Pressure | faces | what holds and what loads; forces are totals, pressures positive against the face |
| Weight | | the weight of the whole part |
| Contact | a face of one body, then those of the other | for a compound of several solids; `Glued` holds them together |
| Named faces, Mesh size | faces | a name for the report; smaller cells |
| Check | | says what is missing |
| Solve, Stop | | starts the solver, ends it; its lines go to the state of the study and to its log |
| Results | | stresses, modes and buckling shapes on the part, or the part again |

Everything is a property of an object in the tree and can be changed there: the load case of a force, the direction of a support, the number of frequencies (`Modes`) and the case whose buckling is asked for (`Buckling`) of a study.

A result says *out of date* when the study or the shape has changed. The files of a calculation (`study.yaml`, the shape, `results.json`, `report.html`) are in the folder that the study names; `python -m toporlogy analyse study.yaml` repeats it without FreeCAD, and `toporlogy.cad.freecad_studies` reads the study from the saved document.

What it does not do: several materials, temperatures, nonlinear materials, loads of FreeCAD's own FEM workbench. A result is a statement about the model, not a proof that a part is safe.
