# ADR-008: FreeCAD is a program beside the library, not a part of it

29 December 2026 · accepted

## Question

FreeCAD brings its own Python, its own Qt and its own OpenCASCADE. Loading it into the process of the library ties three version numbers together. How do the two talk?

## Decision

* **The adapter starts a process.** `toporlogy.cad.freecad` looks for `FreeCADCmd` (or the path that is given), starts it with a script of its own, sends one request as JSON and gets one answer as JSON; geometry travels as BREP or STEP files. A time limit ends the process.
* **Before FreeCAD opens a foreign document, we look into it.** An `.FCStd` file is a ZIP archive; `toporlogy.cad.fcstd` reads it without FreeCAD and lists objects, expressions, links to other files and everything that would run code. A document with scripted objects is opened only when the caller says so (`allow_code=True`).
* **The original is never written.** The worker opens a copy; results are saved under a new name; the digest of the original is compared at the end.
* **The addon** (`freecad/Mechanora`) is a workbench of its own folder with its own `package.xml`. It holds study data as document objects and starts `python -m toporlogy …` in a Python that the user names. It does not import the library.

## Versions

| Version | |
|:---|:---|
| 1.1.4 | built from its source on the machine of this programme (OpenCASCADE 7.6.3, Qt 5, Python 3.12); every test of the adapter and the addon runs with it |
| 26.3 | the newest release (3 December 2026); supported when the record of G3 says that its tests ran |
| 1.0 and older | refused with a sentence: names of elements that survive a change came with 1.0, variable sets and the assembly workbench's joints are only stable since 1.1 |

The packaged program could not be downloaded (its release pages are not reachable from this machine), so what was tested is a build of ours with some workbenches left out (FEM, BIM, CAM, TechDraw).

## Rejected

`import FreeCAD` inside the library (three versions tied together, a crash takes the caller with it, every user needs FreeCAD's Python); a server that stays alive (state that nobody sees; starting takes about a second).
