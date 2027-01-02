# GP_G2: CAD files in and out, and what is wrong with them

Geometry programme, tasks G2.1 to G2.5. Branch `geometry/program`. Code: `toporlogy.cad` (`files`, `assembly`, `step_text`, `step_measures`, `triangle_files`, `findings`).

## Need

The present reader gives numbered bodies in millimetres. Names, levels, repeated parts, colours and materials of an assembly are lost; an open surface is refused without its reason; nothing says what of a file did not arrive; no file from elsewhere was ever tried.

## Method

* **Reading.** The kernel's document reader for STEP and IGES, its own format BREP. A part that stands in ten places is one `CadPart` and ten leaves of a tree with places. `CadSource.left_out` names by kind and number what was not taken over.
* **Reading the text a second time, without the kernel** (`step_text.py`): types, units, products, uses with places, the program that wrote it. `step_measures.py` calculates area, volume, centre and second moments of all solids on planes, cylinders, cones, balls and rings from the formulas in the file, by Green's theorem along the borders. Nothing of it shares a line with the kernel.
* **Writing.** The kernel's writers for AP203, AP214, AP242, IGES (solids) and BREP. Triangles: STL, PLY, OBJ, 3MF.
* **Findings** (`findings.py`): fourteen kinds of faults with level, place and size. Nothing is repaired.

## Sources

ISO 10303-21 for the text, the core specification of 3MF, PLY, STL: from memory and from files, **not read**. Class documentation of OpenCASCADE.

## Known before this commit

Seven files of known content were read by hand (volumes, names, levels, places right). The measures from the text were compared with the closed forms on twelve parts (1e-16 to 2e-13). The thirteen planted faults and the fourteen sound parts of `_cad_samples.py` were tried while the findings were written; all were found and no sound part had a finding. A crash was met and removed: the kernel's binding dereferences an empty attribute when a part has no material. Not yet run: writing and reading again, IGES, colours, materials and names of faces, files with content that is left out, broken files, triangle files, gmsh and FreeCAD on our files, the parts of the library.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| FR1 | a plate written in mm, inch, cm, m and as AP203, AP214, AP242: volume, box, unit and schema as read | 1e-9 of the volume, 1e-9 mm | numbers in a file have about 15 digits |
| FR2 | a machine of joints of plates and a pin: tree, names, uses, places, colours, materials with density, names and colours of faces | as planted; places 1e-12 | names and numbers are copied; a place is a product of a few turns |
| FR3 | names, uses, places and numbers of faces and solids by the text against those by the kernel | equal; places 1e-9 | two ways that share nothing |
| FR4 | area, volume, centre and second moments from the text against closed forms, twelve parts | 1e-10 | closed forms; an integral of smooth functions |
| FR5 | what is left out: tolerances, notes, a kinematic pair, an unknown entity, a second unit, a face that the kernel cannot build | each named, with its number and level | what is not said cannot be known by the user |
| FR6 | a volume that the file declares about itself | read in mm³ | checks of the writing program travel with a file |
| FR7 | no STEP file, an empty one, one cut in the middle, an unknown suffix, a string without an end, a missing file | named errors | a wrong file is an answer and no crash |
| FW1 | write and read again, 14 parts: numbers of entities, kinds of faces, area, volume, centre; STEP and BREP / IGES | equal, 1e-9 / solids and faces equal, 1e-6 | IGES holds single faces and is put together again by the kernel |
| FW2 | the machine of FR2 written by us and read again | as FR2 | the same reader |
| FT1 | STL, PLY (text, both binary orders), OBJ, 3MF: points and triangles | PLY binary and 3MF bit for bit, others 1e-6 | single precision in STL |
| FT2 | 3MF: units, components with places, a mirrored one; OBJ: polygons, groups, negative numbers | volumes 1e-12 | a sum of exact numbers |
| FT3 | an archive that unpacks to more than is allowed, declared entities, an index that does not exist, an object that contains itself | named errors | files from elsewhere |
| FD1 | thirteen planted faults: found with code and level; place and size where they are known | place 0.01 mm + the size of the fault; size 1 % | the faults were put there; the place of a fault is as sharp as the fault is small |
| FD2 | no error and no warning on the fourteen sound parts, also after a rigid motion | none | an alarm on sound parts makes all alarms worthless |
| FD3 | triangles: an opening, a triangle twice, one turned round, three at an edge, one without area; a sound surface | each found; nothing | counted by hand |
| RT1 | our STEP and BREP of the 14 parts and the machine read by gmsh: volume and centre of each body, area of each face | 1e-9, and 1e-6 on splines and extruded curves | the integration of the kernel behind gmsh is wrong there (GP_G1) |
| RT2 | the same by FreeCAD (OpenCASCADE 7.6.3): solids, volume, area, centre, second moments; names and places of the machine | 1e-9, 1e-6 on splines and extruded curves | another build of the kernel; its integration is right to 1e-6 on free surfaces |
| RT3 | the same by the text | 1e-9 | formulas on both sides |
| RC1 | 171 files of the FreeCAD library (the sample of GP_G0), each in a process of its own: read, examined, measured, compared with the text | no crash of the caller; the share of each outcome is reported; where both measure, 1e-6 | the files are not ours; how good they are is the result and not a limit |

(The reasons of FR2, FR4, FR5, FR7, FW2, FT2, FD1, FD2, FD3, RT2, RT3 were written on 29 December 2026, after the first run; no limit was changed.)

## Falsifiers

A volume from the text that differs from the kernel's on a sound part. A face in the text that did not arrive and is not reported. A sound part of the library with an error, on looking at it.

## What the tests can show

RT1 and RT2 use the same kernel as the writer (gmsh the same version, FreeCAD an older one). They show that our files are complete and that other programs open them; they do not show that the kernel is right. FR4 and RT3 do, for the analytic surfaces.

## Result

**First run (`docs/olcumler/GP_G2_ilk_kosu.txt`): 103 passed, 3 failed.**

* **FR2 missed**: the places of an assembly come back to 3.9e-12 mm at 103 mm, the limit was 1e-12 mm. The kernel writes directions with 12 to 13 digits. The test stays an expected failure; names, tree, colours and materials are as planted.
* **RT1 missed for one of fourteen parts**: gmsh gives a ball made of rational splines 4.4e-4 less volume than it has. The kernel's plain integration does the same to the shape that we wrote (GP_G1); our own integration and the text agree with the closed form to 1e-13. An expected failure.
* FD1: a wrong expectation of the test (the size of a cavity that comes out), mended.

**Changed after the first run**, with the reason: a document that names entities it does not hold is refused as damaged (FR5 expected it to be read); FR8 and FR9 were added for numbers with a hundred digits, which stop the kernel's reader for ever, and for cut files; FD2 has a limit of patience for faces that look like threads. A fuzz of 120 damaged files hung the reader four times and killed the process seven times before, and never after with `read_cad(..., limit=)`, which reads in a process of its own.

**RC1, 171 files of the FreeCAD library** (`docs/geometry_program/corpus.json`, `examples/geometry_program/foreign_parts.py`). The caller never crashed.

| Outcome | Files |
|---|---|
| read, sound, meshed with the right area of every face | 118 |
| read, but with faults that a mesh would inherit (solids that overlap, open or crossing faces) | 20 |
| read and sound, but the mesh was refused: a small curved face lost more than 5 % of its area at a size of a fifteenth of the part, or more than 200 000 cells | 27 |
| stopped after 240 s | 6 |

169 of 171 arrived completely; of the two others the message says how many solids came as open faces. The volume by the text, without a kernel, could be had for 131 files: median difference 4.6e-14, largest 1.2e-06. **2 files are above the limit of 1e-6**, two sizes of one cylinder written by SolidWorks 2010 whose edges do not lie on their surfaces more exactly than that. The meshes have the volume to 1.3e-03 (median) and 3.4e-02 (largest).

Before the present form two mistakes of ours were found by these files: the text measure of a housing was 8.8 % off, because its cavities are written with the opposite sense, and one file filled the memory.

**What it does not do.** Six files need more than four minutes, nearly all of it in the search for faces that cross each other. Tolerances, notes and drawings of AP242 are counted and named, not read.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cad_files.py::test_fr2_places_to_the_last_digit` | check corrected | `test_cad_files.py::test_fr2b_places_to_the_digits_that_the_file_has` |
| `test_cad_files.py::test_rt1_gmsh_measures_the_ball_of_splines` | finding | `test_cad_files.py::test_rt1b_gmsh_does_not_measure_a_ball_of_splines_well` |
<!-- /vv_kapanan -->
