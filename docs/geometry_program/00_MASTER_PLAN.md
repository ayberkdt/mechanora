# Master plan

Written from `tasks.json` by `python tests/toporlogy/test_geometry_program.py --write`; the programme itself is [PROGRAM.md](PROGRAM.md). A test holds the names of code, tests, claims and records to what exists. The documents that gate G0 asks for are [01](01_ARCHITECTURE.md) (architecture), [02](02_CAPABILITY_AUDIT.md) (capabilities and debt), [04](04_CAD_INTEROPERABILITY.md) (exchange) and this page (plan).

Audited commit `742cc921`, 29 December 2026.

| | |
|:---|:---|
| machine | Linux, 2 cores, 8 GB, no GPU |
| python | 3.13 (NumPy 2.5; SciPy 1.17 beside the other programs and 1.18 without them; torch 2.16) and 3.11 (NumPy 1.26, SciPy 1.12, torch 2.2) |
| kernel | OpenCASCADE 8.0.1 through cadquery-ocp 8.0.1.2; the same version inside gmsh 5.0.0 |
| FreeCAD | 1.1.4, built here from its source with OpenCASCADE 7.6.3 (its packages cannot be reached from this machine) |
| other programs | CalculiX 2.21, NGSolve 6.2, scikit-fem 12, pyNastran 1.4.1, meshio 5.3.5 |

## Gates

| Gate | About | Tasks | Pass | Partial | Fail | State |
|:---|:---|---:|---:|---:|---:|:---|
| G0 | Audit and decisions | 2 | 2 | 0 | 0 | passed |
| G1 | Canonical geometry | 4 | 3 | 1 | 0 | passed with limits |
| G2 | CAD import and export | 5 | 4 | 1 | 0 | passed with limits |
| G3 | FreeCAD | 6 | 6 | 0 | 0 | passed |
| G4 | Features | 5 | 5 | 0 | 0 | passed |
| G5 | Repair and simplification | 3 | 3 | 0 | 0 | passed with limits |
| G6 | Structural idealization | 4 | 4 | 0 | 0 | passed with limits |
| G7 | Meshes | 5 | 4 | 1 | 0 | passed with limits |
| G8 | Assemblies | 3 | 3 | 0 | 0 | passed |
| G9 | Exchange of models | 4 | 4 | 0 | 0 | passed with limits |
| G10 | Reconstruction of CAD | 5 | 5 | 0 | 0 | passed with limits |
| G11 | Parametric and differentiable CAD | 3 | 3 | 0 | 0 | passed with limits |
| G12 | Uncertain geometry and manufacture | 3 | 3 | 0 | 0 | passed with limits |
| G13 | Results | 1 | 1 | 0 | 0 | passed |
| G14 | Digital thread | 2 | 2 | 0 | 0 | passed |
| G15 | Performance | 2 | 2 | 0 | 0 | passed with limits |
| G16 | Verification | 1 | 1 | 0 | 0 | passed |
| G17 | Demonstrators | 8 | 8 | 0 | 0 | passed with limits |
| R | Research | 6 | 6 | 0 | 0 | passed |

PASS: the criterion of the task is kept; a check of its records that was missed stands with the task. PARTIAL: works, and a criterion was missed or a part is not there. FAIL: tried and not reached.

Tasks whose needs are met: none.

**Regression.** 30 December 2026, Linux with two cores and 8 GB, the state that this page belongs to. **Fast tests** with every optional program (Python 3.13.18, NumPy 2.5.3, SciPy 1.17.1, torch 2.16, OpenCASCADE 8.0.1, gmsh 5.0.0, NGSolve 6.2.2608, CalculiX 2.21, FreeCAD 1.1.4): 10 520 in 460 files; 10 193 passed, 252 expected failures, 5 passed that are recorded as failures at rounding level, 70 skipped, none failed. Each file ran after the last change of a module that it can reach, but for the last one, which only opens a way where the code had stopped with an error before; the 118 files that solve systems of equations ran again after that too. **Slow tests**: 411; 352 passed, 56 expected failures, 2 skipped, none failed, and one was not run, because it needs more memory than this machine has (`test_f4_4b_third_solved_level_when_memory_allows[T4]`). Three had been stopped for memory or by the clock beside other runs and ran again alone. **The server's job `geometry`** in one process: 443 passed, 4 expected failures, 34 skipped (FreeCAD, which is not installed there). **The oldest supported versions** (Python 3.11.18, NumPy 1.26.4, SciPy 1.12.0, torch 2.2.2; no kernel, no gmsh, no NGSolve), the same fast tests: 9 652 passed, 244 expected failures, 3 passed that are recorded as failures at rounding level, 614 skipped, none failed. This run had first stopped at a test of the digital thread that rested on an order that changes with the version, at tests that were not skipped without gmsh, at one that imported the kernel, at a limit on two bounds of a life that rounding cannot keep, at an element whose check takes 6 GB without PARDISO, and at a fault of the library: a symmetric matrix was refused when an entry had cancelled to zero on one side only. All are repaired. **Not seen**: the server's own runs, Windows, macOS, CUDA.

## G0: Audit and decisions

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 2 | 2 | 0 | 0 | 0 | 0 | 0 | G1, G3, G7, G9 |

**Came to light on the way.** The library had a reader for CAD files that kept triangles and the exact shape only inside of the mesh program; names, units of parts and assemblies were lost. gmsh 5.0.0 names two different licences for itself.

### G0.1 Audit of geometry, CAD, meshes and exchange

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* nothing

**To do.** Read the code, run the reader on files of known content, classify every item of the programme, write the plan as data and let a test check it.

**Criterion.** Every item that the programme names for the audit has a class and evidence; every task has an acceptance criterion and its dependencies; the pages are made from the data and a test holds them to the code.

**Found.** 24 items and 72 tasks with classes, evidence, criteria and dependencies; the present reader was tried on ten files of known content and on 171 files that others have drawn. It reads 169 of them, and loses names, levels and repeated parts.

Records: [GP_G0_audit](../foundations/prereg/GP_G0_audit.md). Code: none. Tests: `test_geometry_program.py`. Claims: none.

### G0.2 Decisions: kernel, layers, optional packages, licences

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G0.1

**To do.** Decision records on the kernel, the place of exact geometry in the layers, process isolation, FreeCAD versions, licences.

**Criterion.** Each decision names what was rejected and why, and the licence of every package that is asked for.

**Found.** Four decisions: OpenCASCADE through its Python binding as an optional kernel, three new packages and nothing moved, only permissive and LGPL packages inside the process, FreeCAD as a program beside the library. gmsh 5.0.0 names two different licences for itself; the question that follows for distribution is the owner's.

Records: [GP_G0_audit](../foundations/prereg/GP_G0_audit.md). Code: none. Tests: none. Claims: none.

## G1: Canonical geometry

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 4 | 4 | 3 | 1 | 0 | 1 | 1 | G2, G3, G4, G10 |

**Came to light on the way.** The kernel's adaptive integration gives the area of an extruded ellipse with an error of 1.5e-3 and reports 1.7e-16; the library integrates over the faces itself and gives a bound. A circle that touches the outline of its face was counted as two borders and made one handle too many.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_gm5_common_volume_of_two_balls` in [GP_G1_geometry](../foundations/prereg/GP_G1_geometry.md), method fixed.

### G1.1 Exact kernel as an optional package

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G0.2

**To do.** toporlogy.cad.kernel: OpenCASCADE through its Python binding, loaded when it is needed, with version, abilities and one sentence when it is absent.

**Criterion.** The library imports and works without the package; calls that need it say how to get it; the kernel, torch and PARDISO run in one process in either order.

**Found.** The kernel is loaded by the first call that needs it; without it the library loads and works, and the call names the extra. Kernel, torch and PARDISO calculate in one process in three orders of loading. All names of the kernel stand in one module.

Records: [GP_G1_geometry](../foundations/prereg/GP_G1_geometry.md). Code: `cad/kernel.py:occ`, `cad/kernel.py:cad_kernel`, `cad/_occ.py`. Tests: `test_cad_geometry.py`. Claims: `measures_of_a_cad_part`.

### G1.2 Canonical topology: vertex, edge, wire, face, shell, solid

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G1.1

**To do.** toporlogy.cad.model: entities with their kinds, measures, names and relations both ways, apart from any triangles; placement by rigid motions.

**Criterion.** On at least ten parts: relations agree in both directions, V - E + F - (L - F) - 2 (S - G) = 0, every edge of a closed solid is used twice; measures do not change under rigid motions (1e-10).

**Found.** Fourteen parts: relations agree from both sides, handles by Euler and Poincaré are the known ones and those of the triangles, every edge is used once in each sense, and nothing changes under rigid motions beyond 1e-10. The first run found that the sense in which a face uses a wire was lost.

Records: [GP_G1_geometry](../foundations/prereg/GP_G1_geometry.md). Code: `cad/model.py:cad_part`, `cad/model.py:CadPart`, `cad/model.py:BrepFace`. Tests: `test_cad_geometry.py`. Claims: `measures_of_a_cad_part`.

### G1.3 Measures and queries on exact geometry

*Before* EXISTING_PARTIAL · *now* EXISTING_PARTIAL · *decision* PARTIAL · *needs* G1.2

**To do.** Queries on the kernel with the way they were found (closed form, kernel tolerance, triangles) and an error.

**Criterion.** Volume, area, centroid and inertia of closed forms to 1e-9; containment right for all of 1e5 points beyond the tolerance; projections, normals and curvatures against closed forms to 1e-9; separation of two bodies to 1e-9; every answer names its kind.

**Found.** Volume, area, centre and second moments to 1e-11, containment of 98 000 points, nearest points to 1e-9, curvatures to 1e-9. The kernel's own integration is wrong by up to 4e-3 on splines, on extruded curves and on cylinders with free edges, while it reports 1e-16; those faces are integrated by a method of our own, whose error is measured. Every volume and area comes with a bound that covers the true error.

**Missed or missing.**

* GM5: the volume that two balls have in common is 4.4e-9 off, the limit was 1e-9: the kernel puts the circle where they meet as a spline on both, right to 1e-7 mm. The bound that is reported covers it.

Records: [GP_G1_geometry](../foundations/prereg/GP_G1_geometry.md). Code: `cad/queries.py:inside_part`, `cad/queries.py:nearest_on`, `cad/queries.py:at_face`, `cad/queries.py:at_edge`, `cad/queries.py:between`, `cad/measures.py:face_integrals`, `cad/splines.py:SplineSurface`. Tests: `test_cad_geometry.py`. Claims: `measures_of_a_cad_part`.

### G1.4 From exact to approximate, with the error

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G1.3

**To do.** Triangles within a given distance and angle; the measured distance both ways; the B-rep as a Shape of toporlogy.geometry.

**Criterion.** Measured deviation never above the one that was asked for on ten parts; volume of the triangles within the bound that follows from it; the implicit shape agrees with the exact distance to the same bound.

**Found.** Triangles whose measured distance never exceeds the one that was asked for, on 14 parts and two settings; the kernel's own triangles were twice as far off as asked. Random places of the triangles confirm the reported distance; the part as a signed distance is right to it.

Records: [GP_G1_geometry](../foundations/prereg/GP_G1_geometry.md). Code: `cad/tessellation.py:triangles_of`, `cad/tessellation.py:as_shape`. Tests: `test_cad_geometry.py`. Claims: none.

## G2: CAD import and export

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 5 | 5 | 4 | 1 | 0 | 2 | 11 | G3, G5, G8, G16 |

**Came to light on the way.** A line of numbers with a hundred digits stops the kernel's reader for ever, and damaged files killed the process; files of others are read in a process of its own with a limit of time. Cavities that are written with the opposite sense made our own measure from the text 8.8 % wrong until foreign files showed it.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_fr2_places_to_the_last_digit` in [GP_G2_files](../foundations/prereg/GP_G2_files.md), check corrected; `test_rt1_gmsh_measures_the_ball_of_splines` in [GP_G2_files](../foundations/prereg/GP_G2_files.md), a limit that stays.

### G2.1 Reading STEP with assemblies, names, units and placements

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G1.2

**To do.** toporlogy.cad.files: STEP AP203, AP214, AP242 (geometry, assembly structure, names, colours, materials, units), BREP, IGES, STL, OBJ, PLY; a report of what the file holds and what is not taken over.

**Criterion.** Files of known content: parts, instances, levels, names, colours and placements come back exactly, lengths in any unit to 1e-12; content that is not taken over (tolerances, notes) is named.

**Found.** STEP (AP203, AP214, AP242), IGES and BREP are read with parts, uses, levels, names, colours, materials, units and places; what is left out is named with its number. 169 of 171 foreign files arrived completely.

**Missed or missing.**

* Places come back to 4e-12 mm, four times the limit that was written down
* Tolerances, notes and kinematics are named and not read
* A damaged file is refused as a whole

Records: [GP_G2_files](../foundations/prereg/GP_G2_files.md). Code: `cad/files.py:read_cad`, `cad/files.py:CadSource`, `cad/assembly.py:CadAssembly`, `cad/step_text.py:StepText`. Tests: `test_cad_files.py`. Claims: none.

### G2.2 Writing CAD and surface files

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.1

**To do.** Writers for the same formats, exact where the format can be exact.

**Criterion.** What is written and read again has the same topology and the same measures to 1e-9 (STEP, BREP), 1e-6 (IGES), and the triangles bit for bit or to single precision (STL, PLY, OBJ).

**Found.** STEP, IGES, BREP, STL, PLY, OBJ and 3MF are written. After the way back measures agree to 1e-9 (STEP, BREP) and 1e-6 (IGES), triangles bit for bit (PLY, 3MF) or to single precision.

**Missed or missing.**

* IGES holds single faces, which are put together again by the kernel
* No tolerances or drawings are written

Records: [GP_G2_files](../foundations/prereg/GP_G2_files.md). Code: `cad/files.py:write_cad`, `cad/triangle_files.py:write_triangles`. Tests: `test_cad_files.py`. Claims: none.

### G2.3 What is wrong with a file

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.1

**To do.** toporlogy.cad.findings: each defect with its place, its size and what it means for an analysis; nothing is repaired on the way.

**Criterion.** Files with one planted defect each: every planted one is found, at its place; no finding of that kind on sound parts.

**Found.** Sixteen kinds of faults with place, size and meaning for a calculation. Thirteen planted ones are found where they are; fourteen sound parts have none.

**Missed or missing.**

* Faces that look like threads are given up after a minute, and the finding says so
* Crossing faces are looked for in the kernel's way, which can take minutes on parts of thousands of faces

Records: [GP_G2_files](../foundations/prereg/GP_G2_files.md). Code: `cad/findings.py:examine`, `cad/findings.py:sound`. Tests: `test_cad_files.py`. Claims: none.

### G2.4 Round trips and other readers

*Before* EXISTING_UNVERIFIED · *now* EXISTING_PARTIAL · *decision* PARTIAL · *needs* G2.2, G2.3

**To do.** CAD to Mechanora to CAD to another reader: gmsh and FreeCAD, which bring other versions of the same kernel, and a reader of the text of the file that has no kernel.

**Criterion.** Volume, area, centroid, inertia, numbers of parts and faces, and placements agree to 1e-9 in the other readers; what is not independent about them is said.

**Found.** Our files read by gmsh and by FreeCAD, and measured from their text without a kernel: volumes, areas, centres, numbers and places agree to 1e-9 for thirteen of fourteen parts. For a ball of rational splines gmsh gives 4.4e-4 too little.

**Missed or missing.**

* gmsh and FreeCAD use other versions of the same kernel; only the text measure is independent of it
* The integration of the kernel is wrong for rational splines, in every program that uses its plain rule

Records: [GP_G2_files](../foundations/prereg/GP_G2_files.md). Code: `cad/step_measures.py:text_measures`, `cad/files.py:write_cad`. Tests: `test_cad_files.py`, `test_cad_freecad.py`. Claims: `measures_of_a_cad_part`.

### G2.5 Files that others have drawn

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.3

**To do.** A sample of the FreeCAD library (CC-BY 3.0), drawn by lot from all its categories, through reading, findings, measures and meshing.

**Criterion.** At least 100 files; the share that is read, found sound, and meshed is reported with the reason for every one that is not; no crash of the caller.

**Found.** 171 foreign files: 118 read, sound and meshed, 20 with faults, 27 whose mesh was refused, 6 stopped after four minutes; the reason stands beside every one. The caller never crashed.

**Missed or missing.**

* One library, drawn by its users in FreeCAD for the most part
* The volumes from the text differ by 1.2e-6 for two files; the limit was 1e-6

Records: [GP_G2_files](../foundations/prereg/GP_G2_files.md). Code: `examples/geometry_program/foreign_parts.py`. Tests: `test_cad_files.py`. Claims: none.

## G3: FreeCAD

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 6 | 6 | 6 | 0 | 0 | 0 | 14 | G10, G11, G17 |

**Came to light on the way.** A division by zero in an expression of a document gives an infinite number, which FreeCAD keeps without a word; such a design comes back as failed, with the reason.

### G3.1 FreeCAD without its window

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.1

**To do.** toporlogy.cad.freecad: a process of FreeCAD's own that opens documents, recomputes, measures, exports B-rep and STEP, and saves copies; version, abilities, time limit, errors as data.

**Criterion.** With a real FreeCAD: every ability is used on documents with Part, PartDesign, Spreadsheet and Assembly objects; measures agree with ours to 1e-9; a document that hangs is stopped; without FreeCAD one sentence.

**Found.** FreeCAD runs in a process of its own without a window: version and abilities, trees with places, measures, recomputation, export, copies, a limit of time. Scripted and linked documents are refused unless allowed, and FreeCAD is not started for them.

**Missed or missing.**

* Tried with FreeCAD 1.1.4 only
* Without FEM, BIM and CAM

Records: [GP_G3_freecad](../foundations/prereg/GP_G3_freecad.md). Code: `cad/freecad.py:find_freecad`, `cad/freecad.py:open_freecad`, `cad/freecad.py:read_by_freecad`. Tests: `test_cad_freecad.py`. Claims: none.

### G3.2 Parameters of a FreeCAD document as design variables

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.1

**To do.** Find spreadsheet cells with names, named dimensions of sketches, variable sets and properties; bind, bound and convert them; recompute; refuse geometry that broke; keep the history; never touch the original.

**Criterion.** Parameters of ten documents are found; volumes of recomputed parts agree with closed forms to 1e-9; every planted failure of a recompute is reported and the last sound design kept; the digest of the original file never changes.

**Found.** Cells with names, named dimensions, variable sets and properties are found with values, units and what depends on them; set, bounded and recomputed on a copy. A failed recompute is a result with its reason, and the last sound design is kept.

**Missed or missing.**

* A value that an expression drives cannot be set
* Recomputation takes 0.3 s and more for each design

Records: [GP_G3_freecad](../foundations/prereg/GP_G3_freecad.md). Code: `cad/freecad.py:FreeCadDesign`, `cad/parameters.py:TemplateDesign`, `cad/parameters.py:DesignHistory`. Tests: `test_cad_freecad.py`. Claims: none.

### G3.3 Faces that are found again

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G1.3

**To do.** toporlogy.cad.identity: what a face is (kind, size, place, neighbours, names of FreeCAD) and how well it is found again: one, none or several candidates, with the margin.

**Criterion.** Over random changes of the dimensions of at least five parts no face is given to another one; where a face was split, merged or lost the binding is refused; the share that is found is reported.

**Found.** A face is remembered by what it is and by what surrounds it, and found again after a change or refused with a reason. In 800 random changes of eight drawings (9800 faces asked) none was given to a wrong face; 95.6 % were found. FreeCAD's own names, where a document has them, found all faces.

**Missed or missing.**

* Equal holes that change places cannot be told apart by shape
* Two of the eight drawings were made after the rule for twins was changed; the other six ran again with new seeds
* No bound for parts of other kinds: the figures are those of these drawings

Records: [GP_G3_identity](../foundations/prereg/GP_G3_identity.md). Code: `cad/identity.py:remember`, `cad/identity.py:find_again`, `cad/identity.py:FaceMemory`. Tests: `test_cad_identity.py`. Claims: `faces_found_again`.

### G3.4 A workbench in FreeCAD

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.2, G3.3, G9.1

**To do.** An addon with studies, supports, forces, pressures, contact, materials, named groups, mesh settings; the solver as a process of its own with progress, cancelling and a log; results on the part.

**Criterion.** In a real FreeCAD on a virtual screen: a part is drawn, a study set up, solved and shown by the commands of the workbench; the window goes on answering during a solution; cancelling ends the process; pictures are looked at.

**Found.** An addon for FreeCAD: study, material, supports, forces, pressures, weight, contact, named faces and mesh sizes as objects of the document; the solver as a process of its own with its lines shown, stopped within 0.1 s; stresses, modes and buckling shapes on the part; results that are out of date say so. Driven in a real FreeCAD on a virtual screen, pictures looked at.

**Missed or missing.**

* FreeCAD 1.1.4 as built here, Linux, Qt 5, software renderer; no other version was tried
* One material, no temperatures, no nonlinear materials in the window
* No user has tried it

Records: [GP_G3_workbench](../foundations/prereg/GP_G3_workbench.md). Code: `freecad/Mechanora/InitGui.py`, `execution/surface_results.py:surface_results`. Tests: `test_freecad_workbench.py`. Claims: none.

### G3.5 Exchange in both directions

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.2, G3.3

**To do.** Geometry, parameters, regions, placements, materials and loads from FreeCAD; geometry, parameters, fields and reports to it; FreeCAD's own FEM objects kept apart from ours.

**Criterion.** Every path has a numerical check of its own: measures, positions, forces and field values after the way back.

**Found.** From FreeCAD: shapes, parameters, trees with places, materials, and whole studies with faces, supports, loads, contacts and mesh sizes, read from the saved document without FreeCAD. To FreeCAD: shapes with places, cells, changed parameters, reports, and stresses and displacements on the part. Each way has a check of its own numbers.

**Missed or missing.**

* Objects of FreeCAD's FEM workbench are listed and not translated
* Results stay in files beside the document; the document knows their folder and digest

Records: [GP_G3_freecad](../foundations/prereg/GP_G3_freecad.md), [GP_G3_workbench](../foundations/prereg/GP_G3_workbench.md). Code: `cad/freecad_studies.py:freecad_studies`, `cad/freecad.py:write_freecad`, `cad/freecad.py:read_by_freecad`, `execution/surface_results.py:surface_results`. Tests: `test_cad_freecad.py`, `test_freecad_workbench.py`. Claims: none.

### G3.6 Looking into an FCStd file before opening it

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G0.2

**To do.** A reader of the archive that lists objects, properties, expressions, links and everything that would run code, without FreeCAD.

**Criterion.** Lists objects and shapes of 100 foreign files without FreeCAD; every planted macro, scripted object and link to another file is named; archives that are bombs or point outside are refused.

**Found.** An FCStd file is read without FreeCAD: objects, kinds, dimensions, expressions, links, scripted objects and stored shapes. 120 foreign documents were opened; every scripted object is named and nothing is run.

**Missed or missing.**

* Dimensions of sketches are listed, their constraints are not solved
* Shapes are the ones that were stored last; a document that was saved without a recompute holds old ones

Records: [GP_G3_freecad](../foundations/prereg/GP_G3_freecad.md). Code: `cad/fcstd.py:look_into`, `cad/fcstd.py:stored_shapes`. Tests: `test_cad_freecad.py`, `test_cad_files.py`. Claims: none.

## G4: Features

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 5 | 5 | 5 | 0 | 0 | 0 | 10 | G5, G6, G7, G8, G17 |

**Came to light on the way.** In files of others cylinders and planes are often written as splines. Finding out which form such a face has took most of the time, 23 s for a part of 238 faces, and led to G15.2.

### G4.1 How faces meet

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G1.3

**To do.** Kinds and measures of analytic surfaces, also of B-splines that are one of them; the angle at every edge.

**Criterion.** Kind, axis and radius of every face of ten parts of known construction right to 1e-9; every edge angle against the closed form to 1e-9.

**Found.** Every edge of a part knows the angle of the material between its two faces, along its whole length, and whether it is convex, concave or smooth. Planes, balls, cylinders, cones and rings are recognised behind splines, from points with normals and no first guess.

**Missed or missing.**

* Points of a scan need normals of their own
* An edge between more than two faces has no angle

Records: [GP_G3_identity](../foundations/prereg/GP_G3_identity.md). Code: `cad/adjacency.py:FaceGraph`, `cad/adjacency.py:true_form`, `cad/fitting.py:fitted`, `cad/fitting.py:recognised`. Tests: `test_cad_identity.py`. Claims: `features_of_a_drawing`.

### G4.2 Holes, shafts and hollow sections

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.1

**To do.** Rules on the graph of faces.

**Criterion.** Two hundred random plates with planted features: every one found with its kind and its dimensions to 1e-9, none that is not there.

**Found.** Holes (through, blind, countersunk, counterbored, stepped, tapered), shafts, discs, bosses and hollow sections with depth, direction, place and all sizes. In 200 random plates and 100 random turned parts every planted one was found, none was invented, sizes to 1e-14 of the part.

**Missed or missing.**

* Holes that are open along their side and threads are not found
* On foreign parts five of 36 judged names were wrong

Records: [GP_G4_features](../foundations/prereg/GP_G4_features.md). Code: `cad/sheets.py:Surfaces`, `cad/features.py:find_features`. Tests: `test_cad_features.py`, `test_cad_freecad.py`. Claims: `features_of_a_drawing`.

### G4.3 Fillets, chamfers, slots, pockets, bosses and ribs

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.1

**To do.** Rules on the same graph, with a degree of confidence that is defined.

**Criterion.** As G4.2, on planted features of these kinds; what is found of the wrong kind is reported as a table of confusion.

**Found.** Roundings, fillets, chamfers, slots, pockets, windows, grooves, notches, bosses and ribs on the same graph, each with a confidence that is defined as the distance from the limit of its name. No planted feature came out under another name.

**Missed or missing.**

* The confidence is a margin and no probability
* Tapered pockets and steps of flat parts are not found; a hollow without a simple form has no sizes

Records: [GP_G4_features](../foundations/prereg/GP_G4_features.md). Code: `cad/sheets.py:Blend`, `cad/features.py:find_features`. Tests: `test_cad_features.py`, `test_cad_freecad.py`. Claims: `features_of_a_drawing`.

### G4.4 Thin walls, flanges and patterns

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.1

**To do.** Opposite faces with overlap; groups of equal features under a motion.

**Criterion.** Thickness of known walls to 1e-9 where faces are parallel; patterns with their number, pitch and direction.

**Found.** Walls by rays with the thickness of parallel surfaces from their formula, flanges of sections, and rows, grids, circles and arcs of equal features.

**Missed or missing.**

* A pair of faces that covers less than a sixtieth of a face can be missed
* The area of a wall is a count with a standard error

Records: [GP_G4_features](../foundations/prereg/GP_G4_features.md). Code: `cad/walls.py:walls`, `cad/walls.py:ways_through`, `cad/patterns.py:patterns`. Tests: `test_cad_features.py`, `test_cad_freecad.py`. Claims: `features_of_a_drawing`.

### G4.5 What a feature may mean

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.2, G4.3, G4.4

**To do.** Suggestions for refinement, contact and bolts that name the observations they rest on; none is applied by itself.

**Criterion.** No suggestion changes a model; on 100 foreign parts the suggestions are counted and a sample drawn by lot is judged by eye.

**Found.** Cell sizes, sharp corners, screws, core holes and pins as data that name the features they rest on. Nothing is applied. On 100 foreign parts 1311 suggestions, no part changed.

**Missed or missing.**

* Clearance holes of ISO 273 are from memory
* Whether a suggestion is wise was not judged, only the features behind it

Records: [GP_G4_features](../foundations/prereg/GP_G4_features.md). Code: `cad/suggestions.py:suggestions_for`. Tests: `test_cad_features.py`. Claims: none.

## G5: Repair and simplification

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 3 | 3 | 3 | 0 | 0 | 2 | 8 | G6, R |

**Came to light on the way.** The change that a fillet in a loaded corner makes cannot be had from the tractions on its faces; the exchange between the bare part and two small meshes has to be carried on until it stands.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_wd4_wd5_wd10_stress_and_life_as_registered[WD4 WD5]` in [GP_G5b_details](../foundations/prereg/GP_G5b_details.md), check corrected; `test_wd4_wd5_wd10_stress_and_life_as_registered[WD10]` in [GP_G5b_details](../foundations/prereg/GP_G5b_details.md), check corrected.

### G5.1 Repairs that are written down

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.3

**To do.** Sewing, orientation, doubled faces, short edges and small faces, each asked for by name, each with what it changed.

**Criterion.** The planted defects of G2.3 are repaired where that is possible; the change of volume, area and largest distance is reported and never above what was allowed; nothing happens unasked.

**Found.** Ten repairs, each asked for by name, measured (largest distance of the surfaces, volume, area, what became of the names) and refused above the allowed distance or when something new is wrong. Nine of the thirteen planted faults are repaired to the volume of the closed form; the four that nobody can repair stay named.

**Missed or missing.**

* Faces that cross each other, a wide tolerance and a wrong unit are not repaired
* The largest distance is looked for at places and is no bound

Records: [GP_G5_repairs](../foundations/prereg/GP_G5_repairs.md). Code: `cad/healing.py:repair`, `cad/healing.py:change_of`. Tests: `test_cad_healing.py`. Claims: none.

### G5.2 Leaving details out

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.3, G5.1

**To do.** Remove holes, fillets, chamfers and small pockets by name; protected features; criteria that ask the analysis and not the size alone.

**Criterion.** What is left is a sound solid with the volume that the closed form says; a protected feature is never removed; a small fillet at the largest stress is kept by the criterion.

**Found.** Holes, slots, pockets, bosses, ribs, notches, fillets, rounds, chamfers and cavities are left out by name. What is left is a sound solid whose volume is that of the closed form; protected faces never change. Whether a detail may go is asked with a goal and a stress: the fillet where a part breaks is kept.

**Missed or missing.**

* Shafts, discs, flanges, recesses and ring grooves are refused
* On curved faces the change of volume is only held to within half of what the measures say
* A detail with a sharp inner edge is kept unless the caller says that its stress shall not count

Records: [GP_G5_repairs](../foundations/prereg/GP_G5_repairs.md), [GP_G5b_details](../foundations/prereg/GP_G5b_details.md). Code: `cad/simplify.py:simplify`, `cad/simplify.py:pick_features`, `workflow/details.py:DetailWorth`. Tests: `test_cad_healing.py`, `test_workflow_details.py`. Claims: none.

### G5.3 What a detail is worth: a budget of errors

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G5.2, G11.2

**To do.** The first-order effect of a detail on a goal from the state and the adjoint of the simple part, apart from the error of the mesh, the solver and the model.

**Criterion.** On stress concentration, buckling, vibration and fatigue: the estimate against the difference of two resolved models, with its quality reported; the parts of the budget add up.

**Found.** What leaving a detail out does to a deflection, a frequency, a buckling factor, the stress and the life at it, from the solution of the part without it: a block with the detail is exchanged for one without. 44 changes of eleven details against resolved models: 0 to 5 % of the change for most, 18 % for a fillet at a corner that the bare mesh does not resolve. The share stands in the error budget as geometry.

**Missed or missing.**

* The registered check of the stress was missed (up to 21 %): sharp inner edges have no largest stress, and one model was not resolved; with equal cells five details without sharp edges agree to 1.6 %
* The doubt does not see the error of the mesh of the bare part
* Not for details with loads, weight, several materials, plasticity or contact

Records: [GP_G5b_details](../foundations/prereg/GP_G5b_details.md). Code: `workflow/details.py:worth`, `workflow/details.py:detail_budget`, `core/error_budget.py:ErrorBudget`. Tests: `test_workflow_details.py`. Claims: none.

## G6: Structural idealization

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 4 | 4 | 4 | 0 | 0 | 5 | 15 | G8, G17, R |

**Came to light on the way.** Tetrahedra with one layer through a curved wall are 8 % too stiff in the first modes, so that the solids of the first round were wrong and the shells right. The middle surface of a long box was looked for between the wrong sides; found by the wing of G17.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_sc7_beams_and_solids[Z bar]` in [GP_G6_sections](../foundations/prereg/GP_G6_sections.md), method fixed; `test_ms3_another_program_sees_the_same_sheet[pipe tee]` in [GP_G6b_middle_surfaces](../foundations/prereg/GP_G6b_middle_surfaces.md), a limit that stays; `test_ms4_shells_against_solids[flanged pipe]` in [GP_G6b_middle_surfaces](../foundations/prereg/GP_G6b_middle_surfaces.md), a limit that stays; `test_ms4_shells_against_solids[pocketed panel]` in [GP_G6b_middle_surfaces](../foundations/prereg/GP_G6b_middle_surfaces.md), a limit that stays; `test_js5_mixed_parts_against_solids[I beam]` in [GP_G6c_joined](../foundations/prereg/GP_G6c_joined.md), method fixed.

### G6.1 Middle surfaces of thin parts

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.4

**To do.** Pairs of faces, their middle, thickness, normals and offsets; joints between the middles; places that stay solid.

**Criterion.** Panels, tubes, cones and stiffened panels: middle and thickness to 1e-6 of closed forms; frequency and deflection of the shell within 2 % of the solid where the wall is thin; where it is not, that is said.

**Found.** Middle surfaces of parts with flat, round, conical, ball- and ring-shaped walls, trimmed by the part and joined; steps with one side in common; bends; walls that end at a block. Eighteen parts with closed forms to 1e-10. Shells of eleven new parts against solids: nine within 2 %, two misses that stay on record. A correction for what does not bend at joints.

**Missed or missing.**

* Free-form skins have no middle by formula and are named in the notes
* Until 31 December 2026 the strip of a web inside of its plate was there twice, and round inner corners were in the stiffness of the joints alone; mass and the force along the joint now have both right (MS4c)
* A flange on a pipe with R/t = 12 came out 5 % too soft, a wall between round corners of 2.5 thicknesses 16 %
* Walls more than three times as thick as their neighbour are not joined to it

Records: [GP_G6b_middle_surfaces](../foundations/prereg/GP_G6b_middle_surfaces.md). Code: `cad/middle.py:middle_of`, `workflow/thin.py:shell_of`, `workflow/thin.py:joint_zone`, `fem/mesh/cad.py:cad_sheet`, `core/laminate_section.py:LaminateSection`. Tests: `test_cad_middle.py`, `test_workflow_thin.py`. Claims: none.

### G6.2 Axes and sections of slender parts

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G4.2

**To do.** Axis, sections along it, and area, moments, torsion constant, shear areas, shear centre and warping from a solution on the section.

**Criterion.** Constants of ten sections against closed forms or tables to 0.1 %; the torsion constant is never taken for the polar moment; beams of extracted sections within 1 % of solid models.

**Found.** The axis of a curved or tapered part, its sections, and area, second moments, torsion constant with two bounds, shear stiffness, shear centre and warping constant of any outline. Thirteen sections against closed forms to 1.6e-4, six against another program. Beams of eight parts against solids within 0.8 %. Round struts of trusses.

**Missed or missing.**

* Until 31 December 2026 the frame had no unknown for warping, and a mode that turns an open section with a held end was 14 % low; it has one now (0.1 %). The stresses that go with it are not in `stress`
* One material in a section
* A part with branches is refused; struts are round

Records: [GP_G6_sections](../foundations/prereg/GP_G6_sections.md). Code: `cad/cross_sections.py:part_axis`, `cad/cross_sections.py:struts_of`, `fem/mesh/cross_section.py:section_of`, `workflow/slender.py:beam_of`, `workflow/slender.py:truss_of`. Tests: `test_cross_sections.py`. Claims: `a_simpler_model_and_its_range`.

### G6.3 Solids, shells and beams in one model

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G6.1, G6.2

**To do.** One structure of parts with couplings that lose no work: beam to solid, shell to solid, beam to shell.

**Criterion.** Force, moment and work pass to 1e-10; rigid motions cost nothing; patch tests of tension, bending and shear; cantilevers and frames made of mixed parts within 1 % of solid models, frequencies too.

**Found.** Solids, shells, frames, springs and masses as one structure, joined by equations that do no work: an edge of a shell on a face of a solid, a beam on a face, on a section of walls or on a patch of a plate, rigid links and hinges. A part is cut by planes and each piece gets its kind of model. Forces, moments and work pass to 1e-10, patches to 1e-8; six new parts within 1 % of solids.

**Missed or missing.**

* Until 31 December 2026 no warping passed between a beam and walls or solids, and twisting modes of open sections came out 12 % low; it passes now (0.5 %)
* Stresses at the joints are not those of the part over about one thickness
* Cuts are planes; their places are chosen by the user
* Contact and bolts inside of a joined structure are not possible

Records: [GP_G6c_joined](../foundations/prereg/GP_G6c_joined.md). Code: `fem/joined.py:JoinedStructure`, `cad/pieces.py:cut_into_pieces`, `workflow/mixed.py:MixedPart`. Tests: `test_joined.py`, `test_workflow_mixed.py`. Claims: none.

### G6.4 The simplest model that is good enough

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G6.3, G5.3

**To do.** Indicators of the error of shells and beams against the solid, and a choice of models under a given tolerance.

**Criterion.** Indicator against the true error on at least 30 cases; the chosen model keeps the tolerance on held-back cases, with the share that fails reported.

**Found.** `answer_by` gives a beam, shell or solid answer with a range from reasons that are read off the simple solution (warping and narrowing held at the ends, shear, walls that bend, joints, volume that the walls miss), and `simplest` takes the first kind of model that is good enough. Weights fitted to 40 parts, judged on 28 new ones (392 answers): inside of their range 91 to 97 %, one accepted answer off by more than the tolerance (2.1 % where 2 % were allowed); within 5 % a beam or a shell for every one of the 28 parts, none of them wrong.

**Missed or missing.**

* Bars, open and closed sections, tubes and ribbed plates with one held end and a load over the other: elsewhere the doubt is a hint
* The weights are a fit; that of a curved axis is a guess
* Nothing is said about stresses
* Careful: of the beam answers within 5 % it accepts six of ten

Records: [GP_G6d_idealization](../foundations/prereg/GP_G6d_idealization.md). Code: `workflow/idealize.py:answer_by`, `workflow/idealize.py:simplest`. Tests: `test_workflow_idealize.py`. Claims: `a_simpler_model_and_its_range`.

## G7: Meshes

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 5 | 5 | 4 | 1 | 0 | 1 | 17 | G9 |

**Came to light on the way.** VTK 9.7.3 looks for the longest edge of a brick among six of its twelve edges; gmsh 5.0.0 gives a smallest determinant for pyramids that lies above determinants of its own. gmsh's area of a spline with a cut border is up to 1.4 % off, which looked like a wrong face.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_sz4_fewer_unknowns_for_the_same_error[two holes-energy]` in [GP_G7c_sizes](../foundations/prereg/GP_G7c_sizes.md), a limit that stays.

### G7.1 Meshes of several kinds of cells

*Before* ARCHITECTURAL_LIMITATION · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G0.2

**To do.** Blocks of cells with formulations of their own over common nodes; prisms and pyramids of first and second degree; reading and writing them.

**Criterion.** Patch tests, rigid motions and rates for every new element; tetrahedra, pyramids and hexahedra in one part with the rate of the lowest; a table that tells what is read from what is solved.

**Found.** One mesh of lines, triangles, quadrilaterals, tetrahedra, prisms, pyramids and bricks of the first and second degree, with regions and sets (`BlockMesh`), and an elastic part on its solid cells (`BlockModel`). Functions equal to those of gmsh to 1e-11, patches to 1e-10, energies equal to NGSolve to 1e-10, rates of the theory for every kind alone and for all together. `.msh` in and out, `.vtu` out. `cell_support()` tells what is stored from what is solved.

**Missed or missing.**

* Plain displacement elements with small strains; no contact, plasticity or incompressible material on mixed meshes
* The points of integration are not exact on cells that are not affine: 1e-4 of the energy on strongly moved nodes
* VTK has no pyramid with 14 nodes; it is written with 13

Records: [GP_G7a_mixed_cells](../foundations/prereg/GP_G7a_mixed_cells.md). Code: `fem/mesh/cells.py:cell_kind`, `fem/mesh/blocks.py:BlockMesh`, `fem/mesh/blocks.py:BlockModel`, `fem/mesh/blocks.py:transition`, `fem/mesh/files.py:read_blocks`, `core/vtu.py:write_blocks_vtu`. Tests: `test_mixed_cells.py`. Claims: none.

### G7.2 Cell sizes from the geometry

*Before* EXISTING_PARTIAL · *now* EXISTING_PARTIAL · *decision* PARTIAL · *needs* G4.2, G4.4

**To do.** A size field from curvature, walls, gaps and features of a B-rep.

**Criterion.** At least the asked number of cells through every thin wall; same error with fewer unknowns than a uniform mesh, with the numbers.

**Found.** Sizes come from curvature, walls, narrow places between faces, grooves and ribs, each with a reason and a place; the asked number of layers is counted through every thin wall and reached by cutting edges, on six parts with two and three layers. For the stress in a narrow place uniform meshes need 21 to 105 times the unknowns. For the strain energy 1.7 to 1.9 times on one part and 0.99 on the other: that criterion is missed. A mesh that fails at a place or a face is tried again with finer cells there: of the 27 parts of others that had no mesh in GP_G2, 20 have one with straight cells and 16 with curved ones.

**Missed or missing.**

* Strain energy of a plate with a bridge that hardly bends: as many unknowns as a uniform mesh
* Layers by cutting edges have mean ratios down to 0.26
* Sizes at contact faces and crack fronts are not derived from the drawing

Records: [GP_G7c_sizes](../foundations/prereg/GP_G7c_sizes.md), [GP_G7f_finer_where_it_failed](../foundations/prereg/GP_G7f_finer_where_it_failed.md). Code: `cad/nearness.py:near_faces`, `workflow/meshing.py:size_plan`, `workflow/meshing.py:mesh_with_layers`, `fem/mesh/splitting.py:split_edges`, `fem/mesh/cad.py:FailedAt`, `workflow/meshing.py:mesh_part`. Tests: `test_workflow_sizes.py`, `test_finer_where_it_failed.py`. Claims: `cad_meshes`.

### G7.3 Cells that follow a direction

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G7.2

**To do.** Metric from the second derivatives of a goal or a field, in the plane first.

**Criterion.** On layers and singularities: the rate of the error against unknowns, beside isotropic refinement; faces and interfaces stay.

**Found.** In the plane a T3 mesh follows a metric from the second derivatives of the solution, or of a goal: edges cut, merged, turned and moved, borders, interfaces, sets and named nodes kept to 1e-12. A circular front takes 5.8 to 6.7 times fewer nodes than bisection for the same H1 error, a corner about the same number, both with the rate of the theory. The goal's metric gave a mean beside an unimportant sharp ring 5.5 times better.

**Missed or missing.**

* The plane and linear triangles only
* A heuristic for the solution: the interpolation error is minimised, the error of the solution is not bounded
* One step gives 5 to 40 % more nodes than asked for; the loop corrects it
* The metric of a goal is a weighting of two sets of second derivatives, no error estimate

Records: [GP_G7d_metric](../foundations/prereg/GP_G7d_metric.md). Code: `fem/mesh/metric.py:hessian_of`, `fem/mesh/metric.py:metric_of`, `fem/mesh/metric.py:goal_metric`, `fem/mesh/metric.py:follow_metric`, `fem/mesh/metric.py:adapt_by_metric`. Tests: `test_metric_mesh.py`. Claims: none.

### G7.4 Fields from mesh to mesh

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G7.1

**To do.** L2 and conservative projections beside interpolation, with what each loses.

**Criterion.** Integral, bounds and work before and after, measured; rates of the projections; histories within their limits.

**Found.** Nodal fields go to another mesh by values at the nodes, by the nearest field that keeps the integral and the first moments, or within bounds with the integral kept; cell fields by means within bounds; forces with the same work, resultant and moment. The answer lists integral, moments, square, extremes and distance before and after, and says when the weights of the two meshes differ. Integrals 1e-15 for 25 pairs of elements; after 40 transfers the square of a bump is 0.993 of the first, by values at the nodes 0.65.

**Missed or missing.**

* Points of integration in the new cells do not see every kink of the old field; what this costs is corrected in the integral and the first moments only
* Bounds for elements of the first degree only
* Stresses go with their law (`transfer_state`), not here
* Finding the cells of points takes most of the time: 62 s for 5400 T10 cells

Records: [GP_G7e_carrying](../foundations/prereg/GP_G7e_carrying.md). Code: `fem/mesh/carrying.py:carry_field`, `fem/mesh/carrying.py:carry_cells`, `fem/mesh/carrying.py:carry_forces`, `fem/mesh/transfer.py:transfer_state`. Tests: `test_carrying.py`, `test_state_transfer.py`. Claims: none.

### G7.5 A report on the quality of a mesh

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G7.1

**To do.** One report with places, held to a mesh of another program.

**Criterion.** Measures against closed forms and against gmsh; planted bad cells are found with their place.

**Found.** One report on a mesh of any kinds of cells: mean ratio, scaled Jacobian, condition, edge ratio, skewness, orthogonality, constant of interpolation, certified determinant, size, and for CAD parts distance and tilt against the exact faces, each with the place of the worst cells; `require` refuses beyond a limit. Equal to Verdict to 1e-15; the certificate was right for 3200 random cells.

**Missed or missing.**

* The certificate is careful: of strongly bent prisms with 18 nodes it certified 4 of 24 that were positive at 4000 places
* No value is recommended as good enough
* On cells that are not affine the constant of interpolation is computed with points that change it by up to 1.5e-5

Records: [GP_G7b_mesh_report](../foundations/prereg/GP_G7b_mesh_report.md). Code: `fem/mesh/mesh_report.py:mesh_report`, `fem/mesh/quality.py:determinant_bound`, `workflow/meshing.py:report_of`. Tests: `test_mesh_report.py`, `test_mesh_foundations.py`. Claims: none.

## G8: Assemblies

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 3 | 3 | 3 | 0 | 0 | 0 | 7 | G15, G17, R |

**Came to light on the way.** The lower bound of a frequency by reduced parts lay 3e-8 above the frequency itself: the proof is about exact numbers, and the allowance for rounding was too small.

### G8.1 Assemblies: parts, places, masses

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.1

**To do.** Assembly with instances, materials and total mass, centre and inertia.

**Criterion.** Mass, centre and inertia of nested assemblies against closed forms to 1e-9; repeated parts are stored once.

**Found.** An assembly is a tree of places over parts that are stored once, with density by part; mass, centre and inertia of 20 assemblies by lot with three levels and turned places are those of closed forms to 1e-9. Each part has a material and a mesh of its own in `AssemblyModel`.

**Missed or missing.**

* Mass is that of solids; coatings, glue and fasteners that are not drawn are not in it

Records: [GP_G8a_candidates](../foundations/prereg/GP_G8a_candidates.md). Code: `cad/assembly.py:CadAssembly`, `workflow/assembly_model.py:AssemblyModel`. Tests: `test_cad_contacts.py`, `test_cad_files.py`. Claims: none.

### G8.2 Which faces may touch

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G8.1, G4.2

**To do.** Near faces by boxes, gap distribution, interference volume, coaxial cylinders; what they may be, apart from what they are.

**Criterion.** Planted contacts, gaps and interferences are found with their gap to 1e-9; no candidate becomes a condition by itself.

**Found.** Faces of different parts that look at each other within a distance are listed with their gap (negative for an overlap), the area over which they do, the shared volume and what is built like this; bolts and pins are recognised by the bores they go through. Planted gaps to 1e-9 in 60 + 40 cases, nothing invented. No candidate becomes a condition by itself.

**Missed or missing.**

* Areas of all pairs but planes are counted at 200 places
* Free surfaces that touch in several places are one candidate with one gap
* Threads are cylinders

Records: [GP_G8a_candidates](../foundations/prereg/GP_G8a_candidates.md). Code: `cad/contacts.py:contact_candidates`, `cad/contacts.py:pin_candidates`, `cad/nearness.py:near_faces`. Tests: `test_cad_contacts.py`, `test_workflow_assembly.py`. Claims: `parts_that_touch`.

### G8.3 From an assembly to its vibration

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G8.2, G6.3

**To do.** Meshes per part, conditions chosen from candidates, reduction per part.

**Criterion.** Frequencies of assemblies by reduced parts against the whole model within the bounds that are known; repeated parts reduced once.

**Found.** `AssemblyModel` meshes every distinct part once, joins the faces that the user names by the mortar map, holds others, and gives the natural frequencies below a band between two proven bounds from parts that are reduced once however often they occur. The unreduced system lies within the bounds; a mesh with common nodes agrees to 0.6 %.

**Missed or missing.**

* Joints are glued or held; bolts with play, contact and friction are not linear and not here
* The unknowns of the joints are not reduced: small assemblies are faster without reduction
* The bounds do not cover the error of the meshes

Records: [GP_G8b_assembly_model](../foundations/prereg/GP_G8b_assembly_model.md). Code: `workflow/assembly_model.py:AssemblyModel`, `fem/component_modes.py:synthesis`. Tests: `test_workflow_assembly.py`, `test_component_modes.py`. Claims: `parts_reduced_one_by_one`.

## G9: Exchange of models

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 4 | 4 | 4 | 0 | 0 | 7 | 12 | G3, G13 |

**Came to light on the way.** A shell with an offset on a curved surface resisted a rigid rotation by 1e-6 to 1e-5 of its stiffness, a mistake older than this programme. pyNastran 1.4.1 turns a load that falls to zero into an even one when it writes `PLOAD1` again. The triangle S3 of CalculiX is 31 % off on a thin plate.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_in1_in3_shells[S3-24-0.0]` in [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md), a limit that stays; `test_in1_in3_beams[L3-rectangle-values0]` in [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md), a limit that stays; `test_in1_in3_beams[L2-rectangle-values2]` in [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md), a limit that stays; `test_in1_in3_beams[L3-box-values4]` in [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md), a limit that stays; `test_nb5_missed[beam_modes/broken/beam_modes.dat]` in [GP_G9c_nastran](../foundations/prereg/GP_G9c_nastran.md), method fixed; `test_nb5_missed[sol_101_elements/mode_solid_shell_bar.bdf]` in [GP_G9c_nastran](../foundations/prereg/GP_G9c_nastran.md), method fixed; `test_nb5_missed[unit/pload4/cpenta.bdf]` in [GP_G9c_nastran](../foundations/prereg/GP_G9c_nastran.md), a limit that stays.

### G9.1 One description of an engineering model

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G0.2

**To do.** A versioned schema of nodes, elements, sections, materials, sets, conditions, loads, steps and results.

**Criterion.** Written and read again without a difference; every field has a unit and a meaning; a model with a mistake is refused with its place.

**Found.** exchange.model: nodes, blocks of cells, sets, sides, axes, materials, sections, equations, rigid and mean motions, ties, contacts, steps, histories and results as plain data with a version; each field says what it means and in which unit. A model with one of everything comes back from its file without a difference, and 24 planted mistakes are each refused with their place.

**Missed or missing.**

* Contact and large displacements are described and handed on, but not solved from this description
* The schema is that of statics, modes and buckling; heat, fluids and electricity have no place in it

Records: [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md). Code: `exchange/model.py:EngineeringModel`, `exchange/model.py:load_model`, `exchange/model.py:differences`, `exchange/solving.py:solve_step`. Tests: `test_exchange_inp.py`. Claims: `input_files_of_other_programs`.

### G9.2 Abaqus and CalculiX input files

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G9.1, G7.1

**To do.** Import by keyword with a report: supported, approximately, recognised but not supported, unknown, needs a decision.

**Criterion.** At least ten foreign models: solved here and by CalculiX, displacements and frequencies compared; every keyword of the file appears in the report; export and import again give the same matrices.

**Found.** read_inp and write_inp know more than 150 keywords; each word of a file gets a line in the report. 90 of 387 foreign files (test suite of CalculiX, FreeCAD) are solved here and by CalculiX: 59 steps with the same formulation agree to 2.2e-3 or better, most to seven digits. Written and read again they give the same matrices, and CalculiX prints the same digits for the written files.

**Missed or missing.**

* Abaqus is not at hand: nothing was compared with it
* 297 of the 387 files are reported and not solved: contact, large displacements, plasticity, heat, fluids, cyclic symmetry
* Shells and beams of CalculiX are solids inside: 1 to 1.5 % apart on fine meshes, twisted beams with corners 13 to 22 %

Records: [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md). Code: `exchange/abaqus.py:read_inp`, `exchange/abaqus.py:write_inp`, `exchange/compatibility.py:Compatibility`, `exchange/solving.py:solve_step`, `fem/shell_triangles.py:TriangleShell`, `fem/shell_triangles.py:SixNodeShell`, `fem/mesh/blocks.py:FlatModel`. Tests: `test_exchange_inp.py`, `test_shell_triangles.py`, `test_block_fields.py`. Claims: `input_files_of_other_programs`.

### G9.3 Nastran bulk data

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G9.1, G7.1

**To do.** The common cards of statics and modes, small, large and free fields.

**Criterion.** Files written here are read by pyNastran, and files written by it here, with the same content; solutions against the published results of at least three examples.

**Found.** read_bdf takes fields of 8, of 16 and between commas, 71 cards of statics, modes and buckling, and names every other card in its report; write_bdf writes the model back. pyNastran reads the written files to all digits, and 77 of 83 foreign files give the same model after pyNastran has written them again. Against results of MSC and NX Nastran: 80 sums of supports agree to 1.3e-7; displacements of tetrahedra, bars, rods and bushes to 2e-7; meshes of shells and bricks to 1.8 %.

**Missed or missing.**

* Nastran is not at hand: that it reads the written files is not shown
* Three limits against its results were missed: a twist frequency, frequencies of a model of single cells, single prisms of the first degree; what they were is in the record since 31 December 2026
* Membranes and warm shells are read, but not calculated
* The cards are from memory and from 83 files, not from the manual

Records: [GP_G9c_nastran](../foundations/prereg/GP_G9c_nastran.md). Code: `exchange/nastran.py:read_bdf`, `exchange/nastran_write.py:write_bdf`, `exchange/bulk_data.py:bulk_cards`. Tests: `test_exchange_bdf.py`. Claims: `input_files_of_other_programs`.

### G9.4 Results and meshes for other programs

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G9.1

**To do.** XDMF/HDF5, .vtu with all fields, .mail.

**Criterion.** meshio and VTK read the same numbers; Code_Aster is not at hand: NOT VERIFIED.

**Found.** write_fields puts a mesh of any cells with fields for many steps or modes into XDMF 3 with HDF5, into XDMF alone, .vtu or .pvd; units stand at the arrays. VTK reads 18 kinds of cells and all fields bit by bit, meshio 16 kinds in single steps. write_mail writes meshes, groups and sides for Code_Aster by its manual.

**Missed or missing.**

* Code_Aster and ParaView are not at hand: NOT VERIFIED
* The command file of Code_Aster (materials, loads) is not written
* H27, W18 and P14 have no .mail

Records: [GP_G9d_fields](../foundations/prereg/GP_G9d_fields.md). Code: `exchange/fields.py:write_fields`, `exchange/fields.py:fields_of`, `exchange/fields.py:write_mail`. Tests: `test_exchange_fields.py`. Claims: none.

## G10: Reconstruction of CAD

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 5 | 5 | 5 | 0 | 0 | 10 | 7 | G15, G17, R |

**Came to light on the way.** One of the five designs, the bracket, was held along the whole of its bolt holes, which it was not made for, and both programs agreed on a stiffness that no body held in its bosses can have. It came to light at D7; the case was calculated again with its own supports. FreeCAD's plain integration puts one of the five volumes 2e-6 beside the kernel's adaptive one.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_ds1_second_order[axes0]` in [GP_G10a_dual_surface](../foundations/prereg/GP_G10a_dual_surface.md), check corrected; `test_ds4_no_quadrilateral_looks_inwards[0.5]` in [GP_G10a_dual_surface](../foundations/prereg/GP_G10a_dual_surface.md), method fixed; `test_ds4_no_quadrilateral_looks_inwards[0.25]` in [GP_G10a_dual_surface](../foundations/prereg/GP_G10a_dual_surface.md), method fixed; `test_ds5_fewer_faces_of_the_stool` in [GP_G10a_dual_surface](../foundations/prereg/GP_G10a_dual_surface.md), a limit that stays; `test_sp3_patches_converge[ring]` in [GP_G10b_smooth_surfaces](../foundations/prereg/GP_G10b_smooth_surfaces.md), a limit that stays; `test_sp3_patches_converge[ellipsoid]` in [GP_G10b_smooth_surfaces](../foundations/prereg/GP_G10b_smooth_surfaces.md), a limit that stays; `test_rb6_other_programs_take_it[stool]` in [GP_G10c_solid_of_patches](../foundations/prereg/GP_G10c_solid_of_patches.md), a limit that stays; `test_mj2_what_patches_cost[cantilever]` in [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md), check corrected; `test_mj2_what_patches_cost[bracket]` in [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md), check corrected; `test_mj2_what_patches_cost[stool]` in [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md), a limit that stays.

### G10.1 Surfaces of a design

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G1.4

**To do.** Four-sided dual surfaces with features, beside the triangles.

**Criterion.** Volume, distance, topology and thinnest wall before and after, for both ways, on five designs.

**Found.** Quadrilaterals with planes and corners met exactly, by dual contouring, beside the triangles. Forty random fields give closed surfaces; both ways have the same pieces and handles for five designs, volumes within 0.41 and 0.23 %, and thinnest walls that differ by less than 0.7 mm.

**Missed or missing.**

* MISSED as registered: order of the distance for a ball 1.885 (1.9 asked) between cells of 0.1 and 0.05; 2.01 between 0.05 and 0.025 (DS1b)
* MISSED at first, fixed on 31 December 2026: 4 of 187 816 quadrilaterals of random fields looked against the slope of the field (none asked); none does now
* MISSED: the stool needs half as many faces as triangles, 2.5 times fewer were asked for; its walls of 0.6 mm need small cells
* Creases that lie inside of a cell are met as far as the field tells of them

Records: [GP_G10a_dual_surface](../foundations/prereg/GP_G10a_dual_surface.md). Code: `post/dual_surface.py:dual_surface`, `post/dual_surface.py:evened`. Tests: `test_dual_surface.py`. Claims: `a_density_as_a_cad_solid`.

### G10.2 Smooth surfaces

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G10.1

**To do.** Planes, cylinders, cones, spheres and tori recognised in triangles; bicubic patches elsewhere.

**Criterion.** Planted analytic faces come back to 1e-6; patches within the asked distance; tangent jump between patches measured.

**Found.** All 83 analytic faces of 14 triangulated parts come back, their numbers to 1e-15 of the size and to 4e-5 with noise. Elsewhere one bicubic patch for each quadrilateral with one tangent plane in every corner; at least 99.3 % of the area of five designs lies within 0.2 mm of the field, and the jumps of the tangent plane are measured.

**Missed or missing.**

* MISSED: order of the largest distance for a ring 1.63 and an ellipsoid 1.54 (1.8 asked), beside corners of three or five quadrilaterals: there the patches have one tangent plane, but not the curvature of the surface (SP3b)
* Largest jump of the tangent plane 8 to 24 degrees, where a crease runs through a patch

Records: [GP_G10b_smooth_surfaces](../foundations/prereg/GP_G10b_smooth_surfaces.md). Code: `cad/triangle_faces.py:faces_in_triangles`, `cad/patches.py:fitted_net`. Tests: `test_cad_patches.py`. Claims: `a_density_as_a_cad_solid`.

### G10.3 A solid that CAD takes

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G10.2

**To do.** Sewing patches and analytic faces into one solid.

**Criterion.** Sound by the kernel's check, one body, volume and distance within the asked values, read by FreeCAD and gmsh and meshed there.

**Found.** Patches and exact faces become one closed solid with the volume that was asked for. FreeCAD reads the five designs as valid solids, gmsh and Netgen mesh them.

**Missed or missing.**

* MISSED: FreeCAD's volume of the stool 2.1e-6 beside ours (1e-6 asked); the kernel's adaptive integration agrees with ours to 1.4e-11
* A patch is no feature: nobody can change a radius of the free surface in a CAD program
* Five designs in boxes; an envelope of another form is refused

Records: [GP_G10c_solid_of_patches](../foundations/prereg/GP_G10c_solid_of_patches.md). Code: `cad/reconstruct.py:solid_of_patches`, `cad/reconstruct.py:with_exact_faces`, `workflow/rebuild.py:rebuild`. Tests: `test_rebuild.py`. Claims: `a_density_as_a_cad_solid`.

### G10.4 Faces that must not change

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G10.3, G3.3

**To do.** Supports, load faces and bolt holes as exact faces of the result.

**Criterion.** Every protected face is there with its kind, axis and radius to 1e-9.

**Found.** Every support, every load face and every hole of the five designs is an exact plane or cylinder of the solid, with its axis, place and radius to 1e-9, also after the correction by mechanics.

**Missed or missing.**

* Roles are boxes, cylinders and balls of the drawing

Records: [GP_G10c_solid_of_patches](../foundations/prereg/GP_G10c_solid_of_patches.md). Code: `cad/reconstruct.py:exact_faces_there`, `cad/reconstruct.py:tool_solid`, `workflow/rebuild.py:Rebuilt`. Tests: `test_rebuild.py`, `test_reshape.py`. Claims: `a_density_as_a_cad_solid`.

### G10.5 A reconstruction judged by its mechanics

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G10.4

**To do.** Compare compliance, stress, frequency and buckling of the CAD solid with the design, correct the design, and report the cost in patches.

**Criterion.** On at least five designs: loss of performance of the CAD solid with and without the feedback, by another mesher and another solver; no design is called good before that.

**Found.** Five designs, rebuilt without and with a correction of the free surface by its energy density, each judged by this library and by Netgen with NGSolve from the STEP file. The correction gains 9 to 20 % of the compliance at equal volume, and both programs see it. What patches cost: at most 1.2 % against finer ones. The bracket was first judged under supports that it was not made for, where its load goes through a ring as thin as a patch: 22 % lost. Held in its bosses it loses nothing.

**Missed or missing.**

* MISSED: the bracket, held along the whole of its holes, is 22 % softer than with patches of 2 mm and 50 % softer than the triangles of its field (2 and 4 % asked); held as it was made for, both limits hold (MJ7)
* MISSED as registered: cantilever and stool are 4.3 and 4.4 % stiffer than the triangles (4 % asked in both directions). Against triangles without size the cantilever is 0.9 and 0.6 % softer (MJ2b); the triangles of the stool come to no value
* Compliance is what the correction follows; frequency, buckling and stress are reported
* Local: the correction moves the surface that is there and opens no hole

Records: [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md). Code: `workflow/reshape.py:corrected`, `workflow/reshape.py:mechanics_of`, `workflow/reshape.py:mechanics_of_field`. Tests: `test_reshape.py`. Claims: `a_density_as_a_cad_solid`.

## G11: Parametric and differentiable CAD

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 3 | 3 | 3 | 0 | 0 | 2 | 8 | G5, G12, G14, G17, R |

**Came to light on the way.** A mesh with twelve cells around a hole misses a fifth of its largest stress: three of five parts that had been called right broke their limit in the other programs. A part is judged on meshes that become finer where the stress is high until it settles; at a sharp corner the answer says that there is no limit value. Differences over new meshes are no reference for the derivative by the thickness of a rib: the meshes scatter more. A study could end long before its optimum without a word, because thin cells held its steps back; it says now what its derivatives still promise. At the bound of a dimension a node beside a curved face got a speed out of its distance from the face, 764 mm per mm in one case, and with it a false derivative.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_cm4_against_new_meshes[bracket-rib]` in [GP_G11b_derivatives_by_dimensions](../foundations/prereg/GP_G11b_derivatives_by_dimensions.md), check corrected; `test_ps9_the_derivatives_promise_little_more[E]` in [GP_G11c_parts_by_dimensions](../foundations/prereg/GP_G11c_parts_by_dimensions.md), method fixed.

### G11.1 Parameters of a design

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.2

**To do.** Named parameters over CAD templates or FreeCAD documents, geometry that fails handled as a result.

**Criterion.** Snapshots give the same solid again (digest of its measures); failed geometry never stops a study.

**Found.** Dimensions with units, bounds, dependence and whole numbers; templates in Python and documents of FreeCAD answer the same questions with a part or with the reasons why there is none. The history keeps every question; the same numbers give the same fingerprint in another process.

**Missed or missing.**

* The same kernel is assumed; another version may number faces in another way
* Names of faces do not come through FreeCAD's shape: roles are found again by form and place

Records: [GP_G11a_parameters](../foundations/prereg/GP_G11a_parameters.md). Code: `cad/parameters.py:CadParameter`, `cad/parameters.py:TemplateDesign`, `cad/freecad.py:FreeCadDesign`, `cad/parameters.py:DesignHistory`. Tests: `test_part_parameters.py`. Claims: `dimensions_as_variables`.

### G11.2 Derivatives with respect to a CAD parameter

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G11.1

**To do.** Motion of the surface from the kernel by differences of the same face, motion of the nodes, adjoint of the state.

**Criterion.** Taylor remainders of second order; against differences with meshes of their own; a change of topology is noticed and refused.

**Found.** workflow.cad_motion gives every node the speed that a dimension gives its face, by a central difference of the surfaces and not of meshes; the discrete responses (volume, compliance, stress, frequencies, buckling factors) are differentiated along it with one adjoint each. Changes of topology within the step are refused with the name of the dimension.

**Missed or missing.**

* MISSED as registered: the rib of the bracket against five new meshes (11 % and 45 %, 5 % asked): the meshes scatter by more than the rib changes; against cells of the third degree 1.3 % (CM4b)
* Derivatives hold within one topology
* The mesh follows small changes; larger ones need a new mesh (the trust of the study)

Records: [GP_G11b_derivatives_by_dimensions](../foundations/prereg/GP_G11b_derivatives_by_dimensions.md). Code: `workflow/cad_motion.py:motions`, `optimization/shape_modes.py:ShapeFrequency`, `optimization/shape_modes.py:ShapeBuckling`. Tests: `test_cad_motion.py`. Claims: `dimensions_as_variables`.

### G11.3 Optimization of a CAD part

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G11.2

**To do.** Sizes, shapes and several parts under stress, frequency, buckling and life, with new meshes on the way.

**Criterion.** Five problems: constraints hold on the CAD solid calculated again by another program; the history is kept.

**Found.** workflow.part_study draws, meshes, differentiates and improves a part within a trust, then draws and meshes it again and judges it on meshes that are made finer where the stress is largest until it stays. Five problems (stress of two load cases, frequency, buckling, ten million turns, two solids) end within their limits, and Netgen and NGSolve agree on the final STEP files. At the end the study says what its derivatives still promise: at most 1.1 %.

**Missed or missing.**

* MISSED at first, fixed on 31 December 2026: problem E ended at ten rounds with 1.1 % that the derivatives still promised (1 % asked); it runs until it ends now, with nothing left
* Local minima; a lottery of forty designs stayed 5 and 47 % above two of the problems
* The first run ended with parts that were too light: one mesh with twelve cells around a hole shows four fifths of the stress there
* The second run ended before the optimum: steps that pull the mesh along are held back by thin cells
* One topology: no hole opens or closes

Records: [GP_G11c_parts_by_dimensions](../foundations/prereg/GP_G11c_parts_by_dimensions.md). Code: `workflow/part_study.py:PartStudy`, `workflow/part_study.py:PartValues`. Tests: `test_part_study.py`. Claims: `dimensions_as_variables`.

## G12: Uncertain geometry and manufacture

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 3 | 3 | 3 | 0 | 0 | 2 | 5 | G17, R |

**Came to light on the way.** An optimum does not lie on its limit exactly, and fewer parts break it than the first order says. Perry's formula with one amplitude is up to 8.3 % on the unsafe side for a random bow.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_rf5_strength_by_perrys_formula` in [GP_G12b_surface_fields](../foundations/prereg/GP_G12b_surface_fields.md), check corrected; `test_mk5_the_nominal_one_breaks_often` in [GP_G12c_makeable](../foundations/prereg/GP_G12c_makeable.md), check corrected.

### G12.1 Tolerances

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G11.1

**To do.** Radii, positions, thicknesses, gaps and misalignment with distributions, by sampling and by derivatives.

**Criterion.** Failure probability of closed forms within their interval; low-discrepancy points against plain ones, with the numbers.

**Found.** ISO grades and fits; a tolerance is a zone with a distribution inside of it; probabilities of missing a gap, a fit or a limit with exact intervals from points by lot or of low discrepancy; first-order spread and shares from derivatives by dimensions. A part that cannot be made within its tolerances counts as beyond every limit.

**Missed or missing.**

* The distributions are assumed; no shop was asked
* The grades follow the formulas of the standard within 16 %, which is its own rounding

Records: [GP_G12a_tolerances](../foundations/prereg/GP_G12a_tolerances.md). Code: `core/limits_and_fits.py:grade_width`, `workflow/tolerances.py:Tolerance`, `workflow/tolerances.py:through_tolerances`, `workflow/tolerances.py:first_order`. Tests: `test_tolerances.py`. Claims: `parts_within_their_tolerances`.

### G12.2 Surfaces that are not as drawn

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G12.1

**To do.** Random fields on the faces of a part with a given length and size.

**Criterion.** Covariance of the samples against the one asked for; effect on buckling against the known shapes.

**Found.** Random deviations with a correlation length on the faces of a mesh, through measured heights where there are any; covariances and eigenvalues as asked for. Bowed columns follow the closed form of their first four waves.

**Missed or missing.**

* MISSED: strength by Perry's formula with the first wave of a random bow, two of twelve columns 8.3 and 5.3 % weaker (4 % asked); with four waves it is right to 0.4 %
* Length and size of real deviations are not known here

Records: [GP_G12b_surface_fields](../foundations/prereg/GP_G12b_surface_fields.md). Code: `workflow/surface_fields.py:surface_field`, `workflow/surface_fields.py:SurfaceField`. Tests: `test_surface_fields.py`. Claims: none.

### G12.3 Designs that can be made

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G12.1

**To do.** Smallest radius and wall, reach of a tool, overhang, support volume, standard drills and screws.

**Criterion.** Closed forms; a robust design keeps its limit on fresh samples where the nominal one does not.

**Found.** Rules of a milling shop and of printing as findings with places and sizes; the next standard sheets and drills; margins in the study of a part from the spread that its tolerances give. Of 48 fresh parts of the nominal optimum 6 break the limit, of the one with a margin none, for 2.4 % more mass.

**Missed or missing.**

* MISSED as registered: the nominal optimum breaks its limit in 12.5 % of the parts, 20 % were expected; the tolerances foresee 19.9 % and 48 parts allow anything from 3 to 17 of them (MK5b)
* The numbers of the rules are defaults; no shop has seen the parts
* One part with four toleranced dimensions

Records: [GP_G12c_makeable](../foundations/prereg/GP_G12c_makeable.md). Code: `cad/makeable.py:shop_findings`, `cad/makeable.py:under_a_part`, `cad/makeable.py:to_standard_sizes`, `workflow/part_study.py:PartStudy`. Tests: `test_makeable.py`. Claims: `parts_within_their_tolerances`.

## G13: Results

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 1 | 1 | 1 | 0 | 0 | 0 | 3 | G14 |

**Came to light on the way.** A step that was refused stayed in the file of results as a step of zeros. ParaView's reader wants tensors as nine numbers in a row.

### G13.1 One place for results

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G9.4

**To do.** HDF5 with chunks and lazy reading.

**Criterion.** A result larger than the memory that is allowed is written and read by pieces; every field knows its model, mesh and unit.

**Found.** exchange.result_store holds fields at nodes, cells, points of integration, CAD faces, parts and the model over times, frequencies, modes, factors and load cases, real or complex, in chunks of an HDF5 file; it is written and read by pieces. Every field knows its mesh, unit and steps, the file its model, geometry, material, solver, assumptions, warnings and status. An .xdmf points into it for ParaView, and analysis files write it with output: {store: true}.

**Missed or missing.**

* ParaView and the FEM workbench of FreeCAD were not at hand: NOT VERIFIED
* One writer at a time; no writing from several processes
* Digests tell models apart, they do not protect against deceit

Records: [GP_G13a_result_store](../foundations/prereg/GP_G13a_result_store.md). Code: `exchange/result_store.py:ResultWriter`, `exchange/result_store.py:ResultFile`, `exchange/result_store.py:Origin`, `execution/stored_results.py:store_outcome`. Tests: `test_result_store.py`. Claims: none.

## G14: Digital thread

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 2 | 2 | 2 | 0 | 0 | 0 | 3 | nothing |

**Came to light on the way.** A changed byte in the record of an entry (its time, its duration) was not seen, since only the value had a digest; the record has one of its own now.

### G14.1 What depends on what

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G13.1, G11.1

**To do.** Steps with inputs, outputs and digests; what a change makes invalid.

**Criterion.** Every planted change makes exactly the steps after it invalid, and none before.

**Found.** workflow.thread builds a graph of sources and steps; the key of a step is the SHA-256 of its inputs and of its code (the function, every module it imports, workers and tables beside them, versions of packages). state() says after any change which steps are not true any more and why. workflow.part_thread is the chain of a CAD part in 14 steps from the file to the report, with everything in its record that the programme lists.

**Missed or missing.**

* Environment variables, the clock, programs outside of Python and files that a step opens by itself are not seen; a step can be told to run again
* Digests tell states apart; they do not protect against deceit

Records: [GP_G14a_thread](../foundations/prereg/GP_G14a_thread.md), [GP_G14b_part_thread](../foundations/prereg/GP_G14b_part_thread.md). Code: `core/code_digest.py:code_of`, `workflow/thread.py:DigitalThread`, `workflow/part_thread.py:part_thread`. Tests: `test_thread.py`, `test_part_thread.py`. Claims: `what_is_still_true`.

### G14.2 Reusing what is still true

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G14.1

**To do.** A store by digest of all inputs and versions.

**Criterion.** No stale result over all planted changes; time saved is measured.

**Found.** Results are kept by key as JSON with arrays, exact CAD shapes and files, never as pickled objects, and are used again only for the same key. A step whose new result equals the old one leaves what follows true. Damaged entries are noticed and calculated again; hostile ones are refused.

**Missed or missing.**

* The time saved belongs to one chain and one part (42 % of the time for ten changes)

Records: [GP_G14a_thread](../foundations/prereg/GP_G14a_thread.md), [GP_G14b_part_thread](../foundations/prereg/GP_G14b_part_thread.md). Code: `workflow/thread.py:ResultStore`, `workflow/thread.py:DigitalThread`. Tests: `test_thread.py`, `test_part_thread.py`. Claims: `what_is_still_true`.

## G15: Performance

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 2 | 2 | 2 | 0 | 0 | 1 | 5 | nothing |

**Came to light on the way.** What was slow was mostly our own and not the kernel's or the mesh program's: the form of a spline face was fitted three times over, points were looked for in every cell with Newton's method, and the facets of a mesh were sorted once for every face of the part, which came to light with a part of 945 faces.

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_tp5_measured_from_outside` in [GP_G15a_times](../foundations/prereg/GP_G15a_times.md), check corrected.

### G15.1 Time and memory from CAD to result

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G8.3, G10.3

**To do.** Measurements on foreign parts of growing size.

**Criterion.** Tables with machine, versions, threads, sizes and accuracy; the exponent of the growth.

**Found.** 17 stages from the file to a field on a second mesh, on 24 parts that others have drawn (3 to 720 faces, 17964 to 75231 unknowns), one thread, nothing beside it. 20 parts came to their end in both states of the library: 1562 s before and 537 s now. Most of it goes into contacts (28 %), carry a field (25 %), mesh report (21 %), walls (6 %). The steepest growth: carry a field with unknowns to the 1.67, contacts with faces of the file to the 1.57, walls with faces to the 1.39. The largest memory is 2.3 GB. From a density to a CAD solid of 477 to 945 faces: 20 to 108 s.

**Missed or missing.**

* MISSED: TP5, the system charges 0.82 and 0.84 of the clock to the two shortest parts (0.85 asked), 0.88 to 0.99 to the other 22: a wait of 0.6 to 2.2 s for the disk at the start (TP5b)
* 4 parts ran into the limit of 300 s before: Concrete block 14x39x19.step, Lac-Can-400ml-cap.step, LinearSlide-MGN9H.step, Sprocket ISO606 simplex 6x2,8 z17.step
* One machine with two shared cores; the exponents are straight lines through twenty parts and scatter
* No GPU

Records: [GP_G15a_times](../foundations/prereg/GP_G15a_times.md). Code: `execution/part_times.py:part_times`, `examples/geometry_program/times_of_parts.py:main`, `tests/toporlogy/_rebuild_cases.py:timed`. Tests: `test_faster_geometry.py`. Claims: none.

### G15.2 Faster where it counts

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G15.1

**To do.** The slowest step of G15.1, made faster.

**Criterion.** Same numbers, with the time before and after on the same machine.

**Found.** Before and after on the same machine, same answers: which form 100 spline faces have, 21.4 s and 1.1 s; which cells hold points, 23.2 s and 3.2 s; meshes with a set for every face, 5.7 s and 1.4 s. Contact with thousands of conditions, stresses of several load cases and parts of thin walls became faster on the way.

**Missed or missing.**

* Meshing by gmsh and the kernel's own work stay as slow as they are
* One thread; nothing splits one part over several processes

Records: [GP_G15b_faster](../foundations/prereg/GP_G15b_faster.md). Code: `cad/fitting.py:recognised`, `fem/mesh/locate.py:locate`, `fem/mesh/recovery.py:recover_stresses`. Tests: `test_faster_geometry.py`. Claims: none.

## G16: Verification

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 1 | 1 | 0 | 0 | 0 | 0 | 2 | nothing |

**Came to light on the way.** The matrix shows where only this library speaks for itself: decisions and conventions have no independent evidence, and measurements stand nowhere.

### G16.1 Levels of evidence

*Before* EXISTING_PARTIAL · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G2.4

**To do.** Matrix of tasks and levels, made from the claims and tests.

**Criterion.** Every task that is called verified has evidence of level 2 or higher; no measured data are claimed that are not there.

**Found.** Every task names its tests by the six levels of the programme; `validation_matrix.json` and the table of page 17 are worked out from that by a test, which refuses a verified engineering task without evidence of level 2 or higher. 15 entries stand at level 4 (another solver) and 14 at level 5 (a whole chain on a realistic part). Level 6 is empty: no measured data are at hand, and none are claimed. 35 checks missed their limits; all were closed on 31 December 2026, each with its reason in `docs/vv_kapanan.md`.

**Missed or missing.**

* No experiment: nothing in this programme is validated
* Most evidence of level 2 comes from two versions of one kernel

Records: [GP_G0_audit](../foundations/prereg/GP_G0_audit.md). Code: none. Tests: `test_geometry_program.py`. Claims: none.

## G17: Demonstrators

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 8 | 8 | 8 | 0 | 0 | 2 | 16 | nothing |

**Came to light on the way.** The demonstrators found more in the library than its tests had: bolts that held a part far outside of their bosses, with all programs in agreement (D7); a study of dimensions that ended before its optimum (D1); a stress smoothed over cells as large as a radius (D1); bearings beside the middle of their journals (D6); a long box whose middle surface came out in pieces (D2); a search that zigzagged where two buckling modes change places (D4); cells that Netgen had folded at small radii (D1).

**Registered checks that were missed** (why, and what holds now: [`docs/vv_kapanan.md`](../vv_kapanan.md); open ones: [`docs/vv_kutugu.md`](../vv_kutugu.md)): `test_gd3_target[d3_bolted_assembly-C11]` in [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), a limit that stays; `test_gd5_the_search_went_the_same_way[d1_satellite_bracket]` in [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), check corrected.

### G17.1 Satellite equipment bracket

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.2, G4.2, G11.3, G10.4

**To do.** As the programme writes it under D1.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** FreeCAD draws the bracket, its features are found in the STEP file, and six dimensions are improved under stress, stiffness and a frequency with the equipment: 142.5 g, 13 % less than one factor for all thicknesses gives. FreeCAD keeps the final document. The first run of the full size missed two of 13 targets; the library was repaired in two places, and the second run kept all.

**Missed or missing.**

* Static loads one after the other instead of a launch spectrum; no fatigue, no bolts as bodies
* Stress beside the holes is not judged

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G17b_second_opinion](../foundations/prereg/GP_G17b_second_opinion.md), [GP_G11c_parts_by_dimensions](../foundations/prereg/GP_G11c_parts_by_dimensions.md). Code: `examples/geometry_program/demos/d1_satellite_bracket.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `final_parts_by_another_program`.

### G17.2 Composite wing

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.2, G6.1, G6.2, G11.3

**To do.** As the programme writes it under D2.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** Six walls of a drawn wing are found and become shells with plies; six ply thicknesses keep a flutter speed and a deflection with 12 % less mass than even plies. All 13 targets kept in the first run of the full size, and the document has the final walls.

**Missed or missing.**

* No ribs, no buckling of the walls under the lift, no strength; plies of any thickness
* Air on a flat plate; no measured flutter speed

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G17f_wing_with_spars](../foundations/prereg/GP_G17f_wing_with_spars.md), [GP_G6b_middle_surfaces](../foundations/prereg/GP_G6b_middle_surfaces.md). Code: `examples/geometry_program/demos/d2_composite_wing.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `wings_as_a_design`.

### G17.3 Bolted assembly

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G8.2, G4.2

**To do.** As the programme writes it under D3.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** An assembly drawn by FreeCAD: its five pairs of touching planes and its two bolts are found, the bolts are tightened, and the angle is pulled with contact and friction. The tension of a bolt rises by 0.45 kN of 28; the thread lasts ten million turns, 0.14 million if the joint is tightened by feel, and the angle nine million. The first run of the full size missed two of 16 targets, one of them by a mistake in the calculation by hand; of the 17 of the second run one is missed.

**Missed or missing.**

* MISSED: C11, displacements in CalculiX with its own contact, tightened and pulled: largest difference over the largest: 0.06549 (at most 0.03); at the edge of the hole under the seats, where the pressure has no largest value
* No loosening, no embedding, no scatter of the preload
* Curves of fatigue from memory, for no measured part

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G17c_touching_parts](../foundations/prereg/GP_G17c_touching_parts.md), [GP_G8a_candidates](../foundations/prereg/GP_G8a_candidates.md). Code: `examples/geometry_program/demos/d3_bolted_assembly.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `parts_that_touch`.

### G17.4 Stiffened thin panel

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G6.1, G6.3

**To do.** As the programme writes it under D4.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** Skin and blades are found, joined as shells with solid ends, and buckle; deviations from the drawing cost 9 % of the load of the first yield at most. The final panel is 5 % lighter than one factor for both thicknesses gives. The first run of the full size missed one of 13 targets, because its search zigzagged; the second kept all.

**Missed or missing.**

* A deviation in the shape of the first mode, which is a bad shape and not the worst one
* Yielding ends the calculation; no crippling, no damage

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G17d_mixed_buckling](../foundations/prereg/GP_G17d_mixed_buckling.md), [GP_G17b_second_opinion](../foundations/prereg/GP_G17b_second_opinion.md). Code: `examples/geometry_program/demos/d4_stiffened_panel.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `final_parts_by_another_program`.

### G17.5 Sandwich panel and its sound

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G3.2, G11.1

**To do.** As the programme writes it under D5.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** Three layers are read from the drawing. With the same mass and the deflection at its limit the panel keeps back 10 dB more over the band. All 11 targets kept in the first run of the full size.

**Missed or missing.**

* Plane strain and a wave at a right angle
* The loss factor is a guess; no measured transmission loss

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G17e_stacks](../foundations/prereg/GP_G17e_stacks.md). Code: `examples/geometry_program/demos/d5_quiet_sandwich.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `final_parts_by_another_program`.

### G17.6 Shaft and bearings

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G6.2, G6.3, G8.1

**To do.** As the programme writes it under D6.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** Axis, sections and bearings are read from the drawing. The shaft turns as beams, as a solid and as both joined, is heated, and keeps 1.45 times its running speed. All 16 targets kept in the first run of the full size.

**Missed or missing.**

* Bearings are springs without cross-coupling
* No creep, no plasticity, no transients through a critical speed

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G17a_spinning_frame](../foundations/prereg/GP_G17a_spinning_frame.md), [GP_G6c_joined](../foundations/prereg/GP_G6c_joined.md). Code: `examples/geometry_program/demos/d6_shaft.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `rotating_structures`.

### G17.7 Topology-optimized part

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G10.5

**To do.** As the programme writes it under D7.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** A density becomes one valid solid of 1708 faces, FreeCAD keeps it, and other programs mesh and calculate it. It is 2.6 times as stiff as a plain arm of its mass. The first drawing held the part along bolts far outside of its bosses and kept every target; it was corrected, a target against a formula was added, and all 14 were kept.

**Missed or missing.**

* Linear, no fatigue of printed aluminium
* Bolts hold the walls of their holes completely; the camera is a load and no mass

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md), [GP_G17b_second_opinion](../foundations/prereg/GP_G17b_second_opinion.md). Code: `examples/geometry_program/demos/d7_topology.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `final_parts_by_another_program`.

### G17.8 Part that keeps its strength with its tolerances

*Before* MISSING · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G12.3, G11.3

**To do.** As the programme writes it under D8.

**Criterion.** Targets of its own, written before the first run; another program calculates the final CAD part; what was missed is said.

**Found.** Tolerances of four sizes, a form error and large deflections: half of the parts of the optimum without tolerances miss a limit, and none of 32 parts with a margin of three standard deviations, for 1.7 % more mass. All 11 targets kept in the first run of the full size.

**Missed or missing.**

* Distributions of the sizes are assumed
* No relaxation, no contact at the hook, no friction

Records: [GP_G17_demonstrators](../foundations/prereg/GP_G17_demonstrators.md), [GP_G12c_makeable](../foundations/prereg/GP_G12c_makeable.md), [GP_G17b_second_opinion](../foundations/prereg/GP_G17b_second_opinion.md). Code: `examples/geometry_program/demos/d8_robust_clip.py:run`. Tests: `test_geometry_demonstrators.py`. Claims: `final_parts_by_another_program`.

## R: Research

| Planned | Implemented | Independently verified | Partly | Not reached | Registered checks that were missed | Other limits | Needed by |
|---:|---:|---:|---:|---:|---:|---:|:---|
| 6 | 6 | 6 | 0 | 0 | 0 | 12 | nothing |

**Came to light on the way.** Others have closed most of R3: estimators with proofs for goals of linear elasticity came out in December 2025. Of eleven hypotheses four were falsified and two more for shells; the two that failed in R6 led to a third that held on ten new frames. The direct way to natural frequencies puts its shift far above the lowest squares of a slender part: a frame of 524 thousand unknowns was stopped after 18 minutes and some nine hundred solutions, and with a shift of its own it takes a minute. The default was not changed for that.

### R1 Error-controlled choice of solid, shell and beam

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G6.4

**To do.** Literature, question, falsifiable hypothesis, baseline, experiment, counterexamples.

**Criterion.** The registry has all its fields; known methods are not called new; a negative result is kept.

**Found.** A doubt read off the beam or shell model, against solids on parts and supports that it had never seen. R1-H1 held; R1-H2 and R1-H3 held for beams, falsified for shells. Against the rule of slenderness it gains for beams and nothing for shells.

**Missed or missing.**

* Fourteen families of straight parts, no holes, no stresses
* The weights are a fit and no theory; estimators with proofs exist for narrower problems

Records: [GP_G6d_idealization](../foundations/prereg/GP_G6d_idealization.md). Code: `examples/geometry_program/idealizations.py:one`, `workflow/idealize.py:expected`. Tests: `test_geometry_program.py`, `test_workflow_idealize.py`. Claims: `a_simpler_model_and_its_range`.

### R2 Reconstruction that keeps the mechanics

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G10.5

**To do.** Literature, question, falsifiable hypothesis, baseline, experiment, counterexamples.

**Criterion.** The registry has all its fields; known methods are not called new; a negative result is kept.

**Found.** What a solid of patches loses against the finished density, and what a correction gives back, on five designs and by two programs. R2-H1 falsified; R2-H2 falsified. A ring as thin as a patch that carries the whole load is the counterexample to the first one.

**Missed or missing.**

* Five small designs; compliance as the goal
* Known methods put together; nothing is claimed as new

Records: [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md). Code: `workflow/reshape.py:corrected`. Tests: `test_geometry_program.py`, `test_reshape.py`. Claims: `a_density_as_a_cad_solid`.

### R3 Simplifying geometry for a goal

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G5.3

**To do.** Literature, question, falsifiable hypothesis, baseline, experiment, counterexamples.

**Criterion.** The registry has all its fields; known methods are not called new; a negative result is kept.

**Found.** May a detail go? Eleven details of six parts and four goals each. R3-H1 held: the estimate orders the changes nearly as the resolved models do, the size of a detail hardly.

**Missed or missing.**

* Eleven details
* Estimators with proofs exist for the energy error and, since December 2025, for goals of linear elasticity; this one has no proof but for the work of the loads

Records: [GP_G5b_details](../foundations/prereg/GP_G5b_details.md). Code: `examples/geometry_program/research/details_by_size.py:judge`, `workflow/details.py:worth`. Tests: `test_geometry_program.py`, `test_workflow_details.py`. Claims: none.

### R4 Robust optimization of CAD parts

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G12.3

**To do.** Literature, question, falsifiable hypothesis, baseline, experiment, counterexamples.

**Criterion.** The registry has all its fields; known methods are not called new; a negative result is kept.

**Found.** Does the first order tell how many parts break a limit? R4-H1 held for one hanger with four toleranced dimensions.

**Missed or missing.**

* One part; 48 draws leave a wide interval (5 to 25 %)
* No gap in the literature is seen for the method

Records: [GP_G12c_makeable](../foundations/prereg/GP_G12c_makeable.md). Code: `workflow/tolerances.py:first_order`, `workflow/part_study.py:PartStudy`. Tests: `test_geometry_program.py`, `test_makeable.py`. Claims: `parts_within_their_tolerances`.

### R5 Derivatives through new meshes and new topology

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G11.2

**To do.** Literature, question, falsifiable hypothesis, baseline, experiment, counterexamples.

**Criterion.** The registry has all its fields; known methods are not called new; a negative result is kept.

**Found.** What a hole that closes does to the compliance: its derivative extrapolated and a finite estimate. R5-H1 held. The estimate was not built into an optimizer.

**Missed or missing.**

* One plate with one hole
* An optimizer over dimensions still cannot open or close a hole here

Records: [GP_G11b_derivatives_by_dimensions](../foundations/prereg/GP_G11b_derivatives_by_dimensions.md). Code: `examples/geometry_program/research/hole_that_closes.py:main`, `workflow/cad_motion.py:motions`. Tests: `test_geometry_program.py`, `test_cad_motion.py`. Claims: `dimensions_as_variables`.

### R6 Choice of models for large assemblies

*Before* RESEARCH_REQUIRED · *now* EXISTING_VERIFIED · *decision* PASS · *needs* G6.4, G8.3

**To do.** Literature, question, falsifiable hypothesis, baseline, experiment, counterexamples.

**Criterion.** The registry has all its fields; known methods are not called new; a negative result is kept.

**Found.** The error of a frame whose members are beams, from its members alone, on twice ten frames. R6-H1 falsified; R6-H2 falsified; R6-H3 held.

**Missed or missing.**

* Beams in the place of solids only; shells and larger assemblies were planned and left out
* Solid blocks at the corners, no bolts and no contact

Records: [GP_G6c_joined](../foundations/prereg/GP_G6c_joined.md), [GP_G6d_idealization](../foundations/prereg/GP_G6d_idealization.md). Code: `examples/geometry_program/research/error_of_a_frame.py:one`, `workflow/mixed.py:MixedPart`. Tests: `test_geometry_program.py`, `test_workflow_mixed.py`. Claims: none.
