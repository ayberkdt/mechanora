# Verification and validation

## Six levels of evidence

| Level | What counts | What does not |
|---:|:---|:---|
| 1 | geometric identities, closed forms, invariance under motions | a value that the same code gave yesterday |
| 2 | another CAD kernel or version, another program for meshes, a reader without a kernel | the same call from another place |
| 3 | mechanics: closed forms, patch tests, rates, conservation of force, moment and energy | one mesh |
| 4 | another solver on the same model (CalculiX, NGSolve, scikit-fem) | our solver with other settings |
| 5 | a whole chain on a realistic part, with an independent calculation at its end | a picture |
| 6 | measurements with their source and scatter | numbers that somebody computed |

No measurement is at hand for any part of this programme. Level 6 stays empty, and nothing is called validated.

## Rules

* Limits are committed before the first run that counts (`docs/foundations/prereg/GP_*.md`). What had been seen before is written there. A limit that was missed stays as a strict expected failure with an entry in `docs/vv_kutugu.json`; it is changed only when it was wrong as mathematics, and the change is written down. On 31 December 2026 the last of them was closed: what was asked for, what was measured, why, and the tests that stand there today are in [`docs/vv_kapanan.md`](../vv_kapanan.md).
* A limit belongs to a method and a part. There is no common percentage.
* An agreement of OpenCASCADE 8.0.1 with 7.6.3 (FreeCAD) is an agreement of two versions of one kernel. It finds errors of ours; it does not find errors of theirs.

## Tasks and levels

The number of tests behind each task by level; the names are in `validation_matrix.json`.

<!-- written by tests/toporlogy/test_geometry_program.py -->

| Task | 1 | 2 | 3 | 4 | 5 | 6 | Decision |
|:---|---:|---:|---:|---:|---:|---:|:---|
| G0.1 Audit of geometry, CAD, meshes and exchange |  |  |  |  |  |  | PASS |
| G0.2 Decisions: kernel, layers, optional packages, licences |  |  |  |  |  |  | PASS |
| G1.1 Exact kernel as an optional package | 1 | 1 |  |  |  |  | PASS |
| G1.2 Canonical topology: vertex, edge, wire, face, shell, solid | 1 | 1 |  |  |  |  | PASS |
| G1.3 Measures and queries on exact geometry | 1 | 1 |  |  |  |  | PARTIAL |
| G1.4 From exact to approximate, with the error | 1 | 1 |  |  |  |  | PASS |
| G2.1 Reading STEP with assemblies, names, units and placements | 1 | 1 |  |  |  |  | PASS |
| G2.2 Writing CAD and surface files | 1 | 2 |  |  |  |  | PASS |
| G2.3 What is wrong with a file | 1 | 1 |  |  |  |  | PASS |
| G2.4 Round trips and other readers | 1 | 2 |  |  |  |  | PARTIAL |
| G2.5 Files that others have drawn |  | 1 |  |  |  |  | PASS |
| G3.1 FreeCAD without its window | 1 | 1 |  |  |  |  | PASS |
| G3.2 Parameters of a FreeCAD document as design variables | 1 | 1 |  |  |  |  | PASS |
| G3.3 Faces that are found again | 1 | 1 |  |  |  |  | PASS |
| G3.4 A workbench in FreeCAD | 1 |  |  | 1 |  |  | PASS |
| G3.5 Exchange in both directions | 1 | 1 |  |  |  |  | PASS |
| G3.6 Looking into an FCStd file before opening it |  | 2 |  |  |  |  | PASS |
| G4.1 How faces meet | 2 | 1 |  |  |  |  | PASS |
| G4.2 Holes, shafts and hollow sections | 2 | 1 |  |  |  |  | PASS |
| G4.3 Fillets, chamfers, slots, pockets, bosses and ribs | 2 | 1 |  |  |  |  | PASS |
| G4.4 Thin walls, flanges and patterns | 2 | 1 |  |  |  |  | PASS |
| G4.5 What a feature may mean | 1 | 1 |  |  |  |  | PASS |
| G5.1 Repairs that are written down | 2 | 1 |  |  |  |  | PASS |
| G5.2 Leaving details out | 1 | 1 | 1 |  |  |  | PASS |
| G5.3 What a detail is worth: a budget of errors | 1 |  | 1 |  |  |  | PASS |
| G6.1 Middle surfaces of thin parts | 1 | 1 | 1 |  |  |  | PASS |
| G6.2 Axes and sections of slender parts | 1 | 1 | 1 |  |  |  | PASS |
| G6.3 Solids, shells and beams in one model | 1 |  | 1 |  |  |  | PASS |
| G6.4 The simplest model that is good enough |  |  | 1 |  | 1 |  | PASS |
| G7.1 Meshes of several kinds of cells | 1 | 1 | 1 |  |  |  | PASS |
| G7.2 Cell sizes from the geometry | 1 | 1 | 1 |  |  |  | PARTIAL |
| G7.3 Cells that follow a direction | 1 |  | 1 |  |  |  | PASS |
| G7.4 Fields from mesh to mesh | 1 |  | 1 |  |  |  | PASS |
| G7.5 A report on the quality of a mesh | 1 | 1 |  |  |  |  | PASS |
| G8.1 Assemblies: parts, places, masses | 1 | 1 |  |  |  |  | PASS |
| G8.2 Which faces may touch | 1 |  |  |  | 1 |  | PASS |
| G8.3 From an assembly to its vibration |  | 1 | 1 |  | 1 |  | PASS |
| G9.1 One description of an engineering model | 1 |  | 1 | 1 |  |  | PASS |
| G9.2 Abaqus and CalculiX input files | 1 |  |  | 1 |  |  | PASS |
| G9.3 Nastran bulk data | 1 | 1 |  | 1 |  |  | PASS |
| G9.4 Results and meshes for other programs | 1 | 1 |  |  |  |  | PASS |
| G10.1 Surfaces of a design | 1 | 1 |  |  |  |  | PASS |
| G10.2 Smooth surfaces | 1 | 1 |  |  |  |  | PASS |
| G10.3 A solid that CAD takes | 1 | 1 |  |  |  |  | PASS |
| G10.4 Faces that must not change | 1 | 1 |  |  |  |  | PASS |
| G10.5 A reconstruction judged by its mechanics | 1 |  |  | 1 |  |  | PASS |
| G11.1 Parameters of a design | 1 | 1 |  |  |  |  | PASS |
| G11.2 Derivatives with respect to a CAD parameter | 1 | 1 | 1 |  |  |  | PASS |
| G11.3 Optimization of a CAD part |  |  | 1 | 1 | 1 |  | PASS |
| G12.1 Tolerances | 1 | 1 | 1 |  |  |  | PASS |
| G12.2 Surfaces that are not as drawn | 1 | 1 | 1 |  |  |  | PASS |
| G12.3 Designs that can be made | 1 |  | 1 |  |  |  | PASS |
| G13.1 One place for results | 1 | 1 | 1 |  |  |  | PASS |
| G14.1 What depends on what | 1 |  |  |  | 1 |  | PASS |
| G14.2 Reusing what is still true | 1 |  |  |  | 1 |  | PASS |
| G15.1 Time and memory from CAD to result | 1 | 1 |  |  |  |  | PASS |
| G15.2 Faster where it counts | 1 | 1 |  |  |  |  | PASS |
| G16.1 Levels of evidence |  |  |  |  |  |  | PASS |
| G17.1 Satellite equipment bracket |  |  |  | 1 | 1 |  | PASS |
| G17.2 Composite wing |  |  |  | 1 | 1 |  | PASS |
| G17.3 Bolted assembly |  |  |  | 1 | 1 |  | PASS |
| G17.4 Stiffened thin panel |  |  |  | 1 | 1 |  | PASS |
| G17.5 Sandwich panel and its sound |  |  |  | 1 | 1 |  | PASS |
| G17.6 Shaft and bearings |  |  |  | 1 | 1 |  | PASS |
| G17.7 Topology-optimized part |  |  |  | 1 | 1 |  | PASS |
| G17.8 Part that keeps its strength with its tolerances |  |  |  | 1 | 1 |  | PASS |
| R1 Error-controlled choice of solid, shell and beam |  |  | 1 |  |  |  | PASS |
| R2 Reconstruction that keeps the mechanics |  |  |  | 1 |  |  | PASS |
| R3 Simplifying geometry for a goal |  |  | 1 |  |  |  | PASS |
| R4 Robust optimization of CAD parts |  |  | 1 |  |  |  | PASS |
| R5 Derivatives through new meshes and new topology |  |  | 1 |  |  |  | PASS |
| R6 Choice of models for large assemblies |  |  | 1 |  |  |  | PASS |

<!-- end of the written part -->
