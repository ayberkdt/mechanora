# What this programme does not show

What single tasks missed stands with them in the [master plan](00_MASTER_PLAN.md), and what became of every missed check in [`docs/vv_kapanan.md`](../vv_kapanan.md). This page is about what lies beyond the tasks.

## Evidence

* **Measurements.** None were made and none were found for these parts. Everything is verification: closed forms, other kernels, other programs. Nothing is validated, certified or cleared for use.
* **One kernel.** OpenCASCADE is behind our exact geometry, behind gmsh and Netgen, and behind FreeCAD. Two versions of it (8.0.1 and 7.6.3) and a few checks without any kernel stand against each other; no other kernel (Parasolid, ACIS) was at hand. An error that all versions share is not seen.
* **Supports and loads.** Another program is given the supports and loads of this library and cannot see that they are wrong. One demonstrator and one design of GP_G10d had bolts that held the part far outside of their bosses, with all programs in agreement, until a formula showed that no body can be so stiff. The other seven demonstrators were set beside formulas after that, and the parts of GP_G11c are held at plane ends; for the rest of the tasks this kind of mistake was not looked for separately.
* **One machine.** Linux, two cores, 8 GB, no GPU. Windows, macOS, CUDA and the server's own test runs were not seen by whoever wrote this.
* **Parts.** The foreign parts come from one library of FreeCAD, 171 files by lot. Most are small and prismatic. No drawing of a company was tried.

## Programs that were not run

* **FreeCAD** was built here from its source (1.1.4) with some workbenches left out, among them the one for finite elements. The packaged programs and later versions were not tried. The interface of the workbench was used without a screen only.
* **Abaqus, Nastran, Code_Aster, Ansys, ParaView, HyperMesh**: files for them are written from their published formats, and read back by CalculiX, pyNastran and VTK where these read them. The programs themselves were not run.

## Geometry

* Nothing repairs a part in secret, so some parts stay unsound: of 171 files 118 became a mesh at the first try, 20 more with finer cells where the mesh failed; the others end with a reason.
* Features are found by form. What a designer meant is not in a STEP file; candidates for bolts, contacts and supports have to be confirmed by a person.
* Semantic tolerances (PMI) are noticed and named, not used.
* The free surface of a rebuilt design is a net of patches without dimensions of its own. Where a member as thin as a patch carries the load the solid can lose stiffness, and volume, topology and distance do not show that; a calculation of the solid does ([page 12](12_CAD_RECONSTRUCTION.md)).

## Mechanics

* Mixed models of solids, shells and beams are linear. Beams warp, but the stresses that go with it are not in `stress`, and sizes of such sections have no derivatives. Near a joint a shell has no stress of the part over about one thickness.
* The doubt about a simpler model was fitted to parts with one held end and no holes. For frames of beams the error of the whole was within a factor of two of what the members say one by one, on ten frames ([page 19](19_RESEARCH_OPPORTUNITIES.md), R6), measured before beams could warp; shells, bolts and contact were not tried.
* The direct method for natural frequencies is slow for large slender parts, because its shift lies far above their lowest squares; `modes(..., shift=...)` helps.
* The largest stress at a sharp inner corner has no limit. Programs here say so where they notice it; a finer mesh is no answer there.
* Assemblies keep the partners that their faces have on the drawing. Loosening, embedding, wear and corrosion are nowhere.
* On the rim of the hole under a nut the pressure is 2 to 3 % of its largest value beside that of CalculiX, with cells of 5 mm as with cells of 2.8 mm; one cell further out it is below 0.5 %. The forces of the bolts agree within 0.7 %, single nodes on the rim are up to 3 µm apart (target C11 of D3, missed).
* Tolerances are given distributions. No shop was asked for its own.

## Licences

FreeCAD (LGPL-2.1-or-later) is started as a program of its own and never linked; the workbench in `freecad/` runs inside FreeCAD. OpenCASCADE and its Python binding (LGPL-2.1 with an exception; Apache-2.0) are optional extras that the user installs. gmsh 5.0.0 says GPL-2.0-or-later with an exception in its LICENSE file and AGPL-3.0-or-later in the metadata of its wheel; it runs in a process of its own, and nobody but the owner of this repository can decide what that means for giving the package to others ([ADR-007](adr/ADR-007_licences.md)). Netgen and NGSolve (LGPL-2.1), CalculiX (GPL-2.0) and pyNastran (BSD-3-Clause) are used for comparison only. No code of theirs was copied; foreign parts and input files stay outside of the repository.
