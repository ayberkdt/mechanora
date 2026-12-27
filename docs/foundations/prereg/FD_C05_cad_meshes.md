# C05: solids of CAD files, and cells whose size changes from place to place

Task C05 of `docs/foundation_plan/plan/02_WORK_PACKAGES`, gate G2. Base commit `f5c07af`.

## Need

The audit of 26 December 2026 for C05: drawings have graded triangles, free solids have tetrahedra of one size only, a wall that the mesh loses is noticed by its volume alone, and gmsh is never called for a part. A part from a CAD program can be analysed only after somebody has meshed it elsewhere. The plan asks for a "Gmsh adapter, local size map, boundary labels, interfaces, curvature, thin features, quadratic surface mapping", with gmsh optional and no CAD kernel of our own.

## Method

- `part: {type: step, path: …}` reads a STEP file with OpenCASCADE through gmsh, in a process of its own (`fem/mesh/cad.py`, `_cad_worker.py`, the pattern of `post/verify.py`). The faces are `face1`, `face2`, … (`analyse FILE --check` lists them with kind, area and centre), `names` gives them names. Bodies are regions and share the nodes where they touch. The file knows its own unit; the analysis gets the lengths in the unit of its file.
- `mesh: {program: gmsh}` does the same for a solid of boxes, balls, cylinders, cones and tori.
- Sizes: `size` at most, `near` named faces, `arc` on curved ones, and the size field of the refinement (`solve.error`), taken at the nodes of the last mesh. Curved T10 cells; one that turns inside out gets straight edges.
- A mesh is refused when a face has no cells, when the area of a face or the volume of a body is wrong by more than 2 % (T4: and what straight edges miss), or when cells are inside out.
- `check_mesh` says when a part of the surface lies over a wall that is one cell thick.
- Without gmsh nothing changes; a file that asks for it says what to install.

## Known before this commit

The new example `cad_bracket.yaml` was run; so was a plate with a hole made of shapes, with cells of one size (17 940 cells, 85 356 unknowns, 2.5 % estimated error) and with graded ones (4 086, 21 669, 2.9 %). A first version of the example named the wrong faces: a pin that pressed along its bore gave forces of 1e6 times the load with a note. `ElasticModel.bearing` refuses that now, and what was a note for smaller deviations is a warning. No volume, area, stress or displacement was compared with a known value.

## Checks

`tests/toporlogy/test_cad_meshes.py`; the files are made by `_step_maker.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| CM1 | Volumes of nine solids against closed forms, and the area of every face against the kernel: T10 with arcs of 30° | 1e-3; 2e-3 | a parabola through three points of an arc of 30° leaves it by 2e-4 of the radius, twice that in a volume; the area adds the direction |
| CM2 | The same in T4 with arcs of 15° | 1.3 % | twelve or more straight edges on a circle: 1 − sin θ/θ = 1.14 % |
| CM3 | Every facet of the boundary belongs to one face; corners and middles of the edges lie on the planes, cylinders and spheres they belong to; the surface closes (∮ x·n dS = 3 V) | 1e-6 of the size; 1e-9 | the tolerance of the kernel is 1e-7; the last is an identity of the mesh |
| CM4 | Two bodies: volumes, one piece, the face between them has cells on both sides | 1e-3 | as CM1 |
| CM5 | The same file in millimetres, metres and inches; a file that says metre is 1000 times as large | same cells; 1e-12 | only a factor |
| CM6 | Sizes: edges at a face that `near` names, their growth with the distance, the turn of the edges on a bore | 1.6 times what was asked for | gmsh aims at the size in the mean, edges scatter by about half |
| CM7 | Refinement of a plate with a hole to an estimated error of 3 %: reached; displacement against a run to 1 %; unknowns against cells of one size | 0.5 %; at most a third | the energy error squared is 0.1 %; the uniform mesh needs the small size everywhere |
| CM8 | An eighth of a hollow sphere under inner pressure (Lamé): displacement and hoop stress at the inside, T10 of 2 at a radius of 10 | 0.5 %; 2 % | GA3 measured such values for cells of the own mesher |
| CM9 | A sheet of 1 in cells of 5: volume and surface are there, and the finding names the wall and its thickness; in cells of 0.4 there is none. A block with a wall of 1 on it in cells of 5 has the wall; the own mesher refuses the same part | 1e-9 for the volume; as said | plane faces are exact; the plan: no wall is lost in silence |
| CM10 | A mesh that lacks a face, one with a wrong volume, one with cells inside out: refused with the place; a T10 cell that is turned over by one middle node gets straight edges | as said | deliberately bad meshes |
| CM11 | Solids of shapes by gmsh and by this library: volume, area of a named face, displacement of a loaded part | 1 % | two meshers, one part |
| CM12 | Mistakes: no file, no STEP file, surfaces only, numbers and names of faces that do not exist, `near` for cells of one size, a shape that gmsh is not asked to build, too many cells, a kernel that hangs, no gmsh; a pin along its bore | as said, with the place | the rule of this file format |
| CM13 | The example: verdicts, the list of faces, the program in `results.json` | as said | the example |

Before and after: the numbers of the older examples but for the new finding.

**Falsifiers.** A solid of CM1 that is accepted with a volume wrong by more than 2 %. CM9 without a word about the wall. CM5 with another number of cells.

## What the tests can show

That the solid of the file is the one that is meshed, with its faces, bodies and unit, that sizes go where they are asked for, and that this pays in unknowns. Nothing about files of other CAD programs: all files here were written by the same kernel that reads them, since none could be fetched from here.

## Not here

Repair of bad geometry, features that should be left out, layers through a thin wall, p-refinement, hexahedra, IGES and native CAD formats, meshing in parallel.
