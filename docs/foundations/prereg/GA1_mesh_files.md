# GA1 — meshes from files and to files (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. First slice of the round "geometry, mesh, boundary conditions, checks, YKN". Production code: `fem/mesh/files.py`; `fem/mesh/mesh.py` (named regions); `core/vtu.py` (quadratic cells). Tests: `tests/toporlogy/test_mesh_files.py`.

## Need

The solvers on general meshes accept only what `rectangle` and `box` produce. A part that somebody has meshed in gmsh or in an Abaqus preprocessor cannot be brought in, and a mesh of this library cannot be looked at with its named boundaries in another program. The search in the repository found no reader (`meshio`, `.inp`, `.msh`: only the subprocess of `post/verify.py` that hands arrays over).

## Method

Reader and writer for gmsh ASCII 2.2 and 4.1 (writer 2.2) and Abaqus `.inp`. Named groups become regions, facet sets and node sets; a facet of a group is looked up among the facets of the cells. A plane mesh loses its z; left-handed cells are turned and counted. No new dependency: `meshio` would add one and drops the facets' owners, which the loads need.

**Not read:** binary files, format 4.0, prisms, pyramids, 8-node quadrilaterals, 20- and 27-node bricks, shells, `*INCLUDE`, assemblies of several instances. Each is refused with a sentence.

## Known before this commit

The reference files were written by gmsh 5.0.0 (`tests/toporlogy/data/gmsh/write_with_gmsh.py`), with the areas and volumes that gmsh itself integrates. The reader has not been run on any of them, and the writer has not been run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| MF1 | fourteen files of gmsh (T3, T6, Q4, Q9, T4, T10, H8, two formats): number of cells and nodes; area or volume of the whole, of every region and of every named boundary, and what gmsh's names mean | equal; 1e-12 | gmsh writes 16 digits; both integrate the same polynomials exactly |
| MF2 | write and read, `.msh` and `.inp`, seven elements, with regions, facet sets, node sets: everything equal | bit for bit | shortest text that reads back to the same number |
| MF3 | a file in Abaqus form written by hand (sets with `GENERATE`, sets of sets, continued lines, comments, surfaces on elements and on sets, midside nodes in Abaqus order, one cell left-handed): sets, volume, outward area vector of the surface | exact; 1e-14 | small numbers |
| MF4 | a mesh from gmsh solved against the exact field: linear displacement on T6 with curved sides and on T10, pressure on a named boundary has the resultant of the closed formula | 1e-10; 1e-10 | patch test; condition number of a small mesh |
| MF5 | what gmsh reads from a file of this library (cells, volume, names), run where gmsh is installed; **otherwise NOT VERIFIED** | equal; 1e-12 | rounding, see MF1 ° |
| MF6 | `.vtu` with quadratic cells read by VTK: volume of the cells, position of the midside nodes; run where VTK is installed | 1e-12 | rounding, see MF1 ° |
| MF8 | the `.inp` file solved by CalculiX 2.21 (another team's code): T4, T10 and H8, a named node set held, pressure on a named surface; all displacements; run where `ccx` is installed; **otherwise NOT VERIFIED** | 1e-5 | the program prints seven digits; same elements and, for T10, the same four integration points |
| MF7 | refusals: mixed cells, Q8, shell, binary, unknown node, unknown set, facet of no cell, two regions, format 4.0, `*INCLUDE`, a point count that does not fit; a file without groups gives the entity names | — | — |
| MF9 | (added after the first run) the outward side of a curved facet at every quadrature point, on the two bores and on one side bent far into its triangle | sign everywhere; 1e-14 | see the result |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

## Result (2026-12-26)

First run: 9 passed, 32 failed, 1 skipped; log `docs/olcumler/ga1_ilk_kosu.txt`. Last run with gmsh 5.0.0, VTK and CalculiX 2.21 present: 43 of 43, `ga1_son_kosu.txt`.

| ID | Measured | |
|---|---|---|
| MF1 | cells, nodes, regions, names equal; areas and volumes to 1e-12 | **missed as registered** for the length and area of curved boundaries, see below |
| MF2 | bit for bit | passed |
| MF3 | volumes 8/6 and 16/6, area vectors to 1e-14 | passed |
| MF4 | patch test 1e-10; resultant on flat sides 1e-10 | **found a defect of the library**, see below |
| MF5 | gmsh opens the files, finds the names, volume 1e-12 | passed |
| MF6 | VTK places the points of T6, Q9, T10 and H8 to 1e-13 | passed |
| MF7 | — | passed |
| MF8 | T4 9.7e-8, T10 5.6e-8, H8 6.4e-8 of the largest displacement | passed; the first run stopped because a surface was written without its node set, which `*BOUNDARY` needs |

**A defect in existing code (MF4).** `kernels.facet_geometry` asked at every quadrature point whether the normal points away from the centroid of the cell. On a facet that bends into its cell the answer can be wrong. On the coarse T10 bore of the reference file 142 of 1350 points on 18 of 54 facets were turned over, and a unit pressure on the closed ring pushed sideways with 0.135 (diameter × length is 0.5). No message, no refusal. The side is now read once per facet from its vertices; straight facets give the same numbers as before, bit for bit. It concerns pressure, flux, Robin and interface terms on T6, Q9 and T10 meshes with coarse curved boundaries; the meshes in this repository that have curved facets are finer or convex, and their tests did not change.

**MF1: a reason that was wrong.** The length of a curved side is the integral of a root, not of a polynomial; no rule is exact, and gmsh's six-point value differed by 1.4e-6. Both sides now use twenty points and more and agree to 1e-9. Areas and volumes were right as registered.

**Twenty-two of the first failures were mistakes in the test file** (an attribute that does not exist, a permutation read backwards, an argument type of VTK, the wording of a message). One was a property of the data: gmsh's coarse T10 block has one cell with a negative Jacobian unless `Mesh.HighOrderOptimize` is set, and the library refuses it, as it should.
