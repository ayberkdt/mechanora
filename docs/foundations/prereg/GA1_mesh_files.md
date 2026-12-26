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
| MF5 | what gmsh reads from a file of this library (cells, volume, names), run where gmsh is installed; **otherwise NOT VERIFIED** | equal; 1e-12 | as MF1 |
| MF6 | `.vtu` with quadratic cells read by VTK: volume of the cells, position of the midside nodes; run where VTK is installed | 1e-12 | as MF1 |
| MF8 | the `.inp` file solved by CalculiX 2.21 (another team's code): T4, T10 and H8, a named node set held, pressure on a named surface; all displacements; run where `ccx` is installed; **otherwise NOT VERIFIED** | 1e-5 | the program prints seven digits; same elements and, for T10, the same four integration points |
| MF7 | refusals: mixed cells, Q8, shell, binary, unknown node, unknown set, facet of no cell, two regions, format 4.0, `*INCLUDE`, a point count that does not fit; a file without groups gives the entity names | — | — |
