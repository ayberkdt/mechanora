# GA12 — every shape in a file (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `configuration/components/geometry.py` (shape types), `configuration/drawings.py` (`loop`, `loops`, `drawn`), `configuration/registry.py` (a parameter may bring its own check). Tests: `tests/toporlogy/test_shapes_in_files.py`.

## Need

The shapes of GA3 and GA8 (cones, tori, swept and turned drawings, triangle surfaces, copies, walls, blends) could be used from Python only. A file knew boxes, balls, cylinders and prisms, so that a flange with six holes took eight entries and a nozzle could not be written at all.

## Method

Fifteen shape types more, usable wherever a file takes shapes: solid parts and named faces of analyses, voxel domains and regions of studies. `cone`, `torus`, `drawing` (plane), `extruded`, `revolved`, `surface` (STL); made from other shapes: `moved`, `turned`, `mirrored`, `scaled`, `repeated`, `grown`, `hollow`, `blended`, `group`. Drawings are checked while the file is read, so that their mistakes appear together with all others, and are kept as plain numbers in the resolved file.

**Limits:** a drawing inside a shape has no named sides and no regions; faces of a solid are named by shapes. A relative path to an STL file starts at the analysis file; in a study it starts at the working directory, as for the existing domain `stl`.

## Known before this commit

One flange (drawing with a hole, cone, bore, six holes by `repeated`) was meshed and solved once: 15 264 cells, two of them nearly flat. Its volume was not looked at. **Not run before this commit:** the test file.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| SF1 | every new type from a file against the same object made in Python, at 4 000 random points | equal | the same code behind it |
| SF2 | lengths with units inside drawings, paths, holes and vectors | 1e-12 | conversion |
| SF3 | four mistakes in one file: all four are told, each with its place | exact | — |
| SF4 | flange from a file: volume of the mesh against the formula; force at the support against stress times area; `where: {set, z}` takes the part of a named face at that height | 0.5 %; 1e-9 of the sum of the loads on the mesh, 1 % of the exact one | T10 with 4 mm at holes of 6 mm |
| SF5 | voxel domain of a drawing with an arc and a hole; of a block with a row of holes: volume | 1 % | partial volumes at 40 cells across |
| SF6 | reading the resolved form again gives the same shape | equal | run folders keep it |
| SF7 | STL beside the analysis file is found; a missing one is named | exact | — |
