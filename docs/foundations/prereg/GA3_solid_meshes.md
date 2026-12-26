# GA3 — solid meshes: swept drawings, tetrahedra inside a shape, more shapes (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `fem/mesh/solid.py`, `fem/mesh/stuffing.py`, `solids.py`, `core/drawing.py` (the drawing, taken out of `fem/mesh/planar.py`, with an exact signed distance). Tests: `tests/toporlogy/test_solid_meshes.py`, `tests/toporlogy/test_solids.py`.

## Need

Solids can be meshed as boxes only. The result of an optimization and an STL file become tetrahedra through gmsh alone; without it the re-analysis is NOT VERIFIED. Shapes cannot be turned, mirrored, grown or blended, and an STL cannot be combined with a cylinder.

## Method

**Swept meshes:** a plane mesh pushed up in layers (each layer with its own regions, so that plates with bosses and stepped shafts come from one drawing) or turned about an axis; prisms cut by the smallest node number.

**Tetrahedra inside a shape:** isosurface stuffing on the uniform body-centred lattice with the authors' safe thresholds; midside nodes on the surface.

**Shapes:** rotation, reflection, scaling, patterns, offsets, walls, smooth transitions, torus, cone, swept profiles, and closed triangle surfaces with signs from angle-weighted normals.

**Considered and not used:** Delaunay tetrahedra (slivers need an optimiser and exact predicates), advancing front, an octree lattice (graded cells; the uniform one is enough for parts of moderate size and the solver of GA6 takes the unknowns).

**Limits, stated in the code:** stuffing cuts sharp edges off by about a cell; walls thinner than a cell get holes, and a mesh that has lost more than 10 % of the volume is refused. The thresholds are proven for the uniform lattice; `fit` stretches it by a few percent.

## Known before this commit

Balls, a block with a bore and four swept drawings were meshed and their volumes and angles printed: T10 volumes to 2e-6 for a ball with 16 cells across, dihedral angles 18.8 to 138°. The first names of the free faces (`bottom`, `top`) collided with names of drawings; they are now `lower` and `upper`. **Not run before this commit:** every test below; nothing has been solved on these meshes; the triangle surface and most shapes have never been evaluated.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| SM1 | swept meshes (T3, T6, Q4): volume from the plane area, conforming, the free facets are the named ones, a plate with a boss and a pocket in three layers: volumes, step faces | 1e-12; exact | plane area times height |
| SM2 | turned meshes: volume of the T4 and H8 bodies against the polygon formula; T10 order in the angle step; full and part of a turn, with and without the axis; nodes on the surface | 1e-12; order 4 ± 0.4; 1e-14 | n-gon instead of a circle: factor sin(δ)/δ; curved edges as in GA2 |
| SM3 | linear displacement (patch test) on swept, turned and stuffed meshes, T4, T10, H8 | 1e-10 | isoparametric cells hold it |
| SM4 | 60 random bodies (boxes, balls, cylinders, tori, joined, cut, turned): conforming; the boundary is closed; every boundary node on the surface; dihedral angles | exact; 1e-6 h; 9.32° to 161.64° on the uniform lattice, 8° to 163° with `fit` | the theorem; `fit` stretches by up to a factor 1.5 at two cells |
| SM5 | volume of a ball: order with the size for T4 and T10 | 2 ± 0.3; above 3 | chords; T10 surfaces are not aligned with anything |
| SM6 | thick sphere under pressure inside against Lamé, T10: displacement on both surfaces | 0.5 % at 5 cells through the wall | quadratic cells |
| SM7 | shapes: distance against a dense sample of the surface (exact ones), signs, no pair of 20 000 points violates the distance bound, volume | 2 × sample spacing; 1 + 1e-9; 1 % of a voxel count | definition of the interface |
| SM8 | triangle surfaces: against the exact box and ball, and against brute force over all triangles with the winding number for five random concave surfaces | 1e-12; 1e-10 | rounding: closed shapes; sums over all triangles for the winding number ° |
| SM9 | refusals: bricks on the axis, a drawing across it, wrong cells, thin wall, no box, open surface | — | — |
| SM10 | `Outline.sdf` against a dense sample for drawings with arcs, slots and holes | as SM7 | definition of the interface, see SM7 ° |
| SM11 | (added after the first run) edges and corners after the stuffing (`fem/mesh/creases.py`): four bodies with plane faces, turned against the lattice: facets on a face, volume; the round edges of a cylinder with T10; 24 random bodies: conforming, cells, nodes on the surface | more than 98.5 %; 1e-3; 2e-4; shape number 0.12 | faces that the mesh must meet; the smallest shape number that the method accepts |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

## Result (2026-12-26)

First run: 47 passed, 13 failed; log `docs/olcumler/ga3_ilk_kosu.txt`. Last run: all of `test_solids.py` and `test_solid_meshes.py`, slow ones included, `ga3_son_kosu.txt`; the fast ones also with the oldest supported versions.

| ID | Measured | |
|---|---|---|
| SM1, SM2, SM3 | volumes 1e-12, T10 order 4, patch test 1e-10 | passed; the midside nodes of a named line were missing in T10 and are there now |
| SM4 | 60 random bodies, angles inside the proven bounds, `sharp=None` | passed |
| SM5 | T4 order 2, T10 above 3 (three sizes; single pairs scatter with the position on the lattice) | limit kept, evaluated over three sizes |
| SM6 | displacement of the thick sphere within 0.2 % with five cells through the wall | **failed at first by 45 %**, see below |
| SM7, SM8, SM10 | distances, bounds, signs, volumes | **found three defects**, see below |
| SM9 | — | passed |
| SM11 | four turned bodies with plane faces: more than 98.5 % of the facets on a face (before: 82 to 94 %), volumes to 1e-3 (before: 0.5 to 2 %); round edges with T10: volume 1.9e-4 at eight cells across | added after the first run |

**SM6 showed what cut edges cost.** In an octant of the sphere the facets along the edges between the sphere and the symmetry planes lay on neither; they were not named, the pressure missed 27 % of its area, and the displacement was wrong by 45 %. Stuffing without edges is therefore not usable for parts, and the slice grew by `fem/mesh/creases.py`: nodes are moved onto the edges and corners, flat cells are taken out, and every change of the cells is checked by itself and undone if it does not fit. On twelve test bodies it closes all edges in eleven and leaves two of about 270 crossing element edges in one. The angle bounds of the theorem do not hold next to these edges; the measured smallest dihedral angles are 6.5 to 28°.

**Defects of the first version found by SM7, SM8, SM10:** the inside test of a drawing was wrong for points exactly on the chord of an arc; the sign of a triangle surface was wrong at corners where cut triangles meet uncut ones (weights of corners and edges did not match); and the distance of a triangle surface jumped between its exact and its approximate branch, so that it broke the bound that voxels rely on. It is now exact up to a band and constant beyond.

**What it costs.** The stuffing itself makes 27 000 cells in 0.2 s; the edges take 0.7 to 5 s for bodies of 4 000 to 22 000 cells.
