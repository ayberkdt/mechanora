# FD_O03: black and white designs on general meshes, and the part they stand for

Plan item O03 (general mesh black-white topology and manufacturing). Branch `foundation/g5`.

## Need

A design by densities on a general mesh ended as a list of numbers between 0 and 1. No projection, no smallest wall, no outline: nobody could calculate or make it. For voxel designs all of that existed (`post/pipeline.py`, `optimization/robust.py`).

## What was there

Filter, elasticity, volume, stress, buckling and frequency on general meshes (`mesh_study.py`, `mesh_responses.py`); the projection and its continuation, which work cell by cell; the robust formulation with an eroded and a dilated design, for grids only (it refused a mesh); the measurement of walls and gaps on a picture (`lengthscale.py`); connected pieces of a mesh, counted through common nodes.

## Method

**The cut** (`fem/mesh/cutting.py`). A mesh of triangles or tetrahedra is cut along the surface where a field is zero. Vertices near it move onto it, if the faces they belong to allow that; the crossed cells are filled by the few ways in which a plane cuts a simplex, squares between two cells by the diagonal through their lowest number. New nodes lie on the surface, cells of second degree get curved faces, the names of the old faces are kept. Two pieces that touch in a point only are two pieces.

**The design.** The filter can count cells by their size (`by_volume`). `RobustSet` takes the filtered field of a mesh, and `dilated_volume` counts by size there; radius and thresholds come from the wanted size as on grids, for a cone that many cells sample. From a file: `robust`, `schedule`, link `heaviside_projection`, objective `robust_compliance`, constraint `dilated_volume`.

**The part** (`optimization/returned_part.py`, post step `returned_part`). The outline is where the filtered field has the threshold's value. The file's supports, loads and limits are put on the new mesh by their names; all its cells are full. Volume, compliance, limits, energy error, largest stress, thinnest wall and narrowest gap are those of the part.

## Sources

Moving vertices onto the surface: Labelle and Shewchuk 2007 (parts read; their proof is for a lattice, not for a given mesh). Prisms by the lowest number: Dompierre and others 1999 (**not read**, from memory; the test checks every order). The robust formulation: as in `robust.py`.

## Known before this commit

Written after studies, not blind. Seen: a disc of radius 0.7 in triangles, area −9.3e-3, −2.9e-3, −6.5e-4 with straight and −8.7e-6, −7.4e-7, −4.1e-8 with curved cells on 10², 20², 40² squares; a ball in tetrahedra, volume −1.4e-3, −6.8e-5, −7.9e-6 on 6³, 12³, 20³ cubes (that found two faults: cells with all vertices on the surface, and vertices that could not be moved). Half a beam 60 × 20 with walls of 2.4: on 90 × 30 squares the part has a compliance of 198.6 (densities 198.9), 49.8 % of the space, nothing grey inside, thinnest wall 2.8, narrowest gap 2.0; on 80 × 27 cells of triangles 194.7 (191.2), 50.3 %, 2.8 and 1.65. The example file: 167.8, +2.0 %, 2.04 and 2.04. Not yet run: everything else below.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| CU1 | disc and ball: area, volume and surface, straight and curved cells | orders ≥ 1.8 and ≥ 3 | chords and parabolas on a circle (2 and 4; the meshes are irregular) |
| CU2 | 40 random fields on distorted meshes in 2-D and 3-D, without moving vertices: volume of the part against the closed form of the part of a simplex where a linear function is positive | 1e-12 | the same set |
| CU2 | with moving, every mesh: `validate_mesh` finds nothing, no cell is turned over, Σ n dS = 0, the named faces and the new ones make up the boundary | 1e-12 of the surface | a gap or an overlap would show |
| CU2 | shape number of the worst cell of the 40 | above 0.02 | there is no proof; below it the solution suffers |
| CU3 | faces: area of each named face of a box after the cut against the closed form on the face | 1e-12 without moving | the same formula in one dimension less |
| CU4 | linear displacements on a cut mesh, T6 and T10 with curved faces | 1e-10 | patch test |
| CU5 | two discs that touch in a vertex: pieces; `one`, `largest`, `all`; an empty part | 2; refused, half the area, all; refused | two equal discs |
| BW1 | a step in the density on cells whose size changes 4 : 1 there: filtered value at the step | by volume within 0.03 of 1/2; without it off by more than 0.1 | the first moment of the cone |
| BW2 | robust compliance and dilated volume on a mesh, derivative by the design | 1e-6 | the plan |
| BW3 | half a beam on squares and on drawn triangles of two sizes, the same walls of 2.4: grey inside; volume of the part; pieces | below 5 %; at most 2 % above the limit; one | the plan; the threshold fixes no volume |
| BW3 | the same: compliances of the two parts; their common area over their joint area | within 4 %; above 0.85 | two local optima of one problem |
| BW3 | thinnest wall and narrowest gap, first percentile of the area | above 2.4 less one cell | a nominal size, one cell more or less (`robust.py`) |
| BW4 | the part of BW3 in CalculiX: displacement at the load | 1e-3 | the same mesh |
| BW5 | the drawn hook with a hole for a pin and a ring to keep | the ring is there, the load finds the pin, one piece, limit of the volume holds within 2 % | the volume as in BW3 |
| BW6 | cantilever in space on hexahedra, walls of 3 cells: grey inside, one piece, volume, compliance against the densities | below 5 %; one; 3 %; 10 % | coarse cells |
| BW7 | the example from the file: exit code 0; with `within` so small that the volume misses its limit: exit code 1; wrong keys | named errors | |

## Falsifiers

A part whose compliance is much lower than that of its densities (then material was made up). A wall that is thinner than the limit in the middle of the part. A design that changes with the grading of the mesh.

## What the tests can show

That the outline, the volume and the numbers belong together. Not that the part can be made: supports, tools and residual stresses are not in it.

## Not here

Overhang on general meshes. Connectivity as a constraint on general meshes (pieces are counted at the end). Smoothing of the outline beyond the filter. STEP files of the outline.

## Added after the first run, before its own first run

The fields of CU2 were negative everywhere on some meshes; they now are positive at half of the nodes. The cut without moved vertices stopped when none was near (a fault of the code). BW2 had cells wider than its load. BW5 measured the ring with a circle that cuts cells; it counts the ring's own cells now. BW6 as registered found no connected design in 90 and in 150 iterations, also with a larger volume and with GCMMA: the compliance of the eroded design jumps by powers of ten when the projection sharpens. On the way the solver called a matrix singular that is not: the right sides of a load case whose weight in the soft maximum was 1e-310. They are scaled now (`fem/mesh/linear.py`).

| ID | Check | Limit | Reason |
|---|---|---|---|
| BW6, projected | the same box, 40 % of its volume, filter of 2.5 cells, plain projection: grey inside, one piece, volume, compliance against the densities | below 5 %; one; 3 %; 10 % | as BW6; the thinnest wall is measured, not promised |
| BW6, projected | compliance | below 20 | seen in a study: 13.1, so not blind |
| BW8 | a right side of 1e-310 and one of 1e-250 beside an ordinary one | 1e-8 of the solution for the scaled ones | denormal numbers have few digits |

The median of the fields of CU2 is the value of one node, so that a cell of 1e-9 of its size was cut off there and dropped, as it should be; the fields are shifted by 0.0137 for the comparison with the closed form. BW5 looks for the middles of the ring's cells in the part, because the vertices between the ring and the rest are moved at the end.

The reasons of CU5 and BW5 were missing in the registered table and were filled in when the slice was closed; no limit was touched.

## Result

Runs: `docs/olcumler/fd_o03_ilk_kosu.txt` (four), with the corrections and additions above. No limit was changed.

| ID | Measured | Verdict |
|---|---|---|
| CU1 | orders 1.97 (T3), 3.96 (T6), 2.06 (T4), 4.2 (T10); a ball on 16³ cubes 1.9e-5 with curved faces | met |
| CU2 | volume 2.6e-13 and 2.8e-13; closed to 3e-16; `validate_mesh` finds nothing on any of the 40; worst shape number 0.22 in the plane, 0.050 in space | met after the corrections |
| CU3 | 8e-16 and 1.1e-13 | met |
| CU4 | 7e-16, 2e-15 | met |
| CU5 | as said | met |
| BW1 | by volume 0.500; by number 0.80 | met |
| BW2 | 9e-10, 3e-13 | met |
| BW3 | grey inside 0 and 0; volume 0.498 and 0.501 of the limit 0.5; one piece each; compliances 164.77 and 164.34 (0.26 % apart); common area 0.920 of the joint one; walls 2.8 and 2.8, gaps 2.4 and 2.33 (first percentile), smallest 2.15 and 2.04 | met |
| BW4 | displacement 3.0e-7, stress 1.5e-7 | met |
| BW5 | the whole ring is there, all 36 edges of the pin, volume 0.4000 | met after the correction of the test |
| BW6 | walls of three cells in space: no connected design | missed |
| BW6, projected | grey inside 0, one piece, 39.1 % of the volume, compliance 12.95 against 13.04 of the densities; thinnest wall 1.4 cells, half of the volume thicker than 2 | met |
| BW7 | the example converges, exit code 0; with the outline at 0.4 the part has 55 % of the space, exit code 1; named errors | met |
| BW8 | 6e-15 | met |

**Falsifiers.** None spoke. The part of the triangles has a compliance 2.6 % above that of its densities, the one of the squares 0.2 % below.

**State of O03.** The criteria of the plan are met in the plane: nothing grey inside, walls and gaps measured on the returned part, one piece, limits calculated again on it, and by another program. In space the same holds for a projected design whose walls are measured but not controlled. NOT VERIFIED: whether such a part can be made; supports and tools are not modelled on general meshes.

## 31 December 2026: BW6 with walls of three cells

The eroded design was cut each time the sharpness of the projection was doubled: its compliance went from 33 to 10⁶, and grey cells no longer showed the way back. `robust_continuation` has a `factor` now. With 1.25 every 10 iterations, and no new start of the optimiser at such a small step, the four criteria of BW6 hold: nothing grey inside, one piece, 39.6 % of the volume, the part 5.6 % stiffer than the densities say. Four ways of small steps (1.1 to 1.25 every 6 to 20 iterations) end between 22.6 and 24.1; the start from the projected design ended badly. The test had also asked for a compliance below 20, a number that this page gives to the projected design alone.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_black_and_white.py::test_bw6_in_space[walls]` | check corrected | `test_black_and_white.py::test_bw6b_walls_of_three_cells` |
<!-- /vv_kapanan -->
