# GP_G10a — Surfaces of quadrilaterals from a design

## Need

A finished density leaves the library as some ten thousand triangles. Corners and edges that are exact in the field are cut off between the points of a grid, no smooth surface can be laid over triangles that small, and nobody has tabulated what each step from the field to a surface changes.

## Method

`post.dual_surface`: dual contouring. A point per piece of surface in every cell, by least squares from the tangent planes at the crossings (Ju et al. 2002); a quadrilateral around every edge of the grid that is crossed. Undecided faces are decided by the saddle (Nielson and Hamann 1991), and the other way where the surface would touch itself (Wenger 2013). `evened` moves the points along the surface. `surface_topology` counts pieces, handles, and edges and points that are not those of a surface.

## Sources

All three from memory, none read again.

## Known before this commit

Trials: a ball of radius 1 with cells of 0.4, 0.2 and 0.1 is off by 4.7e-2, 1.2e-2 and 3.0e-3; a box is exact; a bored box has one handle. A gyroid in a ball: closed with cells of 0.4 and below, 12 and 6 crowded edges with cells of 0.6 and 0.5, where its walls are thinner than two cells. Twenty random fields (seeds 0 to 19): 18 closed with cells of 1.0, all with 0.5 and 0.25. The five designs of `tests/toporlogy/_designs.py` with cells of half a voxel: volume within 0.54 %, distance 0.014 to 0.034 mm on the root of the mean square, the topology of the triangles for four of them; the stool has walls of 0.8 mm and gets a handle too many with cells of 1 mm. The triangles have 0.018 to 0.020 mm and up to 0.42 % less volume.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| DS1 | ball and ellipsoid with four sizes of cells: largest distance of the points, order between the last two | ≥ 1.9 | second order |
| DS2 | a turned box and a turned wedge: rank 3 at every corner, distance of these points from the corners; volume | 1e-9; 1e-9 | planes are met exactly |
| DS3 | plate with k holes, hollow box, two links of a chain: pieces, handles, volume to second order | equal; 1 % | closed forms |
| DS4 | forty random smooth fields (seeds 100 to 139) with cells of 0.5 and 0.25: open edges, pinched points, turned quadrilaterals; closed surfaces | 0; ≥ 39 of 40 at 0.5, 40 at 0.25 | what makes a surface |
| DS5 | the five designs, triangles of `finalize` beside quadrilaterals with cells of a half, a third or a quarter of a voxel, the first with the right topology: volume against counting on a grid of 0.2 mm; distance (root of the mean square); wall that 1 % of the area is below; number of faces | 0.6 % for both; 0.05 mm for both; within 1 mm of each other; at least 2.5 times fewer faces than triangles | half a voxel is 1 mm; the design knows nothing finer |
| DS6 | the shape reaches the box, no surface in the box, a field with NaN, a size of zero; cells too large for two sheets | errors that say so; `closed` is False or the pieces differ, nothing is hidden | no surface that only looks right |

## Falsifiers

A surface with holes that says it is closed. An edge of the drawing that is rounded.

## What the tests can show

That the surface is that of the field. Whether the field is the design was measured by `post` before.

## After the first run

`docs/olcumler/GP_G10ab_ilk_kosu.txt`: of this record 5 failed, 7 passed. What it found:

- **DS2.** One corner of the turned box was 0.037 off and the volume 0.43 % too small. The grid can miss a face that is in a cell, and the tip of a corner can lie in a cell that no crossed edge touches. `_look_again` asks the field around the point for more planes, counts planes with one normal once, gives a corner to the cell in which it lies, and to the nearest neighbour if that cell has no point.
- While this was tried: beside an edge of the shape a difference quotient takes both faces, and the search for a crossing ran into its limit of 12 rounds where the field is flat on one side. Both are repaired.
- **DS4.** The field of the test had a sharp edge where a ball cut it, while the record says smooth fields. The ball is a smooth term now.

**A criterion that was wrong.** DS2 asked for the volume of turned bodies to 1e-9. A turned edge passes through cells that no edge of the grid tells of, and between the points on both sides of such a cell it is cut by a chord, whatever the method does with its points: the volume can only be right to second order. DS2 now asks for the volume to 1e-9 of boxes along the axes at any place (ten of them), and of forty turned boxes (seeds 100 to 139) for 95 % of the corners to 1e-9 and an order of the volume of at least 1.6. The wedge was left out: it is the same case.

## Result

Second run `docs/olcumler/GP_G10ab_ikinci_kosu.txt`; the four missed limits have tests of their own since then (strict expected failures).

| | Found | |
|---|---|---|
| DS1 | ellipsoid: order 1.94, largest distance 1.1e-3 with cells of 0.05; **ball: order 1.885** from 2.47e-3 to 6.7e-4 | **missed for the ball** |
| DS2 | boxes along the axes to 1e-9; forty turned boxes: 318 of 320 corners to 1e-9, order of the volume 1.67 | met |
| DS3 | plates with 1 to 3 holes, hollow box, two links: pieces and handles; volumes within 0.17 % | met |
| DS4 | all forty random fields give closed surfaces with cells of 0.5 and of 0.25, without an open edge or a pinched point; **3 of 38 788 and 1 of 149 028 quadrilaterals look against the slope of the field** | **missed: none was asked for** |
| DS5 | see the table; **the stool has 34 862 quadrilaterals for 70 012 triangles** | **missed for the stool** (2.5 times fewer asked) |
| DS6 | errors that say so; a surface that is not closed says it | met |

Five designs, triangles of `finalize` / quadrilaterals:

| Design | Cells (mm) | Faces | Volume (%) | Distance, rms (mm) | Largest distance (mm) | Wall that 1 % of the area is below (mm) |
|---|---:|---|---|---|---|---|
| cantilever | 0.99 | 58 968 / 7 260 | −0.41 / −0.14 | 0.020 / 0.020 | 0.24 / 0.33 | 1.52 / 1.19 |
| bridge | 0.99 | 70 216 / 8 726 | −0.16 / −0.08 | 0.018 / 0.017 | 0.44 / 0.25 | 3.00 / 2.98 |
| bracket | 0.99 | 88 184 / 10 904 | −0.11 / −0.23 | 0.020 / 0.024 | 0.42 / 1.20 | 0.77 / 1.46 |
| stool | 0.50 | 70 012 / 34 862 | −0.28 / −0.09 | 0.018 / 0.010 | 0.36 / 0.65 | 0.62 / 0.58 |
| crank | 0.99 | 54 920 / 6 854 | −0.17 / −0.09 | 0.020 / 0.016 | 0.41 / 0.42 | 2.01 / 2.24 |

Pieces and handles are the same for both. The stool has walls of 0.6 mm; only cells of a quarter of a voxel give it the right number of handles. The largest distances lie where a feature is smaller than a cell.

## 31 December 2026: DS4

Four quadrilaterals of 187 816 looked into the material, because their point of least squares lay on the wrong side of a neighbour. Such points go back to the mean of their crossings, and if need be to that of their neighbours; the report says how many. None looks inwards now, on both grids.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_dual_surface.py::test_ds1_second_order[axes0]` | check corrected | `test_dual_surface.py::test_ds1b_second_order[ball-axes0]`, `[egg-axes1]` |
| `test_dual_surface.py::test_ds4_no_quadrilateral_looks_inwards[0.5]` | method fixed | itself |
| `test_dual_surface.py::test_ds4_no_quadrilateral_looks_inwards[0.25]` | method fixed | itself |
| `test_dual_surface.py::test_ds5_fewer_faces_of_the_stool` | finding | `test_dual_surface.py::test_ds5b_the_stool_has_walls_thinner_than_the_cells` |
<!-- /vv_kapanan -->
