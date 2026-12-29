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
