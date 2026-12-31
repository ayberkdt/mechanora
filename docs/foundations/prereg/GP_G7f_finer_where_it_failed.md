# GP_G7f — Finer cells where a mesh has failed

## Need

27 of the 171 parts of others that were read for GP_G2 were sound solids and did not become a mesh, and a rebuilt crank with patches of 2 mm did not either. The mesh program says in most of these cases where it failed. The user was left to find a size that works for the whole part.

## Method

`fem.mesh.cad.FailedAt` carries the place that gmsh names ("overlapping facets … near", "intersect at point"), the place of a cell that is inside out, or the face whose area is wrong. `workflow.meshing.mesh_part` asks again with a quarter of the size there, a quarter of that if it fails at the same place again, up to `again` times (5). What was asked for in addition stands in `plan`. Nothing of the geometry is changed, and all checks of the finished mesh stay as they were.

## Sources

None. That a gap has to be followed by edges whose bow is smaller than the gap is plain geometry.

## Known before this commit

Trials on the 27 parts with an earlier state of this code: with straight cells 7 became a mesh at once (the check of small faces has changed since GP_G2) and 20 with finer cells at up to 4 places; with curved cells 7 and 17. What is left: files whose solids gmsh cuts into other faces, a group of facets without cells, a nameless failure of a surface, more than 200 000 cells. The checks AG1 to AG4 passed in a trial; a first version of AG1 with two bores beside each other did not fail at all, because chords inside a bore move away from each other.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| AG1 | a ring whose bore leaves a wall of 0.02 or 0.005 mm in the middle of an edge: refused without another try, and the place lies where it is thin; with it a mesh with the volume π (R² − r²) h, cells where it is thick as large as before | 2 %; median edge above 1 mm | what `cad_mesh` allows of a curved mesh; the rest of the part does not pay |
| AG2 | a square frame around a bore, straight cells: refused for the area of a face, then a mesh | 6.5 % of the volume | what `cad_mesh` allows straight edges |
| AG3 | a part that was a mesh before: the same nodes and cells, no entry in the plan | equal | nothing changes where nothing failed |
| AG4 | a mesh program that always fails: as many tries as asked for, each at a quarter of the size, then the error | 3 further tries | it has to end somewhere |
| AG5 | the 27 parts of others (`examples/geometry_program/foreign_meshes.py`): how many are a mesh with straight and with curved cells, their volumes; a reason for each of the others | at least 15 of 27 for each; 5 % | half and a little more; a limit below the trial, since cells inside out are tried again now, too |

## Falsifiers

A mesh that is accepted with a wrong area or volume. A part that was a mesh before and is none now.

## What the tests can show

That a failure at a place is often cured there. Not that every sound part becomes a mesh.

## Result

`docs/olcumler/GP_G7f_G17f_ilk_kosu.txt`: all checks met at the first run that counts.

| | Found |
|---|---|
| AG1 | walls of 0.02 and 0.005 mm: refused at (9.55, 2.89, 2.50) and (9.48, 3.15, 0.83), where the ring is thin; a mesh after one and three smaller sizes, volume 0.94 % and 0.49 % off, edges of 3.2 mm where the ring is thick |
| AG2 | the frame: area of a face 11.8 % off, a mesh after two sizes at its two faces |
| AG3, AG4 | equal; three further tries and the error |
| AG5 | 27 parts of others: 20 are a mesh with straight cells (7 at once), 16 with curved ones (7 at once); volumes within 3.0 % and 0.18 % |

**What is still no mesh** (`docs/geometry_program/meshed_again.json`): one part asks for more than 200 000 cells at every size; in three gmsh sees other faces than the kernel that wrote the file; in one a group of facets belongs to no cell; one surface fails without a place; one has cells without a volume in a wall that is nothing; two push buttons keep a wrong area on a face of 4.5 mm² after five sizes; two parts ran out of the memory that was left on the machine while other measurements ran.

A place that fails is not always the only one: the crank of GP_G10d with patches of 2 mm needed two.

## Added later

AG6 (no limit was registered; the numbers are those of the first failure). The bridge of GP_G10d with patches of 2 mm was refused after its mesh was made: "the mesh program counts the faces in another order (face 349)". The order was right. gmsh gave 1.3808 mm² for a spline face with a cut border, 1.4 % less than the kernel, whose integral has a bound, and its centre was 0.012 mm away in a part of 80 mm. A face now counts as the same one if its centre lies within a thousandth of the part and its area within a tenth, or as before within a hundredth of both; and the areas of a mesh are compared with those of the kernel, not with gmsh's own. No part that was accepted before is refused by this, and two faces that are exchanged still are.
