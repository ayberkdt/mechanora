# GP_G10c — A CAD solid with the faces of the drawing

## Need

What `post` finishes can be printed but not dimensioned: a bore is a ring of triangles, and no CAD program can put a tolerance on it. The free surface needs faces that CAD programs take, and everything that must not change needs its plane or its cylinder.

## Method

`cad.reconstruct`: the patches are sewn into a shell and a solid; roles are solids by formula, and the kernel cuts to the envelope, adds and drills. `workflow.rebuild`: the free field is followed a little beyond the envelope and rounded off there; the grid of the patches has the planes of the envelope between its points, so that patches are cut in halves; the level of the field gives the solid the volume of the design; bodies and handles have to be those of the finished surface, otherwise the size is made smaller. Every side of a role has a name and a list of faces.

## Sources

None beyond those of GP_G10a and GP_G10b.

## Known before this commit

Trials: 192 patches of a ball: volume 4188.707 for 4188.790; with a plate, a floor and a bore the exact faces have differences of 0.0. The five designs with patches of 3 mm (one and a half voxels): one body each, no finding but short edges and splinters, 477 to 945 faces, volume within 0.06 %, load faces with the area of the drawing to nine digits. The stool has four handles too many at 3 mm and is right at 2.7 mm. Two ways that failed: moving the free surface away from planes that it nearly touches folded the patches; drawing the outline of a pad on the finished solid gave four overlapping solids, so that the pad is added after the cut to the envelope now. A grid that does not know the planes of the envelope gave 46 faces below 0.1 mm² on the cantilever, the aligned one 6.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| RB1 | a ball, a ring and a body with three handles, all of patches: closed, one solid, handles, no error by `examine`; volume | equal; 2e-3 | what the kernel takes, at a second order distance |
| RB2 | the ball with plate, floor and bore: kind, axis, place and radius of the exact faces; area of the floor's disc and of the bore against closed forms | 1e-9; 3e-3 | borders of these faces are where the patches are |
| RB3 | the five designs, patches of 3 mm: no error or warning by `examine`, one body, handles of the finished surface; volume against counting | equal; 3e-3 | the volume that was asked for is measured on a coarser grid |
| RB4 | every region of a support or load and every hole of the five designs: there; kind, axis, place, radius; area of the plane ones | 1e-9; 1e-9 relative | the accept of G10.4 |
| RB5 | the holes: all the way around, as long as the boss at least | 1e-6 | a hole is a hole |
| RB6 | each solid through STEP into FreeCAD: one solid, valid by its check, volume; meshed by gmsh (T10) and by Netgen: volume | 1e-6; 1e-3 | the accept of G10.3 |
| RB7 | an envelope on a grid, an unknown region, a volume out of reach, open patches | errors that say so | no silent repair |

## Falsifiers

A bore whose axis is not that of the drawing. A solid that another program refuses.

## What the tests can show

That the solid is one, that it has the drawing's faces and the design's volume. What it does under load is the matter of GP_G10d.

## After the first run

`docs/olcumler/GP_G10c_ilk_kosu.txt`: 1 failed, 17 passed (33 minutes). All limits are met but for one design:

- **RB3, bracket.** The upper boss touches the envelope from inside along a line, and the kernel leaves this line in the plane face as an edge that borders nothing. The solid was right but did not count as closed, and the size was made smaller four times for nothing. `with_exact_faces` takes such edges out now.

