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
- **Handles of the bracket**, found after that run while its mechanics were prepared: at every size one handle more than the surface, so that the size went down to 2.19 mm and `same topology` stayed False. The circle of a boss touches the outline of its plane face at one vertex. The two wires are one border then, and `CadPart.handles` took them for two. It counts borders now (GT2 in `test_cad_geometry.py`: a plate and a rod whose circle touches its outline), and the bracket is right at 3 mm with 945 faces.
- **Specks.** Where the free surface only just reaches an exact face it can leave an island of any small size: 0.0076 mm² beside the hub of the crank with patches of 2 mm. gmsh does not follow the gap beside it. Islands and openings below (0.1 size)² are smoothed away now, by a bump of a fiftieth of the size in the free surface, and `report` counts them. A mesh that fails where two faces meet at a small angle is tried again with finer cells there (GP_G7f).

## Result

Second run `docs/olcumler/GP_G10c_ikinci_kosu.txt` (1 failed, 17 passed in 1545.73s (0:25:45)): one limit is missed. The five designs with patches of 3 mm (the stool 2.7) are one body each with the handles of the finished surface. Every face of a support or a load and every hole has its kind, axis, place and radius to 1e-9. FreeCAD reads each file as one valid solid with all its faces; gmsh and Netgen mesh it with the volume to 3.3e-05 and 2.8e-05.

- **RB6, stool: missed.** FreeCAD's volume is 2.1e-6 beside ours, 1e-6 is asked for; the other four are within 3.4e-7. FreeCAD takes the plain integration of the kernel. On the same file the kernel's own adaptive integration agrees with ours to 1.4e-11 (`test_rb6_why_the_stool_is_off`), so that the solid and the file are right and the judge is not. In the first run the stool had another surface with 895 faces, and 4.8e-9. The limit stays, and the check stays a missed one.
- **RB6 on 31 December 2026.** The finished surfaces have changed: they keep the edges of their boxes and the volume of their field ([GP_G10a](GP_G10a_dual_surface.md)). So the number of the bracket has changed as well, from below 3.4e-7 to 1.1e-6, and it misses the limit now. It is a property of the integration rule and not of the solid, as for the stool. So the two are checked by RB6b: FreeCAD's volume is that of the plain rule of the kernel to 1e-8, and the adaptive rule, on the solid read back from the file, agrees with ours to 1e-9. The other three keep RB6 with its limit.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_rebuild.py::test_rb6_other_programs_take_it[stool]` | finding | `test_rebuild.py::test_rb6b_the_plain_rule_of_freecad[stool]`<br>`test_rebuild.py::test_rb6_why_the_stool_is_off` |
<!-- /vv_kapanan -->
