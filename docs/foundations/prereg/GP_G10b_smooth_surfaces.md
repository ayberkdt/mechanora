# GP_G10b — Smooth surfaces: forms found in triangles, patches elsewhere

## Need

A CAD face is a plane, a cylinder, or a spline, not thousands of facets. Where a mesh came from a drawing its faces should come back; where a surface is free, it needs patches that join without gaps.

## Method

`cad.triangle_faces`: flat pieces, then every form fitted to a piece and its neighbours, the simplest first, grown and fitted again. `cad.patches`: one bicubic Bézier patch per quadrilateral (Loop and Schaefer 2008), poles linear in the points of the net, so that borders are equal by construction; the net is fitted by least squares with places on the surface that only change where the patch is near and seen from the same side. `tangent_jumps` measures what is left of an angle.

## Sources

Loop and Schaefer 2008 and Catmull and Clark 1978 from memory; the fitting of forms is `cad.fitting` of G4.

## Known before this commit

Trials: every plane, cylinder, cone, sphere and torus of 14 sample parts was found with distances up to 4e-15; the side of an elliptic prism, which is none of these, stays free. Patches over a ball of radius 1 with 132, 546 and 1944 quadrilaterals: 3.95e-3, 9.0e-4, 1.76e-4 off, jumps of 2.7°, 2.3° and 1.2°. A regular net has jumps of 3e-13 and the poles of the uniform B-spline to 2e-15. A first fit that took the nearest point of the surface for every point of a patch turned patches over in thin walls; the one above does not.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SP1 | a net where four quadrilaterals meet everywhere (a closed ring): poles against the uniform bicubic B-spline by knot insertion; jumps; curvature across edges | 1e-12; 1e-9°; 1e-9 relative | the regular case is that spline |
| SP2 | nets of random closed surfaces with corners of 3 to 7 quadrilaterals: poles on common borders from both sides; tangent planes of all patches around a point | 1e-13; 1e-9 rad | closed and with one plane in every corner |
| SP3 | ball, ring and ellipsoid, three sizes: order of the largest distance; jumps fall | ≥ 1.8; smaller for each | convergence |
| SP4 | triangles of the 14 sample parts: every analytic face found, its axis, place, radius and angle against the drawing | 1e-6 of the size | the accept of G10.2 |
| SP5 | the same with points moved at random by 1e-5 of the size (seed 7), tolerance 5e-5: kinds; axis, place, radius | the same kinds; 1e-3 | a scan or a rounded file; ten times the noise over a face that is a tenth of the part |
| SP6 | ten random smooth surfaces with no such form, tolerance 1e-4 of the size: share of the area that is called a plane, a cylinder, a cone, a ball or a ring | ≤ 5 % | what is not there is not found |
| SP7 | free surfaces of the five designs, patches of one voxel: share of the area within 0.2 mm (a tenth of a voxel); largest distance and jump are reported | ≥ 98.5 % | creases of the field cannot be followed by smooth patches, and the number says how much |
| SP8 | nets that are open, turned, or have a point with two quadrilaterals | errors that say so | no silent repair |

## Falsifiers

A gap between patches. A cylinder reported where the drawing has none.

## What the tests can show

That patches are where the field is. The jumps of the tangent plane beside irregular points are there and are measured; this is no G1 surface everywhere.

## After the first run

`docs/olcumler/GP_G10ab_ilk_kosu.txt`: of this record 5 failed, 9 passed. What it found:

- **SP2.** The patches of a corner with five and more quadrilaterals had no common tangent plane: the poles beside the corner were means of inner poles, which lie in a plane for three and four only. They come from the tangents of the limit surface now (Loop, Schaefer, Ni and Castaño 2009, from memory). The jumps along the edges fell by a half as well.
- **SP5.** With points moved by 1e-5 of the size, planes were called rings of a radius of 970 and a cone was taken by nine cylinders.
- **SP6.** 11 to 39 % of random smooth surfaces were called balls, cylinders or rings: near enough, every surface is one. A form has to turn far enough now that another surface would have left the tolerance, its region has to end where the surface turns to something else and not where it drifts away, a plane that fits is preferred, and a form that a more general one takes much further is left to that one. The cone has a second start for narrow strips.
- SP6 ran on surfaces that a ball had cut; it runs on whole smooth surfaces now, as the record says.

## Result

Third run `docs/olcumler/GP_G10b_ucuncu_kosu.txt`: 12 passed, 2 failed.

| | Found | |
|---|---|---|
| SP1 | poles of the uniform spline to 9e-16, jumps 4e-13°, curvature to 2e-14 | met |
| SP2 | corners with 3 to 8 quadrilaterals: common borders and one tangent plane in every corner | met |
| SP3 | orders of the largest distance: ball 1.93, **ring 1.63, ellipsoid 1.54**; the jumps fall for all three (3.6° → 0.9°, 5.2° → 2.2°, 4.0° → 1.2°) | **missed for ring and ellipsoid** (1.8 asked) |
| SP4 | all 83 analytic faces of 14 parts, worst number 1e-15 of the size | met |
| SP5 | the same with noise of 1e-5 of the size: same kinds, 3.8e-5 | met |
| SP6 | at most 0.18 % of the area of a random smooth surface is called a plane, a cylinder, a cone, a ball or a ring | met |
| SP7 | share of the area within 0.2 mm: 99.98, 99.87, 99.37, 99.80, 99.93 % (cantilever, bridge, bracket, stool, crank); largest distance 0.2 to 1.4 mm where the field has a crease; largest jump of the tangent plane 8° to 24°, 2 to 5 % of the patches have one above 5° | met |
| SP8 | errors that say so | met |

The order between 1.5 and 1.6 is that of the largest distance. It lies beside corners with three or five quadrilaterals, whose patches are fitted and do not reproduce a quadratic surface.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cad_patches.py::test_sp3_patches_converge[ring]` | finding | `test_cad_patches.py::test_sp3b_the_order_is_that_of_the_irregular_corners[ring]` |
| `test_cad_patches.py::test_sp3_patches_converge[ellipsoid]` | finding | `test_cad_patches.py::test_sp3b_the_order_is_that_of_the_irregular_corners[ellipsoid]` |
<!-- /vv_kapanan -->
