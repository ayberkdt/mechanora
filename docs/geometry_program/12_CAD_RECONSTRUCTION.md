# From a finished design to a CAD part

Records: [GP_G10a](../foundations/prereg/GP_G10a_dual_surface.md), [GP_G10b](../foundations/prereg/GP_G10b_smooth_surfaces.md), [GP_G10c](../foundations/prereg/GP_G10c_solid_of_patches.md), [GP_G10d](../foundations/prereg/GP_G10d_judged_by_mechanics.md). Code: `post.dual_surface`, `cad.patches`, `cad.triangle_faces`, `cad.reconstruct`, `workflow.rebuild`, `workflow.reshape`.

```python
from toporlogy.post import Cut, Keep, finalize
from toporlogy.workflow.rebuild import rebuild
from toporlogy.workflow.reshape import Duty, corrected

res = finalize(domain, x, preserve=[Keep(...), Cut(...)])               # the density as a field, with the roles of the drawing
made = rebuild(res, size=3.0)                                           # one solid: smooth patches, exact planes and bores
made.part, made.regions["bolt 1"].faces, made.report                    # CadPart, faces of every role, what was done
better = corrected(res, Duty(("clamp",), {"tip": (("pad", (0, 0, -100.0)),)}, steel), size=3.0, cells=2.5)
better.first, better.best, better.history                               # judged on a new mesh after every step
```

## Steps

1. **A surface of quadrilaterals** from the field (dual contouring): planes and corners are met exactly, the distance is of second order, pieces and handles are counted. Forty random fields all gave closed surfaces.
2. **Where triangles came from a drawing**, planes, cylinders, cones, balls and rings are found again: every analytic face of 14 parts, their numbers to 1e-6 of the size, also with noise of 1e-5. On random free surfaces at most 5 % of the area is taken for such a form.
3. **Smooth patches** elsewhere: one bicubic patch for each quadrilateral, common borders by construction, one tangent plane in every corner. Beside corners of three, five and more quadrilaterals a small jump of the tangent plane remains, and it is measured.
4. **A solid**: patches sewn, the roles added, cut and drilled as exact solids, the volume of the design by the level of the field. Bodies and handles have to be those of the design, otherwise the patches are made smaller. Islands of exact faces below a hundredth of a patch are smoothed away and counted.
5. **Judged by mechanics**: compliance, the stress that a thousandth of the volume exceeds, the first frequency and the buckling factor, on the solid itself. The free surface then moves by its energy density at equal volume; a step without a gain is taken back.

## Five designs, two programs

Patches of 3 mm, one and a half voxels. *Lost*: compliance times volume against the triangles of the field. *Patches*: against patches of 2 mm. *Corrected*: compliance after at most five rounds, at equal volume. Frequencies in Hz, buckling factors and stresses in MPa before → after.

| Design | Faces | Size | Lost | Patches | Corrected | First frequency | Buckling | Stress |
|---|---:|---:|---:|---:|---:|---|---|---|
| cantilever | 560 | 3 | -4.3 % | -0.4 % | -14.9 % | 1939 → 1948 | 273 → 290 | 76 → 44 |
| bridge | 757 | 3 | -2.8 % | -0.1 % | -9.2 % | 6790 → 7501 | 752 → 1054 | 18 → 18 |
| bracket | 945 | 3 | +50.3 % | +22.1 % | -74.8 % | 48014 → 46464 | 1217 → 2095 | 12 → 4 |
| stool | 860 | 2.7 | -4.4 % | -0.2 % | -19.5 % | 4454 → 5474 | 382 → 528 | 53 → 36 |
| crank | 477 | 3 | +0.5 % | +1.1 % | -12.3 % | 1828 → 1916 | 199 → 180 | 28 → 24 |

Netgen meshed the STEP file of every one of the ten solids and NGSolve calculated it: compliances within 0.65 %, first frequencies within 0.52 %. The correction gives 9.2 to 74.8 %, and the other program sees the same.

The buckling factors are printed and not judged. These are bulky parts, and a factor of 200 to 2000 belongs to a wrinkle beside a load on a mesh that does not resolve it: for the bracket without its correction this library finds 1636 and NGSolve 1217 (its row holds the two numbers of NGSolve, because the factors of the corrected bracket, 404 thousand unknowns, do not fit into 8 GB here). Only the order of size may be used, which says that none of the five is near its buckling load.

**The bracket loses a third of its stiffness to its patches**, although its volume, its topology and the distance of its surface are right. Its load goes into a lug around the bore, a ring with a wall of 3 mm, as thick as a patch; 62 % of the energy on its free surface lies there, on 15 % of it. How far the free material reaches around this ring decides the stiffness, and patches round the edge of that material off. Smaller patches help (2 mm: 23 % softer than the field instead of 50 %), and the correction puts material there: the compliance falls to a quarter, far below that of the design. So a rebuilt part has to be calculated, and not only measured, before it is called good. The other four lose at most 1.2 % to their patches; two of them are more than 4 % stiffer than the triangles of their field, which are chords and lose volume.

## Limits

* The patches are no features. Nobody can change a radius of the free surface in a CAD program; exact planes and bores can be used as references there.
* Five small designs. Compliance is what the correction follows; frequency, buckling and stress are measured, not steered.
* Missed limits, kept as failed checks: what the patches of the bracket cost, and two designs that are more than 4 % stiffer than their triangles; the order of the distance on a ball (1.885, asked 1.9); three of 38 788 and one of 149 028 quadrilaterals of random fields that look against the slope of the field (none asked); the number of faces of the stool, whose thin walls need small cells; the order of the largest distance of patches on a ring and an ellipsoid (1.63 and 1.54, asked 1.8).
* No surface is G1 everywhere; where a crease of the field runs through a patch it is rounded.
