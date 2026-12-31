# GP_G11b — Derivatives by a dimension of a CAD part

## Need

An optimizer that asks for thirty dimensions cannot draw, mesh and solve sixty times for every step, and differences between two meshes are noise. The kernel gives no derivatives.

## Method

`workflow.cad_motion`: the speed of a face along its normal is a central difference of the *surfaces* (nearest points of the same face of the part drawn with a little more and a little less), a node on an edge follows two faces, the inside follows elastically. With this motion the discrete derivative is that of `optimization.shape` (weak form differentiated by the nodes, one adjoint for each response). New: `optimization.shape_modes` for natural frequencies and buckling factors, where the eigenvalue is a quotient that its own shape makes stationary, and the stresses in the geometric stiffness come back through the adjoint. A part whose faces or neighbours change within the step raises `TopologyChanged`.

What is exact and what is not: the derivative of the discrete response along the motion is exact to rounding. The motion has the error of the difference of surfaces, second order in the step. The derivative of the *true* response differs from that of the discrete one by the mesh.

## Sources

Derivatives of eigenvalues and of functionals by the boundary: from memory, standard. Checked by CM1 to CM6.

## Known before this commit

Trial on a plate with a hole and two roundings: volume derivatives against closed forms within 5e-4 of the largest (the roundings of the mesh), speeds from two steps differ by 3.5e-7 at most.

Trial of CM3 on the column: the compliance was off by 1.4e-5 and the first frequency by 2.9e-3, whatever the step. The cause was older than this work: `ShapeModel` integrated the stiffness of T10 cells with the rule for straight cells in one place and with that for curved cells in the other, since a motion bends straight edges a little. It takes one rule for all designs now. A node in the middle of an edge follows the mean of its ends where its faces are plane.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| CM1 | derivative of the volume of the mesh by every dimension of plate, hanger, column, journal and bracket against differences of the kernel's own volume | 2e-3 of the largest of the part | curved faces are quadratic in the mesh |
| CM2 | speeds of the nodes: radius of a bore, height of a face, place of a hole, against the vectors that a drawing board gives | 1e-6 | central difference of planes and cylinders |
| CM3 | Taylor remainders of compliance, volume, a p-norm of the stress, the frequency ratio and the buckling ratio along random directions of the dimensions: order; error of the slope | ≥ 1.9; 1e-5 | the accept of G11.2 |
| CM4 | compliance and first frequency by one dimension against a parabola through five meshes of their own, 2 % apart | 5 % | what a new mesh changes is noise for a difference |
| CM5 | a block in tension, held so that nothing bends: compliance by length, width and thickness, closed form | 1e-8 | F²L/(E w t) |
| CM6 | a hole that touches a side, two holes that meet, a rounding that uses up its face: refused with the name of the dimension | raised | the accept of G11.2 |
| CM7 | at a bound the difference goes to one side: speeds against those from the middle | 1e-5 | second order as well |

## Falsifiers

A slope that a Taylor test contradicts.

## What the tests can show

Derivatives within one topology. Where faces come and go nothing is differentiable, and that is said, not smoothed over (R5).

## After the first run

`docs/olcumler/GP_G11ab_ilk_kosu.txt`: 17 passed, 4 failed. No library code was changed for them.

* **CM2** compared whole vectors. A node in the middle of an edge has followed the mean of its ends since the finding above, and a node on a face may slide along it: the shape of a face is given by its speed along the normal alone. The place of a bore is compared along the normal now, as the method says; the limit stays. Off by 1.7e-8.
* **CM3, column**: the order of the frequency ratio was 1.01 with an error of the slope of 3.7e-7, that is inside its limit. An eigenvalue is found to about 5e-9; with steps down to 6e-4 the remainder is smaller than that. Steps from 0.1 down to 6e-3 give 1.990 (the limits stay).
* **CM6**: the example was wrong. A width of 26.03 that loses 0.02 still leaves 0.005 beside a hole of radius 13. The difference takes 0.04 now, and the hole comes out at the sides.
* **CM4, rib of the bracket: missed, 11 % for the compliance and 45 % for the frequency.** This stays a failed check (strict xfail). The rib changes the compliance by 1.8 % per millimetre, and five meshes within 4 % of its thickness scatter by 3e-4 around any curve, which is 6 % of that slope and 20 % of that of the frequency. Nine meshes within 20 % and a cubic, measured afterwards: −0.01669 against −0.01758 on 9798 nodes, −0.01753 against −0.01716 on 13611 nodes; frequency 0.00283 against 0.00330 and 0.00341 against 0.00316. So the reference comes to the slope and not the other way round, but the check as it was written does not show it.

## Result

Second run `docs/olcumler/GP_G11ab_ikinci_kosu.txt`: all checks but one.

| | Found | |
|---|---|---|
| CM1 | derivatives of the volume against the kernel's own differences, within 2e-3 of the largest | met |
| CM2 | speeds along the normal against a drawing board: 1.7e-8 | met |
| CM3 | four parts, five responses: orders of the Taylor remainders 1.99 to 2.00, errors of the slope at most 3.7e-7 | met |
| CM4 | plate, hanger, column, journal against five new meshes; **the rib of the bracket: 11 % for the compliance, 45 % for the frequency** | **missed for the rib** (5 % asked): the five meshes scatter by more than the rib changes |
| CM5, CM6, CM7 | closed form to 1e-8; three changes of topology refused with the name of the dimension; one-sided differences at a bound | met |

## Added later: a speed at a bound that was none

| ID | Check | Limit | Reason |
|---|---|---|---|
| CM8 | the bracket with its round corner at the lower bound, all middles of sides on the round face put on their chords: speeds by the corner against those of the untouched mesh | a quarter of the largest speed; none larger by more than 5 % | the faces move, the mesh is only where they are read |

Found on 30 December 2026 with problem B of GP_G11c, whose study wanted a larger corner because the part would become lighter, and it does not. At a bound the difference is taken to one side, with the weights 2 and −½ and the place of the node itself as the third point. A mesher, or the straightening of folded cells, puts some middles of sides on the chord of a curved face, and such a node lies beside the face; its distance, over a step of 7e-5 mm, became a speed of 764 mm for 1 mm. The third point is the nearest place on the face now. In the middle of a range the weights add up to nothing and the distance fell out, so that CM1 to CM7 are not touched. With the mistake CM8 gives 803 where the largest speed is 0.35, without it the speeds are apart by 1e-9.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cad_motion.py::test_cm4_against_new_meshes[bracket-rib]` | check corrected | `test_cad_motion.py::test_cm4b_a_rib_against_cells_of_the_third_degree` |
<!-- /vv_kapanan -->
