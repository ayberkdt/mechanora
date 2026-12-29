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
