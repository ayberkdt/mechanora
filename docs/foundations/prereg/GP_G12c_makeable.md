# GP_G12c — Parts that can be made, and designs that stay good

## Need

An optimum with a hole of 7.33 mm, a sharp inner corner and a limit that is used up to the last per cent is not a part. The rules for voxel designs know nothing of drills.

## Method

`cad.makeable`: rules for milling (inner corners, radii, reach, holes, walls) and printing (what hangs over, support) on the exact part; designs with the next sizes of a list. `PartStudy(margins=…)`: a share of every limit is kept free. The share comes from the tolerances: β times the first-order spread of what is used, with the derivatives of `PartStudy.slopes`.

## Sources

None. The numbers of the rules are defaults that a shop would change.

## Known before this commit

Trials of the rules on six blocks, a tee, a ball and the four templates.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MK1 | 24 blocks by lot with pockets (sharp or rounded, shallow or deep), steps, holes and walls: each planted fault is found, and nothing is said of blocks without one | all; none | the rules are plain |
| MK2 | tee, table with four legs, inclined block at 30° and 60°, ball: overhang and support against closed forms | 1e-9 for planes; 6 % for the ball | the ball is asked by triangles |
| MK3 | the overhang of a part printed the other way round, and at the angle of 45° exactly | 0 | the rule says so |
| MK4 | hanger: optimum A of GP_G11c with the next standard sizes of thickness, hole and width: the lightest that keeps the limit; it exists, has only sizes of the lists, and no finding | mass within 25 % of the optimum | sheets of 5, 6 and 8 mm are far apart |
| MK5 | hanger with tolerances (thickness ±0.3, hole +0.3, place ±0.8, width ±0.4): nominal optimum and optimum with margins for β = 3 (1.3e-3 to one side); 48 fresh parts of each drawn within the tolerances and calculated | the nominal one breaks its limit in at least 20 % of them; the other one in none; it weighs at most 15 % more | the accept of G12.3 |

## Falsifiers

A robust part that fails as often as the nominal one.

## What the tests can show

That these rules find what they are about, and that the margin works for four dimensions with these tolerances. No shop has seen the parts.
