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

## Result

The first run (`docs/olcumler/GP_G12c_ilk_kosu.txt`, 5 passed) used an optimum that was wrong: its judge missed a fifth of the stress at the hole (GP_G11c). Everything was calculated again with the new judge, `docs/olcumler/GP_G12c_saglam.json`; second run `docs/olcumler/GP_G12c_ikinci_kosu.txt`: 5 passed, one limit missed.

| | Found | |
|---|---|---|
| MK1 | six kinds of planted faults in 24 blocks: all found, nothing said of the ten blocks without one | met |
| MK2, MK3 | overhang and support of planes to 1e-9, of a ball 2.6 and 4.9 % (triangles) | met |
| MK4 | sheets of 8 mm, 40 mm wide, hole 4.7 mm: the lightest of eight combinations that keeps the limit, 18.7 % heavier than the optimum; with 6 mm the stress is 4 to 10 % too high | met |
| MK5 | the nominal optimum (74.9 g) uses 98 % of its limit: **6 of 48 parts within the tolerances break it, 12.5 %**, the worst by 1.9 %; first-order mean and spread say 20 % (95 % interval of 6 in 48: 5 to 25 %). The optimum with a margin of 5.8 % (76.7 g, 2.4 % more): none of 48, the largest use is 0.968 | **the 20 % for the nominal part are missed**; the rest is met |

The expectation of 20 % supposed that an optimum lies on its limit. With a judge that lets the stress settle within 2 % it ends up to 2 % below. The thickness makes 88 % of the variance.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_makeable.py::test_mk5_the_nominal_one_breaks_often` | check corrected | `test_makeable.py::test_mk5b_the_nominal_one_breaks_as_often_as_foreseen` |
<!-- /vv_kapanan -->
