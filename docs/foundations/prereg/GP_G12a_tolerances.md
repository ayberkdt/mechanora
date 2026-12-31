# GP_G12a — Tolerances of a drawing as random geometry

## Need

A drawing says ±0.2, a model has one number. How likely a part misses its limit within its tolerances, and which dimension is to blame, was not asked anywhere.

## Method

`core.limits_and_fits`: grades of ISO 286-1, zones H, h and js. `workflow.tolerances`: a tolerance as a distribution (a normal one that ends at the zone, or a uniform one), a `ParameterSpace` of `optimization.uq` over the dimensions of a design, parts drawn within their tolerances and calculated, and the first-order sum of variances from derivatives. Probabilities, intervals and sampling are those of `optimization.uq`; nothing of it was written again.

## Sources

ISO 286-1 from memory; the table is held to the formula of its tolerance unit.

## Known before this commit

The table lies between −4.6 % and +15 % of the formula, the largest difference in the first range of sizes, where the standard rounds up.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| TL1 | grades IT5 to IT14 against the formula; H7 of 30, h6 of 20, js9 of 8 | within 16 %; the numbers that every handbook gives: 21, −13, ±18 µm | a typing error would be larger |
| TL2 | a stack of four parts in a gap, uniform and normal tolerances: probability of no clearance against the closed form (sum of uniforms by its spline, sum of normals); 40 samples of 4000 by lot | the exact value inside the 95 % interval in at least 35 of 40 | that is what the interval says |
| TL3 | a bolt in a hole that is off by a normal misalignment in two directions: probability that it does not go in, exp(−c²/2σ²), by drawing and measuring CAD parts (400) | inside the interval | the same through the kernel |
| TL4 | mean and probability of a smooth function of five dimensions with n = 64 to 4096: error of Sobol points against points by lot, each from 30 seeds | for the mean at 4096 at least 10 times smaller; for the probability at least 1.5 times | what is known of such points for smooth functions and for jumps |
| TL5 | hanger with four tolerances: spread of the mass and of the compliance by derivatives of `cad_motion` against 64 drawn and calculated parts; shares of the variance | 12 %; 0.08 | small tolerances: the first order holds; 64 parts know the spread to 9 % |
| TL6 | parts that cannot be made within their tolerance | count as beyond every limit, with reasons | never dropped |

## Falsifiers

An interval that is too narrow.

## What the tests can show

That the sums are right for the distributions that are given. No shop was asked for its distributions.

## After the first run

`docs/olcumler/GP_G12ab_ilk_kosu.txt`: TL1 failed because the test compared 0.013000000000000001 with 0.013; the comparison allows 1e-15 now. TL2 to TL6 passed as written.

## Result

Second run `docs/olcumler/GP_G12ab_ikinci_kosu.txt`: all checks met. The probability of a stack without clearance and of a bolt that does not go in lie in their intervals as often as they should, the second one with 400 parts that the kernel drew and measured. Points of low discrepancy: errors of the mean at 4096 at least ten times smaller than by lot, of a probability at least 1.5 times. The spread of mass and compliance of a hanger by first derivatives is that of 64 drawn and calculated parts within 12 %.
