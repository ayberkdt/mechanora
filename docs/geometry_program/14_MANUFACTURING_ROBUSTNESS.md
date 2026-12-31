# What a shop can make, and what its tolerances do

Records: [GP_G12a](../foundations/prereg/GP_G12a_tolerances.md), [GP_G12b](../foundations/prereg/GP_G12b_surface_fields.md), [GP_G12c](../foundations/prereg/GP_G12c_makeable.md). Code: `core.limits_and_fits`, `workflow.tolerances`, `workflow.surface_fields`, `cad.makeable`; margins in `workflow.part_study`. Probabilities and intervals are those of `optimization.uq`.

## Tolerances

```python
from toporlogy.workflow.tolerances import Tolerance, first_order, through_tolerances

zones = [Tolerance("thickness", -0.3, 0.3), Tolerance("hole", 0.0, 0.3)]
through_tolerances(design, values, zones, lambda made: study.judge(made.part()).used["stress"], n=64)     # drawn and calculated one by one
first_order(used, slopes, zones).shares                                                                   # which dimension is to blame
```

ISO grades IT5 to IT14 with zones H, h and js; a tolerance as a normal distribution that ends at the zone, or an even one. A stack of four parts and a bolt in a hole that is off its place: the exact probability lies in the interval as often as it should. A part that cannot be made within its tolerances counts as beyond every limit, with the reason.

## Faces that are not as drawn

`surface_field` draws random deviations with a correlation length on the faces of a mesh, through measured heights if there are any. Covariances and eigenvalues agree with closed forms. The strength of a bowed column by Perry's formula with the first sine wave of the bow missed its limit of 4 %: two of twelve columns are 8.3 and 5.3 % weaker. With the first four waves the same formula is right to 0.4 %, and that is what is checked now. A formula with one amplitude is not on the safe side for deviations of any form.

## Rules of a shop

`cad.makeable.shop_findings(part, Milling(...))`: sharp inner corners, radii below the tool, reach, holes, thin walls; `under_a_part(part, build=(0, 0, 1))`: what hangs over, and the support that it needs. 24 blocks with planted faults: each fault is found, and nothing is said of blocks without one. `to_standard_sizes` lists designs with the next sheets and drills.

**A hanger with four toleranced dimensions**, optimized with and without a margin (`tests/toporlogy/_robust_part.py`), 48 fresh parts of each drawn within the tolerances, meshed and calculated:

| | Mass | Parts beyond the limit | Largest use of the limit |
|---|---:|---|---:|
| Optimum without a margin | 74.9 g | 6 of 48 | 1.019 |
| Optimum with a margin of 5.8 % | 76.7 g | 0 of 48 | 0.968 |
| Next standard sizes (sheet of 8 mm) | 88.9 g | not asked | 0.823 as drawn |

Both were found with the older way of a step (`way="gcmma"`), which ends 4 % above the lightest hanger ([page 13](13_PARAMETRIC_DESIGN.md)); both lie at their limits, and that is what is compared here. The first-order mean and spread of the stress say 20 % for the first one; 12.5 % were found, and the interval of 48 draws reaches from 5 to 25 %. The thickness makes 88 % of the variance.

## Limits

The numbers of the rules are defaults that a shop would change, and no shop was asked for its distributions. Nothing here knows residual stress, distortion by heat, or the price of a part.
