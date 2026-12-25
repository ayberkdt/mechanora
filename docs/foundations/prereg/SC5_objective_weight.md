# SC5 — an objective whose first value is close to zero (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; second acceptance criterion of WP15-T5 in `docs/advanced_mechanics_materials_research/`, step 6 of Sprint C
(solver and optimiser diagnostics). Production code: `lighter_objective` in `optimizers/base.py`, used by `optimizers/mma.py` and `optimizers/gcmma.py`. Tests: `tests/toporlogy/test_objective_weight.py`.

## Finding (P21)

MMA and GCMMA divide the objective by its first value. In a compliant inverter one of five starts has an output displacement of 0.00036; the objective is then weighted 2 800 times, its gradient outweighs the penalty c = 1000 of
the artificial variables, and the volume constraint is given up: the run ends 58 % over the volume and is reported as infeasible. Taking the scale from the first gradient instead cures that start and
spoils another, which then ends at an objective of zero. So the scale itself is not changed here.

## Change

When a multiplier reaches c, the subproblem is solved once more without the objective. If the constraints can be met then, the objective was too heavy: its weight falls by tens until the multipliers are below c / 2, and a warning
says so. If they cannot be met (an infeasible start, contradictory constraints), nothing changes. The weight is reported in the settings of the result.

**Known before this commit:** 17 of the 1 848 fast tests that use these optimisers contain a subproblem in which a multiplier reaches c (counted with the old code). In how many of them the constraint could be met is not known. The new
code was not run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| OW1 | the inverter of P21 from its fourth start, 200 steps of MMA and 60 of GCMMA: warned, feasible, objective | violation 1e-3; objective −1.0 | acceptance of WP15-T5; the tolerance of a study; the other starts end between −1.07 and −1.18 |
| OW2 | the uniform start: no warning, no entry in the settings | exact | the rule must not act where the scale is right |
| OW3 | a quadratic with two sums as constraints, whose optimum is known: from a first value of 1 and of 1e-7 | error 2e-2 | plain MMA cycles around interior optima with an amplitude of 4e-3 to 1e-2 (notes of `mma.py`); the check is about the constraint, not about that cycle |
| OW4 | a full design with a volume bound of 0.2 far away; two contradictory bounds: weight 1, no warning | exact | the penalty has to do its work there |
| OW5 | stationarity with the reported scale and multipliers | 0.1 of the gradient | a wrong scale would be wrong by powers of ten |
| OW6 | `normalise=None`: nothing is touched | exact | the user gave the weight |
| OW7 | the tests that reach c, and all others that use MMA or GCMMA | all pass; a changed anchor is reported | existing results are kept; where the constraint could be met the old result was wrong by design |

**Expected difficulties:** GM11 of SC3 and the example `cold_plate2d` reach c several times. If their constraint could be met, their designs change.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sc5_ilk_kosu.txt`): 5 passed, 5 failed. OW1 and OW2 failed on a wrong import in the test. **OW4 found a fault of the rule:** in the last step before a distant volume bound is reached, the constraint can be met *only just*, with a
multiplier above c. That is no heavy objective. The rule now also asks that the present design meets the constraint, or that this happens three times in a row.

**Run 2:** 8 passed, 2 failed: the prototype script switches all warnings off when it is loaded, so the warning of OW1 was not seen. The test keeps its filter out.

**Run 3:** all ten passed, but **OW7 found a second fault:** in the example with fibre angles only (`test_angle3d.py`, FA7) the volume does not depend on the design variables and stands exactly at its bound. Its multiplier goes to c through the curvature that
MMA adds, the rule reduced the weight, and the compliance after 40 steps was 151.7 instead of 93.95. The rule now also asks that the new design violates the linearised constraint. A check for this case was added (post hoc).

**Last run** (`docs/olcumler/sc5_son_kosu.txt`):

| Check | Result |
|---|---|
| OW1 inverter, fourth start | MMA: objective −1.225, no violation, weight 0.1, stationarity 1e-8 (before: −1.614 with 58 % too much volume). GCMMA: −1.117, no violation, weight 0.1 |
| OW3 quadratic | from a first value of 1e-7 the weight falls to 1e-5 and the error is 6.1e-3 (MMA), 1.6e-9 (current scaling), 3.4e-11 (GCMMA) |
| OW4, OW5, OW6 | as registered |
| OW7 | see the end of the log: all tests that use these optimisers pass with unchanged anchors |

The first half of the acceptance criterion is **not** met as written: the scale still comes from the first value. P21 had shown that a scale from the first gradient cures one start and spoils another. What is met is the purpose: the first value no longer
decides whether the constraints hold.

**What this does not show:** that the optimisers are compared fairly (the rest of WP15-T5), or that a reduced weight gives a better local optimum.
