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
