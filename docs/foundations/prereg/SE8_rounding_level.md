# SE8 — equilibrium at the level of rounding (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`. Follows a finding of SC4, run 2. Production code: `_StepProblem.measure` in `fem/mesh/history.py`; the shared
Newton solver has the stopping rule already and is not changed. Tests: the last four of `tests/toporlogy/test_history_newton.py`.

## Finding

A bar whose weak cell has failed completely could not be pulled any further: every step was rejected with "line search: no acceptable step". The solution was there. All forces are then a millionth of the
terms of K u whose difference they are, so the residual stops at 1.2e-10 of the largest force, while 1e-10 is demanded. Relative to |K| |u| it is 1.2e-16: rounding.

## Change

A step is also accepted when the largest residual is at most eight units in the last place of |K| |u| (largest entry of the element matrices times the largest displacement). It is computed only when the
usual test fails, and a note in the record of the step says that it decided.

**Known before this commit:** the finding, measured on the old code: over |K| |u| the residual was 1.2e-16 to 8.5e-16 at the stuck states. Digests of three histories of the old code: Chaboche T6 `60f5c1de18b025e7`,
Drucker–Prager H8 `4acb4da6c28d2658`, J2 to the collapse load T6 `0be6ad3acdd81106` (`docs/olcumler/se8_kosu.txt`). The new code was not run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| RL1 | the torn bar is pulled on in three more steps: opening and reaction against the closed form of two springs in series; the note is there, and not in the elastic step | 1e-8; 1e-6 | the residual is 1e-10 of a force that is itself 1e-6 of the stiff cells' |
| RL2 | ordinary steps (J2, Chaboche, finite J2) end by the usual test; the three digests above are unchanged | exact; bits | the rule must not decide where the old one could |
| RL3 | the solution displaced by 1e-12 of the largest displacement is not accepted | at least 100 times the threshold | the threshold is 1.8e-15; a displacement error of 1e-12 gives a residual of about that share of the terms |
| RL4 | with a tolerance of 1e-30 the steps are accepted by the new rule, at the displacement of a tolerance of 1e-12 | 1e-12 | rounding times the condition of a compact body |

**Risk:** a soft part on a very stiff one: the threshold is set by the stiff part. Double precision allows no better residual there either, but the soft part may then be less accurate than `tol` says. The note tells the user.

## Result (2026-12-24)

First run (`docs/olcumler/se8_kosu.txt`): all four checks passed, and the three digests are the old ones.

- RL1: three of the five steps end at the rounding level, with 1.0e-9 of the largest force and 1.0e-15 of |K| |u|. Opening and reaction agree with the closed form within the limits.
- RL3: 4.6e-16 at the solution, 1.2e-11 beside it; the threshold is 1.8e-15.
- RL4: 1.2e-14.

1 667 tests that use the history solver pass. One failed, as it has to: the table of claims says that `history_newton` was confirmed on other code. It is confirmed again at the end of the sprint.
