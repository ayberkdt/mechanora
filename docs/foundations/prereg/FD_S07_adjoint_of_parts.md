# FD_S07 — gradients of the history of a part, with less memory

Task S07 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** The audit said that the gradient of a history on a general mesh had no checkpoints. That was wrong: `SolvedHistory(every=…)` has had them since [SC2](SC2_history_adjoint.md). What was missing: a digest by which a state that is found again can be told from the one of the calculation, a comparison of the memory, and the gradient for a *part*, with ties, reference points, rollers, springs, temperatures and cells whose change of volume is averaged. It stopped at supports of single nodes.

**Method.** `optimization/history_adjoint.py`, module notes: conditions u = T z + u0, reactions on all unknowns, components of the law and of the mesh kept apart, `SolvedHistory.of_part` for the accepted steps of a `PartHistory`, `by_case` for load cases, `marks` and `digests`.

**Sources.** The discrete adjoint as in SC2; nothing new was read.

**Known before this commit.** The old tests of SC2 pass with the changed code. No test below was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| AJ1 | elastic part with a tie, a reference point and a spring: derivative of the work of the load by its size is twice the work over the size; by the factor of a cell −uᵀK_e u | 1e-9 | closed form; solver 1e-12 |
| AJ2 | parts that yield (T10 with tie and reference point; T6 with an oblique roller and averaged volume; body of revolution; plane strain with a temperature that changes): derivative by yield stress, hardening and the size of a load case, against central differences | 1e-6 | the plan |
| AJ2 | remainder of the first order: median order over five halvings | 1.9 | the plan: second order until rounding |
| AJ3 | 40 steps, states kept at every step, every 4th and by √N: gradients and digests | the same bits; the same | states are found again without iterations |
| AJ3 | memory of what is kept, every 7th against all | below 0.35 of it | 1/7 of the states and all displacements |
| AJ4 | digests of the replayed steps are those of the part's report | the same | the same arithmetic |
| AJ5 | a law that hides a memory | refused | the purpose of the digest |
| AJ6 | a history with rejected steps: replayed without them, gradient against differences | the same digests; 1e-5 | the plan: failed steps leave nothing; steps are held fixed in the differences |
| AJ7 | yield stress and hardening of a notched part found again from its load-displacement curve (synthetic) | 1e-5 | exact data, Gauss-Newton by gradients of residuals |
| AJ8 | bolts, large displacements, stresses before the loads, thin cells | refused | not written |

**Falsifiers.** AJ2 above 1e-3 in any case.

**What the tests can show.** Smooth paths with fixed steps. A point that stands on its yield surface, another sequence of steps and an unstable branch are not smooth; SC2 counts and refuses them.

**Not here.** Large displacements, contact, bolts, thin cells; the derivative by a temperature.

## Result

First run (`docs/olcumler/fd_s07_ilk_kosu.txt`): 12 passed, 2 failed, both faults of the tests: the block with the tie had yielded in 1 % of its volume only, where 5 % were asked (its load is 1.6 times as large now), and the law with the hidden memory has no derivative of its own, so the refusal came earlier. No limit was changed.

| ID | Measured | Verdict |
|---|---|---|
| AJ1 | 1e-16; 4e-15 | met |
| AJ2 | twelve derivatives: at most 3.2e-9 from the differences | met |
| AJ2 | orders 1.972 to 2.076 | met |
| AJ3 | the same bits and digests; 0.56 MB instead of 1.86 MB (0.30), every 4th 0.71 MB | met |
| AJ4 | the same in all four parts | met |
| AJ5 | refused | met |
| AJ6 | 26 rejected steps, 60 accepted; the same digests; 1.2e-10 | met |
| AJ7 | 250 MPa and 8000 MPa after four corrections, 4e-14 | met |
| AJ8 | refused | met |

**Falsifiers.** None spoke.

**Found on the way.** The plan's own audit was wrong about the checkpoints; it says what is there now.
