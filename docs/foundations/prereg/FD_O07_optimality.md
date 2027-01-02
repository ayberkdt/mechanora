# FD_O07: when a design is an optimum, and when there is none

Plan item O07 (optimizer convergence, feasibility, independent evaluation). Branch `foundation/g5`. Written with the code and the tests, before the first run of the tests.

## Need

`Study.run` stopped when the design changed by less than `tol` and called that `converged`. Small steps have other reasons than an optimum: a move limit, asymptotes that have closed in, a heavy filter. The first-order residual was calculated afterwards and nobody had to look at it. A problem whose constraints cannot be met together ended as `design_change` or `max_iter` with a violated constraint, like one that had not had enough time.

## What was there

OC, MMA, GCMMA and SiMPL; `diagnostics.kkt_estimate` with multipliers of its own; a stop at that residual in the viscoelastic path only (`KS_kkt_stop.md`); a comparison of runs after conversion to 0/1; fronts of plain functions by SLSQP; several starts in the viscoelastic path.

## Method

* `Study.run(kkt_tol=…)`, `run.kkt_tol` in a file: stops at a design whose residual is at most `kkt_tol`, and returns that design, not the next one. Constraints with more slack than `kkt_tol` get no multiplier. Small steps are no reason to stop. `no_step`: nothing moves (1e-12) and the residual is not reached. Without `kkt_tol` everything is as it was.
* The stationarity is taken over max(max|∇f0|, |f0|/n). Before, it was max|∇f0| alone, which is never small relative to itself at an optimum inside the box.
* `diagnostics.convex_bounds`: for convex f and g, f(y) ≥ f(x) + ∇f(x)·(y − x) and the same for g. Two linear programs over the box give a value that no design can beat, and a violation that no design can avoid. For problems that are not convex they say something about the tangents only.
* `infeasible`: the design has settled, a constraint is violated, and the tangents leave a violation above the tolerance at every design. `Result.remaining_violation`, status "constraints cannot be met together", flag `infeasible`.
* `benchmark.compare_starts`: the same study from several designs, with residual and cost of each. `pareto.study_front`: a list of limits for one response, with residual, bound and cost of each point.

What the four optimizers can take, checked in OP3: OC and SiMPL need constraints whose gradient is not negative and that need no state (volumes); MMA and GCMMA take any number; GCMMA evaluates inside its steps.

## Sources

Karush–Kuhn–Tucker conditions and the bounds are textbook convex analysis (S. Boyd, L. Vandenberghe, Convex Optimization, 2004, ch. 5; from memory). The optimum of Σ aᵢ/(xᵢ + b) under a weight is derived in the test and solved by bisection of the multiplier. Compliance is convex in the moduli: it is the maximum over v of 2F·v − v·K(E)v, linear in E (known from the literature on variable-thickness sheets; the one-line proof is in the test).

## Known before this commit

RC10 of `FD_O01_responses.md`: eight thicknesses, MMA against SLSQP 2e-10. Nothing of the new code was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| OP1 | Σ aᵢ/(xᵢ + 0.01) under a weight, 40 variables, some at their bounds: OC, MMA, GCMMA, SiMPL with `kkt_tol` 1e-4 | stops with `kkt`; objective 1e-5, x 5e-3, multiplier 1e-3 of the exact ones | the objective is of second order in the residual; the plan asks for 1e-4 |
| OP2 | a sheet of variable thickness (convex, 300 cells), the four optimizers | `kkt` at 1e-4; objectives within 1e-4 of each other; at most 1e-3 above the bound | the bound is of first order in the residual |
| OP3 | what each optimizer refuses | a named error | |
| OP4 | the sheet with `tol` = 0.05: without `kkt_tol` it stops early with a residual above 1e-3; with it the same `tol` stops nothing; three iterations are not converged | as said | the plan: no stopping on design change alone |
| OP5 | volume ≤ 0.3 and compliance ≤ 0.7 of the least one at that volume | `infeasible`; 0 < remaining violation ≤ the least possible one, found by bisection over the volume | the bound is valid for convex constraints |
| OP5 | the same with 1.05 of it | `kkt` | |
| OP6 | 1 + Σ(xᵢ − 0.2)², an optimum inside the box: MMA, which is known to swing around such a point; GCMMA | MMA not converged after 200 iterations, and says so; GCMMA `kkt`, x to 1e-4 | `mma.py`, limitation |
| OP7 | a beam with SIMP, p = 3, from five starts at `kkt_tol` 1e-3 | every run says `kkt` or not converged; the objectives of stationary points differ by more than 0.1 % | several local optima; if they did not differ, the check would show nothing |
| OP8 | front of two load cases of the sheet, five limits | `kkt`; none dominated; front convex; at most 2e-3 above the bound; the weighted sum with the multiplier gives the same two values to 1e-3 | both ways describe the same optimum |
| OP8 | a limit that cannot be met | in the list, not feasible, not on the front | |
| OP9 | objective times 1e5 | the same number of iterations, x to 1e-6 | the residual has no unit |
| OP10 | bounds of OP1 from 200 random designs, by the linear programs and by the duals | never above the optimum, never above the least violation | they are theorems |
| OP11 | `run.kkt_tol` in a file; a file that cannot be met | exit 0 and `kkt`; exit 1, "constraints cannot be met together", flag `infeasible` | exit codes of the program |

## Falsifiers

A stop with `kkt` at a design that is more than 1e-3 above the bound of a convex problem. A problem that has a solution and is called infeasible.

## Not here

Global optima of problems that are not convex. Second-order conditions: a stationary point can be a saddle. A trust region was not needed: GCMMA only accepts steps on which its approximation is conservative.

## Added after the first run, before its own first run

OP1 expected an objective of second order in the residual. That holds for the stationarity, not for the slack of a constraint: what is left of the weight counts in first order. OP5's second part had a concave objective, which has no optimum an optimizer settles at; it is a convex one now. OP10 looked for the least violation at designs far from it, where tangents of 1/(x + 0.01) say nothing. OP3 found that OC took a single constraint that falls with the material and returned a meaningless design; it refuses it now, as it did with several.

| ID | Check | Limit | Reason |
|---|---|---|---|
| OP1b | the four optimizers: `converged` is said only at `kkt`, and then the objective is right | 1e-4 | the residual allowed |
| OP5 | second part with a mean square as objective, GCMMA | as registered | |
| OP8b | OP8 with GCMMA | as registered | MMA is known to swing around optima inside the box |
| OP9b | objective times 1e5: the same iterations and objective | 1e-8 | two runs with the same steps, rounded differently |
| OP10 | designs within 1 % of the one with the least violation: the largest violation seen from tangents | above 0.9 of it | near it the bound has to say something |

The reasons of OP11, OP9b were missing in the registered table and were filled in when the slice was closed; no limit was touched.

## Result

Runs: `docs/olcumler/fd_o07_ilk_kosu.txt`, then the corrections and additions above. No limit was changed.

| ID | Measured | Verdict |
|---|---|---|
| OP1 | MMA 1.8e-11, GCMMA 2e-9 | met |
| OP1, OC | 3.0e-5 above the optimum (limit 1e-5): what is left of the weight counts in first order | missed |
| OP1, SiMPL | after 2000 iterations 0.6 % above it, and says that it has not converged | missed |
| OP1b | all four: `converged` only with `kkt`, and then right to 1e-4 | met |
| OP2 | all four `kkt` at 1e-4; at most 4.1e-5 above the bound | met |
| OP3 | refused by name; OC accepted a single falling constraint before and found the wrong corner | met after a correction of the code |
| OP4 | without `kkt_tol` the run stopped with a residual of 0.052; with it, never | met |
| OP5 | `infeasible`; 0.210 of the least violation 0.218 that the bisection finds; at 1.05 `kkt` | met after the correction of the test |
| OP6 | MMA not converged and says so; GCMMA `kkt` | met |
| OP7 | five starts, up to 3.7 % apart | met |
| OP8 | MMA: 0.009 and 0.012 after 2000 iterations | missed |
| OP8b | GCMMA: five points at most 5.7e-5 above the bound; the weighted sum gives the same two values to 6e-7 | met |
| OP9 | x differs by 9.4e-6 (limit 1e-6) | missed; OP9b: the same iterations, objective 1e-8 |
| OP10, OP11 | as said | met after the correction of the test (OP10) |

**Falsifiers.** None spoke.

**State of O07.** The criteria of the plan are met: a scaled residual of 1e-4 on smooth convex problems (four optimizers), problems without a solution are named, and with `kkt_tol` no run stops because its steps are small. Without `kkt_tol` the old criterion is still there; the summary gives the residual in any case.

## Addition of 31 December 2026: OP4b, and what a small step means without `kkt_tol`

The full run after the oscillations of MMA had been stopped found a design of BD4 (`test_band_design.py`, a band that has to be free of
natural frequencies) with a frequency in the middle of the band. The loop had ended after 21 of 60 steps, because that step was small
(6e-5): it led out of a design that broke the constraint by 0.018, and by its tangent to one that just kept it; the design that was handed
over broke it by 0.66. With 40 steps more it is feasible and at the optimum, with the old and the new rule of MMA alike. So the
default criterion now also asks that the design *before* the small step met its constraints (`feasibility_tol`); a run in which nothing moves at
all ends as before. And `max_violation` and `feasible` counted the violation of a constraint with the limit 0 in units of 1e-12; it is
counted as it stands now, as the optimizer sees it. Both are held by `test_op4b_a_small_step_out_of_a_design_that_breaks_a_constraint`.
Two older tests had made a run end with its first step at an infeasible design by a tolerance of 1 and of 10 (KU2a and its twin in `test_result_contract.py`): their runs go on
now, and an infeasible end still does not count as converged.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_optimality.py::test_op1_an_exact_optimum[oc]` | check corrected | `test_optimality.py::test_op1c_what_oc_leaves_of_the_weight` |
| `test_optimality.py::test_op1_an_exact_optimum[simpl]` | finding | `test_optimality.py::test_op1d_simpl_does_not_finish_here` |
| `test_optimality.py::test_op8_a_front_with_mma` | method fixed | itself |
| `test_optimality.py::test_op9_no_unit` | check corrected | `test_optimality.py::test_op9b_no_unit` |
<!-- /vv_kapanan -->
