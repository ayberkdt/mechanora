# FD_O06: a limit that may be missed once in a thousand

Plan item O06 (robust, reliability and uncertainty-aware optimization). Branch `foundation/g5`. Written with the code and the tests, before the first run of the tests.

## Need

The library could make a design for the worst of several cases, for a mean plus k standard deviations or for a tail average of compliances. It could not make one for "this limit is missed by at most one part in a thousand", and it never tested a design with draws that had not been used to make it.

## What was there

`uq.py`: distributions with truncation, Gaussian copula, seeded sampling, intervals (t, order statistics, Clopper–Pearson), Sobol indices, `ScenarioCompliance`. `scatter` in analysis files: how often the limits of a given part are missed. References to the reliability index, not used by any code.

## Method

* `UncertainLimit`: a displacement, a compliance or a stress ratio of a linear static study with random factors on its load cases, on the stiffness and on the strength. Displacements add up, so one factorisation serves every draw.
* `ReliableResponse`: the largest value of the limit at the distance β = −Φ⁻¹(p) from the most likely point, in independent standard normal numbers (performance measure approach). It is found by monotone steps on the sphere from 4 d starts. The derivative is that at fixed random values (envelope theorem).
* `design_points`: the points of the limit surface next to the origin, nearest first.
* `failure_probability`: plain Monte Carlo with a Clopper–Pearson interval, and draws around all points found, a tenth of them from the distribution itself, so that no weight exceeds ten.
* `judge_probability`: `holds` when the whole 95 % interval is below 1.1 times the allowed probability, `violated` when it is above, else `undecided`.
* In a file: response `reliability`, post step `reliability_check`; example `examples/research/reliable_bracket2d.yaml`.

## Sources

Tu, Choi, Park 1999 (performance measure), Hasofer, Lind 1974 and Rackwitz, Fiessler 1978 (distance), Melchers 1989 (sampling around the design point), Hesterberg 1995 (defensive mixture): from memory, **none was read**. Every formula used is derived in the module notes or tested against a closed form.

## Known before this commit

The example was run with 40 iterations: 0.000971 (0.000963 to 0.000980) by the weighted draws, first order 0.000999, 179 failures in 200 000 plain draws. No test was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| RB1 | R − S of two normal numbers: distance, most likely point, value at β, against the closed forms | 1e-8 | linear: first order is exact; the derivative of the marginals is a difference |
| RB1 | the same with P = 1e-6: weighted draws, 20 000 | the exact value within 4 standard errors, which are below 2 % of it | one chance in 16 000 of a wrong alarm |
| RB2 | R / S of two lognormal numbers | 1e-6 | linear in the scores; the difference quotient of the marginal |
| RB3 | RB1 with a correlation of 0.6 | 1e-8 | as RB1: linear in the scores |
| RB4 | ξ² > t of one normal number with mean zero: two points | both found; first order is half of the exact value (1e-6); the weighted draws within 4 standard errors | the case in which one point is not enough |
| RB5 | \\|z\\|² > r² in five dimensions | first order less than a fiftieth of the exact value; plain and weighted draws within 4 standard errors | curvature: first order must not be believed |
| RB6 | displacement and compliance of a study with two random loads, stiffness and strength: derivative by the design against Ridders' differences | 1e-6 | the plan's limit for simple cases |
| RB6 | displacement under correlated normal loads: G_β against μ·a + β √(aᵀΣa) | 1e-9 | closed form |
| RB6 | a mirrored design with two mirrored loads: two most likely points | class directional | the kink that the response announces |
| RB7 | least volume with p = 1e-3 against least volume for the mean loads: failures in 100 000 fresh draws | reliable design: `holds`; design for the mean: more than 0.4 | half of the draws lie above a mean |
| RB8 | 0 failures in 1000 draws | upper end 3.68e-3 (1e-2 of it); against 1e-3 `undecided` | (0.025)^(1/1000) |
| RB8 | 100 independent repetitions of RB1 with P = 0.01: the 95 % intervals contain it | at least 88 for both estimates | binomial, 0.2 % |
| RB9 | designs for mean, mean + 2 std and CVaR of the compliance over 64 load draws, tested with 4096 other draws | each is the best of the three in its own measure on the fresh draws, or within 0.5 % | the sample a design was made with flatters it |
| RB10 | `many` against `at` for a displacement, a compliance and a stress ratio | 1e-12 | two ways to the same number |
| RB11 | the example from the file with 24 × 12 cells: `reliability_check` passes, exit code; with an allowed probability of 1e-3 and the design for 0.05 it fails | exit 0; 1 | exit codes of the program |
| RB12 | a random stiffness on a stress, two parameters for one case, a limit of zero, an unknown case, a wrong distribution, combinations | errors that name them | |

## Falsifiers

A design that `holds` and whose plain interval lies above the allowed probability. A smaller distance found by a random search of the sphere than by `design_points` in RB1 to RB5.

## What the tests can show

That the probabilities are those of the distributions given. Not that a load, a material or a strength has these distributions: a probability of 1e-6 needs knowledge of tails that no usual number of tests gives. Uncertis was not used: an optional comparison with it is **not verified**.

## Not here

Second-order corrections. Random geometry (the erosion and dilation of `robust.py` is something else). Dependence on time: a load that comes back a thousand times has a thousand chances.

## Added after the first run, before its own first run

The first run took ten minutes: SciPy builds a distribution object for every quantile. The marginals are written out now (`_marginal`), with their derivatives, and without the share of the distribution, which has no digits left in the upper tail. All checks were run again.

| ID | Check | Limit | Reason |
|---|---|---|---|
| RB9b | RB9 with p = 1 (convex: a mean and a CVaR of convex functions are convex) and GCMMA to a first-order residual of 2e-3 | 0.2 % | what is left is the difference between 64 draws and all of them |
| RB13 | marginals of five distributions with two correlations against `ParameterSpace.transform` at 400 points; slopes against differences; 9 and 12 standard deviations out against the closed form | 1e-9; 1e-7; 1e-9 | the same distributions in another writing |

The reasons of RB1, RB3, RB6, RB7, RB11 were missing in the registered table and were filled in when the slice was closed; no limit was touched.

## Result

Runs: `docs/olcumler/fd_o06_ilk_kosu.txt`, then the corrections and additions above. No limit was changed.

| ID | Measured | Verdict |
|---|---|---|
| RB1, RB2, RB3 | closed forms to 1e-15 (the derivative of a marginal 1e-9) | met |
| RB1, rare | 1e-6 within 1.7 % with 20 000 draws | met |
| RB4 | both points; first order gives half | met |
| RB5 | first order is 0.2 % of the exact value; both estimates within 4 standard errors | met |
| RB6 | below 1e-6; the closed form below 1e-9; directional | met |
| RB7 | the design for p = 1e-3 weighs 35 % more and fails 0.00097 of the times (0.00096 to 0.00098); the design for the mean loads 0.497 | met after the correction of the test |
| RB8 | 3.68e-3, `undecided`; 95 and 96 of 100 intervals contain the value | met |
| RB9 | the design for the mean is 0.7 % worse in the mean than the one for CVaR (limit 0.5 %): another local optimum | missed; RB9b, convex: met |
| RB10 to RB13 | 1e-12; exit codes as said; named errors; 1e-9 | met after the correction of the test (RB11) |

**Falsifiers.** None spoke.

**Added after the slice.** The loads of a compliance come from one place (`EvalContext.loads`), so parts whose weight or pressure goes with the design are right, too; a part that moves without a load (heat) or by large displacements is refused, because a factor on its load is no factor on its displacement.

**State of O06.** The criteria of the plan are met: the returned design is tested with draws it has not seen, with an interval; no failure in 1000 draws is `undecided` and not zero. The optional comparison with Uncertis: NOT VERIFIED.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_reliability.py::test_rb9_each_is_best_in_its_own_measure` | finding | `test_reliability.py::test_rb9c_with_penalty_a_local_optimum_may_be_beaten`<br>`test_reliability.py::test_rb9b_where_there_is_one_optimum` |
<!-- /vv_kapanan -->
