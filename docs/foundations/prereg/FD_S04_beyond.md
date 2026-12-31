# S04, second part: parts beyond their limit load

Task S04 (and the open half of T06) of `docs/foundation_plan/plan`, gate G2. Base commit `4386fbd`.

## Need

The audit of 26 December 2026 for S04: a history of a part ends at its limit load; grids and shells can go on by arc length, parts cannot. The plan asks for a "stable path tracked; singular cases flagged" (S04) and "trace passing limit point; reference peak load; unresolved branches labeled" (T06). A pressure on a part has no displacement that could be given in its place, so that its way behind the limit load cannot be calculated today at all.

## Method

- `HistoryProblem.beyond` gives the equilibrium under λ times one load, with everything else that a part can have (conditions u = T z + u0, springs, other loads, pressures that follow, free strains), to the arc length of `toporlogy.solvers.continuation`, which is not changed but for two hooks: the load may turn with the part, and a problem may ask for the record of an accepted step. Every point commits the materials like a step of a history (the code that does this is now one function for both).
- `PartHistory.run(..., beyond=Beyond(case, displacement, points))` and `history: {beyond: {case, displacement, points}}` in a file: after the last time of the loads, or where the history ended. The factors that are found become the course of the case, so that states, energies, digests, the table and the page need nothing new. New states `limit of <case>` and `beyond, <case>`.
- The limit load is the point where the factor falls for the first time. What lies between two points is not seen: the largest of the points is a little lower than the largest of the path.
- A factor that grows by less than 1 % over the second half of the path is said to stand still (a metal without hardening).
- Branches are not followed. The negative eigenvalues of the tangent at every point are counted (by the factorisation that the next step needs anyway) and compared with the turns of the factor so far; more of them than turns means that another path begins, which is said.

## Known before this commit

The code was tried on an arch of T6 cells with clamped ends (it went over the limit load, along a branch and back), on a block of an ideal metal under half a load (the factor stood still), and on the new example `clicker.yaml` (limit load 4.36 times its load). None of these is compared with anything below. PF2 of `FD_T06_crooked_parts.md` knows the limit load of the first arch from the steps of a history (0.990 of the closed form).

## Checks

`tests/toporlogy/test_beyond.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| BL1 | Flat sine arch (rise 1.3 thicknesses): every point of the path down to the snapped shape against the closed form (two terms, a cubic), and both extreme loads | 5 % of the limit load; 5 % | the closed form is for flat arches; same limit as PF2 |
| BL2 | A bar of a metal with hardening in tension, 3D: load over elongation up to twice the elongation at the largest load, against the closed form of the logarithmic law; largest load (Considère) | 1e-6; 1e-3 | constant strains, so that only the tolerance of Newton is left; second order in the distance of the points |
| BL3 | An arch with a force on one node: the path against the same mesh with that displacement given: this library, and CalculiX | 1e-6; 1e-5 | the same discrete equations; T02 agreed with CalculiX to 1e-6 or better |
| BL4 | A rubber balloon (sphere, neo-Hooke with κ = 200 G) under a pressure that follows: pressure over radius to three times its size, against the closed form for no change of volume; the largest pressure | 2 % of the largest pressure | T10 cells, change of volume about p/κ < 1 % |
| BL5 | A tube of an ideal metal under inner pressure, plane strain, small strains, to 20 times the displacement at first yield: the factor stands still at (2/√3) σ_y ln(b/a) | 1.5 %; `still` | S04 measured 0.998 to 1.020 for such limit loads |
| BL6 | Arch of BL1 with 15, 30 and 60 points: the difference of work and stored energy; the limit load | falls by 3 to 5 with half the distance; 2 % between the coarse and the fine one | trapezoidal rule, second order; the largest point is second order too |
| BL7 | Half of the limit load held and the other half found; interrupted by a checkpoint | 1e-3; the same numbers within 1e-9 | the same path with other points; the same operations |
| BL8 | Arch of four thicknesses without deviation: the branch is reported at the closed form of its tip-over load, the limit load at that of the symmetric path. The same arch with a deviation: ends at its lower limit load and reports no branch before it | 10 %; 5 %; 1 % from PF2's way (steps of a history) | the branch lies between two points of the path, and PF2 found 2.9 % less for a crooked arch; PF2; steps of a history end below by their smallest step |
| BL9 | What is refused or said: unknown case, a case that moves supports, heats, or has no force; an end that was passed before; too few points; names; the same in a file with the place of the mistake | as said | the plan: singular and unsupported cases flagged |
| BL10 | A file with `beyond`: states, factors, table, page; limits look at the times of the report only; a history that ends early keeps its error | as said | the example |

Before and after: the 1739 numbers of the fourteen older examples, `test_part_history.py`, `test_crooked_parts.py`, and the tests that use the arc length.

**Falsifiers.** BL2 above 1e-4 or BL3 above 1e-3 (the path is not the equilibrium of the same part). BL4 above 5 %. A limit load above the closed form by more than its limit.

## What the tests can show

That the points of the path are equilibria of the part under the factor that is reported, that the materials remember them like any step, and that limit loads are found where closed forms and another program have them. Nothing about which path a real part takes at a branch, and nothing about dynamics: a part under a dead load jumps, it does not follow the falling path.

## Not here

Following a branch (grids can), a factor for a case that moves supports (its own steps go past the limit load) or heats, trust regions, measured deviations.

## Result

First run (`docs/olcumler/fd_s04b_ilk_kosu.txt`): 18 of 23 passed. Of the five that failed, four asked the arch of BL3 for a limit load that it does not have (rise of 1.5 thicknesses); they now run with that arch and with one of three thicknesses, which has one. The fifth is BL8, see below. Final run: 30 passed, 2 expected failures.

| ID | Measured | Verdict |
|---|---|---|
| BL1 | every one of 50 points within 1.1 % of the limit load; limit load 0.989, smallest load −0.159 for −0.168 of it | met |
| BL2 | 41 points of flowing metal within 2.2e-12; largest load 2e-7 below Considère's | met |
| BL3 | the same displacement given: 1.2e-12 in the load, 2.5e-12 in the displacements; CalculiX: 3.5e-7 and 3.7e-7, at the limit load 2.3e-8 and 2.2e-7 | met |
| BL4 | 55 points within 0.9 % of the largest pressure; largest pressure 0.995 | met |
| BL5 | stands still at 0.99999 (T6) and 1.00000 (Q9) of the closed form | met |
| BL6 | the difference of the energies falls by 3.98 and 4.00 with half the distance; the limit load changes by 4e-9 | met |
| BL7 | half held and half found: 7e-6; interrupted: the same within 1e-9 | met |
| BL8, branch | said to be at 0.357, the closed form is at 0.264: **missed** (35 %, limit 10 %). The point after a branch can lie far behind it. What is reported now are the two points around it: 0.94 and 1.35 of the closed form with 60 points, 0.94 and 1.04 with 240 | missed as registered, strict expected failure; reported in another way |
| BL8, limit load | 0.42 of the largest load of the symmetric shape with one half wave: **missed, and the expectation was wrong**. Long before that load the arch gives way in three half waves, which is symmetric too: at 0.969 of the load at which its thrust is the third Euler load | missed as registered, strict expected failure |
| BL8, crooked | limit load 0.9999 of what the steps of a history give; no branch before it | met |
| BL9, BL10 | as said | met |

Added after the first run: branches of BL8 as an interval, also for one that begins behind the limit load; three attempts that are made to fail while a metal flows (the path halves its steps and the plastic strain stays that of the closed form); a file with a metal without hardening. The last one found that `still` was a NumPy value, which the results file cannot hold.

**Found later (27 December).** With older libraries (NumPy 1.26, SciPy 1.12) the file of BL10 failed: the path of the bar without hardening turned back at the factor 1.997, unloaded the bar, let it flow the other way at −1.991 and came back, and 1.997 was called a limit load. With the newer libraries the same code went the right way, by the sign of a rounding error. Where the bar flows as a whole the tangent is singular up to rounding, K⁻¹q is of the order of 10¹³ with a sign that means nothing, and the quadratic of the arc length has lost its digits. `arc_length` now solves the bordered system there, keeps the length as a second condition for a point, takes the root that goes forward and rejects a step that ends behind its start; a limit load, a turn or a branch needs a change of the factor of more than 1e-7 of it. `test_path_direction.py` sets the rounding itself (a tangent of ±1e-9, ±1e-13 and ±1e-16 beside a regular one, three step lengths) and runs the bar with three kinds of cells; the bar also ends at the factor 2 within 1e-13 when the history before it had already stopped there. Same results in the three environments.

This also closes a finding that `R07_bordered.md` had left open, a step that ends on a limit point: of 98 step lengths within 3000 units in the last place of the critical one, 38 did not reach the end of the truss before, now all do, within 1.3e-13 of the closed form. Paths with a regular tangent do the same operations as before: of the 63 paths that the tests of the arc length make, 62 are the same bit by bit. The other one winds (KO12 of `DY21_imperfections.md`); at its sharpest turn the old corrector had gone against its predictor, and one step is now half as long. The points lie on the same path.

**Time.** The example `clicker.yaml` (4138 unknowns, 58 points, one thread) takes 4.3 s with mesh, checks and page.

**State.** What S04 asks for is there: convergence by residual and correction, rollback after a rejected step, paths beyond limit loads for grids, shells and parts, singular cases named. The trust region that the plan calls a pilot was not built: line search and arc length have left no case that asks for it. T06 stays partly open (measured deviations, stresses from the making of the part, a thin shell beside a published collapse load).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_beyond.py::test_bl8_the_point_after_the_branch` | check corrected | `test_beyond.py::test_bl8_a_branch_is_named` |
| `test_beyond.py::test_bl8_the_largest_load_with_one_half_wave` | check corrected | `test_beyond.py::test_bl8_a_branch_is_named` |
<!-- /vv_kapanan -->
