# T02 (with the part of S04 on general meshes): a part along a history of its loads

Task T02 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP04_Structural_Mechanics.md`, gate G2. Base commit `8729b96`. File format: [ADR-004](../../foundation_plan/adr/ADR-004_histories_in_the_analysis_file.md).

## Need

`fem.mesh.history.HistoryProblem` goes through steps of time with any law, but knows only displacements and forces at nodes. `ElasticModel` knows supports, rollers, ties, reference points, bolts, springs, pressures, temperatures, bodies of revolution, cuts and reports, but solves linear problems only. No analysis file could make a part yield, unload it, or let it move far. The audit of 26 December 2026 lists this as missing in T02, and the control of steps on a part model as missing in S04.

## Method

- `HistoryProblem` gets what it lacked: conditions u = T z + u0(t), unknowns that belong to no node, a constant added stiffness, a pressure that follows its face with its tangent, free strains, bodies of revolution with small strains. The path that existed (chosen displacements) stays as it was.
- `fem.mesh.part_history.PartHistory` puts an `ElasticModel` and laws into these terms, runs through the kinks of the load courses and the times of the report, and returns a `HistorySolution`, which is read like the solution of a linear model.
- Total Lagrangian form for large displacements; true stresses in the results. Pressures follow with their value at the undeformed place, other loads keep their direction. Regions without a law have S = D E.
- The analysis file gets the section `history` and the key `law` of a material. A step that does not converge is made shorter; at the smallest step the history ends and nothing takes its place.

## Known before this commit

- Six elastic parts (T6 plane stress, Q9 and Q4 plane strain, T6 around an axis, H8, T10) with a pressure, a temperature and springs were run as a history: displacements, stresses and reactions within 5e-13 of the linear solution. This also showed that the linear solution left out the stress across the plane of a heated part in plane strain; that is corrected in `8729b96`.
- Twenty histories of the old path (five meshes, four laws) before and after the change of `HistoryProblem`: the digests of displacements, stresses and reactions, the numbers of iterations and the starts are the same.
- Five parts that yield or move far ran to their end once; no number of them was compared with anything. Both examples were run; their loads were chosen so that they pass (the first choice of the bush closed its slots on themselves and ended at t = 0.75).
- The form of a deck of CalculiX with two steps was found on a bar with one answer. No comparison below was run.

## Checks

`tests/toporlogy/test_part_history.py`. Differences are the largest one over the largest value, unless a row says otherwise.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| NH1 | Eleven models with linear laws in two steps against `ElasticModel.solve`: all unknowns, full stress, stress at other points, energy, every reaction, cuts; with springs, tie, reference points, bolt, cyclic faces, weight, rotation, temperature | 1e-9; balance 1e-10 | the same equations, solved by another path; the condition of these parts is below 1e6 |
| NH2 | Follower pressure for seven cells: resultant and moment of a closed surface, symmetry of its tangent, turned body, undeformed body | 1e-12 | identities, exact with these rules; rounding only |
| NH2 | Tangent of the pressure against central differences, step 1e-6 | 1e-7 | rounding of the difference is about 1e-10/1e-6 of the force |
| NH2 | Newton with pressure and rubber: residual r after a residual a between 1e-6 and 1e-2 | r < 30 a^1.7, at most 8 iterations | quadratic with a constant of the problem; a wrong term makes it linear |
| NH3 | The same history of a Chaboche law with chosen displacements in `HistoryProblem` and with conditions in `PartHistory` | 1e-9 | two eliminations of the same step |
| NH4 | Bars pulled and pushed through yield with linear and Voce hardening, five cells, turning points between the steps: displacement along and across, plastic strain | 1e-8 | radial paths: backward Euler is exact; tolerance of Newton 1e-10 |
| NH4 | Bending of an ideally plastic strip to three times the elastic limit and release: moment, moment left, stress at every point over the yield stress | 5e-3; 1e-2 | the limit between elastic and plastic runs through cells; the moment is integrated over it with three points |
| NH4 | Last load of an ideally plastic tube over 2/√3 σ_y ln(b/a) | 0.99 to 1.01 | displacement cells come from above, steps from below; 1 % is half of the 2 % of the plan |
| NH5 | Bar heated and cooled between two walls: stress, plastic strain, stored and dissipated energy; energy balance at the smallest step | 1e-8; 1 % | closed form; the balance has an error of first order in the step |
| NH6 | Reference of the elastica: elliptic integrals against the differential equation | 1e-9 | two calculations of one number |
| NH6 | Cantilever, P L²/(E I) = 2, 5, 10, length over height 100: both displacements of the tip over L; moment at the wall | 5e-3; 1e-3 | the clamped section and shear change a beam by about h/(3 L) |
| NH6 | Rubber tube blown up to a stretch of 1.5, bulk over shear modulus 1000: stretch inside and outside, roundness | 1 %, 0.5 % | nearly incompressible displacement cells; compressibility makes 0.04 % |
| NH6 | The same with a pressure that keeps its direction and area is wrong by more than | 5 % | otherwise the check could not see the follower |
| NH6 | Rubber block under pressure with free sides: displacements, true stress, reaction | 1e-8 | a uniform state, which every cell has |
| NH7 | CalculiX 2.21 with the same cells, points and steps: J2 loaded and released (T10, T4, T6, T3), large displacements with a force and a pressure (T10, T6): displacement, nodal force, mean stress and plastic strain of every cell | 1e-5 | seven printed digits; both iterate to 1e-9 |
| NH7 | CalculiX, large strains with laws that are not the same (rubber: volume energy; metal: elastic law) | 2 %, stress of single cells 5 % | the 2 % of the plan; single cells at a clamped corner feel it more |
| NH7 | CalculiX, autofrettage of a tube with other points around the axis: radial displacement, mean hoop stress inside | 1 % | converged numbers of two discretisations |
| NH8 | Work minus energies with 8 to 64 steps: order and the last value, metal and rubber | above 0.8 and 2 %; above 1.8 and 1e-3 | trapezoidal work against backward Euler: first order; against an elastic law: second |
| NH8 | Displacement left after release with 8 to 64 steps | differences fall, the last below 1 % | backward Euler converges |
| NH9 | A history that cannot go on: the states up to there, a finding of level error, no state for later times; a first step that cannot be made | as said | the plan: no automatic statics after an unconverged step |
| NH10 | Negative eigenvalues of a straight column at 0.98 and 1.02 of the Euler load | 0 and 1 | closed form; shear changes it by 0.05 % |
| NH11 | A history in two halves with a file between them against one run | same bits | same operations in the same order |
| NH11 | The state of a part with another yield stress | refused | digest of part and laws |
| NH12 | What cannot be calculated is refused with words that name it (25 cases) | as said | a silent wrong model is worse than none |
| NH13 | Files: verdicts, results against closed forms, the page, the table, the digests, the same numbers as from Python; a file that ends early; 25 wrong files with the place of the error; both examples | as said | what a user sees |
| NH14 | `results.json` of the twelve older examples and of the lug before (`8729b96`) and after: every number | the same | files without the new section must not change |

**Falsifiers.** NH1 above 1e-6: the terms of the model were not taken over right. NH6 with the follower no better than the dead pressure: the pressure does not follow. NH7 above 1e-3 with the same cells: other equations than those of an established program. NH8 of order below 0.5: the accepted states are not those of the law.

**What the tests can show.** NH4 to NH6 are closed forms derived in the tests (no source was read for them); NH7 is an independent program. Nothing here is a measurement: laws with made-up numbers say nothing about a real metal or rubber.

## Not here

Contact in the file. Histories of temperature that follow from transient heat (H01, H02). Creep and rate effects in the file. Modes and buckling of a loaded state (T05). Arc length on a part: a load-controlled history ends at its limit load (T06). Refinement of the mesh during a history (C06). Cuts and lines with large displacements. Mixed cells for incompressible large strains (M03).

## Result

First run (`docs/olcumler/fd_t02_ilk_kosu.txt`): 47 passed, 16 failed. Final run: 64 passed, one missed limit kept as a strict xfail.

| Failed at first | Why | What was done |
|---|---|---|
| NH4 tube, NH9 | **two faults of the library**: cells without a limit load, and steps accepted with 4 to 100 % of the load out of balance | slice [S04](FD_S04_limit_loads.md) |
| NH1 stress at other points | **a fault of the new code**: in cells that are not parallel, curved or around the axis the stress was carried from the points of the stiffness and was off by up to 2 % | cells whose law has no memory ask the law at the point itself |
| NH10 | **a fault of the new code**: a product of sparse matrices drops zeros, the pattern was no longer symmetric and negative eigenvalues were not counted | the pattern is kept |
| NH2 rate of Newton | the first pair, 1.6e-4 to 1.8e-5, is above 30 a^1.7. The constant grows with the ratio of bulk and shear modulus of the rubber (500), which I had not thought of | **missed as registered**, strict xfail; the tangent itself is compared with differences in a new test (6e-11 to 6e-8) |
| NH5 | my bar yielded in a way that makes the energy balance exact, so that there was no order to see | heated to another temperature |
| NH7 | loads too high: CalculiX itself did not get through for T6 and the metal | lower loads (60 to 20 MPa for T10 and T6, 60 to 46 MPa for the metal) and more steps; limits unchanged |
| NH7 large displacements | the displacements were below the 20 mm that the test demands | higher loads |
| NH13 | the sentence about energy is not printed below 5 % | asked for where it is printed |

| ID | Measured | Verdict |
|---|---|---|
| NH1 | at most 7e-11 | met |
| NH2 | identities at rounding, tangent of the pressure met; rate of Newton missed in its first pair | met but for one |
| NH3 | met | met |
| NH4 | bars at rounding; bending 1e-8 and 2e-4 of the yield stress; tube 0.9998 | met |
| NH5 | 1e-13; balance 0.56, 0.14, 0.03 % | met |
| NH6 | elastica at most 1.1e-4 of the length; rubber tube 1.50037 and 1.50039 for 1.5, with the dead pressure 1.317; block at rounding | met |
| NH7 | same cells and laws 4e-7; large displacements 2e-7 (23 and 33 of 100 mm); rubber 0.01 % / 0.4 % / 0.3 % (displacement, force, stress), metal at 9.6 % plastic strain 0.05 % / 0.3 % / 0.3 %; autofrettage 0.03 and 0.12 % | met |
| NH8 | orders 1.007 and 2.000; 1.06 % and 5e-6 at 64 steps | met |
| NH9 to NH13 | as said | met |
| NH14 | all 1060 numbers of the twelve older examples (the lug is one of them) are the same | met |

**State.** What the file knows now: metals that yield (linear, Voce or Chaboche hardening) and four rubber laws, each with small or large displacements, along courses of loads; release, springback, limit load, pressures that turn with the surface. **What it does not know:** contact, creep and rates, temperatures from a transient calculation, cuts and lines with large displacements, the way beyond a limit load. Laws are given by numbers in the file; no measured material was used here.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_part_history.py::test_nh2_newton_converges_quadratically` | check corrected | `test_part_history.py::test_nh2_the_tangent_of_a_step[rubber in the plane]`, `[metal in space]` |
<!-- /vv_kapanan -->
