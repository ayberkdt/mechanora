# DY4 — counting eigenvalues, missed copies, bounds; repair of findings F1 and F7 (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP01 of the structural dynamics program (repeated eigenvalues, spectrum slicing, error of eigenvalues). Production code: `solvers/eigen_count.py`; `fem/modal.py:lowest_modes` and `fem/buckling.py:largest_inverse_factors`, which are behind every frequency and every buckling factor of the repository. Tests: `tests/toporlogy/test_eigen_count.py`.

## The findings

**F1** (audit): `lowest_modes` misses copies of repeated eigenvalues in 2 of 900 cases, without any sign. **F7** (found today, while this slice was written): `largest_inverse_factors` has the same fault and it is more frequent, 11 of 210 cases of square columns and plates (`impl/audit_missed_buckling.py`, reference: dense algebra). The next larger value takes the place of the missing copy, so that every value from there on is wrong. Both functions run one Lanczos iteration from one start vector, which holds one vector of each eigenspace; copies come in through rounding, late.

Why it matters: symmetric designs have repeated modes, and an optimiser that raises the lowest frequency makes modes meet. The derivative of an aggregate over a group of modes is right only if the group is complete.

## Method

A second, short iteration in the complement of what was found, with the same factorisation. Its first look has a relative residual of 1e-3; it goes on to full accuracy only when its value comes within 0.2 % of the last one found. When nothing is missing, the result of the first iteration is returned as it is, bit for bit.

The proof of completeness is the count: the negative pivots of K − σM. The nearest eigenvalue is found by inverse iteration, and the count is refused when that eigenvalue is not a thousand times farther away than the shift that the error of the factorisation causes there. `modes_in_band` cuts a band by counting and is done when it has as many modes as were counted. `enclosures` turns residuals and a counted gap into bounds of eigenvalues and of the angle of eigenspaces.

**Considered and not used:** a block Lanczos method (finds multiplicities up to its block size, changes every number that the repository has, and costs more solutions for single eigenvalues); a random restart (needs as long as the first run); a count after each eigenvalue solution in optimisation (another factorisation for each step; it is offered, not imposed); interval arithmetic.

**Limits:** K and M real and symmetric, M positive definite for counts and bounds; rounding in the residual is not part of the bounds; the second iteration rests on a random start vector and is a check, not a proof.

## Known before this commit

The counts of F1 and F7 above. The new module was type-checked; neither it nor the changed production functions have been run. In this commit the production functions are already changed.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DE1 | counts of 40 random indefinite pencils at 480 shifts, and of five finite element models at 50 shifts each, 20 of them at relative distance 1e-6 from an eigenvalue, against dense algebra; at an eigenvalue the count is refused | no wrong count; at most 2 % refused on random shifts; all refused at eigenvalues | a count is an integer |
| DE2 | F1: six models with k = 1 … 30 against dense algebra; the known failures are among them; where one run was complete, the result has the same bits | none incomplete (1e-8 of the next eigenvalue) | separates a missing copy from rounding by six orders |
| DE3 | F7: three square columns with k = 1 … 24 | none incomplete | as DE2 |
| DE4 | six equal structures side by side, multiplicity 6 and 12, k = 1 … 40; the same through a band | none incomplete; at least 10 incomplete before; 1e-9 | as DE2; Rayleigh–Ritz to rounding |
| DE5 | all modes of eight bands, two of them narrow or empty, with slices of 40 and of 5 modes: number, values, span, orthogonality | exact number; 1e-11; angle 1e-6; 1e-10 | rounding of ‖K‖ over the band; the angle is rounding over the smallest gap at the edge of a band |
| DE6 | bounds of 1080 eigenvalues from disturbed vectors, half of the pencils with a double eigenvalue, and of the angles; a pencil of order two in closed form; a real model with a counted gap; **control:** a gap claimed ten times too large | every bound holds (room 1e-13 of the largest); 90 % of the bound is reached; relative width 1e-10; the control fails | rounding of the reference |
| DE7 | refusals | — | — |

The number of further solutions is measured in DE2, the time of an eigenvalue solution before and after on three models in a separate script; the numbers go into the result. The 900 cases of the audit and the 210 of F7 are repeated outside the test suite.

Existing checks that must still pass with their old limits: `test_modal.py`, `test_buckling*.py`, `test_mesh_responses.py`, `test_independent_*.py`, `test_laminated_shell.py`, `test_eigen_reliability.py`.

## Result (2026-12-25)

First run: 3 passed, 5 failed; log `docs/olcumler/dy4_ilk_kosu.txt`. Last run: 8 of 8, `dy4_son_kosu.txt`. All cases of the two findings and the times: `docs/olcumler/ozdeger_kopyalari.py`.

| ID | Measured | |
|---|---|---|
| DE1 | no wrong count at 480 + 250 shifts, none refused among the random ones, 50 of 50 refused at eigenvalues; a shell with massless rotations is included | first version refused 49 of 50, see below |
| DE2 | 2 of 180 incomplete before, none now; 178 of 178 with the same bits | criterion corrected, see below |
| DE3 | 10 of 72 incomplete before, none now | passed |
| DE4 | 7 of 40 incomplete before, none now; band of 48 modes to 1e-15 | control **missed as registered** (10 of 40) |
| DE5 | number exact in all bands; values 8.2e-15, angles 2.6e-13; 3 to 5 factorisations with slices of 40 | with slices of 5 the first version failed, see below |
| DE6 | all 1080 values and all angles inside their bounds; largest error 0.21 of the bound, 0.948 for the pencil of order two; the claimed gap breaks the bound; relative width for the cube 5.3e-15 | passed |
| DE7 | all refused | passed |
| audit | F1: 900 cases, 2 incomplete before, 0 now. F7: 210 cases, 11 before, 0 now | |

**Two defects of the new module that the first run showed.**

1. *A group of equal values beside the shift.* With slices of five modes the band of a free cube is cut down to the six zeros, and the shift lands at 3e-10 from them. The iteration in the complement subtracted Φ(λ − σ)⁻¹Φᵀb from the solution: numbers of 1e9 whose rounding is larger than what was looked for. It now projects on both sides (`complement`). The production functions use the same operator. Bands with more equal values than the size of a slice also were cut for ever, because the smallest width was relative to the ends of the slice, which go to zero together; it is relative to the band now.
2. *A count at an eigenvalue that was not refused*, 1 of 50: the distance (1e-16) was itself rounding and the factorisation happened to be better. The error is now at least that of rounding the entries of K − σM.

**Two criteria that I had set wrongly.** DE2 compared with 1e-8 of the next eigenvalue; for a free cube and k < 6 that eigenvalue is zero, and five correct results counted as failures. The scale is now at least the seventh eigenvalue. DE4 asked for ten failures of the old function as a control; there are seven, which shows the same thing.

**Price.** 18 further solutions as a rule, 31 on average over the small cases, where values often lie close to the last one. For an eigenvalue solution with its factorisation (one core): 13 120 unknowns in the plane +34 %, 20 280 in space +9 % for 6 modes and +21 % for 20, 79 380 in space +34 %. There is no switch for it. A frequency that is wrong without a sign costs more than a third of its time, and an optimiser meets repeated modes by its own work.

**What follows for users.** A list of buckling factors or frequencies of a symmetric structure from an earlier version can lack copies: the values were right, but one of them stood for two, and the list went too far up. The lowest value was never affected in any case that I ran. A proof that no frequency lies below a number is `SpectrumCounter(K, M).below(σ)`.

**Changed later the same day (DY8).** Bounds in the inverse form for massless unknowns, and values whose intervals overlap are bounded together; the check DE6b was added post hoc: 600 values of pencils with a singular mass matrix, all inside.
