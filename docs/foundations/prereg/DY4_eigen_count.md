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

## Result

*(after the first run)*
