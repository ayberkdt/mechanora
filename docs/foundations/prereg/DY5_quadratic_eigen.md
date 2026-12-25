# DY5 — quadratic eigenproblems: damped, gyroscopic, circulatory, singular (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP01 of the structural dynamics program (nonsymmetric, complex, quadratic and polynomial eigenproblems, singular matrices, backward error, condition). Production code: `solvers/polynomial_eigen.py`. Tests: `tests/toporlogy/test_polynomial_eigen.py`.

## Need

The repository has no solver for λ²M + λC + K. Its damping is one ratio per mode or proportional, for which the undamped modes are enough. A discrete damper, a rotor, internal damping in a rotating shaft, friction or an aeroelastic term have no such modes: they need complex modes, left and right vectors, and a verdict on stability.

## Method

Dense: scaling (Fan, Lin & Van Dooren; the two groups of a strongly damped problem apart), second companion form, deflation of the zero and infinite eigenvalues that the ranks of K and M show, QZ, one Newton step for every pair that is not at rounding, backward error and condition number of every pair. The deflation is written as constraints: the rows of the first block without λ are solved exactly by a basis of their null space, which leaves a pencil of the order rank K + rank M.

Sparse: Arnoldi with a shift on (x, λx), in which only Q(σ) is factorised; copies of repeated eigenvalues from an iteration in the complement of the invariant subspace that was found, the fault of findings F1 and F7 in its form for matrices without symmetry; left vectors from the same factorisation.

**Considered and not used:** the first companion form for the dense case (the vector x is recovered less accurately for small |λ|); structure-preserving methods for symmetric or gyroscopic problems (SOAR, Hamiltonian Schur forms: eigenvalues exactly on the imaginary axis, for a code of its own; the error of the present one is measured instead); contour integrals (many factorisations); a polynomial of higher degree (no use for it in the program yet).

**Limits:** eigenvalues that share one vector are ill conditioned by nature, and the condition number says so; the ranks of M and K are decided at n·eps; matrices that depend on the frequency are the subject of DY10.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the module and every test below. The benchmark numbers were read on 2026-12-25: matrices and table 2 of Meijaard et al. 2007 in the paper; the 3 × 3 example of Tisseur & Meerbergen 2001 is from memory and is checked by its own determinant (its five finite roots are closed numbers).

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DQ1 | bicycle: 44 eigenvalues for 0 … 10 m/s against the published table; real part zero at the published weave and capsize speeds; the double root at 0.684 m/s with its condition number; stability verdicts | 2e-12; 1e-12; 1e-5 and κ ≥ 1e5; exact | the table and the matrices have 14 decimals and the derivative of λ to them is of the order 10 to 100; a double root moves with the square root of rounding |
| DQ2 | singular M: roots 1/3, 1/2, 1, ±i, ∞; a free damped block with six zero eigenvalues split off and six more | 1e-13; numbers exact, zeros 1e-10, others 1e-10 | rounding; rounding times the condition, 1e3 |
| DQ3 | 150 constructed problems with roots in closed form, up to two at zero and two at infinity: numbers, error over κ·eps, backward error, left vectors | exact; 50; 1e-14; 1e-13 | first order perturbation theory with a backward error of a few eps·√n |
| DQ4 | five sets of units with sizes from 1e-3 to 1e11, weak and strong dampers: backward error; **control:** the pencil without scaling | 1e-14; at least 1e-10 for one of them | as DQ3; the scaling is the reason for the method |
| DQ5 | proportional damping in closed form, also beyond critical; round shaft in its turning frame, ±i(ω ± Ω); internal damping makes it unstable above ω and not below | 50 κ·eps; 1e-13; exact verdicts | first order perturbation theory, as for DQ3 |
| DQ6 | sparse against dense for a cantilever with dashpots, gyroscopic coupling and an unsymmetric term, four shifts, left vectors, condition | 1e-11; residuals 1e-13; condition within 50 % | rounding times the condition; the norms of sparse matrices are estimates |
| DQ6b | four equal structures, k = 2, 4 … 24: complete; **control:** one run of the library | none incomplete; at least 3 incomplete | separates a copy from rounding |
| DQ7 | left vectors: derivative of λ against differences for 20 random problems | 1e-4 | central differences with 1e-4: h² times third derivatives of order κ² |
| DQ8 | refusals | — | — |

## Result (2026-12-25)

First run: 6 passed, 3 failed; log `docs/olcumler/dy5_ilk_kosu.txt`. Last run: 9 of 9, `dy5_son_kosu.txt`. Nothing in the solver was wrong; the three failures are mistakes of the checks.

| ID | Measured | |
|---|---|---|
| DQ1 | 44 eigenvalues 8.6e-13 at most; weave speed 1.1e-14, capsize speed 0; double root 1.8e-7 with κ = 4.2e8; stable at 5 m/s, unstable at 3 and 8 | the table passed; a further line of the test failed, see below |
| DQ2 | five finite roots 1.1e-15, one infinite; free body: 6 zeros split off, 12 in all, the largest 7.6e-16; others 5.2e-14 | passed |
| DQ3 | numbers of zero and infinite roots right in 150 of 150; error 3.4 κ·eps at most; backward error 8.9e-16 | passed |
| DQ4 | backward error 8.9e-16 for all five sets of units; without scaling 7.9e-15, 2.6e-4, 1.1e-9, 5.7e-8 and 1.6e-6 | passed |
| DQ5 | 8.0 κ·eps at most, 128 real eigenvalues beyond critical damping; shaft 8.9e-16; stable at 0.5 and 0.95 ω, unstable at 1.05 and 2 ω | passed; the test compared 0.95 with 0.9499999999999998 |
| DQ6 | 9.2e-15 at most, backward error 3.7e-14, left vectors 9.3e-16 | passed |
| DQ6b | one run is incomplete in 6 of 12 cases, the module in none | passed |
| DQ7 | 7.9e-6 | **missed as registered** (2.0e-4 with the step 1e-4), see below |
| DQ8 | all refused | passed |

**DQ1.** I had added κ ≤ 1e3 at 5 m/s to the test, as a contrast to the double root, without writing it into the table. The capsize eigenvalue −0.323 has κ = 2.5e3 there, because it is small against the others. The contrast is now 1e4.

**DQ7.** The third derivative of an eigenvalue grows like κ³ and not κ², so that the step was too long. With 2e-5 the error is smaller by the square of the ratio, as it must be.

**Speed.** The first version took left vectors from one singular value decomposition per eigenvalue, 77 s for 336 unknowns. They now come from the same algorithm applied to the adjoint matrices, and the norms are computed once: 6 s for all 672 eigenvalues with both sets of vectors (one core), of which the QZ algorithm takes most.

**What follows for users.** `stable` is a verdict on λ²M + λC + K and nothing else: no gyroscopic term that was left out can show up in it. Without scaling, a structure in SI units can lose twelve of its sixteen digits.
