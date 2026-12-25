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
| DQ5 | proportional damping in closed form, also beyond critical; round shaft in its turning frame, ±i(ω ± Ω); internal damping makes it unstable above ω and not below | 50 κ·eps; 1e-13; exact verdicts | as DQ3 |
| DQ6 | sparse against dense for a cantilever with dashpots, gyroscopic coupling and an unsymmetric term, four shifts, left vectors, condition | 1e-11; residuals 1e-13; condition within 50 % | rounding times the condition; the norms of sparse matrices are estimates |
| DQ6b | four equal structures, k = 2, 4 … 24: complete; **control:** one run of the library | none incomplete; at least 3 incomplete | separates a copy from rounding |
| DQ7 | left vectors: derivative of λ against differences for 20 random problems | 1e-4 | central differences with 1e-4: h² times third derivatives of order κ² |
| DQ8 | refusals | — | — |

## Result

*(after the first run)*
