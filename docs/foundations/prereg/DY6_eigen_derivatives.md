# DY6 — derivatives of eigenvalues and eigenvectors, single and repeated, first and second (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP01 of the structural dynamics program (derivatives of eigenvalues, eigenvectors and invariant subspaces; second derivatives; no new factorisation). Production code: `solvers/eigen_derivatives.py`. Tests: `tests/toporlogy/test_eigen_derivatives.py`.

## Need

The repository differentiates eigenvalues, and symmetric functions of a group of them. It has no derivative of a vector. Agreement with a target shape, a node that must not move, the energy of a mode in a region, a modal transfer function, the interaction of two modes near a veering and a robust frequency (second derivative) all need one.

## Method

The singular system (K − λM)x = r is solved on the complement of all modes up to λ, where it is positive definite, by conjugate gradients with the factor of K that the eigenvalue solution has used. For a repeated eigenvalue the derivative of the span is taken, and the rates of the single values come from the eigenvalues of a small matrix. One adjoint solution for each vector serves any number of parameters.

**Considered and not used:** Nelson's method (fixes one entry of the vector and factorises a changed matrix for every mode); the bordered system (indefinite, one factorisation for every mode; it is the reference of the checks); the sum over all modes (needs all of them); a contour integral of the resolvent (many factorisations; the projector is differenced instead).

**Limits:** symmetric K and M; the vectors must hold all modes up to the group, which DY4 makes sure of; the number of iterations grows when the next eigenvalue that is not among the vectors comes close, and the function then asks for more modes; a function that is not invariant inside a group is refused, because it has no derivative.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the module and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DV1 | derivative of three vectors of ten random pencils against fourth order differences and against the bordered system; six modes of a structure with random moduli against the bordered system; iterations | 1e-7; 1e-10; 1e-9; at most 80 | h⁴ = 1.6e-11 times fifth derivatives that grow with the inverse gap to the fifth; rounding times the inverse gap; the residual of 1e-13 times the inverse gap |
| DV2 | double modes of a square: rates against sorted eigenvalues, span against differences of the projector, also when the pair is split by 1e-4 | 1e-3; 1e-7 | one-sided difference with 1e-5 times second derivatives over the gap; as DV1 |
| DV3 | adjoint: a function of a vector (agreement with a target, energy in a region, eigenvalue) for three modes in the moduli and densities of all elements, and an invariant of a double pair | 1e-6; both ways of evaluation 1e-10 | as DV1 with a structure of 300 unknowns; rounding |
| DV4 | second derivatives: the system of two masses in closed form at five places across its veering; random pencils with mixed terms | 1e-11; 1e-5 | rounding times the inverse gap; second differences with 2e-3 lose half of the digits |
| DV5 | rates of eigenvalues of ten quadratic problems without symmetry | 1e-7 | as DV1 |
| DV6 | refusals: a missing lower mode, a group with a hole, a mode of the group that was left out, no convergence | — | — |

## Result

*(after the first run)*
