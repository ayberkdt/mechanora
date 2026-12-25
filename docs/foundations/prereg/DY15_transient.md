# DY15 — linear vibration in time: schemes, relaxing materials, steps that follow, exact modes with a bound, explicit waves (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP04 (section 4.1, linear part), WP03 (damping in time) and WP05 (modal transient response, truncation error). Production code: `solvers/time_schemes.py`, `fem/transient.py`. Tests: `tests/toporlogy/test_transient_response.py`.

## Need

`fem/dynamics_newmark.py` integrates the grid with the average acceleration for a design study. It has no numerical damping, no general mesh or shell, no moving supports and no relaxing materials; `BaseMotion.history` covers a shaking base from modes. Nothing gives the error of the modes that are left out in time, chooses a step, or knows the step that is safe for an explicit scheme.

## Method

One family of schemes with the coefficients of Newmark, Hilber–Hughes–Taylor and Chung–Hulbert, whose effect on an oscillator is computed and not quoted. Relaxing materials keep one vector for each material and relaxation time and are advanced exactly for a displacement that is a straight line in the step. Modes are integrated exactly by matrix exponentials; the others answer without delay, and the bound of what that misses follows from the step response of an oscillator, whose distance from its static answer never exceeds that answer. The step of an explicit scheme is safe by a bound of the largest eigenvalue.

**Considered and not used:** Bathe's two-step composite scheme (two solutions for each step; its damping is that of ρ = 0 at half the step); fourth order schemes (loads and corners of loads limit the order); exponential integrators for the whole structure (matrix functions of large matrices; the modes do this for a small one).

**Limits:** linear. No bound for a relaxing material (there the modes left out creep without delay, which is an approximation without a number). The bound holds for displacements and what follows from them linearly, not for accelerations. The error estimate that chooses the step is an estimate.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** both modules and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| TI1 | seven schemes: the stepper against the matrix of an oscillator over 50 steps; spectral radius for ωΔt from 0.01 to 10 000, with and without damping; radius of the fastest vibration; period of two schemes in closed form; orders | 1e-12; not above 1 by more than 1e-12; ρ to 2e-3; 1e-12; 2 and 3 to 0.02 | rounding; stability; ωΔt = 1e6 stands for infinity; rounding; two steps a factor of two apart |
| TI2 | cantilever with viscous damping under two smooth loads against all modes integrated exactly | order at least 1.9 for displacement and velocity; 2 % with 480 steps | second order; 60 time units over the first period |
| TI3 | work against energy over 2000 steps; energy after the load with numerical damping; linear and angular momentum of a free body with seven schemes over 1000 steps | 1e-10; falls, single rises below 2 %; 1e-10 | rounding of 2000 steps; the scheme is dissipative in its own norm, not in the energy; rounding |
| TI4 | rod hit at its end with a step of one element for each time step against d'Alembert's wave with images; bounds of the largest eigenvalue; stability just below the limit, refusal above | 1e-11; reached ≤ exact ≤ bound ≤ 1.5 times the exact one for the elements; bounded over 2000 steps | the scheme is exact for this step; theorem; the ratio of a square element to its mesh is close to one |
| TI5 | two materials, one relaxing, against an ODE solver with internal variables; one material from modes; steps against modes; a relaxation time of 1e-5 with a step of 0.5 | order 1.9, 1e-3; 1e-2 with four of six modes; 1e-4; 1e-3 | second order; two modes without delay; step of 1/300 of the period; the fast branch is gone after a step |
| TI6 | sine load until the start has died out against the frequency response, two materials | 1e-3 | 200 samples in a period: (2π/200)²/12 = 8e-5, twice, and the rest of the start |
| TI7 | 4 and 12 modes against all under a step, a ramp and noise, two loads | error ≤ bound; 1 % for the ramp with 12 modes; bound at most 50 times the error | the claim itself; slow load; a step is the worst case |
| TI8 | pulse and slow load: steps that follow against equal ones, as many; refusals | 5e-3 for a tolerance of 1e-4; at most 14 factorisations; equal steps at least twice the error | errors of 1000 steps add up; steps are powers of two; the pulse needs short steps |

## Result

Not run yet.
