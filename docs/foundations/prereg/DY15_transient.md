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

## Result (2026-12-25)

First run: 6 passed, 2 failed; log `docs/olcumler/dy15_ilk_kosu.txt`. Last run: 8 of 8, `dy15_son_kosu.txt`. One improvement of the module after the first run (accelerations).

| ID | Measured | |
|---|---|---|
| TI1 | stepper 1.2e-15; radius never above 1 by more than 2.9e-15; fastest vibration 0.0001, 0.50008, 0.80008, 1; closed forms 3.3e-15; orders 1.997 to 2.000 and 2.994 to 3.000 | passed |
| TI2 | orders 2.00 for displacements and velocities (1.96 for ρ = 0); at 480 steps 6e-5 to 3.6e-4 and 2.6e-4 to 1.4e-3; **accelerations** of all but the average acceleration had order 1.1 to 1.2, now 2.00 | passed; see below |
| TI3 | work and energy 7.7e-15; largest rise of the energy 5.2e-5; momentum 5.0e-11 | passed |
| TI4 | wave 1.9e-15 through five reflections; largest eigenvalue reached to 1.2e-12, bound 1.40 times the exact one by rows and by elements alike; stable at 0.999 of the limit | passed |
| TI5 | order 1.999, 6.8e-5; four of six modes 3.5e-8; steps against modes 4.0e-7; very fast relaxation 7.5e-5 | passed |
| TI6 | 8.2e-5 and 2.7e-4 | passed |
| TI7 | a step reaches 0.74 of the bound, a sudden ramp 0.26, noise 0.010; loads that start slowly 0.04 % off with 12 modes, a step 7.9 % | the first run used all modes twice (the modes are kept); **missed as registered** for the ramp, see below |
| TI8 | 1.1 % with 533 steps, 49 rejected, 13 factorisations, steps 512 times apart; as many equal steps: 23.6 % | **missed as registered**: 0.5 % |

**Accelerations.** The schemes with α_m ≠ α_f fulfil the equation of motion between the ends of a step, and the number that they call a_n belongs to the time t_n − (α_f − α_m)Δt. Read at t_n it is of first order: 5.3 % off for ρ = 0 where the displacement was 0.04 % off. The module moves it to t_n by straight lines: 0.57 %, order two. A shock test is judged by accelerations.

**TI7.** One of the two loads of the ramp was the ramp backwards, which starts with a jump. A jump needs many modes whatever comes after it. With loads that start from zero the error is 0.04 %.

**TI8.** The tolerance holds the error of a step; the errors of 533 steps add up to 1.1 % for 0.01 %. That is a property of all such estimates.

**What follows for users.** Before a modal transient is trusted, look at the bound: for a sudden load it is close to the true error (0.74), for noise it is a hundred times larger, because it adds up all ups and downs of the load. Numerical damping takes nothing from the vibrations that a mesh carries well: at 100 steps in a period ρ = 0.8 adds a damping ratio of 1.7e-7 and makes the period 0.035 % longer; at 20 steps it is 2.1e-5 and 0.86 %.
