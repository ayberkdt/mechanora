# DY13 — adaptive frequency sweep: a small model with a bound for any passive damping, and rational fits of samples (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP02, section 2.3. Production code: `solvers/reduced_response.py`, `solvers/rational.py`, `FrequencyResponse.reduced`, `band_peak` for several materials. Tests: `tests/toporlogy/test_reduced_response.py`.

## Need

DY11 and DY12 answer for a structure with one damping function. A rubber layer, a damper or a bolted joint couples the modes; then only one full solution after another is left, and nobody says whether the frequencies between them matter. Measured responses have no matrices at all.

## Method

A Galerkin model in the span of the undamped modes, the static answers and a few full solutions. The error of a response is the product of the residuals of the force and of the place. The dissipation of a passive structure bounds the inverse from below, so that the product divided by β is a bound; it costs one real factorisation and one solution for each vector and matrix. The frequency of the next full solution is where the bound is largest. For samples without matrices: the AAA algorithm with common poles for several functions.

**Considered and not used:** the smallest singular value of T(iω) at each frequency (as many factorisations as a sweep); a bound from the undamped modes with the damping as a perturbation (fails for a soft layer with a loss factor near one); second order Krylov subspaces from one frequency (many vectors far from it; the greedy choice places the frequencies); an estimate instead of a bound where the bound exists.

**Limits:** symmetric matrices; every part, or the mass, must lose energy, otherwise there is an estimate and it is called one. The bound is known where it is evaluated: the grid is a tenth of a half width apart next to each resonance of the small model. A rational fit knows only what the samples show.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the modules, their use in `fem`, and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| AD1 | cantilever of 270 unknowns with a soft lossy part, three kinds of damping, one force, two places: 500 frequencies against dense solutions | error ≤ bound; bound ≤ 2e-6 of the largest response; proven | the claim itself, up to 1e-11 for the rounding of the reference; asked for 1e-6 on the grid |
| AD2 | the same without modes to start from, tolerances 1e-2 to 1e-8 | error below each; at most 25 solutions, at most 12 more for six more digits | exponential: six resonances, two vectors for each solution |
| AD3 | a part without damping: no bound is claimed, the error of the estimate's model; the band maximum is refused; with a loss factor of 1e-4 it is given | error ≤ 1e-6; relative width 1e-3 | tolerance; rtol 1e-4 twice and the bound |
| AD4 | largest acceleration over two places of four structures with loss factors from 0.1 to 1e-4 against dense solutions around every pole | inside to 1e-9 and 2e-6; width 1e-3 | the reference is known to 1e-10; the bound of the grid may be missed between its points by its own size |
| AD5 | rational function with ten poles from 300 samples; structure from 600 samples with three places; the same with 0.1 % noise | poles 1e-9, residues 1e-7, between the samples 1e-11; poles 1e-5; 1 % | tolerance 1e-13 times the sensitivity of poles 0.01 from the axis; tolerance 1e-9; noise over the damping ratio of 0.005 and the root of the number of samples in a peak |
| AD6 | full solutions for 1e-4 of the largest response at all frequencies: straight lines, greedy rational function, small model | small model not more than the rational function; more than 1000 for lines | two residuals against one; curvature of a peak with a loss factor of 0.005: spacing of 1 % of the half width |
| AD7 | block of 20 000 unknowns: time of a full solution and of 1000 frequencies of the small model | error 1e-4; the times are a measurement | tolerance |
| AD8 | refusals: gyroscopic terms, a part that feeds the vibration, wrong bands, too few solutions, wrong samples | — | — |

## Result (2026-12-25)

First run: 6 passed, 2 failed; log `docs/olcumler/dy13_ilk_kosu.txt`. Last run: 8 of 8, `dy13_son_kosu.txt`. The small model was not changed.

| ID | Measured | |
|---|---|---|
| AD1 | error at most 0.22 of the bound; bound 1.1e-8 to 5.3e-8, error 2.6e-12 to 7.9e-10 of the largest response; 36 to 40 vectors, 6 to 7 full solutions, proven in all three | passed |
| AD2 | 6, 9, 9 and 11 solutions for tolerances 1e-2, 1e-4, 1e-6, 1e-8; errors 3.9e-5, 2.0e-8, 2.0e-8, 6.8e-13 | passed |
| AD3 | "not proven", error 4.0e-8 with 7 solutions; band maximum refused, and given for a loss factor of 1e-4 | passed; the estimate was 8.8e-9, a fifth of the error |
| AD4 | −5.0e-6 to −8.2e-9 below, +8.6e-5 to +1.0e-4 above; 248 evaluations at a loss factor of 0.1, 1375 at 1e-4 | passed |
| AD5 | poles next to the samples 3.8e-15, residues 1.6e-13, between the samples 4.5e-16; structure 4.5e-8 | **missed as registered** twice, see below |
| AD6 | straight lines are 90 % off with 1000 frequencies, 37 % with 10 000, 0.5 % with 100 000; rational function 14 solutions, small model 5 (error 5.8e-10 where 1e-4 was asked for), 0 when the modes are there already | passed; the count for lines had no end and became this table |
| AD7 | 20 250 unknowns: modes and model 31.6 s with 4 full solutions, 1000 frequencies 0.007 s, one full solution 3.2 s; error 3.0e-9 | measurement |
| AD8 | all refused | passed |

**AD5.** (1) The five poles at negative frequencies lie far from every sample and are known to 2.9e-6 only. That is conditioning, not a defect. (2) With 0.1 % noise the algorithm loses modes: with errors measured against the largest value it finds two of five to 1 %, with every sample weighted by its own size three; the others are 7 % off. It takes the values at its support points as they are, noise included. An estimate from noisy measurements needs least squares over all samples; that is not done here, and the module says what it is for.

**A bound that is far too large costs little.** In AD1 it is 4 to 90 times the error at the frequency where it comes closest to it, and the largest bound is 67 to 20 000 times the largest error. The next full solution takes the error down by a factor of 100 to 1000 (AD2), so that the pessimism costs one solution of six.

**What follows for users.** For one damping function use `modal`; for several materials `reduced`. A sweep with fixed steps has no place in a structure with light damping: ten thousand steps over seven resonances with a loss factor of 0.005 still miss a third of a peak between two of them.
