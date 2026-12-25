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

## Result

Not run yet.
