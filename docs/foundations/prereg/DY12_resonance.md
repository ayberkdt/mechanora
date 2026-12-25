# DY12 — resonance: poles, antiresonances, and the largest response of a band with a proof (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP02, section 2.2; repairs audit finding F5 (a peak between two sampled frequencies is missed). Production code: `solvers/enclosure.py`, `solvers/nonlinear_eigen.py`, `fem/resonance.py`; `curvature` of the damping models. Tests: `tests/toporlogy/test_resonance.py`.

## Need

The repository judges a harmonic response at the frequencies that the user lists. With a loss factor of 1e-3 the peak is as wide as a thousandth of its frequency, and nothing tells the user that the list has missed it. There are no poles of damped structures, no antiresonances and no damping from a measured width.

## Method

The modal expansion of DY11 with its bound is a formula in ω. First order Taylor models enclose it on intervals, and branch and bound finds its largest value: lower and upper bound of the maximum over the continuous band, the modes left out included. Poles come from a small problem in the space of the undamped modes and one or two inverse iterations in the full one; zeros from the same with a bordered matrix.

**Considered and not used:** level sets (Boyd and Balakrishnan, Bruinsma and Steinbuch): quadratically convergent, but they decide with a tolerance whether an eigenvalue lies on the axis and need polynomials in s; they are the independent reference of RS3. Contour integrals for the poles (many factorisations). A denser sweep (no density is a proof).

**Limits:** one damping function for the whole structure, or damping ratios of the modes, for the proof; several materials need DY13. Rounding is covered by a margin, not by directed rounding, and the modes are taken as exact (their certified error is 1e-12 or so, which matters when the loss factor is not much larger). The method for the poles is one for light and moderate damping.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the three modules, `curvature`, and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| RS1 | arcs of a formula with five modulus functions and random fractions, 300 times 40 intervals of widths from 1e-6 to 0.3, against 41 values in each; rest of a tenth of the interval | never outside; 0.005 to 0.02 | the claim itself; second order |
| RS2 | oscillators with ratios from 1e-6 to 0.25: largest displacement, velocity, acceleration and their places in closed form; evaluations | inside to 1e-9; 2e-6 wide; place to 1 % of the half width; at most 3000 | rounding of 1 − x² next to a pole at 1e-6 is 1e-10; rtol 1e-6 for both ends; √(2 rtol) = 0.14 % of the half width; about 10 per halving and side for 20 halvings |
| RS3 | largest gain of twelve systems with two forces and three places, two dampings, wide and narrow bands, against level sets | the reference lies inside to 1e-8 | tolerance 1e-10 of the reference, its axis test 1e-7 |
| RS4 | cantilever with 162 unknowns, loss factor 1e-3, few modes: contains the maximum of all modes; sweeps of 100, 1000 and 10 000 frequencies | contained; enclosure at most 1 % wide; the sweep of 100 sees at most 60 %; at most 3000 evaluations | the claim itself; two corrections with modes up to twice the band leave (1/4)² of a small static rest; a hundred points for a relative width of 1e-3 |
| RS5 | poles of one material against its oscillators for three models, with a double mode; two materials and a damper against the quadratic problem with internal variables; pole sum against the direct solution | 1e-11; none missing; 1e-9 | backward error 1e-14 times the condition; as many oscillating poles as modes; residues of 20 poles added |
| RS6 | zeros at the driving point against the structure with this place held; one between two resonances; with structural damping; for a force and a place apart against a dense pencil | 1e-9 | two eigenvalue solutions of condition 1e4 |
| RS7 | damping from the width, both rules, ratios up to 0.3; peaks of a cantilever against 400 001 frequencies; two resonances that overlap | 1e-9; places to 1e-5; one peak | tolerance of the root finder; the spacing is 5e-6 |
| RS8 | refusals: no damping in a band with a resonance (without one it is answered), strong damping, gyroscopic terms, wrong input; frequency margins | — | — |

## Result

Not run yet.
