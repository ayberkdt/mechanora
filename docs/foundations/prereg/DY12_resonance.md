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

## Result (2026-12-25)

First run: 3 passed, 5 failed; log `docs/olcumler/dy12_ilk_kosu.txt`. Last run: 9 of 9 (RS5b added), `dy12_son_kosu.txt`. Two repairs in `solvers/nonlinear_eigen.py`; the enclosure was right from the start.

| ID | Measured | |
|---|---|---|
| RS1 | values reach 0.9998 of the rest and never leave it; a tenth of the interval leaves 0.00999 of it | passed |
| RS2 | inside for all 40 cases, 9.8e-7 wide, place to 0.04 % of the half width; 155 evaluations at a ratio of 1e-6, 103 at 0.25 | passed |
| RS3 | −7.9e-7 to +3.5e-11 below and +2e-12 to +8.6e-7 above the reference, 58 to 140 evaluations | passed |
| RS4 | contained, −6.3e-6 and +3.1e-5, 145 evaluations. A sweep of 100 frequencies sees 68 % of the peak, 1000 see 96 %, 10 000 see 97 % | **missed as registered**: I had asked for 60 % |
| RS5 | 2.6e-13 for three models; 9 of 9 poles of two materials 1.3e-15; residues 4.7e-14 | failed first: residues of the double mode 6.6 % wrong, repaired |
| RS5b | ten poles of a cantilever with a lossy third from ten modes, 19 factorisations: 1.7e-13, and they are the ten lowest of 162 | added; found the second error |
| RS6 | 6.2e-13 with and without damping; one zero between any two resonances; force and place apart 4.4e-14, two of six zeros off the axis | failed first: no convergence, repaired |
| RS7 | rules for the width 8.4e-14; four peaks to 5e-7; two resonances with an overlap of 10 have one peak | the reference grid was coarser at the lowest peak than I had reckoned (4e-5 of it) and is refined now |
| RS8 | all refused | failed first: an overdamped mode came back as one of its two real poles, now refused |

**Repairs.** (1) The vectors of a double pole were scaled one by one and not made orthogonal to each other in T′; the poles were right and the residues were not. (2) Two starts at a double pole could end at one vector. Equal poles are taken from one solution now and finished as a block. RS5b found this; the registered checks had double modes only where the small space was exact from the start. (3) New directions were dropped when they were smaller than 1e-10 of the vector that held them. These are the directions that matter in the last round.

**What the proof costs.** 145 evaluations of a formula, against 10 000 frequencies that see 97 %. The number of evaluations grows by 50 from a damping ratio of 0.25 to one of 1e-6.

**The usual rule** (ω₂ − ω₁)/ω for the loss factor is 5e-7 off at a ratio of 0.001, 0.13 % at 0.05 and 5.4 % at 0.3. The rules in `damping_from_width` are exact for one resonance.
