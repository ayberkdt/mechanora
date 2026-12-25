# DY16 — random vibration under several inputs that belong together; peaks of the von Mises stress; bursts and blows (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP05. Production code: `core/cross_spectra.py`, `core/stress_peaks.py`, `core/irregular_noise.py`, `fem/multi_axis_random.py`, rule `cqc` in `fem/base_motion.py`, post step `multi_axis_random`. Tests: `tests/toporlogy/test_multi_axis_random.py`.

## Need

`fem/random_response.py` takes one axis, one spectrum and supports that move together. Flight shakes along all axes at once, with a phase between them, and a satellite on four points is not shaken alike at all four. A table of auto and cross spectra that is read entry by entry can describe a process that does not exist, and nothing says so. The step multiplies the RMS stress by three and calls it a peak; the chance that the stress passes that level in a test of two minutes is not known to it. Nothing covers a level that rises and falls, or an excitation that is not Gaussian.

## Method

The matrix of spectra is D^½ C D^½ with auto spectra as lines in log-log and a complex coherence C that is a straight line between given matrices: a mean of positive semidefinite matrices with ones on the diagonal is another one, so that a check at the given frequencies is enough. The answer is a sum of shapes with coordinates; three small covariance matrices hold everything stationary about it. Gauss points between the points of a grid that is dense at the resonances do the integrals. The bound of the modes left out (DY11) becomes a bound of the RMS value by Minkowski. Supports that move apart give the structure its static shape between them. The von Mises stress is the length of a Gaussian vector: its share of time above a level and its rate of crossings are integrals over a sphere of at most five dimensions; the largest value in a time follows from crossings that are independent. White noise with a level that is a chain of straight lines gives covariances in closed form; blows at random times have all moments by Campbell's theorem.

**Considered and not used:** correction of a matrix that cannot exist without a word (a person has to accept it; the closest matrix is offered); Monte Carlo as a method (it is the check here); correction of the crossing rate for clumps in a narrow band (Vanmarcke; the estimate without it is on the safe side); evolutionary spectra with a shape that changes in time.

**Limits:** linear, one damping function or damping ratios, Gaussian inputs for peaks, zero mean stress. Bursts: the spectrum is taken as constant over the width of a resonance. The largest value is an estimate, exact crossing rates or not: crossings are not independent. No standard is implemented, and no compliance is claimed; the documents that were looked at, with their versions, scopes and what was read of them, are in `docs/structural_dynamics/ENVIRONMENT_STANDARDS.md`.

## Known before this commit

`ruff` and `mypy`. The shares of time above three RMS values for one, two, three and five equal components (0.27 %, 0.012 %, 0.0006 %, 1.5e-8), computed for the notes of `core/stress_peaks.py`. **Not run before this commit:** everything else, and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| RV1 | 50 tables of random complex matrices: rows met, smallest eigenvalue at 4000 frequencies between; the same tables entry by entry; impossible tables refused; other axes; closest matrix against the root of 4a³ − a − 1; level of the spectrum in NASA-STD-7001C | 1e-13, −1e-14; at least 25 of 50 fail; frequency in the message; 1e-14; 1e-6; 6.8 g to 0.05 | rounding; lines in log-log lie below straight lines; a refusal must help; rounding; alternating projections are slow; the document gives two digits |
| RV2 | 64 records of three inputs, one a copy 0.04 s later | covariance and coherence within 4.5 standard errors, the lag to the sample | nine entries: chance of a false alarm 1e-4 |
| RV3 | cantilever, viscous damping, three correlated forces against the Lyapunov equation; three modes against all | 1e-6 for displacements, 1e-5 for velocities; error ≤ bound at all places for all three quantities | tail of the band of 13 decades: 4ζω/(π ω_max) for velocities; the claim itself |
| RV4 | base with two translations and a rotation, complex coherences, against solutions of the whole system at the same frequencies; four modes; one axis against `random_response` | 1e-9; error ≤ bound; 1e-3 for stress, 1e-2 for accelerations | rounding of eigenvectors; the claim itself; that module uses another rest for accelerations and a trapezoidal rule |
| RV5 | beam on two supports against solutions with driven supports; both alike against a rigid base; independent supports strain it more | 1e-8; 1e-7; more | rounding; the static part −S R/ω² cancels only to rounding over ω²; a slow relative motion bends the beam |
| RV6 | peaks: one component, three alike, a stress that turns; mixtures against Imhof's integral; tensor against scalar estimate; many crossings against the short formula | 1e-9; 1e-5; 1e-9; 1e-4 | closed forms; the reference is cut at a finite limit; two ways to the same number; the start counts in one and not in the other |
| RV7 | 400 000 steps in time under two correlated axes: covariances, counted crossings of the von Mises stress at 1, 2, 2.5, 3 times RMS; median of the largest value in 50 stretches | 4.5 standard errors; between 0.85 and 1.04 of the estimate | 14 numbers; clumps make the true value smaller, the median of 50 has an error of 2 to 3 % |
| RV8 | correlation of oscillators against integrals; square column with nearly equal frequencies: combination of modal RMS values; a shock | 1e-6; 1 %; the root of squares is more than 1.5 times too large across; the sum bounds the history | quadrature; the rest and the band; modes that cancel; triangle inequality |
| RV9 | rising and falling level against an ODE solver and the long run; a structure; kurtosis of blows against integrals, the rule of thumb and a simulation | 1e-9, 1e-10; 0.03; 1e-6, 1 %, 4.5 standard errors | tolerance of the solver; the static part of 1 %; quadrature; terms of order ζ²; one number |
| RV10 | stress of a rod and a beam from the largest velocity; pseudo-velocity of a pulse at low frequencies; autocorrelation in closed form | 0.1 %, 3 %; 0.2 %; 1e-3, 1e-13 | mesh of 200; shear and the first column of elements; f T = 0.02; the band is cut at 0.01 f |
| RV11 | the step of a study: one input against `random_vibration`; metres and millimetres; refusal | 1 % for stress, 2 % for accelerations; 1e-7; a message | as RV4, with 12 modes there; rounding of two factorisations; nothing may pass in silence |

## Result (2026-12-25)

First run: 7 passed, 4 failed; log `docs/olcumler/dy16_ilk_kosu.txt` (two wrong import lines of the test file came before it). Last run: 11 of 11, `dy16_son_kosu.txt`. One defect of a module and one number of points were changed after the first run, and one test was wrong.

| ID | Measured | |
|---|---|---|
| RV1 | rows 8.9e-16; smallest eigenvalue between them −4.6e-16 of the trace; **entry by entry 50 of 50 tables describe a process that does not exist**; closest matrix 2.1e-15 (distance 0.52779); 6.784 g | the first run stopped: a list of pairs was not recognised (`core/cross_spectra.py`, repaired) |
| RV2 | covariance 1.5, coherence 1.1 standard errors; lag 40 of 40 samples | passed, after the same repair |
| RV3 | 6.2e-9 and 1.1e-7; three modes: error 0.03 to 0.045 of the bound, bound 0.4 %, 1.5 %, 2.5 % of the largest value | the first run compared all modes with themselves (the modes are kept in the object) |
| RV4 | 6.2e-14 and 3.2e-14; four modes 0.10 of the bound; one axis 1.6e-6 for stress, 0.25 % for accelerations | passed, after the repair of RV1 |
| RV5 | 4.0e-13 and 4.5e-13; 1.5e-14 and 4.2e-14; independent supports 8.7 times the stress | passed |
| RV6 | at most 2.6e-14 for shares and rates; mixtures 1.0e-8 and 1.9e-5, now 1.1e-6; 4.5e-13; 4.0e-9 | the share for five components had 24 points around, now 40 |
| RV7 | 1.1 standard errors; crossings at 1, 2, 2.5, 3 RMS counted 0.03354, 0.007265, 0.002325, 0.000572, computed 0.03308, 0.007265, 0.002331, 0.000581 (at most 1.1 standard errors); median of the largest value 3.50, estimate 3.67 RMS | passed |
| RV8 | 3.8e-8; frequencies 0.6 % apart; along and across the exact RMS is 1221 and 134.9, with the correlation 1221 and 134.9, root of the sum of squares 868 and 868; shock: 5706 and 320 in time, 5713 and 632 with the correlation, 4065 and 4065 without | passed |
| RV9 | 7.7e-14 and 1.1e-15; 0.684, 0.959, 1.0003 against 0.683, 0.959, 1; kurtosis 0.1998 (rule 0.2), 2e-14 against the integral, simulated 0.197 ± 0.011 | passed |
| RV10 | 0.99999 and 1.7276 (√3 = 1.7321); 5e-4; 2.5e-4 and 4e-16 | passed |
| RV11 | −1.2e-6 and 2.3e-5; metres and millimetres 5e-13; refused | passed |

**What follows for users.**

* *Three times RMS is not the largest value.* For the plate of RV11 the von Mises stress that is not passed in 60 s with probability ½ is 4.9 times its RMS value, in 120 s 5.1 times. "Three sigma" is passed several times in such a test. Whether that matters is a question for the criterion, not for the analysis; the factor should be known.
* *The root of the sum of squares is on the unsafe side along the shaking direction (29 % low) and wrong by a factor of 6.4 across* when two modes lie 0.6 % apart. The correlation repairs both for noise. For a short pulse it still gives twice the true value across: it was derived for broad-band noise that lasts.
* *Four supports that move independently* are not a base: with a spectrum of accelerations that is flat down to a fiftieth of the first frequency, the slow relative motion made 8.7 times the stress of the rigid base.
