# DY14 — design for a band of frequencies: peaks, mean square, stress, and bands without a resonance (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP02, section 2.4, and the linear part of WP12. Repairs finding F5 for design responses. Production code: `optimization/band.py`; YAML responses `band_peak`, `band_rms`, `band_stress`, `excluded_band`, post step `frequency_response`; `Together` in `core/damping.py`; moving supports in `band_peak` of `fem/resonance.py`. Tests: `tests/toporlogy/test_band_design.py`.

## Need

`harmonic_compliance` and `harmonic_displacement` see the frequencies of a list. An optimiser moves a resonance between two of them and calls it a success. There is no response for the stress of a vibration, none that keeps a band free of natural frequencies, and no comparison that shows what a high first frequency is worth.

## Method

The small model of DY13 for each design. Peaks between the frequencies are its local maxima; the derivative of a maximum is the partial derivative there, and with u ≈ Vy it is a contraction with a small matrix, whatever the number of frequencies. The mean square is integrated with Gauss points on a grid that is dense at every resonance. The stress uses full solutions at the worst frequencies. The excluded band is a symmetric function of the eigenvalues.

**Considered and not used:** a p-norm integral over the frequency (smooth, but its value depends on the width of the peaks); a constraint for each natural frequency by its number (crossings); full solutions at each peak for scalar responses (a factorisation each; the small model has an error of 1e-6).

**Limits:** regular grids, one damping for the whole structure. A local maximum that appears or vanishes changes the p-norm by its own share. Local modes of thin material are kept away by the mass law `two_range`, as before. Between resonances an optimiser may lower the static stiffness; a static constraint is the user's task.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the module, its use from files, and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| BD1 | peak responses: compliance of two cases, displacement, velocity, acceleration, transmissibility, relative motion, over three resonances with structural and Rayleigh damping: derivative against differences; the largest peak against the proven interval of DY12 | 1e-6; inside to 1e-6; sum between 1 and n^{1/12} of the largest | fourth order differences with 2e-4 and a model error of 1e-9; rtol 1e-6; definition |
| BD2 | square bar with a double mode: derivative in a direction that parts the pair, before, at and after the crossing | 1e-6 | as BD1: fourth order differences |
| BD3 | RMS under a spectrum with a corner against adaptive quadrature of full solutions, two kinds; derivative | 1e-6 | four Gauss points on a tenth of a half width; 1e-9 of the quadrature |
| BD4 | excluded band: sign on both sides, derivative, refusal when modes are missing; a study that has to clear 15 % on both sides of a natural frequency, checked with counted modes | 1e-6; none inside by more than 0.2 %; first frequency at least 70 % of the free one | as BD1; tolerance of MMA for a constraint; room for the price |
| BD5 | stress over a band against full solutions at 421 frequencies; derivative | 1e-6; 1e-5 | the grid is finer at the peak; the maximiser is found to 1e-9, its error enters the derivative at first order |
| BD6 | console on a shaking base: highest first frequency against smallest peak of the tip acceleration from 0.7 to 1.4 of that frequency, as 0/1 designs of one volume, static compliance at most four times that of the first | peak at most half; static compliance at most 1.3 times its limit | a resonance inside the band against one below it; loss by thresholding |
| BD7 | study and post step from a file, with a force and with a moving base | bounds in order, limit not passed | — |
| BD8 | refusals | — | — |

## Result (2026-12-25)

First run: 3 passed, 5 failed; log `docs/olcumler/dy14_ilk_kosu.txt`. Last run: 8 of 8, `dy14_son_kosu.txt`. Two repairs in the module and one change of a definition; both are described below.

| ID | Measured | |
|---|---|---|
| BD1 | derivatives 1.5e-9 at worst for six kinds; peaks inside the proven interval to 1.8e-8; the sum is 1.0000 to 1.0091 of the largest | failed first: 3.7e-6, repaired |
| BD2 | 1.9e-8, 1.2e-9 and 3.1e-9 before, at and after the crossing | failed first: 1.8e-5, the same cause |
| BD3 | value 2.4e-13, derivative 2.0e-8 | passed |
| BD4 | derivative 1.6e-12; the study clears the band 0.01858 to 0.02514 Hz: 0.0129, 0.0219, 0.0278 before, 0.01858, 0.0263, 0.0353 after, modes counted beyond the band | failed first; definition and set-up changed |
| BD5 | 1.3e-7; derivative 4.9e-10 | passed |
| BD6 | largest tip acceleration 46.5 for the highest first frequency, 0.232 for the smallest peak: 200 times less at the same volume; first frequency 0.00148 and 0.00042 Hz; static compliance 135 and 478, limit 540 | the first set-up was void, see below |
| BD7 | bounds in order; the moving base: 73.4 where 400 frequencies show 49.2 | failed first in the poles (DY12) |
| BD8 | all refused | passed |

**The place of a peak has to be known Q times better than its height.** At a fixed frequency the derivative of a response with respect to a stiffness is large and turns its phase by 90 degrees across the resonance; on the peak itself only 1/Q of it is left. A golden section finds the place to 1e-8 and the value to 1e-16, and the derivative was 1.8e-5 off for Q = 33. The place comes from the root of the analytic slope now.

**The excluded band.** The registered form had squares, ((λ − λ_c)/λ_d)². In the middle of the band its derivative is zero, and that is where a frequency is that has to go: the study lost its design (a frequency of 0.0037 instead of 0.0186 Hz), with two step lengths and with a stiffer void as well. With the distance in place of its square it converges with both. The number of modes is no longer given but found, until a further one could not change the value.

**The void.** In the first set-up the study also failed for another reason: the optimiser gave a density of 0.02 to a patch between empty elements of stiffness 1e-9, and this patch vibrates by itself at 3e-5 Hz. That is a property of the model, not of the solver (a dense solution gives the same numbers). A void of 1e-3 cures it here. `two_range` mass alone does not.

**BD6.** The first set-up had no payload at the tip. The design with the highest frequency did not connect the tip at all, and its "response" was that of the void. With a payload of a fifth of the mass the comparison means something. It is one example with a band chosen around the frequency that the first design reaches; for a band far below that frequency the highest frequency is the right aim.

**What follows for users.** Name the band. A high first frequency is a good design for excitation below it and may be the worst one for excitation at it.

**Added on 26 December 2026** (P1 in `research/02_certified_peaks/RESULTS.md`): the two designs of BD6 judged as parts, not as meshes. The largest acceleration of the first lies between 38.9 and 46.1, that of the second between 0.084 and 0.31 (0.100 with 36 elements for each of the design), so that at least a factor of 124 is proven. The second natural frequency of the quiet design is 5 % above the band on the mesh it was made with and inside the band in the part. For a finished design use `part: true` in the step `frequency_response`.
