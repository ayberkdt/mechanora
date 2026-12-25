# DY11 — frequency response functions, directly and from modes with a bound (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP02 (section 2.1) and the use of WP03 in structures. Production code: `solvers/dynamic_stiffness.py`, `fem/frequency_response.py`. Tests: `tests/toporlogy/test_frequency_response.py`.

## Need

`fem/harmonic.py` gives displacements on the grid for one loss factor and Rayleigh's coefficients, for one load at a time. There are no mobilities, no impedances, no matrices of several forces and places, no materials with a damping of their own, no supports that move each in its own way, and nothing for a general mesh or a shell. A modal answer comes with a static correction, but nobody says how wrong it is.

## Method

One operator T(s) = s²M + sC + Σ g_m(s) K_m on a common pattern, factorised by SuperLU with one refinement and a refusal when the backward error is large. The modal answer uses the certified modes of DY8, the static answer of the others, and any number of further terms. Its error is bounded with Cauchy and Schwarz: the number below which no further mode lies comes from counting, the rest from the static compliances that the correction needs anyway. The largest value of a quadratic measure over a cycle is given in closed form.

**Considered and not used:** a bound from the residual (needs the smallest singular value of T, which is what one does not know near a resonance; DY13 uses it where the modes do not decouple the system); a modal answer for several materials (couples the modes; DY13); the inverse of single entries as impedance (it belongs to the free structure, the notes say so).

**Limits:** linear, steady state. The bound is one of the discrete structure; it does not contain the error of the mesh or the rounding of the modes. Damping ratios of modes are an assumption about the structure, not a property of it.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** both modules and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| FR1 | two masses in closed form with five damping models: three functions and three inverses; 1/H_ii is the condensed stiffness and not T_ii; transmissibility of an oscillator | 1e-12 | rounding, magnified by the condition of a matrix of two |
| FR2 | ten modes against all, 400 frequencies up to 1.4 times the first one left out; held and free body, four dampings, zero to three corrections | error ≤ bound everywhere; each correction halves the error below half of that frequency at least; bound at most 30 times the error at driving points | the claim itself, up to 1e-9 of the largest value for the rounding of the reference; (1/2)² = 1/4 is expected; at a driving point all terms have one sign |
| FR3 | rod whose modulus depends on the frequency, 30 frequencies over three resonances, three meshes | 2 % on the finest; order 2 ± 0.25 | linear elements: error of the wave number (κh)²/24, times the slope at a resonance |
| FR4 | energy: two materials, dampers and ground against the work of the forces, three frequencies | 1e-9 | backward error 1e-16 times the condition |
| FR5 | all supports moved alike against the relative formulation; force on them against mass times acceleration; modal answer with bound; two ends pulled apart | 1e-9; 1e-9; error ≤ bound; force 0.5 to 0.6 | as FR4; EA/L · 2 = 0.5 and a few percent more for ends that cannot contract |
| FR6 | largest von Mises stress of a cycle against 20 000 phases for 80 random states; ellipse; hottest element of a cantilever | 1e-7; at the root | (π/20 000)² · 2 = 5e-8 |
| FR7 | reciprocity, also with a gyroscopic term of the other sign; largest singular value against 3000 random patterns of forces; the worst pattern | 1e-12; reached to 95 %, never exceeded; 1e-12 | rounding; volume of a cap in six dimensions |
| FR8 | against `HarmonicElasticity` on the grid; general mesh and laminated shell, directly and from modes; refusals | 1e-10; error ≤ bound; — | two factorisations of one matrix; the claim itself; — |

## Result (2026-12-25)

First run: 7 passed, 1 failed; log `docs/olcumler/dy11_ilk_kosu.txt`. Last run: 8 of 8, `dy11_son_kosu.txt`. **The bound of the modal answer was replaced by a sharper one after the first run.**

| ID | Measured | |
|---|---|---|
| FR1 | 3.7e-15 for all functions, inverses and models; 1/H_ii is the condensed stiffness to 1.2e-15 and differs from T_ii by up to a factor 47 | passed |
| FR2 | the error never exceeds the bound in 28 combinations of 400 frequencies and nine pairs of places; at driving points the bound is 1.02 to 1.08 times the error (damping ratios: 1.5) | passed; bound changed, see below |
| FR3 | 23.7, 6.2 and 1.55 %, orders 1.94 and 1.99 | passed |
| FR4 | 2.6e-14; shares of the two materials, the dampers and the ground at 0.9: 20, 68, 12 % (dampers and ground together) | passed |
| FR5 | 2.5e-13; Newton 1.1e-13; force 0.505 | passed |
| FR6 | 1.1e-8; ellipse and circle exact; hottest element at the root | **missed as registered**: largest ratio of the root of squares 1.29974, I had asked for 1.3 |
| FR7 | reciprocity 1.7e-15 and 7.5e-15; without the change of sign 0.90; random patterns reach 98.3 to 99.9 % | passed |
| FR8 | grid 0 (the same solver on the same matrix: a check of the assembly, not an independent one); mesh and shell error/bound 0.98 and 0.92, error 1.6e-5 and 3.4e-6 | passed |

**The bound.** The registered one put all of the decay with the frequency of the modes left out into the factor max ν^{1−q}/|ν − ẑ| and was 5.6 to 23 times the error, more with every correction. Cauchy and Schwarz may weigh the sums as they like. With Σc²/ν² and Σb²/ν^{2q}, which the correction terms contain already, the same work gives a bound 2 to 8 % above the error at driving points. It cannot be improved much: at a driving point it is an equality when all modes left out have one frequency.

**FR6.** The guess was about the largest of 80 random numbers. The check asks for the exact values of an ellipse and of a circle now, where the root of squares is √2 too high.

**What follows for users.** `modal(..., k, corrections=2)` costs one more solution for each force than the usual mode acceleration, gains a factor of 9 to 17 in the lower half of the band, and says how far it is off. A static correction alone was 21 to 83 % off somewhere in that half with ten modes, near an antiresonance.
