# SD9 — structures on supports that move, shock spectra (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work package WP12-T1 (effective modal mass, base excitation, shock response spectrum), on which the panel of SD7b rests. Production code: `core/shock.py`, `fem/base_motion.py`, `fem/laminated_shell.py:LaminatedShell.base_motion`; `fem/random_response.py` now uses the same module. Step 7 of `examples/foundations/composite_panel.py`. Tests: `tests/toporlogy/test_base_motion.py`.

## Method

**Oscillator.** Between two samples the acceleration of the base is a straight line, for which one step of the oscillator is exact; the free vibration afterwards is known in closed form. Nothing depends on a step size except the search of the largest value, whose error is (π/n)²/2 for n points per period.

**Structure.** Modes with their participation, plus one more shape: the static answer of all modes that were left out. It follows the base without delay. The same shapes serve harmonic, random and transient motion and the shock spectrum. The random vibration of the grid code had its own copy of these formulas; it uses the module now and gives the same bits (four models compared before this commit).

**Combination of modes.** Sum of the magnitudes (a bound for the modes taken), root of the squares, rule of the Naval Research Laboratory.

**Considered and not used:** the digital filter of Smallwood for the oscillator (the same result, but its coefficients could only be quoted from memory); a residual vector as an additional mode (needs its own frequency, which means nothing); direct integration in time of the whole system as the production method (exact, but slow for many shocks).

**Limits:** linear, one direction at a time, all supports move alike, damping ratios of the modes.

## Known before this commit

One look at the panel: 7.2 g rms at the box, 21.7 g for three times this value, shock 17.6 g with a bound of 20.1 g; a spectrum of 1.768 for the half sine at 0.8 cycles, where shock handbooks print 1.77. The first version of step 7 compared 21.7 g with the 20 g of the sizing and called this a margin of 0.92. That is not what fails: the step now puts the larger acceleration into the launch cases and looks at the strengths again. The levels of vibration and shock are invented and were not changed after this. **Not run before this commit:** all tests.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| BM1 | half sine and rectangle without damping, ten durations, against closed forms, during and after the pulse; random samples with damping against the exponential of a matrix; **control:** ten points per period on a coarse history | 0.1 % of the peak; 1e-10; at least 0.5 % off | acceptance criterion of WP12-T1; exact steps |
| BM2 | slow oscillators see 2πf ΔV, stiff ones the acceleration; mirrored history; rules for sums by hand | 0.2 %; 2 %; equal | f times duration 0.01; f times duration 40 with Q = 10 |
| BM3 | one mass on a spring through the general module: transmissibility, random vibration, history, shock | 1e-12; 0.1 %; 1e-12; 1e-9 | the same formulas; integration over the resonance |
| BM4 | panel: effective masses of all modes against rᵀMr; slow motion with one and with six modes | 1e-10; 1e-8 | acceptance criterion; the rest makes it exact, f²/f₁² = 3e-10 |
| BM5 | panel: six modes and the rest against the whole system at eight frequencies up to half the sixth; **control:** without the rest | 1 % up to 1.6 f₁, 5 % above; at least 20 % off | (f/f₇)² for the modes left out |
| BM6 | panel: random vibration with eight modes and the rest against all modes; Miles | 2 % and 1 %; 15 % | modes above 700 Hz inside the spectrum; one mode of several |
| BM7 | panel: two shocks, history with eight modes against all modes; the three rules | 2 %; bound holds | pulse of 2 ms reaches 700 Hz |
| BM8 | refusals | — | — |
| BM9 | step 7 of the panel | capacity over requirement ≥ 1 | the design has to hold |

## Result (2026-12-24)

First run: 34 passed, 1 failed (BM4); logs `docs/olcumler/sd9_ilk_kosu.txt`, `sd9_son_kosu.txt` (the runs include `test_vibration.py`, whose strict xfail is older).

| ID | Measured | |
|---|---|---|
| BM1 | half sine 0.0004 % during, 0.081 % after the pulse, rectangle 0.049 %; against the exponential of a matrix 2.0e-15; control 4.9 % off | passed |
| BM2 | slow −0.009 and −0.059 %, stiff 0.016 %; mirrored history equal | passed |
| BM3 | transmissibility 5e-15, random 2.8e-7, history the same bits | passed |
| BM4 | effective masses 0.66 % **above** the mass rᵀMr of the free nodes; slow motion 2.8e-10 | **missed as registered**, see below |
| BM5 | up to 1.6 f₁ 0.35 % at most, above 4.1 %; without the rest 22 % (displacement) and 137 % (acceleration) at a node near a corner | passed |
| BM6 | box 7.2227 g rms against 7.2459 g with all modes (−0.32 %), displacement −1e-6; Miles 6.30 g (the box is 14.6 % above it) | passed |
| BM7 | 11 ms: +0.001 %, 2 ms: −0.017 % against all modes; sum of magnitudes 1.14 and 1.31, root of squares 1.04 and 0.92, NRL 1.10 and 1.17 times the peak | passed |
| BM9 | 21.7 g in place of 20 g: capacity over requirement 1.40 instead of 1.44 on the coarse mesh, delamination under three plies decides | passed |

**BM4, a criterion that was wrong.** "The effective masses add up to the total mass" (WP12-T1, and my registered form with rᵀMr of the free nodes) does not hold for a consistent mass matrix: the free nodes and the supports share elements. What the modes of a held structure add up to is (Mr)ᵀM⁻¹(Mr) on the free degrees of freedom. The check now adds the part that the supports carry directly, from the static condensation of the mass matrix (0.93 % of the whole mass on this mesh), and finds the whole mass to 2.0e-15. This form was written **after** the first run. The number that users see, `total_mass`, was the mass of the free nodes and is now the whole mass; for the grid code, which passes only the free part, nothing changes.

**The panel on the finer mesh** (complete output of the example: `docs/olcumler/sd9_panel.txt`; steps 1 to 6 are those of SD7b, digit for digit): three times the rms at the box 21.4 g, shock 17.3 g with a bound of 20.2 g. With 21.4 g in place of 20 g the smallest capacity over requirement of the strengths is 1.32 instead of 1.36, again the growth of a delamination under three plies.

**What follows for users:** the rule of the standards, "enough modes for 90 % of the mass", counts against the whole mass. The root of the squares lies 8 % below the true peak for the short shock: it is an estimate and not a bound. Miles' equation is 13 % low here: in the first shape the box moves 1.121 times as much as a single mass would, and the shape at 406 Hz adds 1.6 g to the 6.9 g of the first one.
