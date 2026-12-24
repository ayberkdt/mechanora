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
