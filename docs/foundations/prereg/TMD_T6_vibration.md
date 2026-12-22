# TMD_T6 — harmonic and random vibration (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/core/random_vibration.py`, `fem/harmonic.py`, `fem/random_response.py`, `optimization/harmonic.py`, YAML
in `configuration/components/mechanical.py` (responses `harmonic_compliance`, `harmonic_displacement`, post step
`random_vibration`); tests `tests/toporlogy/test_vibration.py`. Before this commit the code was imported, linted and
type-checked and the tests were collected; nothing was solved.

## Why

The repository could raise natural frequencies but could not answer "what happens at 80 Hz?" or "does the part survive
the launch spectrum?", which is what decides about a bracket on a satellite or an engine.

## Method

Complex harmonic solution with loss factor and Rayleigh damping, forces or moving base, direct (design gradients) or
modal with the static rest of the modes left out. Random response by modal covariance, RMS von Mises as a quadratic form
(Segalman et al. 2000), fatigue by Dirlik (1985) from the equivalent von Mises spectrum (Preumont & Piéfort 1994). None
of these papers was read here: the formulas are derived (module notes) or, for Dirlik, written from memory and checked
against simulated histories.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| HR1 | damped bar, 0.3 / 1 / 2.2 times the first natural frequency, 10/20/40 elements | tan κL / (E*Aκ) with complex κ | rate in [1.8, 2.2], finest 5e-3 |
| HR2 | direct solve | all modes (dense); four modes with and without the static rest | 1e-9; rest reduces the error ≥ 10 times |
| HR3 | moving base | supports with a prescribed motion, dense | 1e-10 |
| HR4 | oscillator, white noise, ζ = 0.01, 0.05, 0.2 | (π/2) f Q S (1 + 4ζ²) | 1e-4 |
| HR5 | spectrum by break points; environmental specification | fine numerical integral; 14.1 g rms (from memory) | 1e-8; 0.05 g |
| HR6 | RMS von Mises, 3 and 6 components | 200 000 Gaussian samples | 4 standard errors |
| HR7 | random response with six modes and the rest | every mode, dense, same frequencies | 2 % |
| HR8 | Dirlik and narrow-band damage, S-N exponent 4, three spectra | rainflow counts of six simulated histories (existing `core.fatigue`) | 15 %; narrow band ≥ 0.95 |
| HR9 | design gradients: five responses with several frequencies, Rayleigh damping, moving base, two load cases | Richardson differences | 1e-6 |
| HR9b | frequency 0 without damping | static compliance | 1e-11, 1e-9 |
| HR10 | optimum for a driving frequency at 0.9 f₁ of the static optimum | static optimum at that frequency | ≤ 0.7 |
| HR11 | YAML; m, N against mm, N; margin; refusals | each other | 1e-8 |
| HR12 | slender cantilever on a shaken base, spectrum below the second mode | first Euler–Bernoulli mode | frequency 2 %, effective mass 0.6131 ± 0.005, root stress 5 % |

Not in this slice: response spectra (shock), acoustic loads, several axes or partly correlated inputs, nonlinear joints,
contact, a comparison with a vibration test.

Run: `python -m pytest tests/toporlogy/test_vibration.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t6_ilk_kosu.txt`.
