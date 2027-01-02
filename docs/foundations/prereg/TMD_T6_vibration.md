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

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t6_ilk_kosu.txt`, at `c8bcb75`): 20 passed, 4 failed. HR8 read fields the rainflow result
does not have (test). HR11: a config without `material.rho` built, because the schema gives ρ = 1; that default belongs
to a dimensionless model. With a `units` section it is now refused for every component that needs a density
(`random_vibration`, the harmonic responses, and the existing `modal`, `dynamics_newmark`, `body_force`, `inertia`).

**Run 2** (`tmd_t6_ikinci_kosu.txt`): HR8 failed with a constant factor of 3.7: `gaussian_history` had half the variance
of its spectrum (2² in the damage). Corrected; the test now checks the variance too.

**Run 3** (`tmd_t6_ucuncu_kosu.txt`): HR8 fails for one resonance: the narrow-band damage is 0.932 of the counted one
against the demanded 0.95, with a standard error of 4.4 % of the count, which the threshold ignored. Strict xfail.
**HR8b** (post hoc, `tmd_t6_dorduncu_kosu.txt`), twelve histories of 2000 s: narrow band 1.029, Dirlik 1.013 (± 0.013).
HR8b also uses an exact identity: the ranges of a rainflow count add up to half the total variation, so their mean is
√(2π) γ √m₀ for a Gaussian history; Dirlik's density gives 1.0000 of it for all three spectra. That confirms the
formula, which was written from memory.

| ID | Measured |
|---|---|
| HR1 | rates 2.00, 2.00, 1.98–2.00; finest 9.5e-7, 2.6e-3, 3.2e-3 |
| HR2 | 1.7e-11; four modes 5.1e-4, with the static rest 1.5e-5 |
| HR3 | 1.9e-15 |
| HR4 | 2.1e-5, 7.8e-6, 1.5e-6; Miles' equation is low by 0.04 %, 1 %, 14 % in the mean square |
| HR5 | 14.136 g rms |
| HR6 | ≤ 0.96 standard errors |
| HR7 | acceleration 3.7e-3, stress 4.0e-5 |
| HR8 | Dirlik / counted 0.917, 0.910, 0.929; narrow band 0.932, 1.223, 1.155 |
| HR9 | ≤ 2.4e-8 |
| HR10 | 0.018 of the static optimum's amplitude |
| HR11 | ≤ 7.5e-13 |
| HR12 | frequency +0.29 %, effective mass 0.6151, root stress −0.49 % |

After the preregistration the components got a carried mass (`added_mass`, `added_mass_at`); test HR11b.

**Example** (`examples/research/vibration_bracket2d.yaml`): a 6061-T6 bracket with a 2 kg motor at 50 Hz; first
frequency 206 Hz, 14.1 g rms in, 39.5 g rms at the liveliest point, 3 σ von Mises 83 MPa, margin +1.31 on yield with a
factor of 1.25. Driven at 150 Hz, above the first resonance of the start design, the optimiser ends with a first
frequency of 8.7 Hz: the known trap of this objective; the example says so.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_vibration.py::test_hr8_fatigue_against_rainflow[one resonance]` | check corrected | `test_vibration.py::test_hr8b_post_hoc_longer_histories_and_the_mean_range` |
<!-- /vv_kapanan -->
