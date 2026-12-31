# SB4 — inelastic laws against an independent code, NEML (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP16-T2 of
`docs/advanced_mechanics_materials_research/` (its NEML part), section 2.1 of the implementation program. Tests: `tests/toporlogy/test_neml_crosscheck.py`.
Backend `neml` in `tests/toporlogy/_verification.py`, extra `oracle` in `pyproject.toml`, job `neml` in `.github/workflows/backends.yml`.

## Why

The tests of the inelastic laws compare them with closed forms, with each other and with their own derivatives. All of that was written by the same hand.
NEML (Argonne National Laboratory, MIT licence, version 1.5.4) is another team's code for the same laws, written in C++ for high-temperature design. Both
codes use backward Euler, so equal steps have to give equal stresses up to the tolerance of the local solvers. That is a much sharper comparison than two curves that
look alike.

## What is compared

Nine laws: J2 with linear and with Voce hardening, Armstrong–Frederick (one backstress), Chaboche (two backstresses and isotropic hardening), Perzyna with the
exponents 5 and 1, Norton creep, Norton creep with an Arrhenius factor, creep together with J2 plasticity.

Seven load histories, strain driven, all six strain components: monotonic, three cycles, a closed non-proportional path, tension and torsion out of phase, and for
the rate-dependent laws a hold (relaxation over six decades of time) and jumps of the strain rate between 1e-4, 1e-1 and 1e2 per second; for the Arrhenius law also
jumps of the temperature between 500, 550 and 600 K. 47 pairs in all. Stress, algorithmic tangent and equivalent plastic strain are compared in every one of the 240
steps.

## Conversions

| What | NEML | toporlogy |
|---|---|---|
| vectors | Mandel [11, 22, 33, 23, 13, 12], factor √2 on the shear of stress and strain | tensors in, Voigt stresses without a factor out |
| tangent | Mandel basis | diag(m) C diag(m), m = (1, 1, 1, √2, √2, √2) |
| Voce hardening | s₀ + R (1 − exp(−d α)) | `saturation_stress` = s₀ + R |
| backstress | one tensor per term, opposite sign | the sum |
| Perzyna | flow with the Frobenius norm, η = s (2/3)^((n+1)/(2n)) | ṗ = ((q − κ)/s)^n |
| Norton creep | A qⁿ | A (q/σ_ref)ⁿ |
| units | MPa, s, K | the same numbers |

**Known before this commit:** prototype P10 had compared four of these laws on two paths (stress, at most 2.6e-13). While this test was written, the four were
compared once more on the non-proportional path, now with the tangent (at most 4.1e-15) and the plastic strain. **New:** Armstrong–Frederick, Perzyna with
exponent 1, all three creep laws, and five of the seven histories. NEML was called once for a creep law to learn its interface; no comparison was made.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| NL1 | stress in every step | 1e-9 of the largest | 240 steps, each solved to 1e-12 by both codes, times 4 |
| NL2 | algorithmic tangent in every step | 1e-7 of the largest | the derivative at a state that is known to 1e-9; stiffness over hardening 1e2 |
| NL3 | equivalent plastic strain in every step, where both report it | 1e-9 | as NL1 |
| — | the elastic stress differs from the calculated one by more than 5 % | — | a pair without inelastic strain would prove nothing |
| NL4 | the shear factor √2 left out | difference > 1e-2 | negative control |
| NL5 | the viscosity of Perzyna not converted | > 1e-3 | negative control |
| NL6 | one parameter of Chaboche wrong by 1 % | > 1e-4 | negative control |
| NL7 | the other code with twice the steps | > 1e-5 | the agreement belongs to the steps, not to a fine limit |
| NL8 | every conversion is written down | — | — |

**When NEML is missing** the tests are skipped and the run reports `neml NOT VERIFIED`. The CI job fails if they were skipped.

**Not covered:** finite strain, Hill48, Drucker–Prager, GTN and damage (NEML has other forms of them or none), cure and thermal strain, stress control, `scikit-fem`,
CalculiX and MFEM (the rest of WP16-T2).

Run, with Python 3.11, numpy 1.26 and neml 1.5.4: `python -m pytest tests/toporlogy/test_neml_crosscheck.py -q -s -p no:cacheprovider`; log
`docs/olcumler/sb4_ilk_kosu.txt`.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sb4_ilk_kosu.txt`, at `ba6db25`; Python 3.11, numpy 1.26.4, neml 1.5.4): 45 passed, 7 failed. **The stresses of all 47 pairs agreed
in run 1, to 4.3e-13 or better.**

- **NL3, creep and J2 (six pairs):** I had read the plastic strain at the place that NEML's own list of names gives. For the combined model that list has another
  order than the store. NL9 shows it without toporlogy: the strain without creep from the store, given to NEML's plastic model alone, returns the same stress
  bit for bit and the last entry of the store as plastic strain. Read there, the six pairs agree to 1.0e-13. The limit was not touched.
- **NL2, Perzyna with exponent 1 after a long hold: the criterion was wrong.** The stress relaxes until it rests on the yield surface to the last bit. The tangent jumps
  there, and one code sits a rounding (4e-16 of the yield stress) above the surface, the other a rounding below it. The difference of the tangents is 0.18, that of the
  stresses 2.4e-15. The pair is kept as an expected failure. NL2b (post hoc) compares the tangent only where both codes see an overstress: 1.1e-15 in 154 steps.
- **Run 3** after these corrections: 53 passed, 1 expected failure, 8 s.

| Law | Pairs | Stress | Tangent | Plastic strain |
|---|---:|---:|---:|---:|
| J2, linear hardening | 4 | 5.2e-15 | 1.4e-14 | 1.5e-14 |
| J2, Voce | 4 | 1.2e-13 | 1.4e-13 | 1.7e-14 |
| Armstrong–Frederick | 4 | 3.4e-13 | 5.2e-13 | 1.6e-13 |
| Chaboche | 4 | 3.2e-13 | 5.3e-13 | 1.7e-13 |
| Perzyna, exponent 5 | 6 | 2.0e-13 | 4.5e-13 | 7.5e-14 |
| Perzyna, exponent 1 | 6 | 2.3e-14 | 6.4e-14 (NL2b) | 2.3e-14 |
| Norton creep | 6 | 7.9e-14 | 7.7e-14 | not reported by NEML |
| Norton creep, Arrhenius | 7 | 4.3e-13 | 1.1e-12 | not reported by NEML |
| creep and J2 | 6 | 8.1e-14 | 1.1e-13 | 1.0e-13 |

| Negative control | Difference |
|---|---:|
| NL4, shear factor left out | 7.8e-2 |
| NL5, viscosity not converted | 2.5e-2 |
| NL6, one parameter wrong by 1 % | 4.3e-4 |
| NL7, twice the steps in the other code | 1.6e-3 |

**What this proves.** The two implementations solve the same equations. An error in the equations that both teams share would not be seen, and nothing here says that
a real metal follows them.

**Not verified:** the CI job has not run on GitHub yet; the wheel used here is for Linux on x86-64.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress[Perzyna 1: relaxation]` | check corrected | `test_neml_crosscheck.py::test_nl2b_post_hoc_tangent_where_it_has_one_value` |
<!-- /vv_kapanan -->
