# SB2 — where a material law stops being valid (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; tasks WP02-T1 and WP01-T3 of
`docs/advanced_mechanics_materials_research/`, section 1.2 of the implementation program. Production code: `core/validity.py` (new), the guard in
`fem/mesh/history.py`, constructors in `core/hyperelastic.py`, `core/creep.py`, `core/viscoplastic.py`, `core/cohesive.py`. Tests:
`tests/toporlogy/test_validity.py`.

## Why

Prototype P02 found that the library accepts parameters outside the meaning of a law without a word (Arruda–Boyce with N < 1, Ogden with
−1 < α < 1, Norton with n < 1, a cohesive law with G_IIc < G_Ic), that a Saint-Venant–Kirchhoff body loses ellipticity in moderate compression, and that a
small-strain metal reaches 1 % of its yield stress after a rigid rotation by 0.4°. Nothing in the library says so to a user.

## What the condition for each parameter is

P02 only observed that sets are accepted. Which of them are wrong had to be worked out from the formulas:

| Parameter | Finding | Consequence |
|---|---|---|
| Arruda–Boyce N ≤ 1 | a chain of N segments starts at √N l and is straight at N l; for N ≤ 1 the unloaded body is at or beyond that length, and the inverse Langevin function has no value there. The five-term polynomial still gives numbers | refused |
| 1 < N < 2.4 | the five-term series is off by more than 1 % in the unloaded body | accepted, warning |
| Ogden \|α\| < 1 | not polyconvex, neither in isochoric stretches nor in an incompressible body | accepted, warning |
| Ogden 1 ≤ α < 3/2, −3 < α ≤ −1 | polyconvex in an incompressible body (Ball 1977, as cited in arXiv 2612.12827), not in isochoric stretches with a finite bulk modulus | accepted, recorded as "not proven" |
| Mooney–Rivlin C01 > 0 | the case α = −2: Ī₂ − 3 is not polyconvex (Hartmann and Neff 2003, Lemma 2.4) | accepted, recorded as "not proven" |
| Norton n, Perzyna m < 1 | a consistent law (convex potential), but no mechanism of creep behaves so, and the rate sensitivity 1/n is easily given by mistake | accepted, warning |
| G_IIc < G_Ic | a consistent law; laminates and adhesives show the opposite | accepted, warning |

The condition α ≥ 3/2 or α ≤ −3 is derived in the notes of `core/validity.py`, not taken from a paper. Two sources agree with it at single points: Ī₁ (α = 2)
is polyconvex and Ī₂ (α = −2) is not (Hartmann and Neff 2003, Lemmas 2.2 and 2.4), and arXiv 2612.12827 (December 2026, a preprint) states that
exponents between −3 and 3/2 lose ellipticity, without a derivation. VD4 checks it in both directions.

## The guard

`HistoryProblem` compares the largest rotation |½ curl u| and the largest principal strain of a small-strain analysis with their limits after every accepted
step, and any further range that is given (`validity=`, for example the validity box of a material card: temperature, rate, stress, time, strain, stretch,
rotation). It warns once per quantity, puts what is outside into `StepResult.outside` and changes nothing else. `on_outside="stop"` rejects the step.

The rotation limit is the angle at which the stress G θ² of the left-out strain reaches 1 % of the strength; 0.4° without a strength. The share of 1 % and the
strain limit of 5 % are choices.

**Known before this commit:** the numbers of P02 (0.405°; loss of the SVK law in uniaxial strain at 0.705). Some helper functions were not even called once;
nothing of this slice was run except imports, ruff and mypy.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| VD1 | uniform expansion: five laws with the energy ½κ(ln J)² and finite J2 (elastic) lose ellipticity at exp(1/3 + 4μ₀/(9κ)) | 2e-6 | the search stops at 1e-6 of the stretch; every direction is the same there |
| VD2 | SVK: uniform compression √((3λ + 2μ)/(3λ + 4μ)); uniaxial strain against the acoustic tensor written out by hand | 2e-6 | as VD1; the direction is found to 1e-4, which enters squared |
| VD3 | a·Q(N)·a against differences of the energy along F + s a⊗N, eight laws, 20 states each | 1e-6 of the largest eigenvalue | fourth-order differences with a step of 2e-3: 1e-11 from the step, 1e-10 from rounding, times 1e3 for the bulk modulus |
| VD4 | exponents 1.5, 2, 4, −3, −5: no loss in 2 000 random states with J ≤ e; 0.5, 1, 1.4, −1, −2, −2.9: a loss no later than the stretch at which one direction alone gives it | margin > 0; 1e-5 | the theorem; bulk modulus 1e-6 of the shear modulus |
| VD5 | polyconvex laws have no loss in the seven deformations (without uniform expansion past J = e) | none | the theorem |
| VD6 | planted faults: an acoustic tensor without the initial stress; the condition \|α\| ≥ 1 | must be seen | — |
| VD7 | inverse Langevin function against 40 digits | 1e-13/(1 − x) | condition of the inverse at the end of the range |
| VD8 | at `series_limit(N)` the stress of the law is 1 % below that of the chain law | 1e-8 | bisection to the last bits; the stress ratio is exact at J = 1 |
| VD9 | nine unusual sets warn exactly once and are accepted, seven usual ones are silent, N ≤ 1 is refused | — | — |
| VD10 | every entry of `limits_of` has a source; every small-strain law has a rotation and a strain limit | — | — |
| VD11 | rotated by `rotation_limit`, seven laws answer with 1 % of their strength | 1e-4 | the next term of 2(1 − cos θ) is θ²/12 = 4e-6 |
| VD12 | a body turned by 0.40° is silent; by 1.35° it warns once in three steps, the reported angle is right, and all results have the same bits as without the guard | 1e-12; bits | — |
| VD13 | `stop`: nothing is committed; `advance` ends at the limit angle | the smallest step | — |
| VD14 | a range from outside replaces the default; unknown names are refused | — | — |
| VD15, VD16 | strain; stress, rate, time and temperature, inside and outside | 1e-9 | homogeneous states |
| VD17 | a finite-strain law turns by 30° without stress and warning; stretch and strain ranges see only the stretch | 1e-9 of the yield stress | objectivity (SB1) |
| VD18 | volume share, cell, sign and values that are not finite | 1e-15 | sums |

Not a check, but reported after the run: the ellipticity ranges of the laws of the library, and the time of the guard.

**Acceptance of the tasks.** "Arruda–Boyce N < 1 and Ogden |α| < 1 are refused or warn": VD9. "Warns above 0.4° and does not stop by default": VD12. "The limit is
read from the material card" and "the card carries the stretch at which ellipticity is lost": the mechanism is here (VD14, `limits_of(numeric=True)`), the
card itself is SB3.

**Not covered:** ellipticity of the elastic-plastic tangent (localisation), mixed stability of a structure, limits of the elastic solvers outside
`HistoryProblem`, plane stress.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_validity.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/sb2_ilk_kosu.txt`.
