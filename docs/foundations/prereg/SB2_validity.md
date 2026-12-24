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

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sb2_ilk_kosu.txt`, at `3124355`): 67 passed, 3 failed.

- **VD7 found an error of mine.** For small arguments the inverse Langevin function used four terms of its series where the comment said five; the error was 3.9e-13
  instead of 1e-13. With the fifth term: 2.9e-14.
- **VD11, Hill48 and IsotropicDamage:** the tests called two constructors with wrong arguments. Corrected; the limit was not touched.
- **Found after run 1, while the table below was made:** `ellipticity_range` ended with an error for FiberTension, whose exponential energy leaves float64, and after
  a first repair it reported a loss of ellipticity at a stretch of 5.2 for a law that cannot lose it: the shear stiffness (1e6 Pa) had drowned in the rounding of
  a fibre stiffness of 1e34 Pa. The search now gives no answer where the smallest eigenvalue is below 1e-12 of the largest. Test VD5b was added; it is post hoc.
- **Run 2:** 71 passed, 14 s.

| Check | Result |
|---|---|
| VD1 | six laws within 4.7e-7 of the closed form |
| VD2 | 0.8744745 and 0.7056195, within 3.6e-7 of the values by hand |
| VD3 | at most 1.3e-10 |
| VD4 | exponents 1.5, 2, 4, −3, −5: smallest margin 3e-4, never negative; the six others lose ellipticity exactly at the predicted stretch (2.109, 2.520, 4.358, 1.842, 1.913, 2.799) |
| VD7, VD8 | 2.9e-14; 1.0000000 % |
| VD11 | 1.00000 % of the strength for seven laws |
| VD13 | stopped at 0.4043° of 0.4051° |

**First loss of strong ellipticity** (stretch, or shear; "–": none up to a stretch of 8 or 0.1, a shear of 6, an expansion of 2):

| Law | isochoric tension | isochoric compression | plane strain | simple shear | uniaxial strain, compressed | uniform expansion | uniform compression |
|---|---:|---:|---:|---:|---:|---:|---:|
| Saint-Venant–Kirchhoff, ν = 0.3 | – | – | – | – | 0.706 | – | 0.874 |
| neo-Hooke with ½κ(J − 1)² | – | – | – | – | – | – | – |
| Mooney–Rivlin, Gent, Arruda–Boyce, Ogden α = 2; bulk over shear modulus 1000 | – | – | – | – | – | 1.396 | – |
| Ogden α = 0.5; bulk over shear modulus 10 | 4.92 | 0.191 | 3.38 | 3.09 | – | 1.459 | – |
| the same, 1000 | 5.78 | 0.173 | 3.73 | 3.46 | – | 1.396 | – |
| the same, 10 000 | 5.79 | 0.173 | 3.73 | 3.46 | – | 1.396 | – |
| Ogden α = 1.3, and Mooney–Rivlin with C01; 10 to 10 000 | – | – | – | – | – | 1.40 to 1.46 | – |
| finite J2, elastic part, metal | 3.36 | 0.270 | 2.59 | 2.20 | 0.115 | 1.743 | – |

**What this says about P02.**

- The Saint-Venant–Kirchhoff law is worse than P02 found: a uniform compression by 13 % is enough.
- |α| = 1 is the right place for a warning. Below it the loss stays at a finite stretch when the body becomes incompressible (last three rows of Ogden 0.5); for
  α = 1.3 and for C01 > 0, which are not polyconvex in isochoric stretches either, no loss was found inside the range. These are therefore recorded and do not warn.
- The loss at an expansion of 1.396 belongs to the volumetric energy ½κ(ln J)² of the library: J = e, a volume 2.7 times as large. It has no meaning for a rubber
  and a large one for anybody who uses these laws for a foam.

**Cost of the guard:** 7 ms per step at 8 019 DOF and 36 ms at 38 475 DOF, that is 0.7 % and 0.4 % of the step.

**Side effect on existing calculations:** none of the results changes. Analyses that turn a small-strain body by more than its limit now warn once.

**Complete fast suite with this slice** (`docs/olcumler/sb2_tam_takim.txt`): 5 183 passed, 17 skipped, 119 expected failures, 5 unexpected passes of
rounding-level markers, 1 failed. The failure was a generated table (`docs/vv_risk_kapsam.md`) that had not been written again after VD5b was added.
