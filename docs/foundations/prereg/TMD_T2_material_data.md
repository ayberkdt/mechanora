# TMD_T2 — engineering materials with traceable data, selection indices, material values in configs (preregistration)

Preregistered 2026-12-22 (commit time of this file), on `710f9a2`, branch `feat/thermal-materials-design`. Production
code `src/toporlogy/core/material_data.py`, `core/material_selection.py`, `configuration/units.py`,
`configuration/catalog.py`, `execution/cli.py` (`materials`); tests `tests/toporlogy/test_material_data.py`. Before
this commit the code was linted and type-checked and the tests were collected. Importing the module evaluates the
modulus laws once to check that they are positive; no value was printed or compared.

## Why

The material catalog held synthetic records only, so nobody could run a real part without typing numbers in, and
nothing in the repository chose a material. Real values were kept out because no source had been read. This slice
enters values whose source, place and licence were read, and nothing else.

## Data

| Source | Licence | Content |
|---|---|---|
| NIST cryogenic material pages (read) | US government | k, c_p, E, contraction equations: 6061-T6, Ti-6Al-4V, 304, 316, Inconel 718, Invar, 3003-F, 5083-O (what each page gives) |
| CMB-S4 compilation, 14 Dec 2026 (file read) | BSD-3 | NIST k equations of 16 more materials; OFHC copper k(T, RRR) with the constants of its code |
| MIL-HDBK-5J, Tables 3.6.2.0(b1), 5.4.1.0(b) (read) | US government | A- and B-basis strengths, E, G, ν, ρ of 6061-T6 sheet, Ti-6Al-4V annealed sheet and plate |
| NASA NTRS 19720022814 (read) | US government | typical c_p of Ti-6Al-4V |

MIL-HDBK-5J is superseded by MMPDS, which was not read. A property missing in these sources stays missing (for
example the density of 304).

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| MD1 | every law at 40 temperatures | the published equation evaluated with 40-digit arithmetic (`decimal`) | 1e-12 relative |
| MD2 | derivative; integral over three intervals | Richardson central differences; `scipy.integrate.quad` | 1e-7; 1e-9 relative |
| MD3 | borders of the piecewise laws; contraction at 293 K | the other piece; 0 | E: ≤ 1 % of E; contraction: ≤ 1 % of its low-temperature value |
| MD4 | conductivity constants typed from the NIST pages | the compilation's own transcription (six alloys, Ti rounded to 6 digits) | equal; Ti 1e-5 relative |
| MD5 | 6061-T6 E(293 K) NIST; Ti-6Al-4V α(293 K) NIST | handbook E; NASA's mean 8.8e-6/K (0–100 °C) | 5 %; 20 % |
| MD6 | copper, RRR 213, 28 temperatures 8–300 K | measurements of Hust and Giarratano (NBSIR 74-393, 1974) | each ≤ 10 %, RMS ≤ 5 %; k → (RRR − 1) T / 0.631 at 0.2 K within 1 % |
| MD7 | unit factors, E and ρ of 6061-T6 | exact definitions (inch, pound, lbf) as rationals | 1e-14 relative |
| MD8 | A ≤ B, F_ty ≤ F_tu, sources present; ten refusals | — | exact; named error |
| MS1 | index values; text form; order under rescaled units | hand-written expressions | 1e-13; equal order |
| MS2 | mass ratios of two materials for nine sizing problems | free dimension solved from the mechanics with `brentq` | 1e-9 relative |
| MS3 | limits and skip reasons | — | exact |
| MC1 | `material: {catalog: al_6061_t6}` in mm, N | the same config with the numbers typed in | 1e-14; objective 1e-12 |
| MC2 | `"@material.property(T) / factor"` in stress, heat and thermoelastic configs | the law times the unit factor | 1e-13 |
| MC3 | radiator with unit texts in m, N and in mm, N | each other | 1e-11 of T |
| MC4 | refusals of references (nine) | named error | — |
| CL1 | `materials`, `materials ID --at`, `--rank`, `--indices`, `--limit` | exit code, content | — |

Predictions (not criteria): MD6 RMS 3 to 5 %; MD3 largest E step below 0.1 %; NIST conductivity of Ti-6Al-4V at 293 K
is about 40 to 50 % above NASA's 5.0 W/(m K).

Not in this slice: fatigue and fracture data, allowables other than 6061-T6 and Ti-6Al-4V, statistics of the laws,
temperature-dependent strengths, any data above room temperature except copper and molybdenum.

Run: `python -m pytest tests/toporlogy/test_material_data.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t2_ilk_kosu.txt`.

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t2_ilk_kosu.txt`, at `6217b0b`): 12 passed, 4 failed.

| Failure | Cause | Change |
|---|---|---|
| MD1 | 7.8e-11 against 1e-12: the NIST constants (up to 6e3, alternating) cancel to order one, which amplifies rounding by about 3e5 | none in the code (the fits carry 0.5 to 5 % error); **strict xfail**, post hoc MD1b checks the a priori rounding bound |
| MC2 | the unit text `1/K` could not be read | `_expression` accepts a leading 1 |
| MC3 | the test read the state through a wrong call | test only |
| MC4 | `(250)` without a unit was read as the number 25 with the unit "0" | plain numbers are no quantities; see the finding below |

**Finding before run 1's numbers were accepted.** The first printed table gave 264 W/(m K) for aluminium 1100 and
93 W/(m K) for platinum at 293 K, both implausible. MD4 had compared constants, not conductivities. The compilation
prints six significant digits; with constants of several hundred that cancel, half a unit in the last place changes the
conductivity by up to 92 % (1100), 52 % (6063-T5), 112 % (molybdenum), 288 % (lead), 91 % (platinum), 121 % (2.25 %
nickel steel) and 116 % (polystyrene foam) near 300 K (worst-case bounds). For Ti-6Al-4V, whose page was read with
eight digits, the six-digit row differs by up to 10.4 %. **These seven rows were removed**, so the library holds nine
other materials from the compilation. Test MD4b (post hoc) keeps the rule: a kept row has a bound below 6 %, or
constants that were not cut.

**Existing defect fixed** (also at `d2527ea`): with a `units` section, a number such as `1e-6` inside a list, which
PyYAML reads as text, was refused as "1 e-6".

**Run 5** (`docs/olcumler/tmd_t2_besinci_kosu.txt`; runs 2 to 4 differ by test corrections and by the removal of the
rows): 18 passed, 1 xfailed.

| ID | Measured |
|---|---|
| MD1b | error at most 0.094 of the rounding bound, largest bound 9.7e-9; other laws 6.4e-16 |
| MD2 | derivative 6.3e-8, integral 9.1e-12 |
| MD3 | E step 1.7e-4 (prediction below 0.1 %: true), contraction step 5.3e-3 (Invar), contraction at 293 K 4.7e-4 |
| MD4 | equal; Ti constants within 1e-5 |
| MD5 | E NIST / handbook 1.031; α NIST / NASA 0.877; k of Ti-6Al-4V NIST / NASA 1.466 (predicted 1.4 to 1.5) |
| MD6 | copper RRR 213: max 5.8 % (60 K), RMS 2.5 % against 29 measurements; residual limit 1.00000 |
| MD7 | 68.2581 GPa, 2712.63 kg/m³ |
| MS2 | 2.8e-14 |
| MC1 | 4.7e-14 |
| MC3 | 1.2e-16 |

MD6 is a comparison with measured data, but the equation was fitted by NIST to data of this kind, so it checks the
transcription and the code rather than predicting an experiment.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_material_data.py::test_md1_laws_against_high_precision_equations` | check corrected | `test_material_data.py::test_md1b_post_hoc_rounding_bound` |
<!-- /vv_kapanan -->
