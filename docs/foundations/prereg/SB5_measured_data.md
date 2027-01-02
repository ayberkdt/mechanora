# SB5 — first measured data: open-hole strength of IM7/8552 (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; tasks WP14-T2 and WP03-T5 of
`docs/advanced_mechanics_materials_research/`, section 2.2 of the implementation program. Production code: `optimization/measured_data.py` (reader),
`fem/mesh/open_hole.py` (strength of a laminate with a hole). Data: `examples/foundations/measured/`. Card: `examples/foundations/materials2/im7_8552_lamina.yaml`.
Tests: `tests/toporlogy/test_measured_data.py`, `tests/toporlogy/test_open_hole.py`.

## Data

| Set | Content | Source | Role |
|---|---|---|---|
| `im7_8552_ply_camanho_2007` | ply moduli, strengths, four fracture energies | Tables 1, 2, 3, 5 of the accepted manuscript, NTRS 20070035071 | input |
| `im7_8552_open_hole_camanho_2007` | [90/0/±45]3s, holes of 2 to 10 mm, five specimens each | Table 7 and Section 2.2 of the same | 6 mm calibration of two estimates, the others validation |
| `im7_8552_open_hole_wisnom_2010` | [45/90/−45/0]4s, holes of 3.175 to 25.4 mm, six specimens each | Table 1, row of 4 mm, of a preprint in the repository of the University of Bristol | validation |

A set is a CSV file with the numbers as printed, and a YAML file with source, licence, what was read, a checksum, and the reason why every row is calibration, validation or
input. An automatic reader read the texts; nobody has compared the numbers with the printed page yet. The checks that were possible: the first source was read
twice with the same numbers, and the row of the second agrees with a percentage in its text (31 % less strength from the smallest to the largest hole). The rows for other
thicknesses came out garbled and are not used.

## What P13 was, and what this is

P13 compared a cohesive crack with the first set. Its low toughness (only the 0° fibres break) came out 13 to 21 % too low. The high one (the ±45° fibres break as
well) was added **after** that and came out at −2 to +6 %. That is a fit, not a validation.

Here the same model with the same two toughness values, fixed in the repository since commit `d35af2e`, is applied to the second set. **Nothing is adjusted:** strength without a hole from the
second paper, ply energies from the first, geometry from the second.

**I had read the measured strengths of the second set before writing this**, and an estimate by hand, scaled from the results of P13, gives about +11, +2.5, −0.5 and +1 % for the
high toughness. So this is a prediction with a model that was fixed before the data were read, but not a blind one.

**Why the fibres of a 45° ply should count with the cosine.** A unit of crack area normal to the load cuts cos θ times as many fibres as a unit of area normal to the
fibres. If they break in the crack plane, with the same pull-out as in a 0° ply, the ply contributes G_f cos θ. If the ply splits along its fibres and pulls out, it contributes
matrix energy only. The first needs a clean break through all plies, the second needs delamination. Hence the expectation below: large holes and clean breaks near the high value, small holes with pull-out
between the two. The paper says that the larger specimens of its series failed in a brittle way and the others by pull-out.

## Solver

The quarter strip is condensed onto the ligament once (one factorisation), then the crack is followed by the opening of the hole edge, so a snap-back does not end the path. P13 used the
general solver with displacement control.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| OH1 | stress concentration for d/w = 1/6, 0.2, 0.4 against the handbook fit | 1 % | accuracy of the fit (0.5 %) and of linear quadrilaterals with 1/240 of the radius |
| OH2 | against `CohesiveProblem` on the whole strip, every load up to the largest stress | 1e-7 of the strength | the same discrete equations, solved to 1e-10 and 1e-11 |
| OH3 | small toughness gives the edge strength (at most 10 % above), large toughness the net section (2 % below) | — | cohesive zone of a hundredth of the radius; penalty and strip width |
| OH4 | three times the size with three times the toughness | 1e-8 | exact similarity |
| OH5 | half the cells, twice the steps, four times the penalty, twice the length | 0.5 % | a tenth of the scatter of the tests |
| OH6 | the ten numbers of P13 | 0.5 % | its load steps were 2 % |
| OH7, OH8, OH9 | limits of the closed forms, toughness of a lay-up by hand, refusals | 1e-12 to 3e-3 | — |
| MD1 – MD6 | data sets: complete entries, changed numbers and broken files refused, roles keep rows apart, units | — | — |

**Comparison with the tests.** Five estimates for both sets: edge, point stress and inherent flaw (their lengths from the 6 mm hole of the first set), cohesive crack
with low and with high toughness. The band of a comparison is 2 s, s² = s_test² + s_model²; s_test is the standard deviation of the specimens, s_model that of the prediction
from the scatter of the strength without a hole (3.9 %) and of the fibre energy (7.5 %). The scatter of the specimens stands in for that between plates and laboratories, which is
unknown.

| ID | Statement about the second set | Expected |
|---|---|---|
| VO1 | the table of both sets with mean errors | reported, no limit |
| VO2 | every strength lies between the low and the high value, within 2 s_test | holds |
| VO3 | the largest hole (25.4 mm) agrees with the high value within the band | holds |
| VO4 | the holes of 3.175, 6.35 and 12.7 mm agree with it as well | the two larger ones hold, the smallest probably not |
| VO5 | the lengths calibrated on the first lay-up predict the second within 15 % | open |

What fails stays in the list.

**Not covered:** delamination, splitting along the load, blocked plies, other thicknesses, compression, other materials; the direction of the load of the second set (taken as that of the 0° plies).
A pass says that this model describes two quasi-isotropic lay-ups of one material. It is no basis for an allowable.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_open_hole.py tests/toporlogy/test_measured_data.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/sb5_ilk_kosu.txt`.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sb5_ilk_kosu.txt`, at `6f811cb`): 33 passed, 7 failed.

**Open-hole strength of the second laminate, nothing adjusted** (MPa; in brackets the difference to the mean of the tests):

| Hole | Test (s) | Edge | Point stress | Inherent flaw | Cohesive, low | **Cohesive, high** | Band 2 s |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3.175 mm | 478 (14.8) | 297 (−38 %) | 595 (+24 %) | 591 (+24 %) | 416 (−13 %) | **524 (+9.5 %)** | 40.8 |
| 6.35 mm | 433 (8.8) | 297 (−32 %) | 466 (+8 %) | 466 (+8 %) | 358 (−17 %) | **436 (+0.6 %)** | 29.3 |
| 12.7 mm | 374 (3.8) | 297 (−21 %) | 385 (+3 %) | 374 (+0.1 %) | 326 (−13 %) | **370 (−1.2 %)** | 21.9 |
| 25.4 mm | 331 (9.9) | 297 (−10 %) | 341 (+3 %) | 321 (−3 %) | 310 (−6 %) | **332 (+0.3 %)** | 28.6 |

Mean absolute error on the second laminate: edge 25.2 %, point stress 9.5 %, inherent flaw 8.6 %, cohesive low 12.4 %, cohesive high **2.9 %**. On the first laminate, which the high toughness was chosen
on: 37.0, 5.6, 4.8, 17.4 and 2.1 %.

| ID | Outcome |
|---|---|
| VO2 | holds: every strength lies between the low and the high value |
| VO3 | holds: 332 against 331 MPa at 25.4 mm |
| VO4 | holds for 6.35 and 12.7 mm; **fails for 3.175 mm** (45.6 MPa against a band of 40.8 MPa), as expected there. Kept as an expected failure |
| VO5 | **fails**: the lengths calibrated on the first laminate overestimate the smallest hole of the second by 24 %. Kept as an expected failure |

**What this says, and what it does not.** With the energy of broken fibres, counted by the cosine, a straight cohesive crack predicts the size effect of a second lay-up of the same material from the
strength without a hole to about 1 % for holes of 6 mm and more. It is too strong for the 3 mm hole, where the paper reports pull-out. The two classical criteria need a notched test and carry over worse. The statement is limited: one
material, two quasi-isotropic lay-ups, thin plies, tension; the model was fixed before I read the second paper, but I had read it before the calculation; and four points are few.

**Errors of mine that run 1 showed**

- **OH1:** 4.6 to 5.2 % too much stress at the hole edge. The method took the traction of the corner node, which carries the error of the curved edge. It now extrapolates from the four nodes behind it: 0.5 to
  0.7 %. The strengths do not use this number.
- **OH3:** the cells did not resolve the cohesive zone of the brittle case (5 µm cells, 12 µm zone length), and the iteration failed. The solver now refuses such a mesh, and the test uses a zone of 0.1 mm. It then
  gave 0.9991 of the edge strength where the lower bound said 1; the bound had left no room for the accuracy of the edge stress. Kept as an expected failure, OH3b (post hoc) uses 0.99.
- **OH6:** a reference number was typed wrongly in the test; it is now read from the file of P13.

| Check | Result |
|---|---|
| OH2 | the condensed solver equals the general one to 2.1e-14 of the strength at 14 loads up to the peak |
| OH4 | 1.5e-14 |
| OH5 | cells −0.065 %, steps −0.001 %, penalty +0.008 %, length +0.025 % |
| OH6 | the ten numbers of P13 within 0.42 % |
| time | about 0.2 s per strength; the general solver took 4 to 34 s |

**Added after run 1:** the four comparisons stand in the card of the ply with their bands, and VO6 checks that they are what the code gives today.

**Not verified:** nobody has held the numbers against the printed pages; the load direction of the second set and the meaning of the numbers in brackets in its table (taken as coefficients of variation) come from the text,
not from a statement in the table.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_open_hole.py::test_vo4_smaller_holes_agree_as_well[3.175]` | finding | `test_open_hole.py::test_vo4b_the_smallest_hole_is_overestimated` |
| `test_open_hole.py::test_vo5_calibrated_lengths_carry_over_to_the_other_layup` | finding | `test_open_hole.py::test_vo5b_the_calibrated_lengths_are_no_constants_of_the_material` |
| `test_open_hole.py::test_oh3_limits_of_the_toughness` | check corrected | `test_open_hole.py::test_oh3b_post_hoc_limits_with_the_accuracy_of_the_edge_stress` |
<!-- /vv_kapanan -->
