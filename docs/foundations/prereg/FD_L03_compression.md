# FD_L03 (a) — laminates with a hole in compression

Task L03 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3), first of two parts; the second joins ply damage and delamination. Limits below were written before the first run of the tests.

**Need.** `SD3_ply_damage.md` lists "compression with a hole" among what was not checked. The law has a kink band, but no laminate had been pressed together until it failed, and `NotchedLaminate` could only pull.

**Method.** `fem/mesh/laminate_damage.py`: `compression=True` in `NotchedLaminate`, `laminate_strength` and `transfer_length`. The law `core/ply_damage.py` stays as it was committed on 24 December 2026; no number in it was touched. The height of the crack band is X_c t/(2 S_L), the same argument as in tension with the strength of a kinked ply; it was fixed before any laminate below was calculated.

**Sources.** Measured strengths: `examples/foundations/measured/im7_8552_open_hole_compression_lee_2008` (Lee and Soutis 2008, quoted via Xu and others 2020; the paper of 2008 was not read). Ply data: Camanho, Maimí and Dávila 2007, as in the tension tests. The energy of matrix compression is the same assumption as there (G_sliding/cos 53°).

**Known before this commit.** The five measured strengths. The only laminate calculated in compression so far is [0/90], which is in no check: 675 MPa without a hole, 344 MPa with a hole of 4 mm in a strip of 20 mm. The unnotched strength of a quasi-isotropic laminate from X_c = 1200 MPa can be estimated by hand (strain X_c/E_1 = 0.7 %, about 450 MPa), so a miss of HC5 is expected: the strength of coupons with parallel fibres in compression is known to be lower than what the same plies carry in a laminate, and another source gives 1690 MPa for the same material.

| ID | Check | Limit | Reason |
|---|---|---|---|
| HC1 | a ply alone, pressed along its fibres and across them: strength and strain | 0.5 % | X_c and Y_c themselves; 800 steps of strain |
| HC2 | a bar with one row of weaker cells, three meshes, through the snap-back in compression: stress and end displacement against the closed form; energy against G | 0.2 %; 1 % | the limits of PD6 in tension |
| HC3 | hole of 6.4 mm: cells of 0.4 and 0.2 mm along the ligament; strip twice as long | 3 %; 3 % | the limit of PD8; the tests had 5 diameters of free length, the mesh needs 6 |
| HC4 | height of the band times ½ and 2 | 5 % | the limit of PD11 in tension |
| HC5 | the laminate [45/90/−45/0]4s without a hole, from ply data | 10 % of 675 MPa | the criterion for notched strengths; a miss is expected, see above |
| HC6 (slow) | **blind:** holes of 3.2, 6.4, 12.7 and 25.4 mm | 10 % each | the criterion of the tension tests (WP03-T3) |
| HC7 | results are magnitudes; the ligament kinks and no fibre tears; warning for a band higher than half the hole | as said | definitions |

**Added after the first run and before the runs they name (28 December 2026).** The first run gave errors that grow with the hole (+1.9, −0.5, +9.8, +13.9 %), so the second falsifier spoke. Its explanation can be tested. In the band of the model every ply spends its own energy: Σ share · G_xc |cos θ| = 64 kJ/m² for this laminate, where the slit tests of Xu and others (2020) give 31.3 kJ/m² for the laminate. The strengths of the slit tests are not used anywhere here.

| ID | Check | Limit | Reason |
|---|---|---|---|
| HC8 (slow) | the four holes again with G_xc = 31.3/Σ share |cos θ| = 51.9 kJ/m² from the slit tests, between grips with a free length of 5 diameters as tested | 10 % each, and the largest error not at the largest hole with the smallest at the smallest | the same criterion; if the errors still grow, the explanation is wrong |
| HC9 | with stiff grips: free length 5 against 11 diameters; two meshes | 3 %; 3 % | what HC3 asked for; run once by hand: 358.6 and 361.2 MPa |

**Falsifiers.** HC3: a strength that goes on falling with the cell size. HC6: errors that grow steadily with the size of the hole (then the energy of the kink band is wrong, not the strength).

**What the tests can show.** Whether the same law and the same ply data that gave four tension strengths blind within 8 % also give the strengths in compression. If they do not, the errors stay as they are; nothing is fitted.

**Not here.** Buckling of the strip or of loose plies, delamination (part b), fatigue, other materials. A second series, [90/0/−45/45]3s, was seen as a quotation in a thesis; its source could not be read, so it is not used.

## Result

Runs: `docs/olcumler/fd_l03a_ilk_kosu.txt` (all, one after the other). First run: 2 passed, 5 failed. No limit was changed and no number of the material was adjusted.

**The blind strengths (HC6).** The strips as registered:

| Hole (mm) | Test (MPa) | Model | Error | HC8: energy of the slit tests, between grips |
|---:|---:|---:|---:|---:|
| 3.2 | 379 | 386.4 | +1.9 % | 350.6, −7.5 % |
| 6.4 | 351 | 349.3 | −0.5 % | 311.5, −11.2 % |
| 12.7 | 300 | 329.3 | +9.8 % | 296.6, −1.1 % |
| 25.4 | 285 | 324.6 | +13.9 %, limit missed | 286.0, +0.3 % |

**A falsifier spoke.** The errors grow with the hole. In the band every ply spends its own energy, 64 kJ/m² for the laminate, while slit tests give 31.3. With that value (HC8) the two large holes agree within 1.1 % and the trend is gone, but the hole of 6.4 mm becomes 11.2 % too weak and misses the limit. So the energy of the kink band explains the large holes, and no single set of ply values gives all four strengths. Between grips with the energy of the plies the errors are +3.3, +2.2, +12.5 and +16.7 %. A calculation after the fact with a ply strength of 1790 MPa, which gives the laminate without a hole its 675 MPa, does not help the hole of 6.4 mm either (−12.4 %).

**The laminate without a hole (HC5)** comes out at 591 MPa, 12.5 % too low, as expected. The 0° plies of the model begin to kink at 452 MPa, and the others take over while the load goes on rising; whether real plies do that is not known here.

**What the first run corrected.** HC3: an even stress three diameters from the hole is not what grips do, and a strip twice as long carries 3.9 % more. `NotchedLaminate` has `grips` now: the free length of 5 and of 11 diameters then differ by 0.7 %. The path of the largest hole stopped between grips, because a body of several materials did not pass on the viscosity of its laws. The events without equilibrium were corrected as part (b) says; that moved the largest hole of HC8 from 287.6 to 286.0 MPa and nothing in the tests with a hole in tension.

**Faults of the tests.** HC2 had steps so large that the trapezoidal rule was 1.003 % off (4.2, 1.0, 0.2 % with 120, 240, 480 steps); it takes 480 now. HC6 asked for a length that rounding made too short. HC7 expected tension strength in fibres that have kinked, which the law takes away.

| ID | Measured | Verdict |
|---|---|---|
| HC1 | strength −0.004 and −0.06 %, strain +0.1 % | met |
| HC2 | 1e-4 to 2.9e-4 of the strength; energy 1.0004, 1.0010, 1.0021 | met after the correction of the steps |
| HC3 | cells 0.07 %; length 3.9 % | met; missed |
| HC4 | +2.4 and −0.4 % | met |
| HC5 | −12.5 % | missed, as expected |
| HC6 | +1.9, −0.5, +9.8 %; +13.9 % | met for three; missed |
| HC7 | as said | met after the correction of the test |
| HC8 | −7.5, −1.1, +0.3 %; −11.2 % | met for three; missed |
| HC9 | cells 0.04 %, length 0.7 % | met |

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_ply_damage_compression.py::test_hc3_twice_the_length` | check corrected | `test_ply_damage_compression.py::test_hc9_strips_between_grips` |
| `test_ply_damage_compression.py::test_hc5_the_laminate_without_a_hole` | finding | `test_ply_damage_compression.py::test_hc5b_the_laminate_without_a_hole_is_stronger_than_its_plies_say` |
| `test_ply_damage_compression.py::test_hc6_four_holes[25.4]` | finding | `test_ply_damage_compression.py::test_hc6b_with_the_energy_of_the_plies_the_largest_hole_is_too_strong` |
| `test_ply_damage_compression.py::test_hc8_four_holes_with_the_energy_of_slit_tests[6.4]` | finding | `test_ply_damage_compression.py::test_hc8b_with_the_energy_of_slit_tests_one_hole_is_too_weak` |
<!-- /vv_kapanan -->
