# SB5b — yield stress of printed IN625 against orientation: a blind prediction (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; second part of task WP14-T2 of
`docs/advanced_mechanics_materials_research/`. Production code: `hill48_from_yields` in `core/cyclic_plasticity.py` and the law `Hill48`.

## Data to be read after this commit

N. Moser and others (2024), "AM Bench 2022 Macroscale Tensile Challenge at Different Orientations (CHAL-AMB2022-04-MaTTO) and Summary of Predictions", Integrating
Materials and Manufacturing Innovation 13:155-174, doi 10.1007/s40192-023-00333-3 (NIST). Tension of as-built IN625 from laser powder bed fusion, two scan
strategies (XY and X-only), several angles between the load and the build direction.

**What I have seen of it:** title, abstract, and two lines from a search engine: "620.7 ± 10.1 INV INV 692.9 ± 8.9 701.5 ± 4.7" without the angles, and "a spread of 138.9 MPa in yield
strength across all specimens". Not the table, not which angles were tested, not the trend.

## Prediction

- **Calibration:** the mean yield stresses at 0°, 45° and 90° to the build direction, for each scan strategy by itself. If 45° is missing or invalid, the valid angle closest to 45° takes its place, the
  smaller one in a tie. A strategy without three valid angles is left out.
- **Model:** Hill (1948) with rotational symmetry about the build direction. With c = cos θ, s = sin θ and F = G = ½:
  (y₀/y(θ))² = F c⁴ + G (c² − s²)² + H s⁴ + 2 M s² c². Three yield stresses fix it; nothing is left to choose.
- **Validation:** the yield stress at every other valid angle.

**Band:** 2 s with s² = s_test² + s_model²; s_test is the ± of the paper at that angle, s_model follows from the ± of the three calibration angles through the formula. What the ± means will be
written down from the paper.

| ID | Statement |
|---|---|
| HY1, HY2 | the formula and the law of the library agree (1e-12); sets of three stresses that no Hill law has are refused |
| VI1 | every held-out angle lies in the band |
| VI2 | the mean error of Hill is smaller than that of an isotropic law with the mean of the three calibration stresses |
| VI3 | the mean error of Hill is smaller than that of straight lines between the calibration angles |

VI3 is the harder question: three numbers and a ruler also interpolate. If the straight lines do as well, the data do not speak for Hill's law, only for a smooth curve.

What fails stays in the list, and the data set is stored with its roles either way.

## Data (read after the commit above)

Tables 3 and 4 of the article, copied from the publisher's page on 24 December 2026, licence CC BY 4.0; the correction published in February 2024 concerns the chemical composition only. The ± is the standard deviation over the
specimens (12, and 9 for XY at 30°). Stored as `examples/foundations/measured/in625_orientation_moser_2024` with the roles that the rule above gives.

- **XY strategy:** all five angles valid. 0°, 45°, 90° calibrate, 30° and 60° validate.
- **X-only strategy:** 30° and 45° invalid (failure outside the gauge length). 60° takes the place of 45°, and nothing is left to validate.

## Result (2026-12-24): the prediction failed

| Angle | Measured | Hill 1948 | Band 2 s | Isotropic | Straight lines |
|---:|---:|---:|---:|---:|---:|
| 30° | 715.9 ± 20.1 MPa | 690.8 (−3.5 %) | 42.4 | 707.2 | 698.7 |
| 60° | 719.0 ± 8.1 MPa | 740.8 (+3.0 %) | 21.7 | 707.2 | 729.7 |

| ID | Outcome |
|---|---|
| VI1 | holds at 30°, **fails at 60°**: 21.8 MPa apart with a band of 21.7 MPa |
| VI2 | **fails**: mean error 23.4 MPa, an isotropic law with one number has 10.2 MPa |
| VI3 | **fails**: straight lines between the calibration angles have 13.9 MPa |

The measured stress rises by 62 MPa over the first 30°, stays level up to 60° and rises again to 90°. Hill's quadratic form rises evenly and cannot do that. Calibrated at three angles it is worse between them than no
anisotropy at all. VI1 at 60° misses by 0.1 MPa and alone would mean little; VI2 and VI3 are clear.

**Consequences.** The three checks stay in the test suite as expected failures. The notes of `hill48_from_yields` warn of this. The material card of this alloy (`examples/foundations/materials2/in625_lpbf_as_built.yaml`) holds
the measured table over the angle and no model. A plateau between 30° and 60° is what a texture with a cube axis along the build direction could give; that is a guess to be tested with the crystal model of the library (`core/crystal.py`)
on data not yet used, for example the flow stresses at 5, 10 and 20 % strain of the same tables, which are stored but were not used here.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_in625_orientation.py::test_vi1_the_held_out_angles_lie_in_the_band[60.0]` | finding | `test_in625_orientation.py::test_vi5_hill_from_three_angles_misses_the_angles_between` |
| `test_in625_orientation.py::test_vi2_hill_is_closer_than_an_isotropic_law` | finding | `test_in625_orientation.py::test_vi5_hill_from_three_angles_misses_the_angles_between` |
| `test_in625_orientation.py::test_vi3_hill_is_closer_than_straight_lines` | finding | `test_in625_orientation.py::test_vi5_hill_from_three_angles_misses_the_angles_between` |
<!-- /vv_kapanan -->
