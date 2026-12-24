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
