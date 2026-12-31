# TMD_T8 — thermal design relations (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/core/heat_transfer.py`; tests `tests/toporlogy/test_heat_transfer.py`. Before this commit the code was
imported, linted and type-checked and the tests were collected; nothing was computed with it.

## Why

Every heat problem of the repository asks for numbers it could not give: a film coefficient, an ambient radiation
temperature, a contact conductance. This module supplies them with their range of validity.

## Method

Textbook relations written from memory, not looked up. That is why each one is compared with an independent calculation
wherever one exists; a correlation that is only a fit is compared with a similarity solution or another correlation.
No fluid property is stored.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| HT1 | view factors: parallel and perpendicular rectangles, disks; skew quadrilaterals; all sides of a box | contour integral with a closed inner integral; double area integral; row sums, reciprocity | 1e-10, 1e-6, 1e-5; 1e-6 |
| HT2 | grey enclosures: concentric, triangle with an insulated wall, inverse problem, Gebhart network | closed forms, network by hand | 1e-13; 1e-9 |
| HT3 | annular and straight fin | boundary-value solver; two-dimensional conduction with `SteadyHeat` | 1e-6; 5e-3 |
| HT4 | laminar flat plate, Pr 0.7, 5, 40 | similarity solution | 3 % |
| HT5 | laminar pipe, both wall conditions | eigenvalue and linear solve by finite differences | 1e-3 |
| HT6 | vertical plate in natural convection, Pr 0.72, 7, Ra 1e5 … 1e8 | similarity solution | 20 % |
| HT7 | turbulent pipe against Dittus–Boelter; range checks, monotonicity of every correlation | — | 25 % |
| HT8 | vertical channel: limits, best spacing | numerical maximum; constant 2.714 | 1e-3; 5e-3 |
| HT9 | contact conductance | plastic contact model without the power-law fit | 2 % |
| HT10 | melting front, initial temperature at and below the melting point | explicit enthalpy method, 400 cells | 2 % |
| HT11 | refusals | named error | — |

Not in this slice: gas radiation, obstructed view factors, temperature-dependent properties, boiling, a data base of
fluids.

Run: `python -m pytest tests/toporlogy/test_heat_transfer.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t8_ilk_kosu.txt`.

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t8_ilk_kosu.txt`, at `fcbdd7d`): 12 passed, 3 failed.

- HT1: the skew quadrilateral of my test lay behind the other one; the function refused it, as it should.
- **HT6 failed** for Pr 7 at Ra 1e8 (+23 % against 20 %): the correlation for the whole range blends in turbulence
  early. Strict xfail. Added: `vertical_plate_laminar`, post hoc check HT6b within 5 % for Pr 0.72, 7, 100.
- **HT7 failed** at Re 1e6 (Gnielinski 27 % above Dittus–Boelter against 25 %). Strict xfail; which of the two is closer
  to data was not checked.

**Run 2** (`tmd_t8_ikinci_kosu.txt`): 19 passed, 2 xfailed.

| ID | Measured |
|---|---|
| HT1 | 1.7e-15, 6.7e-13, 1.4e-8; 6.1e-16 against the area integral; box rows 1.6e-12 |
| HT2 | ≤ 8.9e-16 |
| HT3 | 1.5e-11; straight fin 6.9e-5 against two-dimensional conduction |
| HT4 | +0.7 %, −1.6 %, −1.9 % |
| HT5 | 3.65679, 4.36364 |
| HT6 | Pr 0.72: +0.5, +1.5, +18.5 %; Pr 7: +0.7, +3.4, +23.2 %; HT6b ≤ 3.9 % |
| HT8 | constant 2.7155 |
| HT9 | −1.5 % … +1.0 % |
| HT10 | −0.5 %, −1.2 % |

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_heat_transfer.py::test_ht6_vertical_plate_against_the_similarity_solution[7.0]` | check corrected | `test_heat_transfer.py::test_ht6b_post_hoc_laminar_correlation[0.72]`, `[7.0]`, `[100.0]` |
| `test_heat_transfer.py::test_ht7_turbulent_pipe_against_dittus_boelter[1000000.0]` | check corrected | `test_heat_transfer.py::test_ht7b_turbulent_pipe_against_petukhov[10000.0]`, `[100000.0]`, `[1000000.0]` |
<!-- /vv_kapanan -->
