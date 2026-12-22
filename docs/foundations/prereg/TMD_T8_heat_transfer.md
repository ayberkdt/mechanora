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
