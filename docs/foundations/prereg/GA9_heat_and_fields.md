# GA9 — heat conduction and fields in analyses (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `fem/mesh/heat_model.py`, `configuration/formulas.py`, sections `heat` and `field` in `configuration/analysis.py`, `execution/analyse.py`, `execution/analysis_report.py`. Tests: `tests/toporlogy/test_heat_analysis.py`.

## Need

Hot parts are loaded by their temperature, and an analysis file could only give one number for the whole part. Conduction on general meshes existed as a class without names for faces, without heat balances and without an error estimate. Pressures and temperatures that change over the part needed a Python program.

## Method

`HeatModel` puts names, regions, balances and the recovery of GA5 (here for the heat flux) on the existing `HeatProblem`. The section `heat` solves it on the mesh of every refinement round; a load `{type: temperature, from: heat}` takes T minus the temperature without stress. Formulas are parsed with Python's own parser and calculated piece by piece from a list of allowed words; nothing is executed.

**Considered and not used:** `eval` with a reduced set of names (not safe); tables of values at points (needs a rule between the points; later if asked for).

**Limits:** steady state; conductivities, film coefficients and expansion do not depend on the temperature; no radiation; heat does not cross ties, bolts and cyclic faces (refused). Refinement looks at stresses and not at temperatures.

## Known before this commit

One bracket with a heat flux, convection and a held wall was run and its page looked at. The heat balance closed to 7e-13. **Not run before this commit:** every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| HE1 | plate with convection (NAFEMS T4: 0.6 m × 1 m, k = 52, h = 750, 100° at the bottom, target 18.25° at x = 0.6, y = 0.2) against the exact series, T3, T6, Q4, Q9 | series 18.25 ± 0.02; 0.5 % for linear, 0.1 % for quadratic cells | the target has four digits; the series is exact |
| HE2 | pipe with a logarithmic temperature: order of the energy error with T6, estimate against true error, heat flow | 2 ± 0.25; 0.8 to 1.2 | approximation theory |
| HE3 | block of two materials with a source in one: exact quadratic temperature, smooth flux; flux and temperature as functions; plate with a thickness | 1e-9; 1e-8 | T10 holds the solution |
| HE4 | thermal stress in that pipe, plane strain: hoop stress along a radius against the closed formula | 1 % of the largest | — |
| HE5 | the same analysis from a file and in Python, with units; verdicts of temperatures; written files; conduction alone | 1e-9; 1e-8 | — |
| HE6 | formulas against NumPy; words that are not allowed; pressure of water as a formula, as a traction and as the load `hydrostatic` | 1e-14; 1e-12 | — |
| HE7 | wrong sections: each problem at its place | — | — |

The material data, geometry and target of T4 are taken from the public verification pages of Abaqus and COMSOL (looked up on 2026-12-26). The NAFEMS document itself was not available.
