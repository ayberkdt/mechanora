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
| HE4 | thermal stress in that pipe, plane strain: hoop stress along a radius against the closed formula | 1 % of the largest | discretisation: T6 with 16 cells through the wall, stress of the order 2 ° |
| HE5 | the same analysis from a file and in Python, with units; verdicts of temperatures; written files; conduction alone | 1e-9; 1e-8 | rounding times the condition of the stiffness, one more root for energies ° |
| HE6 | formulas against NumPy; words that are not allowed; pressure of water as a formula, as a traction and as the load `hydrostatic` | 1e-14; 1e-12 | rounding: the same operations; integrals over the face ° |
| HE7 | wrong sections: each problem at its place | — | — |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

The material data, geometry and target of T4 are taken from the public verification pages of Abaqus and COMSOL (looked up on 2026-12-26). The NAFEMS document itself was not available.

## Result

First run: 6 of 10 passed; log `docs/olcumler/ga9_ilk_kosu.txt`. Last run: all of 10; log `docs/olcumler/ga9_son_kosu.txt`.

All four failures were HE1, and they found a **gap in the drawings**: a named point on a side was refused as "not in the part". A reading or a point load on the edge of a plate is an ordinary wish. The side is now cut at the point (line, arc or curve), both parts keep the name, and the point is a node with exactly its coordinates. Check CU8 in `test_curves.py` (added, written after a trial of the same drawing).

**Numbers.** NAFEMS T4, exact value by the series 18.2538 (target 18.25):

| Cells | Temperature | Difference |
|---|---|---|
| 925 T3 | 18.2306 | −0.13 % |
| 925 T6 | 18.2536 | −0.0008 % |
| 933 Q4 | 18.2539 | +0.001 % |
| 933 Q9 | 18.2538 | +0.0004 % |

Pipe with a logarithmic temperature, T6 at three sizes: true error 0.48 %, 0.11 %, 0.028 % (order 2.09), estimate over true error 0.96, 0.97, 0.98. Thermal stress in that pipe: the hoop stress along a radius differs from the closed formula by at most 0.2 % of its largest value.

At the corner between the held side and the side with convection the heat flux has no finite value; the heat that enters at the bottom therefore still changes with the mesh (10 420 to 10 292), while the temperature at the point does not.
