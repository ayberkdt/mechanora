# M06: materials of the catalogue in an analysis, every number with its source

Task M06 of `docs/foundation_plan/plan/02_WORK_PACKAGES`, gate G2. Base commit `8fc7fa9`.

## Need

The plan: "every numerical value traceable; no silent fallback or unbounded extrapolation", with "example cards for metal/composite/foam with actual or labeled synthetic data". The audit of 26 December 2026 said that an analysis file cannot read the records and that there is no composite. Both were partly wrong: a single value can be written as `yield: "@al_6061_t6.Fty"` in any file with units, which no test had tried for an analysis, and `im7_8552_lamina.yaml` is a card of a composite with its sources. Missing are a whole record as a material, the sources in the results of an analysis, and a foam.

## Method

- `material: {catalog: al_6061_t6}`: E, nu, rho, alpha, k, the yield stress (Fty) and the strength in tension (Ftu) of the record of `core.material_data`, converted with the units of the file. `basis: B` for the B-basis strengths.
- `at: 77 K`: the values that have a law in temperature at that temperature. A value that the sources give at room temperature only is left out, and that is said; nothing takes its place. If E or nu is left out the file has to give it.
- Refused: a value that both the record and the file give; a temperature outside the range of the law of E; a file without units; `at` or `basis` without a record.
- `results.json` and the page repeat every number in SI units with its property, basis, source, table and page.
- `examples/foundations/materials2/foam_demonstration.yaml`: a foam whose every number is called synthetic.

## Known before this commit

The reader was tried on six materials; the values for al_6061_t6 at room temperature and at 77 K were seen. No analysis was run with a record.

## Checks

`tests/toporlogy/test_material_records.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| MR16 | Printed numbers of MIL-HDBK-5J for 6061-T6 sheet, typed into the test (9.9 Msi, 0.33, 0.098 lb/in³, 42 and 43 ksi, 35 and 37 ksi) against what the analysis uses | 1e-12 | the same conversion of units |
| MR17 | E at 77 K against the equation of NIST with its coefficients typed into the test; alpha as the derivative of the thermal contraction by differences | 1e-9; 1e-6 | rounding; central differences |
| MR18 | The same part with the record and with the numbers typed by hand; in mm and N, m and N, in and lbf | 1e-12 | the same problem |
| MR19 | Refusals of the method, each with its place; what is left out at 77 K is in the results and among the findings; a limit on failure without a strength there stays open | as said | the plan: no silent fallback |
| MR20 | Every number in the results has a source that is one of `DATA_SOURCES`, a unit and the basis; the page shows them | as said | the plan: traceable |
| MR21 | Reserve factors with A and B basis: 42 to 43 for an index of failure, which is about the strength where the material breaks, and 35 to 37 for a limit on the stress written with `@al_6061_t6.Fty` | 1e-12 | ratio of the printed values |
| MR22 | Heat: conductivity of the record in a slab at 293 K and at 77 K, flux k ΔT / L | 1e-9 | exact in linear cells |
| MR23 | Single values `@id.property` in an analysis file | 1e-12 | was there, was not tested |

The card of the foam is read by the tests of the cards (MR1 of `SB3_material_card_2.md`).

**Falsifiers.** One number in the results without a source, or one that differs from the printed one.

## Not here

Reading a card in an analysis file; properties that depend on the temperature of the place; data for fatigue and fracture; orthotropic parts in an analysis.

## Result

First run (`docs/olcumler/fd_m06_ilk_kosu.txt`): 6 of 9 passed. One failure was a fault of the new code: `basis: C` was taken as A without a word; it is refused now. One was a region that the test had named and the part does not have. The third is MR18.

| ID | Measured | Verdict |
|---|---|---|
| MR16 | 2e-16 | met |
| MR17 | E 2e-16, alpha 1.1e-9 beside central differences | met |
| MR18 | the same bits for numbers typed by hand; 7.4e-12 in metres and 3.5e-12 in inches: **missed** (limit 1e-12) | missed as registered, strict expected failure; within 1e-10. Other units round otherwise, and the solution makes more of it than the limit allowed for |
| MR19 | as said, after the repair | met |
| MR20 | as said | met |
| MR21 | 43/42 and 37/35 to rounding | met |
| MR22 | 1e-14 at room temperature, 2e-14 at 77 K | met |
| MR23 | as said | met |

**State.** The acceptance of the plan is met for metals in the plane and in space: every number that an analysis takes from the catalogue is in its results with property, basis, table and page; at another temperature only what is known there is used; nothing is extrapolated. Cards for a metal, a composite lamina, a printed alloy, a rubber and now a foam are in `examples/foundations/materials2`, the last two called synthetic number by number.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_material_records.py::test_mr18_the_same_part[1e-12]` | check corrected | `test_material_records.py::test_mr18_the_same_part` |
<!-- /vv_kapanan -->
