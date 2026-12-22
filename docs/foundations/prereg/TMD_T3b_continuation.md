# TMD_T3b — continuation of the interpolation exponent (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/optimizers/schedule.py::InterpolationContinuation`, YAML `schedule: {type: interpolation_continuation,
values: […]}`; tests `tests/toporlogy/test_continuation.py`.

## Why

`TMD_T3` reproduces the published designs with the published loop, which lowers the exponent q of the RAMP resistance in
four steps. The `Study` loop had no such schedule. **Seen before this note:** on the longer double pipe (L = 1.5,
90 × 60) with the constant q = 10 of the example, the run ends with two separate channels and a dissipation of 33.97,
against 23.57 published for the same problem on 153 × 102 elements, where the channels merge. With q = 1 and 0.1 it ends
at 41.3 and 45.0. IC4 therefore records something known.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| IC1 | order of the values, count, step at a small change, `finished`, `reset`, `state` | the rule written in the docstring, played by hand | equal |
| IC2 | a schedule with the one value of the config | the run without a schedule | same design, bit for bit |
| IC3 | longer double pipe, 90 × 60, no filter, q = 197, 98.5, 19.7, 9.85 through `Study` with MMA | the published loop (optimality criteria, `test_flow.topflow`) on the same discrete problem | dissipation within 2 % |
| IC4 | negative control: the same run with the constant q = 9.85 | IC3's reference | at least 1.2 times as much |
| IC5 | refusals: no value, a value out of range, an interpolation without an exponent, `every` 0 | named error | — |
| IC6 | half MBB beam, p = 1, 2, 3 against p = 3 from the start | — | recorded, no threshold: for this problem the literature reports no fixed order |

Prediction: IC3 within 1 %, because both loops end in the same basin.

Run: `python -m pytest tests/toporlogy/test_continuation.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t3b_ilk_kosu.txt`.
