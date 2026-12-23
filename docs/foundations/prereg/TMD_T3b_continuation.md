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

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t3b_ilk_kosu.txt`, at the preregistration commit `bafd190`): 1 passed, 4 failed, all for
mistakes in the tests. IC2, IC5 and IC6 named a parameter of the roller support that does not exist. IC3 called
`Study.run()` without the limits of the config, so the run stopped after 100 iterations at the third value of q and its
objective belonged to q = 19.7. Production code and thresholds unchanged.

**Run 2** (`tmd_t3b_ikinci_kosu.txt`): 5 passed.

| ID | Measured |
|---|---|
| IC3 | published loop 24.296 (86 iterations), `Study` 23.965 (166): −1.36 %. The channels merge in both. The prediction "within 1 %" failed; the threshold of 2 % holds |
| IC4 | constant q = 9.85: 33.756, 1.389 times the reference, two separate channels |
| IC6 | half MBB beam: p = 3 gives 219.84, p = 1, 2, 3 gives 228.03 (+3.7 %) in the same 120 iterations |

**Reading.** The schedule finds the merged channel of the double pipe; it is not better in general. It made the half MBB
beam worse, and for the cold plate (`cold_plate2d`, 160 iterations, q = 100, 50, 20, 10) the result had another topology
and no lower temperature than the run with a constant q = 20 (objective 3395 against 2964, at different final q). For a
new problem, run it with and without.

**After the runs.** Reading the checkpoint code showed that it stored the schedule's counters but not the interpolation:
a resumed run went on with the first value until the next step. IC7 (post hoc) failed on that and passes since the
checkpoint holds the interpolation too; checkpoints written before stay readable.

The example `double_pipe2d` now uses the longer box and this schedule: dissipation 24.35 against 34.87 without it.
