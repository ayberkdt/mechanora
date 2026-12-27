# FD_V02: benchmarks as files, with runs that are kept

Task V02 of [the foundation plan](../../foundation_plan/README.md); the decision is [ADR-003](../../foundation_plan/adr/ADR-003_benchmark_manifests.md). Written on 26 December 2026, before `tests/toporlogy/test_benchmark_manifests.py` and any of the five benchmarks was run.

## Need

The preregistrations are read by people, the catalogue says which test compares what, the claims say what may be said. None of them holds the input of a benchmark in a form from which the problem can be built again: geometry, material, loads, meshes, reference, metric and limit are lines of a test. Nobody can see whether a limit was moved after the first run without reading the history of the test, and a run that failed leaves no trace outside a log file.

## Method

* `configuration/benchmarks.py` reads `science/benchmarks/<name>.yaml`. Every number has a unit and every formula is worked out with dimensions. A file is refused without a unit, a reference, the reason of a limit, a falsifier or a word about its limits, and when it claims more evidence than its reference can give (closed form E2, independent program or published calculation E3, measurement E4). Material that was made up cannot be compared with a measurement. All problems are told at once, each with its place.
* `execution/benchmark_cases.py` calculates. A case gets the numbers of the file in SI units and the numbers of one level; it does not get the reference, the metric or the limit.
* `execution/benchmark_runs.py` compares and keeps. A run carries the digest of its manifest (content without remarks and layout), the commit in which the file was registered, the code, the machine, time and memory, and the digest of the run before it. Failed, stopped, broken and impossible runs stay.
* `python -m toporlogy benchmarks` lists, runs, shows.

The first five, all with code that existed before this plan: B01 bar in tension, B04 round hole in a wide plate, B05 heat through a slab and a warmed bar between fixed ends, B07 perfectly plastic metal, B08 mass on a spring and a damper. The numbers are those of the plan's `BENCHMARKS.md`; the references are derived in the files as formulas.

**Known before this commit.** The solutions behind these five are used in older tests of the library (Kirsch stress in GA5 with exact tractions at the outer edge, uniaxial plasticity, single oscillators), so four of the five are expected to pass. New here are the sequence of plate widths with its order, the calculation in millimetres, and everything about files and records. No number of a benchmark was calculated before.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| V02-1 | 26 kinds of mistakes in a file, one at a time; three at once; a file with the wrong name | each refused, with place and reason | the plan: schema safety, missing reference, inconsistent units |
| V02-2 | B01 written in millimetres, square centimetres, N/mm² and kN; the same file with other layout and remarks | the same numbers to 1e-14; the same digest only for the second | conversion is one multiplication |
| V02-3 | 300 random formulas against Python and against the dimensions followed by hand; twelve forbidden ones | 1e-12, equal dimensions; refused | a formula of the file is a reference value, so it has to be worked out right |
| V02-4 | the metrics relative, absolute, exact and order on numbers with a known difference; NaN, infinity, nothing | known result; never passed | a check that passes without a number shows nothing |
| V02-5 | the five benchmarks | the limits in their files | written there, with the reason of each |
| V02-6 | each of the five calculated with one wrong number (1e-6 of a modulus, 3 % of the pull at the hole, 0.1 % of a damper) while the reference stays | the quantities that depend on it miss their limits | shows that the comparison can fail |
| V02-7 | runs with a wrong number, a breakdown, a missing program, no number and a right one; one of them taken out, one made better, the last one removed; a limit moved afterwards; a budget of 0.05 s; seeds 11, 11, 12; a file before and after its commit | all are kept in order; each manipulation is noticed; "another manifest"; stopped before the third level; equal, equal, different; registered only after the commit | the plan: failed outcome retained, baseline hash mismatch, seed reproducibility, budget and stop |
| V02-8 | the command: list, run, run without keeping, a wrong reference, an unknown name, a broken file, no folder | exit codes 0, 0, 0, 1, 2, 2, 2 | the codes of the other commands |
| V02-9 | the runs kept in the repository | the last run of every file belongs to the file as it is, was made after its commit, and passed or stands in the ledger; the tasks exist in the plan | otherwise the files are decoration |

Falsified if a benchmark needs its reference inside the case to be calculated, or if a run can be made to look better without a digest noticing.

What the chain of digests is not: a protection against somebody who writes all records anew. That shows in the history of the repository only.

## Result

First run (`docs/olcumler/fd_v02_ilk_kosu.txt`): the five benchmarks passed, 43 of the 45 tests too. Of the two failures one was a mistake of the test (a planted mistake was refused, but for another reason than the one meant) and one a fault of the module: the order of convergence of values with an infinite last one ended in an exception instead of a miss. Both repaired; 45 passed, the same with the oldest supported versions.

| ID | Measured | Verdict |
|---|---|---|
| V02-1 | 26 mistakes, three at once and a wrong name: refused with place and reason | met after the test was repaired |
| V02-2 | equal numbers to 1e-14; the digest is blind to remarks and layout and sees units | met |
| V02-3 | 300 random formulas: value to 1e-12 and the dimension followed by hand | met |
| V02-4 | known differences, orders 1, 2 and 3.5 found to 1e-9; no pass without a finite number | met after the repair |
| V02-5 | B01 at most 8.5e-13 of the reference, in metres and in millimetres; B05 at most 1.0e-14; B07 at most 2.9e-15, the same for 1, 4 and 40 steps; B08 peak 4.9e-13, its place 5.0e-8; B04 peak 2.99 %, 0.82 %, 0.29 % above three times the pull at widths 10, 20, 40, order 1.53 (limit 1.5), stress on the free edge 0.006 % of the peak | met |
| V02-6 | all five miss the quantities that depend on the wrong number | met |
| V02-7 | all runs kept in order; a run taken out, changed, or cut off at the end is noticed; a moved limit makes the old runs those of another manifest; stopped before level 3; the same seed gives the same numbers; registered only once the file is in a commit | met |
| V02-8 | exit codes as registered | met |
| V02-9 | five kept runs, all of the files as they are and made after their commit | met |

**About B04.** The order was met with little to spare. The width of the plate alone disturbs the peak like (a / W)^2 (2.87 %, 0.71 %, 0.18 %, taken from finer meshes after the registered run), but 48 cells on a quarter of the hole leave an error of the smoothed stress of 0.1 %, which is no longer small beside it at width 40. With 96 cells the order is 1.86. The remark in the file that a plate of width 40 is 0.1 % away from an infinite one is too small by a factor of nearly two; the limit does not rest on it.

Not covered: the reader sees dimensions, not meanings. A circular frequency given where a frequency is meant has the same dimension and passes.
