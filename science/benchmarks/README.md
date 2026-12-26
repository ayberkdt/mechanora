# Benchmarks

One file for each benchmark: geometry, material, loads, meshes, the reference with its source, how the difference is measured, the limit with its reason, and what would refute it. The file is in a commit before the first run.

```bash
python -m toporlogy benchmarks                # where each of them stands
python -m toporlogy benchmarks B04            # one of them, with its last run
python -m toporlogy benchmarks B04 --run      # calculate, compare, add the run to results/B04.json
```

* `results/<name>.json` only grows. A run that missed a limit, stopped or broke down stays in it.
* A run belongs to the content of its file. After a change of the file the old runs count as runs of another manifest.
* The level of evidence follows from the reference: a closed form gives E2, an independent program or a published calculation E3, a measurement E4.
* The function that calculates (`src/toporlogy/execution/benchmark_cases.py`) does not get the reference or the limit.

Names `B01` to `B18` are those of [the foundation plan](../../docs/foundation_plan/plan/04_VALIDATION/BENCHMARKS.md).
