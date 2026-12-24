# SE4 — performance record: ten parts, whole problems, acceptance table (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP17-T1 of
`docs/advanced_mechanics_materials_research/` and section 0.4 of the implementation program. Production code: `execution/bench.py`,
`toporlogy bench` (`execution/cli.py`), `environment` and `peak_memory` (`execution/record.py`). Tests: `tests/toporlogy/test_bench.py`.

## Why

Seconds in a document go stale with the next machine. The plan (`13_HPC_AND_PERFORMANCE_PLAN.md` §3) asks for ten parts of an analysis
measured separately, for ratios instead of times, and for a record that a later version can be held against.

## Method

- **Parts.** Each of the ten parts is timed (best of three after a first call) against a reference in the same process: either the
  same work done the plain way (ratio: larger is better) or a natural unit (ratio: smaller is better).
- **Whole problem.** Elastic-plastic bar 4n × n × n, end displacement, nominal strain 0.2 % and 0.4 %, the problem of P20. Every run
  has a process of its own; its peak memory is `VmHWM` on Linux. `--old` repeats it with the element products and the
  factorisation the library had until commit `c592772`; the start of the Newton iteration is the new one in both, because the old one rejects
  these meshes.
- **Correctness beside the time.** Residual; virtual work (reactions times displacement increment against ∫ σ:Δε dV by quadrature);
  energy balance (trapezoidal work against stored energy plus dissipation, an error of the time step, not of the solver).
- **Comparison.** `--compare` holds ratios and counts against an earlier record and never seconds.

## Checks (tests)

| ID | Check | Threshold |
|---|---|---|
| BN1 | environment record complete and JSON-ready; `peak_memory` follows an allocation | at least half of it |
| BN2 | the ten parts of the plan, small sizes | finite, > 0 |
| BN3 | element products against the four-operand sum on 108 cells (measured before at 2 000 cells: 106 to 146) | ratio ≥ 5 |
| BN4 | the iteration part is a count: two runs agree; fewer factorisations than with the old start | exact |
| BN5 | whole problem, J2 (H8, T10), finite J2, Drucker–Prager: all quantities of the table; new against old | residual ≤ 1e-10, virtual work ≤ 1e-9, displacement and reactions ≤ 1e-9, equal iterations |
| BN6 | energy mismatch of the two-step J2 bar | in (0, 5 %) |
| BN7 | `compare`: nothing between equal records; four planted losses found; an improvement is not a loss; refusals | exact |
| BN8 | a run that is stopped reports why | — |
| BN9 | the command: record written, exit code 1 when something got worse, 2 for a wrong name | — |

## Acceptance (one recorded run each, `docs/olcumler/se4_kabul.json`, one thread)

| ID | Question | Expected before the run |
|---|---|---|
| AC1 | 8 019 and 38 475 DOF: same answer as the old library itself (`c592772` with the predictor of P04, measured before any change of this branch) | displacement and reactions ≤ 1e-8 |
| AC2 | 38 475 DOF: time of the two steps against the old library | at least 10 times (acceptance of WP11-T1); P20 found 20 |
| AC3 | 107 163 DOF | both steps accepted |
| AC4 | 256 368 DOF in 8 GB | open; the factor alone should take about 2.7 GB (0.82 GB at 107 163, growing with N^(4/3)) |
| AC5 | does the gain depend on the problem? J2 H8, finite J2 H8, Drucker–Prager H8, J2 T10 at about 8 000 DOF, new against old | no threshold: the numbers are the result |

One million DOF on a general mesh is out of reach of a direct solver here: the same law gives 16 GB for the factor. The regular grid
with multigrid has solved that size (P11), for linear elasticity only.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_bench.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/se4_ilk_kosu.txt`.
