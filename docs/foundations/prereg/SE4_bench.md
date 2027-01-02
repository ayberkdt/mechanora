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
| BN7 | `compare_records`: nothing between equal records; four planted losses found; an improvement is not a loss; refusals | exact |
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

## Result (2026-12-24)

**Run 1** (`docs/olcumler/se4_ilk_kosu.txt`, at `aad2695`): 11 passed, 1 failed.

- **BN4 failed:** the small size of the iteration part was a bar with two cells across (243 unknowns), where the old and the new start need the same nine
  factorisations. The difference begins at three cells (9 against 11) and grows: 10 and 13, 11 and 16, 11 and 48 at six cells. The check stays as a
  strict expected failure; BN4b (post hoc) uses three cells, and the default size of the part is now six.
- Run 2: 12 passed, 1 expected failure.

### Acceptance table (`docs/olcumler/se4_kabul.json`)

One thread, shared virtual machine with two cores; the same run varies by about 30 % in time. Bar 4n × n × n in two steps to 0.4 %; tolerance 1e-10. The
memory includes 550 MB for the imported libraries. The bars were measured with the memory changes of SE5.

| Problem | DOF | Assembly s | Factorisation s | Material s | Iterations | Total s | Peak MB | Residual | Virtual work | Energy |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| J2, H8 | 8 019 | 0.30 | 0.85 | 0.25 | 4 + 7 | 1.6 | 664 | 6.3e-15 | 1.7e-15 | 1.5 % |
| J2, H8 | 38 475 | 1.75 | 9.9 | 1.50 | 5 + 7 | 14.3 | 1 193 | 1.4e-14 | 4.4e-15 | 1.5 % |
| J2, H8 | 107 163 | 5.3 | 53.2 | 4.7 | 5 + 7 | 67.6 | 2 481 | 2.9e-12 | 1.9e-15 | 1.5 % |
| J2, H8 | 256 368 | 14.3 | 240.6 | 13.1 | 5 + 7 | 280.3 | 6 060 | 2.6e-11 | 1.6e-15 | 1.5 % |
| J2, T10 | 8 019 | 0.22 | 0.80 | 0.10 | 4 + 7 | 1.3 | 676 | 1.6e-14 | 2.2e-15 | 1.5 % |
| Drucker–Prager, H8 | 8 019 | 0.25 | 1.01 | 0.21 | 2 + 7 | 1.7 | 696 | 7.5e-15 | 2.9e-15 | 2.5 % |
| finite J2, H8 | 8 019 | 0.70 | 0.81 | 7.42 | 4 + 7 | 9.1 | 709 | 1.4e-13 | 7.7e-15 | 1.5 % |

The energy column is the error of two backward Euler steps, not of the solution; it falls with the step (HN13).

| Problem | DOF | New s | Old way s | Times faster | Displacement | Reactions |
|---|---:|---:|---:|---:|---:|---:|
| J2, H8 | 38 475 | 14.3 | 455.8 | **32** | 1.2e-15 | 1.2e-14 |
| J2, T10 | 8 019 | 1.3 | 26.8 | 21 | 1.5e-14 | 1.0e-14 |
| J2, H8 | 8 019 | 1.6 | 30.0 | 19 | 2.1e-15 | 4.5e-15 |
| Drucker–Prager, H8 | 8 019 | 1.7 | 24.1 | 15 | 2.9e-15 | 4.8e-15 |
| finite J2, H8 | 8 019 | 9.1 | 31.2 | **3.4** | 1.5e-14 | 1.5e-13 |

| ID | Answer |
|---|---|
| AC1 | yes: against the library of `c592772` itself, displacement ≤ 1.5e-15, reactions ≤ 1.2e-14 at both sizes |
| AC2 | yes: 14.3 s against 431.4 s for the library of `c592772`, 30 times. P20 had found 20 with the same two ideas in a prototype |
| AC3 | yes, 67.6 s (P20: 103.6 s) |
| AC4 | not at first; the session allows 6 GB, not 8. After SE5 yes: 280 s, 6 060 MB |
| AC5 | **yes, it does.** The gain comes from the element products and the factorisation. It is 15 to 21 times where these two took the time, 32 on the larger mesh, and 3.4 for the finite-strain law, whose own cost is 81 % of the run. SE6 takes that up |

**Limits.** One million DOF was not tried: at the measured growth the factor alone needs about 16 GB. The numbers are for bars; a compact body has larger
separators and a denser factor at the same number of unknowns. PARDISO is not installed here, so its path is NOT VERIFIED.

**Where PARDISO is installed** (added on 24 Dec 2026 after SE9; NumPy 2.2.6, SciPy 1.14.1, one thread): the former history solver never used it, because it factorised the tangent as a general matrix with SuperLU. The comparison is therefore the same: 30.3 s and 1.65 s for J2, 24.7 s and 1.88 s for Drucker–Prager, both at 8 019 DOF.
At 38 475 DOF the new way takes 16.5 s, and the former had not finished after 400 s.

The ten parts (ratio to the reference): assembly 7.7, factorisation 7.7, iteration 4.4, element tangent 166; cost in units of the reference: material 12
elastic laws, history 2.1, gradient 0.008 solutions, refinement 9.6 meshes, cell problem 1.9 solutions, output 31 times `numpy.savez`.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_bench.py::test_bn4_iterations_are_counted_not_timed` | check corrected | `test_bench.py::test_bn4b_post_hoc_iterations_at_three_cells` |
<!-- /vv_kapanan -->
