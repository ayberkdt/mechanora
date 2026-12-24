# SE9 — the direct solvers where PARDISO is installed (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; section 13 of the implementation program (PARDISO, other library versions). Production code: `solvers/pardiso.py`, `fem/mesh/linear.py`. Tests:
`tests/toporlogy/test_pardiso.py`, one line in `test_ordering.py`.

## Why

The suite had run without PARDISO so far. In an environment with the library versions of the reference machine (Python 3.12, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1), which also has pypardiso with MKL on Linux, half of the fast suite was run, and stopped to look
into two failures and its slowness (`docs/olcumler/se9_onceki.txt`: 2 failed, 2 974 passed, 1 171 s).

1. **A matrix that is declared symmetric and is not.** SE2 refuses it, but only on the path of the nested dissection. Small systems, and every `"spd"` system where PARDISO is loaded, take the upper triangle and ignore the rest; the residual is then checked against
   the same symmetrised matrix, so nothing is noticed. No solver of the library declares such a matrix, the history solver says `"general"`; but a caller can.
2. **A search per factorisation.** pypardiso looks for the MKL library whenever a solver object is made, and `DirectSolver` makes one per factorisation. If the library is not on the search path of the system, as after `pip install pypardiso`, the whole environment is
   searched: 146 to 233 ms, measured here, for a factorisation of 0.4 ms.
3. `test_o12` in `test_ordering.py` asks for the elimination order of SuperLU, which PARDISO ignores as documented. The test was wrong there before this program.

## Method

- **Symmetry:** two fixed random vectors v, w; v·(A w) − w·(A v) is zero for a symmetric matrix up to rounding. More than 1e-13 of the sum of all |a_ij| raises the error of SE2. Three products with the matrix, no copy of it.
- **Library:** `load()` remembers the file that was found in the variable that pypardiso reads first.

**Known before this commit:** the numbers above. The new code has not run but for ruff and mypy.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| PA1 | after `load()`, factorise and solve with `glob` and `find_library` of pypardiso replaced by functions that raise | exact | no search is needed any more |
| PA2 | one entry changed by 1e-5 of the largest is refused in all three paths (small, PARDISO or large without an order, nested dissection), 60 to 6 000 unknowns, declared spd and symmetric_indefinite; `"general"` solves it to 1e-10 | exact | a non-associated tangent differs by 1e-2 and more; 1e-5 in one of half a million entries is 1e-10 of their sum, a thousand times the threshold |
| PA3 | symmetric matrices pass: stiffness of seven elements on distorted meshes, moduli over nine decades, and K − σM | exact; the probe below 1e-15 | rounding of sums of random sign; two decades to the threshold |
| PA4 | time of the probe over that of a factorisation, 6 000 unknowns | 2 % | it runs on every solve of a design loop |
| PA5 | the complete fast suite in the environment above | no failure | the user's versions |

## Result (2026-12-24)

**Run 1** (`docs/olcumler/se9_ilk_kosu.txt`, at `231dafc`): everything passed, 22 tests with PARDISO and 21 without it (one skipped).

| Check | Result |
|---|---|
| PA1 | one search per process, in the stand-in and with MKL |
| PA2 | refused on all paths with 108, 1 080 and 7 260 unknowns; the probe shows 2.6e-8, 3.8e-10 and 9.0e-10 there, and at most 3.1e-17 for the unspoiled matrices |
| PA3 | at most 2.2e-17 |
| PA4 | 0.4 % of a SuperLU factorisation, 1.4 % of one by PARDISO with one thread |

**Changed after run 1:** PA4 is checked against SuperLU, which has one thread. With more threads PARDISO gets faster and the share of the probe grows, so that check would have depended on the machine.
