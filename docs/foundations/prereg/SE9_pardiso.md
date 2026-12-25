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

**PA5 failed at its first run** (`docs/olcumler/se9_tam_takim_1.txt`, at `fcdfdf9`): 6 failed, 5 664 passed, 75 skipped, 128 xfailed, 2 xpassed in 1 298 s. Three of the six failed in this environment before the program as well (checked at `d35af2e`).

| Failure | Older | Cause | What was done |
|---|---|---|---|
| D5a, Prony series with times far beyond the test | yes | `nnls` of SciPy 1.14.1 goes round for ever on nearly dependent columns, whatever its number of iterations. **A user of that version cannot fit such a series.** | `core/least_squares.py`: an active-set method takes over when `nnls` gives up; used in the three places that called `nnls` |
| L2c, unexpected pass | yes | pypardiso calls [[0, 1], [1, 0], …] singular, because the second row of the upper triangle is empty; with SuperLU the same matrix is solved | a zero on the diagonal means "not positive definite", so SuperLU with pivoting solves it here too. The registered failure of L2c (no refusal) is the same everywhere now |
| worst load case ≤ its smooth maximum | yes | the two sides are the same number and differ by 4e-16 | the test allows 1e-14 of the value |
| snapshot of resolved examples | no | SC7 added an example | snapshot written |
| OB6, gradient of the bracket | no | in this environment the design has a point that starts to yield between 3e-6 and 1e-5 of the design along the direction; the test tried steps down to 1e-5 only. At 3e-6 and below the difference agrees to about 1e-8 | steps down to 1e-7; the limit of 1e-5 is unchanged |
| state of the claims | no | they were due for a new confirmed run | see SB6 |

Looking into OB6 showed something worse: in a third variant of the same run the design loop ended, because the release of the load did not converge within 60 iterations. That is treated in SE10.

**PA5, second run** (`docs/olcumler/se9_tam_takim_2.txt`, at `064636a`, after the repairs): **no failure**; 5 699 passed, 75 skipped, 131 xfailed, 2 xpassed in 1 207 s.

**The same suite with the oldest supported versions** (`docs/olcumler/se9_tam_takim_3.txt`, at `2eca217`; Python 3.11, NumPy 1.26.4, SciPy 1.12.0, torch 2.2.2, with NEML and YKN installed): 5 754 passed, 1 failed, 18 skipped, 131 xfailed, 3 xpassed in 1 242 s. The failure is older than the program (checked at `d35af2e`), and it was the reference of the test that failed,
not the library: `scipy.linalg.expm` of SciPy 1.12 overflows for 2 × 2 matrices with entries of 1e4, where newer versions do not. The reference uses a 3 × 3 matrix now and passes in all three environments. An earlier run with these versions showed that the example of SC7 settled by chance only; that is repaired there.

**Added after that run:**

| ID | Check | Limit | Reason for the limit | Result |
|---|---|---|---|---|
| PA6 | conditions of the optimum for 60 problems with nearly dependent columns, with `nnls` and with the active-set method alone; six awkward cases | 1e-12 | rounding of a QR factorisation times the length of the data | 1.8e-15 in three environments. A first version used `lsq_linear` of SciPy and missed the limit by seven orders |
| PA7 | a zero on the diagonal is not given to PARDISO | exact | pypardiso would name the wrong reason | passed |
