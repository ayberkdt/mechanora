# SE5 — memory of the direct solution and of the history solver (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; section 0.1 ("memory-efficient assembly", "Bellek artışı
ölçülmeli") and 0.4 (250 000 DOF) of the implementation program. Production code: `solvers/supernodal.py`, `fem/mesh/history.py`.
Tests: `tests/toporlogy/test_factor_memory.py`.

## Why

The first try of AC4 (SE4) ended in the memory limit: the bar with 256 368 DOF was stopped by the operating system at more than 5.8 GB, although
the factor should take about 2.2 GB. Measured at 107 163 DOF: the arrays that were alive came to 1.3 GB, the process held 2.8 GB. Three causes:

1. The factor was made of thousands of separate blocks. They alternate with the update matrices, which are freed, and the holes between them do
   not go back to the operating system.
2. The strain matrices B of all points were stored: 281 MB at 107 163 DOF, half of it zeros.
3. The element matrices stayed alive while the assembled tangent was factorised.

## Method

- The factor lies in one array. Pivot blocks and the rows below them are filled, factorised and solved in place. A second factorisation with
  the same object writes over the first; if it fails there is no factor left, instead of the old one.
- Index maps in 32-bit integers where the numbers allow it, without the entries that said "not here".
- B is built cell block by cell block. Explored before this commit, outside the library: 0.29 s instead of 0.25 s per evaluation of 32 000 cells,
  the same bits.
- The element matrices are given up when the tangent has been assembled.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| MM1 | all blocks of the factor are views of one array of the predicted size (Cholesky, LDLᵀ, LU); a second factorisation uses the same memory | `peak_entries` | exact |
| MM2 | solutions of the Cholesky, H8 and T10 | the previous implementation, written in the test | ≤ 1e-12 relative |
| MM3 | second factorisation with other values against a new object: Cholesky, LDLᵀ, LU | — | bit for bit |
| MM4 | a factorisation that fails leaves no factor behind | — | `RuntimeError` from `solve` |
| MM5 | strains, forces and element tangents without a stored B: H8, T10, Q4, Q9 | B stored, whole arrays | bit for bit |
| MM6 | element matrices are released by `solve`; no array of the size of B in the problem | — | exact |

All tests of SE1 to SE4 have to pass unchanged.

## Acceptance (one recorded run each)

| ID | Question | Expected before the run |
|---|---|---|
| MA1 | peak memory at 38 475 and 107 163 DOF; before: 1 392 and 3 153 MB, of which about 550 MB are the libraries | 107 163: below 2.6 GB |
| MA2 | time at 107 163 DOF; before: 64.8 s | not more than 5 % longer |
| MA3 | 256 368 DOF in 8 GB (AC4 of SE4) | the steps are accepted |

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_factor_memory.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/se5_ilk_kosu.txt`.

## Second part (registered 2026-12-24, before its first run)

After the first part 107 163 DOF still took 3 005 MB (before: 3 153), and the bar of MA3 was stopped again. The limit of this machine turned
out to be 6 GB for the session, not 8 GB. A look at the process showed what was left: building the sparsity pattern sorts all element entries
in 64-bit integers (1.2 GB at the peak, 0.3 GB of it never given back), and the global tangent and the point tangents stay
alive while the factor is made.

- **Pattern:** built from the summed coordinate format and a look-up per row, in 32-bit integers, piece by piece; assembly adds the entries
  in the same order as `bincount`, piece by piece. Explored outside the library on H8 and T10: the same structure and the same bits, 0.9 s
  instead of 1.5 s and 325 MB instead of 1 182 MB at the peak (32 000 H8 cells).
- **History solver:** point tangents are released once they are in the element matrices, the global tangent once its block on
  the free DOFs has been cut out.

| ID | Check | Reference | Threshold |
|---|---|---|---|
| MM7 | structure and assembled values: H8, T10, Q9, T3 with random element matrices; rectangular blocks; an empty mesh part | the previous construction and `bincount`, written in the test | identical arrays, bit for bit |
| MM8 | point tangents and the global tangent are released before the factor is made | — | exact (weak references) |

| ID | Question | Expected before the run |
|---|---|---|
| MA1b | peak memory at 107 163 DOF | below 2.4 GB |
| MA3b | 256 368 DOF within 6 GB | the steps are accepted |

## Third part (registered 2026-12-24, before its first run)

With the second part 107 163 DOF took 2 678 MB, not the 2.4 GB expected. After a factorisation the process still held 760 MB that belonged to
nothing: update matrices grow towards the root of the elimination tree, and a gap left by a child is too short for its parent.
The update matrices now share one array. The analysis knows when each of them is made and used up, and gives it the first gap that is long
enough. Simulated outside the library: 186 MB at 107 163 DOF (pending at the same time: 172), 793 MB at 256 368 (612).

| ID | Check | Reference | Threshold |
|---|---|---|---|
| MM9 | places: two update matrices that are alive at the same time never share an entry; none reaches past the array; H8, T10, and an order that is not a postorder | pairwise comparison | exact |
| MM10 | Cholesky, LDLᵀ and LU for the order that is not a postorder | SuperLU | ≤ 1e-10 |

MA1b and MA3b stay as they are.

## Result (2026-12-24)

Log of all runs: `docs/olcumler/se5_ilk_kosu.txt`.

- **Run 1** (`f0bb8b1`): 9 passed, 2 failed, both in a helper of the test: a difference of two sparse matrices drops entries that become zero, so the pattern
  was another one. Run 2: 11 passed.
- **Run 3** (second part, `1c66b18`): 18 passed.
- **Run 4** (third part, `91aac22`): 23 passed, 1 failed: the H8 bar of the checks had three blocks and two update matrices, too few for MM9 to say
  anything. The bar was enlarged for all checks (14 update matrices). Run 5: 24 passed.
- After run 4 one more copy went: the norm of the matrix was taken from a copy of it that lived as long as the factorisation.
- 64 test files that use the general mesh or the direct solvers: 1 309 passed, 0 failed.

| ID | Measured |
|---|---|
| MM1, MM3 | one array; same bits with new and used object; backward error after the second factorisation ≤ 9.7e-16 |
| MM2 | 5.9e-14 (H8, 1 296 unknowns), 1.4e-13 (T10) |
| MM4 to MM6, MM8 | as registered |
| MM7 | identical arrays in six cases, in one piece and in many |
| MM9 | no overlap; an order whose children are not the newest was among the cases |
| MM10 | ≤ 1.5e-14 |

| ID | Answer |
|---|---|
| MA1, MA1b | 38 475 DOF: 1 193 MB (before 1 392). 107 163 DOF: 2 201 MB in one run, 2 481 in another (before 3 153). The target of 2.4 GB was met once |
| MA2 | not decided by the clock: the same code differed by 27 % between two runs. Factorisations per second are the same within that noise |
| MA3, MA3b | **yes:** 256 368 DOF, 13 factorisations of 18.5 s, 280 s, 6 060 MB; all steps accepted |

The first estimate of the limit (8 GB) was wrong: the session has 6 GB, and the calling process holds 560 MB of it. The largest bar therefore ran as
`python -m toporlogy.execution.bench '{"n": 27, …}'`, without the command line around it.

