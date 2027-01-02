# SE2 — direct solution on general meshes: nested dissection, Cholesky, L D Lᵀ, L U (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP17-T5 of
`docs/advanced_mechanics_materials_research/`. Production code: `solvers/ordering.py` (`mesh_dissection`, `OrderedPattern`,
`MeshOrder`), `solvers/supernodal.py` (`SupernodalLDL`, `SupernodalLU`, shared analysis), `solvers/diagnostics.py`
(`FactorReport`), `fem/mesh/linear.py` (`Factorization(order=, unknowns=, min_size=)`). Used by `HistoryProblem`, `ElasticProblem`,
`HeatProblem`, `PhaseFieldProblem`, `CohesiveProblem`, the bordered systems of `delamination.py`, `MeshElasticity` and
`MeshCompliance`. Tests: `tests/toporlogy/test_mesh_factorization.py`.

**What was run before this commit.** Not the tests below. Three small elastic systems and shifted or disturbed copies of them
were solved to debug the code, and the time and memory of the factorisation were measured on H8, Q4 and T10 meshes up to
105 840 unknowns. Three numbers were chosen from those timings: `ORDER_MIN` = 2 000 unknowns, `RUN_ENTRIES` = 128 and strips of one
eighth. The thresholds below do not come from those runs.

## Why

`HistoryProblem` factorised every tangent with SuperLU in the order COLAMD finds. On the bar of prototype P20 with 38 475 unknowns
this took 265 s of 431 s (measured again on 24 Dec 2026 before this change); the rest was the element product of SE1.

## Method

1. **Order.** The graph is that of the matrix, collapsed to nodes, so every coupling counts (interface elements, tied nodes). A set
   of nodes is cut between two coordinate values that divide it most evenly, along each axis at least half as long as the
   longest; the separator is the set of nodes on one side that are coupled with the other side; the cheapest of the
   candidates is taken, size times (1 + imbalance). Leaves have at most 64 nodes (George 1973; the cut by coordinates is a
   derivation of this repository).
2. **Method by matrix.** Symmetric values (largest |A − Aᵀ| ≤ 1e-12 of the largest entry): Cholesky. Not positive definite: L D Lᵀ with
   Bunch–Kaufman pivots inside the blocks, which gives the number of negative eigenvalues (Sylvester's law). Values that are not
   symmetric: L U with row exchanges inside the blocks. Nothing is symmetrised.
3. **Check.** Every solution must reach a normwise backward error of 1e-13, after at most two corrections. Otherwise, and when a
   pivot block is singular, SuperLU with full row pivoting takes over. The reason of each step down is in `FactorReport.reason`.
4. **Cache.** Order and symbolic analysis are kept while the unknowns, the row pointers and the column indices are the same,
   compared entry by entry. The points belong to the `MeshOrder` and are copied.

Systems below 2 000 unknowns keep their solver and their bits; so do `"spd"` systems where PARDISO is loaded.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| FA1 | every node once; removing the last part splits the mesh; largest piece | graph components; seven element types, an L-shape, a cut mesh with doubled nodes, random points (Delaunay) | exact; ≤ 0.65 n |
| FA2 | entries of one triangle of the factor against half of L + U of SuperLU (COLAMD) from 2 500 unknowns: H8, T10, T4, Delaunay | SuperLU | not more |
| FA3 | Cholesky: elastic K of H8, T10, Q9, T4 | SuperLU with full pivoting | relative difference ≤ 1e-10; backward error ≤ 1e-13 |
| FA4 | L D Lᵀ: K − σI with 1, 3 and 10 negative eigenvalues | dense eigenvalues; dense solution | count exact; ≤ 1e-8 |
| FA5 | L U: tangent of a Drucker–Prager body that is not associated; solution and transposed solution; negative control: the symmetrised matrix | dense solution | ≤ 1e-9; control > 1e-4 |
| FA6 | step down: a singular pivot block in a regular matrix; a pivot block of size 1e-18; a pattern that is not symmetric | dense solution | ≤ 1e-12; method and reason reported |
| FA6 | a body without supports; a zero matrix; `"spd"` declared for values that are not symmetric | — | error or pivot ratio ≤ 1e-12; error; error |
| FA7 | cache: new values, other free unknowns of the same number, other connectivity with the same size and the same number of entries, points changed by the caller | — | one analysis more for each changed system, none for new values; right solutions |
| FA8 | two factorisations of one pattern alive at the same time | each its own matrix | backward error ≤ 1e-13 for both |
| FA9 | bordered system [[K, Cᵀ], [C, 0]] with m multipliers | SuperLU; inertia theorem: m negative eigenvalues | ≤ 1e-9; count exact |
| FA10 | report: entries, fill, `condition_lower` ≤ κ₂; 1-norm estimate | dense condition numbers | bound holds; estimate within a factor 3 below, never above by more than 1e-6 relative |
| FA11 | 56 × 14 × 14 H8 bar (slow test): factorisation against SuperLU COLAMD in the same process | — | recorded run ≥ 8 times; the test asks for 4 |
| FA12 | `HistoryProblem` with `solver="dissection"` against `"own"`: J2, finite J2, Drucker–Prager not associated, H8 and T10, two steps | — | displacement ≤ 1e-10; methods cholesky, cholesky, lu |
| FA13 | the same for `ElasticProblem` (two load cases, reactions), `HeatProblem`, `PhaseFieldProblem.step`, `CohesiveProblem.step`, `separation_control` | — | ≤ 1e-9 |
| FA14 | `SupernodalCholesky` on the regular grid after the change (lower triangles only, runs) | SuperLU | existing checks H3a–H3h unchanged |

FA2 is a hypothesis: on the unstructured mesh a cut by coordinates may well lose against COLAMD.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_mesh_factorization.py -q -s -p no:randomly -p no:cacheprovider`;
log `docs/olcumler/se2_ilk_kosu.txt`.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/se2_ilk_kosu.txt`, at `4f2953c`): 32 passed, 5 failed.

- **FA2 failed for H8 and T4** (hypothesis): at 3 528 unknowns one triangle of the dissection stores 1.48 and 1.67 times half of L + U of
  COLAMD. The dense leaf blocks of 64 nodes hold many zeros, and minimum degree is good on small bars. It holds for T10
  (0.72) and, against the expectation, for the random tetrahedra (0.86). At 37 800 H8 unknowns the ratio is 0.62 (added to FA11, post
  hoc), and systems below 2 000 unknowns keep SuperLU anyway. Strict expected failures.
- **FA4 failed for H8 with one negative eigenvalue: a flaw of the check.** The bar has a square section, so its two lowest eigenvalues
  (bending about y and z) coincide, and the shift between them makes the matrix singular (pivot ratio 1e-14, which the report
  shows). The check stays as a strict expected failure; FA4b (post hoc) shifts into the widest gaps.
- **FA7 failed in the test**, not in the library: one of the two exchanged nodes was held, so the reduced matrices had
  different numbers of entries. Two free nodes are exchanged now.
- **FA12 failed for T10: the Newton loop**, not the solver. With both solvers the step is rejected, even at 0.05 % strain, a quarter of the
  yield strain. This is finding P04 on a second element; slice SE3. Strict expected failure until then.

**Run 2** (`se2_ikinci_kosu.txt`): 40 passed (with the four of the ledger), 4 expected failures.

| ID | Measured |
|---|---|
| FA1 | separators of 21 to 252 nodes; largest piece 0.50 n |
| FA3 | difference to SuperLU ≤ 5.4e-13, backward error ≤ 2.9e-16 |
| FA4, FA4b | eigenvalue counts exact for 3 and 10 (H8), 1, 3 and 10 (T10) and ten more shifts; solutions ≤ 4.5e-12 |
| FA5 | asymmetry 5.9e-2; solution 5.0e-14, transposed 2.7e-14; the symmetrised matrix gives an answer 3.1 times off |
| FA6 | singular block → SuperLU; block of size 1e-18 → one correction; body without supports → pivot ratio 1.7e-16 |
| FA8 | 6.3e-17 and 3.4e-17 |
| FA9 | 7 negative eigenvalues for 7 multipliers; 1.2e-15 |
| FA10 | lower bound 17 of κ₂; 1-norm estimate within the band |
| FA11 | 37 800 unknowns, one thread: SuperLU 13.3 s, dissection 0.67 s (20 times); order and analysis once, 0.34 s |
| FA12 | ≤ 1.7e-14; methods cholesky, cholesky, lu |
| FA13 | ≤ 1.2e-14; DCB load 4.1e-11 (Newton tolerance 1e-9) |

**Existing tests** that touch solvers or meshes (136 files, not slow): 2 925 passed, 83 expected failures, 5 rounding-level ones that pass
outside the reference environment, no failure.

**Further numbers from the choice of the parameters** (one thread, 105 840 unknowns): 3.7 s per factorisation. Forming only the lower
triangles and adding update matrices run by run brought this down from 6.0 s; the grid physics with `method="cholesky"` uses
the same code. Factor 0.82 GB, largest working set 0.92 GB.

**Limits.** Row exchanges stay inside a block, so an indefinite or unsymmetric matrix can need the step down to SuperLU, which then costs
what it cost before. Fronts are held in memory; nothing is written to disk. PARDISO was not loaded on this machine: that an
`"spd"` system stays with it is code reading, NOT VERIFIED.

## Found later: an entry that cancels on one side

30 December 2026, with NumPy 1.26 and SciPy 1.12: `modes_under` of a small assembly stopped with "the matrix is declared 'symmetric_indefinite' but the largest |A - A^T| is inf of the largest entry". The reduction Tᵀ K T of SciPy does not store an entry that cancels to zero exactly, and at three places the mirror had kept 1.8e-12, which is 1.6e-19 of the largest entry. So the pattern was not symmetric although the matrix is. Newer versions sum in another order and did not show it on this model; nothing prevents them from it on another one. A place of which only one side is stored counts as a zero on the other now, and the difference of the two is judged by the limit that is there for all entries. FA6b in the tests: 1e-19 of the largest entry on one side is taken, 1e-3 is refused, by both kinds of declared symmetry. Matrices whose pattern is symmetric take the same way as before, bit by bit.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_mesh_factorization.py::test_fa2_fill_against_superlu[H8]` | finding | `test_mesh_factorization.py::test_fa2b_fill_falls_with_the_size_and_the_leaves_pay_for_speed[H8]` |
| `test_mesh_factorization.py::test_fa2_fill_against_superlu[T4]` | finding | `test_mesh_factorization.py::test_fa2b_fill_falls_with_the_size_and_the_leaves_pay_for_speed[T4]` |
| `test_mesh_factorization.py::test_fa4_symmetric_indefinite[H8-1]` | check corrected | `test_mesh_factorization.py::test_fa4b_post_hoc_shifts_inside_gaps` |
<!-- /vv_kapanan -->
