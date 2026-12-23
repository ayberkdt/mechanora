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
