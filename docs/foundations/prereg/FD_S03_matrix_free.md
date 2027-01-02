# S03: large parts without their matrix

Task S03 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP02_High_performance_Solvers.md`, gate G2. Base commit: the parent of this one.

## Need

The audit of 26 December 2026 for S03: multigrid for any mesh is there (GA6), products without a matrix only on regular grids, and memory was never compared. The plan asks for "Element batched gather/scatter, diagonal/near-nullspace basis, AMG coarse hierarchy", "Matrix-free linear elasticity + AMG adapter, sparse/reference equivalence", "Scaled operator error ≤1e-10 float64; QoI within solver tolerance; report peak memory and timings vs assembled".

What it means for a user today: a part with a million unknowns takes 6.3 GB (GA6), and one with two million does not fit in a machine with 8 GB. The matrix and its copies are most of that. Every quadratic cell of a part that is drawn and meshed by `analyse` goes this way.

## Method

- **Products** (`fem/mesh/matrix_free.py`, `CellProducts`): K x from the displacements of the cells, in blocks of 2048 cells. For a cell with straight edges ten numbers are kept (the inverse of its Jacobian and its volume, times a factor), for a curved one ten per point. Materials as a table with the number of every cell. T3, T6, T7, Q4, Q9, T4, T10, T11, H8, plane stress and strain, thickness.
- **Whole models** (`CellStiffness`): products plus the springs, reference points and bolts of an `ElasticModel`; an operator that `ModelSolution` uses for reactions and energy as it used the matrix.
- **The finest level of the multigrid cycle** (`CellLevel`), for cells with nodes on the edges: the condensed operator Tᵀ K T, where only cells beside an unknown that follows others (ties, oblique rollers, rigid faces, cyclic sides) keep a matrix; the blocks of the smoother and the next level Pᵀ K P, both summed up from the cells. From there on it is GA6 as it was (`SmoothedAggregation` takes such a level instead of a matrix).
- **In use at once:** `ElasticModel.solve` with `iterative`, or `auto` above the known sizes, goes this way for T6, T10, Q9, and for T7 and T11 without a reduced change of volume. All others (linear cells, bodies of revolution, rubber) keep their matrix. `info["matrix"]` says which. If the iteration does not converge, `auto` assembles the matrix and takes the direct solver as before.
- **Less to keep for large meshes:** above 200 000 cells a problem no longer stores the points of all cells and the places of the matrix from the start, only when somebody asks. The cells are checked at once as before.

What does not change: small problems (direct solver), and every number of them. Large ones change in the digits below the tolerance of the iteration (1e-10 in the estimated energy of the error).

## Known before this commit

The products were tried first as a script and the module was then run by hand on one block 2 : 1 : 1 (T10):

- products beside the matrix: 5e-15 to 1e-14 of the largest entry; loads the same;
- 28 611 unknowns: 17 iterations both ways, solutions 5e-12 apart; 212 355 unknowns: 17 beside 19, 1.3e-11. The levels below are not the same (414 instead of 900 unknowns): with a matrix, corners that are held keep coarse functions of their own because their rows hold stored zeros. That costs nothing worth mentioning and stays as it is;
- 212 355 unknowns: 0.16 GB on top of what the process has after the mesh and the model, with the matrix 1.14 GB; 6.7 to 7.6 s and 5.5 to 6.2 s, both beside a test suite that used the two cores. The stored numbers of the cells take 8 MB.

The older tests of GA6 with quadratic cells (ties, a cyclic sector, a bolt, reference points, flat cells, 209 000 unknowns of an uneven mesh) go through the new way from now on; none of them was run with it before this commit. Nothing of `test_matrix_free.py` was run.

## Checks

`tests/toporlogy/test_matrix_free.py`; all other tests of `test_multigrid.py` with their old limits.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| MF1 | Products with three random vectors on uneven meshes of nine kinds of cells, straight and curved, in one block and in blocks of 13 cells: one material, two with moduli 1 : 10⁶, these with a factor for each cell, a random positive definite matrix for each cell; against the assembled matrix | 1e-13 of max(‖K‖ ‖x‖) | the same sums in another order; the plan allows 1e-10 |
| MF2 | Symmetry; rigid motions and a turn on curved meshes | 1e-12; 1e-13 of the same size | rounding |
| MF3 | Eight models (parts that are tied, a rigid and an elastic reference point, a cyclic sector, a bolt, rollers on a slope and in a half pipe with three materials 1 : 2·10⁵, flat cells, a plane part with curved cells and prescribed values): the condensed products, the next level, the smoother and the reduced load against Tᵀ K T from the matrix | 1e-13, 1e-12, 1e-9, 1e-12 | rounding; the smoother inverts blocks with a condition of up to 1e4 |
| MF4 | A bar of 32 blocks of four materials, moduli 1 : 1, 1 : 10³, 1 : 10⁶, about 10 000 and 100 000 unknowns, two load cases: displacements, energy, balance beside the direct solver; iterations beside the matrix | 1e-7; 1e-9; 1e-7; at most one more | tolerance 1e-10 in energy; the plan's bar; the same cycle up to the held corners |
| MF5 | Memory on top of mesh and model in processes of their own, for 143 000 unknowns, and (slow) for a million with the time | at most a third; at most 1.5 times as long | matrix, condensed matrix and two copies in blocks are five times the matrix; the products took as long as those of the matrix |
| MF6 | Who goes without a matrix; the way back to the direct solver; combinations, reactions, stresses, buckling factors and `goal_error` after such a solution beside the direct one | as said; 1e-6 | users of the solution must not notice |
| MF7 | A mesh above the size where points are kept: nothing is stored until asked, the matrix is the same bit for bit, inverted cells are refused at once | none | only the time of the work changes |
| MF8 | An analysis file with `method: iterative` | same result to 1e-8; the way in `results.json` | the tolerance of the iteration, 1e-10 in energy |
| MF9 | A history still works | runs | it solves with its own tangent |
| MF10 | By hand: a block with more than three million unknowns on this machine (two cores, 8 GB) | runs through below 7 GB | the old way would need about 20 GB |

**Falsifiers.** A product that is off by more than 1e-10 anywhere (MF1, MF3). A case in which the new way needs more than 1.5 times the iterations of the old one. Memory above a half of the old way for a million unknowns: then the matrix was not what fills the memory.

## What the tests can show

MF1 to MF3 show that the operator is the one of the assembled matrix, by comparison with code that was checked before (C02, GA6). They cannot show an error that both share; the matrix itself was compared with scikit-fem, CalculiX and NGSolve earlier. Times are of one machine with two shared cores and one thread.

## Not here

Products for the tangent of a history, for rubber and for bodies of revolution. A graphics card: the plan leaves it open, and there is none here. Natural frequencies and buckling of large parts still assemble the matrix. The method of Kronbichler and Kormann (2012) is known from memory; the text was not read.

## Result

First run (`docs/olcumler/fd_s03_ilk_kosu.txt`): 16 passed, 23 failed.

- Seventeen were faults of the tests: a function called with an argument it does not have (MF1 and MF2 in the plane, twelve), a drawing with a corner of no angle, a number of buckling factors in the wrong place, a law that did not fit its model, the expectation that only the flat model needs larger blocks, and a peak of memory that began with that of the calling process.
- Five (MF3) showed that the smoother did not see the same neighbours as with a matrix: across a tie the matrix has entries that no cell has, and at a held node it has none. The neighbours now come from the condensed operator, and the blocks are the same.
- One is a missed limit, MF4.
- The slow comparison at a million unknowns ended with the way that uses the matrix being killed for want of memory. It is made at 540 675 unknowns now, with the same limits.

| ID | Measured | Verdict |
|---|---|---|
| MF1 | at most 8.0e-15 | met |
| MF2 | 9e-16; 6e-17 | met |
| MF3 | products 3.0e-14, next level 1.7e-14, smoother 1.5e-13 at most (oblique rollers, flat cells); the same blocks everywhere | met after a repair |
| MF4 | displacements at most 1.0e-10 and energies 6.7e-11 for moduli 1 : 10³, 5.9e-12 without contrast; the same number of iterations as with the matrix (15, 23, 26, 24). For 1 : 10⁶ displacements 8.8e-9, energy **1.4e-8** (limit 1e-9) | missed as registered for 1 : 10⁶, strict expected failure. Beside a solution refined with residuals in long numbers the direct solver is off by 3.0e-9 and this one by 5.8e-9: the limit lies below the rounding of both |
| MF5 | on top of mesh and model: 143 811 unknowns 0.08 GB beside 0.71 GB, 2.6 beside 3.6 s; 540 675 unknowns 0.32 GB beside 2.83 GB, 10.6 beside 15.8 s | met |
| MF6 to MF9 | as said | met |
| MF10 | 3 149 280 unknowns: 17 iterations, 87 s, 3.23 GB for the whole process | met |

**Time and memory** (one thread, two shared cores, 8 GB; block 2 : 1 : 1 of T10; the whole process with Python and torch, which need 0.6 GB):

| Unknowns | Iterations | Seconds | Largest memory |
|---|---|---|---|
| 540 675 | 18 | 10.6 | 1.07 GB |
| 989 175 | 18 | 23.9 | 1.44 GB (GA6: 6.3 GB) |
| 3 149 280 | 17 | 87 | 3.23 GB |

A product takes about 400 ns for a cell. An analysis from a file did not get smaller by this alone, because the smooth stresses and the estimated error asked for the points of all cells at once. They work in pieces now: the lug of the examples in fine cells (321 657 unknowns, two load cases and their combination) takes 39 s and 1.55 GB instead of 59 s and 2.73 GB, and with 1 161 825 unknowns 159 s and 2.18 GB.

**Found on the way.** Whether a tetrahedron is curved was decided by comparing a length with a volume (`kernels.is_curved`). In a part drawn in metres, or in cells smaller than one unit, rounding was enough to make every T10 cell curved: 18 points for each cell instead of 4, with the same result to rounding and four times the work and memory. It compares lengths now. The fourteen older examples have the same 1742 numbers as before.

**State.** The acceptance of the plan is met. Products without a matrix exist for linear elasticity on the processor; nothing was tried on a graphics card.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_matrix_free.py::test_mf4_a_bar_of_blocks[5-1000000.0]` | check corrected | `test_matrix_free.py::test_mf4_a_contrast_of_a_million` |
<!-- /vv_kapanan -->
