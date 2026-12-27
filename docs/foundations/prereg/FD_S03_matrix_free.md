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
| MF8 | An analysis file with `method: iterative` | same result to 1e-8; the way in `results.json` | — |
| MF9 | A history still works | runs | it solves with its own tangent |
| MF10 | By hand: a block with more than three million unknowns on this machine (two cores, 8 GB) | runs through below 7 GB | the old way would need about 20 GB |

**Falsifiers.** A product that is off by more than 1e-10 anywhere (MF1, MF3). A case in which the new way needs more than 1.5 times the iterations of the old one. Memory above a half of the old way for a million unknowns: then the matrix was not what fills the memory.

## What the tests can show

MF1 to MF3 show that the operator is the one of the assembled matrix, by comparison with code that was checked before (C02, GA6). They cannot show an error that both share; the matrix itself was compared with scikit-fem, CalculiX and NGSolve earlier. Times are of one machine with two shared cores and one thread.

## Not here

Products for the tangent of a history, for rubber and for bodies of revolution. A graphics card: the plan leaves it open, and there is none here. Natural frequencies and buckling of large parts still assemble the matrix. The method of Kronbichler and Kormann (2012) is known from memory; the text was not read.
