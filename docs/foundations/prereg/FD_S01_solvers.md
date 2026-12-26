# FD_S01: one front for linear systems

Tasks S01 and S02 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_linear_system.py` was run for the first time.

## Need

Five solvers of the library answer with five kinds of report (`SolveReport`, `FactorReport`, `KrylovResult`, `SaddleResult`, `IterationReport`). None says for all of them whether the answer may be used. Complex matrices, a zero load, a body that can move and a known null space are handled in some of them, each in its own way; the class of the matrix is chosen by whoever calls. The path for positive definite systems solves an indefinite one without a word (L2c, an expected failure since November). There is no method for a preconditioner that changes from step to step.

## Method

`solvers/linear_system.py`. `LinearSolver(A, kind)` checks what is declared (`spd`, `symmetric_indefinite`, `complex_symmetric`, `general`), refuses methods that do not fit the class, and gives a `LinearSolution` whose `x` can be read only if the system was solved; otherwise reading it raises `NotSolved` with the reason. A solution counts when its backward error, worked out from x on the system as it was given, is below the tolerance: 1e-10 for elimination, 1e-8 for iterations, the targets of the plan.

* Elimination: rows and columns scaled by powers of two; for `spd` without exchanging rows, so that the signs of the pivots prove or refute definiteness; an estimate of the condition of the scaled matrix. Beyond 1/(10 ε) the matrix is reported as singular whatever the residual says.
* `cg`: the block conjugate gradients of GA6, which notice negative curvature. `minres`: SciPy's, with a check that the preconditioner is positive definite. `fgmres`: flexible GMRES, written here, real and complex, with restarts, a bound for its memory and a report of standstill.
* A known null space: the load has to be orthogonal to it, the elimination goes through the bordered matrix, the answer is orthogonal to it.
* `common_report` turns the five older reports into the common one and works out the errors again.

In use from the start: `static_solution` (C01) solves through the front; `ElasticModel.solve` keeps its solvers and hands out the common report; an analysis writes the status and the backward error into its results.

What does not change: the numbers of existing solvers. `Factorization(A, "spd")` still solves an indefinite matrix (nonlinear steps past a limit point rely on it for small systems, and for large ones it says so in its report); the new front refuses.

**Known before this commit.** Conjugate gradients with multigrid, MINRES with block preconditioners and the direct solvers passed their own checks earlier (GA6, L6, SE2). No number of this module was seen before; one gap (the steps of a cycle were thrown away when it broke down) was found by reading it again.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| S01-1 | six matrices from problems of the library (plane elasticity; a periodic cell at a wave vector, Hermitian; a nearly incompressible block in mixed form; a plate between two natural frequencies; the same with damping; a metal whose flow is not associated), every method that fits, three right-hand sides with a known solution; adjoint; complex load on a real matrix | backward error 1e-10 and 1e-8; error of x below 20 times condition times backward error; adjoint 1e-9 | targets of the plan; the bound is the one of first order with room for the norm |
| S01-2 | loads that are zero, alone and beside others | answer zero, no iteration, status "zero load" | nothing asked, nothing to go wrong |
| S01-3 | a free plate with a balanced load without and with its three motions given, a load that is not balanced, wrong motions; a chain that is broken, or held together by 1e-17 | "singular" three times; 1e-7 against the pseudo-inverse; "incompatible load"; refused; "singular" | the pseudo-inverse of a matrix with condition 1e4 is good to about 1e-11; two orders per method are left |
| S01-4 | all numbers times 1e-12 and 1e12; every unknown in units that differ by up to twelve decades | 1e-9; 1e-8 | scaling by powers of two costs nothing; what is left is the condition of the unscaled problem |
| S01-5 | wrong classes for matrices and operators; an indefinite matrix called positive definite, for elimination and iteration; methods that do not fit; preconditioners that are not definite; NaN; twenty cases | refused, or reported as "not definite" | the plan: an invalid method stops |
| S01-6 | 300 random symmetric and Hermitian matrices with six decades of eigenvalues, half of them with negative ones; the matrix of L2c; [[0, 1], [1, 0]] | the same answer as the eigenvalues in every case | the signs of the pivots are those of the eigenvalues |
| S01-7 | factors that are wrong by 1e-5 and by 0.7; products that are wrong by 1e-5; five iterations; a preconditioner that overflows | corrected; "inaccurate"; "max_iterations"; "not_finite"; x cannot be read | the plan: no false success |
| S01-8 | the five older reports; one that stopped early, one of a wrong solution | errors equal to those worked out in the test to 1e-12; not ok | the same formula |
| S01-9 | the report of the common structure, of the part model, direct and iterative | present and ok; displacements of the two ways 1e-10 apart | two factorisations of the same matrix |
| S02-1 | flexible GMRES against the smallest residual of the space spanned by b, Ab, … (dense least squares), real and complex, and against SciPy's GMRES | 1e-9; 1e-6 | it is defined by this minimum; SciPy reports an estimate |
| S02-2 | a preconditioner that is itself 3, 8, 13 or 18 steps of an iteration, here and in SciPy's GMRES with the same number of steps | here 1e-10; there more than 100 times worse | the plain method assumes one matrix for all steps |
| S02-3 | restart after 4 and 60 steps; memory for 20; the shift of a circle, which gains nothing before its last step; a singular matrix | restarts, bytes and standstill are in the report | the plan: restart budget, reuse and memory controls |
| S02-4 | which method `auto` takes for each class, for matrices, operators and large systems | the table in the code | a choice, not a measurement |
| S02-5 | tip displacement, mean temperature, pressure, amplitude, displacement of the flowing block, from iterations with the tolerance 1e-10 against elimination | 1e-6 | the plan's target for a quantity of interest |
| S02-6 | conjugate gradients on 16, 32, 64 cells along a side, with the diagonal and with multigrid | the first grows by more than 2.5, the second by less than 1.6 | the condition grows like the square of the cells along a side, the iterations like its root: 4 in theory |

Falsified if a status "converged" is found for an x that does not solve the system, or if a class of matrix needs its own report.
