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

## Result

First run (`docs/olcumler/fd_s01_ilk_kosu.txt`): 18 of 22 passed. Of the four failures one was a mistake of the test (a NumPy truth value compared by identity) and three were faults of the module, found by the checks that were meant for them:

* a free body declared positive definite was called "not definite" instead of "singular": what elimination leaves of a singular matrix has any sign, and the bound for a negative pivot, n ε, was too tight. It is 100 n ε now;
* five rounds of scaling are too few when the units of the unknowns differ by twelve decades (a largest entry of 0.29 remained); twelve rounds, which end early as a rule;
* the adapter for the iteration report did not name multigrid when it had a single level.

After the repairs 22 passed; one check was added (S02-6b); 23 passed, the same with the oldest supported versions after a second mistake of the test, which only SciPy 1.12 showed.

| ID | Measured | Verdict |
|---|---|---|
| S01-1 | elimination: backward error at most 1.6e-16 for all six matrices; iterations: at most 4.3e-9; error of x within the bound; adjoint and complex load too | met |
| S01-2 | zero for every class and method | met |
| S01-3 | "singular" (condition 7e17) without the motions; with them the pseudo-inverse to 1e-7 for elimination, conjugate gradients and MINRES; the load that is not balanced and the broken chains reported | met after the repair |
| S01-4 | twelve decades of units: error 1.6e-14 to 2.6e-13 | met after the repair |
| S01-5 | every wrong class, method and preconditioner refused or reported | met |
| S01-6 | 300 of 300 as the eigenvalues say; the matrix of L2c "not definite" | met after the test was repaired |
| S01-7 | the factor that is off by 1e-5 is repaired by corrections, the one off by 0.7 "inaccurate"; noise, five iterations and overflow are reported; x cannot be read | met |
| S01-8 | errors equal to those of the test; a stopped and a wrong solution are not ok | met |
| S01-9 | reports present, displacements of the two ways equal to 1e-10 | met after the repair |
| S02-1 | the smallest residual of the space to 1e-9, real and complex; SciPy's estimates to 1e-6 | met |
| S02-2 | flexible: 19 steps, true residual 6.2e-11. SciPy's GMRES with the same changing preconditioner says 2.0e-11, and its true residual is 0.24 | met |
| S02-3 | 5 iterations with one restart and with none; bytes as worked out by hand; the circle: "stagnated" after 10 steps, solved with 30 | met |
| S02-4 | as in the table | met |
| S02-5 | between 6.4e-15 and 1.3e-9 (pressure of the mixed form) | met |
| S02-6 | with the diagonal 22, 46, 93 iterations; with multigrid 1, 1, 1 | met, **but it says nothing about multigrid**: up to 64 cells it has a single level, and that is a direct solution |
| S02-6b | (written after the first run) 96, 192, 384 cells, at least two levels: 140, 281, 565 iterations with the diagonal, 11, 12, 14 with multigrid | met |

L2c stays an expected failure: it asks for an exception from `Factorization`, whose behaviour is part of the nonlinear path and was not changed. Whoever needs the refusal has the front.

Not covered: a preconditioner for complex or indefinite systems beyond incomplete factors and the block preconditioner of the mixed form; matrix-free elasticity (task S03); the nested dissection of large meshes keeps its own object, whose report is translated.
