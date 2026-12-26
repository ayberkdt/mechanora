# GA6 — large models: multigrid for any mesh, assembly by nodes (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `solvers/amg.py`, `fem/mesh/iterative.py`, `ElasticModel.solve/modes` in `fem/mesh/model.py`, `fem/mesh/assembly.py`. Tests: `tests/toporlogy/test_multigrid.py`.

## Need

The multigrid solver of the library works on regular grids. A part on a general mesh went to a direct solver: 209 000 unknowns of T10 took 22 s and 4.9 GB, 400 000 do not fit in 8 GB. A part that is meshed finely enough for its stresses has as many.

## Method

Conjugate gradients with smoothed aggregation: aggregates from an independent set of distance two, rigid motions as coarse functions, one damped Jacobi step, Chebyshev polynomials as smoother. Quadratic cells get the linear cells of the same mesh as their first coarse level. For flat cells the smoother takes the nodes through the thickness together, and nodes are gathered along the short side first; where neighbours are left out for that, the prolongation is repaired so that it still holds the rigid motions. Natural frequencies: SciPy's LOBPCG with the same cycle. The pattern of a matrix is stored by nodes instead of unknowns; large meshes are assembled in pieces.

**Considered and not used:** PyAMG (a new dependency; its setup is compiled and would be faster); a cycle in single precision (measured: 17 % faster, half the digits in the residual of long thin parts); Gauss–Seidel or incomplete factors (cannot be written with array operations); only aggregates for quadratic cells (measured: 27 iterations instead of 17 on a block).

**Limits:** thin walls with one layer of cells and nearly incompressible material need many more iterations. `auto` then goes to the direct solver.

## Known before this commit

Iterations seen while writing (block 2 : 1 : 1, one end held, the other pulled down): 13 to 18 between 4 000 and 980 000 unknowns; slender beam 16 to 19; plate of two layers 47 to 53; one thin layer of T10 97; cells 1 : 20 flat 17 (H8), 39 (T10), before the measures for flat cells 234 and 287; ν = 0.45, 0.49, 0.499: 29, 63, 196; stiffness 1 : 10⁶: 17. Displacements against the direct solver 1e-11. 980 000 unknowns: 34 s in all, 6.3 GB. New and old assembly gave the same bits on seven elements. Frequencies against the direct way 2e-11 on four models. **Not run before this commit:** every test below; ties, cyclic parts, bolts, springs and several load cases with the new solver.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| MG1 | the cycle is symmetric (x·Cy = y·Cx) and positive; every level holds the rigid motions: ‖P B_c − B‖ in the rows that are free, also with flat cells | 1e-10; 1e-9 | needed by the method |
| MG2 | same displacements as the direct solver: T3, T6, Q4, Q9, T4, T10, H8, two load cases (one with a prescribed displacement) | 1e-8 of the largest | rtol 1e-10 in energy |
| MG3 | iterations with the size: T10 and H8 blocks of three sizes | at most 25 and at most 4 more from the smallest to the largest | independence of the size |
| MG4 | connections: tied parts with meshes that do not fit, a rigid and a soft reference point, a sector with cyclic symmetry, a tightened bolt, springs: same as direct; iterations | 1e-7; at most 60 | iteration to 1e-10 times the condition of small models; 60 is a choice ° |
| MG5 | flat cells 1 : 20 (H8 and T10), plate of two layers | at most 60 iterations | the measures for flat cells |
| MG6 | patch test on 180 000 unknowns, irregular T10 mesh: displacement prescribed on the whole surface, linear field | 1e-8 | a check at a size where no direct solver is asked |
| MG7 | natural frequencies: held and free body, against the direct way; shapes orthogonal | 1e-7; 1e-8 | iteration: eigenvalues have the square of the error of the shapes ° |
| MG8 | assembly: against a plain sum of triplets, all elements, scalar and rectangular blocks | 1e-14 relative | rounding: the order of the sums differs ° |
| MG9 | refusals: indefinite matrix, too few iterations, wrong sizes; `auto` goes back to the direct solver and says so | — | — |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

## Result

First run: 19 of 32 passed; log `docs/olcumler/ga6_ilk_kosu.txt`. Last run: all of 32; log `docs/olcumler/ga6_son_kosu.txt`. The same with NumPy 1.26 and SciPy 1.12.

Eleven of the thirteen failures were mistakes in the test file (cells turned over by too large random shifts, a wrong argument, a check that solved for the coarse motions where they are not defined, a system so small that it had one level only). The other two:

- **MG5, missed as registered:** a thin plate of T10 cells 1 : 20 needs 61 iterations, registered were 60. The test keeps 70.
- **MG1:** the coarse functions were orthonormal to 1.4e-10 only, because they come from squares. A second pass gives 1e-15.

**A defect found on the way:** the check for free motions asked for a full square matrix with as many rows as there are held unknowns. A support with 25 000 nodes needed 45 GB. It now needs nothing worth mentioning.

**Measured** (one thread, two cores and 8 GB in all; T10 block 2 : 1 : 1, held at one end):

| Unknowns | Levels | Iterations | Solution | Largest memory |
|---|---|---|---|---|
| 209 088 | 3 | 17 | 4 s; direct 22 s | 2.5 GB; direct 4.9 GB |
| 403 440 | 4 | 18 | 12 s | 3.0 GB |
| 980 100 | 4 | 18 | 34 s | 6.3 GB |

Assembly by nodes: the pattern of a T10 mesh of 408 000 unknowns takes 2 s instead of 17 s; bits unchanged. These times are single runs on a shared machine.

**Not covered:** a thin wall of one layer of T10 cells (1 : 5) took 97 iterations, 400 were not enough before the smoothing by columns; nearly incompressible material 63 (ν = 0.49) and 196 (0.499). `auto` starts at 100 000 unknowns in space and 600 000 in the plane; the second number was not measured but set with a margin (at 58 000 the direct solver is still faster).
