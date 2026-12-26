# FD_V03: the same part in another program

Task V03 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_crosscheck.py` was run.

## Need

Comparisons with CalculiX, NGSolve, scikit-fem, pyfe3d and NEML exist, but inside the tests of this library, each with its own input file written by hand. A user could not ask for one for his own part, no digest of an input or an answer was kept, and nothing would have told whether a difference comes from a unit, a support or a cell. The plan asks for one runner with a report, for wrong units and supports to be found, and for NOT VERIFIED when the other program is missing.

## Method

`execution/calculix.py` writes a load case of an `ElasticModel` as an input file for CalculiX, starts the program and reads its tables. `execution/crosscheck.py` compares and names the likely cause of a difference. `python -m toporlogy crosscheck FILE` does it for every load case and the natural frequencies of an analysis file and keeps input files, answers and digests.

The other program does its own stiffness, mass, assembly, solution and stresses, and its own integrals of an even pressure, of weight and of rotation. Supports, rigid faces and ties go over as equations, other loads as forces at the nodes; the report lists them as "handed over in finished form", because an error in them would not be found. To know what was asked for, `ElasticModel` now keeps its supports and loads as they were given (`acts`).

**Known before this commit.** A script compared 45 pairs of cell and load on one mesh before the limits were written. That is where `same_cells` comes from: T3, T6 and Q4 in plane strain, T4, T10 and H8 agree in everything within 5e-7 (the printed digits) for pressure, weight, forces and temperature, with these exceptions: rotation with T4 and T10, temperature with Q4 and H8. Plane stress and bodies of revolution differ by 1e-4 to 8e-2 on a mesh of 8 × 4 cells, because CalculiX makes thin solids of them. The reasons in the code are its documentation where it says so and otherwise my reading of the pattern. While the adapter was written it was also found that CalculiX reads 20 characters of a number: a mesh written by `write_mesh` with a coordinate such as 1.2345678901234567e-05 was refused by it. Numbers are shortened now.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| OP1 | the six cells with the same equations, on uneven meshes with two materials: displacements and forces of all nodes, mean stress of all cells, for pressure, weight, a force with a moment, temperature, rotation where it is the same | 1e-5 | seven printed digits; seen before: 5e-7 |
| OP2 | plane stress (T6) and body of revolution (T6) on three meshes: within twice the estimated error | as `crosscheck` sets it | both programs have an error of the size of ours |
| | the difference of the displacement from the first to the third mesh | at least 6 times smaller | two halvings; the energy error of T6 falls four times with each, and corners may take some of it |
| OP3 | equations: a rigid face with a load on its point, a tie of meshes that do not fit, an oblique support, a given motion | 1e-5 | same matrices, same equations |
| | a solid with a matrix of elasticity of its own (21 constants) and expansion that depends on the direction | 1e-5 | the order of the constants is the only risk |
| OP4 | ten errors put into the input file: E in another unit, load in another unit, load reversed, a support missing, one component of a support missing, a support too many, half the thickness, wrong Poisson ratio, density left out, a side without pressure | all DIFFERS; for eight of them the cause in words names the right thing | what the plan asks; Poisson's ratio and a missing side have no pattern of their own |
| OP5 | natural frequencies: T4 | 1e-5 | the same mass matrix is expected, not known |
| | T10 | 5e-3 | seen in BM8 of this library: 2e-3 |
| OP6 | a file through the command: exit codes, folder, digests of input files and answers; the same file twice | the same digests of all input files | writing has no chance in it |
| OP7 | program missing, springs, bolt, Q9, program stops with an error | NOT VERIFIED with the reason, exit code 1 | failing closed |
| OP8 | meshes with coordinates that need 23 characters, read by CalculiX | displacements 1e-5 | found while writing |

Falsified if the same cells differ by more than the printed digits, or if one of the errors of OP4 is called AGREES.

## Not here

Contact, bolts, springs, heat conduction and nonlinear laws in the other program (its heat conduction is compared in BM7); a second program behind the same command; Abaqus (no licence).
