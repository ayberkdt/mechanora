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

## Result

First run (`docs/olcumler/fd_v03_ilk_kosu.txt`): 5 of 19 tests failed. Final run: 30 tests, all passed but for the two that are kept as missed.

| Failed at first | Why | What was done |
|---|---|---|
| OP3, rigid face | **my error in the adapter**: the columns of the elimination were taken for numbers of unknowns, so the equations of a rigid face went over wrong. The comparison found it (99 % difference) | repaired |
| OP2, plane stress | the difference did not fall with the mesh: 0.16, 0.21, 0.24 %. CalculiX's cells for plane stress are solids that feel the thickness of the part (0.02 % with a tenth of it) | **missed as registered**, kept. The command hands plane stress over as plane strain with the equivalent constants, which its cells solve exactly as ours |
| OP5, T4 | 3 % instead of 1e-5: CalculiX integrates the mass of this cell with one point | **missed as registered**, kept. With its number of points for the mass all six cells give its frequencies within 5e-7 |
| OP6, OP7 | keys in the file of the test; the folder was not made if the program was missing | repaired |

Then the command was tried on the twelve examples of the repository, which was not registered. Five of them were called DIFFERS: a curved T10 has four points there and up to 18 here, and a mean over points had been compared with one over other points. The first repair, a limit of twice the error of the mesh for them, was dropped: with 36 % for LE10 it would have let almost anything pass. Now our model is solved a second time with CalculiX's points and compared digit by digit, and what our points change is told (at most 0.2 %, in the `flange`).

| ID | Measured | Verdict |
|---|---|---|
| OP1 | nine pairs of cell and plane, five loads: at most 4.3e-7 | met |
| OP2 | bodies of revolution: 1.2e-3, 3.0e-4, 1.5e-4 | met; plane stress **missed** |
| OP3 | at most 4.5e-7, with 21 constants as well | met |
| OP4 | ten of ten are DIFFERS, eight of eight causes named | met |
| OP5 | T10 2.2e-4 | met; T4 **missed** |
| OP6, OP7, OP8 | the same digests twice; five reasons for NOT VERIFIED | met |
| examples | ten files with loads or frequencies (curved cells, ties, rollers, a temperature field from our own conduction): at most 3.5e-7 in displacement, force and stress of every node and cell; LE11 as a body of revolution 1.5e-4 in displacement (its cells are wedges). `nafems_t4` has only heat: NOT VERIFIED | |

**What this is worth.** Stiffness, assembly, solution, stresses, weight, rotation and even pressures are now checked against another team's code for any user's part, to all printed digits. Forces on faces, equations of ties and rigid faces, temperatures of the nodes and the constants for plane stress are ours and only handed over.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_crosscheck.py::test_op2_cells_that_are_not_the_same[stress]` | finding | `test_crosscheck.py::test_op2_the_thickness_is_what_its_plane_stress_feels` |
| `test_crosscheck.py::test_op5_frequencies[T4-1e-05]` | finding | `test_crosscheck.py::test_op5_the_mass_is_the_only_difference[T3-1]`, `[T4-1]`, `[T6-3]`, `[T10-4]`, `[Q4-4]`, `[H8-8]` |
<!-- /vv_kapanan -->
