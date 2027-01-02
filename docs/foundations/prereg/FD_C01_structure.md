# FD_C01: one description of a linear structure for grids, meshes, shells and dynamics

Task C01 of [the foundation plan](../../foundation_plan/README.md); the decision is [ADR-002](../../foundation_plan/adr/ADR-002_common_structure.md). Written on 26 December 2026, before `tests/toporlogy/test_structure.py` was run for the first time.

## Need

A design on a voxel grid, a part on a mesh, a layered shell and the dynamics of any of them describe the same thing, K u = f with conditions, in four ways. Everything that is to work for all of them (reactions, balance, coupled parts, frequency response, and now beams) has to be written four times, and no result can be traced to the model that it came from.

## Method

`fem/structure.py`. `Unknowns` says what a group of unknowns is: quantity, components, dimension, places, first number and step. `LinearStructure` is a protocol of seven answers that `ElasticModel` nearly gave already: `unknowns()`, `stiffness()`, `mass()`, `loads()`, `reduce(cases)` (u = T z + u₀ from C u = d), `kind` of the matrix, `fingerprint()`. `GridStructure` and `ShellStructure` are adapters without numerics of their own: element matrices, fixed unknowns, oblique axes and springs come from the physics objects as they are. `static_solution(s)` solves any structure: conditions are eliminated, motions without energy are refused by name, and the forces of the conditions are K u − f. `structural_model(s)` hands a structure to the dynamics; conditions that are no selection of unknowns are refused there until task D01.

`check_structure(s)` is for structures what `check_law` is for material laws: it measures what has to hold for any of them.

| Check | What is measured |
|---|---|
| numbers | every unknown belongs to exactly one group; K, M and the loads have that size and are finite |
| symmetric | largest \|K − Kᵀ\| over the largest \|K\| |
| rigid motions | K R over ‖K‖ ‖R‖ for the unit motions R of the whole (not for a structure on springs) |
| positive | Cholesky of the reduced K, smallest over largest pivot |
| mass | the same mass in every direction, no coupling between them, M symmetric |
| conditions | C (T z + u₀) − d for a random z |
| balance | loads and forces of the conditions together: force and moment about the origin |
| repeatable | the fingerprint of two calls |

`core/digest.py`: SHA-256 over numbers as little-endian 64-bit values, shapes, names and nested tables, so that the same model has the same digest on every platform and with every NumPy. Whole numbers and floats of the same value are the same; −0 is 0; a number that is not a number is refused, and so is a function, which has no content that could be compared.

**Known before this commit.** The conformance checks of the material laws (SB1) are the model for this module. No number below was computed before.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| C01-1 | an L-bracket on a grid (`GridStructure`) and on the mesh made of the same cells (`ElasticModel`): K, M, loads and displacements of two load cases | 1e-12 of the largest entry | the same integrals in another order: rounding of about 1e2 additions, times the condition of the solution for the last one |
| C01-2 | the bracket on a finer mesh of triangles, set up with the same calls as on the grid: tip displacement against the grid solution | 5 % | cells of a twentieth of the leg miss a few percent of the energy next to a sharp corner; the two solutions bound the same value from the same side |
| C01-3 | `check_structure` on: grid 2-D, grid 3-D, grid with an oblique roller and springs, mesh, mesh with a tie, a reference point and a point mass, bolt with preload, layered shell | no failed check | each is a structure that its own slice has verified |
| C01-4 | planted faults: one entry of K changed; an element matrix that resists a rotation; a mass that differs between directions; an unknown without a group; a condition that the elimination does not fulfil; loads with a NaN | the check that is meant for it fails | a check that cannot fail shows nothing |
| C01-5 | digest: equal for a model that is built twice; different after a change of one node by one unit in the last place, of a load by 1e-12 of itself, of Young's modulus, the thickness, a support, the name of a case; the digest of one fixed table of numbers | equal, different, and the written value | one unit in the last place is the smallest change there is; the written value ties the platforms and versions together |
| C01-6 | forces of the conditions by `static_solution` against `ElasticModel.reaction`, energy against `ElasticModel.energy` | 1e-10 | the same quantities through another elimination |
| C01-7 | dynamics through `structural_model(s)` against the ways that exist: grid against `Modal`, mesh against `ElasticModel.modes`, shell against `LaminatedShell.modes`, six frequencies each | 1e-9 | the tolerance of the iterations is 1e-10 |
| C01-8 | refused with a message that says why: a body that can still move, a tie given to the dynamics, moduli of the wrong length, a matrix kind that does not exist | the exception and its words | failing closed is part of the contract |
| C01-9 | nothing that existed changes: the snapshot of the public interface only gains names, and `test_mesh_model.py`, `test_modal_analysis.py`, `test_multigrid.py` pass as they are | no name lost | the plan: no migration in this task |

Falsified if one of the structures of C01-3 needs a special case inside `check_structure`, or if the adapters cannot be written without copying numerics.

## Result

First run (`docs/olcumler/fd_c01_ilk_kosu.txt`): 12 of 24 failed. Ten failures were mistakes of the tests themselves: arguments of a cylinder in the wrong order, a mesh with tags for cells that were taken away, and planted faults put behind `__getattr__`, which a protocol does not look at since Python 3.12. One was a fault of the module, one a limit that was wrong. Final run: `docs/olcumler/fd_c01_son_kosu.txt`, 24 passed, 1 expected failure, the same with the oldest supported versions.

| ID | Measured | Verdict |
|---|---|---|
| C01-1 | K, M and loads: equal to 1e-12 (largest difference 0 to 1e-17). Displacements: 1.7e-11, with the oldest versions 2.2e-11 | matrices met; **displacements missed as registered**, kept as an expected failure |
| C01-1b | (written after the first run) the solution of one way in the system of the other: backward error 2.0e-16 and 3.7e-16, limit 1e-14 | met |
| C01-2 | tip −0.16563 on the grid, −0.16626 on 1.5 mm triangles: 0.38 % | met |
| C01-3 | seven structures, no failed check; the largest values are rigid motions 1.7e-16, balance 2.4e-12, conditions 1.9e-16. For the grid on springs, rigid motions and balance do not apply | met |
| C01-4 | all eight planted faults (six were registered) are found by the check meant for them; a change of one entry by 1e-6 is measured as 1.0e-6 | met |
| C01-5 | five changes of the grid model and three of the mesh model give other digests, also one unit in the last place; the digest of a table of numbers is the one of bytes that the test writes out by hand | met |
| C01-6 | forces, moments and energies equal to 1e-10 for the tied, the bolted and the plain model | met |
| C01-7 | six frequencies each, grid, mesh and shell: equal to 1e-9 | met |
| C01-8 | every refusal with its words | met |
| C01-9 | the public interface gains `core.digest`, `fem.structure` and `symmetric_pivots`; `ElasticModel` gains `unknowns`, `reduce`, `fingerprint`, `kind`, `grounded`; the tests of model, modes, multigrid, analysis files and solver diagnostics pass | met |

**Why C01-1 was missed.** The limit was given for the matrices and copied to the solution, although the reason beside it says that the solution carries the condition of the system. Two assemblies that differ in the last digit give solutions that differ by that times the condition number, here about 1e5. The check that says what was meant is the backward error.

**Repaired in the module:** a mass matrix that is stored but zero counted as a mass.

**One calculation less.** The resultant of nodal forces was written twice, for the reactions of a model and now for any structure; `ModelSolution` uses the new one.

Not covered: the dynamics refuses ties, reference points and oblique supports of a structure until task D01; nonlinear equilibrium keeps the contract of `solvers/newton.py`; a grid design and a mesh are two discretisations, so their digests differ although the part is the same.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_structure.py::test_c01_1_displacements_as_registered` | check corrected | `test_structure.py::test_c01_1_grid_and_mesh_are_the_same_structure` |
<!-- /vv_kapanan -->
