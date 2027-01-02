# FD_C02: what has to hold for every element

Task C02 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_element_checks.py` and the three benchmarks `C02-*` were run.

## Need

The seven cells of the general mesh have been checked since SE1: shape functions, rules, rank, patch, mass, orders, and entry by entry against scikit-fem. Those checks are written for these cells, one test function for each property. The cells of the grid and the layered shell have other checks in other files, and a bar, a beam or an axisymmetric cell (task C03) would start again from nothing. The audit found no place where a new element is asked the same questions as the old ones.

## Method

`fem/element_checks.py`. An `ElementCase` says how a structure (C01) is made from points and cells and what is claimed of the element; `check_element` measures twelve things, listed in the module notes: symmetry, motions without energy cell by cell, no further motion without energy, states that have to be exact on a distorted patch, their energy, mass with centre and inertia, resultants of the loads, assembly against plain loops over cells built one at a time, other numberings of nodes and cells, a turned and moved patch, refusal of broken cells, orders on three meshes. Nothing in it knows what kind of element it is looking at.

`mesh_element(name, physics)` makes the cases of the seven cells in plane stress, plane strain, space and heat; the cases of the grid elements (with and without extra modes) and of the layered shell are in `tests/toporlogy/_element_cases.py`. A test goes through the catalogue of elements: one without a case or a written reason fails.

Three benchmarks after V02: `C02-patch` (E2), `C02-orders` (E2, manufactured), `C02-other-code` (E3, scikit-fem, now through `execution/independent_codes.py`, which takes any mesh with straight sides).

**Known before this commit.** For the seven cells: patch, rank, mass, orders and the comparison with scikit-fem passed in SE1, except that T4 (cells 4, 8, 16) and T10 (2, 4, 8) reached their orders one refinement later than registered; the meshes for tetrahedra here are therefore finer from the start. For the shell: the patch test of flat distorted meshes passed in SD1. New: the whole list for the grid elements and the shell; numbering, turning, loads and assembly as measured properties; the heat cells beyond a linear temperature; the pure bending on distorted quadratic cells; the general way to scikit-fem.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| C02-1 | every element of the catalogue and every cell of `fem/mesh/reference.py` | a case, or a reason | a list that forgets an element shows nothing |
| C02-2 | 24 cases, twelve checks: symmetry, motions, mass, loads, assembly, numbering, turning | 1e-12 | the plan's target for scaled symmetry; all are sums without cancellation of more than two digits |
| | exact states and their energy | 1e-10 | the plan's target for an affine patch |
| | further motions, broken cells | 0 | both are counts of things that must not happen |
| | order below the claimed one | 0.2 | as in SE1; the shape of the cells changes from mesh to mesh |
| C02-3 | one planted fault for each check: one entry changed by 1e-9, a stiffness to the ground of 1e-9, one point instead of four, the Jacobian of the centre everywhere, energy 1e-5 too large, mass heaped to the diagonal by rows, weight of a T6 at its corners, a patch that is 1e-9 stiffer than its cells, a cell that knows its first node, a direction of the room that does not turn, a good cell among the broken ones, an error that stops at 1 % | the check that is meant for it fails | a check that cannot fail shows nothing |
| C02-4 | orders of the nodes that mean the same cell: 3, 4, 12, 24 for triangle, square, tetrahedron, cube | the counts; volume equal to 1e-13 | the turns of these bodies |
| C02-5 | the three benchmarks | in their files | with the reason of each |
| C02-6 | a folded and a flattened cell of the shell, a brick in plane stress, a plane cell in space | refused | failing closed |

Falsified if an element needs a line of its own inside `check_element`, or if one of the old elements fails a check that is not a matter of rounding.

## Result

First run (`docs/olcumler/fd_c02_ilk_kosu.txt`): the three benchmarks passed as they were; of the 52 tests 7 failed. None of the failures was a fault of an element. Final run: 52 passed, 2 expected failures, the same with the oldest supported versions.

| Failed at first | Why | What was done |
|---|---|---|
| T3 in plane stress and plane strain, order | 4, 8 and 16 cells along a side are too few: 1.67 and 1.63 for the displacement (claimed 2), 0.84 and 0.82 for the energy (claimed 1) | **missed as registered**, kept as an expected failure; the case now uses 16, 24, 32 cells. The benchmark with 16 and 32 cells measured 1.93 and 0.97 in the first run |
| four grid elements, numbering and turning | the case handed the matrix of an upright square to cells that began at another corner. A grid cell knows its axes, so the case has to begin every cell at its lowest corner | case repaired; what is measured now is that the matrix is the same after a quarter turn |
| shell, constant transverse shear as an exact state | it is not in balance without moments spread over the plate, so no element can hold it without a load | a state can say that it needs a load; then only its energy is looked at |

| ID | Measured | Verdict |
|---|---|---|
| C02-1 | 15 elements in the catalogue: 11 with cases, 4 with a reason | met |
| C02-2 | 24 cases. Largest values: symmetry 9.2e-18, motions 1.9e-16, exact states 7.4e-16 (T10, pure bending included), energy 2.7e-15, mass 5.9e-16, loads 7.0e-16, assembly 0 (the same bits), numbering 1.8e-15, turning 1.2e-15; no hourglass, every broken cell refused | met |
| C02-3 | all twelve planted faults are found by the check that is meant for them | met |
| C02-4 | 3, 4, 12, 24 | met |
| C02-5 | patch at most 1.2e-15, energy 2.7e-15; orders for the displacement 1.87 to 3.08 (limits 1.8 and 2.8), for the energy 0.94 to 2.00; scikit-fem 12.0.2: displacements at most 7.6e-14 apart, matrices 6.5e-16 | met |
| C02-6 | refused | met |

The harness has no line that asks which element it is looking at. A new element needs a case of about thirty lines.

Not covered: curved cells (T10 with curved sides needs the higher rule, `test_mesh_assembly.py`), locking (`fem_genel.md` L1 to L3), curved shells, the mixed cells.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_element_checks.py::test_c02_2_t3_on_the_registered_meshes[plane stress]` | check corrected | `test_element_checks.py::test_c02_2_all_elements[mesh:T3 plane stress]` |
| `test_element_checks.py::test_c02_2_t3_on_the_registered_meshes[plane strain]` | check corrected | `test_element_checks.py::test_c02_2_all_elements[mesh:T3 plane strain]` |
<!-- /vv_kapanan -->
