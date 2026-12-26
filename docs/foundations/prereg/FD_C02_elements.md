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
| | further motions, broken cells | 0 | counts |
| | order below the claimed one | 0.2 | as in SE1; the shape of the cells changes from mesh to mesh |
| C02-3 | one planted fault for each check: one entry changed by 1e-9, a stiffness to the ground of 1e-9, one point instead of four, the Jacobian of the centre everywhere, energy 1e-5 too large, mass heaped to the diagonal by rows, weight of a T6 at its corners, a patch that is 1e-9 stiffer than its cells, a cell that knows its first node, a direction of the room that does not turn, a good cell among the broken ones, an error that stops at 1 % | the check that is meant for it fails | a check that cannot fail shows nothing |
| C02-4 | orders of the nodes that mean the same cell: 3, 4, 12, 24 for triangle, square, tetrahedron, cube | the counts; volume equal to 1e-13 | the turns of these bodies |
| C02-5 | the three benchmarks | in their files | with the reason of each |
| C02-6 | a folded and a flattened cell of the shell, a brick in plane stress, a plane cell in space | refused | failing closed |

Falsified if an element needs a line of its own inside `check_element`, or if one of the old elements fails a check that is not a matter of rounding.
