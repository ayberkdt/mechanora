# GA10 — NAFEMS benchmarks and other codes (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Files: `examples/analysis/nafems_*.yaml`, `tests/toporlogy/test_fe_benchmarks.py`, `tests/toporlogy/_ngsolve_benchmarks.py`.

## Need

The elements and boundary conditions were checked against exact solutions and, on the same mesh, against CalculiX. The whole path from a file to a stress had no check that others use as well.

## Method

Five public benchmarks of NAFEMS as analysis files, so that they are examples, too: LE1 (elliptic membrane), LE10 (thick plate), LE11 (hot solid of cylinder, cone and sphere), FV32 (tapered membrane, frequencies), T4 (plate with convection). Geometry, material, loads and targets come from the verification pages of other programs (Abaqus, COMSOL, FeenoX, SimScale, CASTEM; looked up on 2026-12-26); **the NAFEMS document itself was not available**. The geometry of FV32 (10 m long, 5 m and 1 m wide) is from memory; six frequencies that agree with the targets confirm it.

The targets have two to four digits. NGSolve, another code, with cells of order 5 to 10 gives more; its calculations are part of the test directory and run where the package is installed.

**Not checked here:** buckling, plasticity, contact, dynamics in time.

## Known before this commit

The files were run while they were written, and the values are known: LE1 92.61, LE10 −5.48, LE11 −106.1, T4 18.256, FV32 44.618 … 391.41. The limits below are therefore no predictions but what I find acceptable for a mesh of this size; they were set from the targets. NGSolve was run before as well. **Not run before this commit:** the test file; the comparison with CalculiX was tried once with another load.

## Checks

| ID | Check | Limit against the target | Limit against the reference | Reason for the limits |
|---|---|---|---|---|
| BM1 | LE1: stress in y at (2, 0) = 92.7 MPa, refined until 0.5 % | 0.5 % | NGSolve 92.6582: 0.3 % | target of three digits; the wanted error of the file ° |
| BM2 | LE10: stress in y at (2, 0, 0.6) = −5.38 MPa | 3 % | NGSolve −5.384 and −5.377 for order 4 and 5: 3 % | slow convergence at the line support, seen before the commit ° |
| BM3 | LE11: stress in z at (1, 0, 0) = −105 MPa | 1.5 % | NGSolve, axisymmetric: −105.669: 1 % | the target is 0.6 % from the converged value ° |
| BM4 | T4: temperature at (0.6, 0.2) = 18.25 | 0.2 % | series 18.2538: 0.1 % | target of four digits ° |
| BM5 | FV32: six frequencies | 0.15 % | NGSolve, order 10: 0.15 %, all from above | T6 of this size, error of the order 4 ° |
| BM6 | the references of NGSolve can be repeated | — | 1e-5; LE10 1e-3 | repeating the same calculation; LE10 changes with the order ° |
| BM7 | conduction on the same irregular T10 mesh in CalculiX, with a flux and with convection | — | 2e-6 (its output has seven digits); 2e-3 with convection | seven digits in its files; three points per face ° |
| BM8 | frequencies on that mesh in CalculiX | — | 2e-3; 2e-6 with its rule for the mass | its rule for the mass has four points ° |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

BM7, BM8: CalculiX integrates film terms with three points per face and the mass of ten-node tetrahedra with four points (found while writing: with four points for the mass the frequencies agree, with an exact one they do not).

## Result

First run: 7 of 12; the other five could not read a file because the test environment had no PyYAML; log `docs/olcumler/ga10_ilk_kosu.txt`. Second and last run, nothing changed but the environment: all of 12; log `docs/olcumler/ga10_son_kosu.txt`.

| Benchmark | Target | NGSolve or series | Here | Mesh | Against the reference |
|---|---|---|---|---|---|
| LE1, stress | 92.7 MPa | 92.658 | 92.61 | 475 T6 (refined) | −0.05 % |
| LE10, stress | −5.38 MPa | −5.384 / −5.377 | −5.48 | 5 382 T10 | 1.8 % |
| LE11, stress | −105 MPa | −105.669 | −106.1 | 2 376 T10 | 0.4 % |
| T4, temperature | 18.25 | 18.2538 | 18.256 | 540 T6 | 0.01 % |
| FV32, frequency 1 | 44.623 Hz | 44.617 | 44.618 | 233 T6 | 0.001 % |
| FV32, frequency 5 | 379.90 Hz | 379.717 | 380.07 | 233 T6 | 0.09 % |

On the same irregular mesh CalculiX gives the same temperatures to 2.5e-7 of the largest one, which is the precision of its output; with convection the difference is 9e-4 for the reason given above. The frequencies agree to 1e-6 with its rule for the mass.

**LE11: the target itself is 0.6 % away from the converged value.** The temperature r + z has a kink in the plane of symmetry z = 0, where the stress is read; with cells of 0.05 there NGSolve still gives −105.57, with 1e-5 it stays at −105.669. Published values of other programs lie between −93 and −105.

**LE10** converges slowly here (−5.55, −5.51, −5.44 on three meshes up to 71 000 unknowns): the plate stands on a line, under which a solid gives way without limit when the mesh is refined. The estimated energy error therefore stays at 18 % on every mesh, while the stress at D, far from the line, converges.
