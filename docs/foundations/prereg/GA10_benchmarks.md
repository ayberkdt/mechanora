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

| ID | Check | Limit against the target | Limit against the reference |
|---|---|---|---|
| BM1 | LE1: stress in y at (2, 0) = 92.7 MPa, refined until 0.5 % | 0.5 % | NGSolve 92.6582: 0.3 % |
| BM2 | LE10: stress in y at (2, 0, 0.6) = −5.38 MPa | 3 % | NGSolve −5.384 and −5.377 for order 4 and 5: 3 % |
| BM3 | LE11: stress in z at (1, 0, 0) = −105 MPa | 1.5 % | NGSolve, axisymmetric: −105.669: 1 % |
| BM4 | T4: temperature at (0.6, 0.2) = 18.25 | 0.2 % | series 18.2538: 0.1 % |
| BM5 | FV32: six frequencies | 0.15 % | NGSolve, order 10: 0.15 %, all from above |
| BM6 | the references of NGSolve can be repeated | — | 1e-5; LE10 1e-3 |
| BM7 | conduction on the same irregular T10 mesh in CalculiX, with a flux and with convection | — | 2e-6 (its output has seven digits); 2e-3 with convection |
| BM8 | frequencies on that mesh in CalculiX | — | 2e-3; 2e-6 with its rule for the mass |

BM7, BM8: CalculiX integrates film terms with three points per face and the mass of ten-node tetrahedra with four points (found while writing: with four points for the mass the frequencies agree, with an exact one they do not).
