# FD_M08 — cells of several materials, one contract for two solvers

Task M08 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** Periodic homogenization existed three times (regular grid, general mesh, Fourier preconditioner), each with its own result and one Poisson's ratio for all materials. Missing: phases that differ in everything, thermal expansion, a common result with its checks, and an answer to "how large must a cell be".

**Method.** `fem/rve.py`, module notes: `Cell`, `Phase`, `effective`, `Effective`, `size_sweep`; the solvers stay where they are and take a stiffness for every cell or voxel. The thermal expansion comes from the unit strains by reciprocity, without another problem.

**Sources.** Hill and Mandel, Levin's relation between thermal expansion and stiffness, the bounds of Hashin and Shtrikman and Dykhne's checkerboard are used from memory; the bounds are checked at their ends. Nothing new was read.

**Known before this commit.** One trial: 32 × 32 voxels with discs, both ways agree in five digits. The registered tests were not run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| RV1 | a uniform cell, all boundary conditions and both ways, plane and space: stiffness, expansion, conductivity | 1e-9 | exact |
| RV2 | layers of three phases with different Poisson's ratios in space: stiffness, expansion and conductivity against the closed form of a laminate | 1e-9 | the elements contain the solution |
| RV3 | three phases, contrast 200, 24 × 24 and 8 × 8 × 8 voxels: mesh against Fourier | 1e-7 | residual 1e-10, contrast |
| RV4 | in all cells of these tests: energy against mean stress, symmetry; order between Reuss and Voigt | 1e-6; 1e-6; true | the plan |
| RV5 | order of the boundary conditions: periodic less uniform traction, displacement less periodic, no eigenvalue below | -1e-9 | extremum principles |
| RV6 | two isotropic phases in any arrangement: expansion from the stiffness by Levin's relation | 1e-9 | exact, also for the discrete cell |
| RV7 | expansion from a heated cell that is held in the mean, another problem with another solver | 1e-9 | the definition |
| RV8 | checkerboard: conductivity √(k₁ k₂), contrast 4, extrapolated from divided meshes | 0.2 % | Dykhne; singular corners |
| RV9 | discs at random places, 24 to 96 voxels wide, 12 cells each: isotropic moduli between the bounds of Hashin and Shtrikman; scatter falls with the power -1 of the width | inside; -1 ± 0.4 | the plan; mean over an area |
| RV9 | gap between the two boundary conditions at the largest size over that at the smallest | 0.5 | a surface effect: 1/4 for four times the width |
| RV10 | bounds at shares 0 and 1, and for a coated sphere; refusals | 1e-12; as said | closed form |

**Falsifiers.** RV3 above 1e-4, RV6 above 1e-6.

**What the tests can show.** Linear effective properties of the discrete cell. Voxels have steps at round boundaries; that error is one of the mesh and is not in RV3.

**Not here.** Strength, damage and plastic flow of a cell; plane strain with temperature; cells whose phases slide.
