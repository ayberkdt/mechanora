# GA5 — smooth stresses, estimated error, refinement until it is small enough (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `fem/mesh/recovery.py`. Tests: `tests/toporlogy/test_mesh_recovery.py`.

## Need

A user who reads 184 MPa at a fillet does not know whether the mesh is responsible for the last digit or for the first. The library had an adaptive method for Poisson's equation on T3 only (`fem/mesh/adaptivity.py`), no smooth stresses on general meshes and no error estimate for elasticity.

## Method

Superconvergent patch recovery with patches that end at material borders and grow where they have too few points; the energy of the difference to the computed stress as error estimate; new sizes that give the fewest cells for the wanted error; remeshing with the size field of GA2; the error of a single number from a second solution; a note when the largest stress does not settle.

**Considered and not used:** residual estimators (constants unknown, too large by factors; the repository has them for Poisson); recovery of the displacement gradient (better in the interior, needs patches of order p + 1); local bisection of cells (keeps old thin cells and cannot coarsen; the mesher is fast enough); equilibrated fluxes, which would be bounds (much more code; worth it later).

**Limits:** an estimate, not a bound. Tetrahedra of one size can only be refined as a whole.

## Known before this commit

Thick cylinder with four elements at three sizes, printed while writing: estimate over true error 0.98 to 1.07. **Not run before this commit:** every test below; no adaptive run has been made, no solid has been tried.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| RE1 | recovery gives back a linear stress field at all nodes, boundary and material border included (quadratic cells, border with a jump of the stress along it) | 1e-9 | the polynomials hold it |
| RE2 | estimate over true energy error: thick cylinder T3, T6, Q4, Q9 on three sizes; thick sphere T4, T10 on two | plane 0.85 to 1.15; solid 0.75 to 1.25 | asymptotic exactness is known for the plane; tetrahedra are less regular |
| RE3 | order of the recovered stress against that of the computed one (L², thick cylinder) | at least 0.5 higher | superconvergence of the patch values |
| RE4 | L-shaped domain with its exact singular solution (exponent 0.5445): error against unknowns, refined everywhere and adaptively, T3 and T6 | everywhere 0.27 ± 0.05; adaptive at least 0.45 and 0.9 | half the exponent; best order p/2 |
| RE5 | wanted error 3 % and 1 %: the true error at the end | below 1.2 times the wanted one | effectivity |
| RE6 | hole in a wide plate with the exact tractions around it: stress at the hole 3.00 | 0.5 % at a wanted error of 0.5 % | Kirsch |
| RE7 | goal: mean displacement of the loaded face of the L: estimated against true error (fine mesh), T3 and T6 | within a factor 2, sign right | the estimate needs both solutions |
| RE8 | sharp inner corner: note that the stress grows, with the corner's place; the same part with a fillet: no note | — | — |
| RE9 | solid of one size: a lug with a bore refined as a whole reaches 8 % | — | the path for meshers without a size field |
| RE10 | refusals | — | — |
