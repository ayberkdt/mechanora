# SC6 — a bracket laid out for an overload (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; use of SC1 to SC5 in one problem (section 9 of the implementation program asks for complete examples). Code:
`examples/foundations/overload_bracket.py`; two small repairs in the library, below. Tests: `tests/toporlogy/test_overload_bracket.py`, `test_gcmma.py`, `test_mesh_responses.py`, `test_history_adjoint.py`.

## Problem

An L-shaped bracket of 100 mm, plane strain, quadratic triangles, 6061-T6 with the handbook card of the repository (minimum values; hardening assumed). One load of 500 N per millimetre of thickness, then released. Two layouts with 35 % of the
volume: least elastic compliance, and, starting from it, least displacement at the full load with plastic flow. Until this week the second could not be asked on such a mesh: the history solver had no gradient, and the elastic-plastic adjoint of the
library exists on the regular grid only.

**Known before this commit:** pilots on a mesh with 20 cells per side and a slightly different load introduction (scripts kept outside the repository). Displacement 2.78 → 1.95 mm, permanent sag 1.01 → 0.09 mm. A formulation with least volume under a limit on the sag
failed: the sag is zero until something yields, so it gives no warning, and the optimiser stepped to designs that had collapsed. Nothing is known about the finer mesh, the cut-out parts, the other hardening values or buckling.

## Repairs found by the pilots

- The p-norm of a field that is zero everywhere had the derivative nan. It is 0 now, and a response whose derivative is not finite is refused.
- GCMMA evaluates candidates. If the load history of one has no solution, the candidate is refused and counted (`unsolved_candidates`) instead of ending the study. MMA evaluates none and still ends with the error.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| OB1 | 30 cells per side (1 152 triangles), design with grey cells: displacement at full load and permanent sag of the overload layout over those of the elastic one | 0.9; 0.5 | the pilots gave 0.70 and 0.09; the margin is for another mesh and load introduction |
| OB2 | both cut out at density 0.5, solid, on half the cell size and with twice the load steps | 0.95; 0.7 | an advantage that lives from grey cells, from the coarse mesh or from the step size would not survive this. The volumes may differ by 3 %, because the cut moves the border |
| OB3 | at a fifth of the load, where nothing yields, the elastic layout is at least as stiff | 1.001 | it was optimised for that and the other one started from it. If it failed, the elastic design would not have converged and the comparison would be unfair |
| OB4 | with 0.5 and 2.5 times the assumed hardening the overload layout still gives way less | order | the range that the card gives for its assumption |
| OB5 | first linear buckling factor of both cut-out parts | at least 2 | buckling in the plane is not in the elastic-plastic model; a factor close to 1 would make the comparison void. The factor is that of the perfect elastic part, not a collapse load |
| OB6 | gradient of the objective at the final design of the coarse mesh | 1e-5 | exact gradient against differences through filter, projection and 5 load steps; points next to a switch cost a digit |
| OB7 | candidates without a solution: a planted border for GCMMA alone and in a study | exact | the optimiser has to stay on the side that can be computed |

## Not claimed

That either layout is the best one; that the numbers hold for a real bracket (two dimensions, one load, handbook minimum values, no fatigue, no manufacturing limits).

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sc6_kosu.txt`, at `0c572bb`): the checks of OB7 and the repairs passed; the two quick tests of the bracket failed on a wrong attribute name in the example. After that correction everything passed, the full comparison at its
first run. It takes 71 s on one core. (In the pilot, 60 designs of 5 load steps with their gradients took 32 s on the mesh with 20 cells per side.)

| | Elastic layout | Overload layout | Ratio | Registered |
|---|---|---|---|---|
| OB1 design mesh: displacement at full load | 2.145 mm | 1.802 mm | 0.84 | at most 0.9 |
| OB1 permanent sag | 0.386 mm | 0.028 mm | 0.07 | at most 0.5 |
| OB2 cut out, half the cell size, twice the steps: displacement | 1.816 mm | 1.681 mm | 0.93 | at most 0.95 |
| OB2 permanent sag | 0.185 mm | 0.041 mm | 0.22 | at most 0.7 |
| OB2 volume | 0.353 | 0.357 | 1.01 | at most 1.03 |
| OB3 at a fifth of the load | 0.3518 mm | 0.3548 mm | 1.009 | elastic at most 1.001 of the other |
| OB4 half the hardening | 2.355 mm | 1.803 mm | 0.77 | below 1 |
| OB4 2.5 times the hardening | 1.988 mm | 1.801 mm | 0.91 | below 1 |
| OB5 linear buckling factor, cut out | 3.95 | 4.17 | | at least 2 |

OB6: 1.9e-9. The registered numbers are those of the table of checks, where their reasons are.

**How to read it.** On the solid parts, computed anew, the overload layout moves 7 % less at the full load and keeps 22 % of the permanent sag, with 1 % more material. Most of the advantage seen on the design mesh (16 % and 93 %) belongs to the grey
cells and the coarse mesh. For loads below yielding it is 0.9 % worse. The left upright, thin in the elastic layout, yields over its upper quarter there; the other layout has moved material into it.

**What this does not show:** see "Not claimed". The strains in the cut-out parts reach 2 % at the notches of the stepped border; they depend on the mesh and were not used in any check.
