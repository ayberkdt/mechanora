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
