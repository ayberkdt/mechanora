# FD_C06 — a mesh for one number, linear and quadratic cells in one mesh, meshes of histories

Task C06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2). Base commit `15457d6`. Limits below were written before the first run of the tests.

**Need.** [GA5](GA5_error_and_adaptivity.md) refines for the energy or for the largest stress of a linear calculation, and `goal_error` estimates the error of a number that only Python can ask for. Open: the goal from the analysis file, forces of supports and mean stresses as goals, cells of a higher order where they are needed, and any refinement for a history: until now the file refused it ("for linear calculations only"), although a plastic zone needs fine cells more than most.

**Method.**

* *Goals* (`fem/mesh/goals.py`): mean displacement of a face, motion of a reference point, mean stress of a region, force of a support, as weights of the unknowns. The second solution of a support's force is the shape of the part when that support moves by one: with `a(e, z) = 0` for the exact z and errors e that vanish at the supports, R − R_h = −a(e, e*) (derived here). File: `solve: {error: 0.01, goal: {displacement: y, where: tip}}`.
* *Linear and quadratic cells* (`fem/mesh/degrees.py`): in a T6 or T10 mesh the node between two corners moves with their mean where only linear cells touch it. All straight cells begin linear; those with the largest estimated errors become quadratic (Dörfler) until the error is reached. A pilot for meshers that take one size for the whole body.
* *Histories* (`fem/mesh/adapt_history.py`): error of a state η² = ∫ (σ* − σ_h):(ε* − ε_h) dV with smooth stresses and smooth strains, against the largest ∫ σ:ε dV so far. From the start (`refine_history`, and `solve.error` in a file) or on the way (`adapt_history`, with the transfer of [FD_M05](FD_M05_large_plasticity_and_transfer.md)).

**Sources.** Becker and Rannacher 2001 (*Acta Numerica* 10, 1; abstract read) for the second solution; Zienkiewicz and Zhu 1992 for the smooth fields (as in GA5); Dörfler 1996 (not read) for the choice of cells. The estimate with strains is written down here; similar products are in the literature on adaptivity in plasticity, which was not read.

**Known before this commit.** An L-bracket (not used below): estimate over true error 0.74 to 0.95 for T3 and 0.92 to 1.05 for T6, for a displacement, two motions of a point, two forces of supports, a mean shear stress; refined for each goal, 0.1 % was reached with about 400 cells. A thick cylinder: estimated over true error of mixed cells 0.93 to 0.97. A plate with a bore (4 024 T10): 6.44 % error with 16 257 instead of 6.18 % with 20 847 unknowns, but seven solutions instead of one. A plate with a hole beyond yield: estimate over true error 0.78 to 1.07, with the stress alone 0.44 to 0.70 at full load; on the way 37 and 64 % of the work of refining from the start. None of the tests below had been run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| GQ1 | goals against the same numbers read off the solution in another way (mean over the face with another rule, integral of the stresses, reaction), with a temperature, plane stress, strain, around an axis, in space | 1e-10; stresses 1e-9 of the largest | the same linear functions |
| GQ2 | a C with a hole and sharp corners, warm: estimate over true error of seven goals, two meshes, T3 and T6, truth from about 20 000 T6 | T3 0.6 to 1.4; T6 0.7 to 1.3 | the trial above; corners make the smooth stresses worse |
| GQ3 | refined for the goal to 0.1 %: true error; against meshes that are alike everywhere with the same number of unknowns | 0.15 %; at most half of it | the estimate is within 30 %; the corner costs an even mesh its order |
| GQ4 | from a file: value, rounds, page, terminal; ten wrong goals named with their place | as said | — |
| GQ5 | a goal that is zero | refused | there is no relative error of nothing |
| PD1 | all cells linear: the displacements, energy and number of unknowns of the T3 or T4 mesh with the same corners | 1e-9 | the same space of functions |
| PD2 | constant strain in any mixture; energy under a load grows with the quadratic cells | 1e-12 of the size; strictly | spaces within each other |
| PD3 | thick cylinder: estimated over true error of the mixtures that reach 3, 1 and 0.4 % | 0.8 to 1.2 | as for one order in GA5 |
| PD4 | a lug from the mesher of one size: unknowns for 1.1 times the error of all quadratic | below 0.9 | the trial above |
| PD5 | cells with a curved edge stay quadratic; other elements refused | as said | — |
| HA1 | a notched strip in plane strain, a notched round bar, the strip at large strains, pulled beyond yield and back: estimate over true error at three times, two meshes; the estimate with stresses alone at full load | 0.6 to 1.4; below 0.8 | the trial above; truth from a mesh about 25 times finer |
| HA2 | refined from the start to 3 %: true error; against an even mesh with as many cells | 4.2 %; at most 0.7 of it | the estimate may be 30 % low |
| HA3 | the same on the way: true error, force at full load against the fine mesh, cells times steps against HA2, all states on one mesh | 4.2 %; 1 %; less | |
| HA4 | from a file with `solve.error`; `peak` and `goal` refused for a history | as said | — |
| HA5 | a strut that deviates by its buckling shape: refined, the shape found on every mesh | runs | — |

**Falsifiers.** GQ2 or HA1 with the wrong sign or beyond a factor 2: the estimate says nothing. PD1 above 1e-6: linear cells are not linear. HA2 no better than an even mesh.

**What the tests can show.** Estimates against finer solutions of the same library, for these parts. No bound of the error is claimed anywhere.

**Not here.** Orders above two; hanging nodes; making cells larger again behind a moving zone; a goal for histories; the error of the time steps.
