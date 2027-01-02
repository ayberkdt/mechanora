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
| HA3 | the same on the way: true error, force at full load against the fine mesh, cells times steps against HA2, all states on one mesh | 4.2 %; 1 %; less | as HA2; a force is a mean and better than the fields; else there is no use in it |
| HA4 | from a file with `solve.error`; `peak` and `goal` refused for a history | as said | — |
| HA5 | a strut that deviates by its buckling shape: refined, the shape found on every mesh | runs | — |

**Falsifiers.** GQ2 or HA1 with the wrong sign or beyond a factor 2: the estimate says nothing. PD1 above 1e-6: linear cells are not linear. HA2 no better than an even mesh.

**What the tests can show.** Estimates against finer solutions of the same library, for these parts. No bound of the error is claimed anywhere.

**Not here.** Orders above two; hanging nodes; making cells larger again behind a moving zone; a goal for histories; the error of the time steps.

## Result

First run (`docs/olcumler/fd_c06_ilk_kosu.txt`): 32 passed, 10 failed.

* **GQ2, T6 (6).** Two causes. The mesh that was to give the truth was itself wrong by 0.12 %, a tenth of the errors it had to measure; the truth now comes from meshes refined for each goal to 2e-5. With it the estimates on 3 mm cells are within the limit and those on 6 mm cells are not. The oblique goal stays outside on both: the two parts of its error have opposite signs.
* **GQ4 (1).** The force and the mean shear stress of the bracket are zero in one of its two load cases, so the refusal of GQ5 came, rightly; the test names the case now. The refusal pointed to `loads` instead of `solve.goal`; corrected.
* **HA1 (3).** The registered measure of the error, ∫ (σ* − σ_h):(ε* − ε_h) dV, **is no measure once the load is taken away**: the true product came out negative (−, clipped to zero). It is replaced by the mean of the squares of the relative errors of stress and strain, each in the energy of the elastic stiffness, which is the old estimate where nothing flows. HA1 to HA5 were run again with it; the numbers below are those of the second run. The limits are the registered ones.

| ID | Measured | Verdict |
|---|---|---|
| GQ1 | within the limits | met |
| GQ2 | T3 0.77 to 0.95 (6 mm), 0.80 to 0.91 (3 mm); T6 on 3 mm 1.10 to 1.14 | met |
| GQ2 | T6 on 6 mm 1.17 to 1.42 | **missed** (1.3), strict xfail: the smooth stress of quadratic cells of 6 mm at four sharp corners |
| GQ2 | the oblique goal, T3 0.66 and 0.73 | met |
| GQ2 | the oblique goal, T6 0.015 and 3.9 | **missed**, strict xfail: a goal made of two motions whose errors take each other away |
| GQ3 | true error 0.098, 0.081 and 0.078 % for a wanted 0.1 %; even meshes of the same size 0.97, 0.95 and 0.92 % | met. Refined for the energy the error of the goal is the same at the same number of unknowns (0.09, 0.07, 0.13 %): the same corners matter. What the goal adds here is that its error is known |
| GQ4, GQ5 | as said | met |
| PD1, PD2 | within the limits; the energy grows with every step | met |
| PD3 | 0.92 to 0.98 | met |
| PD4 | 6.86 % with 13 149 unknowns instead of 6.57 % with 17 019: 23 % fewer for 4 % more error, and four solutions instead of one | met (0.9), and **no gain in time**. A pilot, not offered in the file |
| PD5 | as said | met |
| HA1 | 0.75 to 1.00 in eight of nine | met |
| HA1 | plane strain after the way back 0.50 and 0.65 | **missed** (0.6), strict xfail: what was wrong on the way stays in the plastic strain and no longer shows as a jump between cells. The refinement looks at every state and takes the worst |
| HA1 | the stress alone at full load: 0.45 and 0.48 (plane strain), 0.39 and 0.48 (round bar) | met |
| HA1 | the stress alone at large strains: 0.88 and 0.95 | **expectation wrong**, strict xfail: plastic flow is spread wide there |
| HA2 | round bar 2.75 % (even mesh 7.7 %), large strains 3.18 % (6.1 %) for a wanted 3 % | met |
| HA2 | plane strain: 4.27 %; an even mesh with 251 instead of 215 cells 6.6 % | **missed** (4.2 %), strict xfail |
| HA3 | true error 3.96, 2.73 and 3.36 %; force within 0.03 %; 45, 70 and 59 % of the work from the start | met |
| HA4, HA5 | as said | met |

**Falsifiers.** The sign of the oblique goal's estimate is right; beyond a factor 2 it is wrong on T6 (GQ2), so an estimate of a goal made of several motions says little. The others did not speak.

**State.** The plan asked for an estimator report, a refinement loop with convergence of the wanted number, and a transfer of fields between meshes; it accepts that the error falls and is no larger than on an even mesh with the same unknowns, that the quality of the estimate is reported, and that it is called an estimate. That is so. Not done: orders above two, a goal for histories, cells that become larger again.

## Added on 27 December 2026: evidence from outside

The claims written for this slice, `error_of_a_goal` and `error_beyond_yield`, rested on finer meshes of the same library only. The rule for claims asks for at least one number from outside, and the test of that rule (TR1) had not been run with the slice. Two parts with a closed solution are added; the limits are those of GQ2 and HA1 and were written before their first run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| GQ6 | thick tube under pressure, plane strain (Lamé): mean displacement of its inner face; the same tube widened by a given way: force of the inner face; estimate over true error, three meshes of T3 and T6 | T3 0.6 to 1.4; T6 0.7 to 1.3 | as GQ2; the truth is the closed solution |
| HA6 | hollow sphere of perfectly plastic metal under pressure, yielded to half its wall (Hill 1950, for any Poisson's ratio): stresses and strains in closed form; estimate over true error at the full pressure, two meshes of T6 | 0.6 to 1.4 | as HA1; the truth is the closed solution |

**Result** (`docs/olcumler/fd_c06_disaridan.txt`).

| ID | Measured | Verdict |
|---|---|---|
| GQ6 | force, T3: 0.84, 0.89, 0.90 | met |
| GQ6 | force, T6: 1.05, 0.84, 0.80; first run 0.11, 0.03, 0.01 | met after a **fault of the library** was corrected: `roller` held every node of a curved face along the mean normal of the facets around it. At the ends of an arc that is the normal of the middle of the last facet, off by half its angle, and the force was wrong by 1e-3 on a mesh whose own error is 1e-5. Each facet now gives the normal that it has at the node |
| GQ6 | mean motion of the loaded face, T3 0.56, 0.78, 0.74; T6 0.77, 0.69, 0.70 | **missed** (0.6 and 0.7), strict xfail. The errors of both solutions sit in the cells at the loaded curved face, where the smooth stresses are poorest: an estimate there can be a third too low |
| HA6 | 0.91 with 49 cells (true error 5.5 %), 0.98 with 218 (1.2 %) | met |

The first draft of the test held the inner face by two fixed directions. Its end nodes then also belong to the planes of symmetry, nobody can say whose force it is there, and the program ended in a message about contradicting rows; it now says what is wrong. The same draft had run no number.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_goals_degrees_histories.py::test_gq2_estimate_over_true_error[T6-6.0]` | finding | `test_goals_degrees_histories.py::test_gq2b_large_quadratic_cells_at_sharp_corners_are_overestimated` |
| `test_goals_degrees_histories.py::test_gq2_a_goal_of_two_motions[T6]` | finding | `test_goals_degrees_histories.py::test_gq2c_errors_that_take_each_other_away` |
| `test_goals_degrees_histories.py::test_ha1_the_error_beyond_yield[plane strain-back]` | finding | `test_goals_degrees_histories.py::test_ha1b_after_unloading_the_estimate_can_be_half_the_error` |
| `test_goals_degrees_histories.py::test_ha1_the_stress_alone_says_too_little[large strains]` | finding | `test_goals_degrees_histories.py::test_ha1c_where_flow_is_spread_wide_the_stress_alone_would_do` |
| `test_goals_degrees_histories.py::test_ha2_refined_from_the_start[plane strain]` | finding | `test_goals_degrees_histories.py::test_ha2b_the_estimate_is_no_bound` |
| `test_goals_degrees_histories.py::test_gq6_a_thick_tube[motion-T3]` | finding | `test_goals_degrees_histories.py::test_gq6b_the_motion_of_a_loaded_curved_face_is_underestimated[T3]` |
| `test_goals_degrees_histories.py::test_gq6_a_thick_tube[motion-T6]` | finding | `test_goals_degrees_histories.py::test_gq6b_the_motion_of_a_loaded_curved_face_is_underestimated[T6]` |
<!-- /vv_kapanan -->
