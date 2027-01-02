# FD_L02 — Layered walls of materials with directions

Task L02 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2). Base commit `90c088c`. Limits below were written before the first run of the tests.

**Need.** The layered shell of the library (`fem/laminated_shell.py`) knows the resultants of a wall and gets the stress between plies from equilibrium. A part from a file could not have fibres at all: its materials were the same in all directions. The plan asks for thick laminates and sandwiches, for the stress between layers, for shells and solids that agree, and that no number is given for the free edge, where there is none.

**Method.** Solids, one or more rows of thin H8 cells ([FD_C04](FD_C04_thin_cells.md)) in every ply; nothing is assumed about the way a cross-section turns. `fem/mesh/directions.py`: frames of the material, D = Tᵀ D′ T, the frame in a curved wall from its middle line. `ElasticModel(…, axes=(cells, 3, 3))`; smooth stresses are made ply by ply, because a ply is a material of its own. In a file: `material: {orthotropic: {E, nu, G, alpha}}`, `part: {type: wall, plies: [{thickness, angle, n}]}`, an `angle` for the layers of an extruded part, and stresses in the axes of the material: `s11` to `s12` and `interlaminar`. A place where the joint of two plies reaches the surface gets no verdict; a mean over a distance does.

**Considered and not used:** a higher-order plate theory (another set of unknowns, and still no stress across the wall); several plies in one cell (the transverse shear of a cell is constant, so the stress between plies would be wrong and no refinement would show it).

**Sources.** The exact solution is that of `core/laminate_elasticity.py`, checked there against the equations and against values printed for the problem of Pagano. The frequency below uses the same equations with the forces of inertia and is written down in the test. The rings are Lekhnitskii's problem, written down in the test.

**Known before this commit.** Nothing was run with layered cells. Thin cells of one material: one row makes a plate of 1/10 0.8 % too stiff against the series.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LM1 | turned stiffness against `ElasticTensor`, against the plies of the exact solution, and energy | 1e-12 | the same arithmetic written twice |
| LM2 | deflection of supported plates 0/90, 0/90/90/0 and a sandwich with a soft core, a/h = 4, 10, 100, 12 × 12 cells on a quarter, one row per ply (four in the core), against exact elasticity | 3 % | the plan's limit |
| LM3 | 0/90/90/0, a/h = 4: σ₁₁ and σ₂₂ at their largest, the shear stress between two plies from both sides and at mid-height; three meshes | smaller at the end than at the start; 3 % and 5 % on the finest | the stress is one order worse than the deflection; the shear stress is constant through a cell |
| LM4 | first frequency of the same plates, a/h = 4 and 10, against exact elasticity | 3 % | the plan's limit |
| LM5 | 45/−45 and 30/50/−20 under an oblique wave: displacements and the shear stress between two plies in the middle | 2 %; 6 % of the larger component | the exact displacements on four sides; signs of the angles show |
| LM5 | three rings (hoop, axial, hoop) under pressure: widening, stress along the fibres | 1 %; 2 % | 3 degrees per cell: a polygon misses (0.026)²/2 |
| LM5 | tube of one helix, pulled: strain and twist, with the sign | 2 % | thin wall, t/R = 1/100 |
| LM6 | the same T10 cells in CalculiX, off-axis plies, bent and heated | 1e-4 | the same elements; its output has six digits |
| LM7 | pulled strip 45/−45: shear stress between the plies at the free edge, and its mean over one ply thickness, three meshes | the first grows by more than 5 % each time; the second changes by less than 5 % at last | a weak singularity |
| LM8 | the plate of LM2 from a file, standing; the verdict at the free edge; refusals | 3 %; 5 %; UNVERIFIED | as LM2, LM3 |

**Falsifiers.** A wrong sign in LM5. An error in LM2 that grows as the plate gets thinner. In LM3 two sides of a joint that do not come nearer to each other.

**What the tests can show.** Exact solutions of elasticity and one other program. Not a measurement; no ply fails here (L03).

**Not here.** Histories, large displacements, heat conduction along fibres in a file.

## Result

First run (`docs/olcumler/fd_l02_ilk_kosu.txt`): 16 passed, 9 failed.

**The stress between plies is not in the cells.** Smooth stresses were registered as its source. They were wrong by 21 % with one row of cells per ply (LM3), and by 82 % on one side of the joint of two angle plies (LM5): the shear stress of a cell is constant through its thickness, that of the ply is a parabola, and the joint is where a straight line through the middles of the cells misses most. The stresses at the middles were within 1 to 5 % at the same time. The forces that the two plies put on each other are in equilibrium with the load however coarse the rows are; `fem/mesh/joints.py` turns them into a traction (LM9). The measures `s33`, `s13`, `s23` and `interlaminar` were taken out of the file format before anybody could use them; `joint: shear | normal, between: [a, b]` takes their place, for any two regions that touch.

**Faults of tests.** LM6 asked for a field by a wrong name; LM8 called the run wrongly, and a file with an error in its plies stopped the reading of the rest (corrected in the library).

| ID | Measured | Verdict |
|---|---|---|
| LM1 | 1e-15 | met |
| LM2 | a/h = 100: 0.9985 to 0.9987; 10: 0.9842 to 0.9989; 4: sandwich 0.9984 | met |
| LM2 | a/h = 4, one row per ply: 0/90 0.9439, 0/90/90/0 0.9689 | **missed** (3 %), strict xfail; 0/90 with four rows 0.9875, 0/90/90/0 with two 0.9902 |
| LM3 | σ₁₁, σ₂₂: 9.6 and 8.0 % with 8 cells, 2.3 and 2.2 % with 16 | met |
| LM3 | shear between the plies from smooth stresses: 21 % with one row, 5.2 % with four | **missed** (5 %), strict xfail |
| LM4 | sandwich 1.002; 0/90/90/0 1.017 and 1.008; 0/90 1.029 and 1.010 | met |
| LM5 | oblique wave, displacements 1.1 and 1.0 % | met |
| LM5 | shear between angle plies from smooth stresses | **missed**, strict xfail |
| LM5 | rings: widening 0.9986, stress along the fibres 0.9996 and 0.9995 | met |
| LM5 | tube of one helix: strain 1.0013, twist 1.0026, with the right sign | met |
| LM6 | CalculiX: bent 2.8e-7, heated 2.9e-7 | met |
| LM7 | free edge, shear stress at the edge 0.0050, 0.0069, 0.0088 (smooth) and 0.038, 0.067, 0.124 (joint) | grows, as registered |
| LM7 | mean of the smooth stress over one ply thickness 0.0043, 0.0046 | **missed** (7.4 % instead of 5 %), strict xfail |
| LM8 | panel from a file 1.3 % and 2 % from the exact solution; the shear stress at the end of the joint UNVERIFIED | met |
| LM9 | after the first run: traction of the joint at every node, one row per ply: 0.7, 2.0, 0.8 % (shear, shear, normal) at a/h = 4, 0.6 to 1.5 % at 100, sandwich 0.8 %; 0/90 with two rows 3.8 %; angle plies 2.1 and 0.9 % | — |
| LM7 | after the first run: mean of the joint over one ply thickness at the free edge 0.00514, 0.00500, 0.00505 | 1.1 % between the last two |

**Falsifiers.** The signs of the angles are right. The error does not grow as the plate gets thinner. The two sides of a joint do come nearer to each other, slowly.

**State.** The plan asks for shells and solids that agree and for transverse shear and interface outputs; it accepts 3 % on displacement and frequency, a measured convergence of the stress between layers, and no number at a free edge. Met, with more than one row per ply where a ply is as thick as an eighth of its span. Exact elasticity is the reference on both sides; the shell of the library is compared with it in `test_laminated_shell.py`. No measurement.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_layered_solids.py::test_lm2_deflection_of_supported_plates[0/90-4-1]` | finding | `test_layered_solids.py::test_lm2b_one_row_per_ply_is_too_stiff_in_a_very_thick_plate`<br>`test_layered_solids.py::test_lm2_deflection_of_supported_plates[0/90-4-4]` |
| `test_layered_solids.py::test_lm2_deflection_of_supported_plates[0/90/90/0-4-1]` | finding | `test_layered_solids.py::test_lm2b_one_row_per_ply_is_too_stiff_in_a_very_thick_plate`<br>`test_layered_solids.py::test_lm2_deflection_of_supported_plates[0/90/90/0-4-2]` |
| `test_layered_solids.py::test_lm3_shear_between_plies_from_smooth_stresses` | check corrected | `test_layered_solids.py::test_lm9_the_stress_of_a_joint[0/90/90/0-4-12-1]`, `[0/90/90/0-4-16-4]`<br>`test_layered_solids.py::test_lm3b_smooth_stresses_are_poor_between_plies` |
| `test_layered_solids.py::test_lm5_shear_between_angle_plies_from_smooth_stresses[angles0]` | check corrected | `test_layered_solids.py::test_lm5_angle_plies_under_an_oblique_wave[angles0]`<br>`test_layered_solids.py::test_lm5b_smooth_stresses_are_wrong_between_angle_plies` |
| `test_layered_solids.py::test_lm5_shear_between_angle_plies_from_smooth_stresses[angles1]` | check corrected | `test_layered_solids.py::test_lm5_angle_plies_under_an_oblique_wave[angles1]`<br>`test_layered_solids.py::test_lm5b_smooth_stresses_are_wrong_between_angle_plies` |
| `test_layered_solids.py::test_lm7_mean_of_the_smooth_stress` | check corrected | `test_layered_solids.py::test_lm7_mean_of_the_joint` |
<!-- /vv_kapanan -->
