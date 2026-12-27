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
