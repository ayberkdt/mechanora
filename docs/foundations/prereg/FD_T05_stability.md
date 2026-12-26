# T05: buckling of a part, and its vibrations under load

Task T05 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP04_Structural_Mechanics.md`, gate G2. Base commit `ed75d22`.

## Need

An analysis file cannot say whether a part buckles, and its natural frequencies are those of a part without loads. The audit of 26 December 2026 lists both as missing. What exists: the stress stiffness and an eigenvalue solver that finds repeated values, on the grid and as a response of a design (`MeshBuckling`), and the count of negative eigenvalues of a factorisation. The plan wants geometric stiffness from stresses in equilibrium, loads that follow where they are supported, groups of equal factors, and a clear sign.

## Method

- `fem.mesh.stability.buckling`: (K + G(held) + λ G(case)) φ = 0 with G = ∫ ∇φ σ ∇φ − L, σ of the linear solution at the points of the stiffness, solved with `largest_inverse_factors`, which exists. The kernel for ∇φ σ ∇φ moves from `MeshBuckling` to `fem.mesh.kernels` and both use it.
- L, what the loads change when the part moves: pressures that turn with their faces (the tangent that histories use, at rest; its symmetric part if it is not symmetric), centrifugal forces that grow with the distance, and the second-order term of the arm between a reference point and its face. Every pressure is calculated turning and straight; the smaller factor counts and both are told.
- The number of factors below a gap is counted with one more factorisation (Sylvester). Factors within 1e-3 of each other form a group.
- Estimated error of a factor: square of the energy error of the shape plus the change by the smooth stresses.
- `modes_under`: (K + G) φ = ω² M φ, refused when the loads have buckled the part.
- File: `buckling: [{case, held, modes}]`, `modes: {number, under}` beside `modes: 4`, limit `{buckling: case, lower: factor}`. Files without them do not change. `crosscheck` compares with `*BUCKLE` and `*FREQUENCY` of CalculiX.

## Known before this commit

Scripts `t05a` to `t05d` were run while the code was written:

- A cantilever of T6, Q9, Q4, T3 cells (40 × 1): +0.04, +0.05, +3.1 and +22 % against the closed form with shear; estimated errors 0.01, 0.02, 2.9 and 15 %. The first version did not end for a load that only pulls: the values next to zero never converge. Now the value of largest size is looked at first and the search gives up after 300 restarts.
- A force on a rigid arm of 0, 50 and 200 on this column: within 4e-4 of k L tan k L = L/e.
- A whole ring (48 × 1 cells of T6 and Q9) under outer pressure: turning 1.005 and 1.008 times 3 E I/R³, twice each.
- CalculiX: factors of a T10 and an H8 column equal in seven digits. With a held case and for frequencies under load it differs by 2e-5 and 1e-6 at a stress of 1.4e-5 E: it takes the stiffness of the strained part. The ring: its factors are ours for straight pressures; it has no load stiffness in this step.
- The example `strut.yaml` was run and its page looked at.

BK2 ("free"), BK5, the first part of BK10 and BK12 (T3, Q4) are therefore not blind. None of the tests was run.

## Checks

`tests/toporlogy/test_stability.py`; B03 of the plan as `science/benchmarks/B03.yaml`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| BK1 | Seven uneven cells: uᵀ G v for u = A x, v = B x is tr(A ∫σ Bᵀ); a shift costs nothing | 1e-11 | identities of the discrete equations; rounding |
| BK1 | A body in a fluid: turning costs nothing with turning pressures, −2 p V θ² with straight ones | 1e-10 | as above |
| BK1 | A part that turns with ω: nothing for a turn about the axis, ω² (∫ρy² − ∫ρz²) for a tilt | 1e-9 | as above; the stiffness is larger than ω² M and loses digits |
| BK1 | A force and a moment at a point outside of the part, rigid and mean face, plane and space: a turn of everything costs −F · θ × (θ × (p − q)) | 1e-9 | as above |
| BK2 | Five kinds of columns, length over height 40, T6 and Q9, against Euler's loads with shear after Engesser; the count agrees | 0.5 % | terms of the size of stress over E (up to 0.2 %) are not in the reference |
| BK3 | Square column of T10: factors in pairs, the first within | one group (1e-3); 1 % | the mesh is not symmetric; slenderness 20 |
| BK3 | B03: pinned column 1000 × 20 × 10 mm, where one half wave about the strong axis and two about the weak one have the same load; the pulled bar has no factor | 0.5 % | a quarter of the plan's limit |
| BK4 | Square plate on four edges, side over thickness 40, one layer of T10: first and second factor | 2 % | the plan |
| BK5 | Quarter of a ring under outer pressure: 3 E I/R³ turning, 4 E I/R³ (R/R_o)² straight; the smaller one counts | 1 % | thickness over radius is 1/20 |
| BK6 | Bar between two walls that gets warm | 0.5 % | terms of the size of stress over E, as in BK2 |
| BK7 | Force on an arm of 25, 100 and −60 above the head of a column | 0.5 % | terms of the size of stress over E, as in BK2 |
| BK7 | Narrow cantilever (240 × 20 × 2) that moves sideways under a force at the height −10, 0, 10, end plane or free to warp, against a one-dimensional problem of my own; that one gives Timoshenko's 4.013 | 2 %; 1e-4 | the plan; formulas for torsion and warping of a thin strip |
| BK8 | Pinned beam: f² falls as 1 − P/P_cr for P/P_cr = −1, 0.5, 0.9, 0.99; beyond it is refused | 2e-3 (1 − P/P_cr) + 2e-5 | the shape is the same half wave; shear and turning inertia change it little |
| BK8 | Strip clamped at the axis of its turn, Ω = 1 and 2 times its frequency, against a one-dimensional problem of my own | 0.5 % | terms of the size of stress over E, as in BK2 |
| BK9 | History with large displacements of the ring in water: negative eigenvalues at 0.98 and 1.02 of the factor | 0 and 1 | two ways to the same load; the ring gets smaller by 0.1 % |
| BK10 | CalculiX, six cells, uneven mesh, push with traction, weight, pressure and warmth: three factors; with a held pull, and three frequencies under it | 1e-5; 1e-5 + 10 σ/E | seven digits; it takes the stiffness of the strained part |
| BK10 | `crosscheck` of a file: ring with a hole | AGREES | the same through the command |
| BK11 | Load turned around, combinations, held tension, other E, other units | 1e-9 (1e-7 held, 1e-6 for `reverse`) | algebra; tolerance of the solver |
| BK12 | Estimated over true error of four coarse meshes | 0.3 to 3 | an estimate, not a bound |
| BK13 | Files: verdicts, numbers against closed forms, page, terminal, ParaView file, remarks (buckled, second order, yields first); 13 wrong files and 2 that show it when they run, with the place; what is refused | as said | what a user sees |
| BK14 | The shared kernel against the sum written out; whole ring and quarter | 1e-13; 0.5 % | the same formula; two meshes |

Before and after: `results.json` of the fourteen examples that exist, and the tests of `MeshBuckling` and the grid.

**Falsifiers.** BK2 or BK4 above 2 %. BK5 with one factor for both kinds of pressure. BK7 with no effect of the height of the load. BK10 above 1e-3 with the same cells.

**What the tests can show.** Closed forms and one-dimensional problems derived here, an independent program for the same equations. No test of a real part: the factor is not the load at which one collapses.

## Not here

Buckling of a state of a history by its own tangent (it counts its negative eigenvalues already). Bodies of revolution with waves around the axis, sectors with phase shifts. Beams (`Frame`) and layered shells from the file; both have, or lack, their own. Forces of Coriolis. The way after buckling, imperfections, collapse (T06). A factor as a goal of mesh refinement (C06).
