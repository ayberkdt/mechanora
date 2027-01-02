# GP_G5b: what a detail is worth to a calculation

Geometry programme, tasks G5.3 and the last criterion of G5.2 (a small fillet at the largest stress is kept). Branch `geometry/program`. Code: `toporlogy.workflow.details`, `toporlogy.workflow.meshing`; the source `geometry` of `toporlogy.core.error_budget`.

## Need

Holes, roundings and bosses are left out of a part to make its mesh small. The usual rule is a size ("holes below 5 mm go"), which knows nothing of the place: the same rounding is worth nothing at a free edge and everything at the corner that breaks. A number is needed for each detail and each result, without a mesh of the real part, and a statement of how good this number is.

## Method

The notes of `details.py` hold the derivation. In short: the rest of the part feels a block around the detail by the stiffness A of its cuts. The change of a linear goal is −⟨(A_real − A_bare) u, z⟩ with the second solution z of the goal; for frequencies and buckling factors the stiffness of the cuts is that at the frequency or under the stresses. Both pieces of the block are solved on small meshes. The first estimate takes the displacements of the bare part at the cuts; the second lets the rest of the part answer once. Their difference is reported as the doubt.

A first version integrated tractions over the faces of the detail (the topological-derivative form). It failed for the boss and the fillet by factors of two to three, because the tractions at sharp corners are not known on a mesh of the bare part; it was thrown away before this commit.

**A statement that is proved.** For the work of the loads, J(u) = l(u), with R ⪰ 0 the stiffness of the rest at the cuts, D = A_real − A_bare, B = A_bare + R and P = A_real + R = B + D positive definite: truth = −⟨D u₀, u₀⟩ + ⟨D P⁻¹ D u₀, u₀⟩, first = −⟨D u₀, u₀⟩, second = first + ⟨D B⁻¹ D u₀, u₀⟩. Hence first ≤ truth and first ≤ second. D ⪯ 0 gives P ⪯ B, so P⁻¹ ⪰ B⁻¹ and second ≤ truth; D ⪰ 0 gives second ≥ truth.

## Sources

The second solution of a goal and the reanalysis of a structure after a local change are textbook matter; the exchange of forces and displacements between a coarse model of the whole and a fine one of a piece is known as non-intrusive global/local coupling (Gendre, Allix, Gosselet and Comte 2009; not read here, known from the literature's use of the name). Nothing here is claimed as new; what is reported is how well it does on parts.

## Known before this commit

Four trials with the final form on a plate 120 × 40 × 6 and an angle 60 × 60 × 6 (block 2.5 sizes away; first and second estimate against two resolved models): through hole of 6 mm: deflection +1.31/+1.39 % against +1.41 %, first frequency −0.43/−0.46 against −0.47, second −0.87/−0.92 against −0.92, buckling −1.6/−1.8 against −1.7; blind hole of 8 mm: +1.19/+1.26 against +1.25, −0.40/−0.42 against −0.42, −0.87/−0.91 against −0.89, −1.5/−1.6 against −1.5; boss of 8 mm: −0.53/−0.52 against −0.53, 0.02/0.02 against 0.02, 0.27/0.27 against 0.30, 0.64/0.64 against 0.65; fillet of 2 mm: −2.5/−1.8 against −2.0, 0.35/0.24 against 0.29, 0.79/0.68 against 0.76, 2.4/2.0 against 2.0. The four parts below have not been estimated or solved.

## Checks

Parts (`tests/toporlogy/_detail_cases.py`): an angle with a fillet of 3 mm and a hole of 7 mm; a channel with a slot of 16 × 6 mm and a boss of 10 mm; a plate with a pocket and a counterbored hole; a tube with a hole of 8 mm in its wall. Seven details, four goals each: deflection at the loaded face, two frequencies, the first buckling factor. The truth is the difference of two resolved models (sizes and results in `docs/olcumler/GP_G5b_resolved.json`); each is solved on two meshes with sizes 1.45 : 1, and the difference of the two is called the noise of the truth. The bare part of the estimates has cells 1.6 times as large as the resolved one.

| ID | Check | Limit | Reason |
|---|---|---|---|
| WD1 | the proved statement on 400 random matrices with softening, stiffening and mixed changes | no violation above 1e-9 of the size | rounding |
| WD2 | the second estimate against the truth, 28 pairs of detail and goal | 25 % of the change + 0.05 % of the value + noise, for every pair | in the four trials the worst was 18 %; a change below 0.05 % of a value is of no use to anybody |
| WD3 | the doubt says how good it is: distance to the truth at most doubt + 0.05 % of the value + noise | at least 70 % of the pairs | the doubt is a difference of two estimates and no bound |
| WD4 | the largest von Mises stress at each detail against the resolved model | 8 % | the nodal stress on three to four cells for a quarter of a circle |
| WD5 | fatigue: the life at the detail by Basquin's law with exponent −0.1 | a factor of 2.2 | 8 % in stress to the tenth power |
| WD6 | two details of a part together: the sum of the changes | as WD2 | they lie farther apart than their blocks |
| WD7 | the criterion: would the resolved models have decided the same? seven details, three pairs of limits, leaving out decisions whose resolved numbers are within 15 % of a limit; the fillet of the angle at the largest stress is kept | every decision | the purpose of the whole |
| WD8 | the budget of the deflection of the angle without its details on a coarse mesh: the geometry and the mesh against what resolved models say for each, and the sum against the whole error | 25 % + noise for the geometry, a factor of 2 for the mesh, the sum at least 0.75 of the true error | the estimate of the mesh error is known to be right to a factor of about two on coarse meshes |
| WD9 | no estimate where there is none: a load or a support in the block, weight, a block that holds the part; warm parts and parts of two materials | the reason in words or an error, and `small` says no | an answer without a ground is worse than none |

## Falsifiers

A pair of WD2 whose estimate has the wrong sign although the change is above 0.1 % of the value; a detail that the criterion lets go and that changes a goal by more than the limit.

## What the tests can show

That the estimates are good enough for the question "may this go?" on seven details of parts of a few centimetres in linear elasticity, and how good. Details at which loads act, plasticity, contact and details that touch each other are outside.

## After the first run (29 December 2026)

**First run (`docs/olcumler/GP_G5b_ilk_kosu.txt`): 2 passed, 6 failed.** Two causes:

1. The hole of the angle had no estimate: its block of 2.5 sizes reached the loaded face. One missing estimate failed five checks.
2. **WD4 missed**: the stress at the fillet of the angle was 28.2 MPa instead of 33.4 (−16 %, limit 8 %). The second estimate lets the rest of the part follow once and goes too far for a detail that adds stiffness; the truth lay between the two estimates, as the proved statement says it may.

**What was changed.** The method, not the limits:

* The exchange between the bare part and the two pieces is carried on until it stands (conjugate gradients with the stiffness of the bare part as preconditioner) instead of once. Frequencies and buckling factors come from quotients over the shape and four corrections (Davidson). What was the second estimate is now the solution; the first one is still reported.
* A trial of this on the plate of the earlier trials did not converge: the two pieces have different meshes on their cuts, and rough displacements cost different energies in them. The cuts now move by polynomials of degree 4 of the place, the same in both pieces. How much of the displacements they miss is measured, and above 5 % there is no estimate. Degrees 3 to 6 gave the same changes to 1 % of them.
* The block becomes smaller (by 1.4 at a time, down to 0.8 sizes) until no load and no support lies in it.
* The doubt is now what finer meshes of the two pieces (1.4 : 1) change; a second estimate to compare with no longer exists.

On the four trials the changes now were: hole +1.40, −0.47, −0.90, −1.71 % (resolved +1.41, −0.47, −0.92, −1.71); blind hole +1.27, −0.42, −0.91, −1.54 (+1.25, −0.42, −0.89, −1.52); boss −0.50, 0.01, 0.28, 0.61 (−0.53, 0.02, 0.30, 0.65); fillet −1.94, 0.26, 0.70, 1.93 (−2.02, 0.29, 0.76, 2.02).

The four parts of the checks were seen by the first run (their failures, not their numbers). Therefore two more were drawn after the method had its present form: a strut with a blind hole and a slot in its side, and half a ring with a radial hole and a boss.

| ID | Check | Limit | Reason |
|---|---|---|---|
| WD10 | the two held-back parts, 16 pairs and four stresses | as WD2, WD4, WD5 | the same question, asked once |

WD1 now covers the first estimate only, because the second one of the first form is gone.

## Result

**Second run (`docs/olcumler/GP_G5b_ikinci_kosu.txt`): 8 passed, 1 failed, and the two rows of WD4 and WD5 missed as registered.** The one failure was an expectation of WD9: a hole 6 mm from the support has an estimate now, because the block shrinks; the holes of the test were moved to where no block fits (1.2 mm).

**WD2: all 28 pairs within the limit.** For ten of eleven details the error is 0 to 5 % of the change for changes above 0.2 % of the value: the pocket +12.62 % against +12.56 %, the hole in the tube +3.678 % against +3.678 %. The exception is the fillet of the angle, −3.6 % against −4.3 % (deflection) and +3.8 % against +4.4 % (buckling): the bare part has a sharp inner corner there, and its own coarse mesh misses 1.4 % of the deflection. The estimate starts from that mesh. The first estimate, without the exchange, was off by up to 24 % of the change (pocket).

**WD10, the two held-back parts: all 16 pairs within the limit**, 14 of them to 5 % of the change, the boss on the half ring to 12 %.

**WD3**: 25 of 28 pairs within the doubt. The three others are those of the fillet, whose error lies in the mesh of the bare part; the doubt does not see it.

**WD4 and WD5 missed**, as registered, for five of eleven details (up to +21 %). Two reasons, found afterwards: a pocket, a boss, a blind hole and a counterbore with sharp inner edges have no largest elastic stress, every finer mesh gives more; and the slot of the channel had 4 cells for a quarter of its circle but only 2.5 through its wall in the model that was called resolved: 7.53 MPa there, 8.54 with finer cells, 8.54 by the estimate. The two rows stay as expected failures. Added after the run:

| ID | Check | Limit | Reason |
|---|---|---|---|
| WD11 | the stress at each detail without a sharp inner edge against the whole part with the same cells at the detail; the life as WD5 | 8 %, a factor of 2.2 | as WD4, but the same question to both sides |

It passed: 0 to 1.6 % for the five. For those with sharp edges the numbers of both sides are printed (0 to 11 %), and the answer says that they mean little.

WD6: sums of two details within 1 to 4 % of the change (channel, plate), 18 % for the angle, for the reason above. WD7: 16 decisions, all as the resolved models would have them; for a detail with a sharp inner edge the criterion refuses unless the caller says that its stress shall not count. The fillet of the angle, where the part breaks, is kept at any limit on the deflection. WD8: on 483 cells the geometry was put at 4.1e-3 mm (truth 5.5e-3), the mesh at 5.7e-3 mm (truth 4.0e-3); the two have opposite signs, so the sum of sizes, 9.8e-3 mm, is six times the true error of 1.6e-3 mm: a budget of sizes is an upper value.

**Cost**: 8 to 50 s for a detail and four goals on two cores, against 60 to 160 s for one resolved model of the whole part with four goals. For one detail and one goal a new mesh of the part is not slower; the gain lies in many details on one solution of the bare part, and in the statement of the doubt.

**What it does not do.** Details at which loads or supports act; weight; several materials; plasticity and contact; details nearer to each other than their size (each is looked at alone).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_workflow_details.py::TestAgainstResolvedModels::test_wd4_wd5_wd10_stress_and_life_as_registered[WD4 WD5]` | check corrected | `test_workflow_details.py::TestAgainstResolvedModels::test_wd11_stress_and_life_with_the_same_cells_at_the_detail` |
| `test_workflow_details.py::TestAgainstResolvedModels::test_wd4_wd5_wd10_stress_and_life_as_registered[WD10]` | check corrected | `test_workflow_details.py::TestAgainstResolvedModels::test_wd11_stress_and_life_with_the_same_cells_at_the_detail` |
<!-- /vv_kapanan -->
