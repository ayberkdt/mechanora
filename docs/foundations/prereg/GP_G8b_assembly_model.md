# GP_G8b: from an assembly to its vibration, each part reduced once

Geometry programme, task G8.3. Branch `geometry/program`. Code: `toporlogy.workflow.assembly_model`, `toporlogy.fem.component_modes.synthesis` (new argument `of`).

## Need

Parts could be reduced and joined (`fem/component_modes.py`), and assemblies had candidates for contact. Nothing led from the one to the other, and a part that stands in ten places was reduced ten times.

## Method

Notes of the modules. Faces that the user names are joined by the mortar map in the axes of the assembly; the map is then turned into the axes of the two parts, so that the matrices of a part are the same in every place.

## Sources

Craig and Bampton 1968 as in `component_modes`.

## Known before this commit

One trial, a plate with two equal brackets (14 706 unknowns): six frequencies of the whole system between the two bounds, which differ by at most 2.6e-4; two reductions for three parts. Reduced 22.5 s, whole 1.4 s: for so small a system the reduction does not pay.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| AV1 | plate with two brackets; box of two spars and five ribs: frequencies of the unreduced system lie between the bounds | every one, with 1e-8 for rounding | the bounds are proven |
| AV2 | width of the bounds | the error asked for, 1e-3 | the promise |
| AV3 | the same plate with brackets as one mesh whose bodies share their nodes (gmsh), T10, the same size of cells | 1.5 % | joined in another way, other meshes |
| AV4 | each distinct part is reduced once; the whole assembly turned in space gives the same frequencies | exactly; 1e-7 | parts keep their own axes |
| AV5 | motions of the two sides of a joint agree in the mean of the mortar weights; unit modal mass | 1e-8 | the shapes belong to the assembly |
| AV6 | without a decision nothing is joined: candidates stay in `open` and in the notes; a part without material, size or place is refused | all | no candidate becomes a condition by itself |

## Falsifiers

A frequency of the unreduced system outside of its bounds.

## What the tests can show

That the bounds hold for glued parts. Not contact, bolts with play, or damping in joints; and not that the reduction is faster: it pays when many answers are asked of one assembly.

## After the first run

`docs/olcumler/GP_G8b_ilk_kosu.txt`: 3 passed, 2 failed.

- **AV1**, the box of ribs: the first frequency of the unreduced system, 109.1008785 Hz (also with a residual in 80 bits), lies 3e-8 of itself below its lower bound. The proof is about exact numbers. The reduced stiffness has entries up to 3e9, whose last digit is as large as 1e-7 of the stiffness of this mode, so my allowance of 1e-8 was too small by reasoning, and a bound that has to be read with an allowance is no bound. `JoinedParts.frequencies` now moves both bounds outwards by ε ‖K‖ xᵀx/xᵀKx, the most that rounding K can change. The check stays as it is.
- **AV3**: the test asked `mesh_part` for a compound of bodies that touch; it refuses them because the mesh program cuts their common faces. The mesh is now made by `cad_mesh`.

## After the second run

`docs/olcumler/GP_G8b_ikinci_kosu.txt`: AV1 holds. AV3 failed with 2.6 % for the second frequency (limit 1.5 %). The table asks for the same size of cells; the test had 7 mm in the one mesh and 9 mm in the plate of the other. Both go to the same values, from above:

| cells | one mesh | glued parts |
|---|---|---|
| 7 mm; 9 and 7 | 941.4 Hz | 917.0 Hz |
| 5 mm; 6 and 5 | 937.1 | 930.5 |
| 3.6 mm; 4.5 and 3.6 | 929.9 | 928.3 |

The test takes 5 mm for both now. If the brackets follow the plate instead of the plate the brackets, the joint is stiffer (954.6, 943.9, 938.7 Hz): the face with the finer mesh should be named first, as the notes of `glue` say.

## Result

**Third run (`docs/olcumler/GP_G8b_ucuncu_kosu.txt`): 5 of 5 passed.** Six frequencies of a plate with two brackets and four of a box of seven parts lie between bounds that are at most 2.6e-4 apart; two reductions for three and for seven parts. Against one mesh with common nodes 0.6 % at most.

**What it costs**: the reduced plate with brackets took 22 s, the whole system 1.4 s. The reduction is for assemblies of which many things are asked, not for five frequencies of a small one; the unknowns of the joints stay, and with many joints they are most of the reduced model.
