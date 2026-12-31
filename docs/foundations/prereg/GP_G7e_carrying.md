# GP_G7e: fields from one mesh to another, and what each way loses

Geometry programme, task G7.4. Branch `geometry/program`. Code: `toporlogy.fem.mesh.carrying`.

## Need

The state of a plastic part could be moved (`fem/mesh/transfer.py`), and displacements could be read off at the nodes. Temperatures, velocities and densities had no way that keeps heat, momentum or volume.

## Method

Notes of the module: values at the nodes; the nearest field in ∫ w (·)², corrected by a linear function to the integrals of the old field; the same cut to bounds with the rest given to those that have room; means over cells; forces by the transpose.

## Sources

None read. The projection is the usual one; cutting and giving away what is missing is known as "clip and assured sum" in remapping (from memory).

## Known before this commit

One trial of rates with a smooth field on T3, T6, Q4, T4 and T10 meshes: errors against the true function fall by 4 (T3), 8 (T6) per halving for both ways, integrals after "mass" within 1e-14 of the old ones, 1e-3 to 1e-8 off after "nodes".

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| CF1 | "mass" keeps ∫ w u and ∫ w x u for noise on the nodes, weights that jump, all pairs of T3, T6, Q4, Q9 and of T4, T10, H8 | 1e-11 of ∫ w abs u | conservation is exact by construction |
| CF2 | a field of the new mesh's own space is found again: linear for the first degree, quadratic for the second | 1e-10 | consistency |
| CF3 | rates of the distance from a smooth function | 2 and 3, within 0.25 | nothing is lost in the order |
| CF4 | "bounded": 200 fields that jump between 0 and 1, all values in [0, 1], integral kept | 0 below and above; 1e-11 | densities, damage |
| CF5 | to and fro 40 times between two meshes of the same size: what is left of ∫ u² by "nodes" and by "mass" | "mass" loses less than a fifth of what "nodes" loses; both reported | the reason to use it |
| CF6 | kinetic energy, momentum and moment of momentum of a turning, vibrating plate with a density that jumps | momentum and moment 1e-11; the energy never grows by more than 1e-6 and the loss is reported | artificial energy |
| CF7 | cells: densities of a design to a finer and a coarser mesh; volume and bounds | 1e-12; [0, 1] | the same for one value per cell |
| CF8 | forces: work on random displacements of the new mesh, resultant, moment | 1e-12 | forces are dual to motions |
| CF9 | refused: other dimension, "bounded" on second-degree cells, bounds that cannot hold the integral, a mesh of another part | all | no silent answer |

## Falsifiers

An integral that drifts. A density outside of [0, 1].

## What the tests can show

What each way keeps and loses on meshes of the same part. Not stresses with their law (that is `transfer.py`), not meshes whose curved borders differ by more than a cell.

## After the first run

`docs/olcumler/GP_G7e_ilk_kosu.txt`: 5 cases of CF2 and CF6 failed, everything else passed.

- **CF2**: my test was wrong and pointed at something that the answer did not say. The density jumped at x = 0.6, which is no line of cells in either mesh, so the two meshes did not weigh the same (up to a third less). Then no field keeps both the momentum and a constant velocity; "mass" keeps the momentum. The answer has the weights of both meshes now, and its text says when they differ. The test uses meshes with a common interface, and checks the message on the others.
- **CF6**: a limit of 1e-3 for the loss of kinetic energy stood in the test and not in the table; it is reported only. The same meshes as in CF2.

## Result

**Second run (`docs/olcumler/GP_G7e_ikinci_kosu.txt`): 46 of 46 passed.**

| | by "nodes" | by "mass" | by "bounded" |
|---|---|---|---|
| integral, 25 pairs of elements, weights that jump | not kept (3e-3 on 8 x 8 cells, falls with h²) | 1e-15 | 1e-15 |
| rates (T3, Q4, T6, T4) | 1.94, 1.95, 2.97, 1.85 | 1.97, 1.97, 2.96, 1.95 | - |
| a jump from 0 to 1: beyond it by | 0 | up to 0.58 | 0 |
| a bump, 40 times to and fro: ∫u², integral, highest value | 0.65, 1.08, 0.69 | 0.993, 1.000, 1.05 | 0.976, 1.000, 0.97 |
| turning plate, density 1 and 7: momentum, moment, kinetic energy | -4e-4, -8e-4, -1.0e-3 | 1e-15, 1e-16, -5e-5 | - |

**Not shown**: meshes whose curved borders differ by more than a cell; second-degree fields within bounds.
