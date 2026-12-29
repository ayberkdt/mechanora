# GP_G11c — The lightest part under limits

## Need

Nothing drove a CAD model. Shape studies existed for outlines in the plane, sizes for frames, densities for blocks.

## Method

`workflow.part_study.PartStudy`: draw, mesh, motions, a few steps of GCMMA on this mesh within a trust, draw again, mesh again with cells of 0.6 times the size, calculate, take the step or not. Limits are corrected by the ratio between what the finer mesh and the study say, and narrowed by what the last round promised and did not keep. Every part that was asked for stands in the history.

Five problems (`tests/toporlogy/_part_problems.py`), all of the least mass:

| | Part | Free dimensions | Limits |
|---|---|---|---|
| A | aluminium hanger, two load cases | width, thickness, radius and place of a hole | stress 110 MPa |
| B | aluminium bracket with a rib | foot, wall, rib, reach of the rib, rounding | stress 90 MPa, first frequency 900 Hz with a held foot |
| C | steel column of 300 mm | width, depth, flange, web | buckling factor 3 at 60 kN, stress 235 MPa |
| D | steel journal in bending that turns | two diameters, rounding, place of the shoulder | life 1e7 turns: σ_a = 900 N^-0.085 MPa, no knock-down for the surface |
| E | aluminium strip with a steel cover, two solids with a common face | both thicknesses, length of the cover | compliance, stress 100 MPa |

The final part of each is written as STEP and calculated by Netgen and NGSolve with cubic functions.

## Sources

None new. The numbers of the S-N line are made up for the test and say so.

## Known before this commit

Trials on A only: 6.18e-5 t with 8 rounds from 9.6e-5 t; then the correction of the limits was added.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| PS1 | five problems: every limit on the final part by the finer mesh | ≤ 1.001 | the rule by which a round is taken |
| PS2 | the same limits by Netgen and NGSolve: stress at the same places, first frequency, buckling, compliance | ≤ 1.02 | another mesh and another program; stresses of two meshes differ by a per cent or two |
| PS3 | mass at the end against the start and against the lightest of 40 random designs that keep the limits by the same judge (A and C) | not above | an optimizer that a lottery beats is none |
| PS4 | C: no column under F with the stress limit σ can weigh less than ϱ L F/σ; the buckling factor of the final section by Euler's formula | mass within 5 % of the bound; factor within 6 % | equilibrium; the solid knows shear and what the held foot does |
| PS5 | the history: every part, taken or not, with values, reasons and results; the best values drawn again give the part | equal | the accept of G11.1 and G11.3 |

## Falsifiers

A part that breaks a limit in another program. A lighter part found by chance.

## What the tests can show

Local minima of five small problems. Nothing about loads, materials or lives that were not in them.
