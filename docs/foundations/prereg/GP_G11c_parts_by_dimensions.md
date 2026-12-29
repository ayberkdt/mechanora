# GP_G11c — The lightest part under limits

## Need

Nothing drove a CAD model. Shape studies existed for outlines in the plane, sizes for frames, densities for blocks.

## Method

`workflow.part_study.PartStudy`: draw, mesh, motions, a few steps of GCMMA on this mesh within a trust, draw again, mesh again with cells of 0.6 times the size, calculate, take the step or not. Limits are corrected by the ratio between what the finer mesh and the study say, and narrowed by what the last round promised and did not keep. Every part that was asked for stands in the history.

Five problems (`tests/toporlogy/_part_problems.py`), all of the least mass:

| | Part | Free dimensions | What it has to keep |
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

## After the first run

`docs/olcumler/GP_G11c_ilk_kosu.txt`: 14 passed, 3 failed. PS1, PS3, PS4 and PS5 were met by all five parts. **PS2 was missed by three of five**: the largest stress by Netgen and NGSolve is 1.253 (A), 1.190 (D) and 1.256 (E) times the limit, where this library said 0.946, 0.980 and 0.958. The others are right, and the parts were too light:

- **A and D: the judge could not see the peak.** Its mesh had twelve quadratic cells around a hole or a rounding (`arc` = 30°). With cells of 15°, 10° and 7° the hole of A gives 1.187, 1.232, 1.255, the rounding of D 1.124, 1.198, 1.209. So a fixed mesh is no judge of a stress. `PartStudy.judge` meshes the part again now with cells of half the size where the stress is above nine tenths of the largest, until the largest stays within 2 % (at most five times): 1.2563 for A with 9400 cells, 1.2103 for D with 14 600 instead of 154 000.
- **E: the limit has no meaning at that place.** The cover ends in a sharp corner between two materials, where the elastic stress has no limit: with every finer mesh 1.31, 1.86, 2.39, 3.27, 4.66. The criterion was wrong mathematically. The neighbourhood of the end of the cover ("lip") says nothing about the stress now, like that of supports and loads, and the judge names a place whose stress does not settle.
- The comparison itself was coarse, too: Netgen and NGSolve get smaller cells at the same places, and besides our places the largest stress anywhere in their own integration points is looked for (`stress anywhere`), so that a place that we miss is seen.

On the three parts of the first run the two programs then agree: 1.2563/1.2573, 1.2103/1.2244, 0.7184/0.7197.

## Second registration

All five problems are run again from their starts with this judge; limits and checks as in the table above. E: "stress 100 MPa away from the lip". Added:

| ID | Check | Limit | Reason |
|---|---|---|---|
| PS6 | a plate with a hole and one with a sharp inner corner, one coarse mesh to begin with: the settled stress against the same part with cells of 7° everywhere; the corner gets a note with its place | 3 %; the note | twice what the judge allows itself, and a statement instead of a number |
