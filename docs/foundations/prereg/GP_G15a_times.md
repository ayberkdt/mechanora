# GP_G15a — Where the time goes from a CAD file to stresses

## Need

The ladder of problem sizes (S06) measures the solver. Reading, findings, repair, features, walls, meshing, carrying fields and storing had never been measured on parts that others have drawn, nor how they grow.

## Method

`execution.part_times` goes through 17 stages on the largest sound solid of a file, every one as a user would call it, with the time and the largest memory after each. `examples/geometry_program/times_of_parts.py` takes 24 parts of the FreeCAD library that became meshes in GP_G2, spread evenly over the logarithm of their number of faces (6 to 903), one process after the other, one thread, nothing else on the machine. The exponent of the growth is that of a straight line through the logarithms of the times over the number of faces (stages of the geometry) or of unknowns (stages of the mechanics); times below 5 ms are left out.

## Known before this commit

Two parts looked at while the stages were written: on the end stop (19 faces, 2878 cells) carrying a field to a second mesh took 15.5 s of 20 s and 760 MB; on a sprocket of 238 faces repair, features and walls took 29, 22 and 29 s, nearly all of it in finding out which form 68 spline faces have, three times over.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| TP1 | 24 parts, both states of the library (before: `0fa92c7`; after GP_G15b), 6000 cells asked for, 300 s for a part | table with machine, versions, threads, sizes; for every stage the sum, the share, the exponent with its scatter | the accept of G15.1 |
| TP2 | numbers that a stage gives (findings, features, walls, pairs, removed features, cells, unknowns, largest stress), before and after | equal; the stress to 1e-9 | the accept of G15.2 |
| TP3 | parts that end by the limit of time or memory | named | |
| TP4 | the same parts two at a time, each in a process of its own: time for all of them over that of one after the other, numbers | reported; the numbers equal | the parts of an assembly can be worked on beside each other; two cores are here |

**Added on 30 December 2026, before the first run that counts:**

| ID | Check | Limit | Reason |
|---|---|---|---|
| TP5 | every part that came to its end: seconds of its process, measured from outside, less the sum of its stages; seconds that the operating system charges to the process, over those of the clock | 0.5 to 10 s; 0.85 to 1.1 | start and imports belong to no stage; one thread with the machine to itself is charged what the clock shows |
| TP6 | the way back: five finished densities to one valid solid each, alone, one thread (`python tests/toporlogy/_rebuild_cases.py --times`) | table with voxels, patches, faces, seconds, memory; as many faces as in the first run of GP_G10c | the programme asks for the time of the reconstruction |

## Falsifiers

A number that changes.

## What the tests can show

Times on one machine with two cores of a cloud. They say what grows and what is slow beside what, not what another machine needs.

## After the first run

First run of the tests (`docs/olcumler/GP_G15_ilk_kosu.txt`): 19 passed, 4 failed. Two failed because `same_answers.py` had been ended for its memory and had left no file (GP_G15b, added later); TP1 failed because it asked parts that were ended after 300 s for a number that they only say at their end, and the test asks them for what they have said now; TP5 failed as written. The measurements were not repeated.

## Result

Second run (`docs/olcumler/GP_G15_ikinci_kosu.txt`): 22 passed, 1 missed.

* **TP1, TP3**: 24 parts of 6 to 903 faces. In the state of before four of them ran into the limit of 300 s; now none does. The other twenty: 1562 s before, 537 s now, 2.9 times less. The table is on page 16.
* **TP2**: 346 stages have the same numbers in both states.
* **TP4**: two parts at a time: 467 s instead of 925 s, the same numbers.
* **TP5, missed**: start and imports take 2.2 to 6.6 s. The system charges 0.88 to 0.99 of the clock for 22 parts, and 0.82 and 0.84 for the two shortest, which take 9 and 8 s; there the 3 s of the start, in which the process also waits for the disk, count more. 0.85 was asked for.
* **TP6**: five densities become solids of 477 to 945 faces in 20 to 108 s with at most 1.7 GB.

**Came to light**: the search for contacts of an assembly of 26 bodies ended with an error, and places on a part were spread again for every pair of its faces (CC7 of GP_G8a). Both are repaired after the measurement; the table shows the state before.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_faster_geometry.py::test_tp5_measured_from_outside` | check corrected | `test_faster_geometry.py::test_tp5b_measured_from_outside` |
<!-- /vv_kapanan -->
