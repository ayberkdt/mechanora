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
