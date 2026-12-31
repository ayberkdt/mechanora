# GP_G8a: assemblies, their mass, and which faces may touch

Geometry programme, tasks G8.1 and G8.2. Branch `geometry/program`. Code: `toporlogy.cad.assembly`, `toporlogy.cad.contacts`, `toporlogy.cad.nearness`.

## Need

Assemblies with levels, instances and places exist since G2; their mass was tested through files only. Which faces of two parts may touch nobody looked for.

## Method

Boxes of instances swept along the longest direction, boxes of faces, then the kernel's distance for each pair of faces that is left. Planes that face each other and cylinders about one axis get their gap by formula, others at 200 places spread over the smaller face. The area of two planes is that of the figure they share.

## Sources

None.

## Known before this commit

The module was written and not run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| AS1 | 20 assemblies by lot with three levels, places turned at random, two materials: mass, centre, inertia against sums of closed forms written in the test; each part stored once | 1e-9 | closed forms |
| CC1 | 60 pairs of blocks by lot, turned in space, gap from −0.3 to 0.4 and exactly 0: gap, shared area, shared volume | 1e-9 mm; 1e-6 of the area and volume | closed forms |
| CC2 | 40 shafts in bores, play from −0.05 to 0.2, axes apart: gap is the play less the distance of the axes; area counted | 1e-9; four standard errors | closed forms |
| CC3 | two plates with a bolt, its head and a nut: every planted contact found, the bolt recognised with its two holes, nothing invented | all | the use |
| CC4 | a ball and a roller on a plate, above it and in it | 1e-9 mm, no area claimed | point and line contact |
| CC5 | neighbours whose faces lie side by side in one plane, parts that touch along an edge only, parts farther away than asked | no candidate | nothing may be invented |
| CC6 | the sweep of the boxes against all pairs, 300 boxes | the same pairs | nothing may be missed |

## Falsifiers

A planted contact that is not found. A candidate for faces that do not look at each other.

## What the tests can show

That contacts of planes, cylinders and balls are found with their gap. Not contacts of free surfaces that touch in several places at once, and never what holds the parts together.

## Result

**First run (`docs/olcumler/GP_G8a_ilk_kosu.txt`): 8 of 8 passed.** Gaps of 60 pairs of blocks and 40 shafts by formula to 1e-9; counted areas of shafts within 0.7 standard errors; every contact of the bolted joint, the bolt with its three bores and its head, nothing else. 64 bricks gave their 112 joints in 41 s, because places were spread over planes that cannot face each other; pairs of planes are now judged by their normals first (2.1 s, second run `GP_G8a_ikinci_kosu.txt`, the same results).

**Not shown**: free surfaces that touch in several places; assemblies of thousands of parts.

## Added later

| ID | Check | Limit | Reason |
|---|---|---|---|
| CC7 | a face that gets no triangles: places on it, contacts of the part; how often places are spread over a part | its centre; the search goes on; once | an assembly of the FreeCAD library (Reespirator23, 26 bodies) ended the search with an error (found by GP_G15a, 30 December 2026) |

Met. The nine to 92 candidates of four foreign assemblies are those of before, digit for digit; that assembly has 91.
