# GP_G6b: middle surfaces and shells of thin parts

Geometry programme, task G6.1. Branch `geometry/program`. Code: `toporlogy.cad.middle`, `toporlogy.workflow.thin`, `cad_sheet` in `toporlogy.fem.mesh.cad`, the field `offset` of `toporlogy.core.laminate_section.LaminateSection`. The element is the existing `LaminatedShell`; no new element was written.

## Need

Solid cells through a wall of 1.5 mm cost ten to a hundred times the unknowns of a shell. The library had a layered shell element and no way from a CAD solid to it.

## Method

A pair of surfaces back to back with a middle by formula is a wall. Its middle, drawn beyond the part, is cut with the solid and with the middles of all other walls; a piece stays when from most of its places the two sides of its wall are seen above and below. Walls that go over into each other without an edge are cut there first, across the wall. Walls of different thickness with one common side share the middle of the thinnest and stand off it. The section of a shell with its laminate `offset` above the reference surface is TᵀCT with T: ε → ε + offset κ.

## Sources

The method was put together from textbook geometry; no paper was followed and none is claimed as read. Related published work (chordal axis, medial axis, face pairing in CAE preprocessors) is older than this code: nothing here is new.

## Known before this commit

The eighteen parts of `_thin_parts.py` were used while the code was written; all areas agreed with the closed forms to 5e-11. Trials of shells against solids: a plate, a tube, a cone, a stepped plate, a plate with a pad, a wedge, a bent sheet within 1.4 %; a tee panel within 1.9 %; an angle with legs of 10 to 13 thicknesses 3.5 %; a panel with ribs 15 high and 2 thick 2.9 %. The two last ones are named by the notes as not thin enough.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MS1 | eighteen parts at random places: area of the sheet, area of each thickness, length of the joints and of the free edges, share in no wall | 1e-6; the last 1e-4 | the acceptance criterion; the last is summed over triangles |
| MS2 | thickness, offset, normal and stretch at places of the wedge, the stepped tube, the cone | 1e-9 of the size | formulas |
| MS3 | an independent program sees the same faces of the sheet: number, area and centre | 1e-6 | gmsh reads the file that is written |
| MS4 | nine new parts with walls of at least 14 thicknesses: work of three loads and four frequencies, shell against solid | 2 % | the acceptance criterion |
| MS5 | what is not thin: a block and a square bar are refused or named; a wall of a free form is named; a part of thick and thin gives its rest | said | the acceptance criterion |
| MS6 | the same plate with its reference surface moved by one thickness: deflections, stresses, frequencies, thermal strain | 1e-9 | the same displacement fields |
| MS7 | pressure on a face, force on an edge, supports by the faces of the solid; faces that are on no side or edge | 1e-9 of the resultants; refused | closed forms |
| MS8 | 100 parts that others have drawn: outcome of each | no crash that is not an entry; explained volume at most 1.05 | reported, not judged by a share |

## Falsifiers

A sheet whose walls explain more than the volume of the part by more than their overlaps at joints. A part of MS4 beyond 2 % whose notes are empty.

## What the tests can show

That walls with a middle by formula are found, trimmed and joined, and that shells on them follow solids for bending, stretching and the lowest frequencies. Not the stress at joints, not free-form skins, not walls whose thickness jumps by more than three.

## Added after the first run

| ID | Check | Limit | Reason |
|---|---|---|---|
| MS4b | two more parts, a channel and a cross, held back until the joints were changed | 2 %, or up to 5 % when the notes name the part as not thin | the same question on parts that played no role in the change |
| MS10 | the zone in which a wall does not bend at a joint, formula against plane elasticity: nine corners, thirteen T joints, radii up to three thicknesses | 15 % of what the zone takes from the turn of the joint | a fit; the zone itself is a correction of a few per cent |

## Result

**First run (`docs/olcumler/GP_G6b_ilk_kosu.txt`): 26 passed, 9 failed.**

* *Tee panel (+2.1 %), hat (+2.7 %, −3.2 %)*: the solids were not converged. The deflection of the hat grew by 1.3 % from cells of 5 mm to 3 mm. The references are now sections drawn here and pushed along the part or turned about its axis; the limit stayed.
* *All parts with joints*: the middles of two walls meet inside of the solid, so the walls of a shell are longer by half the thickness of the other wall. Plane elasticity says how far such a wall does not bend: 0.12 thicknesses in a corner of equal walls, half the plate less 0.4 thicknesses for a web, 0.5 to 0.75 radii more with a round corner. The elements there are made stiffer by their share (`joint_zone`; MS10: 35 values within 11 %). Tee panel +1.1 → +0.5 %, hat +0.9 %.
* *Flanged pipe* (+9 % in the first run, +7.7 % against the better solid, +5.2 % with the zone) and *pocketed panel* under a force on its end wall (+47 % → +16 %): **stay missed** (strict expected failures). In the first the wall bends over √(R t) = 7 mm next to the flange, 3.5 thicknesses; in the second the wall stands between round corners of 2.5 thicknesses. The other loads and all frequencies of the panel are within 3.6 %.
* *Pressure*: it acts on the inner face. The shell now gets the pressure times the area of that face over the area of the sheet. The work of the load compares how far the inner face has moved with how far the middle has, 1.6 % apart by the exact solution of this tube; no shell knows the difference. For pressures the check now compares the displacements of the middle (+1.9 %); the work is printed (−3.3 %).
* *A plate that runs into a block*: its middle was drawn through the block. Walls now end where they meet a body that is no wall.
* *Offset section*: 3e-5 instead of 1e-9: the term that ties the rotation about the normal to the spin used the reference surface; it uses the middle of the laminate now.
* *Wrong expectations of the tests*: the part of the pocketed panel ends with a wall, not with an edge (supports and forces on the side of a wall were added); a name given to two faces; a block exactly at the limit of a thin wall; a cone with a sharp edge that looked like a thin wall of 17 mm² (such pairs are no longer named).
* *MS3, pipe tee*: gmsh integrates a face with a cut border to 3e-6. **Stays missed**, low risk: the area agrees with the closed form to 2e-11.

**Second run (`GP_G6b_ikinci_kosu.txt`) and the two corrections after it** (the inside of a bend is no missing corner; the block at the limit): 35 passed, 3 expected failures. The held-back channel: 1.7 % at most. The held-back cross, whose notes call it not thin: 2.4 %.

MS1: all eighteen parts at random places to 1e-10 or better. MS8 is reported in `docs/geometry_program/foreign_sheets.json` and in page 08.

## Added later: a spar seen from its edge (MS6)

Demonstrator D2 with a span of 2 m fell apart: its first frequencies came in pairs near zero. The upper and the lower side of the box lie back to back wherever a spar stands between them. This pair has the area of the two edges of the spars, 0.8 mm × 2 m each, and the root of its area is more than five times the height of the box as soon as the box is longer than 1.1 m. So it was taken for a thin wall of 10 mm, its middle cut the spars, and the skins lost their joints. The part said so in its notes ("no sheet for this wall", "bars, not walls"), but it was returned.

A pair counts as a wall now only if the material goes on for half a thickness to both sides at a fair share of its places, in four directions across it, which is the rule for bars (`BAR`) before anything is cut. MS6: boxes of 0.9, 1.6 and 3 m, six walls each, the area by hand to 1e-9, no notes; a plate only 7.5 times as wide as thick is still a wall. The other tests of this record and of GP_G6c give the same results (42 passed, 4 expected failures).

## 31 December 2026: what two walls share is there once (MS4c)

A web of a shell goes on to the middle of the plate that it stands on, so a strip of half the plate's thickness was there twice; and round inner corners were not there at all. In an I section 40 × 60 × 3 that is 2.2 % of the material and 3 % of the second moment. The elements of the web beside the joint now lose the mass of the strip and the force along it (not across), and get those of the corners, by their share of the strip, whatever their size (`LaminateSection.less`). Of two walls that cross, the thinner one gives way.

| | before | now |
|---|---|---|
| mass of I, T and + sections beside the part | +2.2, +1.9, +4.1 % | 1e-15 |
| I beam of JS5 pushed along the web, beside the solid | −1.35 % | −0.14 % |
| tee panel of MS4: work under x, y, z | up to 2.1 % | +0.1, +0.5, +0.1 % |

The guard in MS4 that compared the mass of the shell with that of its overlapping walls compares it with that of the part now, to 0.2 %. The two misses of MS4 have another cause and stay what they were (MS4b): where all of the bending is within a few thicknesses of a joint, two sheets are softer than a solid corner.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cad_middle.py::test_ms3_another_program_sees_the_same_sheet[pipe tee]` | finding | `test_cad_middle.py::test_ms3b_the_cut_tube_of_a_pipe_tee` |
| `test_workflow_thin.py::test_ms4_shells_against_solids[flanged pipe]` | finding | `test_workflow_thin.py::test_ms4b_what_a_shell_misses_beside_a_joint[flanged pipe-z-0.03-0.08]` |
| `test_workflow_thin.py::test_ms4_shells_against_solids[pocketed panel]` | finding | `test_workflow_thin.py::test_ms4b_what_a_shell_misses_beside_a_joint[pocketed panel-x-0.1-0.22]` |
<!-- /vv_kapanan -->
