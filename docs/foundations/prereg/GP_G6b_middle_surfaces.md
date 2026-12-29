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
