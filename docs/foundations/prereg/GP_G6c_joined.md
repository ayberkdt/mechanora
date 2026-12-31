# GP_G6c: solids, shells and beams in one model

Geometry programme, task G6.3. Branch `geometry/program`. Code: `toporlogy.fem.joined`, `toporlogy.cad.pieces`, `toporlogy.workflow.mixed`.

## Need

A lug on a thin plate, a bar between two blocks: one kind of model for the whole part is either wrong or wasteful. The library had solids, shells and frames as linear structures, and the mean motion of a face of a solid; it could not solve them together.

## Method

The unknowns of all parts stand side by side; connections are linear equations that are eliminated together with the supports, u = T z + u₀. The edge of a shell is the L2 projection of the solid's displacements on the motions of the edge, u + θ × r with its own shape functions; the place of a beam is the rigid motion nearest to a face or to a section of walls in the mean of squares. T transposed carries the forces, so that no connection does work. A part is cut by planes, each piece gets a model of its kind, and the cuts are joined.

## Sources

The transition by projection is standard practice (mortar methods, the RBE3 element of Nastran); the equations were derived here and no paper was followed.

## Known before this commit

A plate half solid and half shell: tension 6e-12, deflection 3e-5, sidewards 1.4e-3, frequencies 6e-4 against a solid, twist 1.1 %. A block with a plate, a block with a bar: within 0.8 %, frequencies within 0.6 %. A box tube, 120 mm of shells and 280 mm of beam: deflections 0.4 %, the third and fourth frequency 4 % and 2 % low; the notes say that the beam is short.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| JS1 | joined structures of every kind of connection, turned at random: what has to hold for every linear structure (`check_structure`), rigid motions among it | its own limits, 1e-9 of the stiffness | the acceptance criterion |
| JS2 | the force and moment of the supports against those of the loads; the connections do no work; the energy is half the work of the loads | 1e-10 | the acceptance criterion |
| JS3 | patches across an edge of shell on solid: tension, shear in the plane, bending and twist (Poisson ratio 0 for the last two), different meshes on the two sides | 1e-8 | the fields are in both spaces |
| JS4 | patches across the end of a beam on a solid and on a section of walls: tension, two bendings; the deflection of a cantilever under a force | 1e-8; 0.5 % | as JS3; shear is not in the spaces |
| JS5 | six new parts, cut and mixed, against solids: work of three loads, four frequencies | 1 % | the acceptance criterion |
| JS6 | springs between places with an arm, springs to the ground, masses, hinges | 1e-9 | closed forms |
| JS7 | pieces of parts turned at random: volumes, areas of the images of every face, names, both sides of the cuts | 1e-9 | they are the same faces |
| JS8 | what does not fit: a face beyond the wall, a part of an edge, names that are not there, two solids side by side | refused with the reason | |

## Falsifiers

A connection that adds energy. A mixed part beyond 1 % whose notes are empty.

## What the tests can show

That forces, moments and work pass, and that pieces in the right model give the answers of the whole solid for the lowest modes. Not the stresses at the joints: there each kind of connection leaves out what a solid would do over about one thickness.

## Result

**First run (`docs/olcumler/GP_G6c_ilk_kosu.txt`): 13 passed, 8 failed.**

* *Patches of a shell on a solid* (four): two causes. The shape functions of the edge have kinks at its nodes, and the points on the solid's facets integrated across them: forces between neighbours off by 1e-3. The facets are now cut at the nodes of the edge. And a wall that becomes thinner under tension was taken for something the edge can do; the projection knows this motion now and leaves it out. The test itself judged forces near the sides, where the stress of the field acts from outside; it now applies all loads and solves. All four pass to 1e-8.
* *Pipe in a hub*: equations fulfilled to 1.6e-10 only. The elimination dropped small coefficients (below 1e-10) of rows that it kept, and chose unknowns of the solid to follow. It keeps them now, and the unknowns of the shell or beam follow.
* *Beam on a solid*, *spring with an arm*: wrong expectations of the tests (the axis of the section; the blocks are not quite rigid, so the motion is measured from one end of the spring to the other).
* *I beam, second frequency −12 %, deflection −1.35 %*: **stays missed** (strict expected failure): the mode twists the open section, and the frame has no warping (as in GP_G6a). The notes name the piece.

**Found on the way**: the end of a beam that is cut at an angle, as at a plane through a bent bar, was taken for square; the axis started in a wrong direction (its radius came out as 30 instead of 90). `part_axis` now looks along sections parallel to the cap.

**Second run (`GP_G6c_ikinci_kosu.txt`): 43 passed, 2 expected failures** (the I beam, and the area of gmsh of GP_G6b). Mixed parts with 5000 to 55 000 unknowns against solids with 24 000 to 121 000: work of the loads within 0.90 %, four frequencies within 0.71 %.

## 31 December 2026: the I beam of JS5

Two causes, both removed; JS5 holds as registered, the largest difference is 0.5 %.

* *The second frequency (−12 %).* Beams warp now ([FD_C03_frames](FD_C03_frames.md), FR12), and the joints pass it on: `section(…, warping=ω)` and `warping_on_face` look for f ω next to the six motions of a rigid body, in the mean of squares over the section, with ω of the cross-section on a mesh. The bimoment goes back the same way, as stresses that balance themselves. JS9: the end of a channel under a torque, 100 of its 250 as walls or as a solid, turns by +0.2 and +0.01 % beside a single beam. Without passing the warping on it turns by 37 % too much.
* *The deflection (−1.35 %).* Not of the beam but of the shell: the strip of the web inside of the flange was there twice, see [GP_G6b](GP_G6b_middle_surfaces.md).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_workflow_mixed.py::test_js5_mixed_parts_against_solids[I beam]` | method fixed | itself |
<!-- /vv_kapanan -->
