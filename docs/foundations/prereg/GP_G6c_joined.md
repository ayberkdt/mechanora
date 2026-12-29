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
