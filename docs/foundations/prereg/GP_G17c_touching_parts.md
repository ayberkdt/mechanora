# GP_G17c — An assembly whose parts touch and whose bolts are tightened

## Need

G8 finds the faces that may touch and the parts that are pins, and stops there: its model glues parts and calculates vibrations. A bolted joint (demonstrator D3) needs contact, friction and preload on the same drawing. Contact, friction and preload exist in `fem.mesh.touching`; nothing led from an assembly to them.

## Method

`workflow.touching_parts`: every part meshed once and put at all its places in one mesh, faces named after the instance; the candidates that the user names become contacts or glued faces; a bolt is cut across its shank between its seats, meshed with a common face, opened there and tightened. The finer of two faces is the slave.

## Sources

No new method. Contact: `fem.mesh.touching` (FD_T03). The joint of demonstrator E (FD_V08) as a body of revolution is the reference.

## Known before this commit

The cut bolt keeps its volume and has one connected mesh. Trials of all tests. The first draft of TP2 asked for 3 % in the shortening, with friction and the lower rim held in all directions; the reference holds it along the axis only, and with that corrected the two models came within 4 %. The rest is the sharp corner between head and shank: half a bolt alone, a linear problem, shortens by 0.01489, 0.01499, 0.01515, 0.01547 mm on cells of 3.4, 2.4, 1.8, 1.2 mm in space and by 0.01533, 0.01572, 0.01586, 0.01602 mm on cells of 1.6, 0.8, 0.5, 0.25 mm as a body of revolution, so both creep up with the first power of the size. The limit is 5 % for this reason, and both are without friction, which allows finer cells.

**The contact solution was slow** (98 s for this joint with friction, 1885 conditions): in every step of Newton's method two matrices with a few entries in every row were multiplied as full ones. They are sparse now: 38 s, the same tension to 1e-14 and the same shear force in the shank to 4e-9 of itself.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| TP1 | two blocks without lateral strain, two materials, meshes that do not fit, pressed: contact force, displacements against the closed form; pushed aside below the friction: sticks; glued instead: closed form; nothing named: the candidate is in the notes | 1e-9 | the cells hold the exact solution |
| TP2 | two round plates on one bolt, drawn in the CAD kernel, against demonstrator E's body of revolution, without friction: shortening of the tightened bolt; tension that a pull of 0.75 of the preload adds; forces under head, nut and between the plates; equilibrium of all | 5 %; 5 %; 1e-6; 1e-8 | another model of the same joint on other cells |
| TP3 | one drawing of a bolt in two places, one of them turned over: tension of each; shortening of both | 1e-9; 2 % | the mesh is not a mirror image |
| TP4 | a pin without seats, one bolt named twice, no friction or no material given, a name given twice: refused | refused | |

## Falsifiers

A bolt whose tension is not the one that was given; a candidate that disappears without a word.

## What the tests can show

That the way from the drawing to the contact model puts the right faces together. Threads, washers and yielding are not in the model.

## Result

First run `docs/olcumler/GP_G17c_ilk_kosu.txt`: 4 passed. Second run together with the older tests of contact, after the changes of the search for touching faces, `docs/olcumler/GP_G17c_ikinci_kosu.txt`: 64 passed, 6 registered misses of older records.

| | Found | |
|---|---|---|
| TP1 | contact force and displacements of the pressed blocks by the closed form; pushed aside they stick | met |
| TP2 | the tightened bolt shortens by 0.0451 mm, as a body of revolution by 0.0467 mm (−3.3 %); tension under the pull 18 474 and 18 483 N | met |
| TP3 | one drawing in two places: tension 8000.0 and 8000.0 N, shortening 0.024585 and 0.024575 mm | met |
| TP4 | refused with the reason | met |

## Added later

Sizes of cells at faces of a part (`plans`), needed by the second run of demonstrator D3 (GP_G17).

| ID | Check | Limit | Reason |
|---|---|---|---|
| TP5 | the blocks of TP1 with cells of 2 mm at one side of the lower one, glued by pressure: areas of the facets there; displacements against the closed form; a plan for a part that is not there, or for a bolt that is cut | at most those of cells of 2.6 mm; 1e-12 mm; refused | sizes are upper values; one strain everywhere |
