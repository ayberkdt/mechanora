# GP_G3b: how faces meet, and faces that are found again

Geometry programme, tasks G4.1 and G3.3. Branch `geometry/program`. Code: `toporlogy.cad` (`fitting`, `adjacency`, `identity`).

## Need

A load on "face 7" moves without a word when a dimension changes and the kernel counts differently. Features (G4), middle surfaces (G6) and faces that are found again need the same thing first: which faces meet at which angle, and which spline is really a cylinder.

## Method

* `adjacency.py`: the angle of the material at three places of every edge from the normals and the direction of travel; convex, concave, smooth or mixed.
* `fitting.py`: plane, ball, cylinder, cone and ring through points with normals. The start needs no guess (normals give it linearly), the end is least squares on the distances.
* `identity.py`: likeness of faces by kind, side of the material, direction, size, radius, place in the box, borders and neighbours, mixed with that of the neighbours four times; the best assignment of all faces at once; then five conditions, any of which refuses. FreeCAD's own names decide where they are given.

The rule is one-sided: a wrong face is worse than none. Nothing is bound that is not `found`.

## Sources

Axis of a surface of revolution from its normals: Pottmann and Randrup 1998 (**not read**, from memory; derived in the module). That a hybrid of names and geometry is needed is common knowledge since Kripac 1997 and Capoyleas, Chen and Hoffmann 1996 (**not read**); nothing of theirs is used.

## Known before this commit

Angles were printed for fourteen parts (90° at boxes, 105.945396° and 74.054604° at the frustum, 180° at roundings; varying along the edges of the crossed rods). A plate with a cylinder, a cone and a ring turned into splines was recognised to 1e-15. `identity.py` was written and **not run**; its three thresholds (likeness ratio 3, least likeness 1e-3, 40 % of the way to the twin) are guesses made before any trial.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| AD1 | angles at the edges of box, frustum, cone, elliptic prism, tube against closed forms, for the parts and for their complements in a block (inner corners) | 1e-9 rad | our normals are formulas |
| AD2 | kinds: a bracket with inner corner, roundings of both kinds and a hole; numbers of convex, concave and smooth edges | those by construction | |
| AD3 | planes, balls, cylinders, cones and rings, 40 random ones each: sixty points on random pieces that cover at least a tenth of the way round, made into splines by the kernel or given as points | kind right; axis, radius, tip, angle 1e-7 relative | least squares without noise |
| AD4 | the same points with noise of 1e-3 of the size: the fit leaves the noise and no more; a surface that is none of the five is not called one | rms at most 1.1 × noise; none | |
| ID1 | six drawings with 100 random sets of dimensions each (600 changes, about 7000 faces with a known role): wrong faces | **none** | the point of the task |
| ID1 | faces that are found | reported by drawing | how useful the rule is |
| ID2 | a face that is cut in two by a slot; two faces that grow together when a step disappears; a face that disappears; a hole that is filled | never `found` | the binding must be refused |
| ID3 | a new hole in a loaded face: the face is found (its surface carries as many faces as before) | found | the load stays where it was |
| ID4 | two equal holes that come near each other's old places | `ambiguous`, never the other one | |
| ID5 | the bracket of FreeCAD, 30 random sets of values, by FreeCAD's names: wrong faces; found | none; all | names do not depend on dimensions |
| ID5 | names and geometry that disagree; a name that is gone | `disputed`; not `found` | |
| ID6 | memory written and read: the same answers; roles that do not exist | equal; named errors | |

## Falsifiers

One wrong face in ID1 or ID5.

## What the tests can show

That no wrong face came out for the drawings here, in changes of dimensions that keep the kind of part. Not a bound for all parts. Two equal holes that change places exactly cannot be told apart by any rule on the shape.
