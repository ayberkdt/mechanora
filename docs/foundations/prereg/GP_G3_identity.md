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
| AD2 | kinds: a bracket with inner corner, roundings of both kinds and a hole; numbers of convex, concave and smooth edges | those by construction | counted by hand |
| AD3 | planes, balls, cylinders, cones and rings, 40 random ones each: sixty points on random pieces that cover at least a tenth of the way round, made into splines by the kernel or given as points | kind right; axis, radius, tip, angle 1e-7 relative | least squares without noise |
| AD4 | the same points with noise of 1e-3 of the size: the fit leaves the noise and no more; a surface that is none of the five is not called one | rms at most 1.1 × noise; none | a fit of six numbers to sixty points takes a part of the noise with it; a tenth is the spread of such a small sample |
| ID1 | six drawings with 100 random sets of dimensions each (600 changes, about 7000 faces with a known role): wrong faces | **none** | the point of the task |
| ID1 | faces that are found | reported by drawing | how useful the rule is |
| ID2 | a face that is cut in two by a slot; two faces that grow together when a step disappears; a face that disappears; a hole that is filled | never `found` | the binding must be refused |
| ID3 | a new hole in a loaded face: the face is found (its surface carries as many faces as before) | found | the load stays where it was |
| ID4 | two equal holes that come near each other's old places | `ambiguous`, never the other one | nothing in the shape tells them apart |
| ID5 | the bracket of FreeCAD, 30 random sets of values, by FreeCAD's names: wrong faces; found | none; all | names do not depend on dimensions |
| ID5 | names and geometry that disagree; a name that is gone | `disputed`; not `found` | two sources that contradict each other are no answer |
| ID6 | memory written and read: the same answers; roles that do not exist | equal; named errors | the same input |

(The reasons of AD2, AD4, ID4, ID5, ID6 were written on 29 December 2026, after the first run; no limit was changed.)

## Falsifiers

One wrong face in ID1 or ID5.

## What the tests can show

That no wrong face came out for the drawings here, in changes of dimensions that keep the kind of part. Not a bound for all parts. Two equal holes that change places exactly cannot be told apart by any rule on the shape.

## Result

**First run (`docs/olcumler/GP_G3b_ilk_kosu.txt`): 17 passed, 3 failed.**

* **ID1: no wrong face** in 600 random changes of six drawings; 6216 of 6700 faces found, the rest refused as `ambiguous`: plate with four holes 892 of 1000, angle bracket 1000 of 1200, stepped shaft 787 of 800, channel with a rib 1037 of 1200, housing 1700 of 1700, five sides 800 of 800.
* ID4 and ID6 failed on faces that were **refused** and should have been found: the two flat feet of the angle bracket look the same but for their place, and the condition "any other face is three times less alike" refused both although neither had moved. The condition was meant for faces that differ; for twins only the way that a face moved says anything.
* AD1 failed on the test itself: the block that was to surround the parts did not surround the largest one, so its complement had other edges.

**What was changed.** The rule, not a limit: twins are left out of the comparison of likeness and are held apart by the 40 % rule alone, which was in place before. The three thresholds are the ones registered. Because a rule was changed after a run, ID1 was repeated with new seeds, and two drawings were made after the change (a flange with twelve holes on two circles, a slotted tee).

**Second run (`GP_G3b_ikinci_kosu.txt`): 22 passed.**

| Drawing | asked | found | wrong |
|---|---|---|---|
| plate with four holes | 1000 | 952 | 0 |
| angle bracket | 1200 | 1196 | 0 |
| stepped shaft | 800 | 786 | 0 |
| channel with a rib | 1200 | 1101 | 0 |
| housing | 1700 | 1700 | 0 |
| five sides | 800 | 800 | 0 |
| flange (made afterwards) | 1400 | 1129 | 0 |
| slotted tee (made afterwards) | 1700 | 1700 | 0 |

No wrong face in 9800 questions. If the questions were independent, which they are not (a drawing asks about all its faces at once), the share of wrong ones would be below 3/9800 = 3·10⁻⁴ with 95 % confidence. **The honest unit is the change of a drawing: none of 800, below 0.4 %.** By FreeCAD's names all faces of thirty random brackets were found and none was wrong.

Angles, kinds and forms: all limits kept (AD1 1e-9 rad, AD3 1e-7).

**What it does not do.** Two equal holes that change places cannot be told apart by shape. One hole of a ring of equal ones is refused when it moves by more than 40 % of the way to the next, which is why the flange has the lowest share. Changes of the kind of a part (a rib that is added, a wall that is taken away) were tried in seven constructed cases only (ID2, ID3).
