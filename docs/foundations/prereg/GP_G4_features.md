# GP_G4: features, walls, patterns and what they may mean

Geometry programme, tasks G4.2 to G4.5. Branch `geometry/program`. Code: `toporlogy.cad` (`sheets`, `features`, `walls`, `patterns`, `suggestions`).

## Need

Leaving details out (G5), middle surfaces (G6), cell sizes (G7), contact candidates (G8) and the reconstruction of a design (G10) all ask the same questions: which faces are one hole, how deep is it, where is the part thin, what repeats. Nothing in the library answers them for a B-rep.

## Method

* `sheets.py`: faces of one surface that run into each other become one sheet with closed borders. Whether a border goes round an axis and whether it is an outer one follows from counting (turns about the axis, sign of the enclosed area). Roundings and chamfers are found first and stepped over.
* `features.py`: chains of surfaces about one axis (holes, shafts, bosses); openings behind inner borders (pockets, slots, windows); floors between two walls (grooves, notches); planes back to back on one face (ribs); plates that turn off from plates (flanges); inner shells (cavities).
* `walls.py`: rays into the material from places that are spread evenly over each face; the distance of parallel surfaces by formula.
* `patterns.py`: circles, arcs, grids and rows of equal features.
* `suggestions.py`: guesses as data, each with the features that it rests on.

**Confidence** is defined as a margin: the distance of the deciding proportion from the limit at which the name would change, as a share of the limit, at most 1; it is 1 where counting decides. It is not a probability and is not calibrated as one. The limits are words and not physics: countersink from 0.35 of the radius on, slot from length 3 × width on, flange from 1.3 × the neighbour's radius on, hollow section from length 1.5 × width and a quarter of the section on, thin from a reach of 5 × the thickness on.

## Sources

Reading features from a graph of faces with convex and concave edges: Kyprianou 1980; Joshi and Chang 1988 (**not read**, common knowledge of the field). ISO 273 for clearance holes (**not read**, from memory). The rules here are written from the need and are not theirs. Nothing here is new science.

## Known before this commit

Sixteen single features in a plate were tried and found with their sizes to 1e-15. Then parts with seeds 90000 and following, which the checks do not use: 8 plates (102 features found, none missed; 8 grooves reported that were two views of one notch, after which the notch became a feature of its own with one entry), 10 turned parts, 7 thin sections (the width of a hollow section depended on the frame and is now the largest distance across), 12 patterns. Walls of the fourteen known parts were printed; a cylinder in two halves gave a thickness of zero and is now its own back.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| FE1 | 200 random plates (seeds 0 to 199, about 2500 planted features of 17 kinds, turned and moved at random) with what looks like a feature and is none (half holes at the border, steps along a whole side): kind, through or not, direction, place, every size | all found, none that is not there, 1e-9 of the part | the rules count; the sizes are formulas |
| FE2 | 100 random turned parts (seeds 1000 to 1099): shaft or disc, steps, flanges, ring grooves, bores, hollow section | same | |
| FE3 | 7 kinds of thin sections, 15 each: flanges, ribs, grooves, pocket, hollow section; number and thickness of the thin walls | same; walls 1e-9 mm | |
| FE4 | 100 random patterns (seeds 3000 to 3099) with holes of other sizes between them: kind, number, pitches, radius, angle, centre, directions | all; 1e-9 of the part | |
| FE5 | the same plates with every surface as a spline (6), with no face more than a quarter round (12), written to STEP and read (12) | all found, none that is not there, 1e-7 | what CAD systems write |
| FE6 | rod, rounded block, half hole, rounded corner, boss, ball, ring: holes | none | "do not classify every cylindrical surface as a bolt hole" |
| FE6 | confidence of ten slots and countersinks on both sides of the limits | equal to its definition, 1e-9 | |
| FE7 | shells of a ball, a cone, a ring, tube, plate, rod: thickness; area; a wedge from 1 to 4 mm | 1e-9 mm; 4 standard errors; range within 0.3 mm | |
| FE8 | suggestions: a ring of 9 mm holes, one of 6.8 mm, a fork with a pin hole; the part afterwards | names, numbers and reasons as constructed; unchanged | |
| FE9 | 100 foreign parts drawn by lot from those of GP_G2 that arrive sound and have at most 600 faces: time, number of features and suggestions by kind; 40 features drawn by lot are judged by eye from pictures | reported, with every wrong one named | no truth exists for them |

Between kinds (FE1): a table of confusion is given if anything is found under another name.

## Falsifiers

A planted feature that is missed, or one that is not there, in FE1 to FE4.

## What the tests can show

That the rules are right for parts made of these kinds, one beside the other. Features that cut into each other are in the foreign parts only, and there nobody knows the truth but the eye.
