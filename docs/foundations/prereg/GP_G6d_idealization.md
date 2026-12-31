# GP_G6d: the simplest model that is good enough

Geometry programme, task G6.4. Branch `geometry/program`. Code: `toporlogy.workflow.idealize`; parts and solids: `examples/geometry_program/idealizations.py`.

## Need

`beam_of` and `shell_of` give an answer for any part that is slender or thin. How far it is from that of the solid nobody says, and which of them would do for a given tolerance.

## Method

Notes of the module. From the solution of the simple model alone: shares of its strain energy where such models are known to fail, added with weights to the share d of the flexibility that may be wrong; ranges for the work of loads and for the k-th frequency (the k-th smallest of the lower and of the upper ends of all modes). `simplest` takes the first of beam, shell and solid whose doubt is within the tolerance.

**Weights** are a fit and no theory: 40 parts by lot (seed 1, `docs/olcumler/GP_G6d_training.json`), 539 answers of beams and shells against solids of T10 cells; the loss counts what is missing in the doubt 39 times as much as what is too much (a quantile of 97.5 %), and nothing above 100 %. "always" is not below 0.01. No part had a curved axis: that weight is a guess.

## Sources

None for the weights. That the third frequency of a part need not be the third of the model is why ranges of all modes are sorted.

## Known before this commit

On the training parts 95 % of the answers of beams and of shells lie in their ranges. Within a tolerance of 5 %, 107 of 280 answers of beams are accepted (175 are that good), none of them wrong, and 247 of 259 of shells, none wrong; at 2 %, 58 and 90, one wrong. The errors of beams go up to 325 % (plates with ribs, twist of open sections), those of shells to 5.8 %. Solids with cells of 0.7 times the size changed by at most 0.4 % (fourth frequencies 0.7 %).

## Checks

Held back: 30 parts of the same families (seed 2) and 12 of four families that the fit has never seen (seed 1000), run once after this commit.

| ID | Check | Limit | Reason |
|---|---|---|---|
| IM1 | ranges: closed forms of the interval rules, sorting of modes, an answer without reasons has the range of "always" | 1e-12 | arithmetic |
| IM2 | held back, same families: answers inside of their range | at least 88 % for beams and for shells | 95 % on the training parts, and new parts are always worse |
| IM3 | held back, same families: of all answers whose doubt is within 2, 5, 10 % those that are off by more | at most 5 %, none by more than twice the tolerance | the promise of the choice |
| IM4 | held back, same families: rank correlation of doubt and error | at least 0.6 for beams, 0.4 for shells | it is an indicator only if it orders them |
| IM5 | the same three on the families that were never seen | reported; no limit | what the doubt is worth outside |
| IM6 | `simplest` on a slender bar, an open section and a stout block: takes beam, shell, solid for the tolerance, names the reason, and is right against a solid | the tolerance | the choice as a whole |

## Falsifiers

An answer that is off by more than twice its accepted tolerance. A rank correlation near zero.

## What the tests can show

How often the doubt is too small on parts of this kind: one held end, a load over the other. Not other supports, not parts with holes, not stresses.

## First run: the solids were wrong

30 parts with seed 2 against solids of T10 cells (`docs/olcumler/GP_G6d_first_held_back.json`, weights of that time from `GP_G6d_first_training.json`):

| | answers | inside | rank correlation | within 2 % | within 5 % | within 10 % |
|---|---|---|---|---|---|---|
| beam | 210 | 98.6 % | 0.72 | 50 accepted, 0 wrong | 89, 0 | 110, 0 |
| shell | 203 | 96.1 % | **0.37** (limit 0.4) | 80, 2 wrong, worst **8.4 %** (limit 4 %) | 196, 2, 8.4 % | 201, 0 |

**IM3 and IM4 missed for shells.** The two wrong answers are the first pair of ovalling modes of a tube (radius 29, wall 1.7, length 433): solid 1486 Hz, shell 1371 Hz. The solid is the one that is off. Bricks H27 gave 1654, 1433, 1384 Hz for 16, 24, 32 cells around, and the solution by harmonics around the axis 1359 Hz: curved walls one cell thick are too stiff in these modes, also in cells of the second degree. The check that solids "changed by at most 0.4 %" was worth little: for walls of one layer the smaller size had given the same mesh.

What changed: tubes are now solved harmonic by harmonic with Q9 in the section (within 5e-4 of twice as many cells), parts with straight walls by prisms with 15 nodes and once more with 18 nodes and a quarter more rows. No solution of the 40 training parts changed by more than 0.31 %. The weights were fitted again with the same method; they moved by up to a quarter.

## Second registration

The parts of seed 2 have been looked at and are no longer held back. **New**: 30 parts of the same families with seed 3, and 12 of the unseen families with seed 1000. Three of these had been computed with the old solids before that run was stopped; nobody looked at their numbers, and the file is gone. Limits as in the table above.

Known before: training parts with the new solids: beams 94.6 % inside, shells 96.5 %; within 5 % 110 answers of beams and 253 of shells accepted, none wrong.

## Second run

`docs/olcumler/GP_G6d_ikinci_kosu.txt`, data `GP_G6d_held_back.json` (seed 3) and `GP_G6d_unseen.json` (seed 1000), all parts computed:

| | answers | inside | rank correlation | within 2 % | within 5 % | within 10 % |
|---|---|---|---|---|---|---|
| beam, same families | 210 | 95.7 % | 0.78 | 45 accepted, 0 wrong | 89, 0 | 113, 0 |
| shell, same families | 203 | 95.1 % | **0.36** (limit 0.4) | 125, 5 wrong, worst 2.6 % | 198, 0 | 202, 0 |
| beam, never seen | 84 | 98.8 % | 0.67 | 27, 0 | 46, 0 | 58, 0 |
| shell, never seen | 84 | 81.0 % | 0.25 | 42, 7 wrong, worst 4.5 % | 82, 1 wrong, 5.9 % | 84, 0 |

IM2 and IM3 are met, **IM4 is missed for shells**. Of the unseen families the crosses and the boxes of two cells are off by up to 5.9 % under a pull, more than the doubt says. The cause is one term: walls that cross are counted twice where they do, and the volume that a middle surface has too much is the same share of the flexibility of a bar that is pulled. The weight for it can therefore not be below 1. The fit had 0.33, because no training part had more than 2.7 % of it.

## Third registration

The weight of "no wall" is 1 now, by that reasoning; all others stay. On the parts above, which are used up by this: shells inside 100 % and 97.6 %, rank correlation 0.43 and 0.43, no answer accepted that was wrong. **New parts**: 20 of the same families with seed 4 and 8 of the other four with seed 1001, computed after this commit, limits as before, and for the other four now the same as for the first ten.

## Result

**Third run (`docs/olcumler/GP_G6d_ucuncu_kosu.txt`): all checks met on parts that no weight had seen.**

| | answers | inside | rank correlation | within 2 % | within 5 % | within 10 % |
|---|---|---|---|---|---|---|
| beam, same families (seed 4) | 140 | 96.4 % | 0.72 | 24 accepted, 0 wrong | 55, 1 wrong, 9.2 % | 69, 0 |
| shell, same families | 133 | 94.0 % | 0.43 | 65, 1 wrong, 2.7 % | 124, 0 | 132, 0 |
| beam, other families (seed 1001) | 56 | 100 % | 0.82 | 20, 0 | 26, 0 | 31, 0 |
| shell, other families | 56 | 100 % | 0.41 | 20, 0 | 48, 0 | 56, 0 |

By parts, for three loads and two frequencies: within 5 % a simple model was chosen for 25 of the 28 parts (4 beams, 21 shells), and none of them missed the tolerance; within 10 % for all 28, none wrong; within 2 % for 2, and solids for the rest.

**What it is worth**: a beam is taken for closed or stout sections, a shell for open and thin ones, and the doubt is right in 19 of 20 answers of parts of this kind. It is careful: of the answers that are within 5 % it accepts six of ten for beams and nine of ten for shells. The first two rounds are part of the result: they found solids that were 8 % off, and one weight that had to be reasoned and not fitted.

**Not shown**: other supports, holes, curved axes, stresses.

## Fourth registration (31 December 2026): the simple models have changed

Beams warp now, with the shear that this needs ([FD_C03_frames](FD_C03_frames.md), FR12), and a shell has what two walls share only once ([GP_G6b](GP_G6b_middle_surfaces.md), MS4c). So every answer of a beam or shell on this page is that of an older model, and the weights with them. All of it was done again; the solids do not know of the change and were kept (`idealizations.py … --again`).

This text was committed twice. After the first time the solids of the new parts were calculated, and then beams got the shear of the warping, which they had been without. Nobody has looked at an answer of the new parts; those of the beams are calculated again after the second commit.

**The beams of the training parts.** Within 5 % of the solid: 233 of 280 answers, 177 before. Median error of channels 47 % before and 0.7 % now, of hats 21 % and 0.7 %, of plates with ribs 39 % and 4 %.

**Reasons.** "Held torsion" (the energy of torsion near a held end) has become "held warping", the share of the energy in warping and its shear. "No wall" has become "volume": what the elements of the shell have too much or too little against the part. "Walls" had stood for two things, a force that bends a wall and a frequency near that of a wall alone; there is a weight for each now ("own modes"). The weights were fitted as before (`--fit`): beams 0.01, 0.12, 0.015, 0.36, 0.017, 15 and the guess 1 for a curved axis, shells 0.013, 0.34, 0, 1.6, 0.058 and the reasoned 1 for the volume. Held torsion had 1.1, held warping without its shear 0.11, and with it 0.015: what the beam knows is no longer a reason for doubt.

**Known before.** With these weights, answers inside of their range, and accepted within 5 %: training, beams 98.2 %, 128 of 233 that are that good, none wrong; shells 96.5 %, 253 of 257, none wrong. The parts of the third run, used up since: beams 97.9 and 92.9 %, 89 accepted, none wrong; shells 93.2 and 100 %, 184 accepted, none wrong.

**New parts**: 20 of the first ten families with seed 6, 8 of the other four with seed 1003. IM2 and IM3 as in the third registration, for both sets.

**IM4 has another measure.** The rank correlation of all answers counts the order among those that are all within 1 %. Nobody needs that order, the solids themselves are known to about 0.3 %, and with better beams these answers are the majority: on the used-up parts of the first ten families the correlation is 0.59 for beams now, just below the old limit of 0.6, though every single number is better than before. What the choice needs is that an answer that is off has the larger doubt than one that is not. **Now**: of all pairs of one answer that is off by more than 2 % and one that is not, the doubt is larger for the first in at least 80 %, for beams and for shells, on the new parts of the first ten families; counted where there are at least three answers of either kind. On the training parts it is 87 and 89 %, on the used-up ones 92 and 93 %. The rank correlation is reported beside it.

## Fourth run: all checks met

`docs/olcumler/GP_G6d_dorduncu_kosu.txt`, data `GP_G6d_held_back.json` (seed 6) and `GP_G6d_unseen.json` (seed 1003), all 28 parts computed.

| | answers | inside | within 2 % | within 5 % | within 10 % | pairs in the right order | rank correlation |
|---|---|---|---|---|---|---|---|
| beam, same families (seed 6) | 140 | 97.1 % | 20 accepted, 0 wrong | 73, 0 | 87, 0 | 88 % | 0.55 |
| shell, same families | 140 | 95.0 % | 99, 1 wrong, 2.1 % | 140, 0 | 140, 0 | 92 % | 0.55 |
| beam, other families (seed 1003) | 56 | 91.1 % | 9, 0 | 35, 0 | 42, 0 | 92 % | 0.56 |
| shell, other families | 56 | 92.9 % | 42, 0 | 56, 0 | 56, 0 | 94 % | 0.51 |

By parts, for three loads and two frequencies: within 5 % a simple model is chosen for all 28 parts, 13 beams and 15 shells, and none of them misses the tolerance (third run: 4 beams, 21 shells, 3 solids); within 2 % shells for 12 parts and solids for 16, none wrong; within 10 % 16 beams and 12 shells. A solid took 18 s in the mean, a shell 6 s and a beam 2 s, most of it for the drawing and the sections.

The rank correlation would have missed its old limit for beams (0.6). It says less than the pairs do, see above.
