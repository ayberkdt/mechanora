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
