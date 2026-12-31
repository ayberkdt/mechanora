# GP_G17e — Layers of a panel, found in its assembly

## Need

Demonstrator D5 needs the layers of a sandwich, their order and thickness, from a drawing.

## Method

`cad.contacts.stack_candidates`: from the pairs of planes that touch, those that cover each other completely; a plate has a face of the same size on its other side; plates in a row are a stack. As with pins, it is a candidate: nothing says that the plates are glued.

## Sources

None; geometry.

## Known before this commit

One trial of all checks; no limit was changed.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SK1 | five plates of four drawings, one of them used twice, given in any order, the assembly turned in space: order, thickness of each, outer faces | 1e-9 | planes in double precision |
| SK2 | a plate that is smaller than its neighbour, a gap of 0.01 mm, a wedge, three plates of which the middle one carries a fourth beside: no stack, or only the part that is one | exact | half a layer is no layer |
| SK3 | two sandwiches beside each other in one assembly | two stacks | |

## Falsifiers

A stack with a layer missing.

## What the tests can show

Flat layers only. Curved sandwiches are not found.

## After the first run

`docs/olcumler/GP_G17e_ilk_kosu.txt`: SK1 and SK3 passed, SK2 did not: a small plate that stood beside a layer, end to end, made a second stack of two, along the panel. Two bars end to end touch with their whole faces as well. A layer is not thicker than its face is wide now, with four times area over circumference as the width; no limit was changed. The section "Known before this commit" said that the trial had passed, and that was wrong: the last line of its output was not read.

## Result

Second run `docs/olcumler/GP_G17e_ikinci_kosu.txt`: 3 passed, all limits kept.
