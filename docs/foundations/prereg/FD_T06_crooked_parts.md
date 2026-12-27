# T06, first part: how much a part carries that is not as straight as its drawing

Part of task T06 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP04_Structural_Mechanics.md`, gate G2. Base commit `8929e6d`.

## Need

T05 gives the factor at which a straight elastic part buckles, and says that this is not the load at which a real one breaks down. An analysis file has no way to find that one. The library can do it on the grid (`fem.imperfect`) and for panels of shells (`optimization.imperfect_panel`), not for a part on a general mesh. The pieces are there since T02, S04 and T05: histories with large displacements and laws that yield, which end at a limit load, and buckling shapes.

## Method

- `imperfection: [{case, held, shape, size}]` moves the nodes of the drawn mesh by a buckling shape; `size` is the way of the place that moves most, its sign is defined. The places of the file are looked up on the drawing (`OnMesh.drawn`), everything else is calculated on the crooked part, which is free of stress.
- The history starts there. Where it ends, the page says how much faster the displacements grow than at the start: more than ten times is called a limit load, less is not.
- No arc length: a history under loads ends at the first limit load and does not show the way behind it.

## Known before this commit

`examples/analysis/crooked_strut.yaml` was run and passes. No test was run.

## Checks

`tests/toporlogy/test_crooked_parts.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| PF1 | Column with a deviation of 0.1 % of its length to either side at 0.5, 0.8 and 0.9 of its buckling load: way of the end over w0 q/(1 − q) | 1 % | first-order theory of the same shape; squares of the slope are below 1e-3 |
| PF2 | Sine arch 200 × 2 with a rise of 1.3 thicknesses: last load of the history over the largest load of the symmetric path in closed form | 5 % | the plan; the arch turns about single nodes, which a solid feels |
| PF2 | The same with a rise of 4 thicknesses and a deviation of 0.002, 0.008 and 0.032 thicknesses: the first carries the load at which the thrust is the second Euler load | 0.95 to 1.01 | the plan; from below, since it is crooked |
| PF2 | What is missing to that load grows with the deviation to the power 2/3 | 10 % of the power | law for a structure that tips over to either side (Koiter), three sizes with the ratio 4 |
| PF3 | Metal column: first plastic strain over the load after Perry (P/A + P w0/(1 − P/P_E)/W = yield stress); what it carries | 5 %; between that load and the smaller one of yield load and Euler's | points of the cells lie inside, not at the edge; bounds that hold for every such column |
| PF4 | CalculiX, the same crooked column with large displacements, T6 and Q4, at 0.9 of its buckling load | 1e-5 | seven digits; the same cells |
| PF5 | File: the factor, where the history ends (between 0.7 and 1 of Euler's load), the words for it, the page, places on the drawing; a straight part does not leave its line; two deviations; 9 wrong files | as said | what a user sees |
| PF6 | Moving a mesh: size, sign, sets, refusals | 1e-8 | definition |
| PF7 | The example | PASS | as seen before |

Before and after: `results.json` of the sixteen examples that exist; the message of a history that ends (T02) changes.

**Falsifiers.** PF2 with the same load for all three deviations, or above 1.05. PF4 above 1e-3.

**What the tests can show.** Closed forms of flat arches and columns derived here, and an independent program. No measured part: a deviation in the first buckling shape is a guess about the worst one, not a fact about a real part.

## Not here

Measured shapes from a file, stresses from making the part, arc length and what comes after the limit load, other branches, thin shells against published tests (C04 comes first).

## Result

First run (`docs/olcumler/fd_t06_ilk_kosu.txt`): 10 of 11 passed; the one that failed asked for the wrong sum of two deviations. Final run: 11 passed. **No limit was missed**; PF1 to PF4 had not been calculated before.

| ID | Measured | Verdict |
|---|---|---|
| PF1 | −0.05, −0.01, +0.03 %, the same to both sides | met |
| PF2 | snaps at 0.990 of the closed form; tips over at 0.971, 0.951, 0.902 with the three deviations; power 0.654 for 0.667 | met |
| PF3 | first plastic strain at 1.015 times Perry's load (between 1.00 and 1.015, the steps are no finer); carries 1.0175 times that load, 86 % of Euler's | met |
| PF4 | T6 1.5e-7, Q4 1.7e-7, with 4.5 mm sideways at a length of 200 mm | met |
| PF5 to PF7 | as said; the strut of the file ends at 1.08 of 1.15 | met |

The other numbers of the fourteen older examples are the same; two of them have a new entry with the factors of their loads at the end.

**State.** A file can now ask what a crooked part of a metal that yields carries: 86 % of the buckling load of the straight one in PF3. **T06 stays PARTIAL:** no arc length on parts (the way behind the first limit load is not seen), no measured deviations, no stresses from the making of the part, no comparison of a thin shell with a published collapse load.
