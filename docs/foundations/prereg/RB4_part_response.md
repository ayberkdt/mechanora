# RB4 — the response of a part itself, over a whole band, enclosed (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `research/certified-band-gaps`. Production code: `solvers/moment_bounds.py`, `fem/pixel_response.py` (new), `fem/resonance.py` (`over_scatter`, taken out of `scattered_peak`). Tests: `tests/toporlogy/test_part_response.py`. Proofs: `research/02_certified_peaks/THEORY.md`.

## Need

DY12 and DY13 prove the largest response of a *mesh* in a band: nothing is missed between samples, and the truncation of the modes is bounded. The mesh itself is left: near a light resonance its error moves the peak, and the response at a given frequency can be off by any factor. For a requirement the part is asked, not its mesh.

## Method

* **Two solutions enclose the undamped response** at any frequency between two resonances, conforming elements from below and the bounding pencil of RB1 from above, as long as both count the same number of natural frequencies below it (Theorem 6: a count with a rank-one change).
* **A linear programme** turns these values at a few points, the enclosures of the natural frequencies and the sign of the modal weights into bounds of the damped response for every frequency of a piece of the band, all modes included (Theorem 7), with a certificate that does not trust the solver. Pieces are halved until the bounds meet.
* **From below** by the weight of a group of modes at its own resonance, and by polygons that do not contain zero.

**Considered and not used:** residual estimates for the damped problem (the stability constant is 1/η: useless for η = 0.001); eigenvectors with error bounds (a theorem with the gap to the next frequency for every mode; the programme does without a single vector); sampling the response of a fine mesh (proves nothing).

**Limits:** pixels; loads constant in a pixel or on a side; one loss factor or ratio for all modes; the work of a load, not the motion of a point.

## Known before this commit

While the modules were written the rod of PR1 was computed with 4, 8 and 16 pixels at 7 frequencies, and the 36 cases of PR4 were run twice: with a first version that added the absolute values of all modes the bounds were up to 1.56 of the peak in a band without resonance, with polygons all cases lie between 0.98 and 1.02. A programme like that of PR3 was tried on 49 made-up spectra: 1.0001 to 1.0015 of the sum. The cantilever of PR6 with a loss factor of 0.02 was run on the grids 2 and 4 at both resonances (upper over lower 1.002 to 1.04) and its undamped response at four frequencies on three grids. **Not run before this commit:** the test file, body forces, masks, holes, two laws, space, the noisy solver, polygons against the exact response, the scatter, refusals.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| PR1 | undamped rod at ten frequencies up to the third resonance against tan(kL)/(Ek), 8, 16, 32 pixels | enclosed; order at least 3.5 | the claim; fourth order |
| PR2 | cantilever, plate with a hole on two feet, sandwich of two laws, bar in space; forces on sides, in the volume, moving base; static, between and above resonances; three grids | all lower bounds below all upper ones; the distance falls, at the last step to 0.6 or less; the static value of 1024 4-node elements within 1 % and not above | the claim; corners give an order near one; they are conforming and stiffer |
| PR3 | 150 spectra of 30 lines, random damping and pieces, against the sum itself; 30 with a solver that returns coefficients with 10 % noise | never below; median excess at most 1 % | the claim; the point of the certificate; the values are known to 1e-4 |
| PR4 | rod with a loss factor of 0.02 and 0.002 and a ratio of 0.01, three kinds of response, four bands with 1, 2, 0, 2 resonances, against the exact response on 18 000 frequencies | enclosed; upper bound at most 1.05 of the lower one | the claim; seen 1.02 |
| PR5 | 24 random pieces, 41 frequencies each: the exact response against its polygon | inside; the farthest point in the median at most 1.1 of the largest value | the claim; 16 sides |
| PR6 | cantilever, force at the tip and base to tip, two resonances, three grids; peaks of 4-node elements with modes | the enclosures have a common point; at most 5 % wide on the two finer grids; 8 x 2 elements outside, 64 x 16 within 1 % | the claim; the need |
| PR7 | rod with 0.9 to 1.1 times its modulus against 41 moduli and 3000 frequencies | enclosed; at most 5 % above | the claim |
| PR8 | refusals: damping, bands, loose parts, parts that hang on corners, loads without material, a frequency too near to a resonance | messages | wrong input gives numbers that look right |

## Result

First run (`docs/olcumler/rb4_ilk_kosu.txt`): 5 passed, 5 failed. Last run: 13 passed (the checks of RB5 included), `rb4_son_kosu.txt`; the numbers of the table are from there. One of the failures was a defect of the new code, one a refusal with the wrong words, three were mistakes of the test file. No enclosure was violated by a correct reference.

**Defect.** The programme was solved on a fixed grid with 9 points in a group of frequencies and 96 above the last one. A measure whose lines lie between the points then need not satisfy the known values, the programme has no finite optimum, and the fallback was a bound up to 8 times too large (right, but useless); with the noisy solver the module stopped with an error. The grid follows the poles now and conditions that are violated are added until none is left.

**A second weakness, found by experiment P1** (`research/02_certified_peaks/RESULTS.md`) after the slice was closed. The grid had cells of 1/20 of the distance to the next pole. Between its points the conditions were violated by some 1e-4, and the certificate paid for this with the static response of the load. That is nothing for a strong mode and everything for a weak one: for a mode with a few hundred-thousandths of the weight of the first the bound was up to ten times larger than the data allow. The cells are 1/200 now, HiGHS is asked again with other tolerances when it gives up on a programme, the conditions that one programme needed are the first ones of the next, 1.3 programmes on average, and two more points stand close to every group of frequencies. In P1 the bound fell from 1.24 to 0.57 with one pixel an element and from 1.23 to 0.31 with four.

| ID | Measured | Verdict |
|---|---|---|
| PR1 | enclosed; order 3.78 to 4.00 | **missed as registered**: at half the first resonance the distance with 32 pixels is 2e-9 of the value, the margin for rounding, and the "order" 2.1. The order is taken where the distance exceeds 3e-8 |
| PR2 | in all cases the lower bounds of three grids lie below the upper ones. Largest distances, relative: cantilever 9.3, 1.8, 0.48 %; plate with a hole on two feet 74, 31, 14 %; sandwich 3.1, 1.1, 0.40 %; bar in space with 3, 24, 81 voxels 131, 28, 12 %. Static value of the cantilever 267.19 to 267.35, 1024 4-node elements 266.59 | passed |
| PR3 | 1.0e-4 to 4.8e-3 above the sum, median 1.2e-4; with a noisy solver never below, median 29 % above | defect, see above; and in the first version of the test the piece could reach into the range where nothing is known, which `part_peak` excludes |
| PR4 | lower bound 0 to 0.67 % below, upper one 0.0001 to 1.9 % above the exact peak, 11 to 43 points; loss factor 0.002: 0 to 0.01 % and 0.0001 to 1.4 % | reference repaired for damping ratios: it divided by zero on a resonance |
| PR5 | inside in all 24 pieces; farthest point 1.000 to 1.12 of the largest value, median 1.000 | passed |
| PR6 | upper over lower − 1 at the first and second resonance: force at the tip 0.84 and 5.1, 0.34 and 1.9, 0.18 and 1.1 %; base to tip 9.9 and 21, 2.4 and 4.6, 1.5 and 1.5 %. First peak 12 865 to 12 888; 8 x 2 4-node elements 11 401, 64 x 16 give 12 840 | a wrong attribute name in the test |
| PR7 | 0.25 % above, 0.006 % below; worst modulus 0.9, 6.3 to 6.6 times the nominal peak | passed |
| PR8 | messages | too many modes for the grid gave the message of the eigenvalue solver |

**After a second reading of the module** two things were changed, no number of the table: every solution now compares the counts of the two pencils from its own factorisation, which is the condition of Theorem 6 word for word (before, the counts followed from the enclosures of the frequencies), and a load that moves nothing is refused.

**What it says.** Sixteen pixels along a rod and 11 to 43 solutions of a real system prove the peak of the part within 2 %, for every frequency of the band, all modes and any light damping; the work does not grow when the damping falls. The error of the same number of 4-node elements at the first peak of a cantilever is 11 %.

**What it does not say.** With corners the enclosures close slowly (PR2, plate on two feet: factor 2.2 a halving). Where two modes of close frequency carry the load the lower bound loses up to the number of modes in the group.
