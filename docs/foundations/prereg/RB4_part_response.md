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
