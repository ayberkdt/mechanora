# RB3 — finite parts: natural frequencies from both sides, a band proven free, a peak under a scatter of the modulus (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `research/certified-band-gaps`. Production code: `fem/pixel_structure.py` (new), `fem/resonance.py` (`scattered_peak`). Tests: `tests/toporlogy/test_pixel_structure.py`. Foundation of the research line `research/02_certified_peaks`.

## Need

A requirement of the kind "no resonance between a and b" is checked with the frequencies of a mesh, which lie above those of the part. The excluded band of DY14 clears the band for the mesh. DY12 proves the largest response in a band, of the mesh and for one value of the modulus; a scatter of the modulus moves every resonance.

## Method

* **Counting.** Theorem 1 of `research/01_certified_band_gaps/THEORY.md` does not need periodicity. The bounding pencil of RB1 without phases, with the moments of the held sides taken out, bounds the number of frequencies below b from above; conforming elements bound the number below a from below. If the two agree, the band is free, after two factorisations.
* **Scatter.** With a loss factor that does not depend on the frequency, H(ω; s) = H(ω/√s; 1)/s for s times the modulus. The worst case over an interval of s and a band of ω is the larger one of two proven maxima of the nominal structure on a wider band (module notes).

**Considered and not used:** a sample of moduli (nothing is proven between them); an interval for the loss factor (the response of several modes need not fall when the loss grows; an enclosure with the loss as a second variable is a slice of its own); bounds of the response of the part itself, not of its mesh (they need an equilibrated answer to the load; the gate of line 2 names it).

**Limits:** pixels, linear, held sides on the box; one factor for the whole structure; the scattered peak is that of the mesh.

## Known before this commit

A membrane of 2 x 1 held all round and a cantilever of 4 x 1 were computed while the module was written: with 8 x 4 pixels 4e-4 to 5e-3 below and 2e-4 to 4e-3 above the closed form, sixteen times closer with 16 x 8; the cantilever's third frequency within 0.1 %. The scattered peak was not run in any form, nor were masks, holes, solids and `clear` against finer pixels.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| PS1 | scalar waves in four boxes with held and free sides against closed forms, two and three dimensions | between the bounds; order at least 3.3 | the claim; fourth order, coarse meshes in space |
| PS2 | cantilever, plate with a hole on two feet, sandwich of two laws: pixels 1, 1/2, 1/4; a solid; bilinear elements | every lower bound below every upper one; widths fall to 0.7; bilinear elements above the lower bound and within 3 % of the upper one | the claim; corners; they are conforming |
| PS3 | 120 random bands of three random parts against pixels a quarter as large | no band called free that has a frequency; every band free that no enclosure touches, more than ten of them | the claim; two counts lose nothing beyond the enclosures |
| PS4 | a plate that hangs on pixels that touch at corners | three frequencies of the part 0, those of the elements above 0.05; the band between two of them not called free | a corner carries nothing |
| PS5, SP2 | refusals | messages | wrong input gives numbers that look right |
| SP1 | beam with a loss factor and with damping ratios, three bands, three kinds of response: dense solutions for 60 moduli and 643 frequencies each; a moving base; no scatter | never above the bound; at least 0.99 of it; the place reported gives the value to 1e-4; worst case at least five times the nominal one somewhere | the claim; the grid: a peak of loss 0.03 is 60 moduli wide enough; an enclosure to 1e-5; the need |
