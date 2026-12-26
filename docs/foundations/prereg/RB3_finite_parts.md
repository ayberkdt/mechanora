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

## Result

First run (`docs/olcumler/rb3_ilk_kosu.txt`): 5 passed, 2 failed, both on the count that was to show that a check has something to check. No bound was violated.

| ID | Measured | Verdict |
|---|---|---|
| PS1 | order below / above: 3.99 / 3.97 (held all round), 3.99 / 3.98 (one end held), 4.16 / 4.26 (free), 4.15 / 3.7 (box, 4³ voxels: 1.2 % below, 0.3 % above) | passed |
| PS2 | widths with pixels 1, 1/2, 1/4: cantilever 1.7 %, 0.22 %, 0.05 %; plate with a hole on two feet 6.5 %, 2.7 %, 1.2 %; sandwich 34 %, 1.6 %, 0.33 %; bilinear elements 32 x 8 up to 0.7 % above | passed |
| PS3 | no wrong band; all 7 of 7 bands that no enclosure touches were found | **missed as registered** (more than ten were demanded): random intervals mostly contain a frequency. The test now draws every second band between two frequencies: 52 of 52, none wrong |
| PS4 | all four frequencies of the part 0; elements 0.18, 0.61, 0.81, 2.28; the band 0.818 to 2.258 is refused (at least 3, at most 16 frequencies) | passed |
| PS5, SP2 | messages | passed; a free part asked for no more than its rigid motions had no scale for the iteration and stopped with an error, found later (RB4), repaired and added here |
| SP1 | search below the bound by 5e-6 to 5e-4; own place to 1e-8; worst case 1.0 to 3.9 times the nominal one | **missed as registered** (five times was demanded somewhere): with a loss factor of 0.03 or a ratio of 0.01 and a band that ends 3 % beside the resonance the factor is 3.9. The limit in the test is now 3 |

The plate with holes shows the price of corners: its width falls by 2.2 to 2.4 for half the pixel size, not by 16. The order of PS1 belongs to smooth waves.
