# Protocol of the experiments of line 2

Registered 2026-12-26 (commit time of this file).

## P1 — two designs of DY14, judged as parts

*Question:* in test BD6 of DY14 a console on a shaking base was designed twice at the same volume, once for the highest first frequency and once for the smallest peak of the tip acceleration in a band around that frequency; the second design shook 200 times less, 0.232 against 46.5. Both numbers belong to a mesh of 40 x 16 bilinear elements. What is left of them for the parts themselves?

*Set-up:* the two studies of BD6 unchanged (60 iterations of MMA, volume 0.5, largest connected piece of the 0/1 design). The payload of 64 is a density of 5 instead of 1 in its 16 pixels, because a continuum does not carry point masses. Response: mean absolute acceleration across the end of the payload for a unit acceleration of the base across the beam, loss factor 0.03, the band of BD6 (0.7 to 1.4 times the first frequency of the first design). Judges: (a) the 4-node mesh with the same payload, solid elements only, largest value by `band_peak`; (b) the part with one and with four pixels an element, by `part_peak`, to 2 %.

*Expected:* the ratio of the two designs stays above 50 for the parts (lower bound of the first over upper bound of the second); the first frequency of the parts is 1 to 10 % lower than on the mesh; for the first design, whose resonance lies in the middle of the band, the mesh is within 10 % of the part, as the height of a peak depends little on its place.

*Falsified if* the ratio falls below 10, or if one of the designs is not a part at all (pieces that hang on corners): then the result of DY14 belongs to its mesh and has to be withdrawn there.

*Seen before this file:* the numbers of BD6 in DY14. Nothing else.
