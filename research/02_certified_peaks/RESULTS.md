# Results of the experiments of line 2

Against [PROTOCOL.md](PROTOCOL.md). Raw numbers in `results/`.

## P1 — two designs of DY14, judged as parts

Mean absolute acceleration across the end of the payload for a unit acceleration of the base, loss factor 0.03, band 1.033 to 2.067 mHz.

| | highest first frequency | smallest peak |
|---|---|---|
| **largest acceleration** | | |
| mesh of the design, 40 x 16, 4 nodes | 46.4 | 0.158 |
| 4, 16, 36 such elements for each | 45.6, 45.1, 44.9 | 0.119, 0.104, 0.100 |
| part, proven, one pixel an element | 25.8 to 47.8 | 0.073 to 0.570 |
| part, proven, four pixels an element | 38.9 to 46.1 | 0.084 to 0.314 |
| **first frequency**, mHz: mesh | 1.476 | 0.396 |
| part, proven, four pixels | 1.413 to 1.427 | 0.348 to 0.355 |
| **second frequency**, mHz: mesh | 3.478 | **2.167** |
| part, proven, four pixels | | **1.965 to 1.993** |

**Two runs.** In the first (`p1_first.json`) the upper bounds of the quiet design were 1.24 and 1.23. The reason was not the theorem but the programme: its conditions were met on too coarse a grid, and the certificate paid for the rest with the static response, which hides a weak mode (RB4, second weakness). The table is from the second run, after the repair; the set-up was not touched.

*Expected and found, in the second run:* the ratio of the two designs is proven to be at least 124 for the parts; 50 was expected. In the first run it was 31, **missed**. The first design is within 10 % of its part as far as the bounds can tell; a fine mesh is 3 % lower. ***Missed:*** the first frequency of the quiet design is 10 to 12 % lower than on its mesh, not 1 to 10 %.

**What the bounds found.** On its own mesh the quiet design has its second resonance 5 % above the band. In the part it lies *inside* the band, proven with either grid. The design was made to keep resonances out of the way, and its mesh says that it does. The finer meshes say that this mode hardly moves the payload: no harm is seen, 0.100 at the lower end of the band stays the largest value. That is luck of this design, not a property of the method that made it.

**What the bounds cannot do yet.** They prove 0.31 where fine meshes show 0.10 (0.24 with nine pixels an element). The second mode has at most 1.5e-5 of the weight of the first one. The two solutions that enclose the response differ by 0.4 % of it; a weight below that, times the distance to the resonance, cannot be told from zero, and a resonance of loss factor 0.03 multiplies what cannot be excluded by 33. The bound is sharp for peaks that matter and three times too large for a mode that is hardly excited.

**Consequences.** (1) DY14 stands, with a note there on the second frequency. (2) A design with this bound as its objective would, for quiet structures, work against the error of the bound as well. A sharper one for weak modes comes first; the candidate is a bound of the error of single modes, whose components along the others are at most their residual over the gap, with the stress fields of the element for the residual. (3) `part: true` in the step `frequency_response` is worth its minute at the end of every design for a band: here it found a resonance that the mesh had put elsewhere.
