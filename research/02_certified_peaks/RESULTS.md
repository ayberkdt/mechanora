# Results of the experiments of line 2

Against [PROTOCOL.md](PROTOCOL.md). Raw numbers in `results/`.

## P1 — two designs of DY14, judged as parts

Mean absolute acceleration across the end of the payload for a unit acceleration of the base, loss factor 0.03, band 1.033 to 2.067 mHz.

| | highest first frequency | smallest peak |
|---|---|---|
| **largest acceleration** | | |
| mesh of the design, 40 x 16, 4 nodes | 46.4 | 0.158 |
| 4, 16, 36 such elements for each | 45.6, 45.1, 44.9 | 0.119, 0.104, 0.100 |
| part, proven, one pixel an element | 25.6 to 47.9 | 0.073 to 1.24 |
| part, proven, four pixels an element | 38.9 to 46.1 | 0.084 to 1.23 |
| **first frequency**, mHz: mesh | 1.476 | 0.396 |
| part, proven, four pixels | 1.413 to 1.427 | 0.348 to 0.355 |
| **second frequency**, mHz: mesh | 3.478 | **2.167** |
| part, proven, four pixels | | **1.965 to 1.993** |

*Expected and found:* the ratio of the two designs is proven to be at least 31 for the parts. ***Missed:*** 50 was expected. Not falsified (10). *Missed:* the first frequency of the quiet design is 10 to 12 % lower than on its mesh, not 1 to 10 %. The first design is within 10 % of its part as far as the bounds can tell; a fine mesh is 3 % lower.

**What the bounds found.** On its own mesh the quiet design has its second resonance 5 % above the band. In the part it lies *inside* the band, proven with either grid. The design was made to keep resonances out of the way, and the mesh says that it does. The finer meshes say that this mode hardly moves the payload: no harm is seen, 0.100 at the lower end of the band stays the largest value. That is luck of this design, not a property of the method that made it.

**What the bounds cannot do.** They prove 1.23 where fine meshes show 0.10. The second mode has 1e-4 of the weight of the first one, and the two solutions that enclose the response differ by 0.4 % of it: a weight below that times the distance to the resonance cannot be told from zero, and a resonance of loss factor 0.03 multiplies what cannot be excluded by 33. Four times the pixels do not help enough, because the corners of thin members set the error. So the bound is sharp for peaks that matter and blunt for modes that are hardly excited; a design that minimises it would work against the blunt part.

**Consequences.** (1) DY14 stands, with a note there on the second frequency. (2) Step 2 of the README, the design with the bound as its objective, needs a sharper bound for weak modes first. The candidate is a bound of the error of single modes: the component of an approximate mode along the others is at most its residual over the gap, and the stress fields of the element give the residual. (3) Until then the use of `part_peak` is the check at the end, where it caught what the mesh had hidden.
