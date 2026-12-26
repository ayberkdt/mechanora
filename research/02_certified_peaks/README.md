# Line 2 — the largest response of a part, proven and designed

*Question:* min over the design of the largest response over a whole band of frequencies, with the error of the samples, of the modes left out **and of the mesh** controlled. State of 26 December 2026.

## What is there

| Building block | State | Where |
|---|---|---|
| the peak of a *mesh* between frequencies, enclosed; 145 evaluations where 10 000 samples see 97 % of a peak (loss factor 1e-3) | production | DY12 |
| a small model with a bound of its error for the response of the mesh | production | DY13 |
| design for the proven peak of the mesh: 200 times less tip acceleration than the design for the highest first frequency, in one example with a band around that frequency | production | DY14 |
| natural frequencies of the *part*, from both sides; a band proven free of them | new, RB3 | `fem/pixel_structure.py` |
| the largest response of the *part* in a band, all modes, all frequencies, with one loss factor or damping ratio; also for a modulus that scatters | new, RB4 | `fem/pixel_response.py`, [THEORY.md](THEORY.md) |
| design for that bound | **missing** | derivative sketched in THEORY.md, section 6 |

*Experiment P1* ([PROTOCOL.md](PROTOCOL.md), [RESULTS.md](RESULTS.md)): the two designs of DY14 judged as parts. The quiet one is proven to shake at least 124 times less (290 times on its mesh); its second resonance, 5 % above the band on the mesh of the design, lies inside the band in the part; and the bound is three times too large where a mode in the band is hardly excited.

Measured (RB4): a rod with 16 pixels along its length has its peaks enclosed within 2 % for loss factors of 0.02 and 0.002 alike, with 11 to 43 solutions of real systems. A cantilever of 32 x 8 pixels: 0.2 % for the first peak, 1.1 % for the second. The same number of 4-node elements as its coarsest grid (8 x 2) is 11 % off at the first peak and does not say so.

## What a paper could claim, if the search confirms it

1. Bounds of the response of a continuum between and above resonances from two real solutions with equal counts (Theorem 6).
2. A bound of the damped response over a whole band that needs neither the modes nor a constant that grows with 1/loss (Theorem 7).
3. A design that lowers this bound, compared with designs for samples, for the highest first frequency and for the peak of a mesh.

None of the three has been searched for. Known from titles, abstracts or memory only, all to be read ▲:

| Source | Why it matters |
|---|---|
| ▲ Delissen, van Keulen, Langelaar, Struct. Multidisc. Optim. 61 (2020) 2557 | limits resonance peaks in topology optimisation at the natural frequencies |
| ▲ Venini, Pingaro: sizing for the H∞ norm | the same objective from control theory |
| ▲ Ma et al., arXiv 2401.16175 | peak power of trusses by semidefinite programmes: a global bound for the mesh |
| Raze, Kerschen, arXiv 1905.03574 | H∞ tuning of absorbers |
| ▲ Ladevèze, Pelle and others on the error in the constitutive relation for vibrations (from memory) | bounds of the error of a mesh in dynamics |
| ▲ Milton, Seppecher, Bouchitté, minimum principles for lossy bodies at a fixed frequency (from memory) | another way to Theorem 6, with damping of any kind |

## Gates

| Gate | State |
|---|---|
| Prior art | closed: no search yet |
| Correctness | half: closed form for a rod, nested grids for four parts; nobody else has read the proof |
| Value | half: P1 found a resonance in the band that the mesh had put outside; no design with the new bound |
| Limits written down | open: THEORY.md, section 6 |

## Next steps, in this order

1. The search, with the table above as a start. If Theorem 6 is known, the claim moves to the design.
2. A sharper bound for modes that are hardly excited (RESULTS.md, consequence 2). Without it a design would minimise the error of the bound.
3. Derivatives of the bound (the coefficients of the linear programme are the weights), then the example of DY14 again with the bound as the objective. *The line loses its point if* the design for the peak of the mesh, proven at the end, is as good.
4. Loss factors that differ between materials: a satellite panel is a stiff face, a light core and glue. The measure of THEORY.md does not cover them.
5. One part that was measured: a plate or bracket with a known loss factor.
