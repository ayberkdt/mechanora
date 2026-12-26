# Line 3 — collapse with imperfections

*Question:* can the probability that a structure with random geometric deviations collapses below a load be made small by design, directly and with a bound of the error of that probability? State of 26 December 2026: **waiting**; this file says what has to be true before work starts.

## What is there (DY21)

* The collapse load of a structure with a given deviation, its derivatives with respect to the shape and the widths, and the worst deviation of a given size.
* The distribution of the collapse load for a random field of deviations (root mean square and correlation length given), from an energy of a few modes, compared with the whole solid (0.07 % rms where the change of the critical load is taken along, 0.8 % where not); a measurement of the shape narrows it.
* One example, an arch: the design for the linear critical load promises 13.1 % more and carries 2.8 % less than equal widths; the design for the load that is carried gains 7.7 to 9.6 %.

## What others have

Known from titles and abstracts only. ▲ has to be read.

| Source | What it seems to have |
|---|---|
| ▲ Jansen et al., Comput. Methods Appl. Mech. Eng. 285 (2015) 452 | robust topology optimisation with geometric imperfections and large deflections |
| ▲ Liu, Xiao, Cirak, arXiv 2501.04553 | robust design against buckling with random imperfections, extended systems, sampling |
| ▲ Steltner, Kriegesmann, Pedersen | stiffened panels, random fields, first-order second moments |
| ▲ Habashneh et al. (2024) | reliability-based topology optimisation with imperfections |

So "the linear design carries less" is not a result, as the review that started these lines says too.

## What could be new, and what it needs

A probability with a proven error: P(collapse load < required load) between two numbers, for a given random field, with the error of the few modes, of the sampling and of the mesh separated. DY21 has the first without a bound, the second as a standard error, the third not at all.

| Needed | State |
|---|---|
| a bound for the collapse load of the solid from the small energy, not a comparison | missing; no idea yet that would survive a snap |
| confidence limits for small probabilities (exact binomial limits, importance sampling at the worst deviation) | standard mathematics, not in the library |
| the probability and its derivative as an objective | missing; the derivative of the collapse load is there |
| measured deviations with their statistics, or a public data set | missing; without it the random field is an assumption |
| a second solver for the collapse loads | CalculiX runs in the tests of the library for linear problems; not tried for this |

## Decision

Not now. Lines 1 and 2 have a theorem that carries the claim; this line has an example. It is taken up when (a) a data set of measured deviations is chosen, and (b) the four sources above are read and leave a question. The link to Uncertis named in the review is the second row of the table: intervals for a probability from few expensive runs.
