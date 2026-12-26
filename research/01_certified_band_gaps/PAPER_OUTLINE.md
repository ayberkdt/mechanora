# Outline of a manuscript

Not to be written before the gate "prior art" of [README.md](README.md) is open. The outline is for the case that C1 or C2 falls and C3 stands, the more likely one after the finding of 26 December 2026.

**Working title:** *Topology optimisation of phononic crystals for a band gap that is proven at every step.* The title in the review that started this line ("Error-Controlled Full-Brillouin-Zone Band-Gap Verification and Adaptive Topology Optimization of Elastic Metamaterials") promises the verification as new; that cannot be said any more.

**One sentence:** the quantity that is optimised is a lower bound of the gap of the medium at the wave vectors where the present design is weakest, so that the proof at the end finds what the design promised.

| Section | Content | Exists |
|---|---|---|
| 1 Introduction | a design made on the edges of the irreducible zone promises a gap that the medium does not have; numbers of E4 | E4 |
| 2 Bounds for one cell | Theorems 1 and 2, constants, relation to hybrid high-order bounds and to the bounds of PC-90051 | THEORY.md 2 to 4; relation missing |
| 3 All wave vectors | Theorems 3 to 5, cost against slope-only and second-order tests | THEORY.md 5 to 7; E1, E2 |
| 4 Design | critical wave vectors, derivatives, when bands cross | THEORY.md 8; RB2 |
| 5 Results | statistics over bands and starts; a cell with a demand for stiffness; one cell in space | E4, E5, E6; **the cell in space is not designed** |
| 6 Finite structure | attenuation of 5 to 10 cells with damping, computed; measured if it can be had | **missing** |
| 7 Limits | corners, rounding, two materials with one Poisson ratio in the design | THEORY.md 9 |

**Figures:** (1) one cell, bands on the edges of the zone and over the zone, the false gap; (2) enclosures of the two edges against the number of pixels; (3) problems against tolerance for the four tests; (4) promised and proven gap of all designs of E4, one line a design; (5) the best cell in space with its boxes.

**What a referee will ask, and where the answer is weak**

1. *Is this not PC-90051?* Open until read.
2. *Interval arithmetic?* None. Either it is added for the final proof (README.md, next step 3) or the word "proven" is replaced by "enclosed up to rounding".
3. *Why pixels?* The theory holds for triangles with one pair of constants a shape; the code does not have them.
4. *Is the designed cell better than known ones?* Only gaps of the same materials and filling can be compared; a table of published gaps for one pair of materials is missing.

**Journals:** Structural and Multidisciplinary Optimization or Computer Methods in Applied Mechanics and Engineering for this version. A numerical journal only if C1 stands and rounding is covered.
