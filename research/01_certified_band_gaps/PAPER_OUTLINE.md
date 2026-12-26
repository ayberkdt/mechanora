# Outline of a manuscript

Not to be written before the gate "prior art" of [README.md](README.md) is open, and after E4 perhaps not at all in this form.

**What E4 changed.** The plan was a paper on designs that enlarge a proven bound. The bound as an objective does not pay (worse in 7 of 12 cases, better in 3), and critical wave vectors make designs honest but hardly better. What is left for a paper of its own is the proof: bounds of both edges from one element, a hundred problems instead of tens of thousands, in space as well. Whether that is new depends on PC-90051 and arXiv 2611.32789. If it is not, the material of this line belongs into the methods section of a paper about something else, a cell that was designed, proven and measured.

**Working title:** *Two-sided bounds for the band gaps of elastic pixel media, for all wave vectors, at the cost of a band diagram.* The title in the review that started this line ("Error-Controlled Full-Brillouin-Zone Band-Gap Verification and Adaptive Topology Optimization of Elastic Metamaterials") promises the verification as new; that cannot be said any more.

**One sentence:** counting negative pivots of one element per pixel encloses the gap of the medium for all directions with about as many eigenvalue problems as a drawn band diagram has points.

| Section | Content | Exists |
|---|---|---|
| 1 Introduction | a design made on the edges of the irreducible zone promises a gap that the medium does not have; numbers of E4 | E4 |
| 2 Bounds for one cell | Theorems 1 and 2, constants, relation to hybrid high-order bounds and to the bounds of PC-90051 | THEORY.md 2 to 4; relation missing |
| 3 All wave vectors | Theorems 3 to 5, cost against slope-only and second-order tests | THEORY.md 5 to 7; E1, E2 |
| 4 Design | critical wave vectors, derivatives, when bands cross; why the bound is not a better objective | THEORY.md 8; RB2, E4 |
| 5 Results | statistics over bands and starts; a cell with a demand for stiffness; one cell in space | E4, E5, E6; **the cell in space is not designed** |
| 6 Finite structure | attenuation of 5 to 10 cells with damping, computed; measured if it can be had | **missing** |
| 7 Limits | corners, rounding, two materials with one Poisson ratio in the design | THEORY.md 9 |

**Figures:** (1) one cell, bands on the edges of the zone and over the zone, the false gap; (2) enclosures of the two edges against the number of pixels; (3) problems against tolerance for the four tests; (4) promised and proven gap of all designs of E4, one line a design; (5) the best cell in space with its boxes.

**What a referee will ask, and where the answer is weak**

1. *Is this not PC-90051?* Open until read.
2. *Interval arithmetic?* None. Either it is added for the final proof (README.md, next step 3) or the word "proven" is replaced by "enclosed up to rounding".
3. *Why pixels?* The theory holds for triangles with one pair of constants a shape; the code does not have them.
4. *Is the designed cell better than known ones?* Only gaps of the same materials and filling can be compared; a table of published gaps for one pair of materials is missing.

**Journals:** Computer Methods in Applied Mechanics and Engineering or Journal of Computational Physics if C1 or C2 stands and rounding is covered; otherwise none for this line alone.
