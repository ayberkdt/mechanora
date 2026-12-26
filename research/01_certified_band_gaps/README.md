# Line 1 — band gaps with an error bound, for verification and for design

*Question:* can the gap between two bands of an elastic cell be proven for all wave vectors and for the medium itself, not its mesh, at a cost that lets a design be made with it? State of 26 December 2026.

| File | What it is |
|---|---|
| [THEORY.md](THEORY.md) | the statements with their proofs |
| [PROTOCOL.md](PROTOCOL.md) | experiments E1 to E7, written before they were run, with what would falsify them |
| [RESULTS.md](RESULTS.md) | what came out, expectations that failed included |
| [PRIOR_ART.md](PRIOR_ART.md) | what others have, and how far each source was read |
| [PAPER_OUTLINE.md](PAPER_OUTLINE.md) | a manuscript, if the gates open |
| `experiments/`, `results/` | scripts and their output |

The method itself was checked in the slices RB1 (`docs/foundations/prereg/RB1_medium_bands.md`) and RB2 (`RB2_critical_phases.md`).

## Claims, after the finding in PRIOR_ART.md

The claim this line started with, the first proven complete gap of an elastic medium, is gone: PC-90051 of physics-commons has had one since the middle of December 2026. Four narrower claims are left. None is made before the sources marked ▲ are read.

| # | Claim | Support here | Threatened by |
|---|---|---|---|
| C1 | bounds of both edges of the gap for a medium of pixels or voxels, any contrast, holes, no condition on the mesh; both constants come from the element; fourth order for smooth waves | Theorems 1, 2; RB1; E2, E3 | PC-90051 ("complementary-energy bounds"); the hybrid high-order bounds; E3: with corners the advantage over a bound of second order is 1 to 63 % of the loss, not an order |
| C2 | a proof for all wave vectors for a hundred eigenvalue problems, 150 times fewer than with the slope alone and 8 times fewer than with the test of DY20, at 1 % | Theorems 3, 4; E1, E2 | arXiv 2611.32789 (the same structure of the test); "cell-bracket" of PC-90051 |
| C3 | a design at wave vectors that it finds again for every design promises what is there; at the edges of the zone it promises up to 0.11 too much | RB2; E4. The stronger form, *a design that enlarges the bound itself is better*, is **refuted** by E4: worse in 7 of 12 cases, better in 3 | "Material-adaptive design" of PC-90051 |
| C4 | statistics of what designs promise that were made on the edges of the irreducible zone: too much in 7 of 12 cases | E4 | Maurin et al. have statistics for given cells, not for designs |

## Gates

| Gate | State |
|---|---|
| Prior art | **closed.** physics-commons has to be read first. If its bound is ours, little is left: C3 and C4 are a remark in somebody's paper, not a paper |
| Correctness | half. Closed forms, an independent grid, brute force over phases (RB1). The proofs were read by nobody else; no interval arithmetic |
| Value | half. The proof is cheap (E1, E2) and works in space (E6, E7). For designs the gain is honesty, not a wider gap: 0.008 in the median (E4) |
| Limits written down | open: THEORY.md, section 9 |

## Next steps

1. Read ▲, PC-90051 first; run its certified cell with this method and compare gap, cost and what is proven.
2. Smaller pixels at corners only. E3 says that this is where the loss is.
3. The rounding: directed or interval arithmetic in the count and in the two box tests, for one cell of E2 and one of E6. A proof in a journal needs it; physics-commons has exact numbers.
4. Finite samples: attenuation of 5 to 10 cells with damping, first computed, then measured.
