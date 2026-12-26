# Results of the experiments

Against [PROTOCOL.md](PROTOCOL.md), which was written before. Raw numbers in `results/`. "Missed" means that the expectation written there was wrong; it stays here. Two cores of a virtual machine, shared by up to four runs at a time: times say little, eigenvalue problems are counted.

## E1 — what a proof costs

![Eigenvalue problems against tolerance](results/e1_cost.png)

Square inclusion, 8 x 8 pixels, band 3, no symmetry used. Eigenvalue problems for both sides of the gap:

| Tolerance of ω | (a) slope only | (b) test of DY20 | (c) present, phase spread evenly | (d) present, phase where waves are slow | (a)/(d) |
|---:|---:|---:|---:|---:|---:|
| 4 % | 4 180 | 684 | 172 | 92 | 45 |
| 2 % | 10 852 | 1 172 | 208 | 128 | 85 |
| 1 % | 25 300 | 1 452 | 296 | 171 | 148 |
| 0.5 % | not run | 1 948 | 415 | 249 | |

*Expected and found:* (a) more than ten times (d) at 1 % (148), (b) between, (c) at most twice (d) (1.6 to 1.9). *Deviation:* (a) at 0.5 % was stopped by hand before it began to count; with the growth of the other rows it would have taken about 55 000 problems, one to two hours, and the question is asked at 1 %. *Not expected:* (d) grows by 1.35 to 1.46 for half the tolerance, not by a constant number. The extrema of this cell lie on ridges that are nearly flat; for the cell of E2 the count grows from 83 to 124 for a tolerance 25 times smaller. A statement in THEORY.md that the number does not grow was corrected.

## E2 — against the proof of 2009

| Pixels | Tolerance | Proven interval of λ | Share of (17.26, 19.19) | Problems | Mesh leaves (of ω) |
|---:|---:|---|---:|---:|---|
| 16 | 0.5 % | (17.442, 19.004) | 81.0 % | 85 | 5e-5, 3e-5 |
| 16 | 0.1 % | (17.304, 19.158) | 96.1 % | 100 | |
| 16 | 0.02 % | (17.276, 19.189) | 99.1 % | 124 | |
| 32 | 0.5 % | (17.442, 19.005) | 81.0 % | 83 | 3e-6, 2e-6 |
| 32 | 0.1 % | (17.303, 19.158) | 96.1 % | 105 | |
| 32 | 0.02 % | (17.276, 19.189) | 99.1 % | 124 | |

*Expected:* at least 95 % with 16 pixels; found from 0.1 % on. Hoang, Plum and Wieners proved (18.2, 18.25) in 2009 with 95 wave vectors, 12 290 unknowns and 52 hours, *with interval arithmetic*, which this proof does not have.

## E3 — what the mesh leaves

Loss of the lower bound in per cent of ω, at the phases (1, 0.5), for the 3rd and 4th band; in brackets the bound of second order with the same stiffness; last column the error of bilinear elements, on the other side.

| Cell | Pixels | ω₃ | ω₄ | bilinear, ω₃ and ω₄ |
|---|---:|---|---|---|
| stiff square | 8 | 0.78 (1.43) | 0.70 (2.29) | 1.92, 3.82 |
| | 16 | 0.30 (0.47) | 0.25 (0.67) | 0.77, 1.18 |
| | 32 | 0.12 (0.16) | 0.10 (0.20) | 0.31, 0.38 |
| frame with holes | 8 | 1.96 (2.70) | 1.89 (2.80) | 5.92, 5.20 |
| | 16 | 0.83 (1.04) | 0.81 (1.05) | 2.14, 1.88 |
| | 32 | 0.38 (0.43) | 0.37 (0.43) | 0.79, 0.72 |

***Missed:*** with 16 pixels the new bound was to lose at most a third of what the bound of second order loses. It loses 0.37 to 0.80 of it, and for the two lowest bands 0.80 to 0.99. It is never worse, so the line is not falsified, but the advantage claimed for smooth waves (RB1: fourth order) is not there with corners and a contrast of 50: the loss falls by 2.2 to 2.8 for half the pixels, for both bounds, because both take the stiffness from the same stress fields, and these do not follow the singularity at a corner. *What follows:* smaller pixels at corners, not higher order.

## E4 — does it matter for designs?

![Promised and proven gaps](results/e4_designs.png)

Twelve cases (gap above band 2, 3, 4, 5, three starts), three ways to design each. P: gap of the mesh at the wave vectors of the design; T: gap of the mesh for all of them; G: gap of the medium, proven.

| | edges of the zone | critical wave vectors | critical, bounds of the medium |
|---|---:|---:|---:|
| promised too much, P − T: cases above 0.02 | 7 of 12 | 0 | 0 |
| largest P − T | 0.107 | 0.000 | 0.000 |
| largest P − (lower bound of G) | 0.162 | 0.062 | 0.042 |
| lower bound of G, median | 0.545 | **0.562** | 0.555 |
| lower bound of G, mean | 0.582 | 0.588 | 0.581 |
| better than the column to the left, same, worse | | 7, 2, 3 | 3, 2, 7 |

*Expected and found:* the edges promise too much in more than a third of the cases; critical wave vectors promise what is there; their designs are better in the median. **By how much has to be said as well:** 0.008 in the median of the differences, 0.05 at best, and worse by up to 0.065 for all three starts above band 5. The start decides more than the wave vectors do. So critical wave vectors make a design honest, and a little better where the edges mislead (bands 2 and 4).

***Bounds do not pay.*** Designing with bounds of the medium instead of its mesh gives a smaller proven gap in 7 of 12 cases, the same in 2 and a larger one in 3, at two to three times the time. By the rule of the protocol it is an expense without a return at 16 x 16 pixels. With 12 x 12 pixels, where the mesh is worse, it won in both starts that were tried (RB2, CR4: 0.515 and 0.536 against 0.493 and 0.506); two starts prove nothing. A design made with critical wave vectors and proven at the end is the recipe.

## E5 — the designs of demonstration D in the medium

| Demand for stiffness | Pixels | Gap of the mesh of 16 x 16 (4 nodes) | Gap of the medium |
|---:|---:|---|---|
| 0.15 | 16 | 0.889 to 0.909 | 0.895 to 0.913 |
| | 32 | | 0.896 to 0.913 |
| 0.30 | 16 | 0.565 to 0.585 | 0.590 to 0.642 |
| | 32 | | 0.600 to 0.632 |

***Missed, in the good direction:*** the gap of the medium was expected to be at least 10 % narrower. It is wider, by 3 % at least for the design with the higher demand. Both edges are too high on the mesh, as they have to be with conforming elements, the lower one more: ω₃ is 1.499 on the mesh and 1.383 to 1.413 in the medium, ω₄ 2.740 and 2.624 to 2.661 (the same bilinear elements with 64 x 64 give 1.409 and 2.668). The lower edge is a motion of the heavy blocks, which hangs on the few pixels between their corners; that these are too stiff with one element each is the likely reason, not a proven one. The designs of DY20 stand.

## E6 — three dimensions

Heavy stiff cube (E = 50, ρ = 7, ν = 0.3) in a matrix with E = ρ = 1, gap after band 6, tolerance 3 % of ω, all 48 symmetries used, all directions and polarisations.

| Cell | ω₆ at most | ω₇ at least | Relative width of the gap | Voxels leave (of ω) | Problems |
|---|---:|---:|---|---|---:|
| 3³ in 4³ voxels | 2.768 | 4.693 | 0.516 to 0.670 | 4.1 %, 6.5 % | 293 |
| 4³ in 6³ voxels | 2.739 | 4.003 | 0.375 to 0.478 | 2.2 %, 2.5 % | 215 |

The answer to the question is yes: 16 minutes for the second cell on one free core. The voxels cost more than the tolerance of the proof.

## E7 — epoxy and tungsten carbide

The same two cells with the moduli read in the snippet of issue #5325 and an assumed density of the epoxy (1 180 kg/m³). Frequencies in units of the shear wave speed of epoxy over the length of the cell.

| Cell | Filling | ω₆ at most | ω₇ at least | Relative width of the gap | Voxels leave | Problems |
|---|---:|---:|---:|---|---|---:|
| 3³ in 4³ | 0.42 | 3.665 | 7.880 | 0.730 to 0.900 | 5.4 %, 8.5 % | 663 |
| 4³ in 6³ | 0.30 | 3.564 | 6.655 | 0.605 to 0.712 | 2.8 %, 3.1 % | 409 |

*Expected:* an open gap; found. Both are wider than the 44.48 % of the snippet, if that is 2(ω₇ − ω₆)/(ω₇ + ω₆) as here. **That is not known**, nor which rules for filling, geometry or density the problem PC-90051 sets, and a plain cube that beats a search for a record is a reason to doubt the comparison, not to claim one. What E7 does show is that the method proves gaps of this pair of materials with a few hundred problems.

