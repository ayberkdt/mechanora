# DY20 — waves in periodic structures: bands, group velocity, gaps proven for all waves, decay, effective mass, design of a cell (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP11 and demonstration D of WP17. Production code: `solvers/hermitian_modes.py`, `fem/bloch.py`, `optimization/band_gap.py`, `configuration/components/waves.py` (response `band_gap`, post step `band_structure`). Tests: `tests/toporlogy/test_periodic_waves.py`.

## Need

The library homogenises a periodic cell for static loads (`fem/homogenization.py`) and designs one for a stiffness (`optimization/cell_topology.py`). It knows nothing of waves: no dispersion, no gap, no attenuation, no effective mass that depends on the frequency. All 23 items of WP11 were at zero.

## Method

Bloch's condition on the faces of one cell gives a Hermitian eigenproblem for each phase. It is solved by block Lanczos with a count of the negative pivots, so that bands that meet are complete. The group velocity is the exact derivative of the discrete problem. A frequency given, the factor over one cell follows from a quadratic eigenproblem on the nodes of one face. The effective mass is the reaction of a cell whose faces move as one.

**Two bounds that are derived here** (module notes of `fem/bloch.py`; no literature was searched, so no claim of novelty):

1. *Speed limit.* With the phase spread over all nodes by any field X that grows by one over a lattice vector, the derivative of ω is a sum over the elements, and the largest of small eigenvalue problems bounds it for every wave of a frequency. The best X changes where waves are slow.
2. *Gap for all waves.* The largest ω_n and the smallest ω_{n+1} over **all** wave vectors are enclosed by tests of boxes of phases with exact first-order parts and bounded second-order parts. No sampling can miss anything.

**Considered and not used:** plane-wave expansions (void and stiff inclusions converge slowly); the walk along the edges of the irreducible zone as an answer (it is offered as a picture and for the design, the proof looks at the whole zone); reduced Bloch bases (their error has no bound here, and a counted solution takes 30 ms for 500 unknowns); a Lipschitz bound of first order for the gap (written first: 4756 solutions for 3 % where the present one needs 344).

**Limits:** linear, no losses in the bands (the decay takes a loss factor); the discrete cell, whose frequencies lie above those of the continuum by the error of the mesh; elements of one kind; proofs in space take thousands of solutions; a design is searched at a few phases and only then proven.

## Known before this commit

The modules were tried out while they were written, more than in earlier slices: the layered medium of BW3 (errors ∝ h², velocity against differences 1e-8), an inclusion with 16 x 16 elements (gap above band 3 enclosed to 1 % with 556 solutions), a derivative of BW10 (1.2e-10), one design run without a demand on the stiffness (proven width between 0.94 and 0.98), and a search among turned ellipses that found the seeds 1 and 4 of BW6, whose edges of the zone promise 4.1 % and 15 % where samples in the zone leave nothing and 9.8 %. A cell of 4³ elements in space needed 4688 solutions and 4 minutes for an answer of 10 %. **Not run before this commit:** the tests below, the lattices that do not follow the faces, the strips, `decay` for anything but one frequency, `dynamic_mass`, the finite rows, the study files.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| BW1 | counted solution against all eigenvalues of a dense solver: 9 matrices, repeated values, holes with E 1e-6 and ρ 1e-9 | 1e-10 of the next value; inside the bounds; groups complete; no wrong count of 54 | the residual is asked for to 1e-8, the values have twice the digits; the claims |
| BW2 | uniform medium: bands of a cell against the plane waves of the infinite grid, plane and space, all bands of a small cell | 1e-11, at rest 1e-9 | rounding; the root of a rounding error at ω = 0 |
| BW3 | layers against the closed relation: order, extrapolated values; another lattice for the same structure; a cell of two cells | 2 ± 0.05; 5e-6 and 5e-5 for the velocity; 1e-10 | linear elements; fourth order left; identities |
| BW4 | strip with free surfaces against the roots of the Rayleigh–Lamb equations at three wave numbers, Q9, two meshes | 1e-4 with 8 elements; error ratio at least 11 | order 4, 16 in the limit |
| BW5 | group velocity against differences, one-sided where bands meet; the limit over 240 waves of four cells x 5 bands; how near waves come | 1e-6; 1e-3; never exceeded; 95 % for the uniform cell, 80 % for the layers | cancellation; step 1e-4; the claim; long pressure waves travel at the limit |
| BW6 | enclosures against 300 samples and local searches; overlapping bands; cells without symmetry | inside; width as asked; edges promise at least 1.2 times what is there, and a gap that is not there | the claims |
| BW7 | decay: layers against transfer matrices with and without losses; bands come back; pairs μ, 1/μ̄; nothing travels in a proven gap | 1e-9; 1e-7; 1e-6; decay > 1e-3 | rounding times the condition of a small problem; the claim, from another solver |
| BW8 | rows of 3, 5, 7 cells solved as finite structures against the slowest wave of the right symmetry | 1e-6 | the next waves are gone after 3 cells |
| BW9 | chain with masses inside: bands, effective mass, both edges of the gap in closed form; meshed cell against the sum over all its modes | 1e-12; inside the enclosures; 1e-9 | rounding; rounding next to a resonance |
| BW10 | derivative of the design response; value not above the sampled gap | 1e-7 | differences |
| BW11 | long waves against the homogenised stiffness, three directions | order 2 ± 0.05; 1e-3 at 0.05 rad per cell | even in the wave number |
| BW12 | **demonstration D**: cell of a stiff heavy and a soft light material designed for the gap above band 3, without and with a demanded static stiffness of 0.1; proof, mesh twice as fine, mass, stiffness, five cells in a row | proven width at least 0.8; the fine mesh keeps 80 % of it; motion after 5 cells at most 1e-3; not worse than a square of the same size; stiffness at least 0.095; stiffness costs width | the first run was seen; the mesh is coarse; the claim of the demonstration; 5 % for the 0/1 design |
| BW13 | study file with response and report; hertz; refusals | 1e-9; messages | rounding |
| BW14 | refusals of the cell | messages | a wrong lattice gives numbers that look right |

## Result (2026-12-25)

First run: 7 passed, 7 failed; log `docs/olcumler/dy20_ilk_kosu.txt`. Last run: 15 passed (BW15 was added after the first run), `dy20_son_kosu.txt`, 7 minutes with the slow demonstration. Every number below is from the last log unless it says otherwise.

**A defect of a module** appeared when the demonstration was run again: the block Lanczos iteration dropped the corrections of start vectors that were good to six digits already, and did not settle within 400 vectors. The orthogonalisation keeps them now, and BW15 looks after it. Smaller ones: the width of a closed gap was not a number; the report cut the finished design at the bound of its volume, which a gap does not reach (a threshold now); a weight in the phase field could make its matrix singular.

| ID | Measured | |
|---|---|---|
| BW1 | 3.4e-12; bounds 2.3e-13 wide; 3 to 10 waves returned where 3 or 7 were asked for; 0 wrong counts of 54 | passed |
| BW2 | 2.7e-15 for the squares of the frequencies; an oblique lattice 1.4e-15 | **limit missed in the first run**: 2e-8 at rest where 1e-9 was asked for. A frequency of zero is the root of a rounding error; squares are compared now |
| BW3 | orders 1.994 to 2.000; extrapolated 4.3e-7, velocity 3.2e-6; other vectors of the same lattice 2.6e-15; two cells 3.0e-14 | set-up: the first version compared two different lattices, whose waves are not the same set |
| BW4 | with 4, 8, 16 elements 2.7e-3 to 1.4e-2, 1.9e-4 to 1.1e-3, 1.2e-5 to 6.9e-5; ratios of the last two 15.2 to 15.5 | **missed as registered**: 1e-4 was asked for with 8 elements and needs 16 |
| BW5 | 1.0e-8; where two waves cross with slopes ±0.5057 one-sided differences agree to 3.9e-6; the limit is never exceeded; the fastest waves reach 100 % of it in the uniform cell, 92 % in layers, 53 % with the inclusion, 43 % with holes | the first version looked at a point where the slopes are zero and showed nothing |
| BW6 | 332, 1220 and 1580 solutions; samples and searches always inside the enclosures | set-up: the gap of the oblique cell is 1.2 % wide, not the 9.8 % that the samples before this commit had left, and needs a tolerance of 0.6 % |
| BW7 | layers 4.4e-13 with and without losses; phases of the bands 3.2e-13; pairs 1.3e-11; slowest decay in the proven gap 0.76 to 2.09 per cell; below the gap 6.7e-16 | passed |
| BW8 | 2e-10 to 6e-10 | set-up: at one frequency a second wave decays only 12 % faster (2.293 against 2.054), so that a row of 7 cells still differs by 8e-4; it is subtracted with its own factor |
| BW9 | 8.2e-14; effective mass exact to the last digit; both edges of the gap inside the enclosures; meshed cell 2.7e-12; its effective mass is −65.4 just above the resonance and 3.0 at rest | passed |
| BW10 | 3.6e-9; −0.1013 against a sampled gap of −0.0997 | passed |
| BW11 | order 2.0004; 5.8e-5 to 7.0e-5 | passed |
| BW12 | see below | **replaced**. As registered it could not run (OC takes no bound on a stiffness, MMA does), and with MMA the demand of 0.1 changed the gap by less than the enclosures can tell apart, while the design without a demand was the reference itself, a square. Demands of 0.15 and 0.3, mirror planes and blocks with ligaments as the reference were chosen after these runs had been seen |
| BW13 | the report agrees with the cell to better than 1e-9; both answers, and "undecided"; refused | see the defect above |
| BW14 | refused | passed |
| BW15 | 9.2e-14; the space has at most 63 vectors | post hoc |

**The edges of the zone are not enough.** The usual walk Γ X M Γ, 24 steps an edge, against the proof:

| Cell | Edges promise | Proven for all waves |
|---|---:|:---|
| square inclusion | 42.7 % | 38.7 to 42.7 % |
| blocks with ligaments, holes between them | 20.3 % | 10.3 to 20.3 % |
| turned ellipse, seed 4 | 15.0 % | 0.04 to 1.24 % |
| turned ellipse, seed 1 | 3.7 % | the bands overlap |

The two ellipses were searched for among 40 random ones: they show that it happens, not how often.

**Demonstration D.** A stiff heavy material (modulus 1, density 1) and a soft light one (0.02 and 0.154), ν = 0.34 for both, 16 x 16 elements, gap above band 3 enclosed to 2 %:

| Demanded static stiffness | Reached | Mass | Gap over its middle, proven | Motion after 5 cells | Decay per cell |
|---:|---:|---:|:---|---:|---:|
| none | 0.075 | 0.630 | 0.958 to 0.998 | 1.3e-5 | 2.40 |
| 0.15 | 0.148 | 0.802 | 0.869 to 0.909 | 3.2e-5 | 2.21 |
| 0.30 | 0.304 | 0.815 | 0.545 to 0.585 | 8.7e-4 | 1.55 |

(Motion and decay at the frequency in the middle.) Without a demand the design is a square block, for which nobody needs an optimiser. With a demand of 0.3 the blocks touch at their **corners**. Of eight blocks with ligaments in the middle of their sides the best one that is stiff enough has a gap of at most 0.352. On a mesh twice as fine the gap of the design lies between 0.41 and 0.61. The corners touch in single nodes, which are hinges in this mesh: what a made corner with a radius does is **not shown**.

**What follows for users.**

* The bands along the edges are a picture. The step `band_structure` says what is true, or that it could not decide.
* A proof in the plane took 92 to 1580 solutions here, 1 to 60 s; the one cell in space that was tried took 4688 and 4 minutes.
* The faster the void, the longer the proof: 92, 344, 1220, 1368 solutions with a void 1, 2, 5, 32 times as fast as the solid, for the same answer (measured after the last run).
* No measured gap was compared: **NOT VERIFIED** against tests.
