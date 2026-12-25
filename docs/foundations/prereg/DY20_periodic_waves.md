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
