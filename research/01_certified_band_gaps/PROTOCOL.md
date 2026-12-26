# Protocol of the experiments

Registered 2026-12-26 (commit time of this file). The slices RB1 and RB2 (`docs/foundations/prereg/`) check that the method is right; the experiments here ask whether it is worth anything. Each has a question that it can answer with no. Scripts in `experiments/`, their output in `results/`, numbers and verdicts in `RESULTS.md`.

Materials, unless something else is said: heavy stiff solid E = 50, ρ = 7 in a matrix E = 1, ρ = 1, plane stress, ν = 0.3 (the cells of DY20); for designs a soft light solid E = 0.02, ρ = 0.154 beside E = 1, ρ = 1, ν = 0.34. One core of a small virtual machine; times are for orientation, eigenvalue problems are counted.

## E1 — what does a proof cost?

*Question:* how many eigenvalue problems does a proof for all phases take at the same guarantee, for (a) a bound of the slope only, as in Hoang, Plum and Wieners and as the first test of the 2026 preprint, (b) the test of DY20 with constants of second order, (c) the present test with the phase spread evenly, (d) the present test with the phase put where waves are slow? *Cells:* the square inclusion of DY20 (band 3), 8 x 8 pixels, tolerances 4, 2, 1, 0.5 % of ω, the same conforming pencil for all, no symmetry used, so that only the tests differ. *Expected:* (a) grows like the inverse of the tolerance or faster and is above ten times (d) at 1 %; (b) between; (c) at most twice (d). *The method loses its point if* (a) needs fewer than three times the problems of (d) at 1 %.

## E2 — against the proof of 2009

*Question:* on the example of Hoang, Plum and Wieners, how much of the gap that is really there is proven, with what effort? Pixels 16 and 32 a side, tolerances 0.5, 0.1, 0.02 %. *Expected:* at least 95 % of the interval between their computed values with 16 pixels. *Not comparable:* their proof controls rounding errors with interval arithmetic, this one does not; their computer was of 2008.

## E3 — what does the mesh leave?

*Question:* what part of the loss comes from the pixels, for cells with corners and high contrast? The square inclusion and a frame with holes, 8, 16, 32 pixels: distance of the two bounds at the extrema, against the earlier bound λ_h/(1 + κ²λ_h) (second order) and against the error of bilinear elements. *Expected:* with 16 pixels at most a third of the distance of the earlier bound. *Falsified if* the new bound is not better at 16 pixels for one of the cells.

## E4 — does it matter for designs?

*Question:* are cells designed at critical phases, and with bounds of the medium, better or only more honest? Cells of 16 x 16 pixels without imposed symmetry, gaps above bands 2, 3, 4, 5, three random starts each, 60 iterations of MMA, three variants: phases on the edges of the irreducible zone of the square lattice (`edges`), `critical` phases, critical phases with `bounds`. Judge: the gap of the medium of the 0/1 design for all phases, proven to 1 % of ω.

*Quantities:* P, the gap at the phases of the design on the mesh; T, the gap of the mesh for all phases (search); G, the proven gap of the medium.

*Expected:* P − T above 0.02 for `edges` in at least a third of the 12 cases and below 0.005 for the others in all; the median of G over the 12 cases higher with critical phases than with the edges. *Falsified:* if G is not higher in the median, critical phases make designs honest, not better, and the paper has to say so. *If bounds do not raise G* over critical phases alone, designing with bounds is an expense without a return at this resolution.

One of the 36 runs was seen before this file (band 2, start 1, `edges` and `critical`, with a proof to 0.5 %): G at least 0.546 and 0.565.

## E5 — the designs of demonstration D

*Question:* what is left of the designs of DY20, demonstration D (stiffness demanded, blocks that touch at corners), when their medium is asked instead of their mesh? Those of the demands 0.15 and 0.3, proven on their mesh of 16 x 16 with 0.545 to 0.585 for the latter. *Expected:* the gap of the medium is open and at least 10 % narrower than that of the mesh. No expectation about which design loses more.

## E6 — three dimensions

*Question:* can a gap of a solid medium be proven for all directions on this machine? A cube of 4³ voxels in a cell of 6³ (seen before this file: ω₆ ≤ 2.739, ω₇ ≥ 4.003, 204 problems, 16 min), a cube of 3³ in 4³ (not run), tolerance 3 % of ω.

## E7 — epoxy and tungsten carbide (added 26 December 2026, 15:4x, after the finding in PRIOR_ART.md, before its first run)

*Question:* what gap does this method prove for a plain cell of the material pair for which 44.48 % was certified on 23 December 2026 (PC-90051, issue #5325, seen as a snippet)? *Materials:* E = 4.3438 GPa, ν = 0.3679 and E = 387.5559 GPa, ν = 0.3459, ρ = 13 800 kg/m³ as in the snippet; the density of the epoxy was not visible, 1 180 kg/m³ is assumed (the usual value that goes with these moduli). *Cells:* carbide cubes of 3³ in 4³ voxels and of 4³ in 6³. *Expected:* an open gap after band 6; no expectation about its width against 44.48 %. *Not comparable without reading the source:* its rules for the design and its exact arithmetic, which this proof does not have.

## What is not asked

Measured attenuation of a finite, printed, damped structure; other lattices than the square and the cube in the experiments (the tests have a lattice of 60 degrees); gaps of plates in bending. The gate for a paper on designs (`README.md`) lists what is missing.
