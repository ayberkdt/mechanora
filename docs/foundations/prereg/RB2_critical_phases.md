# RB2 — critical phases and bounds of the medium in the design for a band gap (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `research/certified-band-gaps`. Production code: `optimization/band_gap.py` (`CriticalPhases`, options `phases="critical"`, `bounds`, `steps` of `RelativeBandGap`), `fem/pixel_medium.py` (`with_fields`, `slopes`), `configuration/components/waves.py`. Tests: `tests/toporlogy/test_critical_phases.py`. The statistics over bands and starts are experiment E4 of `research/01_certified_band_gaps`, whose protocol is registered there.

## Need

The response `band_gap` looks at the phases on the edges of the irreducible zone of the square lattice, as nearly all published work does, and at the waves of the mesh. A design can win where nobody looks: at other phases, and in the error of the mesh. The proof at the end then takes away what was never there.

## Method

* **Critical phases.** Every design is looked at on a grid of 8 x 8 phases, of which time reversal leaves 34; up to four local extrema on each side of the gap are followed to their tops with the slopes of the bands (at most 12 solutions each). The derivative of the smallest frequency over all phases is the one at the phase where it is taken (Danskin), so nothing changes in the sensitivities.
* **Bounds.** ω_n from conforming elements of second degree, ω_{n+1} from the bounding pencil of RB1, both with derivatives with respect to the moduli and densities of the pixels. The value is then a lower bound of the gap of the medium at these phases.

**Considered and not used:** a uniform grid in the objective (34 phases with derivatives cost as much as the search, and miss the extrema between the points by up to 1 %); keeping phases from design to design without a new look (an extremum that appears elsewhere would be missed).

**Limits:** the search of the phases is a heuristic, the proof at the end is not; where bands cross at an extremum the slopes jump and the follower stops early; gray pixels are media like any other for the bounds.

## Known before this commit

A first version hid ridges, because the diagonal neighbours of a grid point counted: one of five extrema was missed by 1.8 %. With the present one 15 cells of 12 x 12 pixels (bands 2, 3, 5) were compared with a grid of 17 x 32 phases: the worst was missed by 0.08 %, the edges of the zone missed up to 9 %. Derivatives at fixed phases for one cell: 2e-9 and 9e-8. 22 designs made on the edges (16 x 16, bands 2 to 6, no symmetry) promise up to 15 % more than a grid over half of the zone finds, 0 to 3 % in half of the cases, and none closes. One pair of designs of E4 (band 2, start 1): edges promise 0.645, the mesh has 0.577 for all phases, its medium between 0.546 and 0.590; critical phases: 0.597, 0.597, 0.565 to 0.605. **Not run before this commit:** the test file, bounds in a design, derivatives with critical phases, study files.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| CR1 | eight cells: the extrema at critical phases against a grid of 435 phases and local searches; the edges of the zone in comparison; a second call for the same cell | missed by at most 2e-3; the edges miss at least 1 % once; the same phases to 0.05, not more solutions | seen 8e-4; the need; it follows a design |
| CR2 | derivatives against differences, at fixed phases and with phases looked for again, both objectives | 1e-6; 1e-3 | differences; the phases are followed to 1e-9 of ω, the set of phases can change |
| CR3 | the value with bounds against an enclosure of the gap of the medium at the same phases with pixels half as large | not above it by 1e-3 | the claim; the p-norm with p = 10⁴ |
| CR4 | slow: a cell of 12 x 12 pixels for band 2 from two starts, three ways | the edges promise at least 0.02 too much once; critical phases promise what is there to 0.005; with bounds the proven gaps of the medium add up to no less than with the edges | seen at 16 x 16; the claim; the point of the exercise |
| CR5 | study file with both options; refusals | the value grows in three steps; messages | the optimiser sees the right sign of the derivative |
