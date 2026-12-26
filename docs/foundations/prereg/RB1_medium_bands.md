# RB1 — the waves of a periodic medium, bounded from both sides for all phases at once (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `research/certified-band-gaps`. Production code: `solvers/phase_cover.py` (new), `fem/pixel_medium.py` (new), `fem/bloch.py` (`phase_fields`, `phase_slopes` public), `configuration/components/waves.py` (option `medium` of `band_structure`). Tests: `tests/toporlogy/test_medium_bands.py`. First slice of the research line `research/01_certified_band_gaps`.

## Need

DY20 proves that a **mesh** has a gap for all wave vectors. The frequencies of a mesh lie above those of the medium by an error that nobody bounds, so the proof says nothing certain about the structure. The proof for the discrete cell also took 344 solutions in the plane and 4 688 in space for 4³ elements. For scalar waves a proof for the differential equation exists since 2009 (Hoang, Plum, Wieners); for elastic waves none was found (searches of 26 December 2026, `research/01_certified_band_gaps/PRIOR_ART.md`).

## Method

The derivations are in the notes of the two modules and, with proofs, in `research/01_certified_band_gaps/THEORY.md`.

1. **From below.** If a form Z on the moments Λu of a pixel satisfies Z(Λu) ≤ a(u, u) − sb(u, u) for every u, the medium has at most as many waves below √s as ΣZ has negative eigenvalues. Z is built from complementary energy, a constant k₀ that the element bounds by its own division, and a mass that contains what the moments do not see. The bound is of fourth order.
2. **From above** by conforming elements of second degree.
3. **All phases.** Boxes of phases are decided from the waves of their centre with exact terms of first order, the energy of second order kept (it is not negative), and a count of the eigenvalues. The phase is put into the unknowns by symmetric matrices that stand for a multiplication, which also couple means and slopes on a side; with them the constants are those of the plane waves of the material (1.4826 where 1.4825 is the limit) instead of 1.6 (first order) and 2.9 (second order) times as large.

**Considered and not used:** non-conforming elements with a penalty and constants from the literature (tried: the penalty is ten times too weak for elasticity); λ_h/(1 + κ²λ_h) with the rigid part as the only mass (derived and tried first: second order, 2 % off with 8 pixels where the present bound is 0.15 % off); a first-order bound for the phases; interval arithmetic (the margins are 10⁴ times the bound of the rounding error of the count; the rest of the arithmetic is not bounded).

**Limits:** media that are constant in pixels or voxels; linear waves without loss; infinitely many cells; exact arithmetic up to margins.

## Known before this commit

More than usual was seen while the theory was found. *Prototypes outside the repository:* uniform media in the plane at one phase, two lattices, N = 4, 8, 16 (never above the plane waves; 2·10⁻⁴ to 1.5·10⁻³ below with 8 pixels); the example of 2009 with 16 and 32 pixels; the square inclusion of DY20; an ellipse without symmetry. *These modules:* the same uniform media and the example of 2009 (λ₃ ≤ 17.2864, λ₄ ≥ 19.1770, 106 solutions, 9 s), the square inclusion (width between 0.395 and 0.419), frames, blocks and a chessboard with real holes, a cube in 27 voxels (gap from 2.76 to 3.73, 491 solutions, 4 min), derivatives of RB2. The older tests of the waves (14) pass. Defects met on the way: a wrong derivative operator in a second version of the element (seen at once by the ratio of the energies of polynomials); an endless subdivision in space (now an error after 24 cuts); a phase looked for by a neighbourhood that hides ridges (RB2).

**Not run before this commit:** the test file. The inequality on one pixel for *all* functions of a fine space, the constants against other estimates, layered media, the random pencils, the phases inside the boxes, the missing wave, the anisotropic law, the study file and media in space other than the cube have not been looked at in any form.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| MB1 | the inequality on one pixel, for all functions of a fine conforming space (up to 882 unknowns), six pixels of different law and shape, η from 0 to 0.7; fields with linear strains; the same without the last term of the mass | least eigenvalue ≥ −1e-9; 1e-8; below −1e-3 | rounding against norms of one; the stress fields contain them; the check has to be able to fail |
| MB2 | k₁ against its closed form for scalar waves, k₀ against functions without moments | ratio in [1, 1.03] and [1, 1.15] in space; [1, 1.15] and [1, 1.75] in space | a bound may not lie below; the division into 8 and 3 parts leaves k₁/m² |
| MB3 | uniform media: plane waves between the bounds; order | never outside by 1e-9; at least 3.7, 3.2 in space | the claim; fourth order, the coarsest meshes of space have 2 to 4 voxels |
| MB4 | two layers: scalar waves of all directions, pressure and shear waves across, against closed relations | never outside by 1e-9; within 1 % with 8 pixels | the claim; interfaces on pixel edges, no corners |
| MB5 | the same medium with finer pixels: stiff corners, holes, floating pieces; pieces that touch at a corner | every lower bound below every upper one; widths fall to 0.75 at each step; lower bound 0, upper above 0.1 | the claim; the order at corners is less than two; a point carries nothing in the medium and something in elements |
| MB6 | group of six media in the plane and a cube; ω(gφ) | 8, 4, 4, 4, 1, 4, 48; 1e-6 | counted by hand; twice the digits of the residual |
| PC1 | 54 covers of random pencils with 1, 2, 3 phases against a grid and local searches | on the right side by 1e-9, within the 3 % asked for; nothing left out | the claim |
| PC2 | both covers of a medium: three random phases in every box, all eigenvalues | none on the wrong side; complete with the group and not without | the claim |
| PC3 | cover with and without symmetry | best values to 1e-3, bounds to 2e-3 | samples of a flat extremum |
| PC4 | target contradicted by a wave; a wave left out of the known ones; end of the budget | refuted with the wave; noticed three times of three; an error | the claims |
| PC5 | cost of a hundredth of the tolerance | less than 3 times the solutions | second order: independent of the tolerance once the boxes at the extremum pass; first order would need 100 times |
| PC6 | the example of 2009 | enclosures meet 17.26 and 19.19; 17.3 and 19.15 proven; below 200 solutions | published values, cut to two digits; seen before |
| PC7 | bilinear elements on 8, 16, 32 pixels against the enclosures of the medium | above the lower bounds, falling, within 2 % at 32 | they are conforming; second order with corners |
| PC8 | bound of the rounding error of the count | above the error; below 1e-6 against E | the claim; margins are above 1e-5 |
| PC9 | study file with `medium` | medium not above the mesh; open | conforming elements |
| MB7 | slow: a cube in 27 voxels | open, complete, width above 0.2 | seen before with 0.297 |

## Correction (2026-12-26, 15:4x)

The sentence of the need "for elastic waves none was found" was overtaken by a later search of the same day: certified complete gaps of elastic continua were published in the middle of December 2026 (OpenRSI-Foundation/physics-commons, problem PC-90051), seen as snippets only. See `research/01_certified_band_gaps/PRIOR_ART.md`. The checks below are not touched by this, every claim of novelty is.

## Result (2026-12-26)

First run: 12 passed, 3 failed; log `docs/olcumler/rb1_ilk_kosu.txt`. Last run: 16 passed (PC10 was added after the first run), `rb1_son_kosu.txt`. Every number below is from the last log unless it says otherwise.

**Three defects of the new modules.** (1) `PhaseFamily.counted` compared eigenvalues with the largest of them to tell which are zero; where all are zero (six floating motions of two pieces that touch at a corner) it counted rounding errors and gave up. It compares with the wanted frequency now. (2) Found by a run of a cell of 6³ voxels beside the tests: where two waves lie close together under the shift of the count, the bound of its rounding error (10⁻⁴ there) broke a rule of thumb of mine and boxes were cut for ever. The rounding error is now part of the inequality instead, and PC10 looks for phases at which no box passes, however small. (3) Found by the first design of RB2: when a better extreme value was met on the way, boxes could go on being asked for the old target, and again were cut for ever. The distance that is tolerated is a fifth of the tolerance now; PC11 switches the search for the extreme value off, so that this happens every time.

| ID | Measured | |
|---|---|---|
| MB1 | least eigenvalue −2e-13 to 2e-14 for all six pixels and η up to 0.7; linear strains 1.0e-10 (the room left on purpose in K); without the last term −0.05 to −0.7 | passed |
| MB2 | k₁ 1.016 and 1.114 times the closed forms; k₀ at most 1.04 to 1.08 times the constant of the fine space in the plane, 1.17 and 1.60 in space | passed |
| MB3 | plane waves inside at every phase; 8 pixels: 8.5e-4 to 2.7e-3 below, 1.0e-3 to 4.1e-3 above; orders 3.93 to 4.00 in the plane, 4.2 and 3.8 in space | passed |
| MB4 | 5e-4 to 3.5e-3 below, 6e-4 to 1.0e-3 above with 8 pixels | **failed in the first run by a mistake of the test**: the closed relation was evaluated for a square cell where the cell is an eighth as high |
| MB5 | widths with 4, 8, 16 pixels: stiff inclusion 4.6, 0.9, 0.3 %; holes 4.5, 1.4, 0.6 %; floating pieces 1.8, 0.15, 0.01 %; pieces that touch at a corner: 0 from below, 0.31 to 2.46 from above | first run: defect (1) |
| MB6 | 8, 4, 4, 4, 1, 4 and 48; 2e-12 | passed |
| PC1 | 36 covers, all on the right side, 3.0 % away as asked; values met up to 6.5e-6 above the eigenvalue there | **missed as registered**: (a) the 18 covers of random networks with three phases need more than 5 000 solutions each and were replaced by nine of random media on 2³ voxels, those with two phases cut from 18 to 9 for time; (b) the value met was to agree with the search to 1e-7 and differs by 4e-6: it is a Ritz value, compared with the eigenvalue at the same phase now |
| PC2 | 15 and 32 boxes, 141 random phases: at least 2.1 % away from the bound | passed |
| PC3 | the same bound to all digits, 85 and 151 solutions | passed |
| PC4 | refuted with the wave; the missing wave noticed three times of three | passed |
| PC5 | tolerances 2, 0.2, 0.02 %: 49, 92, 123 solutions | passed |
| PC6 | λ₃ of the medium in [17.2676, 17.2865], λ₄ in [19.1769, 19.1975], 106 solutions; the mesh leaves 4.5e-5 and 3.4e-5 of ω | passed |
| PC7 | enclosures 2.482 to 2.513 and 3.758 to 3.799; bilinear elements with 8, 16, 32 pixels 2.554, 2.517, 2.502 and 3.939, 3.833, 3.801 | passed |
| PC8 | error 1.4e-12, bound 2.1e-9, against E 1.9e-7 | passed |
| PC9 | mesh: no wave between 0.1403 and 0.4190 Hz; medium: none between 0.1351 and 0.3776 Hz | passed; the upper edge of the mesh is 11 % too high with 8 elements a side |
| PC10 | 230 phases on corners, lines of symmetry and between them: every small box passes | added |
| PC11 | nine covers of random media whose extreme values are met late: all end, within the 0.4 % asked for | added; it replaced a private function that became the method `extremum` in RB2, and so stopped with an error until the whole file was run again on 26 December, evening: the check was repaired, the cover not touched |
| MB7 | 27 voxels: ω₆ of the medium in [2.528, 2.764], ω₇ in [3.729, 4.277]: relative width at least 0.297; 458 solutions, 2 min; the voxels leave 7 and 11 % | passed |
| MB8 | added with the lists of laws: the same law twice changes nothing; layers of ν = 0.45 and 0.1: 6e-4 below, 1.0e-3 above; groups 8 and 2; derivatives 2e-9 | added |
