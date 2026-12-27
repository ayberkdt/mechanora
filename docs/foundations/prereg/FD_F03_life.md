# F03: how long a part lasts under loads that come again

Task F03 of `docs/foundation_plan/plan/02_WORK_PACKAGES`, gate G2. Base commit `9bd4d55`.

## Need

The audit of 26 December 2026 for F03: cycle counting, Basquin's line, the strain life, Goodman, Smith–Watson–Topper and Miner's sum are there as functions of numbers (`core/fatigue.py`), a programme of blocks is there as a response of the optimisation, but the analysis of a part says "no fatigue": nothing connects the stresses of its load cases with a life. Gerber is missing. No measured curve comes with the library.

## Method

- `material: {fatigue: {…}}`: the amplitude of a fully reversed stress over cycles, as a line in logarithmic scales (`strength`, `life`, `k`, the words of the optimisation) with the `range` where it is known, or as measured points. What a mean stress does has no default.
- `fatigue: {NAME: {blocks: […]}}`: a programme of factors of the load cases, block after block, each block `cycles` times. The stress at a place is the sum of the elastic stresses of the cases. The cycles are counted for the whole programme repeated without end, those between the blocks included, without writing it out: Σ (n_b − 1) count(B_b) + count(B₁B₂…).
- Counted is the normal stress of a material plane, and twice its shear stress with the first invariant as the mean. Under uniaxial stress both are the uniaxial method. The worse of the two decides, on the worst plane of the worst place (`fem/mesh/life.py`).
- All states multiples of one: the planes are known and every place is calculated. Otherwise places are taken in the order of an upper bound of their damage that holds for all planes, until no other can be worse.
- `limits: [{life: NAME, lower: n, safety: s}]`. A curve ends at its last point. The verdict uses the data alone: a cycle beyond the last point does at most as much as one there and at least nothing, one above the first point ends the life after one cycle or later. `PASS` if the least life that these and the mesh (stress larger by its spread at that place) allow reaches n·s, `FAIL` if the most does not, else `UNVERIFIED` with the share of the damage that comes from beyond the data.
- An endurance limit holds if no cycle at the place is above it; otherwise the small cycles count by the prolonged line.
- A sharp corner has no life (F02), and a material without a curve makes a `PASS` impossible.
- A part with a history is refused: its stresses do not add, and a life from its strains is not calculated.

## Known before this commit

`closed_cycles` was compared with the older `rainflow` for 2400 random rows (no difference); the formula for blocks with written-out programmes for 300 random uniaxial cases (no difference above 1e-6); the search of planes with the older `worst_plane` for four random histories (2e-9 of the damage). 20 000 places with random stresses under 14 states took 1.1 s. The example `rocker_arm.yaml` was run and its page looked at. Nothing was compared with a closed form, with the two packages or with a life that somebody else calculated.

## Checks

`tests/toporlogy/test_part_life.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| LP1 | Counts of `rainflow`: the example that the package `rainflow` 3.3.0 publishes (201 values, ten ranges); 300 random histories against the package `rainflow`, half of them whole numbers with ties | the same counts, ranges and means to 1e-12 | a count is right or wrong; the ranges are differences of the same numbers |
| LP2 | `closed_cycles` against `rainflow` 3.3.0, what a third repetition of a history adds to two, and against `fatpack` 1.3.0, which counts repeated histories itself (whole numbers, since it sorts into classes) | the same to 1e-12 | that is what "repeats without end" means |
| LP3 | The formula for blocks against written-out programmes, two load cases, up to 4 blocks of up to 6 states and 7 repetitions | the same cycles to 1e-12 | exact by its derivation |
| LP4 | A bar in tension from a file (Q9), R = −1, 0, 0.5 and 10, without mean stress, Goodman, Gerber, SWT: life against the closed form | 1e-9 | constant stress; the solver leaves about 1e-13, the exponent multiplies it |
| LP5 | A bar under a random row of 400 states of one load: damage against `fatpack` (its own counting, Goodman, line and Miner's sum) | 1e-9 | the same rules in another code |
| LP6 | A steady tension with a bending that alternates (Q9): life at the outer fibre and its place | 1e-7 | the linear stress is in the element; the smooth stress adds rounding |
| LP7 | Pure shear: twice the shear stress decides, `normal` gives the principal stress; tension and shear 90° out of phase: amplitudes of the worst planes in closed form; the older `worst_plane` for ten random histories | 1e-9; 1e-5; 1e-6 | constant stress; 720 states on a turn miss the largest value by up to 9.5e-6; the search ends at turns of 1e-8 rad, where the maximum is flat |
| LP8 | The bounds: for 400 random places and programmes every place calculated alone; the search over all of them gives the same worst place and damage, and no bound is below a damage | 1e-6; none | what the search promises |
| LP9 | A hole in a plate (Kirsch's field on the outer edge) from zero to tension: life against the one for three times the load, at the edge of the hole | 10 % | F02 measured 0.2 % for this stress; k = 6 makes 1.2 % of it, and the same allowance as there (1.5 %) 9 % |
| LP10 | Verdicts: data that reach far enough, end too early, begin too late; an endurance limit with and without larger cycles; the mean above the ultimate strength; compression only by SWT; a load that never changes | as calculated by hand | the plan: no extrapolation without a flag |
| LP11 | The same part in millimetres and metres; the programme from a table; `where`; two materials with different curves; one of them without | 1e-9; the same; as said | the units of a file and of the table |
| LP12 | A sharp inner corner, a mesh that is too coarse at the hole, a yield stress that is passed | `UNVERIFIED` with the reason; the interval of the life holds the one of a fine mesh; warning | F02; the uncertainty has to be real |
| LP13 | Mistakes in the file, each with its place: no mean, two forms of a curve, points that do not fall, unknown case, rows of different lengths, a history, an unknown programme, a table that is not one | as said | the rule of this file format |
| LP14 | The example: page, printed text, `results.json`, field in `fields.vtu`, `--check` | as said | the example |

Before and after: the numbers of the older examples.

**Falsifiers.** Any difference in LP1 to LP3. LP5 above 1e-6. A place in LP8 with more damage than the one reported. LP9 above 20 %.

## What the tests can show

That cycles are counted as other codes count them, that the stresses of a part are put together as the programme says, that the plane and the place are the worst ones, and that the arithmetic of curve, mean stress and Miner's sum is right. Nothing about the life of a real part: no measured life is compared here, the curves are invented, and Miner's rule is known to miss effects of the order of the loads.

## Not here

Lives from the strains of a history (epsilon–N, Neuber), Walker's and Morrow's means, scatter bands, notch sensitivity and the mean of a stress over a distance for a life, welds, temperature, crack growth, a measured curve in the library (none could be read from here).
