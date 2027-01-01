# DY19 — fatigue: critical planes, invariants, random stresses with several components, design for a number of cycles (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP07 (7.2, 7.3, a part of 7.1 and 7.5). Production code: `core/critical_plane.py`, `core/spectral_fatigue.py`, `optimization/fatigue.py`, `RandomStress.damage` in `fem/multi_axis_random.py`; study files: response `fatigue`, steps `fatigue_check` and `multi_axis_random` with an S–N line. Tests: `tests/toporlogy/test_multiaxial_fatigue.py`.

## Need

`core/fatigue.py` treats one stress component, `core/random_vibration.py` an equivalent von Mises spectrum. Real points see several components that need not move together. No design can be made for a life: a stress limit is a life only when one load case with one amplitude is all there is.

## Method

Planes: the shear path on a plane has the radius of its smallest circle as amplitude, found exactly by an active set; the deviator the smallest ball in five dimensions. Four criteria for the endurance limit, two for strains. Random stresses: four matrices of spectral moments give the moments of the stress on any plane and direction as quadratic forms, and the damage formulas for scalar processes do the rest. Design: a programme of blocks of proportional cycles, Crossland's amplitude, Miner's sum written as a stress over a stress, so that a limit of one says D = 1 and the exponent of the S–N line does not spoil the scaling.

**Considered and not used:** a rainflow count inside a design (its derivative jumps when two cycles join); criteria that need more than two material limits; fits for the combination of normal and shear spectra (they are tied to materials and not derived); crack growth (WP08); composites (WP10).

**Limits:** see the notes of the modules. No measured life is compared: every statement here is about the formulas and their computation, not about a material.

## Known before this commit

`ruff` and `mypy`. The first half of the fast tests (156 of 312 files) on the state after DY16: 3321 passed, one failed (the page of claims is out of date), 80 expected failures, 3 unexpected passes, 16 skipped. **Not run before this commit:** the three modules, the study components and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| FA1 | smallest ball in 2, 3 and 5 dimensions against all balls through up to d + 1 of nine points, far from the origin; triangle; ellipse | 1e-10; 1e-12 | the reference loses digits at 100 sizes away; closed forms |
| FA2 | calibration in tension and torsion for four criteria; in phase in closed form; a quarter period apart; other axes | 1e-5, 1e-6; 1e-9; 1e-6 | 720 instants of a period; the search for a plane; the path is an ellipse |
| FA3 | the plane found against 800 000 random planes in closed form, six stresses out of phase with a mean; planes 10 degrees apart | not below the best by more than 1e-6, not above by more than 2e-4; measured | they are 0.3 degrees apart; a control |
| FA4 | Brown–Miller and Fatemi–Socie for tension and torsion | 1e-5 | closed forms on a fine grid of angles |
| FA5 | damage from moments against rainflow counts of 16 records of 400 s, three spectra, k = 3, 5, 10 | Tovo–Benasciutti 15 % for k = 3 and 5; narrow band not below 0.9 | the formula is a fit; theorem for the narrow band up to the scatter of the count |
| FA6 | six correlated components: moments of a plane against the spectrum of its stress; worst plane from moments against counts on a grid of planes | 1e-12; damage there 15 %, and at least 0.97 of the largest count | algebra; as FA5; the ranking of planes is what matters |
| FA7 | plate shaken in two directions: hottest element against counts of three motions in time; von Mises for comparison | 20 % | as FA5 with a scatter of a few per cent; k = 5 |
| FA8 | index against Miner's sum by hand, derivative against differences of fourth order, refusals | 1e-9; 1e-8 | rounding of a root of the sixth degree; differences |
| FA9 | bracket: life of the design with the least damage over that of the stiffest one, same material, both cut to 0/1 | at least 3 | the corner decides, and a fifth less stress there is a factor of 3.8 at k = 6 |
| FA10 | study files: linear in time, both kinds, refusals | 1e-12 | definition |

## Result (2026-12-25)

First run: 7 passed, 3 failed; log `docs/olcumler/dy19_ilk_kosu.txt`. Last run: 10 passed and two registered limits kept as strict expected failures, `dy19_son_kosu.txt`. No module was wrong; Dirlik's formula was written for many processes at once, and a set-up of a check was.

| ID | Measured | |
|---|---|---|
| FA1 | 1.2e-13; triangle 1/√3 of its side (half the side is 13 % less); ellipse 1e-16 | passed |
| FA2 | 4e-16 for all; other axes 3e-16 | passed |
| FA3 | 1.5e-7 to 2.1e-6 above the best of 800 000 planes; shear and normal stress on the plane 2.2e-7; planes 10 degrees apart miss 1.0 % | the first run had 720 instants, whose polygon is 5e-6 smaller than the ellipse; it has 4320 now |
| FA4 | 2.0e-11 | passed |
| FA5 | resonance 1.00, 1.00, 1.05; flat band 0.94, 0.86, 0.81; two peaks 0.98, **0.845**, 0.76 (Tovo and Benasciutti, k = 3, 5, 10); Dirlik 0.79 to 1.15; narrow band 1.03 to 1.67 | **missed as registered** for two peaks and k = 5, kept as an expected failure; in the first run the simulated spectrum went on beyond its end |
| FA6 | 4e-16; the plane from the moments has 1.04 (normal) and 1.13 (shear) times the largest count of a grid of 51 planes; damage there 0.856 and **0.816** of the count | **missed as registered** for the shear stress, kept as an expected failure: the error is that of the formula for one process |
| FA7 | 1.035 of the count, scatter 3.6 %; a von Mises stress of the same spectrum gives 0.77 of the damage at the hottest element and up to 13 times too much elsewhere | passed |
| FA8 | 1.3e-15; 2.0e-11 | passed |
| FA9 | 1.16 against 6.58 programmes: 5.7 times the life at the same volume; index 0.976 and 0.730 | passed |
| FA10 | exact; both kinds; refused | passed |

**What follows for users.**

* The two usual formulas for wide bands are **on the unsafe side** for two peaks: at k = 5 they give 83 to 85 % of the counted damage, at k = 10 76 to 79 %. The narrow-band damage is on the safe side, by up to 67 %.
* An equivalent von Mises spectrum is no substitute for a plane: at the hottest element of a plate it was 23 % too low, elsewhere 13 times too high.
* The life of FA9 is one of element centres on a mesh whose elements are as large as the radius of the corner. It ranks designs; it is not a life of a part.
* No measured life was compared: **NOT VERIFIED** against tests.

## 31 December 2026: FA5 and FA6 taken up again

The misses were those of the formula. Benasciutti and Tovo's later one, α₀.₇₅² D_NB with α₀.₇₅ = λ₀.₇₅/√(λ₀λ₁.₅), needs two more moments
and is the default now (`alpha_075`). With it the registered 15 % hold: FA5 for the three spectra and k = 3 and 5 0.955 to 1.043 (Tovo and
Benasciutti 0.845 for two peaks and k = 5, which the test keeps in sight), FA6 for the normal and for the shear stress. With k = 10 as well
the three spectra give 0.96 to 1.16; the count itself is known to 10 % only there. FA5b (slow) adds six spectra and k = 8 and 10: 0.86 to 1.07 for k ≤ 5 and 0.86 to 1.25 for k = 8 and 10; Tovo–Benasciutti down to 0.67, Dirlik down to 0.78.
The formula was taken from memory and compared with the review of Dirlik and Benasciutti (Metals 2021, 11, 1333), which names the factor
and the parameter; the paper of 2006 itself was not read.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_multiaxial_fatigue.py::test_fa5_two_peaks_as_registered` | method fixed | itself |
| `test_multiaxial_fatigue.py::test_fa6_damage_as_registered` | method fixed | itself |
<!-- /vv_kapanan -->
