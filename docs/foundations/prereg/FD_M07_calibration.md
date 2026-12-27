# M07: from the tests of a material to its card and into an analysis

Task M07 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP03_Materials.md`, gate G2. Base commit `2a3ad5d`.

## Need

The audit of 26 December 2026 for M07: the pieces are there (weighted least squares, rank of the sensitivities, material cards with classes and covariances, data sets with roles), but no way leads from the tables of several specimens to a card, and an analysis file cannot read a card at all. The plan asks for a "reproducible calibration artifact (data hash, params, fit, holdout, identifiability)", and accepts it when it can "recover identifiable synthetic parameters within statistical tolerance; report nonidentifiable; holdout metric preregistered, not fitted threshold".

What it means for a user today: whoever has pulled three strips of rubber writes a script of his own to get C10, C20 and C30, does not learn that such strips say nothing about the bulk modulus, and types the numbers into the analysis by hand.

## Method

- **`python -m toporlogy calibrate FILE`** (`configuration/calibration_file.py`, `execution/calibrate.py`). The file names a law, the tables of the tests, their scatter, what is given and not fitted, which tests are held out and how far away they may be. Out come `calibration.json`, `card.yaml` and `report.html`. The card is written only when the tests determine every number that was fitted.
- **The answer of a law to a test** (`optimization/calibration.py`) is asked from the law of the library itself, with Newton's method for the sides that are free: five laws of rubber pulled in one direction, as a wide strip and in two directions; J2 with saturation and Chaboche's law for a bar that is strained along any path.
- **The fit** is `optimization/identification.py` as it was, from several starts. For Mooney–Rivlin and Yeoh, which are linear in their numbers at constant volume, one start is the solution of the linear problem. Yeoh's law ends at C20 = −√(3 C10 C30); the fit moves along that border and not into it. The numbers of a metal are fitted as logarithms.
- **Derivatives of a bar test** come from `core/update_derivative.py`, which had no user outside of topology optimization: the update is differentiated at all steps at once and the state carried along the path. No difference is formed.
- **What the tests cannot tell** comes from the rank and the condition of the derivatives (`identifiability_report`), and from error bars that are larger than a number that must be positive. The numbers are named; there is no card then.
- **Tests that are held out** are taken away before bounds, starts and the fit are made. The limit for their misfit stands in the file.
- **`material: {card: FILE}`** in an analysis file takes the law, the numbers in the units of the card, their classes and error bars, and the digest of the card. A history says where the part is stretched or strained farther than the tests of the card went. Older cards of the repository can be used the same way.

## Known before this commit

The code was tried while it was written.

- Invented rubber (Yeoh, C10 0.45, C20 −0.02, C30 0.002 MPa, 1.2 % scatter), three tests: 0.4524 ± 0.0031, −0.0210 ± 0.0010, 0.00212 ± 0.00009; held-out inflation 1.35 %. This is `examples/calibration/rubber.yaml`. With other scatter of the same size: 0.4491 ± 0.0016, −0.0199 ± 0.0005, 0.00199 ± 0.00005.
- κ free: 373 ± 1299 MPa, named as not seen. Mooney–Rivlin on the same data: points 5.0 times farther away than their scatter, pattern 0.74, held-out test 4.0 %: a limit of 5 % would have passed the wrong law there.
- The first version of the fit stuck at Yeoh's border in seven of eight starts; that is why the coordinates changed.
- Invented steel (Chaboche, two terms, 142 points, 8 numbers fitted): with differences three starts took 502 s and one found the best place; with the exact derivatives eight took 105 s and three found it; with logarithms 38 s and seven. The derivatives agreed with differences of fourth order to 1e-11 to 5e-10.
- `examples/calibration/steel.yaml`: E 205 057 ± 680, yield stress 239.8 ± 1.5, C 45 763 ± 1100, γ 304 ± 6, Q 79 ± 34, b 8.4 ± 4.7 for 205 000, 240, 45 000, 300, 60, 12; the held-out test 1.09 %. Without the cyclic test the same fit gives b = 177.
- A block of rubber and a bar of steel were calculated from their cards; the bar in metres gave 365.88, −387.81 and 393.24 MPa, the law alone 365.876, −387.813 and 393.235. The warning about the range of the tests came when it should.
- Times of single fits were measured to choose the numbers of draws in CL4.
- Not run before this commit: `test_calibration.py`; that is, the closed forms, the statistics, the two other ways to fit, the cases that are not determined except κ, what is held out, the bytes, the units, the mistakes, the cards of the handbook.

## Checks

`tests/toporlogy/test_calibration.py`. All data are invented by the laws themselves.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| CL1 | Force over first area of the five rubber laws in the three tests against the derivative of the energy at constant volume, written again and taken by a complex step; κ = 1e3 to 1e6 MPa | 2e-5 for the largest κ, each step of ten makes the difference 5 to 20 times smaller | what is left is the change of volume, stress over κ, of first order |
| CL2 | Derivatives of a bar test by every number of J2 and Chaboche against differences of fourth order; ν | 1e-7 of 300 MPa for a change of the whole number; 1e-9 for ν | the differences lose about nine digits; the stress of a bar with free sides does not contain ν |
| CL3 | Data without scatter: seven laws, starts that do not know the numbers, up to eight numbers | 1e-6 of each number, misfit 1e-7 | the path of a bar is solved to 1e-10 of the yield stress and the conditions of these fits are below 1e4 |
| CL4 | 60 draws of the scatter for Mooney–Rivlin and Yeoh, 120 for Gent and J2: how often a number lies within 1.96 error bars, the square of the distance with the correlations against its χ² distribution, the mean | four standard deviations of each of these statistics for that many draws; p of the distribution at least 1e-4 | right error bars miss it in about one of a thousand runs; error bars that are a quarter too small fail 120 draws with a probability above 99 % |
| CL5 | The same data by the normal equations on the closed forms (Mooney–Rivlin, Yeoh) and by MINPACK (Gent, one term of Ogden), κ = 1e6 MPa: numbers, error bars, correlations | 1e-2 of an error bar; 1e-3; 1e-3 | the closed forms leave out stress over κ, about 1e-5, against a scatter of 2 % over 35 points |
| CL6 | κ of a rubber, ν of a bar, C10 and C01 from a wide strip alone, a bar that does not yield: are the numbers named, is there no card, is the exit code 1; is there a card when the missing test or number is added | as said | the plan: "report nonidentifiable"; in a wide strip only C10 + C01 appears |
| CL7 | Nonsense in the table that is held out, and that table taken away: numbers, error bars, remarks; the verdict with a limit, with the nonsense and without a limit | the same to the last bit; confirmed, refuted, not judged | the fit must not see what is held out, not even through a bound |
| CL8 | A rubber that stiffens (Yeoh), fitted to a stretch of 2.6, held out to 4: Yeoh and Mooney–Rivlin with the limit 5 %; a scatter stated three times too small | Yeoh confirmed, Mooney–Rivlin refuted and its spread above 1.5; spread 3 within four standard deviations, error bars grown by it to 1e-3 | five times the scatter of 1 %, written down before; Mooney–Rivlin has no term that turns upward |
| CL9 | The chain: tables, command, card, analysis in metres and newtons of one cell that is moved like the test, for seven laws; beyond the range of the tests; the covariance of the card | 1e-7 of the force; the warning; 1e-9 | Newton's method of a history ends at 1e-8 or below; the numbers go through text with 16 digits |
| CL10 | Two runs in two folders; one digit of one table changed | the same bytes in all three files, no path of the computer; that digest changes and no other | the plan: "reproducible calibration artifact (data hash, …)" |
| CL11 | The same tests in kPa, and as columns of strains with a scatter in percent | 1e-7; a tenth of an error bar | only rounding of the scales; the largest measured stress is not the largest true one |
| CL12 | Eighteen mistakes in a file; cards that an analysis refuses; a card of a handbook in a part against the bilinear law by hand; a file without a date; the two examples | each at its place, exit code 2; as said; 1e-7; no card; three error bars and the held-out test confirmed | the rules of these files; a bar with linear hardening is one division |

**Falsifiers.** Error bars in CL4 that are wrong by more than a quarter. A card from tests that do not determine its numbers. Any influence of a held-out table on the numbers (CL7). A part that answers differently from the law of the fit (CL9).

## What the tests can show

CL1, CL4 and CL5 show that the fit is the one that statistics prescribes, for data that come from the law and scatter independently. CL6 to CL8 show that the command says so when tests are not enough, when a law is wrong, and when the scatter was guessed too small, on the cases that are written down here. CL9 shows that a part sees the material that the tests saw. **No real material is confirmed by any of this.** The plan asks for a "real public coupon if available"; the repository has the record of one set (`cyclic_steel_epfl`), and its files could not be fetched here. That part stays NOT VERIFIED until somebody runs the command on measured curves.

## Not here

Tests with a rate, a temperature or a time (Prony series and creep have their own functions in `optimization/material_identification.py`); specimens that are not uniform, such as notched bars; compression with friction; damage by the first stretch of a rubber; Hill's law; profiles of the likelihood instead of a covariance; error bars of a part from those of its card (the covariance is in the card, nobody carries it through an analysis yet). Correlated errors along a curve, which real machines have, make the error bars too small; the page says that they rest on independent points.
