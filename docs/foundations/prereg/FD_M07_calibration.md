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

## Result

First run (`docs/olcumler/fd_m07_ilk_kosu.txt`): 57 passed, 2 failed, 1 error.

- The error was a fault of the tests: a helper was called `tests_of`, and pytest took it for a test.
- CL7 failed by a fault of the test: the remarks may differ by one that speaks of the table that is held out itself ("another shape than this test"). Numbers, error bars, borders, starts and the fits without one test were the same to the last bit.
- CL4 for J2 is a missed expectation, see below.

| ID | Measured | Verdict |
|---|---|---|
| CL1 | at most 1.1e-5 for κ = 1e6 MPa; every step of ten makes the difference ten times smaller | met |
| CL2 | at most 1.7e-11 of 300 MPa; ν changes the stress by 3e-10 MPa | met |
| CL3 | at most 4e-13 (Ogden, four numbers), J2 2e-14, Chaboche with eight numbers 5e-14 | met |
| CL4 | Mooney–Rivlin: 95 and 95 % inside, mean square 2.16 for 2, p = 0.57. Yeoh: 92, 87 and 95 %, 3.14 for 3, p = 0.49. Gent: 95 and 94 %, 2.10 for 2, p = 0.64 | met |
| CL4, J2 | not every draw determines the rate, and in about one of three the hardening ends at zero | **missed as registered**, strict expected failure |
| CL5 | first run: numbers 2.3e-04 of an error bar, error bars 7.8e-4, correlations 3.3e-4 off; after the repair below 1.1e-04, 9.5e-6 and 2.2e-7 | met |
| CL6 | the numbers are named in all 4 cases, no card, exit code 1; a card as soon as the missing test or number is there | met |
| CL7 | as said; the held-out misfit is 1.1 % of the right table and 183 % of the nonsense | met after the correction of the test |
| CL8 | Yeoh 1.6 % (confirmed), Mooney–Rivlin 32.4 % (refuted), its points 1.73 times farther away than the scatter; spread 2.94 for a third of the scatter | met |
| CL9 | the forces agree in the eight digits that are printed, limit 1e-7, for seven laws | met |
| CL10, CL11, CL12 | as said; handbook card 251.109704 MPa both ways; the examples at most 1.3 error bars off | met |

**CL4 for J2.** The registration expected right error bars for a bar with 25 points and 1.5 % scatter. That test does not tell a hardening of 700 MPa from none: the error bar is about 1100 MPa, a third of the fits end at the border zero, and in some the rate has an error bar larger than itself. The command says both, so the expectation was wrong and not the command. Two draws of the same bar with less scatter were added after the first run (`test_cl4_a_metal_and_the_size_of_its_scatter`), and they showed something that was not expected either:

| Scatter | Inside 95 % | Mean square in the ellipse, for 5 | Sum of squares at the truth above the best, for 5 |
|---|---|---|---|
| 0.05 % | 96, 93, 98, 99, 98 % | 5.44 (p = 0.10) | 5.27 (p = 0.16) |
| 0.2 % | 96, 93, 98, 98, 98 % | **8.36** (p below 1e-3) | 5.27 (p = 0.16) |

The single error bars are right in both. The best place is the best one: the sum of squares at the truth lies above it as the χ² distribution wants. But with 0.2 % the numbers that fit nearly as well no longer lie in the ellipse that the covariance describes, because hardening, saturation and rate can replace each other along a bent line. Whoever draws samples from the covariance of such a card gets metals that do not fit the tests. Therefore a fit now has `bend`: how much the sum of squares one standard deviation away along the axes of the ellipse differs from that of a straight law. It is 1e-5 for the laws that are linear in their numbers, about 0.1 for Gent's law and for J2 with 0.05 %, and 1.1 in the middle of the draws with 0.2 %. From 0.5 on the page says that the correlation must not be used to draw samples.

**Found on the way**

- In CL5 the numbers of Yeoh's law agreed with the normal equations to 7.6e-13 of an error bar, much better than they should with a finite κ. The fit had not moved from its start, which is that solution: for κ = 1e6 MPa the rounding of ln J was larger than the changes that the fit looks for. The stress that rounding leaves on the free sides acts in all directions and is now taken off the answer; its noise fell to 2e-14 MPa for every κ up to 1e9.
- The first version of the warning about the range of the tests looked only at the times of the report, with a calculation of its own. `HistoryProblem` compares every step with ranges already; it now also has ranges for the cells of one material (`limit`), and the card brings them. With `extrapolation: forbid` in the card the history stops there. `test_cl9_whose_range_it_is` was added for this.
- **A fault in older code.** In a drawing, the sides of a rectangular hole, or of a rectangle inside, had the names `left`, `right`, `bottom`, `top` like those of the part, unless the file named them. `where: left` then held and loaded the side of the hole too, without a word. A plate of 20 by 10 mm with a hole of 4 by 4 mm moved by 24 % less and had a stress 41 % too high. Such sides are called `hole1.left` and `ring.left` now (`test_found_by_use.py::test_fu11_a_hole_has_names_of_its_own`).
- **A fault of this branch.** A support on a line inside a part ended the report with an exception, because G2 asked for the normal of its faces to find planes of symmetry. Lines inside are left out there.

**Falsifiers.** None spoke for what the command promises: no card without determined numbers, no influence of a held-out table, no part that answers differently. The bars of CL4 are right within a quarter; the ellipse of J2 with 0.2 % scatter is not, which is why `bend` exists.

**State.** The acceptance of the plan is met with invented data. "Real public coupon if available": none is available here, NOT VERIFIED.

## Correction after the slice was closed

A second look on the same day found an error of principle that none of the checks above could see. The fit integrated a bar with one implicit step of the library from each point of its table to the next. Such a step is wrong by an amount that grows with its length, and the invented tests were made with the same steps, so data and fit shared the error and the numbers came back to 1e-14. With curves that did not come from the fit, here the same law with 40 steps between two points, the numbers of the steel in the example were these (true value 100 %):

| | E | yield stress | C | gamma | Q | b | misfit |
|---|---|---|---|---|---|---|---|
| steps of the points (as closed) | +0.1 % | −2.9 % | **+28.8 %** | **+26.2 %** | −20.7 % | +87.1 % | 0.4 % |
| exact between the points (now) | −0.0 % | +0.1 % | −0.6 % | −0.6 % | +1.5 % | −2.8 % | 0.01 % |

The misfit of 0.4 % would have looked like a very good fit. J2 without a backstress and linear backstresses are not touched: their implicit step is exact when a bar is pulled.

- **Repair.** Between two points a bar flows in one direction, and the rate equations of J2 and Chaboche have a solution there: exponentials in the plastic strain, which is the root of one equation (`calibration._bar`). The derivatives by the numbers come from complex steps through it. `core/update_derivative.py` is not used for this any more; it is right for the implicit step, and that was the wrong thing to fit. A fit is four to ten times faster as well.
- **New checks** (CL13, limits written with the test): against the rate equations integrated by SciPy (DOP853) 3.1e-10 MPa (limit 1e-6); the implicit steps of the library come closer in proportion to their number, 27, 4.57, 2.36 and 1.2 MPa for 1, 8, 16 and 32 steps between two points, and their extrapolated limit is 0.04 MPa off (limit 0.3); more points in the table change nothing (1.7e-13); curves made with 64 steps give E, yield stress, C and gamma to 0.4 % and Q and b to 1.6 % (limits 1 and 3 %).
- **Changed checks.** CL2 compares the new derivatives (at most 4.8e-12 of 300 MPa). CL9 for Chaboche can no longer ask for 1e-7, because the history of the part has the error of its steps and the fit has not: with 8, 32 and 64 steps a turn the force is 3.3e-3, 5.4e-4 and 2.5e-4 off, of first order, and the extrapolated force agrees to 4e-5 (limit 1e-3). The tables of `steel.yaml` were made again with the exact answer: C 45 596 ± 1000, gamma 303 ± 5.
- **What it means for an analysis.** The same error sits in every history with Chaboche's law, and the page only spoke when work and energies were 5 % apart. It now says when the steps are too large for a backstress: a bound from the growth of the plastic strain in a step (finding `steps`, above 3 % of the largest stress; in CL13 the bound is 48 MPa where the error is 27).

**Points that follow each other.** The same second look asked what happens with the tables that a machine writes: thousands of points whose errors run along the curve. Error bars that take every point as a test of its own vanish with the number of points. The fit now looks at the correlation r of neighbouring differences: n points count as n (1 − r)/(1 + r), and the variance is that of a least-squares fit with such errors (`counts`; the remark names the number). CL14: 200 points a curve with r = 0.9, 60 draws, two seeds: the true numbers lie inside 95 % bars in 92 and 95 % of the draws, with bars of single points in 32 and 33 %; 200 points count as 10, by theory 10.5. A first version left out that a fit hides a part of the correlation, about (2 + 4 r)/n; it gave 82 % (limit 84 %) and was corrected, not the limit. Without a correlation beyond chance nothing changes: CL4 has the same numbers as before.

Two smaller things: a rubber that was tested in one way only gets a remark that its answer to other ways rests on the law, and tables whose columns are separated by semicolons or tabs are read with decimal commas (CL11).

**What to learn from it.** Invented data that are made with the function that is fitted test the search for the minimum and nothing else. The registration should have asked for data from another way of calculating; it does now.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_calibration.py::test_cl4_error_bars_of_curved_laws[j2]` | finding | `test_calibration.py::test_cl4_a_metal_and_the_size_of_its_scatter[0.0005-True]`, `[0.002-False]` |
<!-- /vv_kapanan -->
