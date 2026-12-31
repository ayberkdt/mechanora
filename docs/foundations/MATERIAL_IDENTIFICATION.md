# Material identification from test data (WP20 D03/D05)

Module `src/toporlogy/optimization/material_identification.py`, tests `tests/toporlogy/test_material_identification.py`,
record `docs/foundations/prereg/D_identification.md`. It extends `optimization/identification.py` (`Observations`,
`identify`, `weighted_rms`). **Every number in the tests is synthetic. No real material data exists in this repository
slice; real-data validation (WP23 D8) is NOT VERIFIED.**

**From the tables of several specimens to a material card** there is one command, `python -m toporlogy calibrate FILE`; see the last section.

## Methods

| Problem | Reference fit | Nonlinear fit |
|---|---|---|
| Relaxation M(t) = M∞ + Σ A_i e^{−t/τ_i}, Pa, s | fixed log-spaced τ: non-negative least squares on (X x − y)/σ (`scipy.optimize.nnls`), σ_i = rel_sigma · y_i | θ = (M∞, A_i, ln τ_i), analytic Jacobian, `identify` from a stated list of start sets (amplitudes of a start = NNLS at its τ), lowest cost wins, τ sorted |
| Norton ṗ = A f(T)(σ/σ_ref)^n, f = exp[−Q/R (1/T − 1/T_ref)] | ordinary least squares of ln ṗ on (1, ln σ/σ_ref, −(1/T − 1/T_ref)/R): exact for noise-free data | `identify` on ṗ (σ_i = rel_sigma · ṗ_i), analytic Jacobian, default start = the log-linear solution |

A is the rate at σ_ref and T_ref (user-supplied, recorded in the fit). Time in s, stress / modulus in Pa, T in K, rate in
1/s, Q in J/mol (R = 8.314462618, as `core/creep.py`).

## Identifiability

`identifiability_report` takes the weighted Jacobian (∂(model/σ)/∂θ), scales the columns by typical parameter sizes
(Prony: the largest modulus; Norton: 1, 1, R·T_ref so that Q' = Q/(R T_ref) is dimensionless) and reports

* singular values, condition number (inf when the smallest is 0), rank at `RANK_RTOL` = 1e-8;
* the **weakest combination**: the right singular vector of the smallest singular value (unit norm in the scaled
  coordinates, largest component positive), named per parameter, and a one-line `describe()`;
* `std_nominal` (assumes the stated σ) and `std_residual` (× the residual standard deviation, only for m > p), both in
  parameter units; both are `None` when the Jacobian is rank deficient at `RANK_RTOL`: no number is better than a wrong
  number;
* `practically_unidentifiable`: condition > `COND_LIMIT` = 1e4 (an arbitrary but stated flag).

The report uses the full design, not the active set of the sign constraint, so a degeneracy cannot hide behind an NNLS
zero. It is local and linearised: it assumes the model and the noise level are right and says nothing about model error.
A fit with `identifiable == False` returns numbers (NNLS or minimum-norm), but no recovery is claimed.

Verified degeneracies (synthetic): relaxation data only on 1e-3 … 1e-1 s with branches at 10 s and 1000 s (condition
8.0e8; weakest combination ≈ +0.71 A_1000 − 0.70 M∞); Norton data at one temperature (exactly rank 2 of 3; weakest
combination = the derived (g, 0, −1)/√(1+g²) mixing ln A and Q'). The same designs with well-spaced times (condition 21)
or two temperatures are identifiable. A derivation that failed: the preregistered expectation of a finite nominal std for
the first case (the covariance is undefined at that rank; [`vv_kapanan.md`](../vv_kapanan.md)).

## Data records and provenance

`MaterialDataRecord` carries the arrays, one unit string per array (known units in `UNIT_FACTORS`; degC is refused),
`source` (`synthetic` / `measured`), a non-empty `origin`, a `license` (required for measured data), a sha256 checksum of the
arrays (serialisation documented in `_checksum`) and a `ValidityBox` (default: the data range of time, or of stress and
temperature). The fits accept SI records only; other units must go through the explicit `convert_to_si`. A fit keeps the
record's box and checksum, and `predict` / `predict_rate` raise `ValidityBoxError` outside the closed box (no
extrapolation). Missing provenance, unknown or wrong-kind units, non-finite / non-positive / empty / mismatched arrays, a
wrong checksum and a box that does not contain the data all raise `ValueError`.

Negative control: the same Norton rates written per hour and labelled "1/s" fit with A larger by exactly 3600 (n and Q
unchanged); labelled "1/h" they are refused until converted.

## What is verified (synthetic only)

Noise-free recovery of Prony amplitudes (fixed true τ) and of Norton A, n, Q (log-linear and nonlinear) to ≤ 1e-13
relative; free-time recovery from three stated start sets; held-out prediction at times / conditions inside the box;
1 % multiplicative noise: the true parameters inside 3 linearised standard deviations (seed 7, z within 0.6), the
standard deviation equals a dense numpy reference, held-out error 0.2 %. Not verified: any real material, correlated or
non-Gaussian noise, model discrepancy, profile likelihood or bootstrap, joint creep + relaxation fits, WLF / cure kinetics,
Stats-Lab adapters.

## From the tests of specimens to a card (M07)

`optimization/calibration.py`, `configuration/calibration_file.py`, `execution/calibrate.py`; tests `tests/toporlogy/test_calibration.py`, record `docs/foundations/prereg/FD_M07_calibration.md`, examples and the keys of the file in [`examples/calibration/`](../../examples/calibration/README.md). The other functions of this page are for laws with a time or a temperature and stay as they are.

| Question | What the command does |
|---|---|
| Which laws and tests | Mooney–Rivlin, Yeoh, Gent, Arruda–Boyce, Ogden: pulled in one direction, a wide strip, in two directions. J2 with saturation and Chaboche: a bar along any path of strains. The law itself answers, with its free sides solved by Newton's method |
| How the numbers are found | weighted least squares (`identification.py`) from several starts; Yeoh's law along its border C20 = −√(3 C10 C30), metals in logarithms of their numbers. A bar is integrated exactly from one point of its table to the next, so its numbers do not depend on how many points were recorded |
| What the tests cannot tell | rank and condition of the derivatives, and error bars larger than a number that must be positive. The numbers are named and there is no card |
| How good the law is | misfit of every test; the distance of the points in units of their scatter (`spread`); the correlation of neighbouring differences (`pattern`), which is near 1 when the law has another shape than the data; the fits without one test |
| Tests that nobody looked at | `held_out: true` takes a test away before bounds, starts and fit; `accept` in the file is the limit for it |

**Error bars** come from the derivatives at the best place. They are right where the law is nearly linear in its numbers over the length of the bars. Next to a border they are not: a bar of metal with 1.5 % scatter does not tell a hardening of 700 MPa from none, a third of the fits end at zero, and the bars are those without the border. The command says that a number ends at its border. Points of a curve that follow each other, because a machine records faster than its error changes, count as fewer; the page says as how many. An error that is the same along a whole curve is in no error bar.

**Steps of a history.** The implicit steps of an analysis have an error that the fit does not have: the numbers belong to the rate equations. For Chaboche's law the page says when the steps are too large for the backstress (finding `steps`).

**Checked** (invented data): numbers come back to 2e-14 without scatter; with scatter the true numbers lie inside 95 % bars as often as they should (60 to 120 draws a law); the same numbers and bars from the normal equations and from MINPACK to 1e-4 of a bar; the force in a part that uses the card is that of the law to seven digits. **Not checked:** a measured material.
