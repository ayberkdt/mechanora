# FD_D06 — modes from a vibration test, beside the calculated ones

Task D06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** The library calculated modes and could not read a test. The rational function of `solvers/rational.py` finds poles in clean samples; with noise it fits the noise. Nothing told a user whether the calculated modes of a part are those that were measured, or which number of the file would have to change.

**Method.** `solvers/modal_test.py`, module notes: H1, H2, coherence and the variance of every response from records (steady noise or taps); a sum of modes fitted to all responses at once with the residues eliminated, each number weighted by its variance, one mode after the other as long as it is worth its numbers; what a window does to a resonance is part of the sum and not an error of it. `execution/part_modal_test.py`: partners by shape at the sensors, sensors that are held back, numbers of the file sought by least squares with what is known about them as a prior (`optimization/identification.py`, which was there). Section `modal_test` and a limit of the same name in analysis files.

**Sources.** Bendat and Piersol, Welch, Golub and Pereyra, Schwarz: from memory, not read. What is taken from them is compared with other code or with simulated scatter. The transform of a window's autocorrelation is derived in the notes.

**Known before this commit.** Trials with five modes, two of them 2.5 Hz apart: found in responses with 0 to 5 % noise, in steady noise and in taps, with errors of the size of their error bars. In these trials the first criterion for a new mode (lines as independent data) let modes in that were not there when a decaying window was used; the number of lines that scatter together is in it now. A plate from a file (MT9) had been tried. Of the checks below MT2, MT3, MT7, MT8, MT10, MT11 and MT13 had not been calculated in any form.

| ID | Check | Limit | Reason |
|---|---|---|---|
| MT1 | H1 and coherence of a record against `scipy.signal` (csd, welch) with the same segments | 1e-10 | the same sums in another code |
| MT2 | 300 simulated tests with noise in the motion: mean square of the error of H1 over the stated variance, over the band; overlap 0, 0.5 and 0.75 | 0.85 to 1.15 | 300 tests know a variance to 8 %; the mean over lines is better |
| MT3 | noise in the force with a tenth of its power: H1 over the truth; H2 over the truth | 0.909 ± 0.01; 1 ± 0.01 | 1/1.1; a hundred averages |
| MT4 | five modes in responses with noise of 0.1, 1 and 5 % of the peak, 40 draws each: right number of modes; root mean square of error over error bar, for f and ζ | 95 % of the draws; 0.8 to 1.25 | 200 numbers know a root mean square to 5 % |
| MT5 | steady noise, Hann window, half-power widths of 1.9 to 5 lines: ζ | 3 % | two records of 400 s know it to about 1 % |
| MT5 | the same fitted without the window in the sum: ζ of the narrowest mode is more than 20 % off or it is split in two | as said | control: the check can fail |
| MT6 | taps whose motion has not died down at the end (5 % left), without noise, with a decaying window: f; ζ | 1e-5; 1e-3 | the relation is exact; the rest is what is cut off |
| MT7 | shapes with unit modal mass from the driving point, noise 0.1 %: against the true ones | 1 % of the largest number | ten times the noise |
| MT8 | two modes a quarter of their half-power width apart, two forces, noise 0.1 %: both found; f and ζ within four error bars | as said | the residues of two forces tell them apart |
| MT9 | the example, a free plate whose E is 6 % lower than in the file: E; frequencies afterwards; response of a sensor that was held back | 0.5 %; 0.1 %; 5 % not explained | made with the same mesh, 0.3 % noise |
| MT9 | verdicts: 5 % passes, 2 % fails; page, text, vtu | as said | frequencies are 3 % off |
| MT10 | E and ρ of a free plate sought together | the finding `not_seen` names at least one; frequencies agree within 0.1 % | only E/ρ is in the frequencies |
| MT11 | a hammer that goes round seven places and one sensor, against one hammer and seven sensors: f, ζ; MAC of the shapes | 1e-3, 3 %; 0.999 | reciprocity |
| MT12 | against `sdypy-EMA` (least-squares complex frequency), separated modes, clean responses: f; ζ | 1e-4; 1 % | another method in another code |
| MT13 | blows: found, a double blow left out, one without a whole segment left out; refusals with their places | as said | — |

**Falsifiers.** MT4: errors more than twice the error bars. MT5: ζ of a mode with two lines in its width off by more than 10 %.

**What the tests can show.** That modes, error bars and numbers come back from data that a program made. All data here are synthetic; no measured plate was available (the data sets of the plan are on hosts that cannot be reached from here).

**Not here.** Universal files (UFF), roving hammers in many files, output-only tests, damping of a file from a test, shapes in the update.

## Result

First run (`docs/olcumler/fd_d06_ilk_kosu.txt`): 14 passed, 2 failed, MT12 skipped there and passed in the environment that has the other code. No limit was changed.

**A mode too many (MT11).** With a hammer that goes round and one blow at each place nothing tells how much a response scatters. All lines had been given the same weight, and at the strongest resonance, where the noise of the forces is largest, a seventh mode was found beside the true one. The scatter is now estimated from what the modes leave, with two shares: one of the largest value of a response (noise of the sensor) and one of the mean square over the forces of the same sensor (noise of the forces goes into all of them). The other checks do not use this path, their numbers did not change.

**A fault of the test (MT1).** The record has no force above 0.42 of its rate; there H1 is rounding over rounding, 1e-9 apart from SciPy's. The comparison is made where there is a force.

| ID | Measured | Verdict |
|---|---|---|
| MT1 | below 1e-10 where there is a force | met after the correction of the test |
| MT2 | 0.999, 0.999, 0.995 | met |
| MT3 | 0.910 for 0.909; 1.002 | met |
| MT4 | five modes in 40 of 40 draws at each noise; f 0.98, 0.98, 0.99; ζ 1.01, 1.02, 1.04 | met |
| MT5 | 0.88 % at most, with 1.9 lines in the width; without the window in the sum the narrow modes are split in two | met |
| MT6 | f 6e-9; ζ 5e-7 | met |
| MT7 | 0.13 % | met |
| MT8 | 100.0004 and 100.5001 for 100 and 100.5; ζ 0.99990 and 1.00028 % for 1 % | met |
| MT9 | E 66.006 for 66 GPa, error bar 0.27; frequencies 7e-5; 0.60 % not explained at the sensor that was held back | met |
| MT10 | ρ named, its error bar 0.73 of the one before, that of E 0.69; frequencies 5e-5 | met |
| MT11 | f 3e-5, ζ 1.7 %, MAC 0.9999 | met after the correction |
| MT12 | f 2.5e-6, ζ 1.1e-4 from `sdypy-EMA`; both from the truth as much, this code 1e-13 | met |
| MT13 | as said | met |

**Falsifiers.** None spoke.

**What was looked at besides.** Two modes 2.5 Hz apart at 95 Hz with 1 % damping: the least-squares complex frequency method of `sdypy-EMA` gives one pole at 97.06 Hz for both; the sum of modes here gives both. That is one trial and no judgement of that program.

**State.** The plan asks for a reader with the origin, rate and units of the data, an identification, and a report on sensors that were held back; it accepts synthetic data with known frequencies and dampings and forbids a claim about real parts without a data set. That is so. NOT VERIFIED with any measured part.
