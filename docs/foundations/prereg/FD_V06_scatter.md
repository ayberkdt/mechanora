# FD_V06 — a part whose numbers scatter

Task V06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** `optimization/uq.py` draws, propagates and estimates with intervals, correlated numbers included; the audit had missed that. What was missing: a part of a file that is run with numbers that scatter, distributions taken from a table of measurements, a verdict on how often a limit is missed, influences of numbers that move together, and the way from a calibration to the scatter of a part.

**Method.** Section `scatter` (`configuration/scatter_section.py`), `analyse FILE --scatter` (`execution/part_scatter.py`), a share `input` in the error budget of [V05](FD_V05_error_budget.md). A table of specimens is used through its predictive distribution: a multivariate t, not the normal distribution of its mean and covariance.

**Sources.** Clopper-Pearson and order statistics as in the older code; the predictive distribution of a normal sample and partial rank correlations are standard and from memory.

**Known before this commit.** The example ran with 400 draws. No registered test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| UP1 | bar with a normal force, 400 runs of the file: mean and deviation of the stress, share above a limit | inside the 99.9 % intervals of the closed form | linear and Gaussian: the plan |
| UP2 | force and thickness lognormal and correlated 0.6: the stress is lognormal with a known deviation; without the correlation another one | as UP1; 4 standard errors apart | closed form |
| UP3 | the same draws by an own sampler of the closed form (other generator), 20 000: the shares agree | 99.9 % interval | independent Monte Carlo |
| UP4 | error of the mean against the number of draws, 50 seeds, 25 to 1600 draws | exponent -0.5 ± 0.05 | the plan: convergence with count and seed |
| UP5 | tables of 5 and 12 specimens, 4000 of each: how often the next specimen is above the 95 % quantile of the predictive draws; and of a normal distribution fitted to the table | 5 % ± 1 %; above 6.5 % for 5 | exact property; what a plain fit hides |
| UP6 | influences: two numbers correlated 0.9 of which one has no effect | partial below 0.15, plain above 0.6 | the plan: no misuse with correlations |
| UP7 | a law of plasticity calibrated from tests with 1 % scatter, 40 invented laboratories: share of them in which the 95 % interval of a notched bar's force holds the true force | 0.85 to 1.0 | held-out answer of a model; 40 trials |
| UP8 | verdicts: PASS, FAIL, UNVERIFIED with the number of draws that would do; draws that fail count as missed; the same seed gives the same digest | as said | the plan |
| UP9 | refusals with their place; command, report, share `input` in the budget with `--meshes` | as said | names of the file |

**Falsifiers.** UP1 or UP2 outside the intervals: one check in a thousand may do that by chance.

**What the tests can show.** That scatter that was stated is carried through correctly. The distributions themselves are statements of the file. Rare events need many draws: 367 without a miss for one in a hundred, 3688 for one in a thousand.

**Not here.** Fields that scatter in space, methods for rare events, measured scatter of a real material (the table of the example is invented).
