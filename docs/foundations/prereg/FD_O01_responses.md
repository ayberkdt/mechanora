# FD_O01: what a response is, and what its number belongs to

Plan item O01 (response contract). Branch `foundation/g5`. Written with the code and the tests, before the first run of the tests.

## Need

A design is found from numbers: objective, limits and their gradients. Three things about these numbers were not data anywhere, and two of them could go wrong without a word. Measured on the code of `23ba1b8`:

* **A response that has lost its graph counted as an optimum.** `Study.evaluate` skipped a response that needs no gradient, so its gradient was zero. With the objective `torch.tensor(float((x̄²).sum()))` a run stopped after two iterations with `converged = True` and an optimality residual of 0.0.
* **A checkpoint of another problem was continued.** It named the domain, the optimizer and the responses, but not the loads, the material or the supports. A run saved with a tip load of (0, −1) and ν = 0.3 went on with (3, 0) and ν = 0.1; its history has 195 and then 465.
* No response said its unit, where it has no derivative, or what it takes for granted.

## What was there

One `Response` interface and an algebra on it (`compose.py`), finite differences (`diagnostics.gradcheck`), the classes of points without a derivative (`events.classify`), a register of assumptions, unit systems, a digest for tables of numbers (`core/digest.py`), checkpoints. They were not connected. Nothing of them is written anew.

## Method

* `responses.Meaning`: the dimension in the words of `units.py`; `smooth`, `kinks`, `none` or `constant`, with the designs where a derivative is missing; names of the register of assumptions. Every response class of the package has one, wrappers take that of their parts. The physics and the interpolations name their assumptions too.
* `Study.evaluate` raises `DerivativeRefused` for a response that offers no derivative, and for one whose value is not connected with the design.
* `contract.model_digest(study)`: SHA-256 over the public attributes of the domain, the physics, the loads, the filters, the interpolation, the schedule, the responses and the limits. Not in it: what a run writes (each class names it in `not_the_model`), the solver, the optimizer. Functions are named in `left_out`.
* A result carries the digest and the state of the continuation. `contract.confirm(study, result)` calculates the returned design again and refuses a result of another model. A checkpoint is refused on another digest.
* `contract.check_responses(study)`: 16 evaluations along a random direction. The slope comes from Ridders' table of central differences, the order from the remainder of the one-sided values, the class from `events.classify` on the same values.
* `toporlogy validate FILE --derivatives` prints that table. `summary.json` and the report show units, assumptions and the digest.

**One more fault found while reading:** `MinEigenvalueKS(scale=…)` forgot the scale given by the user at the start of every run (`reset_scale` set it to None). It keeps it now, as `BucklingKS` does.

## Sources

Ridders' table: C. J. F. Ridders 1982, Adv. Eng. Softw. 4(2), 75–76; **not read**, it is Richardson's extrapolation with the smallest estimated error. Timoshenko's and Bernoulli's beam and the wall of layers are textbook formulas, derived in the tests.

## Known before this commit

`validate --derivatives` was run on five examples: errors from 5e-13 to 2.4e-7, order 2.00. The digest of all 31 examples stayed the same over three iterations, after the attributes that changed had been named. No other test was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| RC1 | cantilever of four layers of Q9 cells, L/h = 20: derivative of the compliance by the modulus of the outer and of the inner layers against Bernoulli's beam of layers | 2 % | shear and the clamped end are left out of the formula |
| RC1 | the same: Σ E ∂c/∂E = −c | 1e-10 | exact for any mesh |
| RC2 | a wall of three layers, heat through it: thermal compliance and its derivatives by the three conductivities | 1e-9 | exact for linear cells |
| RC3 | every response of the eleven studies of `test_taylor_remainder.py`, 2 directions | 1e-6 | the plan |
| RC3 | their orders where rounding does not cover the remainder | 1.8 to 2.2 | second order remainder |
| RC3 | heat and load, a cooled plate, a finned radiator (coupled physics) | 1e-5 | the plan |
| RC4 | the larger of two compliances at a design where both are the same: class, and the gradient is that of one side | directional; 1e-3 | the slopes are extrapolated from one side |
| RC4 | the same response without a word about its kink | verdict "kink not announced" | |
| RC4 | a gradient that is 1 % wrong | verdict "wrong derivative" | |
| RC5 | an objective without a graph, one that says `none` | refused by name | |
| RC6 | 31 examples: every number of the resolved file times 1.01 (without `run`, `optimizer`, `schedule`, `output`, `post`): the digest changes | all | a number that counts must be seen; exceptions are listed with a reason |
| RC6 | digest after a run, in another process, with another optimizer, with another tolerance of the solver | the same | |
| RC6 | a checkpoint with another load, material, support, limit | refused | |
| RC6 | the same checkpoint in the same study goes on | the same bits | |
| RC7 | the values of 13 responses in millimetres, metres and kilonewtons | 1e-9 of the power that the declared dimension asks for | exact but for rounding; the power of time is not measured, the unit of time is always the second |
| RC8 | every response class of the package and every physics of the file catalogue | declared, names in the register | |
| RC9 | `confirm` on a result; on the result of another load; on a stored value changed by 1e-6 | 1e-12; refused; refused | the same calculation once more |
| RC10 | eight thicknesses of a sheet, convex: `Study` with MMA against SciPy's SLSQP with finite differences | 1e-4 | the plan's constrained small problem |
| RC11 | `run` and `validate --derivatives` on an example: units and digest in `summary.json` and in the page, exit codes | as said | |

## Falsifiers

A number of a file that changes a value and not the digest. A response of the package whose measured dimension is not the declared one. A kink on a random direction of the eleven studies that the response does not announce.

## What the tests can show

That gradients, dimensions and digests agree with the values the code calculates. Not that a response is the right one for a part.

## Not here

Derivatives at a kink that an optimizer could use as a set (subgradients). The unit of a response made from a function. Responses of laminates and shells are in the table of RC8 but not in RC7.

## Added after the first run, before its own first run

RC6 asked that every number of a file change the digest. Many numbers of a file change no value: the density in a static problem, the modulus of a laminate file, a radius that picks the same nodes with 1 % more. What must hold is this:

| ID | Check | Limit | Reason |
|---|---|---|---|
| RC6b | the same examples and numbers: where digest and state of the continuation stay the same, all values at a design with densities from 0 to 1 do too | 1e-9 | rounding |
| RC6c | the resolved file of every example (what a run writes as `config.resolved.yaml`) gives the same digest | equal | it is meant for doing the run again |
| RC1b | Σ E ∂c/∂E = −c for a cantilever of L/h = 4 | 1e-10 | the registered one, L/h = 20, had 3.4e-10; not blind |

The reasons of RC9 were missing in the registered table and were filled in when the slice was closed; no limit was touched.

## Result

Runs: `docs/olcumler/fd_o01_ilk_kosu.txt` (first and second), then the corrections below. No limit was changed.

**What the slice found in the code.** An objective without a graph (a value computed with `detach()` or rebuilt from NumPy) gave a zero gradient, and a run with it ended after two iterations with `converged = True` and a first-order residual of 0.0. A checkpoint written for one load and one material was continued by a study with others, without a word. The resolved file of a flow study could not be read again (`supports: []`). All three are closed.

**Faults of the tests.** The harness took the scale of a constraint from a tensor of single precision, which gave errors of up to 1.3 % that belong to nobody (RC3: buckling, connectivity). RC1's reference had no shear energy. RC6 asked the wrong question; RC6b and RC6c ask the right ones.

| ID | Measured | Verdict |
|---|---|---|
| RC1 | −0.09 % and −0.2 % of Bernoulli's beam of layers with shear | met after the correction of the reference |
| RC1, energy | 3.4e-10 for L/h = 20; 1e-10 allowed | missed; RC1b, L/h = 4: met |
| RC2 | 1e-11 | met |
| RC3 | every response of the eleven studies below 1e-6, order 1.85 to 2.07; heat and load 8e-10, cooled plate 2e-11, radiator 4e-13 | met after the correction of the harness |
| RC4, RC5 | directional; "kink not announced"; "wrong derivative"; refused by name | met |
| RC6 | the digest is the same in another process and with another optimizer; another load, material, support or limit: refused; continued: the same bits | met but for its first row |
| RC6b, RC6c | no example with the same digest and other values; every resolved file gives the digest of its file | met |
| RC7 | 1e-13 | met |
| RC8 | 71 response classes, 14 kinds of physics | met |
| RC9 | 1e-12; refused; refused | met |
| RC10 | 2.3e-10 | met |
| RC11 | as said | met |

**Falsifiers.** The first one spoke in the form that RC6 had: numbers that change neither digest nor value. None that changes a value was found.

**Added after the slice.** `describe` and `confirm` have the names `describe_responses` and `confirm_result`, because other modules had the short ones. The mass of a laminate whose thicknesses are fixed has a derivative of zero and says so; it was refused at first (found by `test_lo7`).

**State of O01.** The criteria of the plan are met: 1e-6 for the simple cases, 1e-5 for the coupled ones, a missing derivative is refused, and neither a detached objective nor another model gives a false success.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_response_contract.py::test_rc1_energy_as_registered` | check corrected | `test_response_contract.py::test_rc1b_energy_of_a_cantilever[4.0]`, `[20.0]`, `[50.0]` |
<!-- /vv_kapanan -->
