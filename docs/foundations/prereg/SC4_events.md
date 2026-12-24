# SC4 — responses without a derivative, and load histories that jump (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP15-T4 of `docs/advanced_mechanics_materials_research/`, step 5 of Sprint C
and section 3.3 of the implementation program. Production code: `optimization/events.py`, `SolvedHistory.trace` and the check in `SolvedHistory.gradients`
(`optimization/history_adjoint.py`). Tests: `tests/toporlogy/test_events.py`.

## Why

The prototypes P09 and P17 showed that an adjoint returns a number at a kink and at a jump as well, and that this number can have the wrong size or the wrong sign. Until now nothing in the library told
the user.

## Method

- **`classify`** looks at a response along one direction, at 0 and at ±span·2⁻ᵏ (17 values). On each side it separates a finite slope, a step that does not shrink, and a quotient that does not
  settle. Five classes: smooth, piecewise smooth, directional, discontinuous, undefined.
- **Kinks in a history:** the points within 1e-6 of the yield stress from a switch are counted (since SC2); the gradient now carries the class "directional" then.
- **Jumps in a history:** a jump needs a point that softens. Between the two ends of each step the work (σ(ε_n) − σ(ε_{n−1}))·(ε_n − ε_{n−1}) is computed with the update of that step. Where it is negative
  the step is repeated in halves, always following the half in which the strain of the softening points changes more. If a part of at most 2⁻³ to 2⁻¹⁰ of the step carries less than a fifth of the strain,
  the path is continuous. If not, or if no equilibrium is found on the way, `DerivativeRefused` is raised.

**Considered and rejected before anything was run:** comparing the displacement of a step with what the tangents at its two ends predict. Behind a complete crack the end tangent is so soft that it "predicts" the
jump.

**Known before this commit:** forward runs of the bar of EV5 with the existing solver (script kept outside the repository): with small steps the solver rejects the step in which the load should drop at
once, with and without line search. Nothing of the new code was run but ruff and mypy.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| EV1 | 200 random functions of each of four classes; 100 noisy ones; a border inside the range, with and without being told | all | the functions are built so that the feature is at least a sixth of the smooth part, far above the thresholds of the code |
| EV2 | six events and seven responses: a contact closes, a point yields (two responses), a point softens, two eigenvalues cross (smaller one, KS of both), a limit point. Class; both slopes against closed forms where they exist | exact class; 1e-3 | acceptance of WP15-T4 asks for five events. The slopes are extrapolated from 17 values, with an error of the order of the square of the last step, 1e-6 to 1e-3 |
| EV3 | the adjoint a billionth before and behind the first yielding: closed forms of both derivatives; class; count | 1e-6 | the distance is 1e-9 and the tangent changes by a finite amount across the switch, not within it |
| EV4 | the central difference at the kink equals the mean of the two slopes, which is wrong on both sides by at least a tenth | 1e-3; 0.1 | negative control for the usual gradient test; the mean is exact for a function with two straight sides, up to its curvature |
| EV5 | a bar with one softening cell in series with 8 elastic ones, stepped over the sudden drop: refused, with the right step; with 2 elastic cells the softening is gradual: accepted, and the gradient agrees with differences | exact; 1e-6 | acceptance: no derivative at a jump. The border between the two is 4 cells, by the slope of the softening. Differences as in SC2 |
| EV6 | six continuous paths, among them one near the collapse load, full reversals in one step and creep: none is refused, and for the laws that cannot soften no step is repeated | exact | a check that stops good designs would be switched off |
| EV7 | the trace of every step of a plastic path ends as continuous and changes nothing in the problem; the jump of EV5 is found where the closed form puts it | share 0.2, bits, bracket | the threshold of the code; the trace works on its own copy; bisection |
| EV8 | the gradient is the same without the check | bits | the check only looks |

**Expected difficulties:** the step over the drop may not converge; EV2 for the two eigenvalues, whose difference is close to the tolerance of the eigenvalue solver at the smallest steps.

## Not in this slice

A derivative *through* a jump. P17 found a jump term for one bar; whether it can be computed in a finite element model, where the critical state has to be found first, stays a research question. Contact, phase field and
cohesive cracks have no adjoint in the library; `classify` works on them, as on any function.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sc4_ilk_kosu.txt`, at `81b2704`): 14 passed, 4 failed.

- **EV1, defect of the code:** 9 of 200 smooth and 6 of 200 kinked functions were called undefined. The code fitted an exponent to |f(h) − f(0)|, and that means nothing where the difference passes through zero. The fit is gone; a
  vertical tangent is recognised by a quotient that does not settle.
- **EV5, faults of the checks:** one bar was given strengths per point, for which the damage law offers no derivative; it is now built from two laws (`MaterialRegions`). The other had one step too many behind the complete failure.
- **EV7, weak result:** the jump was reported "between 0 and 1 of the step", because the search stopped at the first half that did not converge. `trace` was written anew: it walks through the whole step in parts that change
  the strain by at most a quarter, and halves the part until it fits or is shorter than 2⁻¹⁰. The registered share of a fifth became a quarter with it.

**Run 2:** 17 passed, 1 failed. EV5 with gradual softening was refused, wrongly. Its last step ended behind the complete failure of the weak cell, and there the *equilibrium* solver rejects any further step: all forces are a millionth of
what they were, and the relative tolerance lies below the rounding of K u. This is a limit of `HistoryProblem`, found here and treated separately (SE8). The check now ends before the failure. In the same run the right side of the limit
point was called finite, because its quotient was judged by the scale of the other side; each side now has its own.

**Last run** (`docs/olcumler/sc4_son_kosu.txt`): 18 passed.

| Event | Class | Left | Right | Closed form |
|---|---|---|---|---|
| contact closes, compliance | directional | −2.500e-4 | −5.000e-4 | −2.5e-4, −5e-4 |
| a cell yields, displacement | directional | −4.079e-3 | −2.500e-3 | within 1e-3 |
| a cell yields, plastic strain | directional | −2.632e-3 | 0 | within 1e-3 |
| a cell softens, stress | directional | 3.00e6 | −7.50e5 | 3e6, −7.5e5 |
| two eigenvalues cross, smaller one | directional | 5.11e-4 | 4.6e-6 | none used |
| the same, KS of both | smooth | 2.58e-4 | 2.58e-4 | none used |
| limit point, displacement | discontinuous | — | vertical | jump −1.35 |

- **Jump in a finite element path (EV5):** refused at the right step and between 0.0195 and 0.0203 of it; closed form 0.0196. With two elastic cells instead of eight the same law gives a derivative that agrees with differences to 3.9e-11.
- **No false alarm (EV6):** in the six continuous paths no point softened, also with non-associated Drucker–Prager.
- **Price:** 7 % of the reverse pass where nothing softens. A softening step is repeated in about ten parts (29 parts for three steps).

**What this does not show:** `classify` looks along one direction and at one design. The search inside a step sees no jump that carries less than a quarter of the strain change of the softening points, and calls a path steeper than 250
times its mean a jump. Jumps were tried on a bar only. A derivative through a jump is still not available: P17's extra term holds for one bar with one drop, and its conditions are in `17_PROTOTYPES_REVISITED.md`.
