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
