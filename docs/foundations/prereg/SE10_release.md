# SE10 — the first iterate of a step that releases the load (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; a repair of SE3, found while SE9 was checked. Production code: `HistoryProblem._start` in `fem/mesh/history.py`. Tests: `tests/toporlogy/test_release_start.py`.

## Why

The bracket of SC6 ended with an error in an environment with other library versions: the step that releases the load did not converge within 60 iterations. The designs differ there in the last digits, so another one met the weakness; it would have come on any machine sooner or later.

After a step with plastic flow the body stands on its yield surface. Its tangent there is that of further flow, and the start `"tangent"` of SE3 uses it to predict the release, which is elastic and several times stiffer. The prediction overshoots, the line search cuts it to a
hundredth, and the iteration creeps: 62 iterations in the saved step of the bracket.

## Method

The start `"tangent"` takes three steps now:

1. the tangent at the last state gives a direction, as before;
2. the law is evaluated 1e-4 of the way along it. Points that turn back are elastic there, points that go on to flow are not;
3. if the trace of any element matrix differs by more than 1e-3 from that of step 1, the direction is computed again with the stiffness of step 2.

So a first step and a step that goes on loading cost one evaluation of the law more, and a release one factorisation more. The start `"secant"`, which every regular step uses, is unchanged.

**Considered:** always starting a release with the elastic stiffness. The solver does not know which part of the body is released; the probe does.

**Known before this commit** (pilots with the method patched in from outside, scripts not kept in the repository):

- The saved step of the bracket: 62 iterations before, 2 after, same displacement to 5e-9.
- Eight steps with two reversals on four meshes (T6 and H8; uniform and with cells down to 1e-6 of the stiffness), under a prescribed load and under a prescribed displacement, 56 cases of seven laws. Under a load J2, Voce, Drucker–Prager and finite-strain J2 needed 0 to 12 iterations
  instead of 4 to 49 in the first reversal. Chaboche did not change, because its law answers a vanishing step elastically. Perzyna hardly changed. In five cases, all with grey cells, the sum of the factorisations grew, by at most 17 %. No case that converged before failed after.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| UL1 | the design of the bracket that failed (512 factors, kept with the tests), loaded in four steps and released in one: iterations of the release; displacement against the old start | 10; 1e-7 | the pilot needed 2; the residual tolerance of 1e-10 times the condition of a body with factors down to 1e-6 |
| UL2 | beams of T6 and H8 under a load, uniform and with grey cells, four laws, release and reloading in the other direction: iterations of these steps, summed, new over old | 0.5 | the pilots gave 0.1 to 0.5; two factorisations per start leave no gain above it |
| UL3 | first step from rest, step that goes on loading, elastic and viscoelastic bodies: factorisations as before and displacements of the same bits | exact | the stiffness does not change along the direction, so nothing is computed again |
| UL4 | a law that fails at the probe leaves the direction of step 1 | exact | the start must not reject a step by itself |
| UL5 | element matrices are not kept while a factorisation runs (test MM8 of SE5) | exact | memory of large bodies |
