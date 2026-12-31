# SE3 — time steps of the history solver: start, line search, step control (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP09-T1 of
`docs/advanced_mechanics_materials_research/`. Production code: `fem/mesh/history.py` (`step(start=, line_search=, energy=)`,
`advance`, `tangent_check`, `integrate`, `StepResult`, `HistoryPath`), `solvers/newton.py` (a problem may bring its own force scale,
`measure`; `StepRecord.order`), `solvers/diagnostics.py` (`StepCost`, `tangent_check`). Tests: `tests/toporlogy/test_history_newton.py`.

## Why

`HistoryProblem.step` wrote the prescribed displacements into the first iterate and left the interior where it was. The whole
increment then acts on one row of elements, whose strain is larger by the number of elements along the part. On an H8 bar
with J2 plasticity a step of 0.4 % was rejected from 24 × 6 × 6 cells on (prototype P04), and T10 bars were rejected at 0.05 %, a quarter
of the yield strain (FA12 in SE2).

## Method

The solver gives up its own loop and uses `solvers/newton.py`. No second Newton system is added; the shared one learns that a
problem can define its force scale. Three starts besides the old one ("boundary"):

- **tangent**: K_ff Δu_f = −(R_f + K_fp Δu_p) at the last state;
- **secant**: the last increment, scaled to the new load; only while the load keeps its direction (cos ≥ 0.95) and its size (factor 5);
- **auto**: secant, else tangent; tangent again when the iteration from the secant fails.

The line search is the existing one (Armijo, residual merit). `advance` halves a rejected step through the existing
`continuation.load_control`.

**Not done: splitting the strain increment at a failing point.** The split update has a consistent tangent only with the
derivative of the state update with respect to the previous state. The constitutive contract does not have it (WP15-T2).
Without it Newton would lose its quadratic convergence.

**Explored before this commit** outside the library (not the tests below): the starts with and without line search on bars of
H8 (n = 2, 4, 6) and T10 (n = 1, 2) under end displacement, laws J2 linear, Perzyna, Drucker–Prager (not associated), finite J2 and
Chaboche. "auto" with line search was the only variant without a rejected step and needed the fewest factorisations. The
default therefore becomes "auto" in a second commit, after the complete suite has run with it; in this commit the default is the old
start.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| HN1 | default call: J2 (H8, Q4), finite J2, generalised Maxwell, GTN; loading and unloading | the previous loop, written in the test | bit for bit: u, stress, state, reactions, iterations |
| HN2 | J2 bar 32 × 8 × 8, two steps to 0.4 % (acceptance of WP09-T1) | the old start rejects the second step (control) | both steps accepted |
| HN3 | elastic step on H8 and T10 from the tangent start | — | no correction needed; T10 rejected by the old start (control) |
| HN4 | the converged state does not depend on the start: J2, Chaboche, finite J2 | the four starts with each other | u ≤ 1e-8, stress ≤ 1e-7 of the yield stress |
| HN5 | six problems that were not explored: notched bar with unloading, cantilever under end force with reversal, torsion with reversal, punch on a Drucker–Prager block (Q4 and T6), upsetting of a finite-strain block, relaxation of a viscoplastic bar | — | every step accepted with "auto" and line search; the old start for comparison, not a criterion |
| HN6 | GTN bar of P04: largest single step (acceptance of WP09-T1) | the old start (5e-4) | 1e-2 accepted (20 times) |
| HN7 | line search: unloading step of the J2 bar that fails without it | without it: rejected (control) | accepted |
| HN8 | rollback: state, u, secant after a rejected step; repetition | a run that never failed | bit for bit |
| HN9 | `advance`: rejected steps are halved, the end time is met exactly, growth after two successes, stop at `dt_min`; the same accepted times stepped by hand | — | bit for bit |
| HN10 | `tangent_check`: J2, finite J2, Drucker–Prager; negative control: a law whose tangent is 5 % too stiff | — | ≤ 1e-6; asymmetry > 1e-3 for Drucker–Prager; control > 1e-2 |
| HN11 | `negative`: perfect column under end shortening past its buckling strain | dense eigenvalues of the tangent at every step | equal; zero before and positive after a change |
| HN12 | cost and record: counts of evaluations and factorisations, order of convergence of a finite-strain step | — | exact; order ≥ 1.7 |
| HN13 | energy balance: work of the reactions against stored energy plus dissipation, J2 bar, 4, 8, 16, 32 steps | — | mismatch falls with the step, order ≥ 0.9; end-point rule equals ∫ σ:Δε to 1e-10 |
| HN14 | refusals | `ValueError`, `StepRejected` with its record | — |

HN13: with the end-point rule R_{n+1}·Δu_p = ∫ σ_{n+1}:Δε dV holds exactly for equilibrium (virtual work). With the trapezoidal rule the
work of the reactions differs from Δψ + D by the error of the backward Euler step, which is first order.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_history_newton.py -q -s -p no:randomly -p no:cacheprovider`;
log `docs/olcumler/se3_ilk_kosu.txt`.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/se3_ilk_kosu.txt`, at `36c7d65`): 24 passed, 3 failed, all three in HN1.

- **HN1 failed in the test.** Its path unloads the J2 bar from 0.4 to 0.3 %, an elastic step, and the previous loop rejects that step too
  (as it does a GTN step from 2e-4 to 5e-4). The new code with the old start rejected it in the same way, so there was nothing to compare. The
  check now compares rejections as well (run 2, `se3_ikinci_kosu.txt`): 27 passed.
- **A weak case of HN5:** the cantilever never yields, because H8 cells lock in bending. A T10 cantilever that yields was added after the first run
  (post hoc): accepted.

| ID | Measured |
|---|---|
| HN1 | bit for bit in five problems, rejections included |
| HN2 | 8 019 unknowns: 4 and 7 iterations, 12 factorisations; the old start rejects the second step |
| HN3 | no correction in an elastic step, H8 and T10; the old start rejects T10 at 0.05 % |
| HN4 | u ≤ 1.4e-9, stress ≤ 1.5e-9 of the yield stress between the starts |
| HN5 | all steps of the six problems accepted; the old start fails in the first step of the notched bar and of the torsion, and later in the T6 punch and the relaxation |
| HN6 | GTN: one step of 1 % in 6 iterations (old start: 0.05 %) |
| HN7 | unloading step: 5 iterations with one shortened correction (0.47); rejected without the search |
| HN8, HN9 | bit for bit; 6 rejected attempts for a limit of three iterations, end time exact |
| HN10 | best errors ≤ 2.4e-10; asymmetry 5.1e-2 for Drucker–Prager; the law that is 5 % too stiff shows 4.8e-2 |
| HN11 | 0, 0, 0, then 2 negative eigenvalues from 2 % shortening on, equal to the dense count in all ten steps |
| HN12 | counts exact; order 2.55 |
| HN13 | mismatch 1.1e-2, 5.1e-3, 2.4e-3, 1.1e-3 (orders 1.05, 1.08, 1.17); virtual work to 9e-13 |
| HN14 | refusals as registered |

**HN11 is worth a sentence.** The iteration converges on the straight column at 2.5 to 5 % shortening although that equilibrium is unstable
in both bending planes. Only the count of negative eigenvalues says so; `stability=True` asks for it.

## The new default (second commit, 2026-12-24)

`step` now starts with "auto" and line search. Two older tests failed at once and showed two faults of the new start:

- **Unloading to a stress-free state** (A03b, tol 1e-11). The residual was measured against the largest force of the iterates. The old
  start always had a large one, by accident: its first iterate strains the outermost elements. The new start goes straight to the
  unloaded state, where all forces vanish. The scale now includes the force at the start of the step. (Run 1 of ASM_FEA had
  met the same fault in another form.)
- **A step without free unknowns** (A02) ended in an error of the factorisation. It now ends after one evaluation.

**Complete fast suite with the new default:** 4 999 passed, 17 skipped, 116 expected failures, 6 rounding-level passes, 0 failed
(`docs/olcumler/se3_tam_takim.txt`; Linux, two processes).

**Records that changed:**

| Record | Before | Now |
|---|---|---|
| ASM_D2e DX02 (GTN bar, 20 steps) | strict expected failure since the first run | passes with its preregistered thresholds: 5 iterations at most, reaction balance 2.2e-11 |
| ASM_FEA A03 (Mooney–Rivlin, Δλ = 0.05) | strict expected failure | passes: worst 1.2e-13 |
| SE2 FA12, J2 T10 | strict expected failure | passes: both solvers agree to 5.7e-15 |
| H6e (rollback of a creep step) | a step with `max_iter=0` was rejected | the new start needs no correction there; the test asks for the old start, because a rejection is its subject |

HN1, HN2, HN3, HN5 and HN7 compare with the old start and now ask for it by name. No threshold was changed.

Since [SE10](SE10_release.md) the start `"tangent"` meets the end of the unloading step of HN7 without any iteration, so its negative control starts from `"boundary"`: rejected without the search, 6 iterations with it. HN12 counts one evaluation more in a first step.

## Addition of 31 December 2026: a secant that fails is not tried again in every step

A wall that turns is stretched by its secant. With the transverse shear of the solid shell taken at the height of the point (FD_C04) the iteration from
there no longer came back in 25 rounds for the metal gutter of SH1, turned by 2° in a step, and `"auto"` found the state from the tangent in three, after 25 lost
ones, in each of 50 steps: 278 s where it had been 70 s. `"auto"` now begins with the tangent after a secant has failed, until the tangent fails in its turn; the state
of a restart knows of it. SH1 takes a quarter of the time that it took before the change of the element, and where no secant fails every iterate is what it was
(`test_sh1b_after_a_lost_secant_the_steps_begin_with_the_tangent`).

**What stays open:** a body that can still move is solved without a word when its load is balanced (HN14); the smallest pivot is in the
factorisation report, but no limit is set on it. Splitting a strain increment waits for WP15-T2.
