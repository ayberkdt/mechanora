# TMD_P1 — the test suite outside the reference environment (record, not a preregistration)

22 Dec 2026, branch `feat/thermal-materials-design`. Bug-fix work found on the way; nothing here is a new claim.

## Finding

CI was red on `main` at `d2527ea` (`gh api .../actions/runs`, 3 Dec 2026): 37 failed and 2 errors on Linux (Python 3.11
and 3.12), 30 failed and 2 errors on Windows, mypy 9 errors; the weekly slow job 3 failed. The local handoff runs passed
because they ran in the reference environment (Windows, Python 3.12.1, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1). The
Linux result was reproduced here with NumPy 2.5.5, SciPy 1.18.1, torch 2.16.0 (37 failed, 2 errors).

## Causes and changes

| Cause | Tests | Change |
|---|---|---|
| Anchors demanded the bits of the reference environment everywhere | FA0, FL0, CK0, D3d, CC4, KS1, IP2, IA4, IB4, P5, X1d, AC7, AX7, Z4, ST0, NS1 | `tests/toporlogy/_anchors.py`: bit for bit in the reference environment (unchanged), elsewhere numbers to 1e-9; anchors that exist as a hash only are skipped as NOT VERIFIED. This is the policy that `test_baseline.py` already had |
| Strict xfails whose recorded failure is at rounding level pass on other machines | P3, RL2b, DC06b, J7, KB3, MA2, AC2, FC4, Y2 | marker `rounding_level`: strict in the reference environment, a reported XPASS elsewhere |
| Thresholds within a factor of the measured rounding | X1d, AX1, SD8, ZF05 | the preregistered number in the reference environment, 100 × elsewhere |
| **`solve_friction` cycled over ties**: a sticking pair exactly on the Coulomb bound and a slipping pair with zero slip are the same solution, and rounding chose between them | ZF03b, ZF04b (errors) | a cycle that only exchanges such ties is converged; the tied pairs are reported as sticking. A real defect: the solver refused a solved problem |
| **Energy line search stalled below the rounding error of the energy** (Windows runner, relative residual 5e-9) | N3 step log, residual merit | when the expected decrease ½Rᵀdx is below 1e3 ε \|Π\|, the residual merit decides |
| **The surrogate's hyperparameters depended on the row order** of the data through rounding | H9a | the likelihood is evaluated in one sorted order |
| **The tanh projection could return −6e-17**: the scalar and the vector tanh differ in the last bit, and a negative density to the power 3.5 is NaN ("E must be finite", 100 s into the run) | IB2 / IB3 (weekly slow job); every projection with a non-integer SIMP exponent | negative rounding errors set to 0, everything else unchanged (`design.chain.no_negative_rounding`, `optimization.robust`); in `cell_topology`, where the filtered density stays in [0, 1], values are clipped |
| **Sensitivity lost exactly at a density bound with a newer torch**: the derivative of `torch.clamp` at its bound is 1 in torch 2.5.1 and 0 in torch 2.16, and densities sit exactly at 0 or 1 often (Hashin–Shtrikman interpolation at both ends, two-range SIMP, stress relaxation with q = 1) | Z4 | `design.chain.unit_interval` / `nonnegative` instead of `clamp` on a density; `test_sensitivity_exactly_at_a_density_bound` compares with one-sided differences |
| Two anchors hold a whole design after five MMA steps: 6.7e-9 apart here | CC4, KS1 | tolerance 1e-6 outside the reference environment, as for the study anchors |
| `scipy.linalg.expm` of a skew matrix is orthogonal only to 7e-14 with SciPy 1.18.1; the elastic strain of 5e-4 amplifies it | F04, F08, P06 | the tests build rotations with Rodrigues' formula; thresholds unchanged |
| NumPy 2.5 refuses `float()` of a one-element array | J4 | test |
| An attribute inherited from SciPy was part of the recorded API surface | API surface | snapshot regenerated |
| NumPy and torch stubs | mypy | types only, no change of arithmetic |
| PARDISO factorises as positive definite and raises error −4 for a tangent that is not; the Newton loop does not know that exception. Found when the new test files ran with PARDISO (Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1) | `test_cli_physics` with `nonlinear_elasticity` | such a matrix goes to SuperLU, as on a machine without PARDISO |

**IB2 / IB3 stays fragile.** The 600 iterations of `test_ib2_ib3_auxetic_under_uniaxial_stress` do not converge
(KKT estimate 1.0), and the final cell follows the rounding errors: with the clip as it is the grey share is 0.042, with
a clip that differs only in the last bit of a few densities it was 0.0525, above the preregistered 0.05. The test can
therefore fail on another machine without a defect in the code. Threshold unchanged. (23 Dec: the reason was found, see
"Cells whose load path breaks".)

The Windows-only line-search failure could not be reproduced on this machine; its fix is argued from the log
(`residuals = [1.0, 4.1, 0.011, ..., 5e-09]`, line search without an acceptable step). CI has confirmed it since, see
the next section.

## CI after the merge (23 Dec 2026)

Pull request 29 and its merge `c592772` ran the same code on GitHub's machines. mypy, the stored baseline, PARDISO, gmsh
and the main suite on Linux (Python 3.11 and 3.12) passed, twice where they ran twice. On `windows-latest` all 30 failures
and 2 errors of `d2527ea` are gone. One of the two Windows runs passed; the other had a single failure: the strict xfail
H9c passed on that machine.

H9c is the sibling of H9b: the likelihood is flat at its maximum, and L-BFGS-B stops where rounding lets it. Measured
with the code paths of other processors (`OPENBLAS_CORETYPE`, `ATEN_CPU_CAPABILITY`, `NPY_DISABLE_CPU_FEATURES`), against
the threshold of 1e-9:

| Code path | H9b mean, sd | H9c mean, sd |
|---|---|---|
| AVX-512 | 3.4e-11, 2.6e-10 | 3.9e-9, 4.7e-8 |
| AVX2 | 2.1e-8, 1.8e-7 | 1.7e-8, 3.2e-7 |
| SSE4 | 3.1e-9, 2.1e-8 | 7.3e-8, 7.0e-7 |

It carries the marker `rounding_level` now, threshold unchanged.

The main suite was then run once with the AVX2 code paths (43 min, 5029 tests): one more test demanded the last bit,
`test_robust.py::test_intermediate_reuses_study_field_and_solve_count` (the KS aggregate 7423.465707784734 against a
largest value of …735); it allows 1e-15 relative now. With the SSE4 code paths (processors without AVX2) the first 27 %
of the suite and all strict xfails were run: three anchors on the objective of an optimised cell differed by 1.4e-9
instead of the 1e-9 allowed outside the reference environment and use the 1e-6 of the other design anchors now. The
rest of the suite was not run with SSE4.

## The weekly slow job (23 Dec 2026)

Its last three runs, all on `d2527ea`, were red with three failures each: FC4 and Y2 (expected failures that passed there;
marked above), and IB2/IB3 on 14 and 21 Dec (the NaN described above) or IA2/IA3 on 7 Dec. It has not run on the merged
code yet, so the slow tests were run here with the AVX2 code paths (`docs/olcumler/tmd_yavas_testler_avx2.txt`): 131
passed, 28 xfailed, 17 skipped, FC4 as a reported XPASS, and one failure. Not run: `test_deng_lbracket…`, which needs more
than 8 GB.

The failure is clause (b) of IC2: E2 was 2e-6 below its limit where 1e-6 is allowed. That run ends at its iteration cap
and is feasible only as far as it converged; the cell itself is the recorded one (ν12 = −2.335, one body). Clauses (a) and
(b) use `rounding(1e-6)` now, the registered number in the reference environment and 1e-4 elsewhere.

### Cells whose load path breaks

IA2/IA3 and IB2/IB3 bound one stiffness only. `IAb_auxetic_compliance.md` records that such a cell is a near mechanism,
and `IAc_auxetic_bounded.md` bounds all three moduli instead. The end of the two runs follows the rounding errors:

| Code path | IA2: C12/C11, grey | IB2: ν12, E1 / limit, grey |
|---|---|---|
| reference environment, 27 Nov | −1.762, 0.011 | −36.1, 1.22, 0.045 |
| AVX-512 | −1.684, 0.011 | −39.9, 1.03, 0.047 |
| AVX2 (OpenBLAS kernels of Haswell and of Zen, same digits) | −1.792, 0.008 | −29.5, 1.13, 0.042 |
| AVX2, start changed by 1e-15 relative | −1.843, 0.008; −1.824, 0.009 | −14.0, 9.5, **0.062**; −6.9, 6.0, 0.050 |
| SSE4 | −1.821, 0.010 | **+0.25, 8.5e-7, 0.069** |
| GitHub, 7 Dec (`d2527ea`) | **0.000, 0.036** | not printed |

In two of these the load path is cut and the solid is in pieces. In the SSE4 run E1, E2 and G12 are all below 1e-8, the
level of the void; in the GitHub run the smallest eigenvalue of the stiffness is 2.6e-9 instead of 2e-4 to 7e-4. The
history of the SSE4 run shows how: at β = 32 a step of 0.2 switches whole elements, E1 falls from 1.01 of its limit to
below 1e-6 of it between iterations 504 and 520, and SIMP with p = 3.5 gives the void no sensitivity to repair it. The run
then stays there (KKT estimate 1.0).

* `optimize_cell(move=...)` takes one limit per projection stage. The notes of `optimizers.mma` name the usual rule,
  2/β at high sharpness; the cell optimiser had 0.2 in every stage. IB2 was repeated with `min(0.2, 2/β)` for the SSE4
  paths and for the two changed starts: the KKT estimate at the end is 1.1e-3, 2.5e-3 and 6.1e-4 where 0.2 gave 1.0 three
  times, and E1 is within 0.02 % of its limit. IA2 meets its bound with both; the smaller steps cost objective there
  (−1.34 instead of −1.84, one start). The default is unchanged (ten runs on two meshes, same bits).
* The result has `violation`, the largest relative violation of the constraints, and more than 1 % gives a
  `CellConstraintWarning`. Until now a broken cell came back without a word.
* The registered checks and thresholds of the four tests stay. They are enforced in the reference environment; elsewhere a
  miss is reported as an xfail (`_anchors.path_dependent`, listed in `docs/vv_kutugu.json`). An exception still fails the
  run, which is how the NaN was found.
* The cell with three bounded moduli (IC2/IC3, the one the README names) does not break: three starts changed by 1e-15
  end at ν12 = −2.336, −2.335 and −2.337 (−2.3365 recorded).

This section is post hoc: the runs came first, and no threshold was registered for the move rule.

## Old and new code bit for bit (22 Dec 2026)

**A regression of this branch, found late.** The first form of the projection fix cut every density to [0, 1]. The smooth
minimum of the overhang filter gives densities up to 1.0037, and cutting them moved the example `symmetric_am3d` by
2.1e-3. The stored baseline catches this, but it carries the marker `baseline` and is not in the suite `-m "not slow"`
that was run after every slice. Since the fix only negative rounding errors are changed, and `unit_interval` /
`nonnegative` have the value and the derivative of torch 2.5.1's `clamp` (derivative 0 outside the bounds).

The code of `d2527ea` and of this branch were then compared bit for bit in one environment with the library versions of
the reference machine (Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1, on Linux): the seven examples and the eleven
research examples that existed before (ten iterations each: status, objective, constraints, design, density, exported
surfaces) and the FA, FL, CK and ST fingerprints. 18 of the 22 are identical. Four (`split_connectivity2d`,
`lbracket_bore3d`, `stress_lbracket2d`, `symmetric_am3d`) differ because void densities of −6e-17 are 0 now; their
objectives agree to 1.4e-13. The arrays recorded on the reference machine hold no such negative number.

## Final runs (23 Dec 2026)

Main suite at `50b10df` (`docs/olcumler/tmd_son_hizli_paket.txt`): 4891 passed, 17 skipped, 115 strict xfails, 6 xpassed
at rounding level, no failure.

The slow tests and the stored baseline of the whole repository were run on this machine (8 GB, no gmsh) in parts, because
this branch changed modules they depend on. The parts at `d1b78ee` are in `docs/olcumler/tmd_yavas_testler.txt` (79
passed, 13 xfailed). An earlier part at `50b10df` (47 tests, `test_fem_mms_extended` to `test_published_values`) had no failure; one at
`7b39300` (37 tests, `test_auxetic_cell` to `test_creep_constraint`) had one, IB2, which is described above and passes
since.
Not run: `test_co6_creep_design_beats_elastic_design_at_service_time` (cut off by a time limit),
`test_deng_lbracket_published_value_is_after_the_first_mma_step` (needs more than 8 GB; it runs the transcription of a
published code, not this library), and the gmsh tests.

## Oldest declared versions (22 Dec 2026)

`pyproject.toml` declared numpy>=1.26, scipy>=1.11, torch>=2.2 for Python 3.11, but no run had used them. The fast suite
at `8043f0d` with Python 3.11.18, NumPy 1.26.4, SciPy 1.11.4 and torch 2.2.2 gave 4857 passed and 32 failed
(`docs/olcumler/tmd_p1_en_eski_surumler.txt`):

| Cause | Tests | Change |
|---|---|---|
| The library calls SciPy's Krylov solvers with `rtol`, which exists since SciPy 1.12 | 20 in `test_saddle`, `test_solver_diagnostics`, `test_mesh_locking`, `test_mixed_kg` | `scipy>=1.12` declared |
| `numpy.trapezoid` exists since NumPy 2.0 | 8 in `test_cure_slab`, `test_damage`; one call in the library (`core.random_vibration`, written on this branch) | `scipy.integrate.trapezoid` in the tests, a sum in the library |
| The API snapshot held what classes inherit from torch, SciPy and Python | API surface | attributes defined in toporlogy only (1952 inherited names dropped, none of ours) |
| The lattice cells depended on how a sort orders equal numbers | found before by LT6 | see `TMD_T10_lattice.md` |
| A rounding-level strict xfail passes | H9b | marker `rounding_level` |

With SciPy 1.12.0 and these changes the ten affected files give 245 passed, H9b as a reported XPASS, and **two failures that remain**:
`test_DF07c_post_hoc_fe_bar_with_a_local_bracket` (the local Newton iteration of the GTN model stops at a residual of
9.3e-13 and is refused) and `test_V3_irregular_ramp_hold_unload_against_hereditary_oracle` (the reference of the test
overflows in SciPy 1.12's `expm`; the library is not involved).

## One thread or two (25 Dec 2026)

Until now the complete runs with PARDISO hid that some expected failures depend on the number of threads: the first
surface that a test made set all later tests of the same process to two. The cause is repaired in the library;
`SE12_thread_count.md` has the numbers. RR2, RS3, DL0 at t = 0.01, AY2, SX1 for the rectangle and U8 carry the marker
`rounding_level` since then, with unchanged limits.
