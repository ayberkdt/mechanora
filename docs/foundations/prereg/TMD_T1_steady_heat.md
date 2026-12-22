# TMD_T1 — steady heat conduction with convecting and radiating surfaces as a Study physics (preregistration)

Preregistered 2026-12-22 (commit time of this file), base `d2527ea`, branch `feat/thermal-materials-design`. Production
code `src/toporlogy/fem/steady_heat.py`, `optimization/thermal.py`, `configuration/components/thermal.py`; tests
`tests/toporlogy/test_steady_heat.py`. Before this commit the code was imported, linted and type-checked and the tests
were collected; nothing was evaluated numerically.

## Why

Until now no YAML physics solved the most basic thermal design problem. `transient_heat` has fixed-temperature sinks
only, `thermoelastic` takes a uniform temperature rise, Robin facets existed on the general mesh only (analysis), and
there was no radiation anywhere in the repository (`grep -ri radiat src` = 0 hits at `d2527ea`).

## Model

−∇·(k∇T) = q; on wetted faces −k ∂T/∂n = h (T − T_inf) + ε σ (T⁴ − T_env⁴), weighted by w_f(x̄): `fixed`, `density`
(x̄), `difference` ((x̄_a − x̄_b)²), `product` (x̄_a(1 − x̄_b) + x̄_b(1 − x̄_a)). Newton on the residual with
backtracking on the convex potential, uniform start from the global balance; adjoint with the tangent at the solution.
Sources: conduction and film terms derived here; the idea of design-dependent convection by interface detection is
reported for Bruns (2007) and Alexandersen (2011), records only, texts not read; the squared-difference weight is a
choice of this library. σ = 5.670374419e-8 W/(m² K⁴) (CODATA 2018).

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| SH1 | bar between two sinks, 2-D and 3-D | linear T, heat k A ΔT / L | 1e-12 ΔT; 1e-12; balance 1e-11 |
| SH2, SH3 | rod heated at one end, film (convection, radiation, both) at the other | end temperature in closed form (both: scalar root), linear T | 1e-10 relative |
| SH4 | fin cooled on both broad sides, adiabatic tip, n = 10, 20, 40 | cosh solution | rates in [1.9, 2.1]; finest ≤ 3e-4 (T_b − T_inf) |
| SH5 | fin radiating on both sides | `solve_bvp`, tol 1e-10 | rates in [1.9, 2.1]; finest ≤ 3e-4 T_b |
| SH6 | random conductivity, source, sink, convection + radiation on two sides, 2-D and 3-D | scikit-fem with its own Newton loop | 1e-9 max T |
| SH7 | objective and sensitivity of a random design, 20 × 20 | heat variant of the 99-line code (transcribed from memory) | 1e-11; 1e-10 relative |
| SH8 | design gradient of four responses through filter, SIMP and all film kinds, two load cases (2-D both interface rules, 3-D) | Richardson central differences, h = 1e-3 | 1e-6 of max gradient |
| SH9 | negative control: gradient without dg/dw_f | SH8 gradient | differs by ≥ 1e-2 |
| SH10 | Σ w_f A_f of a random 0/1 design, both rules, with and without the outer faces | counted exposed faces | exact |
| SH11 | energy balance; solution from starts × 0.25 and × 4 | 0; the default solution | 1e-9; 1e-9, ≤ 40 Newton steps |
| SH12 | plate in deep space (T_env = 0), heat input 1e-3 … 1e5 W/m³ | (q t / 2σ)^(1/4) | 1e-9 relative |
| SH13 | YAML build equals the Python objects; SI and N-mm-s configs agree | same state, objective | 1e-13; 1e-11 |
| SH14 | refusals (ten config, seven Python) | named error | — |

Predictions (not criteria): SH4 finest error ≈ 1e-4; Newton 5–8 steps in SH5; SH7 agrees to about 1e-13.

Not in this slice: exchange between the part's own faces (view factors), solar load as a surface term, k(T),
convection coefficients computed from a flow, 3-D examples, any comparison with an experiment.

Run: `python -m pytest tests/toporlogy/test_steady_heat.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t1_ilk_kosu.txt`.

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t1_ilk_kosu.txt`, at the preregistration commit `f45ba60`): 39 passed, 4 failed. None of
the four was a wrong temperature or gradient; none was reached by loosening a threshold.

| Failure of run 1 | Cause | Change |
|---|---|---|
| SH5 | `solve_bvp` did not converge to its own tolerance, so nothing was compared | reference replaced: shooting with DOP853 (rtol 1e-12) on the same equation; thresholds unchanged |
| SH11 | balance 1.02e-9 of the heat input against 1e-9: round-off of K T with T ≈ 300 | conduction residual now formed from temperature differences inside each element (K_e 1 = 0), code |
| SH13b | a config without `supports` was refused | `BoundaryConditions(allow_unsupported=True)` for physics with an own heat balance, code |
| SH14 `elastic compliance` | the response was accepted for a temperature state | catalog cells added, so the build refuses it, code |

**Run 2** (`docs/olcumler/tmd_t1_ikinci_kosu.txt`, working tree on top of `f45ba60`): 43 passed.

| ID | Measured |
|---|---|
| SH1 | \|T − exact\| ≤ 2.8e-15 ΔT, heat ≤ 5.7e-15, balance ≤ 1.7e-14 |
| SH2, SH3 | ≤ 3.9e-14 relative; one Newton step for one mechanism, four for both |
| SH4 | rates 2.004, 2.001; finest 5.72e-5 (prediction ≈ 1e-4) |
| SH5 | tip 429.1039 K; rates 2.006, 2.001; finest 2.04e-5 |
| SH6 | 1.9e-15 (2-D), 8.9e-16 (3-D) of max T |
| SH7 | objective 2.9e-13, sensitivity 6.0e-13 |
| SH8 | ≤ 5.6e-12 of the maximum gradient over twelve combinations |
| SH9 | gradient without dg/dw_f off by 0.337 |
| SH11 | balance 1.9e-16, spread 1.4e-16, 4 to 8 Newton steps |
| SH12 | 306.436 K at 1e5 W/m² of heat input per face |
| SH13 | state and objective bitwise equal; units 1.5e-16 |

SH7 rests on a transcription of the heat variant of the 99-line code from memory. It agrees to 6e-13, which a wrong
transcription would not do by chance, but the published listing was not read.

**Found while adding the examples** (not part of the preregistration): `toporlogy validate` and `run` stopped with an
`AttributeError` for every physics without a `free` set (`transient_heat`, `plate`, `thermoelastic`,
`dynamics_newmark`), also at `d2527ea`; the same configs ran from Python. Fixed, with
`tests/toporlogy/test_cli_physics.py` over every registered physics. The same test showed that a plate held on one
edge only was solved as a singular system (compliance 1e20 instead of an error); `MindlinPlate.check_supports` now
refuses it.

Examples: `examples/research/heat_sink2d.yaml` (volume-to-point conduction) and `radiator_fin2d.yaml` (radiating
panel, SI). Neither is a comparison with a published value or an experiment.

**Found while writing the example `hot_bracket2d`** (2026-12-22): the solver stopped with "Newton stopped at ‖R‖ = 9e-7"
for a linear problem. The optimiser had cut the heated part off from the wall for some iterations, the temperature
through the void was 5.6e6 K, and the rounding of T alone leaves a residual above `rtol`. The stopping rule now accepts
a residual below 8 ε max Σ|K||T|; at normal temperatures `rtol` decides as before. Test SH12b (post hoc): a heated
island at contrast 1e-6 and 1e-9, heat balance within 1e-4 (measured 1.4e-8, 1.5e-5).
