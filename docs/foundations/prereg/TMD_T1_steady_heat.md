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
