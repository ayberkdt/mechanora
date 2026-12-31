# TMD_T3 — steady flow with a Brinkman resistance and conjugate heat transfer (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/fem/flow.py`, `optimization/flow.py`, `configuration/components/flow.py`; tests
`tests/toporlogy/test_flow.py`. Before this commit the code was imported, linted and type-checked and the tests were
collected; nothing was solved.

## Why

No fluid existed in the repository: cooling was a film coefficient given by the user (TMD_T1), which cannot design a
cooling channel or a heat sink in a stream.

## Model

Navier-Stokes-Brinkman with α(x̄), equal-order Q1-Q1 with SUPG and PSPG, after Alexandersen (2022; preprint text and
MATLAB code read, BSD-3). The weak form and the stabilisation parameter are the paper's; the code is written here for
2-D and 3-D, with t = τ/ρ so that ρ = 0 is Stokes flow. The energy equation with SUPG is derived here. A density x̄ = 1
is solid (the paper's design variable is 1 in the fluid). Forced convection only: laminar, steady, constant properties.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| NF1 | plane channel, ρ = 0 and 100, 8/16/32 elements | parabola, 8 μ U L / H² | velocity rates in [1.8, 2.3], finest ≤ 2e-3; pressure drop ≤ 5e-3 |
| NF2 | channel filled with a resistance | 1 − cosh/cosh profile | rates in [1.7, 2.4], finest ≤ 5e-3 |
| NF3 | Kovasznay flow, Re 40, closed domain | exact solution (its residual checked by differences) | velocity rates in [1.7, 2.4], pressure ≥ 1, finest ≤ 5e-3 |
| NF4 | tangent and resistance derivative at a random state, 2-D and 3-D | fourth-order differences of the residual | 1e-8 |
| NF5 | residual at a random state, 2-D and 3-D | the weak form in scikit-fem | 1e-12 |
| NF6 (slow) | optimised double pipe (L = 1, 1.5), pipe bend (Stokes, Re 10, 100, 500) with the published loop | Alexandersen (2022): 22.0956, 23.5732, 9.1862, 0.2484, 0.02830, 0.006502 | 0.5 % |
| NF7 | design gradient of dissipation, fluid volume, pressure drop through the chain, ρ = 0 and 5; 3-D | Richardson differences | 1e-6 |
| NF8 | negative control: gradient without ∂t/∂α | NF7 | off by ≥ 1e-4 |
| NF9 | inflow and outflow of a random resistance field | parabola through the nodes | 1e-12; balance 1e-9 |
| NF11 | advection-diffusion strip, Pe 20; element Pe 200 | exponential; bounds | rates in [1.7, 2.6], finest ≤ 5e-3; T in [−0.05, 1.05] |
| NF12 | Nusselt number between plates, uniform flux and equal wall temperatures | 140/17; Graetz eigenvalue computed by a sine Galerkin method (7.5407) | 1 % |
| NF13 | heat leaving = heat entering | 0 | 1e-10 |
| NF14 | gradients of thermal compliance, mean and peak temperature through flow and heat; negative control without the flow's part | Richardson differences | 1e-6; off by ≥ 1e-2 |
| NF15 | YAML equals the Python objects; m, N against mm, N | same state; power | 1e-9 |
| NF16 | refusals (seven Python, eight config) | named error | — |
| NF17 | twelve iterations of the Study loop | dissipation of the uniform start | below 70 % |

Predictions (not criteria): NF6 agrees to all printed digits with the published iteration counts, because the discrete
equations are the same; NF12 within 0.5 %.

Not in this slice: turbulence, buoyancy, unsteady flow, two fluids, pressure loads of the fluid on the solid, a
comparison with an experiment.

Run: `python -m pytest tests/toporlogy/test_flow.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t3_ilk_kosu.txt` (NF6 separately: `tmd_t3_slow_ilk_kosu.txt`).

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t3_ilk_kosu.txt`): 17 passed, 3 failed.

- **NF1 failed** (threshold): on the finest mesh the velocity error is 2.8e-3 (ρ = 0) and 2.6e-3 (ρ = 100) against
  2e-3. The rates are 1.97, 1.99 and 1.71, 1.81: second order, but at ρ = 100 still below 1.8 on the first pair.
  Strict xfail; NF1b (post hoc, 16/32/64 elements): 7.0e-4 and 6.8e-4, rates up to 2.00 and 1.92.
- **NF9 failed**, first by a mistake in the test helper, then for a real reason: with the pressure fixed at the nodes of
  the outlet (the published form), the continuity equation of those nodes is not solved, and 5.4 / 3.4 / 1.6 % of the
  inflow is lost on 20 / 40 / 80 elements. An outlet now applies the pressure as a traction and keeps the continuity
  equation (default); `strong: true` gives the published form, which NF6 needs. NF9 is a strict xfail for the strong
  form; NF9b (post hoc) records the loss and the exact balance of the traction form.

**Run 3** (`tmd_t3_ucuncu_kosu.txt`): 20 passed, 3 xfailed. **NF6** (`tmd_t3_slow_ilk_kosu.txt`): 6 passed in 13 minutes.

| ID | Measured |
|---|---|
| NF2 | finest 4.0e-3, rates 1.93, 1.97 |
| NF3 | velocity 1.2e-3 (rates 1.82, 1.91), pressure 2.4e-3 (1.80, 1.84) |
| NF4, NF5 | ≤ 4.1e-12; ≤ 1.0e-15 against scikit-fem |
| NF6 | double pipe 22.0956 (63 iterations), long double pipe 23.5732 (87), pipe bend 9.1862 (66), Re 10: 0.2484 (58), Re 100: 0.02830 (63), Re 500: 0.006502 (40): every published value and iteration count |
| NF7, NF14 | gradients ≤ 1.6e-11 (3-D 8.5e-12); ≤ 4.6e-11 through flow and heat |
| NF8 | without the derivative of the stabilisation the gradient is off by 6.8e-2 |
| NF11 | finest 1.9e-3, rates 1.99, 2.00; T stays in [0, 1] |
| NF12 | 8.2450 against 8.2353 (0.12 %); 7.5881 against 7.5407 (0.63 %: the prediction "within 0.5 %" failed) |
| NF13 | exact |
| NF15 | 1.0e-16; units 1.4e-10 |
| NF17 | dissipation 1.646 → 0.398 |

## 31 December 2026: NF1 taken up again

The error of the plane channel is that of the pressure stabilisation at the inlet and the outlet, in proportion to its parameter t. The
diffusive limit was that of Alexandersen's code, t = d²/(12μ); Franca and Frey's for linear elements is d²/(24μ), and it is the default
now (`Flow(stabilisation=24)`). With it the registered NF1 holds: velocity 2.95e-2, 7.43e-3, 1.86e-3 (rates 1.99, 2.00) at ρ = 0 and
2.54e-2, 6.98e-3, 1.82e-3 (1.86, 1.94) at ρ = 100, pressure drop 9.8e-4 and 1.3e-3. NF1c measures the same for 12, 24 and 48, and that
the checkerboard of the pressure is held like 48/s pressure masses over μ (a smooth pressure by at most one). The published
objectives (NF6) are reproduced with s = 12, as in that code; NF5 (scikit-fem) and all others run with the default.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_flow.py::test_nf1_poiseuille[0.0]` | method fixed | itself |
| `test_flow.py::test_nf1_poiseuille[100.0]` | method fixed | itself |
| `test_flow.py::test_nf9_mass_balance` | check corrected | `test_flow.py::test_nf9b_post_hoc_mass_balance_with_traction_outlets` |
<!-- /vv_kapanan -->
