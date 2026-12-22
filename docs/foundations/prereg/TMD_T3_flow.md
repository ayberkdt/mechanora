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
