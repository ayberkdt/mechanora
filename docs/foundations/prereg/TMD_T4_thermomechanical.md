# TMD_T4 — thermoelasticity with the temperature of the design (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/fem/thermomechanical.py`, hooks in `optimization/responses.py` and `optimization/stress.py`, YAML in
`configuration/components/thermal.py`; tests `tests/toporlogy/test_thermomechanical.py`. Before this commit the code
was imported, linted and type-checked and the tests were collected; nothing was solved.

## Why

`thermoelastic` took a uniform temperature rise that the design cannot change, and the stress response used the total
strain, so it was wrong with any temperature rise (the catalog said NOT VERIFIED). A hot bracket that also carries a
load needs both: heat must get out, and the thermal stress must stay in bounds.

## Model

T from the steady heat problem of TMD_T1 (k(x̄), convection, radiation, wetted faces that follow the design), then
K(E) u = F + F_th(E, T − T_ref). State (u, T). The stress responses subtract E₀ β (T_e − T_ref) with T_e the mean nodal
temperature of the element. One-way coupling, constant properties.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| TM1 | bar between rigid cooled walls with a uniform source, expansion along the bar only | parabola; σ = −E α mean(T − T_ref) | T 1e-13; stress 1e-12 (discrete mean), 5e-3 (exact mean) |
| TM2 | part fixed on its whole boundary, uniform rise, 2-D and 3-D, both physics | von Mises E α ΔT/(1 − ν); 0 in 3-D | 1e-9 of the limit |
| TM3 | random k and E, source, sink, convection, a force, 2-D and 3-D | the coupled problem in scikit-fem | 1e-10 |
| TM4 | solid stress of the stress response | `ThermoElastic.element_stress` | 1e-12 |
| TM5 | design gradients of compliance, volume, displacement, aggregated stress, mean and peak temperature, thermal compliance; two load cases, interface convection and radiation | Richardson differences | 1e-6 |
| TM6 | negative control: temperature frozen in the thermal load | TM5 gradient | off by ≥ 1e-2 |
| TM7 | uniform temperature from a sink | physics `thermoelastic` | value 1e-11, gradient 1e-9 |
| TM8 | YAML equals the solver calls; m, N against mm, N with catalog values of 6061-T6 | each other | 1e-13; 1e-9 |
| TM9 | refusals (seven config, one Python) | named error | — |

Not in this slice: two-way coupling, k(T), α(T), E(T), transient heat with stress, comparison with an experiment.

Run: `python -m pytest tests/toporlogy/test_thermomechanical.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t4_ilk_kosu.txt`.
