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

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t4_ilk_kosu.txt`, at `9fc2ecb`): 9 passed, 4 failed. All four are TM2: the build refused a
load case with zero mechanical load. A part that is only heated is a normal thermoelastic problem, so mechanical load
cases are now optional and may be zero for `thermoelastic` and `thermomechanical` (code).

**Run 2** (`tmd_t4_ikinci_kosu.txt`): TM2 passes in 2-D and fails in 3-D, 1.0e-6 of the limit against 0. The stress
response adds (1e-6 σ_lim)² under the root of von Mises to keep its derivative finite; this is documented and the
threshold ignored it. Strict xfail; TM2b (post hoc) checks the smoothing value.

**Run 3** (`tmd_t4_ucuncu_kosu.txt`): 13 passed, 2 xfailed.

| ID | Measured |
|---|---|
| TM1 | T 3.0e-15; stress 4.0e-16 (discrete mean), 1.2e-3 (exact mean, 16 elements) |
| TM2 | 0.685714285715 against 0.685714285714 |
| TM3 | T 1.5e-15 / 5.6e-16, u 4.1e-14 / 1.2e-15 (2-D / 3-D) |
| TM5 | ≤ 1.5e-8 (aggregated stress), others ≤ 2.6e-9 |
| TM6 | the gradient without the temperature path is off by 0.97 |
| TM7 | value 0, gradient 6.2e-13 |
| TM8 | state bitwise equal; units 1.3e-14 |

**Existing defect fixed**: `stress` with physics `thermoelastic` built and returned the stress of the total strain,
thermal strain included (catalog: NOT VERIFIED). A free part that expands would have shown stress. It is now removed
and tested (TM2).

**Example** (`examples/research/hot_bracket2d.yaml`, 6061-T6, 80 × 40 × 4 mm, 100 N and 6 W at the tip): the lightest
design has 32 % of the volume with both limits active (0.049 of 0.05 mm, 85 of 85 °C); 150 iterations in 5 s, "not
converged". With move limits that shrink as the projection sharpens (`run.move_beta_ref: 2`, in the example since) it
converges after 192 iterations at 31.9 %. The pad under the heat source is frozen: without that the optimiser removes metal below heated nodes and the
temperature there has no bound.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_thermomechanical.py::test_tm2_clamped_plate_stress[3-thermoelastic]` | check corrected | `test_thermomechanical.py::test_tm2b_post_hoc_hydrostatic_stress_in_3d[thermoelastic]` |
| `test_thermomechanical.py::test_tm2_clamped_plate_stress[3-thermomechanical]` | check corrected | `test_thermomechanical.py::test_tm2b_post_hoc_hydrostatic_stress_in_3d[thermomechanical]` |
<!-- /vv_kapanan -->
