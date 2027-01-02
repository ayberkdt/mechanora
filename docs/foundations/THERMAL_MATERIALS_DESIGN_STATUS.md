# Thermal, materials and mechanical design (TMD) — status

Branch `feat/thermal-materials-design`, 2026-12-22, on top of `d2527ea`. Every slice was preregistered (`prereg/TMD_*.md`:
references and thresholds committed before the first run), run logs are in `docs/olcumler/tmd_*`, failed checks were strict
xfails in `docs/vv_kutugu.json`. Every strict xfail named on this page was closed on 31 December 2026; [`vv_kapanan.md`](../vv_kapanan.md) says how and why.

Final runs (23 Dec 2026): main suite 4891 passed, no failure; the slow tests of the repository without the gmsh ones and
two others, no failure left; the seven examples give the stored results. Details:
[`prereg/TMD_P1_portability.md`](prereg/TMD_P1_portability.md).

## Slices

| Slice | What it adds | Entry points | Strongest independent evidence | Failed preregistered checks |
|---|---|---|---|---|
| T1 steady heat | conduction, convection, radiation (Newton), surfaces that follow the design | physics `heat_conduction`; `thermal_compliance`, `mean_temperature`, `peak_temperature` | scikit-fem; the 99-line heat code | — (four failures of run 1 lay in the tests) |
| T2 material data | 21 engineering materials from NIST and MIL-HDBK-5J with table and licence, property laws in T, Ashby selection | `material: {catalog: …}`, `"@al_6061_t6.k(250 K)"`, `toporlogy materials` | copper law against 29 published measurements (≤ 5.8 %) | MD1 |
| T3 laminar flow, conjugate heat | Navier–Stokes with resistance, 2-D and 3-D, coupled to the energy equation | physics `flow`, `conjugate_heat`; `flow_dissipation`, `pressure_drop`, `fluid_volume` | six published optimal designs (Alexandersen 2022) reproduced to every printed digit and iteration count; scikit-fem 1e-15 | NF1, NF9 |
| T3b continuation | the exponent of SIMP or RAMP through given values, for problems with poor local optima | schedule `interpolation_continuation` | the published loop on the same discrete problem: −1.4 %; without it 1.39 times the dissipation | — (a prediction failed) |
| T4 thermomechanical | temperature, thermal load and thermal strain follow the design | physics `thermomechanical` | scikit-fem ≤ 4.1e-14 | TM2 (3-D) |
| T5 fail-safe | worst compliance after the loss of any patch; damage map of a finished design | `fail_safe_compliance`, post `damage_check` | dense solve with an element written in the test, 4.8e-14 | — (a prediction failed) |
| T6 vibration | harmonic response with design gradients; random vibration, RMS von Mises, Dirlik fatigue | `harmonic_compliance`, `harmonic_displacement`, post `random_vibration` | damped bar in closed form (second order); beam theory; rainflow counts of simulated histories | HR8 |
| T7 bolted joints | NASA-STD-5020B margins, bolt patterns, check on the reactions of the finished design | `core.bolted_joint`, post `bolt_check` | springs with contact 2e-16; rigid body 3e-15; finite-element fit −1.0 % | — |
| T8 thermal design relations | view factors, grey enclosures, fins, convection correlations, contact conductance, melting front | `core.heat_transfer` | contour and area integrals, similarity solutions, plastic contact model | HT6, HT7 |
| T9 metals | Johnson–Cook with failure and adiabatic heating (Ti-6Al-4V, 2024-T3); slip, Taylor factor, texture → r-values → Hill48 | `core.johnson_cook`, `core.crystal` | ⟨M⟩ = 3.0667 (literature 3.067) and 2.7548 (2.754); dual linear program 1e-16 | CR4 (torsion) |
| T10 lattices | eleven lattices, stiffness laws by an FFT-preconditioned homogeniser, graded infill as STL | interpolation `lattice`, post `lattice_infill`, `fem.homogenization_fft` | direct periodic solver 4e-15; Hashin–Shtrikman bound | LT7 (one lattice), LT9, LT1b (after a correction of the cells) |
| T11 truss layout | least-volume trusses with a proof of optimality; how far a design is from the theoretical optimum | `optimization.truss_layout`, post `michell_reference` | Michell's cantilever 2FR ln(R/r₀): 0.41 % → 0.10 %, second order | TL3 (did not finish; fixed) |
| P1 portability | the suite passes outside the reference environment | `tests/toporlogy/_anchors.py`, `test_portability.py` | CI of `main` was red: 37 failures and 2 errors on Linux, 30 and 2 on Windows, 9 mypy errors | — |

Two more commands: `toporlogy materials` and `toporlogy report RUN` (one HTML page about a run, with the tests behind the
combination it used).

## Defects of the existing code found and fixed on the way

| Defect | Where |
|---|---|
| `validate` and `run` crashed for physics without a `free` set (transient heat, plate, thermoelastic, Newmark) | CLI |
| `stress` with physics `thermoelastic` included the thermal strain: a free part that expands showed stress | `optimization.stress` |
| a plate held on one edge was solved as a singular system (compliance 1e20) | `fem.plate` |
| a config with `units` and no `material.rho` used ρ = 1 in modal, Newmark, body force and inertia | `configuration.helpers` |
| the sensitivity of a density exactly at 0 or 1 vanished with a newer torch (`clamp`) | `design.interp`, `optimization.stress`, `dynamics`, `buckling` |
| `solve_friction` cycled between equivalent states and refused a solved problem | `fem.mesh.contact` |
| the tanh projection could return −6e-17, and a power 3.5 of it NaN | `design.chain`, `robust`, `cell_topology` |
| the energy line search stalled below the rounding error of the energy | `solvers.newton` |
| the surrogate's hyperparameters depended on the order of the data rows | `optimization.surrogate` |
| `1e-6` inside a list, and units inside a list of points, were refused or ignored | `configuration.units`, `registry` |
| `scipy>=1.11` was declared, but the Krylov solvers call SciPy 1.12's `rtol` | `pyproject.toml` |
| with PARDISO installed, a tangent that is not positive definite (non-linear elasticity past a limit point) ended the run with an exception instead of a refused step | `solvers.direct` |
| `optimize_cell` could cut the load path of a cell in one step at β = 32 and returned the broken cell without a word; it warns now, and `move` takes a limit per stage | `optimization.cell_topology` |

## What is not verified or not covered

- **No comparison with an experiment** in any slice.
- Formulas written from memory and only checked mathematically: T8 as a whole, Dirlik's density, the pressure cone of a
  bolted joint, thread areas, the level-set forms of the minimal surfaces, literature averages of the Taylor factor.
  Each module says so.
- Sources read: NASA-STD-5020B to Section 4.4, DOT/FAA/AR-03/57, the paper and code of Alexandersen (2022), the NIST
  cryogenic tables, MIL-HDBK-5J tables. The fail-safe papers were seen as records only; the vibration, layout and crystal
  papers were used from memory (`docs/literatur_2026-12-22.md` labels every source).
- The Windows part of P1 (energy line search) was derived from the CI log. CI has confirmed it since: the 30 failures
  and 2 errors on `windows-latest` are gone (`prereg/TMD_P1_portability.md`).
- With the oldest declared versions (Python 3.11, NumPy 1.26, SciPy 1.12, torch 2.2) two existing tests fail; the causes
  are in `prereg/TMD_P1_portability.md`.
- Flow is laminar and steady; no turbulence, buoyancy or two fluids. Thermomechanics is one-way.
- Lattices: stiffness only, isotropic average; no strength, wall buckling, conductivity or print rules.
- Bolts: no thread stripping, prying or fatigue. Vibration: one axis at a time, no shock spectra.
- 3-D runs of the new physics are small: the largest example is 36 × 18 × 12 elements.
