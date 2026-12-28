# Research examples

Configurations for the methods added since 21 Nov 2026. They live in this sub-folder on purpose: the bitwise baseline (`tests/toporlogy/test_baseline.py`)
covers the files directly in `examples/`, whose numbers are tied to the reference environment; these are covered by
`tests/toporlogy/test_research_examples.py` (they build, run a few iterations, and their gradients are checked in
the module tests). Sizes are small: most run in under a minute on a laptop, `fail_safe2d` and `cold_plate2d` in about one,
`graded_gyroid3d` and `phononic_cell2d` in about two.

| File | Shows |
|:---|:---|
| `stress_lbracket2d.yaml` | volume minimisation of the L-bracket with an aggregated von Mises constraint (P-norm, adaptive scale), GCMMA; solid load pad and one-body protection (without them the design drops the load into void, `docs/olcumler/gerilme.md` §3.6) |
| `stress_al_lbracket2d.yaml` | the same problem with local stress constraints by an augmented Lagrangian |
| `buckling_column2d.yaml` | compliance with a lower bound on the linear buckling load factor |
| `inverter2d.yaml` | compliant force inverter: output displacement as objective, springs at input and output |
| `mbb_simpl2d.yaml` | the half MBB beam with SiMPL, a Helmholtz filter and the 0/1 check |
| `units_cantilever2d.yaml` | a cantilever in mm and N: values with units (`"2.5 mm"`, `"-2 kN"`), a material record (`material: {catalog: ...}`), VTU field export and a checkpoint every 10 iterations (`--resume`); 60 iterations do not converge, it shows the configuration, not an optimum |
| `fiber_angle_cantilever2d.yaml` | cantilever of one orthotropic fibre material: density and the fibre angle of every element designed together (doubled-angle filter, `tensor_elasticity`; `docs/olcumler/malzeme_tasarimi.md`) |
| `fiber_matrix_angle_cantilever2d.yaml` | the same cantilever with two phases (isotropic matrix + orthotropic fibre) and void: both phase fields and one fibre angle per element designed together (`docs/olcumler/faz_aci_onkayit.md`) |
| `mesh_cantilever2d.yaml` | a cantilever on a general (perturbed Q4) mesh: `domain: {type: mesh}` takes its own build path (`configuration/mesh_build.py`), supports and `load_cases` on named node sets (`distribute: nodes | traction`) or a point, `rmin` in length units, `plane: strain`, `combinations`, per-case `supports` and a `vtu` post step available (`docs/olcumler/ag_topoloji_onkayit.md`, AY1-AY6, AX1-AX8, AC1-AC8) |
| `drawn_hook2d.yaml` | a hook designed inside a drawn outline: triangles that follow its round corners and its hole, a ring around the pin that stays solid (`domain: {type: mesh, generator: drawing}`; drawings as in [`examples/analysis`](../analysis/README.md)) |
| `mesh_column2d.yaml` | the lightest column on a general mesh that keeps its buckling load and its lowest frequency (`physics: modal`, `objective: volume`; `docs/foundations/prereg/SC7_mesh_yaml.md`) |
| `fiber_angle_cantilever3d.yaml` | the fibre-angle design in 3-D |
| `shell_cylinder.yaml` | a cylindrical shell of flat facets: `domain: {type: shell}` |
| `laminate_panel.yaml` | the lightest sandwich panel with carbon faces for frequency, buckling, ply strength, face and core failure and delamination: `domain: {type: laminate}`, thicknesses as variables, point mass, gravity and cooling as load cases; the assumed data are named in the file (`docs/foundations/prereg/SD8_laminate_yaml.md`) |
| `heat_sink2d.yaml` | where to put a good conductor so that a heated plate stays coolest (volume-to-point conduction) |
| `radiator_fin2d.yaml` | a radiating panel in SI units: the hottest point below a limit with the least mass |
| `double_pipe2d.yaml` | the double pipe of the flow literature: two inlets, two outlets, least dissipation; the channels merge with the continuation of the resistance exponent |
| `cold_plate2d.yaml` | a water-cooled aluminium plate: conjugate heat transfer with a bounded pressure drop, 6061-T6 from the catalog |
| `hot_bracket2d.yaml` | the lightest bracket that holds 100 N and carries 6 W away: thermoelasticity with the temperature of the design |
| `start_stop_bracket2d.yaml` | the lightest bracket with a hot tip that is switched on and off a million times: peak temperature, deflection, fatigue between cold and hot, buckling (`docs/foundations/prereg/FD_H06_heat_as_a_limit.md`) |
| `fail_safe2d.yaml` | a cantilever that survives the loss of any 6 × 6 patch; `--set objective=compliance` shows what the stiffest one loses |
| `black_white_mbb2d.yaml` | half of a beam on triangles, no wall and no gap thinner than 2.4 (`robust` on a general mesh); its outline is drawn, meshed and calculated again (`returned_part`) |
| `strong_mbb2d.yaml` | the lightest half beam with stress, fatigue, buckling and deflection as limits that hold on the part with its real outline: the notches that the densities do not see are corrected where they are (`rounds`; `docs/foundations/prereg/FD_O04_limit_states.md`) |
| `reliable_bracket2d.yaml` | the lightest bracket whose tip moves too far in one of a thousand cases at most, under two scattering loads and a scattering stiffness; then 200 000 draws that the optimisation has not seen (`reliability`, `reliability_check`) |
| `vibration_bracket2d.yaml` | a bracket with a 2 kg motor at 50 Hz, then a random-vibration test of the finished design against its yield strength |
| `michell_cantilever2d.yaml` | the optimum compared with the best truss for the same load and supports |
| `phononic_cell2d.yaml` | a cell of steel in epoxy that lets no wave pass in a wide range of frequencies although it has to be stiff; the gap of the finished cell is proven for all wave vectors (`docs/foundations/prereg/DY20_periodic_waves.md`) |
| `graded_gyroid3d.yaml` | a cantilever with a graded gyroid infill, exported as a printable STL |

Run one: `python -m toporlogy run examples/research/hot_bracket2d.yaml --out runs/hot`, then
`python -m toporlogy report runs/hot`.
