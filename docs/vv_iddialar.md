# Ana iddialar ve dayanakları (üretilmiş dosya; kaynak `src/toporlogy/configuration/claims.py`)

Hiçbir iddiada "doğrulandı" alanı yoktur. Durum, zincirden, eldeki kodun özetinden ve son onaylı koşudan her seferinde yeniden türetilir: kod ya da test değiştiyse `stale`, bir halka eksikse ya da test geçmediyse `incomplete`, ikisi de yoksa `grounded`. Yalnız sonuncusu VERIFIED diye yazılır ve yalnız iddianın kapsamı içinde geçerlidir. Yeniden üretim: `python -m toporlogy.configuration.claims --write docs`.

Son onaylı koşu: date 2026-12-28, python 3.11.18, system Linux, numpy 1.26.4, scipy 1.12.0, torch 2.2.2+cu121, neml 1.5.4, commit 28e6482; date 2026-12-28, python 3.13.18, system Linux, numpy 2.5.5, scipy 1.18.1, torch 2.16.0+cu132, commit 28e6482; date 2026-12-28, python 3.11.18, system Linux, numpy 1.26.4, scipy 1.12.0, torch 2.2.2+cu121, neml 1.5.4, commit 28e6482.

| İddia | Durum | Ölçülen | Kanıtın türü |
|:---|:---|:---|:---|
| [`mesh_elements`](#mesh_elements) | VERIFIED in its scope | 1.7e-14; 1.902 | external_solver, mms |
| [`linear_buckling`](#linear_buckling) | VERIFIED in its scope | 1.007; 0.9975 | analytic |
| [`part_stability`](#part_stability) | NOT VERIFIED | 0.19 %; 0.09 %; 1e-13; 3.3e-7; 0 and 1 | analytic, external_solver, internal_oracle |
| [`part_beyond_limit`](#part_beyond_limit) | VERIFIED in its scope | 1.1 %; 2.2e-12; 0.9 %; 0.99999; 3.7e-7 | analytic, external_solver |
| [`mean_stress`](#mean_stress) | VERIFIED in its scope | 0.17 %; 0.54 %; 1.378; 0.26 %; 1.2238 | analytic |
| [`history_newton`](#history_newton) | NOT VERIFIED | 1.5e-9; 2.4e-10; 9e-13; 2.9e-12 | internal_oracle, gradient, analytic |
| [`mesh_factorisation`](#mesh_factorisation) | VERIFIED in its scope | 5.4e-13; 5.0e-14; 1.7e-14 | external_solver, internal_oracle |
| [`chaboche_update`](#chaboche_update) | VERIFIED in its scope | 3.2e-13; 5.6e-9 | external_solver, gradient |
| [`finite_j2`](#finite_j2) | VERIFIED in its scope | 2.2e-13; 1.1e-12; 3.9e-9; 1.6e-12; 0.4905; 7.0e-12 | analytic, gradient, external_solver, internal_oracle |
| [`ellipticity_limits`](#ellipticity_limits) | VERIFIED in its scope | 4.7e-7; 3.6e-7; 2.109 | analytic, published |
| [`phase_field_energy`](#phase_field_energy) | VERIFIED in its scope | 2.60e-3; 1.95e-3; 1.3e-10 | analytic, gradient |
| [`delamination_dcb`](#delamination_dcb) | VERIFIED in its scope | 2.22e-3; 2.97e-5 | analytic |
| [`open_hole_strength`](#open_hole_strength) | VERIFIED in its scope | +0.3 %; −1.2 %; 2.1e-14 | experimental, internal_oracle |
| [`notched_laminate`](#notched_laminate) | VERIFIED in its scope | +7.9; +3.4 %; +0.4 % | experimental, analytic |
| [`delamination_mixed_mode`](#delamination_mixed_mode) | VERIFIED in its scope | −4.0; 702.63; 5e-4 | analytic |
| [`laminated_shell`](#laminated_shell) | NOT VERIFIED | 0.08 %; 682 MPa; 0.1222 in; 0.03 %; 1.1e-8 | analytic, published, external_solver, gradient |
| [`stacking_search`](#stacking_search) | VERIFIED in its scope | 242 823.101; 2e-16; 4; 17 | published, internal_oracle |
| [`delamination_growth`](#delamination_growth) | VERIFIED in its scope | 7e-12; 1.3329; 2.5e-9; 0.96 | analytic, internal_oracle |
| [`imperfect_panel`](#imperfect_panel) | NOT VERIFIED | −0.40 %; 0.989; 4.4e-8; +1.7 % | analytic, internal_oracle |
| [`base_motion`](#base_motion) | VERIFIED in its scope | 0.081 %; 0.35 %; −0.017 % | analytic, internal_oracle |
| [`larc04`](#larc04) | VERIFIED in its scope | 4.4e-16; 1.0e-11; 7.097 | analytic, published |
| [`creep_gradient`](#creep_gradient) | VERIFIED in its scope | 7.1e-11; 5.9e-16; 1.3e-2 | gradient, internal_oracle |
| [`history_gradient`](#history_gradient) | VERIFIED in its scope | 9.9e-13; 1e-10; 3.1e-9; 3.2e-9; 1.3 | internal_oracle, analytic, gradient |
| [`mesh_responses`](#mesh_responses) | VERIFIED in its scope | 4.3e-13; 5.7e-7; −0.05 % | internal_oracle, gradient, analytic |
| [`derivative_events`](#derivative_events) | VERIFIED in its scope | 1e-3; 0.0203; no point softened | analytic |
| [`mass_and_axes`](#mass_and_axes) | VERIFIED in its scope | 1.1e-15; 1.3e-11; 3.9e-15; 6.1e-9 | analytic, internal_oracle, gradient |
| [`free_rotation`](#free_rotation) | VERIFIED in its scope | 4.3e-10; 5e-15; 4.9e-14 | external_solver, analytic |
| [`momentum_of_flexible_bodies`](#momentum_of_flexible_bodies) | VERIFIED in its scope | 1.6e-14; −0.095 %; 8.6e-14; −0.018 % | analytic, internal_oracle |
| [`counted_modes`](#counted_modes) | NOT VERIFIED | no wrong count; 0.21; 0.007 % | external_solver, published |
| [`largest_response_of_a_band`](#largest_response_of_a_band) | VERIFIED in its scope | 9.8e-7; 96 %; 3.7e-15 | analytic, internal_oracle |
| [`design_for_a_band`](#design_for_a_band) | VERIFIED in its scope | 1.5e-9; 0.232; 0.22 | gradient, internal_oracle |
| [`linear_transients`](#linear_transients) | VERIFIED in its scope | 3.3e-15; 1.9e-15; 7.7e-15 | analytic |
| [`random_vibration_on_several_axes`](#random_vibration_on_several_axes) | VERIFIED in its scope | 1.1e-7; 2.6e-14; 1.1 standard errors | analytic, internal_oracle |
| [`rotating_structures`](#rotating_structures) | NOT VERIFIED | 4.5e-7; 5.5e-5; 0 wrong counts of 39; 3.9e-6 | analytic, external_solver |
| [`vibration_with_large_amplitude`](#vibration_with_large_amplitude) | VERIFIED in its scope | 3.9e-12; 7.9e-12; 9e-9 | analytic, external_solver |
| [`multiaxial_fatigue`](#multiaxial_fatigue) | VERIFIED in its scope | 4e-16; 2.0e-11; 0.76 | analytic, gradient, internal_oracle |
| [`waves_in_periodic_structures`](#waves_in_periodic_structures) | VERIFIED in its scope | 2.7e-15; 4.4e-13; 0.04 to 1.24 %; 3.6e-9 | analytic, internal_oracle, gradient |
| [`gap_of_a_medium_of_pixels`](#gap_of_a_medium_of_pixels) | VERIFIED in its scope | -2e-13; 2.7e-3; 3.5e-3; 36; 17.2676 | internal_oracle, analytic, published |
| [`cells_designed_where_the_gap_is_narrowest`](#cells_designed_where_the_gap_is_narrowest) | VERIFIED in its scope | 1.6e-5; 3.9 %; 0.0295 | gradient, internal_oracle |
| [`response_of_a_part`](#response_of_a_part) | VERIFIED in its scope | 3.99; 52 of 52; 1.9 %; 1.8 %; 11 % | analytic, internal_oracle |
| [`imperfection_sensitivity`](#imperfection_sensitivity) | VERIFIED in its scope | 9.4e-7; 1.00003; 9.2e-9; 6.6e-4 | analytic, gradient, internal_oracle |
| [`part_analysis`](#part_analysis) | NOT VERIFIED | 1e-5; 5.6e-8; 6e-14; 1e-9; 0.96 | external_solver, analytic, internal_oracle |
| [`estimated_error`](#estimated_error) | NOT VERIFIED | 0.97; 1.0; 2.997 | analytic |
| [`error_of_a_goal`](#error_of_a_goal) | NOT VERIFIED | 0.80; 1.14; 0.098 | analytic, internal_oracle |
| [`error_beyond_yield`](#error_beyond_yield) | VERIFIED in its scope | 0.91; 0.75; 3.96 | analytic, internal_oracle |
| [`thin_cells`](#thin_cells) | VERIFIED in its scope | 0.9906; 0.9884; 0.76; 22.60 | analytic, published, external_solver |
| [`layered_walls`](#layered_walls) | VERIFIED in its scope | 0.9842; 3.8; 2.9e-7 | analytic, external_solver |
| [`stress_intensities`](#stress_intensities) | VERIFIED in its scope | 4.5; 0.9915; 0.994; 0.59 | analytic, published, internal_oracle |
| [`crack_growth`](#crack_growth) | VERIFIED in its scope | +0.57; 53.11; -3.4e-4 | analytic, internal_oracle |
| [`sound_in_a_fluid`](#sound_in_a_fluid) | VERIFIED in its scope | 0.73; 3e-4; 4.8e-3; 5.6e-4 | analytic, external_solver |
| [`structure_and_fluid_together`](#structure_and_fluid_together) | VERIFIED in its scope | 0.22; 2.99998; 0.9999; 0.20 | analytic, external_solver |
| [`sound_through_a_wall`](#sound_through_a_wall) | VERIFIED in its scope | 2.7e-4; 1.3e-4 | analytic |
| [`declared_derivatives`](#declared_derivatives) | VERIFIED in its scope | 1e-11; 8e-10; 2.3e-10; 1e-13 | analytic, gradient, external_solver, internal_oracle |
| [`optimum_and_its_bound`](#optimum_and_its_bound) | VERIFIED in its scope | 1.8e-11; 1e-4; 4.1e-5; 0.210 | analytic, internal_oracle |
| [`design_for_a_failure_probability`](#design_for_a_failure_probability) | VERIFIED in its scope | 1e-15; 1.7; 1e-6; 95 | analytic, gradient |
| [`outline_and_sections_as_a_design`](#outline_and_sections_as_a_design) | NOT VERIFIED | 4e-12; 1.997; 9.2e-5; 1e-10; 1e-10 | analytic, gradient, external_solver |
| [`part_of_a_design`](#part_of_a_design) | VERIFIED in its scope | 1.9e-5; 2.8e-13; 3.0e-7; 0.26 | analytic, external_solver, internal_oracle |
| [`heated_laminates`](#heated_laminates) | NOT VERIFIED | 6e-11; 0.97; 3e-11; 0.65 | analytic, gradient, internal_oracle |
| [`limit_states_of_a_design`](#limit_states_of_a_design) | VERIFIED in its scope | 0.12; 0.10; 1.4e-6; 5.6e-16 | analytic, external_solver, gradient, internal_oracle |
| [`wings_as_a_design`](#wings_as_a_design) | NOT VERIFIED | 2.5e-11; 0.26; 3.2e-11; 2.7e-13 | analytic, external_solver, gradient, internal_oracle |
| [`sound_as_a_limit`](#sound_as_a_limit) | VERIFIED in its scope | 2.6e-6; 0.13; 4.3e-9; 2.0e-11 | analytic, external_solver, gradient, internal_oracle |
| [`heat_as_a_limit`](#heat_as_a_limit) | VERIFIED in its scope | 5.9e-14; 0.34; 1.7e-10; 0.14 | analytic, gradient, internal_oracle |
| [`heat_radiation`](#heat_radiation) | VERIFIED in its scope | 1.6e-5; 3e-6; 4.6e-15; 0.12; 8.5e-13 | analytic, external_solver |
| [`work_and_heat`](#work_and_heat) | VERIFIED in its scope | 6e-14; 0.16; 0.47; 2.97; 9e-13 | analytic, mms, internal_oracle |
| [`airfoil_on_two_springs`](#airfoil_on_two_springs) | NOT VERIFIED | 7e-16; 1.4e-4; 4.3e-7; none wrong | analytic, internal_oracle |
| [`lift_of_wings`](#lift_of_wings) | VERIFIED in its scope | 0.54; 1.0005; 1.7 | external_solver, analytic |
| [`wings_that_give_way`](#wings_that_give_way) | NOT VERIFIED | 2.6e-4; 0.10; 0.06 | analytic, external_solver |
| [`pressed_laminate`](#pressed_laminate) | VERIFIED in its scope | +9.8; 1.0021; 0.04 | experimental, analytic, mms |
| [`layers_that_come_loose`](#layers_that_come_loose) | VERIFIED in its scope | 0.22; 0.4; 5.1 | analytic, internal_oracle |
| [`sandwich_in_bending`](#sandwich_in_bending) | VERIFIED in its scope | 3.9; 4.8; 0.29 | internal_oracle, analytic |
| [`plies_that_wear`](#plies_that_wear) | VERIFIED in its scope | 1.10; 1.2e-5; 0.943 | analytic, internal_oracle |
| [`parts_in_motion`](#parts_in_motion) | VERIFIED in its scope | 1.4e-3; 1.4e-7; 2.5e-4; 5.9e-13 | analytic, external_solver, internal_oracle |
| [`modes_of_a_test`](#modes_of_a_test) | VERIFIED in its scope | 1.02; 1.1e-4; 0.88; 66.006 | analytic, external_solver, internal_oracle |
| [`breaking_parts`](#breaking_parts) | VERIFIED in its scope | 0.997; 1.0086; +2.4 | analytic, internal_oracle |
| [`vibration_of_parts`](#vibration_of_parts) | NOT VERIFIED | 7e-5; 0.77; 2e-6; 0.98 | external_solver, analytic, internal_oracle |
| [`effective_cells`](#effective_cells) | VERIFIED in its scope | 1.0e-13; 6.5e-14; 2.000006; 5e-14 | analytic, internal_oracle |
| [`numbers_that_scatter`](#numbers_that_scatter) | VERIFIED in its scope | 0.1238; 5.2; 39 | analytic, internal_oracle |
| [`order_and_budget`](#order_and_budget) | NOT VERIFIED | 0.991; 1.091; 0.041 | analytic, published |
| [`parts_that_touch`](#parts_that_touch) | NOT VERIFIED | 0.43; 1.29; 1.8e-7; 0.641; 7.5e-4; 2.1e-8 | analytic, external_solver, internal_oracle |
| [`bolts_keep_their_length`](#bolts_keep_their_length) | VERIFIED in its scope | 4.2e-7; 5.0e-8; 104.9 | analytic, external_solver |
| [`parts_reduced_one_by_one`](#parts_reduced_one_by_one) | NOT VERIFIED | 0.093; 1.4; 3.8e-4 | analytic, internal_oracle |
| [`interface_transfer`](#interface_transfer) | VERIFIED in its scope | 2.97; 4e-15; 3e-13 | analytic, internal_oracle |
| [`walls_that_turn_far`](#walls_that_turn_far) | VERIFIED in its scope | 0.9987; 1.17; 0.14; 1.1547 | published, external_solver, analytic |
| [`stresses_before_the_loads`](#stresses_before_the_loads) | VERIFIED in its scope | 1.5e-8; 224.3 | analytic, external_solver |
| [`large_models`](#large_models) | VERIFIED in its scope | 1e-11; 7.4e-10; 3.6e-10; 18; 8.0e-15; 3.0e-14 | external_solver, internal_oracle |
| [`directional_yield`](#directional_yield) | VERIFIED in its scope | 1.2e-11; 0.9984; 5.3e-16 | analytic, internal_oracle |
| [`state_on_another_mesh`](#state_on_another_mesh) | VERIFIED in its scope | 1.2e-10; 0.18 | analytic, internal_oracle |
| [`first_terms_of_large_displacements`](#first_terms_of_large_displacements) | VERIFIED in its scope | 2.9e-08; 0.05924; 0.2221 | gradient, analytic |
| [`material_calibration`](#material_calibration) | VERIFIED in its scope | 1.1e-04; 3.14; 3.1e-10; 4; 1e-7 | analytic, internal_oracle |
| [`drawn_meshes`](#drawn_meshes) | VERIFIED in its scope | 28; 2.02; 5.007; 3.03 | analytic |
| [`filled_solids`](#filled_solids) | VERIFIED in its scope | 9.32; 0.2; 98.5 | analytic |
| [`public_benchmarks`](#public_benchmarks) | NOT VERIFIED | 92.61; 44.618; 92.658 | published, external_solver |
| [`heat_in_parts`](#heat_in_parts) | VERIFIED in its scope | 18.2536; 2.09; 0.2; 2.5e-7 | analytic, external_solver |
| [`heat_in_time`](#heat_in_time) | VERIFIED in its scope | 8.8e-8; 0.27; 1.99; 0.13; 4.4e-16; 0.16 | analytic, internal_oracle, external_solver |
| [`thermal_stress`](#thermal_stress) | NOT VERIFIED | 8.3e-13; 0.34; 0.30; 0.016; 2.00 | analytic, external_solver |
| [`part_life`](#part_life) | VERIFIED in its scope | 0; 0; 2.3e-13; 5747; 5.6e-6; 0.9895 | external_solver, internal_oracle, analytic |
| [`cad_meshes`](#cad_meshes) | NOT VERIFIED | 1.2e-4; 0.98; 0.166 | analytic, internal_oracle |
| [`nearly_incompressible`](#nearly_incompressible) | NOT VERIFIED | 2.2e-14; 0.62; 0.301; 2.1e-15; 0.76 | external_solver, analytic, gradient, internal_oracle |
| [`measures_of_a_cad_part`](#measures_of_a_cad_part) | NOT VERIFIED | 1e-11; 0; 1e-10 | analytic, internal_oracle |
| [`faces_found_again`](#faces_found_again) | NOT VERIFIED | 0; 0 | analytic, external_solver |
| [`features_of_a_drawing`](#features_of_a_drawing) | NOT VERIFIED | 0; 0 | analytic |
| [`a_simpler_model_and_its_range`](#a_simpler_model_and_its_range) | NOT VERIFIED | 94; 0.26 % | internal_oracle, external_solver |
| [`input_files_of_other_programs`](#input_files_of_other_programs) | NOT VERIFIED | 2e-6; 1.3e-7 | external_solver, published |
| [`dimensions_as_variables`](#dimensions_as_variables) | NOT VERIFIED | 1.99; 1.0056; 1.017 | gradient, external_solver, analytic |
| [`a_density_as_a_cad_solid`](#a_density_as_a_cad_solid) | NOT VERIFIED | 0.53 %; 3.4e-7 | external_solver |
| [`what_is_still_true`](#what_is_still_true) | NOT VERIFIED | 0; 0; 0 | analytic, internal_oracle |
| [`parts_within_their_tolerances`](#parts_within_their_tolerances) | NOT VERIFIED | 35; inside; 0 | analytic, internal_oracle |
| [`final_parts_by_another_program`](#final_parts_by_another_program) | NOT VERIFIED | 0.7 % | external_solver |

## mesh_elements

The displacement elements of the general mesh have the stiffness, the loads and the solution of an independent finite element code, and the plane ones converge at the rates of their degree.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** find u with integral(eps(v) : D : eps(u)) = integral(v . b); error of order k + 1 in the displacement and k in energy (`docs/olcumler/fem_genel_onkayit.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) The cells have straight edges and corners moved by at most a fifth of their size. (`nearly_regular_cells`)
- **Kod:** `toporlogy.fem.mesh.problem:ElasticProblem`, `toporlogy.fem.mesh.reference:get`, `toporlogy.fem.mesh.assembly`
- **Gösterildiği yer:** Q4, Q9, T3, T6, H8, T4, T10 with a smooth solution
- **Göstermediği:** The rates of the solid elements are in the slow suite; T4 and T10 missed their registered limit on the coarse series and met it one refinement later. Elements of low order lock in bending and near incompressibility.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution` (7 durum) | external_solver | stiffness, load and displacement against scikit-fem on the same distorted mesh, worst relative difference | 1.7e-14 | `docs/olcumler/fem_genel.md` |
| `test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh` (4 durum) | mms | order of the displacement error on distorted meshes; the lowest one, T3 (theory: 2) | 1.902 | `docs/olcumler/fem_genel.md` |

## linear_buckling

The lowest eigenvalue of the linear buckling analysis converges to Euler's load of a slender column.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** (K - lambda G(sigma)) phi = 0; P = pi^2 E I / (4 L^2) for a clamped-free column (`src/toporlogy/fem/buckling.py`)
- **Kaynak:** R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt (2002), no record; F. Ferrari, O. Sigmund (2019), not read
- **Kabuller:** The part is linear elastic, and moves little, before it buckles. (`straight_before_it_buckles`) The part has exactly the shape of the drawing, and the loads act exactly where the file puts them. (`perfect_shape`)
- **Kod:** `toporlogy.fem.buckling:LinearBuckling`
- **Gösterildiği yer:** slenderness 40 (2-D) and a square section (3-D), regular grids
- **Göstermediği:** The eigenvalue is not the load at which a real part collapses: imperfections, plasticity and the path after buckling are not in it.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_buckling.py::test_euler_column_2d_converges` | analytic | critical load over Euler's load, eight elements across the section | 1.007 | `docs/literatur_2026-11-21.md` |
| `test_buckling.py::test_euler_column_3d_h8im` | analytic | critical load over Euler's load, elements with incompatible modes | 0.9975 | `README.md` |

## part_stability

A part on a general mesh buckles at the factors of closed forms and of another finite element code with the same cells; pressures that turn with their faces and arms of loads beside the part are taken in.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.stability is not the code of the confirmed run

- **Denklem:** (K + G(held) + lambda G(case)) phi = 0, G = integral(grad phi sigma grad phi) - (change of the loads); (K + G) phi = omega^2 M phi (`docs/foundations/prereg/FD_T05_stability.md`)
- **Kaynak:** R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt (2002), no record
- **Kabuller:** The part is linear elastic, and moves little, before it buckles. (`straight_before_it_buckles`) A pressure keeps the value of the place where its face was drawn. (`pressure_of_its_place`)
- **Kod:** `toporlogy.fem.mesh.stability`, `toporlogy.fem.buckling:largest_inverse_factors`, `toporlogy.fem.mesh.history:follower_loads`
- **Gösterildiği yer:** columns, a plate, rings, a narrow beam that moves sideways, a turning strip; plane and space
- **Göstermediği:** Not the load at which a real part collapses: it is crooked and yields. No flutter, no waves around a body of revolution, no other phase from sector to sector. CalculiX gives twice our factors for its plane cell of four nodes; a slab of the same cells agrees.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_stability.py::test_bk2_columns` (10 durum) | analytic | first factor of five kinds of columns over Euler's load with shear, worst difference | 0.19 % | `docs/foundations/prereg/FD_T05_stability.md` |
| `test_stability.py::test_bk5_a_ring_in_water` (2 durum) | analytic | ring under outer pressure: 3 E I/R^3 with turning and 4 E I/R^3 (R/R_o)^2 with straight pressure, worst difference | 0.09 % | `docs/foundations/prereg/FD_T05_stability.md` |
| `test_stability.py::test_bk1_an_arm` (4 durum) | analytic | energy of a turn of a part with a force beside it, relative | 1e-13 | `docs/foundations/prereg/FD_T05_stability.md` |
| `test_stability.py::test_bk10_the_same_cells_in_calculix` (5 durum) | external_solver | three factors under traction, weight and pressure against CalculiX, worst relative difference | 3.3e-7 | `docs/foundations/prereg/FD_T05_stability.md` |
| `test_stability.py::test_bk9_the_tangent_of_a_history_says_the_same` | internal_oracle | negative eigenvalues of the tangent of a history with large displacements at 0.98 and 1.02 of the factor | 0 and 1 | `docs/foundations/prereg/FD_T05_stability.md` |

## part_beyond_limit

A part on a general mesh is followed over its limit load and down behind it: the points of the path are those of closed forms, and of another finite element code when the same displacement is given.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** f_int(u) - f_held - lambda f(u) = 0 with |du| = ds; limit load: d lambda / ds = 0 (`docs/foundations/prereg/FD_S04_beyond.md`)
- **Kaynak:** R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt (2002), no record
- **Kabuller:** The load that is looked for grows as a whole, by one factor. (`one_load_factor`) The part is at rest at every point of its path. (`at_rest_on_the_path`)
- **Kod:** `toporlogy.fem.mesh.history:HistoryProblem`, `toporlogy.fem.mesh.part_history:PartHistory`, `toporlogy.solvers.continuation:arc_length`
- **Gösterildiği yer:** arches, a bar, a tube, a rubber sphere; plane and space; dead loads and one pressure that follows
- **Göstermediği:** Not which path a real part takes where two of them part: that is named and not followed. Nothing about the motion after a snap, and nothing about a shell beside a measured collapse load.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_beyond.py::test_bl1_the_whole_path_of_an_arch` | analytic | load of a flat sine arch at 50 points of its path, worst difference over the limit load | 1.1 % | `docs/foundations/prereg/FD_S04_beyond.md` |
| `test_beyond.py::test_bl2_a_bar_until_it_would_neck` | analytic | load of a bar of a metal with hardening, also beyond its largest load, worst relative difference | 2.2e-12 | `docs/foundations/prereg/FD_S04_beyond.md` |
| `test_beyond.py::test_bl4_a_balloon` | analytic | pressure of a rubber sphere to three times its size, worst difference over the largest pressure | 0.9 % | `docs/foundations/prereg/FD_S04_beyond.md` |
| `test_beyond.py::test_bl5_an_ideal_metal_stands_still` (2 durum) | analytic | pressure of a tube of an ideal metal over (2/sqrt 3) sigma_y ln(b/a) | 0.99999 | `docs/foundations/prereg/FD_S04_beyond.md` |
| `test_beyond.py::test_bl3_the_same_displacement_in_calculix` (4 durum) | external_solver | arch under a force on a node, at and beyond its limit load, against CalculiX, worst relative difference | 3.7e-7 | `docs/foundations/prereg/FD_S04_beyond.md` |

## mean_stress

Sharp corners of a part, where no stress is finite, are found from its cells, and the mean of the stress over a distance is that of the exact field there and at the edge of a hole.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** mean = integral(sigma dV) / V over |x - x0| < d; at a corner sigma ~ r^(q - 1) with sin(q w) = -q sin(w) (`docs/foundations/prereg/FD_F02_notches.md`)
- **Kaynak:** R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt (2002), no record
- **Kabuller:** The faces at a corner are free, or a plane of symmetry lies beside it. (`free_faces_at_the_corner`) One material fills the distance over which the stress is averaged. (`one_material_within_the_distance`)
- **Kod:** `toporlogy.fem.mesh.notches`
- **Gösterildiği yer:** a round hole, corners of 270 degrees, ends of clamped faces, bending; plane, and one linear field in space
- **Göstermediği:** Not which distance belongs to a material or a kind of failure: the user gives it. Corners between two materials, edges of a contact and single forces are not found.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_notches.py::test_nt3_a_hole` (2 durum) | analytic | means over 0.1, 0.3 and 1 radius at the edge of a hole, three measures, worst difference | 0.17 % | `docs/foundations/prereg/FD_F02_notches.md` |
| `test_notches.py::test_nt4_a_sharp_corner` | analytic | means over 0.5, 0.1 and 0.02 at a corner of 270 degrees, worst difference | 0.54 % | `docs/foundations/prereg/FD_F02_notches.md` |
| `test_notches.py::test_nt4_the_largest_stress_of_the_mesh` | analytic | growth of the largest stress when the cells are half as large; 1.371 predicted | 1.378 | `docs/foundations/prereg/FD_F02_notches.md` |
| `test_notches.py::test_nt6_bending` (4 durum) | analytic | mean over a half disc and a half ball at the surface of a bent bar, worst difference | 0.26 % | `docs/foundations/prereg/FD_F02_notches.md` |
| `test_held_edges.py::test_he2_the_stress_grows_with_the_mesh` (1 durum) | analytic | growth of the largest stress at the end of a clamped face, cells halved; 1.2216 predicted | 1.2238 | `docs/foundations/prereg/FD_T01_held_edges.md` |

## history_newton

The step of the nonlinear history solver reaches equilibrium with a consistent tangent, and the state it finds does not depend on the start of the iteration.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.kernels is not the code of the confirmed run

- **Denklem:** r(u) = f_int(u, state) - f = 0, K = dr/du; correction K du = -r with a line search on the residual (`docs/foundations/prereg/SE3_history_newton.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The loads grow so slowly that inertia does not matter. (`quasi_static`) The law of the material returns the derivative of its own update. (`consistent_tangent`)
- **Kod:** `toporlogy.fem.mesh.history:HistoryProblem`, `toporlogy.solvers.newton`, `toporlogy.fem.mesh.kernels`
- **Gösterildiği yer:** small-strain and finite-strain laws on H8, T10, Q4, T6 and T3 meshes up to the peak of the load
- **Göstermediği:** No path following past a limit load, no contact inside this step, no inertia.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_history_newton.py::test_hn4_the_state_does_not_depend_on_the_start` (3 durum) | internal_oracle | displacement and stress of two starts of the iteration, worst relative difference | 1.5e-9 | `docs/foundations/prereg/SE3_history_newton.md` |
| `test_history_newton.py::test_hn10_tangent_check` | gradient | assembled tangent against differences of the force, best step | 2.4e-10 | `docs/foundations/prereg/SE3_history_newton.md` |
| `test_history_newton.py::test_hn13_energy_balance` | analytic | virtual work of the end state, relative | 9e-13 | `docs/foundations/prereg/SE3_history_newton.md` |
| `test_fea_finite_history.py::test_A04_affine_patch` | analytic | stress in distorted patches under an affine map, finite strain, relative | 2.9e-12 | `docs/foundations/prereg/ASM_FEA_finite_history.md` |

## mesh_factorisation

The own factorisation with nested dissection returns the solution of SuperLU for symmetric and unsymmetric matrices of general meshes.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** P K P^T = L L^T, or L U with row exchanges inside a block; separators from the graph of the nodes (`docs/foundations/prereg/SE2_mesh_factorization.md`)
- **Kaynak:** A. George (1973), not read: idea of the ordering
- **Kabuller:** The matrix has the pattern of a mesh. (`pattern_of_a_mesh`) Exchanges of rows inside a block are enough. (`pivots_inside_a_block`)
- **Kod:** `toporlogy.solvers.supernodal`, `toporlogy.solvers.ordering:mesh_dissection`, `toporlogy.fem.mesh.linear:Factorization`
- **Gösterildiği yer:** real float64 matrices of 2 000 to 250 000 unknowns, one process
- **Göstermediği:** PARDISO was not at hand for a comparison. Speed is recorded in SE4_bench.md for bars; a compact body fills more.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_factorization.py::test_fa3_cholesky` (4 durum) | external_solver | solution against SuperLU, worst relative difference | 5.4e-13 | `docs/foundations/prereg/SE2_mesh_factorization.md` |
| `test_mesh_factorization.py::test_fa5_tangent_that_is_not_symmetric` | external_solver | Drucker-Prager tangent, solution against SuperLU | 5.0e-14 | `docs/foundations/prereg/SE2_mesh_factorization.md` |
| `test_mesh_factorization.py::test_fa12_history_problem` (3 durum) | internal_oracle | whole histories with both solvers, worst relative difference | 1.7e-14 | `docs/foundations/prereg/SE2_mesh_factorization.md` |

## chaboche_update

The implicit update of the Chaboche law solves the backward Euler equations of the law and returns their derivative.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** X_i' = 2/3 C_i e_p' - gamma_i X_i p', R = Q (1 - exp(-b p)), |s - X|_vM = sigma_y + R (`docs/foundations/prereg/ASM_C1C2_cyclic_hill.md`)
- **Kaynak:** J.-L. Chaboche (1989), not read: form of the law; P. J. Armstrong, C. O. Frederick (1966), not read: recovery term
- **Kabuller:** Strains are small against one, so their elastic, plastic, thermal and creep parts add up. (`small_strains`) The rules of hardening have the form that textbooks give. (`textbook_hardening`) The temperature does not change. (`constant_temperature`)
- **Kod:** `toporlogy.core.cyclic_plasticity:Chaboche`
- **Gösterildiği yer:** strains to 2 %, proportional and non-proportional paths, up to several backstresses
- **Göstermediği:** No comparison with cyclic tests of a metal: ratcheting and mean-stress relaxation are not validated.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress` (4 durum) | external_solver | stress in every step against NEML 1.5.4, worst relative difference | 3.2e-13 | `docs/foundations/prereg/SB4_neml.md` |
| `test_conformance.py::test_cf1_law_conforms` (1 durum) | gradient | sixteen checks of the law; tangent against differences, worst law of 32 | 5.6e-9 | `docs/foundations/prereg/SB1_conformance.md` |

## finite_j2

The finite-strain J2 update satisfies the multiplicative flow equations with the exponential map, keeps plastic volume and turns with the body.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** F = F_e F_p, tau = dW/d(ln V_e), F_p(n+1) = exp(dp N) F_p(n), |dev tau|_vM = sigma_y(p) (`docs/foundations/prereg/ASM_F1_finite_j2.md`)
- **Kaynak:** J. C. Simo (1992), not read: form of the update; J. C. Simo, T. J. R. Hughes (1998), not read: form of the update
- **Kabuller:** The elastic energy is the quadratic, isotropic function of the logarithmic strain. (`hencky_energy`) Plastic flow has no spin of its own. (`no_plastic_spin`) Hardening forgets its direction: the yield surface grows and does not move. (`isotropic_hardening`)
- **Kod:** `toporlogy.core.finite_plasticity:FiniteJ2Hencky`, `toporlogy.core.spectral`
- **Gösterildiği yer:** material point, homogeneous patches and a neck in plane strain, linear and Voce hardening
- **Göstermediği:** No published finite-strain benchmark, no kinematic hardening, no comparison with tests.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_finite_plasticity.py::test_F02_uniaxial_load_unload_closed_form` | analytic | axial stress of loading and unloading against the closed form, over the yield stress | 2.2e-13 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_finite_plasticity.py::test_F05_F06_det_fp_and_full_residual_all_histories` | analytic | stress against the full equations written independently, relative | 1.1e-12 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_finite_plasticity.py::test_F07_tangent_vs_central_fd` | gradient | tangent against differences, worst case (repeated eigenvalues) | 3.9e-9 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_finite_plasticity.py::test_F04_objectivity_superposed_rotation` | analytic | stress of the turned body, relative | 1.6e-12 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_state_transfer.py::test_lp1_a_neck_in_calculix` | external_solver | width of the neck of a strip over its first width at a plastic strain of 1.15; 0.4933 in CalculiX | 0.4905 | `docs/foundations/prereg/FD_M05_large_plasticity_and_transfer.md` |
| `test_state_transfer.py::test_lp2_a_rotation_on_top` (2 durum) | internal_oracle | stress of a stretched and sheared block with a rotation of 143 degrees on top, relative | 7.0e-12 | `docs/foundations/prereg/FD_M05_large_plasticity_and_transfer.md` |

## ellipticity_limits

The stretch at which a hyperelastic law loses strong ellipticity is found where the closed forms put it.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** min over |m| = |n| = 1 of (m x n) : dP/dF : (m x n) = 0; Ogden terms are polyconvex for alpha >= 3/2 or alpha <= -3 (`docs/foundations/prereg/SB2_validity.md`)
- **Kaynak:** S. Hartmann, P. Neff (2003), parts read: Lemmas 2.2 and 2.4 as excerpts; J. M. Ball (1977), not read: as cited in arXiv 2612.12827
- **Kabuller:** The energy of the material is smooth. (`smooth_energy`) Seven families of deformation with one parameter stand for all. (`seven_deformations`)
- **Kod:** `toporlogy.core.validity:ellipticity_range`, `toporlogy.core.hyperelastic`
- **Gösterildiği yer:** stretches of 0.1 to 8, shear to 6
- **Göstermediği:** Ellipticity is a property of the law. A part can buckle or a crack can grow long before it is lost.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_validity.py::test_vd1_uniform_expansion_exact` (6 durum) | analytic | loss under uniform expansion against the closed form, worst law, relative | 4.7e-7 | `docs/foundations/prereg/SB2_validity.md` |
| `test_validity.py::test_vd2_saint_venant_kirchhoff_exact` | analytic | loss of the Saint-Venant-Kirchhoff law under uniform compression and uniaxial strain | 3.6e-7 | `docs/foundations/prereg/SB2_validity.md` |
| `test_validity.py::test_vd4_other_exponents_lose_ellipticity` (6 durum) | published | Ogden exponents outside the polyconvex range; predicted stretch met, for example | 2.109 | `docs/foundations/prereg/SB2_validity.md` |

## phase_field_energy

The phase-field model of a crack dissipates the given fracture energy, and its residuals and tangents are derivatives of one energy.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** integral(g(d) psi+ + psi- + Gc / c_w (w(d) / l + l |grad d|^2)), AT1: w = d, c_w = 8/3; AT2: w = d^2, c_w = 2 (`docs/foundations/prereg/ASM_P1_phase_field.md`)
- **Kaynak:** C. Miehe, F. Welschinger, M. Hofacker (2010), not read: split of the energy
- **Kabuller:** Strains are small against one, so their elastic, plastic, thermal and creep parts add up. (`small_strains`) The material is linear elastic. (`linear_elastic`) Only the tensile part of the energy, split by principal strains, drives the damage. (`spectral_split`) Damage never heals. (`no_healing`)
- **Kod:** `toporlogy.fem.mesh.phase_field:PhaseFieldProblem`, `toporlogy.core.phase_field`
- **Gösterildiği yer:** one-dimensional profiles, homogeneous bodies and a small plane problem on Q4, T3, H8 and T4
- **Göstermediği:** No structural benchmark: neither a crack path nor a peak load of a notched part was compared with anything.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_phase_field.py::test_PF02_at2_profile_and_surface_energy` | analytic | AT2: error of the fracture energy with four elements per length | 2.60e-3 | `docs/foundations/prereg/ASM_P1_phase_field.md` |
| `test_phase_field.py::test_PF03_at1_profile_and_initiation_thresholds` | analytic | AT1: the same | 1.95e-3 | `docs/foundations/prereg/ASM_P1_phase_field.md` |
| `test_phase_field.py::test_PF06_residual_and_tangent_consistency` | gradient | residuals and tangent blocks against differences, worst of sixteen cases | 1.3e-10 | `docs/foundations/prereg/ASM_P1_phase_field.md` |

## delamination_dcb

A cohesive layer reproduces linear elastic fracture mechanics while a delamination grows in a double cantilever beam.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** traction = (1 - d) K jump, area under the curve = G_Ic; load from G(a) = G_Ic (`docs/foundations/prereg/ASM_Z3c_dcb_separation.md`)
- **Kaynak:** G. Alfano, M. A. Crisfield (2001), not read: form of the law
- **Kabuller:** The crack opens and does not slide. (`pure_opening`) Nothing moves across the plane of the model (plane strain). (`plane_strain`) The crack stays in its layer. (`crack_in_its_layer`) The interface pulls with a force that grows and falls along two straight lines. (`bilinear_law`)
- **Kod:** `toporlogy.fem.mesh.delamination`, `toporlogy.fem.mesh.interface`, `toporlogy.core.cohesive:CohesiveLaw`
- **Gösterildiği yer:** one specimen, medium mesh
- **Göstermediği:** No comparison with a tested specimen. The order of the peak loads under refinement is not settled (DCL05).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_dcb_separation.py::test_DCL03_propagation_against_lefm` | analytic | load against LEFM while the crack grows by 11 mm, worst relative difference | 2.22e-3 | `docs/foundations/prereg/ASM_Z3c_dcb_separation.md` |
| `test_dcb_separation.py::test_DCL04_energy_with_exact_dissipation` | analytic | work, stored energy and dissipation, relative imbalance | 2.97e-5 | `docs/foundations/prereg/ASM_Z3c_dcb_separation.md` |

## open_hole_strength

A straight cohesive crack with the fibre-breaking energy of the plies predicts the tensile strength of a second IM7/8552 laminate with holes of 6 to 25 mm to about 1 % of the mean of the tests, with no number adjusted.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** elastic strip, traction on the crack line falls linearly from the strength without a hole to zero; area = sum over plies of t_k cos(angle_k) G_fibre / h (`docs/foundations/prereg/SB5_measured_data.md`)
- **Kaynak:** P. P. Camanho, P. Maimí, C. G. Dávila (2007), parts read: Tables 1, 2, 3, 5, 7, 8 and Section 2.2; M. R. Wisnom, S. R. Hallett and others (2010), parts read: Table 1, one row, and the description of the tests
- **Kabuller:** The laminate fails along one flat crack; plies neither separate nor split. (`one_flat_crack`) The strength without a hole was measured on the same laminate. (`strength_of_the_same_laminate`) An inclined ply takes the energy of its fibres times the cosine of its angle. (`energy_by_the_cosine`)
- **Kod:** `toporlogy.fem.mesh.open_hole:OpenHole`, `toporlogy.fem.mesh.open_hole:layup_toughness`
- **Gösterildiği yer:** the laminate [45/90/-45/0]4s of thin plies in tension, width over diameter 5; on the first laminate, where the energy was chosen after the results were seen, the largest difference is 6.2 %
- **Göstermediği:** Below 6 mm the prediction is too strong (9.5 % at 3.2 mm, a failed check). Thick plies, other lay-ups and compression were not tried.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage` | experimental | strength with a hole of 25.4 mm, difference to the mean of the tests in per cent | +0.3 % | `docs/foundations/prereg/SB5_measured_data.md` |
| `test_open_hole.py::test_vo4_smaller_holes_agree_as_well` (2 durum) | experimental | strength with holes of 6.35 and 12.7 mm, largest difference in per cent | −1.2 % | `docs/foundations/prereg/SB5_measured_data.md` |
| `test_open_hole.py::test_oh2_condensed_solver_against_the_general_one` | internal_oracle | condensed solver against the general interface elements, relative | 2.1e-14 | `docs/foundations/prereg/SB5_measured_data.md` |

## notched_laminate

The tensile strength of a second IM7/8552 laminate with holes of 3 to 25 mm follows from the stiffness, the strengths and the fracture energies of its plies to within 8 % of the mean of the tests, with no number adjusted.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** m(r) = exp(A (1 - r)) / r for four damage modes of every ply, A = 2 l X^2 / (2 E G - l X^2): the energy G per crack area does not depend on the band l; height of the band X_t t / (2 S_L) (`docs/foundations/prereg/SD3_ply_damage.md`)
- **Kaynak:** P. P. Camanho, P. Maimí, C. G. Dávila (2007), parts read: Tables 1, 2, 3, 5, 7, 8 and Section 2.2; M. R. Wisnom, S. R. Hallett and others (2010), parts read: Table 1, one row, and the description of the tests
- **Kabuller:** Plies stay together, and are thin. (`plies_stay_together`) The crack of the laminate runs along a row of cells. (`crack_along_the_cells`) The height of the damaged band is a property of the plies, not of the mesh. (`height_of_the_band`)
- **Kod:** `toporlogy.core.ply_damage:LaminateDamage`, `toporlogy.fem.mesh.laminate_damage:NotchedLaminate`
- **Gösterildiği yer:** laminates of plies of 0.13 mm in tension
- **Göstermediği:** On the first laminate two of five holes miss the registered limit of 10 % (+14.5 % at 2 mm, +10.2 % at 8 mm). Thick blocks of plies and delamination around the hole were not compared with tests.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_ply_damage.py::test_pd10_a_second_laminate_and_laboratory` | experimental | strength with holes of 3.175 to 25.4 mm, blind, largest difference to the mean of the tests in per cent (slow test) | +7.9 | `docs/foundations/prereg/SD3_ply_damage.md` |
| `test_ply_damage.py::test_pd7_a_laminate_without_a_hole` | experimental | strength of the first laminate without a hole, difference to the test in per cent | +3.4 % | `docs/foundations/prereg/SD3_ply_damage.md` |
| `test_ply_damage.py::test_pd1_energy_per_crack_area_does_not_depend_on_the_band` (5 durum) | analytic | energy per crack area for five bands, largest difference in per cent | +0.4 % | `docs/foundations/prereg/SD3_ply_damage.md` |

## delamination_mixed_mode

With the toughness of the present mode ratio, a cohesive layer follows fracture mechanics while a delamination grows in mixed-mode bending.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** damage from the largest value of a threshold function of the present separation and mode ratio; toughness after Benzeggagh and Kenane (`docs/foundations/prereg/SD4_cohesive_mode_history.md`)
- **Kaynak:** A. Turon, P. P. Camanho, J. Costa, C. G. Davila (2006), abstract only: form of the threshold; R. Krueger (2004), abstract only: closure formulas
- **Kabuller:** Nothing moves across the plane of the model (plane strain). (`plane_strain`) The crack stays in its layer. (`crack_in_its_layer`) The interface pulls with a force that grows and falls along two straight lines. (`bilinear_law`)
- **Kod:** `toporlogy.core.cohesive:CohesiveLaw`, `toporlogy.fem.mesh.interface`, `toporlogy.fem.mesh.crack_closure`
- **Gösterildiği yer:** one specimen at mode ratios of 0.35 to 0.80 (finer meshes and the other ratios are slow tests)
- **Göstermediği:** No comparison with a tested specimen. The older rule, which keeps the toughness of the first damage, is still the default and was 54 % off in this test.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cohesive_mode_history.py::test_cm6_mixed_mode_bending_follows_fracture_mechanics` | analytic | load of propagation on the coarse mesh against fracture mechanics, largest difference in per cent | −4.0 | `docs/foundations/prereg/SD4_cohesive_mode_history.md` |
| `test_cohesive_mode_history.py::test_cm5b_energy_of_a_full_separation_by_quadrature` | analytic | energy of a separation through several mode ratios, in J/m2 (quadrature: 702.65) | 702.63 | `docs/foundations/prereg/SD4_cohesive_mode_history.md` |
| `test_cohesive_mode_history.py::test_cm9a_crack_closure_against_the_compliance` (8 durum) | analytic | energy release rate from the closure of the crack against the compliance | 5e-4 | `docs/foundations/prereg/SD4_cohesive_mode_history.md` |

## laminated_shell

The layered shell converges to the closed forms of laminated plates, gives the stresses of published benchmarks, and has the frequencies and buckling loads of another team's element.

**NOT VERIFIED** (`stale`): toporlogy.fem.laminated_shell is not the code of the confirmed run; toporlogy.core.laminate_section is not the code of the confirmed run

- **Denklem:** first-order shear theory; transverse shear strain interpolated from the middles of the edges; stresses between the plies from equilibrium, shear stiffness from their energy (`docs/foundations/prereg/SD1_laminated_shell.md`)
- **Kaynak:** Y. Ko, P.-S. Lee, K.-J. Bathe (2017), abstract only: membrane strains of distorted elements; N. J. Pagano (1970), not read: values quoted by others; P. Krysl (2022), read: limits of the classic shell problems
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) Straight lines across the thickness stay straight. (`straight_normals`)
- **Kod:** `toporlogy.fem.laminated_shell:LaminatedShell`, `toporlogy.core.laminate_section:LaminateSection`
- **Gösterildiği yer:** flat plates and curved shells, length over thickness 5 to 1000 for stresses, linear analysis
- **Göstermediği:** No comparison with a tested panel. Interlaminar stresses are 4 to 7 % off on strongly distorted meshes. Two registered checks were missed and stay in the suite: a printed stress at a/h = 10 read on the wrong side of a ply, and the order of convergence of one buckling mode.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_laminated_shell.py::test_ls4_simply_supported_laminates` (20 durum) | analytic | deflection of simply supported plates, 32 x 32 elements, largest difference in per cent | 0.08 % | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_laminated_shell.py::test_ls10a_nafems_laminated_strip` | published | NAFEMS R0031/1, bending stress (target 683.9 MPa) | 682 MPa | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_laminated_shell.py::test_ls10b_nafems_sandwich` | published | NAFEMS R0031/3, deflection (target 0.123 in) | 0.1222 in | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_shell_crosscheck.py::test_ls12_same_answers_as_an_independent_code` (3 durum) | external_solver | buckling factors against recorded results of pyfe3d with the same shear stiffness, largest difference in per cent | 0.03 % | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_laminated_shell.py::test_ls13_derivatives_in_angles_thicknesses_factors_and_loads` | gradient | derivatives by angles, thicknesses and loads against differences | 1.1e-8 | `docs/foundations/prereg/SD1_laminated_shell.md` |

## stacking_search

The search over stacking sequences ends with the best sequence of its set and a bound that shows it.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** the lowest factor of buckling and the lowest squared frequency are concave in the stiffness, and the stiffness is linear in the choice of the plies: every linear cut bounds all sequences (`docs/foundations/prereg/SD6_laminate_optimization.md`)
- **Kaynak:** R. Le Riche, R. T. Haftka (1993), not read: origin of the 64-ply problem
- **Kabuller:** The requirement is one on the lowest eigenvalue. (`lowest_eigenvalue_decides`) The angles come from a finite list, and all plies have one thickness. (`equal_plies`)
- **Kod:** `toporlogy.optimization.stacking`, `toporlogy.core.lamination`, `toporlogy.optimization.whole_plies`
- **Gösterildiği yer:** symmetric laminates of one zone, within the discrete model that is searched
- **Göstermediği:** Strength has no cut: a sequence can only be rejected after it was computed. No plies that end inside the part. The bound says nothing about continuous thicknesses or steered fibres.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_laminate_optimization.py::test_lo3_the_best_of_43_million_sequences` (2 durum) | published | buckling factor of the 64-ply problem (printed: 242 823.1) | 242 823.101 | `docs/foundations/prereg/SD6_laminate_optimization.md` |
| `test_laminate_optimization.py::test_lo4_rules_against_all_65536_sequences` (5 durum) | internal_oracle | best factor under five sets of rules against all 65 536 sequences, relative | 2e-16 | `docs/foundations/prereg/SD6_laminate_optimization.md` |
| `test_laminate_optimization.py::test_lo5_finite_elements_against_all_sequences` | internal_oracle | finite element checks until the best of 186 sequences is proven | 4 | `docs/foundations/prereg/SD6_laminate_optimization.md` |
| `test_whole_plies.py::test_wp2_against_every_sequence` | internal_oracle | lightest sandwich for all limits of a study against 252 laminates on two meshes: sequences computed until it is proven | 17 | `docs/foundations/prereg/SD10_whole_plies.md` |

## delamination_growth

The energy that a thin delamination releases under compression stays below a bound that is the same for every size and shape.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** released energy per area <= R = max over E >= 0 of (-N : E - 1/2 E : A : E); front of a straight blister: G <= 4/3 R (`docs/foundations/prereg/SD7b_composite_panel.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The base below the delamination is rigid. (`rigid_base`) The material is linear elastic. (`linear_elastic`) The part is loaded once and not unloaded. (`loaded_once`)
- **Kod:** `toporlogy.core.sublaminate`
- **Gösterildiği yer:** delaminations under the outer plies of a flat laminate or face, in compression
- **Göstermediği:** For shapes other than the straight one, 4/3 R as a limit for the growth at the front is an estimate. No growth in shear under plies that stay flat, no repeated loads, no comparison with tests.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_sublaminate.py::test_dg1_exact_sizes` | analytic | size that opens: circle and mapped ellipse against exact solutions, relative | 7e-12 | `docs/foundations/prereg/SD7b_composite_panel.md` |
| `test_sublaminate.py::test_dg3_straight_blister` | analytic | largest energy release rate of a straight blister over R (theory: 4/3) | 1.3329 | `docs/foundations/prereg/SD7b_composite_panel.md` |
| `test_sublaminate.py::test_dg4_released_energy_against_a_direct_maximum` | internal_oracle | closed form of R against a direct maximisation, relative | 2.5e-9 | `docs/foundations/prereg/SD7b_composite_panel.md` |
| `test_sublaminate.py::test_dg5_round_blister_far_beyond_buckling` | analytic | share of R that a round blister releases at 1000 times its buckling load, von Karman's equations | 0.96 | `docs/foundations/prereg/SD7b_composite_panel.md` |

## imperfect_panel

A shell that is not perfectly flat is followed under a growing load to the first limit of its plies, faces or core, or to the load at which it jumps.

**NOT VERIFIED** (`stale`): toporlogy.fem.shell_nonlinear is not the code of the confirmed run

- **Denklem:** nodes moved along a buckling mode; strains with the quadratic terms of the slopes; at every step no negative eigenvalue of the tangent at the new state and half way to it (`docs/foundations/prereg/SD11_imperfect_panel.md`)
- **Kaynak:** R. V. Southwell (1932), not read: idea of the growing deflection
- **Kabuller:** Rotations stay below about ten degrees. (`moderate_rotations`) The material is linear elastic. (`linear_elastic`) The imperfection has the shape of one mode, and its size is given. (`one_shape_of_imperfection`)
- **Kod:** `toporlogy.optimization.imperfect_panel`, `toporlogy.fem.shell_nonlinear`
- **Gösterildiği yer:** strips, an arch, a sandwich panel and a quarter of a cylinder; dead loads
- **Göstermediği:** No comparison with a tested panel, and no measured imperfection. The panel example reaches its first limit at 1.60 times the load, where the bifurcation factor is 3.06.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_imperfect_panel.py::test_ip1_crooked_column` (3 durum) | analytic | load at which a crooked column reaches its strength against the formula of Ayrton, Perry and Robertson, largest difference in per cent | −0.40 % | `docs/foundations/prereg/SD11_imperfect_panel.md` |
| `test_imperfect_panel.py::test_ip5_an_arch_that_jumps` | analytic | load at which an arch tips over sideways, over the closed form | 0.989 | `docs/foundations/prereg/SD11_imperfect_panel.md` |
| `test_imperfect_panel.py::test_ip2_the_panel_by_two_codes` | internal_oracle | indices of plies and wrinkling along the path against a second code, relative | 4.4e-8 | `docs/foundations/prereg/SD11_imperfect_panel.md` |
| `test_cylinder.py::test_cy2_koiters_cylinder` (4 durum) | analytic | load at which a cylinder with an axisymmetric imperfection tips over against Galerkin's formula with one wave, largest difference in per cent | +1.7 % | `docs/foundations/prereg/SD12_cylinder.md` |

## base_motion

A few modes and the static answer of the others give the motion of a structure on moving supports as all modes do, for harmonic, random and transient motion.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** u(w) = sum of Gamma_i phi_i h_i(w) a + (static answer of the modes left out) a (`docs/foundations/prereg/SD9_base_motion.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) All supports have the same motion. (`supports_move_alike`) Every mode has the same damping ratio or loss factor. (`one_damping_for_all_modes`)
- **Kod:** `toporlogy.fem.base_motion:BaseMotion`, `toporlogy.core.shock`
- **Gösterildiği yer:** a panel with a lumped mass, shocks of 2 and 11 ms, frequencies up to half of the last mode taken
- **Göstermediği:** No other program and no vibration test was compared. Damping is an input.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_base_motion.py::test_bm1_spectrum_of_two_pulses` | analytic | shock spectrum of a half sine after the pulse against the closed form, largest difference in per cent | 0.081 % | `docs/foundations/prereg/SD9_base_motion.md` |
| `test_base_motion.py::test_bm5_frequency_response_with_few_modes` | internal_oracle | six modes and the rest against the solution of the whole system up to 1.6 times the first frequency, largest difference in per cent | 0.35 % | `docs/foundations/prereg/SD9_base_motion.md` |
| `test_base_motion.py::test_bm7_shock_of_the_panel` (2 durum) | internal_oracle | largest acceleration in a shock of 2 ms, eight modes and the rest against all, in per cent | −0.017 % | `docs/foundations/prereg/SD9_base_motion.md` |

## larc04

The LaRC04 criteria with linear shear are those of the source: uniaxial strengths, fracture plane and kink band.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** six expressions of Table 6; fracture plane from the maximum of the Mohr-Coulomb index over the angle (`docs/foundations/prereg/ASM_K1c_larc04.md`)
- **Kaynak:** S. T. Pinho, C. G. Dávila, P. P. Camanho, L. Iannucci, P. Robinson (2005), parts read: Sections 3.1 to 4.2, Appendix, Table 6
- **Kabuller:** A ply is linear in shear. (`linear_shear`) Across its fibres a ply is the same in all directions. (`transversely_isotropic_ply`)
- **Kod:** `toporlogy.core.larc04:LaRC04LinearShear`
- **Gösterildiği yer:** a ply under in-plane and three-dimensional stress
- **Göstermediği:** The figures of the source were not compared; no failure envelope of a tested laminate was predicted.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_larc04.py::test_k01_uniaxial_strengths` | analytic | index at each uniaxial strength, distance from one | 4.4e-16 | `docs/foundations/prereg/ASM_K1c_larc04.md` |
| `test_larc04.py::test_k02b_plane_stress_search_vs_eq64_oracle` | analytic | search over the angle against a dense one | 1.0e-11 | `docs/foundations/prereg/ASM_K1c_larc04.md` |
| `test_larc04.py::test_k08_parameters_and_refusals` | published | derived parameters against the formulas of the source by hand; kink angle in degrees | 7.097 | `docs/foundations/prereg/ASM_K1c_larc04.md` |

## creep_gradient

The gradient of a compliance after creep includes the history of the creep strain.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** dJ/dx of J(u(T)) with e_c' = A (q / s0)^n N integrated by backward Euler, by differentiating every step (`docs/foundations/prereg/CO_creep_topology.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Creep is in its second stage: its rate depends on stress and temperature only. (`secondary_creep`) The temperature does not change. (`constant_temperature`) Density scales the stiffness and the creep rate as the module says. (`density_scales_creep`)
- **Kod:** `toporlogy.optimization.creep_topology:CreepStructure`
- **Gösterildiği yer:** plane cantilever, ten steps, exponents 1 to 5
- **Göstermediği:** A converged design is a local one. No creep test of a part was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_creep_topology.py::test_co3_gradient_matches_fd` | gradient | derivative in a random direction against differences, best step | 7.1e-11 | `docs/foundations/prereg/CO_creep_topology.md` |
| `test_creep_topology.py::test_co2_forward_equals_history_fem` (2 durum) | internal_oracle | displacement in every step against the general history solver | 5.9e-16 | `docs/foundations/prereg/CO_creep_topology.md` |
| `test_creep_topology.py::test_co4b_detached_history_strong_creep_posthoc` | gradient | negative control: gradient without the history, relative error | 1.3e-2 | `docs/foundations/prereg/CO_creep_topology.md` |

## history_gradient

The gradient of any response of a load history on a general mesh is that of the computed path, by the factor of every cell, the parameters of the law, the loads, the supports and the initial state.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** K_n(T) lambda_n = -(dJ/du_n + terms of the state at n), stepping backwards through the derivative of the update x_n = g(x_(n-1), eps_n, theta) (`docs/foundations/prereg/SC2_history_adjoint.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Strains are small against one, so their elastic, plastic, thermal and creep parts add up. (`small_strains`) The loads grow so slowly that inertia does not matter. (`quasi_static`) The law of the material returns the derivative of its own update. (`consistent_tangent`) No point of the path lies at a switch between two branches of the law; the points next to one are counted. (`away_from_switches`)
- **Kod:** `toporlogy.optimization.history_adjoint:SolvedHistory`, `toporlogy.core.update_derivative`, `toporlogy.core.regions`, `toporlogy.fem.mesh.history:HistoryProblem`
- **Gösterildiği yer:** J2, Chaboche, Drucker-Prager, viscoelastic and creep laws on Q4, T6 and H8 meshes, up to twelve steps with a load that turns
- **Göstermediği:** No adjoint of another program was compared, and no finite strain. One of eight Taylor series misses its registered order (1.76 instead of 1.8).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_history_adjoint.py::test_ha1_the_grid_adjoint_of_j2_plasticity` (2 durum) | internal_oracle | J2 against the older path adjoint of the regular grid, 2-D and 3-D, relative | 9.9e-13 | `docs/foundations/prereg/SC2_history_adjoint.md` |
| `test_history_adjoint.py::test_ha6_work_of_an_elastic_body` | analytic | derivatives of the work of an elastic body by factors and support displacements; registered limit | 1e-10 | `docs/foundations/prereg/SC2_history_adjoint.md` |
| `test_history_adjoint.py::test_ha7_parameters_loads_supports_and_initial_state` | gradient | six parameters, loads, supports and initial strain against differences, worst relative | 3.1e-9 | `docs/foundations/prereg/SC2_history_adjoint.md` |
| `test_adjoint_of_parts.py::test_aj2_parts_that_yield` (4 durum) | gradient | yield stress, hardening and load of four parts with ties, points, springs, oblique supports and heat against differences, worst relative | 3.2e-9 | `docs/foundations/prereg/FD_S07_adjoint_of_parts.md` |
| `test_history_adjoint.py::test_ha8_a_forgotten_history_is_seen` | gradient | negative control: gradient without the history, relative error | 1.3 | `docs/foundations/prereg/SC2_history_adjoint.md` |

## mesh_responses

Stress of any criterion, linear buckling with a held load and natural frequencies on a general mesh have the values of the regular grid code, the loads of beam theory and exact gradients.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** f = sigma^T P sigma + q^T sigma; (K + K_s(preload) - lambda G) phi = 0; (K - omega^2 M) phi = 0; derivatives of the eigenvalues by the Rayleigh quotient (`docs/foundations/prereg/SC3_mesh_responses.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) Eigenvalues that lie together are taken together. (`whole_clusters`)
- **Kod:** `toporlogy.optimization.mesh_responses`, `toporlogy.optimization.stress:RelaxedIndex`, `toporlogy.fem.buckling`, `toporlogy.fem.modal`
- **Gösterildiği yer:** distorted plane and solid meshes; column and cantilever twenty times as long as high
- **Göstermediği:** A linear buckling factor is not a collapse load. No other program was compared. The design runs show that the pieces work together, not that a design is the best one.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_responses.py::test_gm2_buckling_on_a_grid` (4 durum) | internal_oracle | load factors against the grid code, relative | 4.3e-13 | `docs/foundations/prereg/SC3_mesh_responses.md` |
| `test_mesh_responses.py::test_gm4_differences_on_distorted_meshes` (7 durum) | gradient | six responses on each of seven elements against differences, worst relative | 5.7e-7 | `docs/foundations/prereg/SC3_mesh_responses.md` |
| `test_mesh_responses.py::test_gm5_column_and_cantilever` (3 durum) | analytic | critical load of a column against beam theory in per cent, T6 | −0.05 % | `docs/foundations/prereg/SC3_mesh_responses.md` |

## derivative_events

A gradient of a load history is refused when the path jumps inside a step, and one next to a switch of the law is marked as one-sided.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** a jump needs a point with (sigma(eps_n) - sigma(eps_(n-1))) : (eps_n - eps_(n-1)) < 0; such a step is repeated in parts until its strain change shrinks with the part (`docs/foundations/prereg/SC4_events.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Strains are small against one, so their elastic, plastic, thermal and creep parts add up. (`small_strains`) A jump carries at least a quarter of the change of strain of the points that soften. (`jump_large_enough`)
- **Kod:** `toporlogy.optimization.events`, `toporlogy.optimization.history_adjoint:SolvedHistory`
- **Gösterildiği yer:** a bar with a softening cell; six continuous paths of five laws
- **Göstermediği:** Smaller jumps are not seen. The derivative through a jump itself is not available.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_events.py::test_ev2_six_events` | analytic | one-sided slopes at contact, yielding and softening against closed forms; registered limit | 1e-3 | `docs/foundations/prereg/SC4_events.md` |
| `test_events.py::test_ev5_no_derivative_through_a_jump` | analytic | sudden drop of the load of a bar: end of the part of the step that holds it (closed form 0.0196) | 0.0203 | `docs/foundations/prereg/SC4_events.md` |
| `test_events.py::test_ev6_continuous_paths_pass` (6 durum) | analytic | no false alarm on six paths that are continuous by theory | no point softened | `docs/foundations/prereg/SC4_events.md` |

## mass_and_axes

Mass, centre, inertia and principal axes of closed surfaces, meshes and designs are those of closed forms, also for a body far from the origin.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** m = integral(rho); c = integral(rho x)/m; J = integral(rho (|r|^2 1 - r r^T)), r = x - c; J = R diag(I) R^T (`docs/foundations/prereg/DY1_mass_distribution.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Every cell or body has one density. (`constant_density`) The body has a closed surface of flat faces. (`closed_flat_surface`)
- **Kod:** `toporlogy.core.mass_properties`, `toporlogy.optimization.mass_responses`
- **Gösterildiği yer:** polyhedra, point masses, seven element types, designs on grids and meshes
- **Göstermediği:** The mass of a made part: weighing is not replaced. Products of inertia of thin coatings, liquids that move.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mass_distribution.py::test_dm1_polyhedra_in_closed_form` | analytic | volume, centre and inertia of polyhedra, worst relative difference | 1.1e-15 | `docs/foundations/prereg/DY1_mass_distribution.md` |
| `test_mass_distribution.py::test_dm2_a_body_far_from_the_origin` | analytic | inertia of a closed surface a million sizes from the origin, relative | 1.3e-11 | `docs/foundations/prereg/DY1_mass_distribution.md` |
| `test_mass_distribution.py::test_dm7_cells_against_their_boundary` (7 durum) | internal_oracle | moments of cells against integrals over their boundary, worst relative | 3.9e-15 | `docs/foundations/prereg/DY1_mass_distribution.md` |
| `test_mass_distribution.py::test_dm6_derivatives_of_moments_and_axes` | gradient | derivatives of the principal axes against differences | 6.1e-9 | `docs/foundations/prereg/DY1_mass_distribution.md` |

## free_rotation

The free rotation of a rigid body is given in closed form, and the splitting integrators keep its momentum in space for any number of steps.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** J dw/dt + w x J w = 0, dR/dt = R skew(w); elliptic functions; Montgomery's angle after one period (`docs/foundations/prereg/DY2_rigid_motion.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The body does not deform. (`rigid_body`) No torque acts on the body, or one that is a known function of time and attitude. (`torque_known`)
- **Kod:** `toporlogy.core.rigid_motion`
- **Gösterildiği yer:** bodies with three different and with two equal moments, both senses of the spin
- **Göstermediği:** Next to the separatrix the registered limit was missed: the time there cannot be resolved better than the data. No measured motion was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_rigid_motion.py::test_dr1_free_motion_in_closed_form` (8 durum) | external_solver | attitude and rates against DOP853 of SciPy, eight motions, worst difference | 4.3e-10 | `docs/foundations/prereg/DY2_rigid_motion.md` |
| `test_rigid_motion.py::test_dr3_montgomery_angle` (3 durum) | analytic | turning after one period of the motion against the solid angle and the energy, rad | 5e-15 | `docs/foundations/prereg/DY2_rigid_motion.md` |
| `test_rigid_motion.py::test_dr4_integrators_order_and_constants` | analytic | change of the momentum in space after 20 000 steps, relative | 4.9e-14 | `docs/foundations/prereg/DY2_rigid_motion.md` |

## momentum_of_flexible_bodies

A meshed body has the mass, momentum and angular momentum of the continuum, its elastic motions carry none, and a free body under loads is solved without supports.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** u = R a + v with R^T M v = 0; (K, M R; R^T M, 0)(v, a) = (f, ...); inertia relief f - M R (R^T M R)^-1 R^T f (`docs/foundations/prereg/DY3_body_motion.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The body is linear elastic in axes that move with it. (`elastic_in_the_axes_of_the_body`) The mass matrix is the consistent one. (`consistent_mass`)
- **Kod:** `toporlogy.fem.body_motion`, `toporlogy.fem.free_body`, `toporlogy.fem.base_motion`
- **Gösterildiği yer:** grids, seven elements of meshes, flat shells; small deformations on a large motion
- **Göstermediği:** Large deformations together with a large rotation. The effective mass of grid models was wrong before this work (+1.68 % on the coarsest mesh).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_body_motion.py::test_dt2_momentum_in_large_motion` (2 durum) | analytic | momentum and angular momentum of a body in large motion, worst relative | 1.6e-14 | `docs/foundations/prereg/DY3_body_motion.md` |
| `test_body_motion.py::test_dt7_bar_and_beam_in_closed_form` | analytic | compliance of a free beam that is pushed across at one end against beam theory | −0.095 % | `docs/foundations/prereg/DY3_body_motion.md` |
| `test_body_motion.py::test_dt6_free_body_against_the_bordered_system` (2 durum) | internal_oracle | displacements against the bordered system, worst relative | 8.6e-14 | `docs/foundations/prereg/DY3_body_motion.md` |
| `test_body_motion.py::test_dt10_the_mass_next_to_the_supports` | analytic | effective mass of the first bending mode of a cantilever against beam theory | −0.018 % | `docs/foundations/prereg/DY3_body_motion.md` |

## counted_modes

No natural mode below a frequency is missed, repeated ones included, and every computed eigenvalue comes with a bound that holds.

**NOT VERIFIED** (`stale`): toporlogy.solvers.eigen_count is not the code of the confirmed run

- **Denklem:** number of negative pivots of K - s M = number of eigenvalues below s; |lambda - theta| <= rho^2/(g - rho) (`docs/foundations/prereg/DY4_eigen_count.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The stiffness is symmetric and positive definite after the supports are taken out, the mass at least semidefinite. (`symmetric_positive`) The shift of the count is no eigenvalue. (`shift_beside_the_spectrum`)
- **Kod:** `toporlogy.solvers.eigen_count`, `toporlogy.fem.modal_analysis`
- **Gösterildiği yer:** grids, meshes and shells of up to some ten thousand unknowns
- **Göstermediği:** The frequencies of the continuum: the count is one of the discrete model. The target values of FV32 were read in the manual of another program, not in the NAFEMS report.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_eigen_count.py::test_de1_counts` | external_solver | counts at 730 shifts against all eigenvalues from LAPACK | no wrong count | `docs/foundations/prereg/DY4_eigen_count.md` |
| `test_eigen_count.py::test_de6_bounds_hold` | external_solver | largest error of 1080 eigenvalues over its bound (0.948 in one problem of order two) | 0.21 | `docs/foundations/prereg/DY4_eigen_count.md` |
| `test_modal_analysis.py::test_da3_nafems_fv32` (1 durum) | published | six frequencies of the tapered membrane NAFEMS FV32, Q9, worst relative difference | 0.007 % | `docs/foundations/prereg/DY8_modal_analysis.md` |

## largest_response_of_a_band

The largest vibration in a band of frequencies is enclosed between two bounds, at resonances that no list of frequencies finds.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** H(w) = c^T (K(iw) - w^2 M)^-1 b; a bound of |H| over an interval from its poles; intervals are cut until the bounds meet (`docs/foundations/prereg/DY12_resonance.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) All modes below a limit are known, and were counted. (`modes_counted`)
- **Kod:** `toporlogy.fem.resonance`, `toporlogy.fem.frequency_response`, `toporlogy.solvers.enclosure`, `toporlogy.solvers.dynamic_stiffness`
- **Gösterildiği yer:** viscous, structural and viscoelastic damping; displacement, velocity, acceleration, moving base
- **Göstermediği:** Damping itself is an input. No measured frequency response was compared: a prediction for a published impact test is registered and not yet evaluated.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_resonance.py::test_rs2_oscillators` | analytic | width of the enclosure of the peak of 40 oscillators, the closed form always inside | 9.8e-7 | `docs/foundations/prereg/DY12_resonance.md` |
| `test_resonance.py::test_rs4_a_sweep_misses_it` | internal_oracle | share of the largest value that a sweep of 1000 frequencies sees | 96 % | `docs/foundations/prereg/DY12_resonance.md` |
| `test_frequency_response.py::test_fr1_two_masses` | analytic | frequency response functions of two masses, worst relative difference | 3.7e-15 | `docs/foundations/prereg/DY11_frequency_response.md` |

## design_for_a_band

The design responses for a band of frequencies have exact derivatives, also where modes cross, and the design with the highest first frequency is not the one that vibrates least.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** value = (sum over the peaks of |H|^p)^(1/p); the peaks from a reduced model whose error is bounded (`docs/foundations/prereg/DY14_band_design.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) The peak that is followed stays a peak. (`peak_exists`)
- **Kod:** `toporlogy.optimization.band`, `toporlogy.solvers.reduced_response`
- **Gösterildiği yer:** plane cantilevers on grids
- **Göstermediği:** One example for the second half of the statement; it depends on the band. Local optima are not excluded.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_band_design.py::test_bd1_peaks_and_their_derivatives` | gradient | six kinds of response against differences, worst relative | 1.5e-9 | `docs/foundations/prereg/DY14_band_design.md` |
| `test_band_design.py::test_bd6_the_highest_frequency_is_not_the_best_design` | internal_oracle | largest tip acceleration of the design for the smallest peak; 46.5 for the highest frequency | 0.232 | `docs/foundations/prereg/DY14_band_design.md` |
| `test_reduced_response.py::test_ad1_the_bound_holds` | internal_oracle | error of the reduced model over its bound, at most | 0.22 | `docs/foundations/prereg/DY13_reduced_response.md` |

## linear_transients

The time integrators have the order, the damping and the stability limit of their theory, and keep the balance of energy.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** M a + C v + K u = f; generalised alpha, Newmark, central differences; G(rho) of one step in closed form (`docs/foundations/prereg/DY15_transient.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) The time step is constant where an order is stated. (`constant_step`)
- **Kod:** `toporlogy.solvers.time_schemes`, `toporlogy.fem.transient`
- **Gösterildiği yer:** grids, meshes, shells; viscoelastic materials with internal variables
- **Göstermediği:** Nonlinear motions, contact, plasticity. With its own choice of steps the integrator missed the registered limit (1.1 % where 0.5 % was asked for).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_transient_response.py::test_ti1_what_the_schemes_do` | analytic | one step against closed forms, worst difference | 3.3e-15 | `docs/foundations/prereg/DY15_transient.md` |
| `test_transient_response.py::test_ti4_explicit` | analytic | wave in a bar at the stability limit after five reflections | 1.9e-15 | `docs/foundations/prereg/DY15_transient.md` |
| `test_transient_response.py::test_ti3_energy_and_momentum` | analytic | work of the loads against the energy, relative | 7.7e-15 | `docs/foundations/prereg/DY15_transient.md` |

## random_vibration_on_several_axes

The stresses of a structure that is shaken along several axes at once, with spectra that belong together, have the covariance and the crossing rates of the exact process.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** S_u = H S_ff H^H; covariance = integral(Re S); rate of the largest von Mises stress as an integral over a sphere (`docs/foundations/prereg/DY16_multi_axis_random.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The random loads are Gaussian and stationary. (`gaussian_and_stationary`) The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`)
- **Kod:** `toporlogy.core.cross_spectra`, `toporlogy.core.stress_peaks`, `toporlogy.fem.multi_axis_random`
- **Gösterildiği yer:** forces, a base with three motions, supports that move apart
- **Göstermediği:** Crossings that come in clusters at a narrow resonance; loads that are not Gaussian apart from the two corrections; a measured flight or test.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_multi_axis_random.py::test_rv3_white_noise_against_lyapunov` | analytic | covariance under white noise against the Lyapunov equation, worst relative | 1.1e-7 | `docs/foundations/prereg/DY16_multi_axis_random.md` |
| `test_multi_axis_random.py::test_rv6_von_mises_peaks_in_closed_form` | analytic | shares and crossing rates in closed form, worst difference | 2.6e-14 | `docs/foundations/prereg/DY16_multi_axis_random.md` |
| `test_multi_axis_random.py::test_rv7_against_histories_in_time` | internal_oracle | crossings counted in a history of 400 000 steps against the rate | 1.1 standard errors | `docs/foundations/prereg/DY16_multi_axis_random.md` |

## rotating_structures

Whirl frequencies, critical speeds and the onset of instability of turning meshes agree with rotor and beam theory, and no whirl frequency is missed.

**NOT VERIFIED** (`stale`): toporlogy.fem.rotating is not the code of the confirmed run

- **Denklem:** M x'' + (C + 2 W G) x' + (K + K_s(W^2) - W^2 M_c) x = f, W the rate; det = 0 at a critical speed (`docs/foundations/prereg/DY17_rotating.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The structure turns at a constant rate. (`constant_rate`) The motion about the steady state is small. (`small_motion`)
- **Kod:** `toporlogy.fem.rotating`, `toporlogy.solvers.gyroscopic`
- **Gösterildiği yer:** solids on grids and meshes; round and unround rotors; isotropic and orthotropic bearings; a free body
- **Göstermediği:** Shells, fluid films, parts that turn at different rates, a measured rotor.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_rotating.py::test_ro5_a_disc_at_the_end_of_a_shaft` | analytic | whirl of an overhung disc against a rotor with two degrees of freedom, relative | 4.5e-7 | `docs/foundations/prereg/DY17_rotating.md` |
| `test_rotating.py::test_ro3_a_blade` | analytic | frequency of a turning beam over the one at rest against the theory with tension | 5.5e-5 | `docs/foundations/prereg/DY17_rotating.md` |
| `test_rotating.py::test_ro4_none_is_missing` | external_solver | counts against all eigenvalues from LAPACK | 0 wrong counts of 39 | `docs/foundations/prereg/DY17_rotating.md` |
| `test_rotating.py::test_ro8_a_satellite_that_loses_energy` | analytic | rate at which a flexible body leaves the axis of its smallest moment against its losses | 3.9e-6 | `docs/foundations/prereg/DY17_rotating.md` |

## vibration_with_large_amplitude

Periodic motions of nonlinear structures are followed through folds with their stability, on small models whose cubic forces are those of the mesh without an approximation.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** M q'' + C q' + K q + f(q) = F(t), q a Fourier series; Floquet multipliers; f from 1/2 E(q):D:E(q) on the modes and their static derivatives (`docs/foundations/prereg/DY18_nonlinear_vibration.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Rotations may be large, strains are small (material of St. Venant and Kirchhoff). (`large_rotations_small_strains`) The loads repeat with one period, and the response does so, too. (`periodic_loads`)
- **Kod:** `toporlogy.solvers.periodic`, `toporlogy.solvers.sudden_load`, `toporlogy.fem.cubic_model`
- **Gösterildiği yer:** oscillators, plane solids as thin beams and arches
- **Göstermediği:** Contact, plasticity, shells and plates; a measured backbone curve. With a softening spring 15 harmonics missed the registered 1e-9 and 21 met it.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_nonlinear_vibration.py::test_nv1_free_motions_against_the_elliptic_integral` | analytic | frequency of a hardening oscillator against the elliptic integral, 15 harmonics | 3.9e-12 | `docs/foundations/prereg/DY18_nonlinear_vibration.md` |
| `test_nonlinear_vibration.py::test_nv2_resonance_with_folds` | external_solver | states on a folded resonance curve against shooting with SciPy, worst difference | 7.9e-12 | `docs/foundations/prereg/DY18_nonlinear_vibration.md` |
| `test_nonlinear_vibration.py::test_nv6_a_beam_between_walls` | analytic | frequency over amplitude of a hinged beam against the elliptic integral | 9e-9 | `docs/foundations/prereg/DY18_nonlinear_vibration.md` |

## multiaxial_fatigue

The critical plane and the equivalent amplitudes of stresses whose components are out of phase are found exactly, and a design can be made for a number of cycles.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** amplitude = radius of the smallest circle around the path of the shear stress; damage D = sum n/N = index^k (`docs/foundations/prereg/DY19_fatigue.md`)
- **Kaynak:** W. N. Findley (1959), not read; B. Crossland (1956), not read; D. Benasciutti, R. Tovo (2005), not read
- **Kabuller:** The stresses of the cycles are elastic: fatigue of many cycles. (`elastic_cycles`) In a block of loads all stresses grow together. (`proportional_blocks`)
- **Kod:** `toporlogy.core.critical_plane`, `toporlogy.core.spectral_fatigue`, `toporlogy.optimization.fatigue`
- **Gösterildiği yer:** Findley, Crossland, Sines, Dang Van; Gaussian stresses with one or two peaks and a flat band
- **Göstermediği:** Any measured life. The formulas for wide bands give too little damage for two peaks, by up to a quarter; two registered limits were missed for this reason and stand as expected failures.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_multiaxial_fatigue.py::test_fa2_criteria_in_closed_form` | analytic | four criteria in tension, torsion and out of phase, worst relative difference | 4e-16 | `docs/foundations/prereg/DY19_fatigue.md` |
| `test_multiaxial_fatigue.py::test_fa8_the_index_of_a_programme` | gradient | derivative of the index against differences | 2.0e-11 | `docs/foundations/prereg/DY19_fatigue.md` |
| `test_multiaxial_fatigue.py::test_fa5_spectra_against_rainflow_counts` | internal_oracle | smallest ratio of the damage from a spectrum to the counted one (two peaks, exponent 10) | 0.76 | `docs/foundations/prereg/DY19_fatigue.md` |

## waves_in_periodic_structures

The bands of a periodic cell are complete, and a gap between two of them is proven for all wave vectors, not only for those on the edges of the irreducible zone.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** T(phi)^H (K - w^2 M) T(phi) p = 0; w_n^2 < s and w_(n+1)^2 > s in a box of phases by first-order parts taken exactly and bounded second-order ones (`docs/foundations/prereg/DY20_periodic_waves.md`)
- **Kaynak:** F. Bloch (1929), not read; O. Sigmund, J. S. Jensen (2003), not read
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) Waves lose no energy. (`no_losses`) The statement is about the cell with its mesh. (`discrete_cell`)
- **Kod:** `toporlogy.fem.bloch`, `toporlogy.solvers.hermitian_modes`, `toporlogy.optimization.band_gap`
- **Gösterildiği yer:** square cells of 64 to 1024 elements in the plane, two materials or holes
- **Göstermediği:** A measured gap. A proof in space takes thousands of solutions; one was made. The two cells for which the edges mislead were searched for.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_periodic_waves.py::test_bw2_a_uniform_medium` | analytic | squares of the frequencies of a uniform cell against folded plane waves, plane and space | 2.7e-15 | `docs/foundations/prereg/DY20_periodic_waves.md` |
| `test_periodic_waves.py::test_bw7_waves_that_decay` | analytic | decay in layers against transfer matrices | 4.4e-13 | `docs/foundations/prereg/DY20_periodic_waves.md` |
| `test_periodic_waves.py::test_bw6_a_gap_for_all_waves` | internal_oracle | proven width of a gap for which the edges of the zone promise 15.0 % | 0.04 to 1.24 % | `docs/foundations/prereg/DY20_periodic_waves.md` |
| `test_periodic_waves.py::test_bw10_the_derivative_of_a_gap` | gradient | derivative of the design response against differences | 3.6e-9 | `docs/foundations/prereg/DY20_periodic_waves.md` |

## gap_of_a_medium_of_pixels

The gap between two bands of a periodic medium made of pixels is enclosed for the medium itself, not for a mesh of it, and for all wave vectors.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** Z(moments of u) <= a(u, u) - s b(u, u) on every pixel: no more waves below sqrt(s) than negative eigenvalues of the sum of the Z; conforming elements count from the other side (`research/01_certified_band_gaps/THEORY.md`)
- **Kaynak:** V. Hoang, M. Plum, C. Wieners (2009), parts read; C. Carstensen, A. Ern, S. Puttkammer (2021), abstract only
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) Waves lose no energy. (`no_losses`) The material is constant in every pixel or voxel, or there is a hole. (`constant_in_every_pixel`)
- **Kod:** `toporlogy.fem.pixel_medium`, `toporlogy.solvers.phase_cover`
- **Gösterildiği yer:** two materials or holes, square and skew cells, cells of up to 1024 pixels and 216 voxels
- **Göstermediği:** Rounding errors beyond the margins: no interval arithmetic. Nothing about priority: a certified gap in three dimensions was published before (research/01_certified_band_gaps/PRIOR_ART.md). With corners the bounds close slowly.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_medium_bands.py::test_mb1_the_inequality_holds_for_every_function_on_a_pixel` | internal_oracle | least eigenvalue of right side minus left side over a fine space on six pixels | -2e-13 | `docs/foundations/prereg/RB1_medium_bands.md` |
| `test_medium_bands.py::test_mb3_uniform_media` | analytic | plane waves in the plane and in space: largest distance of the lower bound with 8 pixels a side | 2.7e-3 | `docs/foundations/prereg/RB1_medium_bands.md` |
| `test_medium_bands.py::test_mb4_layered_media` | analytic | waves in layers: largest distance of the lower bound with 8 pixels | 3.5e-3 | `docs/foundations/prereg/RB1_medium_bands.md` |
| `test_medium_bands.py::test_pc1_random_pencils_against_a_search` | internal_oracle | proofs for random pencils against a search over all phases, all on the right side | 36 | `docs/foundations/prereg/RB1_medium_bands.md` |
| `test_medium_bands.py::test_pc6_the_example_of_hoang_plum_and_wieners` | published | third eigenvalue of the example proven in 2009, where 17.26 was computed | 17.2676 | `docs/foundations/prereg/RB1_medium_bands.md` |

## cells_designed_where_the_gap_is_narrowest

The design response for a band gap can be taken at the wave vectors where the bands of the present design come closest, and from bounds of the medium instead of its mesh; its derivatives agree with differences.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** gap(x) = min over phi, psi of 2(w_(n+1)(psi) - w_n(phi))/(w_(n+1)(psi) + w_n(phi)); its derivative is that at the minimisers (Danskin) (`docs/foundations/prereg/RB2_critical_phases.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) Waves lose no energy. (`no_losses`) The extrema of the bands are those that the grid of 8 x 8 phases leads to. (`extrema_seen_by_the_grid`)
- **Kod:** `toporlogy.optimization.band_gap`, `toporlogy.fem.pixel_medium`, `toporlogy.solvers.phase_cover`
- **Gösterildiği yer:** square cells of 8 x 8 to 16 x 16 pixels, two materials
- **Göstermediği:** The search is a heuristic; the proof comes at the end (gap_of_a_medium_of_pixels). That such designs are better, and not only more honest, is a matter of statistics: research/01_certified_band_gaps/RESULTS.md, E4.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_critical_phases.py::test_cr2_derivatives` (2 durum) | gradient | derivative with phases looked for again and bounds of the medium against differences, worst | 1.6e-5 | `docs/foundations/prereg/RB2_critical_phases.md` |
| `test_critical_phases.py::test_cr1_critical_phases_against_a_search` | internal_oracle | what the edges of the irreducible zone miss of an extremum, where critical phases miss 1e-6 | 3.9 % | `docs/foundations/prereg/RB2_critical_phases.md` |
| `test_critical_phases.py::test_cr3_the_value_with_bounds_is_a_bound` | internal_oracle | value with bounds for a cell whose medium has 0.041 to 0.054 and whose mesh has 0.0885 | 0.0295 | `docs/foundations/prereg/RB2_critical_phases.md` |

## response_of_a_part

The natural frequencies of a part made of pixels and its largest response in a band of frequencies are enclosed for the part itself, not for a mesh of it.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** f_c'(K_c - s M_c)^-1 f_c <= sum f_j^2 / (l_j - s) <= f_b'(K_b - s M_b)^-1 f_b where both count the same frequencies below s; a whole band by a linear programme over the f_j^2 (`research/02_certified_peaks/THEORY.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) Every mode has the same damping ratio or loss factor. (`one_damping_for_all_modes`) Supports and loads cover whole sides of pixels. (`whole_sides_of_pixels`)
- **Kod:** `toporlogy.fem.pixel_structure`, `toporlogy.fem.pixel_response`, `toporlogy.solvers.moment_bounds`
- **Gösterildiği yer:** rods, cantilevers, plates with holes, a sandwich, a bar in space; up to three resonances in a band
- **Göstermediği:** Damping that differs between materials, carried masses, the motion of a single point. No measured response was compared. The literature was not searched for the two theorems.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_pixel_structure.py::test_ps1_membranes_and_boxes_against_closed_forms` | analytic | order of the lower bound of six frequencies of a membrane held all round | 3.99 | `docs/foundations/prereg/RB3_finite_parts.md` |
| `test_pixel_structure.py::test_ps3_bands_without_a_resonance` | internal_oracle | bands without a natural frequency that were recognised, none wrong | 52 of 52 | `docs/foundations/prereg/RB3_finite_parts.md` |
| `test_part_response.py::test_pr4_peaks_of_the_rod` (3 durum) | analytic | exact peaks of a damped rod: the upper bound lies above them by at most | 1.9 % | `docs/foundations/prereg/RB4_part_response.md` |
| `test_part_response.py::test_pr9_absolute_acceleration` | analytic | a rod on a moving base, with and without a scatter of the modulus: at most above | 1.8 % | `docs/foundations/prereg/RB5_parts_in_studies.md` |
| `test_part_response.py::test_pr6_from_the_base_to_the_tip` | internal_oracle | first peak of a cantilever by 8 x 2 elements with 4 nodes, too low by | 11 % | `docs/foundations/prereg/RB4_part_response.md` |

## imperfection_sensitivity

What an elastic structure carries beyond its critical load and with an imperfect shape follows from the exact third and fourth derivatives of its energy. The largest load of the whole solid comes with its derivatives by the design and by the shape.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** energy to degree four in the critical modes and the load; [K -f; c' 0](du/ds; dl/ds) = (0; 1); at dl/ds = 0: dl = phi' dr / phi' f (`docs/foundations/prereg/DY21_imperfections.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Rotations may be large, strains are small (material of St. Venant and Kirchhoff). (`large_rotations_small_strains`) Loads keep their size and direction while the part moves. (`dead_loads`) The deviation of the shape was there before any stress. (`stress_free_deviation`)
- **Kod:** `toporlogy.fem.koiter`, `toporlogy.fem.imperfect`, `toporlogy.fem.cubic_model`
- **Gösterildiği yer:** plane columns, arches and frames of slenderness 16 to 100, a square column in space
- **Göstermediği:** Shells, plasticity, residual stresses, a measured structure or shape. The first maximum of a path is not proven to be the lowest load, nor the worst deviation the worst of all.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_imperfections.py::test_ko1_column_against_the_elastica` | analytic | critical load of a column over Euler's, extrapolated to thin columns, difference from one | 9.4e-7 | `docs/foundations/prereg/DY21_imperfections.md` |
| `test_imperfections.py::test_ko3_two_modes_together` | analytic | critical load of a triangular frame with a double mode over slope-deflection equations | 1.00003 | `docs/foundations/prereg/DY21_imperfections.md` |
| `test_imperfections.py::test_ko7_what_changes_the_largest_load` | gradient | largest load by width and by shape against differences, worst relative | 9.2e-9 | `docs/foundations/prereg/DY21_imperfections.md` |
| `test_imperfections.py::test_ko8_random_and_measured_shapes` | internal_oracle | 20 random shapes: small energy against the whole solid, root mean square over the critical load | 6.6e-4 | `docs/foundations/prereg/DY21_imperfections.md` |

## part_analysis

A part on a general mesh, with supports, ties between meshes that do not fit, weight, pressure and temperature, has the displacements and reactions of another finite element code on the same mesh.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.files is not the code of the confirmed run

- **Denklem:** K u = f with C u = d; tie: integral(m (u_a - u_b)) = 0 for dual multipliers m; f from faces, volume and D alpha dT (`docs/foundations/prereg/GA4_boundary_conditions.md`)
- **Kaynak:** B. I. Wohlmuth (2000), not read
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) Loads keep their size and direction while the part moves. (`dead_loads`)
- **Kod:** `toporlogy.fem.mesh.model:ElasticModel`, `toporlogy.fem.mesh.mortar`, `toporlogy.fem.mesh.files`
- **Gösterildiği yer:** T3, T6, Q4, Q9, T4, T10, H8
- **Göstermediği:** Contact, plasticity, buckling. The edge of a tie that ends inside cells is known to one facet. The centrifugal load differs by 7e-4 because CalculiX integrates it with four points. A measured part.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_model.py::test_bc11_calculix` | external_solver | displacements and reactions against CalculiX, irregular mesh of T10, worst relative difference | 1e-5 | `docs/foundations/prereg/GA4_boundary_conditions.md` |
| `test_mesh_files.py::test_mf8_calculix_solves_our_file` (3 durum) | external_solver | displacements of T4, T10 and H8 against CalculiX, T10 | 5.6e-8 | `docs/foundations/prereg/GA1_mesh_files.md` |
| `test_mesh_model.py::test_bc5_tie` (3 durum) | analytic | error of a constant stress through a tie of two meshes that do not fit, at most | 6e-14 | `docs/foundations/prereg/GA4_boundary_conditions.md` |
| `test_mesh_model.py::test_bc1_tension_and_bending` (4 durum) | analytic | tension and bending by loads on the faces against the exact fields | 1e-9 | `docs/foundations/prereg/GA4_boundary_conditions.md` |
| `test_found_by_use.py::test_fu2_bond_over_part_of_a_face` | internal_oracle | energy of a tab bonded to the end of a plate against the same joint as one mesh, per cent, at most | 0.96 | `docs/foundations/prereg/GA13_found_by_use.md` |

## estimated_error

The error that is estimated from the smooth stress follows the true error in energy, and refining where it is large gives the best order also for a solution with a singular corner.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.recovery is not the code of the confirmed run

- **Denklem:** estimate^2 = integral((s* - s_h) : D^-1 : (s* - s_h)), s* from polynomials fitted to patches of cells (`docs/foundations/prereg/GA5_error_and_adaptivity.md`)
- **Kaynak:** O. C. Zienkiewicz, J. Z. Zhu (1992), not read; O. C. Zienkiewicz, J. Z. Zhu (1987), not read
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The mesh has the exact boundary, or curved cells on it. (`exact_boundary`)
- **Kod:** `toporlogy.fem.mesh.recovery:estimate_error`, `toporlogy.fem.mesh.recovery:adapt`, `toporlogy.fem.mesh.recovery:recover_stress`
- **Gösterildiği yer:** plane T3, T6, Q4, Q9; solid T4 and T10 on two sizes; one layer of cells through a thin part: 0.64 to 1.02
- **Göstermediği:** It is no bound. The error at a single point can be larger than the one in energy. For T3 and T6 the smooth stress missed the registered gain of half an order.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_recovery.py::test_re2_re3_thick_cylinder` (4 durum) | analytic | estimated over true energy error in a thick cylinder, the lowest of twelve meshes | 0.97 | `docs/foundations/prereg/GA5_error_and_adaptivity.md` |
| `test_mesh_recovery.py::test_re4_re5_l_shape` (2 durum) | analytic | exponent of the error against the unknowns on an L-shaped domain, T6 (alike everywhere: 0.27) | 1.0 | `docs/foundations/prereg/GA5_error_and_adaptivity.md` |
| `test_mesh_recovery.py::test_re6_hole_in_a_plate` | analytic | stress at the hole in a wide plate, exact 3 | 2.997 | `docs/foundations/prereg/GA5_error_and_adaptivity.md` |

## error_of_a_goal

The error of one wanted number (the mean displacement of a face, the force of a support, the motion of a reference point, a mean stress) is estimated with its sign, and a mesh refined for it reaches the wanted accuracy.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.recovery is not the code of the confirmed run

- **Denklem:** J(u) - J(u_h) = a(e, e*) with a second solution whose load is J; force of a support: R - R_h = -a(e, e*) with the shape of the part when the support moves by one (`docs/foundations/prereg/FD_C06_goals_degrees_histories.md`)
- **Kaynak:** R. Becker, R. Rannacher (2001), abstract only
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The mesh has the exact boundary, or curved cells on it. (`exact_boundary`)
- **Kod:** `toporlogy.fem.mesh.goals:Goal`, `toporlogy.fem.mesh.goals:force_of_support`, `toporlogy.fem.mesh.goals:mean_displacement`, `toporlogy.fem.mesh.goals:mean_stress`, `toporlogy.fem.mesh.goals:motion_of_point`, `toporlogy.fem.mesh.recovery:goal_error`
- **Gösterildiği yer:** plane parts with T3 and T6 cells
- **Göstermediği:** It is no bound: on coarse quadratic cells at sharp corners it was up to 1.42 times the true error, for the mean motion of a loaded curved face down to 0.56 of it, and for a goal made of two motions whose errors take each other away it says little.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_goals_degrees_histories.py::test_gq6_a_thick_tube` (2 durum) | analytic | estimated over true error of the force that widens a thick tube (Lame), the lowest | 0.80 | `docs/foundations/prereg/FD_C06_goals_degrees_histories.md` |
| `test_goals_degrees_histories.py::test_gq2_estimate_over_true_error` (3 durum) | internal_oracle | estimated over true error of six goals of a part with four sharp corners, T6 cells of 3 mm, the largest | 1.14 | `docs/foundations/prereg/FD_C06_goals_degrees_histories.md` |
| `test_goals_degrees_histories.py::test_gq3_the_mesh_for_a_number` (3 durum) | internal_oracle | true error of a goal on a mesh refined for it to 0.1 per cent, the largest of three, per cent | 0.098 | `docs/foundations/prereg/FD_C06_goals_degrees_histories.md` |

## error_beyond_yield

The error of a state of a history is estimated from its smooth stresses and strains, and a mesh refined for the history does better than an even one with as many cells.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** eta^2 = (|s* - s_h|^2/|s|^2 + |e* - e_h|^2/|e|^2)/2 in the norms of the elastic energy, against the largest state so far (`docs/foundations/prereg/FD_C06_goals_degrees_histories.md`)
- **Kaynak:** O. C. Zienkiewicz, J. Z. Zhu (1992), not read
- **Kabuller:** The mesh has the exact boundary, or curved cells on it. (`exact_boundary`)
- **Kod:** `toporlogy.fem.mesh.adapt_history:history_error`, `toporlogy.fem.mesh.adapt_history:refine_history`, `toporlogy.fem.mesh.adapt_history:adapt_history`
- **Gösterildiği yer:** notched bars with J2 hardening in plane strain, around an axis and at large strains, pulled and released
- **Göstermediği:** It is no bound. After the load was taken away in plane strain it was half of the true error on a coarse mesh; the error of the time steps is not in it.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_goals_degrees_histories.py::test_ha6_a_hollow_sphere` | analytic | estimated over true error of a perfectly plastic hollow sphere, yielded to half its wall, the lowest | 0.91 | `docs/foundations/prereg/FD_C06_goals_degrees_histories.md` |
| `test_goals_degrees_histories.py::test_ha1_the_error_beyond_yield` (8 durum) | internal_oracle | estimated over true error at half and full load, two meshes, three parts, the lowest | 0.75 | `docs/foundations/prereg/FD_C06_goals_degrees_histories.md` |
| `test_goals_degrees_histories.py::test_ha3_refined_on_the_way` (3 durum) | internal_oracle | true error of notched bars whose mesh was refined on the way to a wanted 3 per cent, the largest, per cent | 3.96 | `docs/foundations/prereg/FD_C06_goals_degrees_histories.md` |

## thin_cells

H8 cells with assumed and added strains bend like plates and shells at any thickness, with the faces and unknowns of a solid.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** K = integral(B^T D B), B = B~ - M H^-1 L: transverse shear from the middles of the edges, thickness strain from the corners of the middle plane, eight added strains eliminated in every cell (`docs/foundations/prereg/FD_C04_thin_cells.md`)
- **Kaynak:** E. N. Dvorkin, K.-J. Bathe (1984), abstract only; J. C. Simo, M. S. Rifai (1990), not read; P. Betsch, E. Stein (1995), not read; R. H. MacNeal, R. L. Harder (1985), no record; V. Z. Vlasov (1961), no record
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) The cells have straight edges and corners moved by at most a fifth of their size. (`nearly_regular_cells`)
- **Kod:** `toporlogy.fem.mesh.solid_shell:ThinCells`, `toporlogy.fem.mesh.solid_shell:wall_axis`, `toporlogy.fem.mesh.wall:wall_along`
- **Gösterildiği yer:** elastic walls with one to three rows of cells, nearly rectangular in their plane
- **Göstermediği:** Long cells with one side four times the other were 26 per cent too stiff in their plane. Yielding and histories of large displacements are refused. No measurement.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_thin_cells.py::test_tc2_supported_plate_from_10_to_1000` (2 durum) | analytic | deflection of a supported plate over the series, lengths of 10 to 1000 thicknesses, the lowest | 0.9906 | `docs/foundations/prereg/FD_C04_thin_cells.md` |
| `test_thin_cells.py::test_tc3_published_shells` (7 durum) | published | deflection of a pinched cylinder over the published value, the worst of four shells | 0.9884 | `docs/foundations/prereg/FD_C04_thin_cells.md` |
| `test_thin_cells.py::test_tc4_a_panel_with_a_hole_in_calculix` | external_solver | displacements of a panel with a hole against C3D10 cells of CalculiX, the largest difference, per cent | 0.76 | `docs/foundations/prereg/FD_C04_thin_cells.md` |
| `test_thin_cells.py::test_tc10_a_channel_buckles_by_twisting` | analytic | load at which a channel buckles by twisting over that of the theory of thin-walled bars: 22.60 against 22.46 | 22.60 | `docs/foundations/prereg/FD_C04_thin_cells.md` |

## layered_walls

Walls of layers with directions of their own have the deflections and frequencies of three-dimensional elasticity, and the stress between two layers follows from the forces that they put on each other.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** D = T^T D' T in every cell; integral(N_a t) = sum over the cells of one side of integral(B^T s) at the nodes of the joint (`docs/foundations/prereg/FD_L02_layered_walls.md`)
- **Kaynak:** N. J. Pagano (1970), not read: values quoted by others
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`)
- **Kod:** `toporlogy.fem.mesh.directions:wall_frames`, `toporlogy.fem.mesh.directions:turned_stiffness`, `toporlogy.fem.mesh.joints:joint_stress`
- **Gösterildiği yer:** elastic plies; one row of thin cells per ply where the span is ten thicknesses or more
- **Göstermediği:** A ply as thick as an eighth of its span needs several rows, and the estimated error does not show it. At a free edge the stress between plies has no finite value. No ply fails here, and nothing was measured.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_layered_solids.py::test_lm2_deflection_of_supported_plates` (7 durum) | analytic | deflection of supported laminates over the exact solution, spans of ten and a hundred thicknesses, one row of cells per ply, the lowest | 0.9842 | `docs/foundations/prereg/FD_L02_layered_walls.md` |
| `test_layered_solids.py::test_lm9_the_stress_of_a_joint` (5 durum) | analytic | stress between two plies at every node of the joint against the exact solution, the largest error, per cent of the largest stress | 3.8 | `docs/foundations/prereg/FD_L02_layered_walls.md` |
| `test_layered_solids.py::test_lm6_the_same_cells_in_calculix` | external_solver | displacements of off-axis plies, bent and heated, against CalculiX with the same cells | 2.9e-7 | `docs/foundations/prereg/FD_L02_layered_walls.md` |

## stress_intensities

K_I, K_II and K_III at the tip or along the front of a crack in an elastic part follow from an integral over a tube around it, for a front of any shape.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** K = E' I / (2 L), I = integral((s_ij ua_i,k + sa_ij u_i,k - s:ea delta_kj) q_k,j + sa_ij,j u_i,k q_k) - the same over the faces of the crack and the ends of the front (`docs/foundations/prereg/FD_F05_cracks.md`)
- **Kaynak:** J. R. Rice (1968), not read; C. F. Shih, B. Moran, T. Nakamura (1986), abstract only; H. Tada, P. C. Paris, G. R. Irwin (2000), no record; M. Y. He, J. W. Hutchinson (2000), parts read
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) The stiffness is the same in all directions. (`isotropic_stiffness`) The faces of the crack do not press on each other. (`closed_faces_are_free`)
- **Kod:** `toporlogy.fem.mesh.crack_front:stress_intensities`, `toporlogy.fem.mesh.crack_front:open_crack`, `toporlogy.fem.mesh.crack_front:crack_fronts`
- **Gösterildiği yer:** plane cracks in solids and any lines in the plane, in one isotropic material, T6 and T10 cells of a fifth of the crack or less
- **Göstermediği:** The numbers go up and down by a few per cent from node to node of a front. Cracks between two materials, contact of the faces, temperature and weight inside the tube are refused. No measured K was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_crack_front.py::test_cf3_a_round_crack` (3 durum) | analytic | largest error of K_I, K_II, K_III along a round crack under tension, pressure and shear, per cent of the largest K | 4.5 | `docs/foundations/prereg/FD_F05_cracks.md` |
| `test_crack_front.py::test_cf5_an_edge_crack_from_a_file` | published | K_I of an edge crack over the polynomial of the handbooks | 0.9915 | `docs/foundations/prereg/FD_F05_cracks.md` |
| `test_crack_front.py::test_cf4_the_energy_of_a_growing_crack` | internal_oracle | J along the front over the energy that a longer crack sets free | 0.994 | `docs/foundations/prereg/FD_F05_cracks.md` |
| `test_crack_growth.py::test_cg11_an_arc` (2 durum) | analytic | largest error of K_II of an arc in the plane under pull from all sides, per cent | 0.59 | `docs/foundations/prereg/FD_F06_crack_growth.md` |

## crack_growth

A crack in the plane that is lengthened mesh by mesh goes the way of the largest hoop stress, and takes as many rounds of a programme of loads as the law of its material says.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** da/dN = rate (K_max (1 - R)^g / at)^m; N = integral da / sum over the cycles; tan(turn/2) = -2 K_II / (K_I + sqrt(K_I^2 + 8 K_II^2)); after an overload times (r/(z - a))^p (`docs/foundations/prereg/FD_F06_crack_growth.md`)
- **Kaynak:** P. Paris, F. Erdogan (1963), no record; K. Walker (1970), no record; O. E. Wheeler (1972), not read; F. Erdogan, G. C. Sih (1963), not read
- **Kabuller:** The metal yields only in a zone around the tip of the crack that is small against the crack and the material around it. (`small_scale_yielding`) The faces of the crack do not press on each other. (`closed_faces_are_free`) The crack is long beside the grains of the metal, as those were with which its law was measured. (`crack_is_long`) The law of crack growth was measured on this metal, with this thickness, temperature and environment. (`law_of_this_sheet`) Every cycle grows the crack as if the ones before it had not been there. (`cycles_grow_alone`)
- **Kod:** `toporlogy.core.crack_growth`, `toporlogy.execution.part_growth`, `toporlogy.fem.mesh.crack_front`
- **Gösterildiği yer:** cracks in the plane, laws of Paris, Walker and Forman, programmes with one or several load cases, Wheeler's overloads
- **Göstermediği:** How a real metal grows its cracks: no measured curve was compared, and the scatter of the law is not in the number. Fronts in solids do not grow. Closure before K = 0 and short cracks are not in the law.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_crack_growth.py::test_cg7_cg8_through_a_plate` | analytic | programmes from 5 to 30 mm in a plate of 100 mm against the closed integral, per cent | +0.57 | `docs/foundations/prereg/FD_F06_crack_growth.md` |
| `test_crack_growth.py::test_cg10_it_finds_its_way` (3 durum) | analytic | first turn of a crack at 45 degrees to the load, 53.13 degrees in theory | 53.11 | `docs/foundations/prereg/FD_F06_crack_growth.md` |
| `test_crack_growth.py::test_cg6_overloads_against_every_cycle` (2 durum) | internal_oracle | programmes with overloads against a loop over every cycle, relative | -3.4e-4 | `docs/foundations/prereg/FD_F06_crack_growth.md` |

## sound_in_a_fluid

Sound in closed rooms, at linings and from vibrating bodies into the open is solved with one formulation: natural frequencies are counted, the ledger of the power closes, and what leaves the mesh does not come back.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** (K - w^2 M + i w B/Z) p = i w (v_n N dS + Q N); layer with s = 1 - i c/(w (L - x)) (`docs/foundations/prereg/FD_A01_sound.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The pressure of a sound is small beside the pressure at rest, and what moves in it moves little beside a wave length. (`sound_is_small`) The fluid rests before the sound comes, and friction and heat conduction take nothing from it but the loss factor that is given. (`fluid_at_rest`) A lining answers at every point to the pressure at that point only, with the impedance that is given. (`lining_answers_on_the_spot`)
- **Kod:** `toporlogy.fem.mesh.acoustics`
- **Gösterildiği yer:** a fluid at rest, about 6 quadratic or 12 linear cells to a wave length
- **Göstermediği:** No measured sound field was compared. The impedance of a lining is input. No flow, no porous material with waves of its own.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_sound.py::test_ac1_natural_frequencies_of_a_box` | analytic | twelve natural frequencies of a room, four elements, worst, per cent | 0.73 | `docs/foundations/prereg/FD_A01_sound.md` |
| `test_sound.py::test_ac3_what_a_wall_sends_back` | analytic | reflection at five impedances and two frequencies, worst | 3e-4 | `docs/foundations/prereg/FD_A01_sound.md` |
| `test_sound.py::test_ac5_a_sphere_that_breathes` | analytic | pressure of a breathing sphere at ka = 0.5 to 5, worst | 4.8e-3 | `docs/foundations/prereg/FD_A01_sound.md` |
| `test_sound.py::test_ac9_a_cabin_by_another_code` | external_solver | pressure in a room with a sloping wall, a lining and a vibrating floor against NGSolve | 5.6e-4 | `docs/foundations/prereg/FD_A01_sound.md` |

## structure_and_fluid_together

A structure and the fluid beside it are solved together, in a cycle and in time, on meshes that need not match: common natural frequencies are counted, and what the structure gives the fluid gets.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** (K_s - w^2 M_s) u + A p = F; A^T u + (K_f - w^2 M_f) p / w^2 = i b / w (`docs/foundations/prereg/FD_A04_wet_structures.md`)
- **Kaynak:** P. Causin, J.-F. Gerbeau, F. Nobile (2005), not read: from memory
- **Kabuller:** The pressure of a sound is small beside the pressure at rest, and what moves in it moves little beside a wave length. (`sound_is_small`) The fluid rests before the sound comes, and friction and heat conduction take nothing from it but the loss factor that is given. (`fluid_at_rest`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.fem.mesh.vibroacoustics`
- **Gösterildiği yer:** linear structure, linear sound; in time walls with a constant real impedance
- **Göstermediği:** No measurement of a structure in water was compared. No flow, no waves on a free surface. A push that comes at once blurs at its front: 3.2 % after 50 cells.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_wet_structures.py::test_va2_a_flexible_wall_over_a_box_of_water` | analytic | five natural frequencies of a steel wall and the water under it, worst, per cent | 0.22 | `docs/foundations/prereg/FD_A04_wet_structures.md` |
| `test_wet_structures.py::test_va6_the_mass_that_water_adds` | analytic | added mass over own mass of a ring in water, for 3 | 2.99998 | `docs/foundations/prereg/FD_A04_wet_structures.md` |
| `test_wet_structures.py::test_va14_water_hammer` | analytic | pressure behind the front in a steel pipe over Korteweg's | 0.9999 | `docs/foundations/prereg/FD_A04_wet_structures.md` |
| `test_wet_structures.py::test_va15_a_wall_between_two_rooms_by_another_code` | external_solver | a wall between two rooms of water against NGSolve, three frequencies, worst, per cent | 0.20 | `docs/foundations/prereg/FD_A04_wet_structures.md` |

## sound_through_a_wall

The sound that gets through one or two walls at a right angle, and what a vibrating face sends out, agree with the closed forms to a small part of a decibel; bands are summed as powers.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** TL = 10 log10(W_in / W_out); mass law 10 log10(1 + (w m / (2 rho c))^2) (`docs/foundations/prereg/FD_A04_wet_structures.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The pressure of a sound is small beside the pressure at rest, and what moves in it moves little beside a wave length. (`sound_is_small`) The fluid rests before the sound comes, and friction and heat conduction take nothing from it but the loss factor that is given. (`fluid_at_rest`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.fem.mesh.vibroacoustics:passage`, `toporlogy.fem.mesh.vibroacoustics:transmission_loss`
- **Gösterildiği yer:** plane waves at a right angle in a tube
- **Göstermediği:** Real walls are tested with sound from all sides and in an opening with an edge: neither is here, and no measured transmission loss was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_wet_structures.py::test_va9_one_wall_and_two_walls` | analytic | loss of one and of two walls against exact layers, 50 to 1000 Hz, worst, dB | 2.7e-4 | `docs/foundations/prereg/FD_A04_wet_structures.md` |
| `test_wet_structures.py::test_va11_a_piston_in_a_wall` | analytic | radiation efficiency of a piston in a wall, ka = 1 and 3, worst | 1.3e-4 | `docs/foundations/prereg/FD_A04_wet_structures.md` |

## declared_derivatives

Every response of a design study says what it is, where its derivative is missing and what it takes for granted; the derivatives agree with extrapolated differences, and a result belongs to the model that made it.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** |D_h f - df/dx d| -> 0 with h^2 (`docs/foundations/prereg/FD_O01_responses.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The temperatures do not change with time any more. (`steady_heat`) The flow does not change with time. (`steady_flow`) A cell that is neither empty nor full has a stiffness made up for the search. (`grey_is_made_up`)
- **Kod:** `toporlogy.optimization.contract`, `toporlogy.optimization.responses`, `toporlogy.optimization.study`
- **Gösterildiği yer:** responses of design studies on grids, meshes, laminates and frames
- **Göstermediği:** Kinks are announced, not differentiated. That a gradient is right does not make the response the right one for a part.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_response_contract.py::test_rc2_heat_through_a_wall` | analytic | thermal compliance of three layers and its derivatives by their conductivities, relative | 1e-11 | `docs/foundations/prereg/FD_O01_responses.md` |
| `test_response_contract.py::test_rc3_coupled_physics` | gradient | heat and load, a cooled plate, a finned radiator: largest error of a directional derivative | 8e-10 | `docs/foundations/prereg/FD_O01_responses.md` |
| `test_response_contract.py::test_rc10_against_another_optimizer` | external_solver | a convex sheet of eight thicknesses against SciPy's SLSQP with differences | 2.3e-10 | `docs/foundations/prereg/FD_O01_responses.md` |
| `test_response_contract.py::test_rc7_dimensions_as_declared` | internal_oracle | values in three systems of units against the declared dimension | 1e-13 | `docs/foundations/prereg/FD_O01_responses.md` |

## optimum_and_its_bound

With a first-order residual as the criterion a run stops at a stationary point; for a convex problem a lower bound of the objective and of the violation is proved from the gradients of the last design.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** f(x) >= f(x0) + df(x0) (x - x0) (`docs/foundations/prereg/FD_O07_optimality.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The objective and the constraints are convex in the design. (`convex_problem`)
- **Kod:** `toporlogy.optimization.diagnostics`, `toporlogy.optimization.study`
- **Gösterildiği yer:** smooth problems; the bounds hold for convex ones only
- **Göstermediği:** For a problem that is not convex (penalised densities) a stationary point is one of many.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_optimality.py::test_op1_an_exact_optimum` (1 durum) | analytic | least weighted sum of reciprocals, forty variables, relative to the closed form | 1.8e-11 | `docs/foundations/prereg/FD_O07_optimality.md` |
| `test_optimality.py::test_op1b_what_it_says_is_true` | analytic | four optimizers: where one says that it converged, relative to the closed form | 1e-4 | `docs/foundations/prereg/FD_O07_optimality.md` |
| `test_optimality.py::test_op2_a_convex_sheet` | internal_oracle | a sheet of variable thickness, four optimizers: largest distance to the proved bound | 4.1e-5 | `docs/foundations/prereg/FD_O07_optimality.md` |
| `test_optimality.py::test_op5_constraints_that_exclude_each_other` (1 durum) | internal_oracle | two constraints that exclude each other: proved bound of the violation, for 0.218 by bisection | 0.210 | `docs/foundations/prereg/FD_O07_optimality.md` |

## design_for_a_failure_probability

A design can be asked to miss a limit with a given probability at most; the returned design is tested with draws it has not seen, and too few draws give no verdict.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** P(g(xi) > 0) ~ Phi(-beta), beta = min |z| for g = 0 (`docs/foundations/prereg/FD_O06_reliability.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The random numbers have the distributions that they were given. (`known_distributions`) A cell that is neither empty nor full has a stiffness made up for the search. (`grey_is_made_up`)
- **Kod:** `toporlogy.optimization.reliability`
- **Gösterildiği yer:** linear parts under load cases with random factors
- **Göstermediği:** The probability is that of the given distributions. Their tails are an assumption; tests of parts rarely reach them.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_reliability.py::test_rb1_rb3_two_normal_numbers` | analytic | strength minus load, normal, correlated: distance and place of the most likely failure | 1e-15 | `docs/foundations/prereg/FD_O06_reliability.md` |
| `test_reliability.py::test_rb1_a_rare_failure` | analytic | a probability of 1e-6 from 20 000 weighted draws, per cent | 1.7 | `docs/foundations/prereg/FD_O06_reliability.md` |
| `test_reliability.py::test_rb6_derivative` | gradient | derivative by the design under random loads, stiffness and strength | 1e-6 | `docs/foundations/prereg/FD_O06_reliability.md` |
| `test_reliability.py::test_rb8_the_intervals_cover` | analytic | of 100 repetitions, intervals of 95 % that contain the value | 95 | `docs/foundations/prereg/FD_O06_reliability.md` |

## outline_and_sections_as_a_design

The outline of a part and the sizes of the sections of a frame can be designed; the derivatives are those of the discrete problem, and a design with folded cells is refused.

**NOT VERIFIED** (`stale`): toporlogy.optimization.shape is not the code of the confirmed run; toporlogy.fem.frame is not the code of the confirmed run

- **Denklem:** X(p) = X0 + sum p_i V_i (`docs/foundations/prereg/FD_O02_shape_and_sizes.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.optimization.shape`, `toporlogy.optimization.sizing`, `toporlogy.fem.frame`
- **Gösterildiği yer:** linear parts and frames; pressure on moving faces, weight and loads along members
- **Göstermediği:** A stress limit on a moving outline is as good as the mesh beside it; the returned part has to be meshed anew and calculated again.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_shape_and_sizes.py::test_sz4_the_cantilever_of_svanberg` | analytic | least weight of five hollow squares for a tip displacement, relative to the closed form | 4e-12 | `docs/foundations/prereg/FD_O02_shape_and_sizes.md` |
| `test_shape_and_sizes.py::test_sh4_the_hole_of_even_stress` (1 durum) | analytic | a hole in a sheet pulled 2 : 1, from a circle: ratio of the axes for 2 | 1.997 | `docs/foundations/prereg/FD_O02_shape_and_sizes.md` |
| `test_shape_and_sizes.py::test_sh5c_the_miss_is_that_of_the_mesh` | analytic | thinnest wall of a cylinder under pressure against Lame's formula, 24 cells | 9.2e-5 | `docs/foundations/prereg/FD_O02_shape_and_sizes.md` |
| `test_shape_and_sizes.py::test_sh2_derivatives` | gradient | compliance, displacement, volume and stress of moving meshes, five elements | 1e-10 | `docs/foundations/prereg/FD_O02_shape_and_sizes.md` |
| `test_shape_and_sizes.py::test_sz6_a_frequency` | external_solver | lightest frame for a frequency against SciPy's SLSQP with differences | 1e-10 | `docs/foundations/prereg/FD_O02_shape_and_sizes.md` |

## part_of_a_design

The part that a design by densities on a general mesh stands for is cut out of the mesh along its outline. Its volume, stiffness and limits are calculated again on a mesh of its own, and two meshes of one problem give nearly the same part.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** {x: H(x) = eta} (`docs/foundations/prereg/FD_O03_black_and_white.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.fem.mesh.cutting`, `toporlogy.optimization.returned_part`, `toporlogy.optimization.robust`
- **Gösterildiği yer:** designs on meshes of triangles, quadrilaterals, tetrahedra and hexahedra
- **Göstermediği:** Smallest walls are controlled in the plane; in space they were only measured. A part that fits its limits can still be impossible to make.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_black_and_white.py::test_cu1_disc_and_ball` | analytic | a ball cut out of 16 x 16 x 16 cubes, curved cells, volume, relative | 1.9e-5 | `docs/foundations/prereg/FD_O03_black_and_white.md` |
| `test_black_and_white.py::test_cu2_cu3_random_surfaces` | analytic | 40 random surfaces through distorted meshes: volume against the closed form for a simplex | 2.8e-13 | `docs/foundations/prereg/FD_O03_black_and_white.md` |
| `test_black_and_white.py::test_bw4_the_part_in_another_program` | external_solver | displacements of the returned part in CalculiX, relative | 3.0e-7 | `docs/foundations/prereg/FD_O03_black_and_white.md` |
| `test_black_and_white.py::test_bw3_two_meshes_one_problem` | internal_oracle | compliances of the parts from squares and from graded triangles, per cent apart | 0.26 | `docs/foundations/prereg/FD_O03_black_and_white.md` |

## heated_laminates

A laminated shell between supports that do not give way vibrates under the membrane forces of its heat and its loads; the frequencies fall to zero where it buckles, and they have derivatives by the angles and thicknesses of the plies.

**NOT VERIFIED** (`stale`): toporlogy.fem.laminated_shell is not the code of the confirmed run

- **Denklem:** (K + K_g(N)) phi = w^2 M phi, N = [A B] e(u) - N_T dT (`docs/foundations/prereg/FD_L06_heated_laminates.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) Straight lines across the thickness stay straight. (`straight_normals`)
- **Kod:** `toporlogy.fem.laminated_shell`, `toporlogy.optimization.laminate_responses`
- **Gösterildiği yer:** flat and slightly curved panels before they buckle
- **Göstermediği:** A real panel deviates from its drawing: its frequency does not reach zero at the critical temperature but turns up again. No measured frequency was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_heated_laminates.py::test_lp1_free_curvature` (1 durum) | analytic | strains and curvatures of a free 0/90 laminate cooled by 100 degrees, relative | 6e-11 | `docs/foundations/prereg/FD_L06_heated_laminates.md` |
| `test_heated_laminates.py::test_lp2_heated_plate` | analytic | four frequencies of a cross-ply plate at 9/10 of its critical change of temperature, per cent | 0.97 | `docs/foundations/prereg/FD_L06_heated_laminates.md` |
| `test_heated_laminates.py::test_lp4_derivatives` (1 durum) | gradient | derivatives by an angle and two thicknesses, two zones, behind buckling, against differences | 3e-11 | `docs/foundations/prereg/FD_L06_heated_laminates.md` |
| `test_heated_laminates.py::test_lp9_layered_solid_in_the_limit` | internal_oracle | a clamped plate pressed by cold against thin solid cells through every ply, both in the limit of two meshes, per cent | 0.65 | `docs/foundations/prereg/FD_L06_heated_laminates.md` |

## limit_states_of_a_design

The load at which an imperfect structure gives way, strength, life and buckling are limits of a design, and they hold on the part that is drawn from it, on meshes whose cells are halved until the values settle.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** K(u) du/ds = f dl/ds; dl/ds = 0; dl = phi' dr / phi' f; v = v(h/2) + |v(h/2) - v(h)| (`docs/foundations/prereg/FD_O04_limit_states.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Rotations may be large, strains are small (material of St. Venant and Kirchhoff). (`large_rotations_small_strains`) Loads keep their size and direction while the part moves. (`dead_loads`) The deviation of the shape was there before any stress. (`stress_free_deviation`) The material is linear elastic. (`linear_elastic`) Damages add up, and the order of the loads does not count (Miner's rule). (`miner`) In a block of loads all stresses grow together. (`proportional_blocks`)
- **Kod:** `toporlogy.optimization.collapse`, `toporlogy.optimization.returned_part`, `toporlogy.optimization.mesh_responses`, `toporlogy.configuration.mesh_post`
- **Gösterildiği yer:** plane arches that stay elastic until they give way; plane parts with loads in blocks
- **Göstermediği:** Yielding during the collapse, collapse out of the plane, and any measured strength, life or collapse of a designed part. A real width bore up to 3.4 per cent more than the plane model.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_limit_states_of_a_design.py::test_ls1_a_shallow_arch_by_the_theory_of_shallow_arches` | analytic | largest load of a clamped arch of L/h = 200 against the theory of shallow arches, per cent | 0.12 | `docs/foundations/prereg/FD_O04_limit_states.md` |
| `test_limit_states_of_a_design.py::test_ls9b_it_is_the_width` | external_solver | three designed arches as bricks in CalculiX without Poisson's ratio, per cent | 0.10 | `docs/foundations/prereg/FD_O04_limit_states.md` |
| `test_limit_states_of_a_design.py::test_ls2_derivatives` | gradient | derivatives of the collapse load by the widths of 40 columns, for a given and for the worst deviation, against differences | 1.4e-6 | `docs/foundations/prereg/FD_O04_limit_states.md` |
| `test_limit_states_of_a_design.py::test_ls4_fatigue_on_a_general_mesh` | internal_oracle | damage index on a general mesh against the one of the grid | 5.6e-16 | `docs/foundations/prereg/FD_O04_limit_states.md` |

## wings_as_a_design

The speeds of divergence and flutter of a flexible wing are limits of a design of its members or plies; their derivatives are those of the whole structure under the exact forces, also where two motions become critical at one speed.

**NOT VERIFIED** (`stale`): toporlogy.optimization.flutter is not the code of the confirmed run; toporlogy.fem.aeroelastic is not the code of the confirmed run; toporlogy.fem.flexible_wing is not the code of the confirmed run

- **Denklem:** y^H Z(i w, U) x = 0, dU = Re k y^H (dK - w^2 dM) x (`docs/foundations/prereg/FD_E07_wings_as_a_design.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The air follows a thin surface at small angles and leaves it at the rear edge only; the wake stays flat and moves with the stream. (`air_follows_the_surface`) The stream is slow enough that no shock wave stands on the wing. (`no_shock_waves`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.optimization.flutter`, `toporlogy.fem.aeroelastic`, `toporlogy.fem.flexible_wing`
- **Gösterildiği yer:** wings of members or of laminates without thickness effects, below the speed of sound's effects
- **Göstermediği:** No measured flutter speed was compared. The plies have continuous thicknesses. A design is a local optimum, and none of this is a clearance for flight.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_wings_as_a_design.py::test_wd1_the_airfoil_on_two_springs` | analytic | derivatives of the flutter speed of an airfoil on two springs against its determinant solved with 30 digits, relative | 2.5e-11 | `docs/foundations/prereg/FD_E07_wings_as_a_design.md` |
| `test_wings_as_a_design.py::test_wd7_with_the_doublets_of_another_program` | external_solver | flutter speed of the designed wing with the doublets of PanelAero, percent | 0.26 | `docs/foundations/prereg/FD_E07_wings_as_a_design.md` |
| `test_wings_as_a_design.py::test_wd3_a_spar` | gradient | derivatives of the aggregated speed ratio by the sizes of a box spar in a lattice of doublets against differences | 3.2e-11 | `docs/foundations/prereg/FD_E07_wings_as_a_design.md` |
| `test_wings_as_a_design.py::test_wd2_the_whole_of_golands_wing` | internal_oracle | one flutter speed of the whole structure from 2, 4 and 8 modes, relative | 2.7e-13 | `docs/foundations/prereg/FD_E07_wings_as_a_design.md` |

## sound_as_a_limit

The sound that gets through a panel or leaves it is a limit or the aim of a design of its thicknesses, with derivatives from one adjoint solution of the coupled equations; the panel that was found keeps its loss when it is calculated again with its real faces.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** [(1 + i eta) K - w^2 M - w^2 A Q^-1 A^T] u = f, W = a^H H a, dW = -2 Re l^T dS u (`docs/foundations/prereg/FD_A06_sound_of_a_design.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) The pressure of a sound is small beside the pressure at rest, and what moves in it moves little beside a wave length. (`sound_is_small`) The fluid rests before the sound comes, and friction and heat conduction take nothing from it but the loss factor that is given. (`fluid_at_rest`)
- **Kod:** `toporlogy.optimization.sound`, `toporlogy.optimization.sizing`, `toporlogy.fem.mesh.vibroacoustics`
- **Gösterildiği yer:** strips between two pieces of a plane fluid, sound at a right angle
- **Göstermediği:** The value of a band belongs to its list of frequencies and is no proof of a maximum between them. The loss factor is an input. No measured transmission loss was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_sound_of_a_design.py::test_sp1_a_wall_that_slides` | analytic | transmission loss of a wall that slides in a tube, five frequencies, against the mass law, relative | 2.6e-6 | `docs/foundations/prereg/FD_A06_sound_of_a_design.md` |
| `test_sound_of_a_design.py::test_sp7_in_another_program` (1 durum) | external_solver | transmission loss of the designed panel with its real faces in NGSolve, decibels | 0.13 | `docs/foundations/prereg/FD_A06_sound_of_a_design.md` |
| `test_sound_of_a_design.py::test_sp3_derivatives` | gradient | derivatives of band loss, power, level at a place and motion of the face against differences | 4.3e-9 | `docs/foundations/prereg/FD_A06_sound_of_a_design.md` |
| `test_sound_of_a_design.py::test_sp2_the_condensed_fluid` | internal_oracle | powers, pressures and velocities of the condensed fluid against the whole system | 2.0e-11 | `docs/foundations/prereg/FD_A06_sound_of_a_design.md` |

## heat_as_a_limit

Buckling because of heat, starts and stops, and the stress while a part warms up are limits of a design, with derivatives that follow the values.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** (K + b K_g(s)) v = 0, s = D (e(u) - a dT); s_a = |s_j - s_i|/2; K u(t) = F + F_th(T(t)) (`docs/foundations/prereg/FD_H06_heat_as_a_limit.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The loads grow so slowly that inertia does not matter. (`quasi_static`) Conductivity, heat transfer and expansion do not depend on the temperature. (`constant_heat_properties`) The load that is looked for grows as a whole, by one factor. (`one_load_factor`) Damages add up, and the order of the loads does not count (Miner's rule). (`miner`)
- **Kod:** `toporlogy.fem.thermoelastic`, `toporlogy.fem.thermomechanical`, `toporlogy.optimization.fatigue`, `toporlogy.optimization.buckling`
- **Gösterildiği yer:** designs on regular grids with temperatures that follow the design
- **Göstermediği:** Properties do not change with the temperature. The S-N line of a hot part is an input, and no measured life of a part that is heated and cooled was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_heat_as_a_limit.py::test_tr1_a_held_bar` | analytic | a heated bar of twelve moduli between walls: displacements and their derivatives | 5.9e-14 | `docs/foundations/prereg/FD_H06_heat_as_a_limit.md` |
| `test_heat_as_a_limit.py::test_tr2_a_heated_column` | analytic | critical temperature of a clamped column against Euler with shear, per cent | 0.34 | `docs/foundations/prereg/FD_H06_heat_as_a_limit.md` |
| `test_heat_as_a_limit.py::test_tr3_derivatives` | gradient | derivatives of buckling, fatigue, stress, displacement and temperature, steady, in time and with even heat, against differences | 1.7e-10 | `docs/foundations/prereg/FD_H06_heat_as_a_limit.md` |
| `test_heat_as_a_limit.py::test_tr2_a_heated_frame_with_a_load` | internal_oracle | two buckling factors of a heated and loaded frame against T6 cells, both in the limit, per cent | 0.14 | `docs/foundations/prereg/FD_H06_heat_as_a_limit.md` |

## heat_radiation

Grey diffuse radiation between the faces of a mesh, past what stands between them, and to surroundings goes into the heat equation without loss; the view factors obey reciprocity and the rows of a closed room add up to one.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** J = e s T^4 + (1 - e)(F J + F_out s T_out^4), q = J - H; A F = (A F)^T, F 1 = 1 (`docs/foundations/prereg/FD_H03_radiation.md`)
- **Kaynak:** J. R. Howell, R. Siegel, M. P. Menguc (2010), not read: from memory
- **Kabuller:** Faces send and reflect heat evenly in all directions, and their emissivity is one number. (`grey_diffuse_faces`) What is between faces that see each other lets the heat through and sends none. (`clear_between_faces`) Heat passes a joint with one conductance everywhere, whatever the pressure. (`joint_conducts_evenly`)
- **Kod:** `toporlogy.fem.mesh.radiation`, `toporlogy.fem.mesh.heat_model`
- **Gösterildiği yer:** plane parts and solids, faces that see each other as flat facets
- **Göstermediği:** No experiment. An emissivity from a table is often 10 to 50 % off for a real surface; no mirrors, no colours, no gas that takes part, no bodies of revolution whose faces see each other.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_radiation.py::test_rd1_view_factors_in_the_plane` | analytic | view factor of two strips past a third one against the directions that arrive | 1.6e-5 | `docs/foundations/prereg/FD_H03_radiation.md` |
| `test_radiation.py::test_rd6_tubes_and_the_view_past_the_inner_one` | analytic | heat between two tubes with conduction in both walls, 48 facets around | 3e-6 | `docs/foundations/prereg/FD_H03_radiation.md` |
| `test_radiation.py::test_rd10_nothing_is_lost` | analytic | heat lost by a closed box in 4000 steps, over the heat of the block in it | 4.6e-15 | `docs/foundations/prereg/FD_H03_radiation.md` |
| `test_radiation.py::test_rd14_calculix` | external_solver | temperatures of two plates with open sides against the cavity radiation of CalculiX, per cent of the drop | 0.12 | `docs/foundations/prereg/FD_H03_radiation.md` |
| `test_radiation.py::test_rd12_same_as_the_grid_and_scikit_fem` | external_solver | irregular triangles that radiate to two surroundings against scikit-fem, kelvin | 8.5e-13 | `docs/foundations/prereg/FD_H03_radiation.md` |

## work_and_heat

A part and its heat are solved in one step: plastic and viscous work heats, heat strains, and what is pulled gets colder. The energy closes to rounding for steps of any size, and in turns and together give one answer.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** rho c T' = div(k grad T) + w - T alpha : sigma'; work + heat = change of (psi + rest + T alpha : sigma + int rho c dT) (`docs/foundations/prereg/FD_H04_self_heating.md`)
- **Kaynak:** G. I. Taylor, H. Quinney (1934), not read: not read
- **Kabuller:** A fixed part of the plastic work becomes heat. (`fixed_share_of_the_work`) Strains are small against one, so their elastic, plastic, thermal and creep parts add up. (`small_strains`) Poisson's ratio does not depend on the temperature. (`constant_poisson`)
- **Kod:** `toporlogy.fem.mesh.self_heating`, `toporlogy.solvers.fixed_point`, `toporlogy.fem.mesh.history`
- **Gösterildiği yer:** small strains, stiffness and yield stress that do not depend on the temperature
- **Göstermediği:** The share of the plastic work that becomes heat is an input, 0.4 to 1 by the literature; no measured rise of temperature was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_self_heating.py::test_tm1_pulled_and_colder` | analytic | temperature of a cube that is pulled without exchange of heat, kelvin | 6e-14 | `docs/foundations/prereg/FD_H04_self_heating.md` |
| `test_self_heating.py::test_tm10_strip_that_yields_and_cools` | analytic | rise of the temperature of a yielding strip between cold ends, 100 steps, per cent | 0.16 | `docs/foundations/prereg/FD_H04_self_heating.md` |
| `test_self_heating.py::test_tm14_layer_with_shorter_steps` | analytic | layer under sudden pressure against the series of the coupled problem, 320 steps, per cent | 0.47 | `docs/foundations/prereg/FD_H04_self_heating.md` |
| `test_self_heating.py::test_tm15_orders_with_and_without_conduction` (1 durum) | mms | order of the displacement of Q9 cells in a made-up solution | 2.97 | `docs/foundations/prereg/FD_H04_self_heating.md` |
| `test_self_heating.py::test_tm7_both_ways_agree` | internal_oracle | a plate with a hole that yields and is cooled: temperatures in turns and together | 9e-13 | `docs/foundations/prereg/FD_H04_self_heating.md` |

## airfoil_on_two_springs

Divergence, flutter and the answer to a gust of an airfoil on two springs follow from the linear theory of a moving plate; how many motions grow is counted, and the edge of flutter does not depend on the sum of decays that stands for the lag of the lift.

**NOT VERIFIED** (`stale`): toporlogy.fem.aeroelastic is not the code of the confirmed run

- **Denklem:** Z(p) = p^2 M + p C + K - rho U^2 A(p b/U) / 2; |det(Z Z_N^-1) - 1| < 1 on the imaginary axis (`docs/foundations/prereg/FD_E01_section.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The air follows a thin surface at small angles and leaves it at the rear edge only; the wake stays flat and moves with the stream. (`air_follows_the_surface`) The stream is slow enough that no shock wave stands on the wing. (`no_shock_waves`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.fem.aeroelastic`, `toporlogy.core.unsteady_airfoil`
- **Gösterildiği yer:** a thin airfoil in a stream that cannot be compressed, small motions
- **Göstermediği:** No wind-tunnel test was compared. A hump that rises and falls between two of the speeds looked at is not seen; the report names them.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_aeroelastic_section.py::test_se2_steady_flow_no_air_and_no_speed` | analytic | all eigenvalues in steady flow against the written determinant | 7e-16 | `docs/foundations/prereg/FD_E01_section.md` |
| `test_aeroelastic_section.py::test_se11_lift_after_a_sudden_change` | analytic | lift of an airfoil that is held, in a gust with a sharp edge, against Kussner | 1.4e-4 | `docs/foundations/prereg/FD_E01_section.md` |
| `test_aeroelastic_section.py::test_se6_flutter_against_the_plate` | internal_oracle | flutter speed of three sections against the integral equation of the vorticity on the plate, worst | 4.3e-7 | `docs/foundations/prereg/FD_E01_section.md` |
| `test_aeroelastic_section.py::test_se8_the_number_that_grows` | internal_oracle | growing motions of 40 sections at three speeds against the turn of the exact determinant, wrong counts | none wrong | `docs/foundations/prereg/FD_E01_section.md` |

## lift_of_wings

The lift of thin wings with sweep and taper, steady and swinging, below the speed of sound comes out as with the lattices of another team, and as in the closed forms where there are any.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** w/U = sum D_ij dcp_j; K = exp(-i w x0/U) / r^2 (int (1 + u^2)^-3/2 exp(-i k1 u) du + ...) (`docs/foundations/prereg/FD_E03_wings.md`)
- **Kaynak:** E. Albano, W. P. Rodden (1969), not read: from memory
- **Kabuller:** The air follows a thin surface at small angles and leaves it at the rear edge only; the wake stays flat and moves with the stream. (`air_follows_the_surface`) The stream is slow enough that no shock wave stands on the wing. (`no_shock_waves`)
- **Kod:** `toporlogy.fem.lifting_surface`
- **Gösterildiği yer:** surfaces in one plane, 0 <= M < 1, about 12 panels to a wave of the wake
- **Göstermediği:** No measured lift was compared. Nothing out of the plane, no body, no thickness, no drag of friction. Rectangles have 3 to 4 % less induced drag than Prandtl's line says.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_lifting_surface.py::test_ws5_the_same_lattice_by_another_program` | external_solver | forces of a swept tapered wing on three motions, k to 1.5, M = 0 and 0.7, against PanelAero, worst, per cent | 0.54 | `docs/foundations/prereg/FD_E03_wings.md` |
| `test_lifting_surface.py::test_ws1_an_ellipse` | analytic | induced drag of ellipses over the least one | 1.0005 | `docs/foundations/prereg/FD_E03_wings.md` |
| `test_lifting_surface.py::test_ws7_an_endless_wing_that_swings` | analytic | an endless wing against Theodorsen, k = 0.1, 0.4 and 1, worst, per cent | 1.7 | `docs/foundations/prereg/FD_E03_wings.md` |

## wings_that_give_way

Divergence and flutter of wings that bend and twist are solved with structure and air on their own meshes, without loss of work between them, and agree with exact solutions along the span and with another team's air.

**NOT VERIFIED** (`stale`): toporlogy.fem.flexible_wing is not the code of the confirmed run; toporlogy.fem.aeroelastic is not the code of the confirmed run

- **Denklem:** K u = q L^T G R u; A(ik) = Phi^T L^T S D(k)^-1 (R + ik H) Phi (`docs/foundations/prereg/FD_E03_wings.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The air follows a thin surface at small angles and leaves it at the rear edge only; the wake stays flat and moves with the stream. (`air_follows_the_surface`) The stream is slow enough that no shock wave stands on the wing. (`no_shock_waves`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The natural modes of the wing without load carry its motion in the stream. (`modes_without_load`)
- **Kod:** `toporlogy.fem.flexible_wing`, `toporlogy.fem.aeroelastic`, `toporlogy.fem.interface_map`
- **Gösterildiği yer:** slender or plate-like wings in one plane, some lowest modes
- **Göstermediği:** The one experiment looked at, AGARD 445.6 at M = 0.499, flutters 6.1 % earlier and with a 16 % lower frequency; its speed and profile were taken from memory. No transonic flow.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_lifting_surface.py::test_we2_a_wing_that_only_twists` | analytic | dynamic pressure of divergence of a straight wing in strips | 2.6e-4 | `docs/foundations/prereg/FD_E03_wings.md` |
| `test_lifting_surface.py::test_wf1_golands_wing_in_strips` | analytic | flutter speed of Goland's wing against the exact equations along the span, per cent | 0.10 | `docs/foundations/prereg/FD_E03_wings.md` |
| `test_lifting_surface.py::test_wf3_golands_wing_with_the_doublets_of_another_program` | external_solver | flutter speed of the same wing with the matrices of PanelAero, per cent | 0.06 | `docs/foundations/prereg/FD_E03_wings.md` |

## pressed_laminate

The compressive strength of an IM7/8552 laminate with holes of 3 to 13 mm follows from the stiffness, the strengths and the fracture energies of its plies to within 10 % of the mean of the tests, with no number adjusted.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** the law of notched_laminate with kink bands of the fibres; height of the band X_c t / (2 S_L) (`docs/foundations/prereg/FD_L03_compression.md`)
- **Kaynak:** X. Xu, A. Paul, X. Sun, M. R. Wisnom (2020), parts read: Tables 1 and 2; P. P. Camanho, P. Maimí, C. G. Dávila (2007), parts read: Tables 1, 2, 3 and 5
- **Kabuller:** A strip that is pressed together stays flat, and so do its plies. (`strip_stays_flat`) Plies stay together, and are thin. (`plies_stay_together`) The crack of the laminate runs along a row of cells. (`crack_along_the_cells`) The height of the damaged band is a property of the plies, not of the mesh. (`height_of_the_band`)
- **Kod:** `toporlogy.core.ply_damage:LaminateDamage`, `toporlogy.fem.mesh.laminate_damage:NotchedLaminate`
- **Gösterildiği yer:** one laminate of plies of 0.125 mm, holes of 3.2 to 12.7 mm in strips of 5 diameters
- **Göstermediği:** The errors grow with the hole: 25.4 mm misses the registered limit of 10 % with +13.9 %, for the plies spend twice the energy that slit tests give for the laminate; with that energy large holes agree and the one of 6.4 mm is 11.2 % too weak. Without a hole the strength is 12.5 % too low. Buckling and delamination are not there.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_ply_damage_compression.py::test_hc6_four_holes` (3 durum) | experimental | strength with holes of 3.2, 6.4 and 12.7 mm, blind, largest difference to the mean of the tests in per cent (slow test) | +9.8 | `docs/foundations/prereg/FD_L03_compression.md` |
| `test_ply_damage_compression.py::test_hc2_a_bar_that_kinks` | analytic | energy of a kink band over its fracture energy, three meshes, worst | 1.0021 | `docs/foundations/prereg/FD_L03_compression.md` |
| `test_ply_damage_compression.py::test_hc9_strips_between_grips` | mms | strength with cells of 0.4 and 0.2 mm at the hole, per cent apart | 0.04 | `docs/foundations/prereg/FD_L03_compression.md` |

## layers_that_come_loose

Plies that crack and layers that come loose from them are solved in one calculation: the cracks come where and when the shear lag says, and a face comes loose at the force of the energy balance.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** div N_k + tau(u_{k+1} - u_k) - tau(u_k - u_{k-1}) = 0; P = sqrt(2 G A1 (A1 + A2) / A2) (`docs/foundations/prereg/FD_L03_layers.md`)
- **Kaynak:** A. Turon, P. P. Camanho, J. Costa, C. G. Davila (2006), abstract only: idea of a law for mixed modes
- **Kabuller:** The layers of a laminate stay flat and in contact, each moves as one through its thickness, and only shear acts between them. (`layers_that_only_slide`) The interface pulls with a force that grows and falls along two straight lines. (`bilinear_law`) The crack of the laminate runs along a row of cells. (`crack_along_the_cells`)
- **Kod:** `toporlogy.fem.mesh.laminate_layers`, `toporlogy.core.ply_damage:LaminateDamage`, `toporlogy.core.cohesive:CohesiveLaw`
- **Gösterildiği yer:** layers of 0.125 to 2 mm of IM7/8552 that are pulled in their plane
- **Göstermediği:** No laminate that delaminates was compared with a measurement. Faces do not open or peel, layers do not bend. With two equally thick layers the loss of stiffness is up to 14 % off. The strength of a strip with a hole whose layers come loose changes by 3.4 % with the size of the cells, without a trend.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_laminate_layers.py::test_ld4_a_crack_and_the_face_beside_it` (2 durum) | analytic | force at which the face of a cracked layer comes loose, thin and thick layer, worst, per cent | 0.22 | `docs/foundations/prereg/FD_L03_layers.md` |
| `test_laminate_layers.py::test_ld5_cracks_one_after_another` | internal_oracle | ten cracks in the same cells and order; their loads, worst, per cent | 0.4 | `docs/foundations/prereg/FD_L03_layers.md` |
| `test_laminate_layers.py::test_ld3_stiffness_between_cracks` (2 durum) | internal_oracle | loss of stiffness between cracks against plane elements of the section, two laminates, worst, per cent | 5.1 | `docs/foundations/prereg/FD_L03_layers.md` |

## sandwich_in_bending

Sandwich beams in three- and four-point bending have the stiffness of solid elements, also with a core that yields as its measured curve says, and each way of failing begins at the load of its formula.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** w = P int(M m)dx/(D b) + int(g v)dx, B g'' - S g = -V/b; shear strain of the core from its curve at V/(b d) (`docs/foundations/prereg/FD_L04_sandwich_beam.md`)
- **Kaynak:** R. P. Ley, W. Lin, U. Mbanefo (1999), no record; R. T. Sullins, G. W. Smith, E. E. Spier (1969), parts read
- **Kabuller:** Each way in which a sandwich fails begins as if the others were not there, and the core under a load feels the mean pressure of the pad. (`ways_of_failing_alone`)
- **Kod:** `toporlogy.core.sandwich_beam`, `toporlogy.core.sandwich`
- **Gösterildiği yer:** equal faces, foam-like cores, spans of 9 to 18 heights
- **Göstermediği:** Any strength of a real sandwich: no measured beam was compared. A core of a few cells over its height is stiffer than its effective material, 8.5 % for a short beam. Local collapse under a roller and debonding are not there.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_sandwich_beam.py::test_sb1_stiffness` (1 durum) | internal_oracle | stiffness against plane elements of faces and core, six beams, worst, per cent | 3.9 | `docs/foundations/prereg/FD_L04_sandwich_beam.md` |
| `test_sandwich_beam.py::test_sb4_a_core_that_yields` | internal_oracle | deflection with a core that yields, against plane elements, worst of ten loads, per cent | 4.8 | `docs/foundations/prereg/FD_L04_sandwich_beam.md` |
| `test_sandwich_beam.py::test_sb6_ways_of_failing` | analytic | load of wrinkling against a face on a half space, per cent | 0.29 | `docs/foundations/prereg/FD_L04_sandwich_beam.md` |

## plies_that_wear

The equations of a laminate whose plies lose strength and stiffness under repeated loads and shed stress to each other are solved to the second order, and no step gives energy back.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** 1 = sum((amplitude/A(N, mean))^2); rho = 1 - (1 - e)(n/N)^k; m = 1 - (1 - m_f) x^q; r^T dS r/2 = sum(t sigma^T dS_ply sigma)/2 >= 0 (`docs/foundations/prereg/FD_L05_ply_fatigue.md`)
- **Kaynak:** Z. Hashin, A. Rotem (1973), not read; L. J. Broutman, S. Sahu (1972), not read
- **Kabuller:** Under repeated loads the fibres and the matrix of a ply wear each by its own stresses, and the matrix by those across and along the fibres together. (`fibres_and_matrix_wear_alone`) The strength that is left falls with a power of the used cycles, and what counts of the past is that strength alone. (`strength_left_law`)
- **Kod:** `toporlogy.core.ply_fatigue`
- **Gösterildiği yer:** invented plies in plane stress, membrane loads and bending
- **Göstermediği:** Any life of a real laminate: no measured coupon stands behind it, and every result says so. Delamination, temperature, moisture and stresses from curing are not there.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_ply_fatigue.py::test_pf3_two_levels` (1 durum) | analytic | sum of the used lives under a high load and then a low one, k = 1; more than one | 1.10 | `docs/foundations/prereg/FD_L05_ply_fatigue.md` |
| `test_ply_fatigue.py::test_pf4_a_cross_ply_as_one_equation` | internal_oracle | cycles until the matrix of a cross-ply fails, against SciPy on one equation | 1.2e-5 | `docs/foundations/prereg/FD_L05_ply_fatigue.md` |
| `test_ply_fatigue.py::test_pf7_a_plate_that_has_softened` | analytic | first frequency of a plate after half of the life of its matrix, over the new one | 0.943 | `docs/foundations/prereg/FD_L05_ply_fatigue.md` |

## parts_in_motion

Elastic parts that fall, bounce and hit each other or a floor: no impact adds energy, whatever the step, and the force, the duration and the momentum of an impact come out of the waves in the part.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** M dv + (C v + K u) dt = f dt + N^T dP, g = g0 + N u >= 0, dP >= 0, dP = 0 where g > 0, N v+ = -e N v- where a gap closes (`docs/foundations/prereg/FD_D04_motion.md`)
- **Kaynak:** J. J. Moreau (1988), not read; M. Jean (1999), not read
- **Kabuller:** While it moves the part turns so little that forces and stiffness do not change their directions. (`small_displacements_in_motion`) A node that meets another face keeps the given share of its speed (Newton's law of impact). (`impact_law_of_the_nodes`) Faces that do not touch at the start do not touch later, and what is tied stays together. (`no_new_contact`)
- **Kod:** `toporlogy.fem.mesh.motion`, `toporlogy.execution.part_motion`
- **Gösterildiği yer:** plane parts and bars; faces that meet where they were drawn, without friction
- **Göstermediği:** Newton's law of impact with a number that was measured: no drop of a real part was compared. Friction in a motion, yielding, large turns.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_motion.py::test_mo8_a_short_bar_hits_a_long_one` | analytic | momentum that a bar keeps when it hits one of twice its length; St Venant: none | 1.4e-3 | `docs/foundations/prereg/FD_D04_motion.md` |
| `test_motion.py::test_mo15_a_shaken_cantilever_as_in_calculix` | external_solver | displacements of every node in 100 steps without contact, against CalculiX | 1.4e-7 | `docs/foundations/prereg/FD_D04_motion.md` |
| `test_motion.py::test_mo9_against_the_same_matrices_from_event_to_event` | internal_oracle | bar that lands under its weight, against its modes from event to event | 2.5e-4 | `docs/foundations/prereg/FD_D04_motion.md` |
| `test_motion.py::test_mo4_impacts_that_take_nothing_take_nothing` | analytic | change of the energy after 500 impacts with restitution 1 | 5.9e-13 | `docs/foundations/prereg/FD_D04_motion.md` |

## modes_of_a_test

Frequencies, dampings and shapes of a vibration test, each with the error bar that its scatter gives, and the number of a calculation that would agree with them.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** H(s) = sum(A/(s - p) + A*/(s - p*)) + L/s^2 + U, seen through the autocorrelation of the window; min over p of sum |H - H_measured|^2/variance (`docs/foundations/prereg/FD_D06_modal_test.md`)
- **Kaynak:** J. S. Bendat, A. G. Piersol (2010), not read; P. D. Welch (1967), not read; G. H. Golub, V. Pereyra (1973), not read; G. Schwarz (1978), not read
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) Damping does not couple the modes: every point of a mode moves in phase with the others or against them. (`uncoupled_damping`)
- **Kod:** `toporlogy.solvers.modal_test`, `toporlogy.execution.part_modal_test`
- **Gösterildiği yer:** records of blows or of steady noise, or responses, with up to seven sensors and seven places of the force
- **Göstermediği:** Data of a real part: everything was made by a program. Noise that is the same in every segment, sensors that load the part and motion that is not linear are not in the error bars.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_modal_test.py::test_mt4_modes_from_responses` (1 durum) | analytic | root mean square of error over error bar of the damping of five modes, noise 1 % | 1.02 | `docs/foundations/prereg/FD_D06_modal_test.md` |
| `test_modal_test.py::test_mt12_against_another_code` | external_solver | damping ratios against sdypy-EMA, relative | 1.1e-4 | `docs/foundations/prereg/FD_D06_modal_test.md` |
| `test_modal_test.py::test_mt5_a_window_is_part_of_the_sum` | analytic | damping of modes with two to five lines in their width under a Hann window, per cent | 0.88 | `docs/foundations/prereg/FD_D06_modal_test.md` |
| `test_modal_test.py::test_mt9_from_a_file` | internal_oracle | stiffness of a plate that was sought from its synthetic test, 66 GPa | 66.006 | `docs/foundations/prereg/FD_D06_modal_test.md` |

## breaking_parts

The largest load of a brittle part and the way it breaks follow from its strength and the energy that a crack takes, whatever the width of the crack in the mesh.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** min over d of integral(g(d) lam^2 <s1>^2/(2E)) + (G/pi) integral((2d - d^2)/l + l |grad d|^2), with lam such that the crack has the energy of the step (`docs/foundations/prereg/FD_F07_breaking.md`)
- **Kaynak:** J.-Y. Wu (2017), not read
- **Kabuller:** A crack that opens carries less and less, along a straight line, until it has taken its energy. (`straight_softening`) The strength is the same everywhere in the part. (`one_strength`) Material that was cracked is soft under pressure, too. (`cracked_stays_soft`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`)
- **Kod:** `toporlogy.fem.mesh.breaking`, `toporlogy.execution.part_breaking`, `toporlogy.core.phase_field`
- **Gösterildiği yer:** one brittle material in the plane or in space, cells of half the width of the crack or less, loads that grow together or supports that are moved
- **Göstermediği:** How a real part breaks: no test was compared. Strength and energy scatter, and large parts are weaker. Metals that tear, cracks that close and several materials are not in it.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_breaking.py::test_br4_a_long_crack` | analytic | largest load of a plate with an edge crack of 300 mm over that of K = sqrt(E G) | 0.997 | `docs/foundations/prereg/FD_F07_breaking.md` |
| `test_breaking.py::test_br1_br2_a_bar` (2 durum) | analytic | largest force of a bar over strength times its smallest section | 1.0086 | `docs/foundations/prereg/FD_F07_breaking.md` |
| `test_breaking.py::test_br5_against_a_crack_band` | internal_oracle | largest force of a notched strip against a crack band on even cells, per cent | +2.4 | `docs/foundations/prereg/FD_F07_breaking.md` |

## vibration_of_parts

Modes and frequency responses of parts and frames with ties, points, masses and loads that act all the time, the largest amplitude of a band between two bounds.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.stability is not the code of the confirmed run

- **Denklem:** u = T z; det(T^T (K + K_s - w^2 M) T) = 0; H = C^T T [T^T ((1 + i eta) K + K_s - w^2 M) T]^-1 T^T B (`docs/foundations/prereg/FD_D01_common_dynamics.md`)
- **Kaynak:** R. R. Craig, A. J. Kurdila (2006), not read
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) All modes below a limit are known, and were counted. (`modes_counted`) Every mode has the same damping ratio or loss factor. (`one_damping_for_all_modes`)
- **Kod:** `toporlogy.fem.modal_analysis:structural_model`, `toporlogy.fem.frequency_response:FrequencyResponse`, `toporlogy.fem.mesh.stability:vibrating`, `toporlogy.fem.mesh.swing:worst_instant`, `toporlogy.execution.vibration:shake`
- **Gösterildiği yer:** linear vibrations about a state at rest; small and large parts, modes counted up to 60 000 unknowns
- **Göstermediği:** Damping is an input. No measured response was compared. The stresses are those at the natural frequencies, at the ends of the band and where a watched place moves most, not at every frequency.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_common_dynamics.py::test_vr6_calculix` | external_solver | largest relative difference of six natural frequencies from C3D10 cells of CalculiX | 7e-5 | `docs/foundations/prereg/FD_D01_common_dynamics.md` |
| `test_common_dynamics.py::test_vr9_a_plate_of_thin_cells` | analytic | largest difference of five frequencies of a thin plate from the theory, per cent | 0.77 | `docs/foundations/prereg/FD_D01_common_dynamics.md` |
| `test_common_dynamics.py::test_vr2_a_beam_under_tension` | analytic | buckling load of a beam from the load at which its lowest frequency vanishes, relative | 2e-6 | `docs/foundations/prereg/FD_D01_common_dynamics.md` |
| `test_common_dynamics.py::test_vr5_two_forces_two_places` | internal_oracle | six modes and a static answer against direct solutions, per cent of the largest response | 0.98 | `docs/foundations/prereg/FD_D01_common_dynamics.md` |

## effective_cells

Stiffness, thermal expansion and conductivity of a periodic cell of several materials are those of the discrete cell, by finite elements on a mesh and by iteration in Fourier space.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** C* = <eps(u_i) : C : eps(u_j)>, C* alpha* = <sigma_i : alpha>, k* = <grad T_i . k grad T_j> (`docs/foundations/prereg/FD_M08_effective_cells.md`)
- **Kaynak:** Z. Hashin, S. Shtrikman (1963), not read
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The statement is about the cell with its mesh. (`discrete_cell`)
- **Kod:** `toporlogy.fem.rve`, `toporlogy.fem.homogenization_fft`, `toporlogy.fem.mesh.homogenization`
- **Gösterildiği yer:** phases with contrasts up to 200, in the plane (plane stress) and in space
- **Göstermediği:** Strength and yielding of a cell. How large a cell of a real material must be; small cells scatter less than they should. No measured composite was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_rve.py::test_rv2_layers` (2 durum) | analytic | expansion of a laminate of three phases against the closed form, relative | 1.0e-13 | `docs/foundations/prereg/FD_M08_effective_cells.md` |
| `test_rve.py::test_rv6_levin` (2 durum) | analytic | expansion of two phases at random against Levin's relation, relative | 6.5e-14 | `docs/foundations/prereg/FD_M08_effective_cells.md` |
| `test_rve.py::test_rv8_a_checkerboard` | analytic | conductivity of a checkerboard, 2 in theory | 2.000006 | `docs/foundations/prereg/FD_M08_effective_cells.md` |
| `test_rve.py::test_rv3_rv4_two_solvers` (2 durum) | internal_oracle | stiffness in Fourier space against the mesh, relative | 5e-14 | `docs/foundations/prereg/FD_M08_effective_cells.md` |

## numbers_that_scatter

Scatter that is stated for the numbers of a file, or read from a table of specimens, is carried through the part correctly, and the share of draws that miss a limit comes with its interval.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** x = mean + L z sqrt(nu/chi2), S (1 + 1/n), nu = n - d for a table; P(miss) by Clopper-Pearson (`docs/foundations/prereg/FD_V06_scatter.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The points of a test scatter independently of each other. (`independent_scatter`) Stress and strain are the same everywhere in a specimen. (`even_specimens`)
- **Kod:** `toporlogy.execution.part_scatter:study_scatter`, `toporlogy.configuration.scatter_section:Specimens`, `toporlogy.optimization.uq:ParameterSpace`
- **Gösterildiği yer:** independent draws; normal, lognormal and uniform numbers and tables of specimens
- **Göstermediği:** The distributions are statements of the file, and none was measured. Rare events need many draws; one in a thousand needs 3688 without a miss.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_part_scatter.py::test_up2_up3_correlated_logarithms` | analytic | deviation of the logarithm of a stress from two correlated numbers, 0.1198 in theory | 0.1238 | `docs/foundations/prereg/FD_V06_scatter.md` |
| `test_part_scatter.py::test_up5_the_next_specimen` (2 durum) | analytic | next specimen above the 95 % quantile from a table of five, per cent | 5.2 | `docs/foundations/prereg/FD_V06_scatter.md` |
| `test_part_scatter.py::test_up7_from_tests_to_a_part` | internal_oracle | laboratories of 40 whose interval holds the force of a part that was not tested | 39 | `docs/foundations/prereg/FD_V06_scatter.md` |

## order_and_budget

Three meshes or more whose cells are divided show the order of convergence of a number, and the interval of the grid convergence index holds the true value; where they show no order the error stays unknown.

**NOT VERIFIED** (`stale`): toporlogy.core.error_budget is not the code of the confirmed run

- **Denklem:** (f3 - f2)/(f2 - f1) = r21^p (r32^p - 1)/(r21^p - 1); u = 1.25 |f2 - f1|/(r21^p - 1) (`docs/foundations/prereg/FD_V05_error_budget.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`)
- **Kod:** `toporlogy.core.error_budget:mesh_study`, `toporlogy.fem.mesh.nested:halved`, `toporlogy.execution.mesh_study:study_meshes`
- **Gösterildiği yer:** elastic parts in the plane; meshes divided from one coarse mesh
- **Göstermediği:** An estimate is no bound. Meshes of a generator for three sizes follow no order. Time steps of a history with plastic flow seldom do.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_error_budget.py::test_eb5_a_tube_with_a_known_answer` | analytic | share of 112 studies of a thick tube whose interval holds the true value | 0.991 | `docs/foundations/prereg/FD_V05_error_budget.md` |
| `test_error_budget.py::test_eb7_a_sharp_corner` | analytic | observed order beside an inner corner, 1.089 in theory | 1.091 | `docs/foundations/prereg/FD_V05_error_budget.md` |
| `test_error_budget.py::test_eb6_a_published_value` | published | NAFEMS LE1 on three meshes, half width of the interval, MPa | 0.041 | `docs/foundations/prereg/FD_V05_error_budget.md` |

## parts_that_touch

Parts whose meshes do not fit press on each other, part, stick and slide by the law of Coulomb, within the error of the mesh.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.touching is not the code of the confirmed run

- **Denklem:** g_i >= 0, p_i >= 0, g_i p_i = 0; |t_i| <= mu p_i, t_i against the slip of the step (weighted by the mortar) (`docs/foundations/prereg/FD_T03_contact.md`)
- **Kaynak:** P. Alart, A. Curnier (1991), not read; H. Hertz (1882), no record; K. L. Johnson (1985), no record
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) Friction has one coefficient, the same at rest and in motion, and does not wear. (`coulomb_friction`)
- **Kod:** `toporlogy.fem.mesh.touching:solve_touching`, `toporlogy.fem.mesh.model:ElasticModel`
- **Gösterildiği yer:** elastic parts, small strains and turns; the partners of the drawing, or found again where the faces slide far
- **Göstermediği:** Contact with yielding, in histories or vibrations is not there, nor are parts that turn far while they touch. The direction of a small slip, and the force of a tip that rests on one node, missed their registered limits. No measured contact was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_touching.py::test_tf3_hertz` (6 durum) | analytic | largest pressure under a sphere and a cylinder, difference from Hertz, per cent | 0.43 | `docs/foundations/prereg/FD_T03_contact.md` |
| `test_touching.py::test_tf6_calculix` (2 durum) | external_solver | displacements of two blocks with friction against CalculiX, per cent | 1.29 | `docs/foundations/prereg/FD_T03_contact.md` |
| `test_touching.py::test_tf7_a_press_fit` (1 durum) | analytic | pressure of a press fit against Lame | 1.8e-7 | `docs/foundations/prereg/FD_T03_contact.md` |
| `test_touching.py::test_tf4_partial_slip` | analytic | half width of the part that sticks, 0.632 of the contact in theory | 0.641 | `docs/foundations/prereg/FD_T03_contact.md` |
| `test_far_sliding.py::test_fs4_a_tip_on_a_wave` | analytic | height of a round tip after riding up to 9 over a wave, off the envelope, share of the amplitude | 7.5e-4 | `docs/foundations/prereg/FD_T03_far_sliding.md` |
| `test_far_sliding.py::test_fs1_as_if_drawn_there` (1 durum) | internal_oracle | a block pushed over seven cells against one that is drawn there, tetrahedra | 2.1e-8 | `docs/foundations/prereg/FD_T03_far_sliding.md` |

## bolts_keep_their_length

A bolt tightened by a force keeps its length, not its force, under all other loads, also when its plates part and when it yields.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** N = F0 + P k_b/(k_b + k_c) while the plates touch, N = P after that (`docs/foundations/prereg/FD_T04_connections.md`)
- **Kaynak:** NASA (2021), no record
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The force in a bolt is its torque over the nut factor and the diameter. (`torque_makes_the_force`)
- **Kod:** `toporlogy.fem.mesh.model:ElasticModel`, `toporlogy.fem.mesh.part_history:PartHistory`
- **Gösterildiği yer:** ideal shanks that are cut where they are tightened; the force is known
- **Göstermediği:** Threads, embedding and creep are not there, and the scatter of a torque is not in the result. No measured joint was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_connections.py::test_bj1_a_joint_that_opens` | analytic | tension of the bolt before and after its plates part, largest relative difference | 4.2e-7 | `docs/foundations/prereg/FD_T04_connections.md` |
| `test_connections.py::test_bj11_calculix` | external_solver | displacements of a rod tightened and then pulled, against CalculiX | 5.0e-8 | `docs/foundations/prereg/FD_T04_connections.md` |
| `test_connections.py::test_bj9_a_bolt_that_yields_loses_its_preload` | analytic | stress of a shank that was pulled beyond its yield stress and let back, MPa | 104.9 | `docs/foundations/prereg/FD_T04_connections.md` |

## parts_reduced_one_by_one

Parts are reduced one by one and joined; every natural frequency of the whole lies between two bounds that need the small matrices only.

**NOT VERIFIED** (`stale`): toporlogy.fem.component_modes is not the code of the confirmed run

- **Denklem:** nu_k <= lambda_k <= theta_k; nu_k of (K_V, M_V + theta_k l_c/(l_c - theta_k) R), R = C K_W^-1 C^T (`docs/foundations/prereg/FD_D02_component_modes.md`)
- **Kaynak:** R. R. Craig, M. C. C. Bampton (1968), not read; R. J. Guyan (1965), not read; K. Elssel, H. Voss (2006), abstract only
- **Kabuller:** The motion is so small, and the damping such, that the response is proportional to the load. (`linear_vibration`) All modes below a limit are known, and were counted. (`modes_counted`)
- **Kod:** `toporlogy.fem.component_modes:reduce_part`, `toporlogy.fem.component_modes:join_parts`, `toporlogy.fem.component_modes:synthesis`
- **Gösterildiği yer:** linear vibrations of parts that hold still when their boundary is held; frequencies below the cutoff
- **Göstermediği:** The bounds are about the discrete whole; the error of the meshes is another matter. For a response there is an estimate to first order and no bound. No measured assembly was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_component_modes.py::test_cb5_a_free_beam_of_two_halves` | analytic | largest difference of four frequencies of a free beam from the closed form, per cent | 0.093 | `docs/foundations/prereg/FD_D02_component_modes.md` |
| `test_component_modes.py::test_cb3_cb10_bounds` (12 durum) | internal_oracle | frequencies of the whole that lie between their bounds, of 144, all; largest excess of the values with eight modes for each part, per cent | 1.4 | `docs/foundations/prereg/FD_D02_component_modes.md` |
| `test_component_modes.py::test_cb4b_a_band_with_a_proof` | internal_oracle | response of the joined parts against the whole, share of the largest | 3.8e-4 | `docs/foundations/prereg/FD_D02_component_modes.md` |

## interface_transfer

Motions pass between two models by T and forces by its transpose, so that no work is lost, rigid motions arrive as they are and force and moment as they left, also across a gap.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** u_to = T u_from, f_from = T^T f_to; u(x) = u(y) + (d.t^a) du/ds^a - (d.n) (du/ds^a . n) t^a (`docs/foundations/prereg/FD_C07_interface_map.md`)
- **Kaynak:** A. Popp, B. I. Wohlmuth, M. W. Gee, W. A. Wall (2012), not read; B. I. Wohlmuth (2000), not read
- **Kabuller:** The stiffness is the same in all directions. (`isotropic_stiffness`)
- **Kod:** `toporlogy.fem.interface_map:InterfaceMap`, `toporlogy.fem.interface_map:interface_map`, `toporlogy.fem.mesh.mortar:arms_over`
- **Gösterildiği yer:** faces of cells with matching kinds of facets for the mean, any points for the nearest place; small turns
- **Göstermediği:** No physics of an interface is in it: contact, a fluid and sound bring their own equations. Across a gap the face carries the other side as by rigid arms.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_interface_map.py::test_im4_a_wave` (6 durum) | analytic | order of the error of a smooth motion on another mesh, quadratic facets (linear 1.95 to 2.00) | 2.97 | `docs/foundations/prereg/FD_C07_interface_map.md` |
| `test_interface_map.py::test_im1_im2_work_and_rigid_motions` (7 durum) | analytic | largest error of a rigid motion of size 1, with and without a gap, flat and curved faces | 4e-15 | `docs/foundations/prereg/FD_C07_interface_map.md` |
| `test_interface_map.py::test_im5_two_systems_make_one` | internal_oracle | two halves of a bar coupled by the map against one model with a tie, displacements | 3e-13 | `docs/foundations/prereg/FD_C07_interface_map.md` |

## walls_that_turn_far

Thin cells follow plates and shells through large turns, over their largest load and, with a law that yields, to the load that a crooked panel carries.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** E_ij = (g_i g_j - G_i G_j)/2 at chosen places + M alpha, integral(M^T S) dV = 0 in every cell; the law sees sqrt(I + 2 E) (`docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md`)
- **Kaynak:** K. Y. Sze, X. H. Liu, S. H. Lo (2004), parts read; E. N. Dvorkin, K.-J. Bathe (1984), abstract only; P. Betsch, E. Stein (1995), not read; J. C. Simo, M. S. Rifai (1990), not read; D. Magisano, L. Leonetti, G. Garcea (2017), not read
- **Kabuller:** The stiffness is the same in all directions. (`isotropic_stiffness`) Supports do not give way, and what is held is held all over its face. (`rigid_supports`) The part is free of stress before it is loaded. (`stress_free_start`)
- **Kod:** `toporlogy.fem.mesh.thin_history:ThinHistory`, `toporlogy.fem.mesh.solid_shell:ThinCells`, `toporlogy.fem.mesh.part_history:PartHistory`
- **Gösterildiği yer:** eight-node cells, one or more across a wall 10 to 300 times as wide as thick
- **Göstermediği:** No experiment was compared. The tables come from another shell element, and two solids agree with each other better than with them (2.5 %). A quarter of a part knows symmetric shapes only. One cell across a wall that yields in bending carries 15 % too much.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_shells_shapes_stresses.py::test_sh7_hinged_roofs` (2 durum) | published | largest load of a hinged roof 6.35 thick over the tabulated one | 0.9987 | `docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md` |
| `test_shells_shapes_stresses.py::test_sh8_a_roof_in_calculix` | external_solver | largest difference of the load along the path of the roof 12.7 thick from C3D20R cells of CalculiX, per cent of the largest load | 1.17 | `docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md` |
| `test_shells_shapes_stresses.py::test_sh4_a_cantilever` | analytic | largest difference from the elastica, deflections up to two thirds of the length, per cent | 0.14 | `docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md` |
| `test_shells_shapes_stresses.py::test_sh10_the_plastic_moment` (3 durum) | analytic | moment of a strip that has yielded all through, one cell across, over the theory | 1.1547 | `docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md` |

## stresses_before_the_loads

A part starts from the balanced stress field that is nearest to the given one, and the part of the given field that was taken away is told.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** free strain -D^-1 s0, equilibrium without loads: the projection of s0 on the fields in balance in the norm of the energy (`docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md`)
- **Kaynak:** J. Duchon (1977), not read
- **Kabuller:** The stiffness is the same in all directions. (`isotropic_stiffness`)
- **Kod:** `toporlogy.fem.mesh.part_history:PartHistory`, `toporlogy.fem.mesh.part_history:Settled`, `toporlogy.fem.mesh.measured:Measured`
- **Gösterildiği yer:** stresses with elastic strains below a tenth; histories with small and large displacements
- **Göstermediği:** A measurement of one component, or of a part of a section, says nothing of the others; they are taken as zero, and the balance takes away what does not fit. Linear calculations and buckling do not know these stresses. No measured field was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_shells_shapes_stresses.py::test_rs2_what_a_free_strip_keeps` | analytic | stress left in the middle of a free strip against the field less its mean and linear part, over the size of the field | 1.5e-8 | `docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md` |
| `test_shells_shapes_stresses.py::test_rs5_a_welded_panel_in_calculix` | external_solver | largest force of a panel with stresses along its welds, MPa of its section (CalculiX 222.9) | 224.3 | `docs/foundations/prereg/FD_T06b_shells_shapes_stresses.md` |

## large_models

The multigrid solver for general meshes gives the displacements and frequencies of the direct solvers, with a number of iterations that hardly grows with the size.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** conjugate gradients with smoothed aggregation on the rigid motions, quadratic cells over their linear ones (`docs/foundations/prereg/GA6_multigrid.md`)
- **Kaynak:** P. Vaněk, J. Mandel, M. Brezina (1996), abstract only; A. V. Knyazev (2001), not read
- **Kabuller:** The stiffness is symmetric and positive definite after the supports are taken out, the mass at least semidefinite. (`symmetric_positive`)
- **Kod:** `toporlogy.solvers.amg`, `toporlogy.fem.mesh.iterative`, `toporlogy.fem.mesh.assembly`, `toporlogy.fem.mesh.matrix_free`
- **Gösterildiği yer:** blocks, slender beams, plates, ties, bolts, cyclic sectors; up to 3 149 280 unknowns
- **Göstermediği:** Thin walls with one layer of cells and nearly incompressible material need several times as many iterations. Times were measured on one shared machine only.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_multigrid.py::test_mg2_same_as_direct` (7 durum) | external_solver | displacements against a direct solution (SuperLU), relative | 1e-11 | `docs/foundations/prereg/GA6_multigrid.md` |
| `test_multigrid.py::test_mg7_natural_frequencies` (2 durum) | external_solver | frequencies against Lanczos with a factorization (ARPACK), relative | 7.4e-10 | `docs/foundations/prereg/FD_S06_ladder.md` |
| `test_ladder.py::test_ld1_ld2_ld6_two_solvers` (2 durum) | external_solver | work of the load of a block with cubes 1000 times as stiff against a direct solution, relative | 3.6e-10 | `docs/foundations/prereg/FD_S06_ladder.md` |
| `test_multigrid.py::test_mg3_iterations_do_not_grow` (2 durum) | internal_oracle | iterations for a block of 980 100 unknowns; 17 for 209 088 | 18 | `docs/foundations/prereg/GA6_multigrid.md` |
| `test_matrix_free.py::test_mf1_products` (18 durum) | internal_oracle | products worked out cell by cell against the assembled matrix, relative | 8.0e-15 | `docs/foundations/prereg/FD_S03_matrix_free.md` |
| `test_matrix_free.py::test_mf3_the_level_is_the_condensed_matrix` (8 durum) | internal_oracle | condensed products of eight models with ties, points, bolts and oblique supports, relative | 3.0e-14 | `docs/foundations/prereg/FD_S03_matrix_free.md` |

## directional_yield

A part whose yield stress depends on the direction flows as Hill's law of 1948 says: strips cut at an angle, the thinning of a sheet, the limit load of a tube.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** q^2 = F (s22 - s33)^2 + G (s33 - s11)^2 + H (s11 - s22)^2 + 2 L s23^2 + 2 M s13^2 + 2 N s12^2 in the axes of the material, flow along the normal of q = yield stress (`docs/foundations/prereg/FD_M02_directional_yield.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Strains are small against one, so their elastic, plastic, thermal and creep parts add up. (`small_strains`) The stiffness is the same in all directions. (`isotropic_stiffness`) Hardening forgets its direction: the yield surface grows and does not move. (`isotropic_hardening`)
- **Kod:** `toporlogy.core.cyclic_plasticity:Hill48`, `toporlogy.core.cyclic_plasticity:hill48_from_ratios`, `toporlogy.core.cyclic_plasticity:hill48_from_yields`, `toporlogy.core.plane_stress:PlaneStress`
- **Gösterildiği yer:** strips, a plate with a hole, a tube; r-values from 0.4 to 4
- **Göstermediği:** Whether Hill's law describes a given metal: for printed IN625 it missed the yield stress between the measured directions by 23 MPa on average (SB5b). No other program was used for comparison.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_directional_yield.py::test_dy2_strips_at_an_angle` (20 durum) | analytic | elongation of strips at five angles against the flow rule, relative, at most | 1.2e-11 | `docs/foundations/prereg/FD_M02_directional_yield.md` |
| `test_directional_yield.py::test_dy5_a_tube_of_a_metal_with_its_own_way_through_the_thickness` (3 durum) | analytic | largest pressure of a tube of an ideal metal with r = 0.4 over the formula | 0.9984 | `docs/foundations/prereg/FD_M02_directional_yield.md` |
| `test_directional_yield.py::test_dy4_a_part_that_is_turned_with_its_material` | internal_oracle | displacements of a part turned with its material, relative difference | 5.3e-16 | `docs/foundations/prereg/FD_M02_directional_yield.md` |

## state_on_another_mesh

A history that changes its mesh on the way goes on as if it had used the new mesh from the start, up to an error that falls with the cells and that the change itself reports.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** elastic strain moved, eps_p = eps_p(x) + dev(eps(u) - eps(x)) where the material has yielded, Fp = exp(-e) F; then one step at constant loads (`docs/foundations/prereg/FD_M05_large_plasticity_and_transfer.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Both meshes are drawn on the unloaded shape of the same part. (`meshes_of_the_unloaded_shape`) The stiffness is the same in all directions. (`isotropic_stiffness`)
- **Kod:** `toporlogy.fem.mesh.transfer:transfer_state`, `toporlogy.fem.mesh.part_history:PartHistory`
- **Gösterildiği yer:** an L with a sharp corner, a block of two materials with a temperature, a ring; T6, T10, H8, Q9 cells
- **Göstermediği:** Right after the change the state differs by 2 to 6 per cent on these meshes. Nothing is moved for a law whose crack band differs from cell to cell.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_state_transfer.py::test_ts2_an_even_state_is_moved_exactly` (12 durum) | analytic | an even state under twelve laws from crooked T10 to crooked H8 cells, largest difference | 1.2e-10 | `docs/foundations/prereg/FD_M05_large_plasticity_and_transfer.md` |
| `test_state_transfer.py::test_ts4_a_finer_mesh_goes_on` (3 durum) | internal_oracle | force, plastic volume and stored energy at the end against the fine mesh from the start, per cent, at most | 0.18 | `docs/foundations/prereg/FD_M05_large_plasticity_and_transfer.md` |

## first_terms_of_large_displacements

What large displacements would change first is calculated from a linear solution and its factors: how much further the loads move, how much the largest stress changes, and what pressures add that turn.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** u = L u1 + L^2 u2 + L^3 u3: K u2 = -(int B' D (H1'H1)/2 + grad N' H1 S1), then the same with u2; softer = (f u2 + f u3)/(f u1) (`docs/foundations/prereg/FD_V01b_assumptions_and_sources.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The material is linear elastic. (`linear_elastic`) The answer of a part is a series in the size of its loads, and its first three terms tell enough. (`first_three_terms`)
- **Kod:** `toporlogy.fem.mesh.second_order:second_order`
- **Gösterildiği yer:** beams, struts, rings, a solid, a warm ring; changes up to a tenth
- **Göstermediği:** Shells with many buckling shapes at nearly the same load. The third term is missing for models with reference points, and nothing is calculated after an iterative solution.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_assumptions.py::test_as1_the_terms_against_whole_solutions` (5 durum) | gradient | second and third term against solutions of a separately written energy with four sizes of the load, largest difference | 2.9e-08 | `docs/foundations/prereg/FD_V01b_assumptions_and_sources.md` |
| `test_assumptions.py::test_as2_closed_forms_of_beams` | analytic | second term of a strut; 0.05922 from beam theory | 0.05924 | `docs/foundations/prereg/FD_V01b_assumptions_and_sources.md` |
| `test_assumptions.py::test_as5_a_ring_in_water` | analytic | share of the turning of a pressure on a thin ring; 2/9 from its two buckling pressures | 0.2221 | `docs/foundations/prereg/FD_V01b_assumptions_and_sources.md` |

## material_calibration

toporlogy calibrate finds the numbers of a law from the tests of a material by weighted least squares with error bars of the right size, and names the numbers that the tests do not determine instead of writing a card.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** min over theta of the sum of ((law(theta) - stress) / scatter)^2; covariance (J^T J)^-1 with J the derivative of the answers of the law; bars from the rate equations, exactly between their points (`docs/foundations/prereg/FD_M07_calibration.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The law is the right one for the material, and the scatter of the tests is the one that was stated. (`the_law_is_right`) The points of a test scatter independently of each other. (`independent_scatter`) Stress and strain are the same everywhere in a specimen. (`even_specimens`)
- **Kod:** `toporlogy.optimization.calibration`, `toporlogy.optimization.identification:identify`, `toporlogy.configuration.calibration_file`, `toporlogy.execution.calibrate`
- **Gösterildiği yer:** invented data of five laws of rubber and two of metals, up to eight numbers and 90 points
- **Göstermediği:** Any measured material. Errors that run along a whole curve, rates, temperatures, damage by the first stretch, specimens that neck or bulge.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_calibration.py::test_cl5_two_other_ways_to_fit` (4 durum) | analytic | numbers against the normal equations or MINPACK on closed forms, in error bars | 1.1e-04 | `docs/foundations/prereg/FD_M07_calibration.md` |
| `test_calibration.py::test_cl4_error_bars_are_as_large_as_they_should_be` (2 durum) | analytic | mean square distance from the truth over 60 draws, Yeoh with three numbers, expected 3 | 3.14 | `docs/foundations/prereg/FD_M07_calibration.md` |
| `test_calibration.py::test_cl13_the_spacing_of_the_points_does_not_matter` | analytic | stress of a bar strained back and forth against the rate equations integrated by SciPy, MPa | 3.1e-10 | `docs/foundations/prereg/FD_M07_calibration.md` |
| `test_calibration.py::test_cl6_what_the_tests_cannot_tell` (4 durum) | internal_oracle | sets of tests that do not determine all numbers; none got a card | 4 | `docs/foundations/prereg/FD_M07_calibration.md` |
| `test_calibration.py::test_cl9_the_card_in_a_part` (7 durum) | internal_oracle | force on a cell that uses the card against the law of the fit, relative, at most | 1e-7 | `docs/foundations/prereg/FD_M07_calibration.md` |

## drawn_meshes

Drawings of lines, arcs, ellipses and splines are meshed with a smallest angle that is kept, named sides that are exactly the drawn ones, and the convergence orders of the cells.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** Delaunay refinement until no angle is below 28 degrees; nodes of curved cells on the arcs (`docs/foundations/prereg/GA2_planar_mesher.md`)
- **Kaynak:** J. Ruppert (1995), not read; J. R. Shewchuk (2002), not read; D. S. Meek, D. J. Walton (1995), abstract only
- **Kabuller:** The corners of the drawing have 60 degrees or more; sharper ones keep their own angle. (`corners_of_60_degrees`)
- **Kod:** `toporlogy.fem.mesh.planar:mesh_outline`, `toporlogy.core.drawing`, `toporlogy.core.curves`
- **Gösterildiği yer:** plane T3, T6, Q4, Q9; the solids that are swept or turned from them
- **Göstermediği:** Ruppert's proof ends at 20.7 degrees; that the refinement comes to an end at 28 is an experience.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_planar_mesher.py::test_pm2_random_drawings` (10 durum) | analytic | 150 random drawings: areas, sides, Euler's number; smallest angle without sharper corners, degrees | 28 | `docs/foundations/prereg/GA2_planar_mesher.md` |
| `test_planar_mesher.py::test_pm5_thick_cylinder` (4 durum) | analytic | order of the energy error in a thick cylinder, T6 (theory: 2) | 2.02 | `docs/foundations/prereg/GA2_planar_mesher.md` |
| `test_curves.py::test_cu5_elliptic_hole` (2 durum) | analytic | stress at an elliptic hole in a wide plate, exact 5 | 5.007 | `docs/foundations/prereg/GA8_curves.md` |
| `test_curves.py::test_cu2_order_of_the_distance` | analytic | order in which arcs approach an ellipse (theory: 3), finest pair | 3.03 | `docs/foundations/prereg/GA8_curves.md` |

## filled_solids

A solid that is joined and cut from shapes is filled with tetrahedra that fit together and follow its faces and edges, and a thick sphere made this way has the displacement of Lamé's solution.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** isosurface stuffing on the body-centred lattice: dihedral angles from 9.32 to 161.64 degrees before the edges are drawn in; u_r = p a^3/(b^3 - a^3) ((1 - 2 nu) r + (1 + nu) b^3/(2 r^2))/E (`docs/foundations/prereg/GA3_solid_meshes.md`)
- **Kaynak:** F. Labelle, J. R. Shewchuk (2007), parts read: lattice, thresholds, parity rule
- **Kabuller:** Walls are at least one cell thick. (`walls_of_one_cell`)
- **Kod:** `toporlogy.fem.mesh.stuffing:tetrahedra`, `toporlogy.fem.mesh.creases`, `toporlogy.solids`
- **Gösterildiği yer:** T4 and T10 on a uniform lattice; faces, round edges and corners of 40 degrees or more
- **Göstermediği:** The bounds of the angles next to drawn edges (smallest measured: 6.5 degrees). In one of twelve bodies two of about 270 crossing element edges were left. Walls thinner than a cell get holes; a mesh that lost a tenth of the volume is refused.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_solid_meshes.py::test_sm4_random_bodies` (6 durum) | analytic | 60 random bodies without drawn edges: cells fit together, boundary nodes on the surface, smallest dihedral angle allowed by the theorem, degrees | 9.32 | `docs/foundations/prereg/GA3_solid_meshes.md` |
| `test_solid_meshes.py::test_sm6_thick_sphere` | analytic | displacement of a thick sphere under pressure with five T10 through the wall, per cent | 0.2 | `docs/foundations/prereg/GA3_solid_meshes.md` |
| `test_solid_meshes.py::test_sm11_sharp_edges` (2 durum) | analytic | facets that lie on a plane face of the body, per cent, at least | 98.5 | `docs/foundations/prereg/GA3_solid_meshes.md` |

## public_benchmarks

Analysis files reach the published values of four NAFEMS benchmarks for stresses and natural frequencies, and the converged values that another code gives for them.

**NOT VERIFIED** (`stale`): toporlogy.execution.analyse is not the code of the confirmed run; toporlogy.configuration.analysis is not the code of the confirmed run

- **Denklem:** LE1, LE10, LE11: a stress at a point; FV32: six frequencies (`docs/foundations/prereg/GA10_benchmarks.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The benchmarks are stated as other programs publish them; the document of NAFEMS was not available. (`statements_at_second_hand`)
- **Kod:** `toporlogy.execution.analyse:run_analysis`, `toporlogy.configuration.analysis:read_analysis`, `toporlogy.fem.mesh.model:ElasticModel`
- **Gösterildiği yer:** one mesh for each file, LE1 refined by the estimated error
- **Göstermediği:** LE10 is 1.8 % away on the mesh of the file. The target of LE11 is itself 0.6 % away from the converged value. Benchmarks for plasticity, contact and shells.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_fe_benchmarks.py::test_bm1_to_bm4_nafems_stress_and_temperature` (3 durum) | published | stress of LE1 in MPa (target 92.7) | 92.61 | `docs/foundations/prereg/GA10_benchmarks.md` |
| `test_fe_benchmarks.py::test_bm5_nafems_frequencies` | published | first frequency of FV32 in Hz (target 44.623) | 44.618 | `docs/foundations/prereg/GA10_benchmarks.md` |
| `test_fe_benchmarks.py::test_bm6_references_by_ngsolve` (4 durum) | external_solver | NGSolve with cells of high order: stress of LE1 in MPa | 92.658 | `docs/foundations/prereg/GA10_benchmarks.md` |

## heat_in_parts

Steady conduction with held temperatures, convection, heat flows and sources on a general mesh gives exact and independent solutions, a balance of the heat, and the stresses of a hot part.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** -div(k grad T) = s, k dT/dn = q + h (T_air - T); strain alpha (T - T_ref) (`docs/foundations/prereg/GA9_heat_and_fields.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The temperatures do not change with time any more. (`steady_heat`) Conductivity, heat transfer and expansion do not depend on the temperature. (`constant_heat_properties`)
- **Kod:** `toporlogy.fem.mesh.heat_model:HeatModel`, `toporlogy.fem.mesh.problem:HeatProblem`
- **Gösterildiği yer:** T3, T6, Q4, Q9, T10; plane and solid parts
- **Göstermediği:** Radiation, melting. Convection differs by 9e-4 from CalculiX, which integrates it with three points per face.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_heat_analysis.py::test_he1_convection_from_a_plate` (4 durum) | analytic | temperature of NAFEMS T4 with T6; the exact series gives 18.2538 | 18.2536 | `docs/foundations/prereg/GA9_heat_and_fields.md` |
| `test_heat_analysis.py::test_he2_error_estimate_and_order` | analytic | order of the error of the heat flux in a pipe with T6 (theory: 2) | 2.09 | `docs/foundations/prereg/GA9_heat_and_fields.md` |
| `test_heat_analysis.py::test_he4_thermal_stress_of_a_pipe` | analytic | hoop stress of a hot pipe against the closed formula, per cent of the largest | 0.2 | `docs/foundations/prereg/GA9_heat_and_fields.md` |
| `test_fe_benchmarks.py::test_bm7_heat_in_calculix` (2 durum) | external_solver | temperatures against CalculiX on the same irregular mesh, relative | 2.5e-7 | `docs/foundations/prereg/GA10_benchmarks.md` |

## heat_in_time

The temperatures of a part in time, with a conductivity and a heat capacity that may depend on the temperature, agree with exact series, with another method and with CalculiX, and the heat that enters is the heat that is stored.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** d/dt int C dT = div(k(T) grad T) + s, backward Euler in the enthalpy (`docs/foundations/prereg/FD_H01_heat.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** Boundaries act from the first moment on and do not change. (`boundaries_from_the_start`) The density does not change with the temperature. (`constant_heat_capacity_of_mass`) Nothing melts, freezes or boils. (`no_latent_heat`)
- **Kod:** `toporlogy.fem.mesh.heat_model:HeatModel`, `toporlogy.fem.mesh.nonlinear_heat:NonlinearHeat`
- **Gösterildiği yer:** Q4, Q9, T6 and T10; plane parts, a body of revolution in the steady state, one solid mesh in time
- **Göstermediği:** Whether a table describes a real alloy; no measured temperature was compared. Just after a sudden change the calculated temperature can overshoot where the cells are too large for the steps; that is recorded, not avoided.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_heat_in_time.py::test_hl2_pipe_with_a_table` | analytic | steady temperatures of a pipe with k(T) and convection, relative | 8.8e-8 | `docs/foundations/prereg/FD_H01_heat.md` |
| `test_heat_in_time.py::test_hl4_slab_against_the_series` (2 durum) | analytic | slab that is suddenly heated, per cent of the jump | 0.27 | `docs/foundations/prereg/FD_H01_heat.md` |
| `test_heat_in_time.py::test_hl5_order_of_the_steps` | analytic | ratio of the errors for steps half as long (theory: 2) | 1.99 | `docs/foundations/prereg/FD_H01_heat.md` |
| `test_heat_in_time.py::test_hl6_two_materials_against_finite_volumes` | internal_oracle | two materials with k(T) and c(T) against finite volumes with SciPy's BDF, per cent of the range | 0.13 | `docs/foundations/prereg/FD_H01_heat.md` |
| `test_heat_in_time.py::test_hl7_heat_in_every_step` | analytic | stored heat of the whole run against an integral over the part, relative | 4.4e-16 | `docs/foundations/prereg/FD_H01_heat.md` |
| `test_heat_in_time.py::test_hl8_calculix` | external_solver | k(T) and c(T) in time against CalculiX on the same irregular mesh, per cent of the range | 0.16 | `docs/foundations/prereg/FD_H01_heat.md` |

## thermal_stress

A warm part whose expansion, modulus and yield stress depend on the temperature has no stress when it is free, and the stresses and displacements of closed solutions and of CalculiX when it is not.

**NOT VERIFIED** (`stale`): toporlogy.configuration.analysis is not the code of the confirmed run

- **Denklem:** strain = int_{T_ref}^{T} alpha dT, sigma = D(T) (eps - strain) (`docs/foundations/prereg/FD_H02_thermal_stress.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) Poisson's ratio does not depend on the temperature. (`constant_poisson`) A cell has one stiffness, the mean of the modulus over its points. (`one_stiffness_per_cell`) One state of temperature gives the stiffness for all load cases. (`stiffness_of_one_state`)
- **Kod:** `toporlogy.fem.mesh.model:ElasticModel`, `toporlogy.configuration.analysis:Analysis`
- **Gösterildiği yer:** Q9, T6, T10; plane parts, a body of revolution, one solid; histories with alpha(T) only
- **Göstermediği:** Creep and other laws that act over time in a hot part; a Poisson's ratio that changes; a measured part.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_thermal_stress.py::test_hq1_free_parts` | analytic | largest stress in free parts over E alpha dT | 8.3e-13 | `docs/foundations/prereg/FD_H02_thermal_stress.md` |
| `test_thermal_stress.py::test_hq3_ring` (2 durum) | analytic | hoop stress of a hot ring with alpha(T), and with E(T) too, per cent of the largest | 0.34 | `docs/foundations/prereg/FD_H02_thermal_stress.md` |
| `test_thermal_stress.py::test_hq4_calculix` | external_solver | displacements against CalculiX on the same irregular mesh, per cent of the largest | 0.30 | `docs/foundations/prereg/FD_H02_thermal_stress.md` |
| `test_thermal_stress.py::test_hq10_two_materials` | analytic | curvature of a strip of two materials against beam theory, per cent | 0.016 | `docs/foundations/prereg/FD_H02_thermal_stress.md` |
| `test_thermal_stress.py::test_hq11_cells_of_different_stiffness` | analytic | order of the error from one stiffness per cell (theory: 2) | 2.00 | `docs/foundations/prereg/FD_H02_thermal_stress.md` |

## part_life

The damage of a programme of loads in an elastic part is that of its load cases added with their factors, in a part that has yielded that of its finished states: the cycles are counted as two published codes count them, and the place and the plane are the worst ones.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** sigma(t) = sum_c f_c(t) sigma_c; D = sum n_i / N(s_i); count(B1 n1 times, ...) = sum (n_b - 1) count(B_b) + count(B1 B2 ...) (`docs/foundations/prereg/FD_F03_life.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The stresses of the cycles are elastic: fatigue of many cycles. (`elastic_cycles`) Damages add up, and the order of the loads does not count (Miner's rule). (`miner`) The normal stress, or twice the shear stress, of a plane of the material counts against a curve from bars in tension. (`plane_of_the_material`) The programme of loads comes again without end. (`programme_repeats`)
- **Kod:** `toporlogy.core.fatigue:closed_cycles`, `toporlogy.fem.mesh.life:part_life`, `toporlogy.execution.part_fatigue:worst_life`
- **Gösterildiği yer:** plane parts in T6 and Q9; stresses without a mesh for shear and for loads out of phase
- **Göstermediği:** The life of a real part: the curves are invented and no measured life was compared. Effects of the order of the loads, local yielding, cracks that grow, surfaces, welds and heat.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_part_life.py::test_lp2_repeated_histories_in_two_other_codes` | external_solver | difference of the counted ranges and means of 300 repeated histories to rainflow and fatpack | 0 | `docs/foundations/prereg/FD_F03_life.md` |
| `test_part_life.py::test_lp3_blocks_and_a_written_out_programme` | internal_oracle | difference to 300 programmes written out block by block | 0 | `docs/foundations/prereg/FD_F03_life.md` |
| `test_part_life.py::test_lp5_a_record_against_another_code` | external_solver | damage of a bar under a record of 400 states against fatpack, relative | 2.3e-13 | `docs/foundations/prereg/FD_F03_life.md` |
| `test_life_from_states.py::test_lh2_yielded_once` | internal_oracle | programmes that a notched bar bears after an overload, as counted by hand from its states | 5747 | `docs/foundations/prereg/FD_T07_life_from_states.md` |
| `test_part_life.py::test_lp7_out_of_phase` (3 durum) | analytic | amplitude of the worst plane under tension and shear out of phase, relative | 5.6e-6 | `docs/foundations/prereg/FD_F03_life.md` |
| `test_part_life.py::test_lp9_finer_cells_and_the_interval` (5 durum) | analytic | life at the edge of a hole over the exact one, finest mesh | 0.9895 | `docs/foundations/prereg/FD_F03_life.md` |

## cad_meshes

The solid of a STEP file is meshed with its volume, its faces, its bodies and its unit, or not at all; cells whose size changes from place to place reach the same estimated error with a sixth of the unknowns.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.cad is not the code of the confirmed run; toporlogy.fem.mesh.cad_worker is not the code of the confirmed run

- **Denklem:** V_mesh = V, A_mesh(face) = A(face) within 2 % (`docs/foundations/prereg/FD_C05_cad_meshes.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** gmsh with its OpenCASCADE kernel is installed. (`kernel_of_gmsh`) The geometry of the CAD file is sound. (`sound_geometry`)
- **Kod:** `toporlogy.fem.mesh.cad:cad_mesh`, `toporlogy.fem.mesh.cad_worker`
- **Gösterildiği yer:** solids of planes, cylinders, cones, spheres and tori; T4 and T10; gmsh 5.0.0
- **Göstermediği:** Files of other CAD programs, geometry with gaps, free-form surfaces, thin walls with more than one layer.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cad_meshes.py::test_cm1_volumes_and_areas` (9 durum) | analytic | volumes of nine solids in curved T10 cells against closed forms, worst relative difference | 1.2e-4 | `docs/foundations/prereg/FD_C05_cad_meshes.md` |
| `test_cad_meshes.py::test_cm8_a_hollow_sphere` (1 durum) | analytic | hoop stress at the inside of a hollow sphere against Lame, worst node, per cent | 0.98 | `docs/foundations/prereg/FD_C05_cad_meshes.md` |
| `test_cad_meshes.py::test_cm7_refinement_with_graded_cells` | internal_oracle | unknowns with graded cells over those with cells of one size, estimated error 3 % | 0.166 | `docs/foundations/prereg/FD_C05_cad_meshes.md` |

## nearly_incompressible

Cells whose change of volume is replaced by its projection on a constant (Q4, H8) or a linear function (Q9, T7, T11) stay as accurate when the material hardly changes its volume, at small and at large strains.

**NOT VERIFIED** (`stale`): toporlogy.fem.mesh.kernels is not the code of the confirmed run

- **Denklem:** Theta = projection of det F in each cell; W(F_bar) with F_bar = (Theta / det F)^(1/3) F; forces and tangent derived from that energy (`docs/foundations/prereg/FD_M03_rubber.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The law is isotropic, or keeps its volume while it flows. (`isotropic_or_volume_keeping`) The cells are straight or slightly curved. (`slightly_curved_cells`) The cells are none of T3, T4, T6 and T10; an analysis file takes T7 and T11 in the place of the last two. (`not_the_plain_triangles`)
- **Kod:** `toporlogy.fem.mesh.kernels:mean_volume`, `toporlogy.fem.mesh.kernels:volume_degrees`, `toporlogy.fem.mesh.history:HistoryProblem`, `toporlogy.fem.mesh.model:ElasticModel`
- **Gösterildiği yer:** plane parts and small bodies; bulk modulus up to 1e5 times the shear modulus
- **Göstermediği:** A measured piece of rubber. Bodies of revolution at large strains, shells, softening after the first stretch, tearing.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_rubber.py::test_ru8_the_same_cells_in_ngsolve` (2 durum) | external_solver | forces of a pad pressed by 20 % and sheared by 30 % against NGSolve on the same cells, relative | 2.2e-14 | `docs/foundations/prereg/FD_M03_rubber.md` |
| `test_rubber.py::test_ru7_cook_in_ngsolve` (2 durum) | external_solver | Cook's membrane at large strains against NGSolve on its own mesh, T7, percent | 0.62 | `docs/foundations/prereg/FD_M03_rubber.md` |
| `test_rubber.py::test_ru6_a_spinning_tube` (3 durum) | analytic | mean stress of a turning tube with a Poisson's ratio of 0.4999, T7, percent | 0.301 | `docs/foundations/prereg/FD_M03_rubber.md` |
| `test_rubber.py::test_ru2_forces_and_tangents_by_other_derivatives` (10 durum) | gradient | forces against derivatives of the energy written again in torch, relative | 2.1e-15 | `docs/foundations/prereg/FD_M03_rubber.md` |
| `test_rubber.py::test_ru5_the_error_stops_growing` | internal_oracle | stiffness of a bonded pad with a Poisson's ratio of 0.499999 against a fine mesh, Q9, percent | 0.76 | `docs/foundations/prereg/FD_M03_rubber.md` |

## measures_of_a_cad_part

Volume, area, centre and second moments of a CAD part are those of its exact surfaces, and come with a bound that covers their error, also where the kernel's own integration is wrong without saying so.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.cad.model; no confirmed run of toporlogy.cad.measures; no confirmed run of toporlogy.cad.splines; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[box]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[plate with a hole]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[ball]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[ring]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[frustum]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[cone with a tip]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[hollow ball]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[tube]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[two crossed rods]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[rounded box]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[elliptic prism]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[ball of splines]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[plate with five holes]; no result of tests/toporlogy/test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments[two boxes]; no result of tests/toporlogy/test_cad_geometry.py::test_gm7_the_error_that_is_said_covers_the_true_one; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[box]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[plate with a hole]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[ball]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[ring]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[frustum]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[cone with a tip]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[hollow ball]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[tube]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[two crossed rods]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[rounded box]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[plate with five holes]; no result of tests/toporlogy/test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone[two boxes]

- **Denklem:** V = 1/3 integral(x . n dA) over the trimmed faces, integrated twice with rules of different degree (`docs/foundations/prereg/GP_G1_geometry.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The geometry of the CAD file is sound. (`sound_geometry`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`) The part has exactly the shape of the drawing, and the loads act exactly where the file puts them. (`perfect_shape`)
- **Kod:** `toporlogy.cad.model`, `toporlogy.cad.measures`, `toporlogy.cad.splines`
- **Gösterildiği yer:** sound solids of planes, cylinders, cones, balls, rings and splines
- **Göstermediği:** One check stays missed: the area of a face with a cut border of splines against the kernel (GP_G1). Whether the file is the part that is built.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments` (14 durum) | analytic | volume, area, centre and second moments of 14 parts against closed forms, worst | 1e-11 | `docs/foundations/prereg/GP_G1_geometry.md` |
| `test_cad_geometry.py::test_gm7_the_error_that_is_said_covers_the_true_one` | analytic | parts whose true error is larger than the bound that is given | 0 | `docs/foundations/prereg/GP_G1_geometry.md` |
| `test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone` (12 durum) | internal_oracle | the same measures from the text of the STEP file, without a kernel, worst | 1e-10 | `docs/foundations/prereg/GP_G2_files.md` |

## faces_found_again

A face that was named once is found again after the drawing has changed, or it is refused; it is never taken for another one. So a load does not move to an unrelated face.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.cad.identity; no confirmed run of toporlogy.cad.adjacency; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[plate with four holes]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[angle bracket]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[stepped shaft]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[channel with a rib]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[housing]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[five sides]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[flange]; no result of tests/toporlogy/test_cad_identity.py::test_id1_no_wrong_face_in_random_changes[slotted tee]; no result of tests/toporlogy/test_cad_identity.py::test_id5_the_names_of_freecad

- **Denklem:** the face whose form, place, size and neighbours fit within what the change allows, if it is the only one (`docs/foundations/prereg/GP_G3_identity.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The geometry of the CAD file is sound. (`sound_geometry`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`) A face is known by its form, its place, its size and its neighbours. (`faces_known_by_form_and_place`)
- **Kod:** `toporlogy.cad.identity`, `toporlogy.cad.adjacency`
- **Gösterildiği yer:** dimensions that change, holes that come and go, faces that are divided or joined
- **Göstermediği:** 95.6 % of the faces were found; the others were refused, and somebody has to name them again. Free-form faces that all look alike.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cad_identity.py::test_id1_no_wrong_face_in_random_changes` (8 durum) | analytic | wrong faces in 800 random changes of eight drawings whose roles are known by construction | 0 | `docs/foundations/prereg/GP_G3_identity.md` |
| `test_cad_identity.py::test_id5_the_names_of_freecad` | external_solver | faces with FreeCAD's own names in 30 random brackets that were given to another face | 0 | `docs/foundations/prereg/GP_G3_identity.md` |

## features_of_a_drawing

Holes, pockets, ribs, bosses, fillets and chamfers of a CAD part are found from its faces with their sizes, and nothing is called a feature that was not drawn.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.cad.features; no confirmed run of toporlogy.cad.adjacency; no confirmed run of toporlogy.cad.fitting; no confirmed run of toporlogy.cad.sheets; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[0]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[1]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[2]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[3]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[4]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[5]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[6]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[7]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[8]; no result of tests/toporlogy/test_cad_features.py::test_fe1_random_plates[9]; no result of tests/toporlogy/test_cad_features.py::test_fe2_random_turned_parts

- **Denklem:** patterns in the graph of the faces, whose edges know the angle of the material (`docs/foundations/prereg/GP_G4_features.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The geometry of the CAD file is sound. (`sound_geometry`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`)
- **Kod:** `toporlogy.cad.features`, `toporlogy.cad.adjacency`, `toporlogy.cad.fitting`, `toporlogy.cad.sheets`
- **Gösterildiği yer:** 17 kinds of features on plates, blocks and turned parts, also written as splines and in quarters
- **Göstermediği:** Features that cross each other in ways that no sample had. On 100 parts of others 40 features were judged by eye, not against a drawing.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cad_features.py::test_fe1_random_plates` (10 durum) | analytic | features of 200 random plates that were missed or invented, of 2503 | 0 | `docs/foundations/prereg/GP_G4_features.md` |
| `test_cad_features.py::test_fe2_random_turned_parts` | analytic | features of 100 random turned parts that were missed or invented | 0 | `docs/foundations/prereg/GP_G4_features.md` |

## a_simpler_model_and_its_range

A beam or a shell in the place of a solid comes with a range for its deflections and frequencies, and the answer of the solid lies in it for at least nine of ten parts that the rule has never seen.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.workflow.idealize; no confirmed run of toporlogy.workflow.thin; no confirmed run of toporlogy.workflow.slender; no result of tests/toporlogy/test_workflow_idealize.py::test_im2_im3_held_back[GP_G6d_held_back.json]; no result of tests/toporlogy/test_workflow_idealize.py::test_im2_im3_held_back[GP_G6d_unseen.json]; no result of tests/toporlogy/test_cross_sections.py::test_sc3_six_sections_by_another_program

- **Denklem:** doubt = sum of w_i times the share of the strain energy where such a model fails; w fitted to 40 parts (`docs/foundations/prereg/GP_G6d_idealization.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) Walls that are thin carry as shells do, and pieces that are long as beams do. (`thin_walls_and_long_bars`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`)
- **Kod:** `toporlogy.workflow.idealize`, `toporlogy.workflow.thin`, `toporlogy.workflow.slender`
- **Gösterildiği yer:** prismatic and conical parts of 14 families, one end held, deflections and frequencies
- **Göstermediği:** The weights are a fit and no theory. No stresses, no holes, no curved axes; both ends held was tried afterwards (research direction R1).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_workflow_idealize.py::test_im2_im3_held_back` (2 durum) | internal_oracle | answers of 28 parts that no weight has seen, inside of their range, the lowest share, per cent | 94 | `docs/foundations/prereg/GP_G6d_idealization.md` |
| `test_cross_sections.py::test_sc3_six_sections_by_another_program` | external_solver | constants of six sections, which the beams stand on, against sectionproperties, worst (warping constant 0.81 %) | 0.26 % | `docs/foundations/prereg/GP_G6_sections.md` |

## input_files_of_other_programs

Input files of Abaqus and CalculiX and bulk data of Nastran become the same model here, and every word that is not understood stands in a report.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.exchange.abaqus; no confirmed run of toporlogy.exchange.nastran; no confirmed run of toporlogy.exchange.solving; no confirmed run of toporlogy.exchange.model; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D4]; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D10]; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D8]; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D20]; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D20R]; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D6]; no result of tests/toporlogy/test_exchange_inp.py::test_in1_in2_solids[C3D15]; no result of tests/toporlogy/test_exchange_bdf.py::test_nb4_nb5_results_of_msc_and_nx

- **Denklem:** K u = f with the numbering, the sections, the equations and the steps of the file (`docs/foundations/prereg/GP_G9b_input_files.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`)
- **Kod:** `toporlogy.exchange.abaqus`, `toporlogy.exchange.nastran`, `toporlogy.exchange.solving`, `toporlogy.exchange.model`
- **Gösterildiği yer:** statics, natural frequencies and buckling of solids, shells, beams, springs and masses
- **Göstermediği:** Contact, plasticity and large displacements of a file are read into the model and named, not solved from it. Abaqus and Nastran themselves were not at hand.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_exchange_inp.py::test_in1_in2_solids` (7 durum) | external_solver | displacements of solids of seven kinds against CalculiX on the same file, at most | 2e-6 | `docs/foundations/prereg/GP_G9b_input_files.md` |
| `test_exchange_bdf.py::test_nb4_nb5_results_of_msc_and_nx` | published | 80 sums of supports in result files of MSC and NX Nastran, worst difference | 1.3e-7 | `docs/foundations/prereg/GP_G9c_nastran.md` |

## dimensions_as_variables

The dimensions of a CAD part are variables of an optimization: the responses are differentiated along the motion that a dimension gives the faces, and the final part keeps its limits in another program on another mesh.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.workflow.cad_motion; no confirmed run of toporlogy.workflow.part_study; no confirmed run of toporlogy.optimization.shape_modes; no confirmed run of toporlogy.cad.parameters; no result of tests/toporlogy/test_cad_motion.py::test_cm3_taylor_remainders[column-20.0]; no result of tests/toporlogy/test_cad_motion.py::test_cm3_taylor_remainders[bracket-14.0]; no result of tests/toporlogy/test_cad_motion.py::test_cm3_taylor_remainders[journal-14.0]; no result of tests/toporlogy/test_cad_motion.py::test_cm3_taylor_remainders[hanger-12.0]; no result of tests/toporlogy/test_part_study.py::test_ps1_ps2_limits_by_two_programs[A]; no result of tests/toporlogy/test_part_study.py::test_ps1_ps2_limits_by_two_programs[B]; no result of tests/toporlogy/test_part_study.py::test_ps1_ps2_limits_by_two_programs[C]; no result of tests/toporlogy/test_part_study.py::test_ps1_ps2_limits_by_two_programs[D]; no result of tests/toporlogy/test_part_study.py::test_ps1_ps2_limits_by_two_programs[E]; no result of tests/toporlogy/test_part_study.py::test_ps4_the_column_against_statics

- **Denklem:** dR/dp = dR/dX . V(p), V from the difference of the surfaces of two drawings (`docs/foundations/prereg/GP_G11b_derivatives_by_dimensions.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) The faces of the drawing stay the same while a dimension changes. (`faces_stay_the_same`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`) The stresses of the cycles are elastic: fatigue of many cycles. (`elastic_cycles`)
- **Kod:** `toporlogy.workflow.cad_motion`, `toporlogy.workflow.part_study`, `toporlogy.optimization.shape_modes`, `toporlogy.cad.parameters`
- **Gösterildiği yer:** parts from templates and FreeCAD documents; stress, compliance, frequency, buckling, high cycle fatigue
- **Göstermediği:** Local minima. One derivative stays missed against new meshes, that of a rib (GP_G11b). Holes that open or close (research direction R5).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cad_motion.py::test_cm3_taylor_remainders` (4 durum) | gradient | lowest order of the Taylor remainder of five responses on four parts | 1.99 | `docs/foundations/prereg/GP_G11b_derivatives_by_dimensions.md` |
| `test_part_study.py::test_ps1_ps2_limits_by_two_programs` (5 durum) | external_solver | largest use of a limit by five final parts in Netgen and NGSolve | 1.0056 | `docs/foundations/prereg/GP_G11c_parts_by_dimensions.md` |
| `test_part_study.py::test_ps4_the_column_against_statics` | analytic | mass of the lightest column over the least that equilibrium allows | 1.017 | `docs/foundations/prereg/GP_G11c_parts_by_dimensions.md` |

## a_density_as_a_cad_solid

A finished density becomes one valid CAD solid with the exact planes and bores of the drawing, whose compliance and first frequency two other programs calculate alike.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.workflow.rebuild; no confirmed run of toporlogy.workflow.reshape; no confirmed run of toporlogy.cad.reconstruct; no confirmed run of toporlogy.cad.patches; no confirmed run of toporlogy.post.dual_surface; no result of tests/toporlogy/test_reshape.py::test_mj3_the_correction_by_two_programs[cantilever]; no result of tests/toporlogy/test_reshape.py::test_mj3_the_correction_by_two_programs[bridge]; no result of tests/toporlogy/test_reshape.py::test_mj3_the_correction_by_two_programs[bracket]; no result of tests/toporlogy/test_reshape.py::test_mj3_the_correction_by_two_programs[stool]; no result of tests/toporlogy/test_reshape.py::test_mj3_the_correction_by_two_programs[crank]; no result of tests/toporlogy/test_rebuild.py::test_rb6_other_programs_take_it[cantilever]; no result of tests/toporlogy/test_rebuild.py::test_rb6_other_programs_take_it[bridge]; no result of tests/toporlogy/test_rebuild.py::test_rb6_other_programs_take_it[bracket]; no result of tests/toporlogy/test_rebuild.py::test_rb6_other_programs_take_it[crank]

- **Denklem:** dual contouring, one bicubic patch for each quadrilateral, exact faces by Boolean operations; v_n = c (e / mean e - 1) (`docs/foundations/prereg/GP_G10d_judged_by_mechanics.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) The material is linear elastic. (`linear_elastic`) A cell that is neither empty nor full has a stiffness made up for the search. (`grey_is_made_up`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`)
- **Kod:** `toporlogy.workflow.rebuild`, `toporlogy.workflow.reshape`, `toporlogy.cad.reconstruct`, `toporlogy.cad.patches`, `toporlogy.post.dual_surface`
- **Gösterildiği yer:** five small designs with patches of one and a half voxels
- **Göstermediği:** Patches are no features: nobody can change a radius of the free surface in a CAD program. Strength at corners. Four registered limits of the surfaces stay missed (GP_G10a, GP_G10b), and one of the volumes: FreeCAD's plain integration is 2.1e-6 off for the stool. Whether the supports that all programs are given are the right ones.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_reshape.py::test_mj3_the_correction_by_two_programs` (5 durum) | external_solver | compliances of ten solids in Netgen and NGSolve against ours, worst | 0.53 % | `docs/foundations/prereg/GP_G10d_judged_by_mechanics.md` |
| `test_rebuild.py::test_rb6_other_programs_take_it` (4 durum) | external_solver | volume of four solids that FreeCAD measures after STEP, worst difference | 3.4e-7 | `docs/foundations/prereg/GP_G10c_solid_of_patches.md` |

## what_is_still_true

After a change of a drawing, a load, a setting or a line of code exactly the results that depend on it are called untrue, and exactly these are calculated again.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.workflow.thread; no confirmed run of toporlogy.core.code_digest; no confirmed run of toporlogy.workflow.part_thread; no result of tests/toporlogy/test_thread.py::test_dt1_random_graphs[0]; no result of tests/toporlogy/test_thread.py::test_dt1_random_graphs[1]; no result of tests/toporlogy/test_thread.py::test_dt1_random_graphs[2]; no result of tests/toporlogy/test_thread.py::test_dt1_random_graphs[3]; no result of tests/toporlogy/test_part_thread.py::test_pt1_pt3_ten_changes; no result of tests/toporlogy/test_thread.py::test_dt7_damage

- **Denklem:** key(step) = SHA-256(digests of its inputs, digest of its code and of every module that it imports) (`docs/foundations/prereg/GP_G14a_thread.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** A step depends on its inputs and on the code that it imports, and on nothing else. (`code_seen_by_its_text`)
- **Kod:** `toporlogy.workflow.thread`, `toporlogy.core.code_digest`, `toporlogy.workflow.part_thread`
- **Gösterildiği yer:** steps that are functions of Python with inputs that can be written down
- **Göstermediği:** Environment variables, the clock, programs outside of Python and files that a step opens by itself are not seen. The digests are no protection against deceit.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_thread.py::test_dt1_random_graphs` (4 durum) | analytic | changes in 40 random graphs after which a wrong step was called true or untrue, of 400 | 0 | `docs/foundations/prereg/GP_G14a_thread.md` |
| `test_part_thread.py::test_pt1_pt3_ten_changes` | internal_oracle | ten changes of a CAD part, its file, its loads and the code: reports that differ from a fresh run | 0 | `docs/foundations/prereg/GP_G14b_part_thread.md` |
| `test_thread.py::test_dt7_damage` | analytic | damaged entries of the store that were not noticed, of 30 | 0 | `docs/foundations/prereg/GP_G14a_thread.md` |

## parts_within_their_tolerances

The share of parts that miss a limit because of their tolerances is given with an exact interval, and a design with a margin from the first-order spread keeps its limit on fresh parts.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.workflow.tolerances; no confirmed run of toporlogy.core.limits_and_fits; no confirmed run of toporlogy.workflow.part_study; no result of tests/toporlogy/test_tolerances.py::test_tl2_a_stack_in_a_gap[uniform]; no result of tests/toporlogy/test_tolerances.py::test_tl2_a_stack_in_a_gap[normal]; no result of tests/toporlogy/test_tolerances.py::test_tl3_a_bolt_that_does_not_go_in; no result of tests/toporlogy/test_makeable.py::test_mk5_the_robust_one_stays_good

- **Denklem:** p = P(g(d) > 0), d within its zones; interval of Clopper and Pearson; sigma^2 = sum((dg/dd_i sigma_i)^2) (`docs/foundations/prereg/GP_G12c_makeable.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** The random numbers have the distributions that they were given. (`known_distributions`) The material is linear elastic. (`linear_elastic`) The part moves so little that equilibrium can be written for its shape as drawn. (`small_displacements`) OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`)
- **Kod:** `toporlogy.workflow.tolerances`, `toporlogy.core.limits_and_fits`, `toporlogy.workflow.part_study`
- **Gösterildiği yer:** dimensions with zones and distributions that somebody gives
- **Göstermediği:** No shop was asked for its distributions. The nominal optimum was expected to fail in a fifth of the parts and failed in an eighth (GP_G12c).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_tolerances.py::test_tl2_a_stack_in_a_gap` (2 durum) | analytic | samples of a stack of four parts whose interval holds the exact probability, of 40, at least | 35 | `docs/foundations/prereg/GP_G12a_tolerances.md` |
| `test_tolerances.py::test_tl3_a_bolt_that_does_not_go_in` | analytic | bolt in a hole beside its place: exact probability in the interval of 400 parts drawn by the kernel | inside | `docs/foundations/prereg/GP_G12a_tolerances.md` |
| `test_makeable.py::test_mk5_the_robust_one_stays_good` | internal_oracle | parts of the design with a margin that break the limit, of 48 (without a margin: 6) | 0 | `docs/foundations/prereg/GP_G12c_makeable.md` |

## final_parts_by_another_program

Five optimizations that begin and end with a CAD document (bracket, stiffened panel, sandwich, printed arm, spring clip) have a final part whose displacements, frequencies, buckling load, force and sound another program finds again on its own mesh of the CAD file.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.execution.second_opinion; no confirmed run of toporlogy.workflow.part_study; no confirmed run of toporlogy.workflow.mixed; no confirmed run of toporlogy.workflow.reshape; no confirmed run of toporlogy.cad.freecad; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d1_satellite_bracket-A10]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d1_satellite_bracket-A11]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d4_stiffened_panel-P10]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d4_stiffened_panel-P11]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d5_quiet_sandwich-Q9]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d7_topology-T8]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d7_topology-T9]; no result of tests/toporlogy/test_geometry_demonstrators.py::test_gd3_target[d8_robust_clip-R9]

- **Denklem:** u, f, F_crit, F(delta), TL of the STEP file alone (`docs/foundations/prereg/GP_G17_demonstrators.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance. (`kernel_of_opencascade`) The material is linear elastic. (`linear_elastic`) The part has exactly the shape of the drawing, and the loads act exactly where the file puts them. (`perfect_shape`)
- **Kod:** `toporlogy.execution.second_opinion`, `toporlogy.workflow.part_study`, `toporlogy.workflow.mixed`, `toporlogy.workflow.reshape`, `toporlogy.cad.freecad`
- **Gösterildiği yer:** the five demonstrators D1, D4, D5, D7 and D8 at their full size
- **Göstermediği:** None of the parts was built or measured. The other programs share the idealizations: rigid screws, held edges, a load that keeps its direction, plane strain for the sound.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_geometry_demonstrators.py::test_gd3_target` (8 durum) | external_solver | largest difference of these answers of the final parts (the sound: 0.014 dB) | 0.7 % | `docs/foundations/prereg/GP_G17_demonstrators.md` |
