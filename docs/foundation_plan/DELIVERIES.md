# Teslim edilen dilimler

Planın teslim şablonundaki ([DELIVERY_TEMPLATE](plan/03_EXECUTION/DELIVERY_TEMPLATE.md)) alanların her biri bir yerde duruyor; aynı sayıyı iki yere yazmamak için bu sayfa yalnız yerlerini gösterir.

| Alan | Yeri |
|:---|:---|
| Görev, ebeveyn paket, bağımlılıklar | [AUDIT.md](AUDIT.md), her işin başlığında |
| Baz commit, ortam | G0, G1 ve G2'nin ilk bölümü: `4a26224`; G2'nin kalanı ve G3–G6: `579788a` (ikisi de `main`); her dilimin kendi baz commit'i kaydının ilk satırında; ortam [AUDIT.md](AUDIT.md) içinde |
| Problem, başlangıçtaki durum | kayıtta *Need*; [AUDIT.md](AUDIT.md) içinde *Var* ve *Eksik* |
| Model, varsayımlar, birimler | kayıtta *Method*; modülün kendi açıklaması |
| Okunan kaynaklar ve ne kadarının okunduğu | kayıtta ve `src/toporlogy/references`; okunmayan kaynak "record level" diye yazılı |
| Eşik, metrik, falsifier | kayıtta *Checks* ve *Falsifiers*, ilk koşudan önceki commit'te |
| Değişen API | [CHANGES.md](CHANGES.md) |
| Testler ve ham log | aşağıdaki tablo; komut `python -m pytest TEST -q` |
| Analitik, MMS, bağımsız kod, deney ayrı ayrı | kayıtta *Result*; [katalog](../vv_katalog.md) içinde her satırın türü. ölçümle karşılaştırılan tek dilim FD_L03_compression |
| Ağ, adım ve iterasyon yakınsaması | kayıtta *Result* |
| Türevler | bu dalda yeni tasarım türevi yok; `V01` listesindeki türevler değişmedi |
| Süre, bellek | kayıtta *Time*, ölçüldüyse |
| Kalan xfail ve NOT VERIFIED | [kütük](../vv_kutugu.md), kapananlar [vv_kapanan](../vv_kapanan.md), kapı değerlendirmeleri [G0](gates/G0.md), [G1](gates/G1.md), [G2](gates/G2.md), [G3](gates/G3.md), [G4](gates/G4.md), [G5](gates/G5.md), [G6](gates/G6.md) |
| İddialar, risk haritası, uyumluluk | [vv_iddialar](../vv_iddialar.md), [vv_risk_kapsam](../vv_risk_kapsam.md), [vv_katalog](../vv_katalog.md) |
| Karar ve kalan işler | aşağıdaki tablo; [AUDIT.md](AUDIT.md) içinde *Eksik* |
| Gözden geçiren | atanmadı; kararı depo sahibi verir |

İlk commit, sınırların ve testlerin ilk koşudan önce yazıldığı commit; ikincisi sonucun yazıldığı. "Kaçan" sütunu teslim günündeki durumdur: bu testler ön kayıttaki sınırı tutturamadı. Hepsi 31 Aralık 2026'da kapandı; nedeni ve bugün yerini neyin tuttuğu [vv_kapanan](../vv_kapanan.md) sayfasında.

| Kapı | İş | Kayıt | Önce → sonuç | İlk koşu | Testler | Kaçan | Karar |
|:---|:---|:---|:---|:---|:---|:---|:---|
| G0 | V01 | [FD_V01_audit](../foundations/prereg/FD_V01_audit.md) | `9212d58` → `3cfb49b` | [ham kayıt](../olcumler/fd_v01_ilk_kosu.txt) | `test_foundation_plan.py` | — | V01 PASS |
| G2 | M03 | [FD_M03_rubber](../foundations/prereg/FD_M03_rubber.md) | `9910083` → `f2ef464` | [ham kayıt](../olcumler/fd_m03_ilk_kosu.txt) | `test_rubber.py` | `test_ru8_a_pad_pressed_and_sheared_in_ngsolve[H8]`, `test_ru8_a_pad_pressed_and_sheared_in_ngsolve[T11]`, `test_ru11_a_tube_that_flows[Q4-full]` | M03 PASS |
| G2 | S03 | [FD_S03_matrix_free](../foundations/prereg/FD_S03_matrix_free.md) | `bfcdf6a` → `2a3ad5d` | [ham kayıt](../olcumler/fd_s03_ilk_kosu.txt) | `test_matrix_free.py` | `test_mf4_a_bar_of_blocks[5-1000000.0]` | S03 PASS |
| G2 | M07 | [FD_M07_calibration](../foundations/prereg/FD_M07_calibration.md) | `9d435be` → `8b87218` | [ham kayıt](../olcumler/fd_m07_ilk_kosu.txt) | `test_calibration.py` | `test_cl4_error_bars_of_curved_laws[j2]` | M07 PASS |
| G2 | M02 | [FD_M02_directional_yield](../foundations/prereg/FD_M02_directional_yield.md) | `c65227f` → `6fcde3f` | [ham kayıt](../olcumler/fd_m02_ilk_kosu.txt) | `test_directional_yield.py` | — | M02 PASS |
| G0 | V02 | [FD_V02_benchmarks](../foundations/prereg/FD_V02_benchmarks.md) | `72b3810` → `a4954ab` | [ham kayıt](../olcumler/fd_v02_ilk_kosu.txt) | `test_benchmark_manifests.py` | — | V02 PASS |
| G0 | C01 | [FD_C01_structure](../foundations/prereg/FD_C01_structure.md) | `479bd71` → `b9df60e` | [ham kayıt](../olcumler/fd_c01_ilk_kosu.txt) | `test_structure.py` | `test_c01_1_displacements_as_registered` | C01 PASS |
| G1 | C02 | [FD_C02_elements](../foundations/prereg/FD_C02_elements.md) | `9efbc87` → `a7da2fb` | [ham kayıt](../olcumler/fd_c02_ilk_kosu.txt) | `test_element_checks.py` | `test_c02_2_t3_on_the_registered_meshes[plane stress]`, `test_c02_2_t3_on_the_registered_meshes[plane strain]` | C02 PASS |
| G1 | S01 S02 | [FD_S01_solvers](../foundations/prereg/FD_S01_solvers.md) | `f1808a6` → `88b448a` | [ham kayıt](../olcumler/fd_s01_ilk_kosu.txt) | `test_linear_system.py` | — | S01 PASS; S02 PASS |
| G1 | M01 | [FD_M01_point](../foundations/prereg/FD_M01_point.md) | `f60004b` → `5bde63a` | [ham kayıt](../olcumler/fd_m01_ilk_kosu.txt) | `test_material_point.py` | `test_m01_4_the_registered_path_back`, `test_m01_6_thin_slab` | M01 PASS |
| G1 | C03 | [FD_C03_frames](../foundations/prereg/FD_C03_frames.md) | `3abbe40` → `4a19da7` | [ham kayıt](../olcumler/fd_c03_ilk_kosu.txt) | `test_frame.py` | `test_fr8_frequencies_as_registered[2-2]`, `test_fr8_frequencies_as_registered[2-3]`, `test_fr8_frequencies_as_registered[3-2]`, `test_fr8_frequencies_as_registered[3-3]`, `test_c02_2_beams_with_shear_of_the_registered_order[beam tube]`, `test_c02_2_beams_with_shear_of_the_registered_order[beam rectangle]`, `test_c02_2_beams_with_shear_of_the_registered_order[beam in the plane]` | C03 PASS |
| G1 | C03 | [FD_C03_revolution](../foundations/prereg/FD_C03_revolution.md) | `3abbe40` → `4a19da7` | [ham kayıt](../olcumler/fd_c03_ilk_kosu.txt) | `test_axisymmetric.py` | — | C03 PASS |
| G1 | T01 | [FD_T01_linear_parts](../foundations/prereg/FD_T01_linear_parts.md) | `5af00df` → `900dea6` | [ham kayıt](../olcumler/fd_t01_ilk_kosu.txt) | `test_sections.py` | `test_tl6_membrane_von_mises_in_the_corner` | T01 PASS |
| G1 | V03 | [FD_V03_other_program](../foundations/prereg/FD_V03_other_program.md) | `c61f5df` → `542bc1d` | [ham kayıt](../olcumler/fd_v03_ilk_kosu.txt) | `test_crosscheck.py` | `test_op2_cells_that_are_not_the_same[stress]`, `test_op5_frequencies[T4-1e-05]` | V03 PASS |
| G1 | V04 | [FD_V04_measured_data](../foundations/prereg/FD_V04_measured_data.md) | `edf3274` → `90e9f66` | [ham kayıt](../olcumler/fd_v04_ilk_kosu.txt) | `test_datasets.py` | — | V04 PASS |
| G2 | T02 | [FD_T02_nonlinear_parts](../foundations/prereg/FD_T02_nonlinear_parts.md) | `6533097` → `108b592` | [ham kayıt](../olcumler/fd_t02_ilk_kosu.txt) | `test_part_history.py` | `test_nh2_newton_converges_quadratically` | T02 PASS |
| G2 | S04 | [FD_S04_limit_loads](../foundations/prereg/FD_S04_limit_loads.md) | `316910c` → `108b592` | [ham kayıt](../olcumler/fd_s04_ilk_kosu.txt) | `test_limit_loads.py` | — | S04 PASS |
| G2 | T05 | [FD_T05_stability](../foundations/prereg/FD_T05_stability.md) | `554645f` → `b5ad0e3` | [ham kayıt](../olcumler/fd_t05_ilk_kosu.txt) | `test_stability.py` | `test_bk7_on_the_registered_mesh`, `test_bk10_the_same_cells_in_calculix[Q4]` | T05 PASS |
| G2 | F01 | [FD_F01_failure_limits](../foundations/prereg/FD_F01_failure_limits.md) | `10a0264` → `8929e6d` | [ham kayıt](../olcumler/fd_f01_ilk_kosu.txt) | `test_failure_limits.py` | — | F01 PASS |
| G2 | T06 | [FD_T06_crooked_parts](../foundations/prereg/FD_T06_crooked_parts.md) | `bf5b7ee` → `acde93b` | [ham kayıt](../olcumler/fd_t06_ilk_kosu.txt) | `test_crooked_parts.py` | — | T06 PASS |
| G2 | C08 | [FD_C08_results](../foundations/prereg/FD_C08_results.md) | `988b4c0` → `4386fbd` | [ham kayıt](../olcumler/fd_c08_ilk_kosu.txt) | `test_result_files.py` | — | C08 PASS |
| G2 | S04 T06 | [FD_S04_beyond](../foundations/prereg/FD_S04_beyond.md) | `67444dd` → `02d50d7` | [ham kayıt](../olcumler/fd_s04b_ilk_kosu.txt) | `test_beyond.py` | `test_bl8_the_point_after_the_branch`, `test_bl8_the_largest_load_with_one_half_wave` | S04 PASS; T06 PASS |
| G2 | F02 | [FD_F02_notches](../foundations/prereg/FD_F02_notches.md) | `7a61740` → `38682e7` | [ham kayıt](../olcumler/fd_f02_ilk_kosu.txt) | `test_notches.py` | `test_nt5_an_elliptic_hole[28-0.03]` | F02 PASS |
| G2 | M06 | [FD_M06_records](../foundations/prereg/FD_M06_records.md) | `1676c42` → `b330a2f` | [ham kayıt](../olcumler/fd_m06_ilk_kosu.txt) | `test_material_records.py` | `test_mr18_the_same_part[1e-12]` | M06 PASS |
| G2 | H01 | [FD_H01_heat](../foundations/prereg/FD_H01_heat.md) | `05b457b` → `3f079a4` | [ham kayıt](../olcumler/fd_h01_ilk_kosu.txt) | `test_heat_in_time.py` | `test_hl1_slab_with_a_table[T6]`, `test_hl13_the_hottest_moment[2.0-2000.0]` | H01 PASS |
| G2 | H02 | [FD_H02_thermal_stress](../foundations/prereg/FD_H02_thermal_stress.md) | `0410b4f` → `719aca6` | [ham kayıt](../olcumler/fd_h02_ilk_kosu.txt) | `test_thermal_stress.py` | — | H02 PASS |
| G2 | F03 | [FD_F03_life](../foundations/prereg/FD_F03_life.md) | `6d42172` → `f5c07af` | [ham kayıt](../olcumler/fd_f03_ilk_kosu.txt) | `test_part_life.py` | `test_lp9_a_hole` | F03 PASS |
| G2 | C05 | [FD_C05_cad_meshes](../foundations/prereg/FD_C05_cad_meshes.md) | `f55e848` → `5e85914` | [ham kayıt](../olcumler/fd_c05_ilk_kosu.txt) | `test_cad_meshes.py` | `test_cm2_straight_cells[octant]`, `test_cm8_a_hollow_sphere[2.0-limits0]` | C05 PASS |
| G0 | V01 | [FD_V01b_assumptions_and_sources](../foundations/prereg/FD_V01b_assumptions_and_sources.md) | `37eca4d` → `bdd22a3` | [ham kayıt](../olcumler/fd_v01b_ilk_kosu.txt) | `test_assumptions.py` | — | V01 PASS |
| G2 | M05 | [FD_M05_large_plasticity_and_transfer](../foundations/prereg/FD_M05_large_plasticity_and_transfer.md) | `cb127f2` → `15457d6` | [ham kayıt](../olcumler/fd_m05_ilk_kosu.txt) | — | `test_ts5_settling_of_two_cells_across` | M05 PASS |
| G2 | C06 | [FD_C06_goals_degrees_histories](../foundations/prereg/FD_C06_goals_degrees_histories.md) | `c1ba9c6` → `abbea3f` | [ham kayıt](../olcumler/fd_c06_ilk_kosu.txt) | — | `test_gq2_estimate_over_true_error[T6-6.0]`, `test_gq2_a_goal_of_two_motions[T6]`, `test_ha1_the_error_beyond_yield[plane strain-back]`, `test_ha1_the_stress_alone_says_too_little[large strains]`, `test_ha2_refined_from_the_start[plane strain]`, `test_gq6_a_thick_tube[motion-T3]`, `test_gq6_a_thick_tube[motion-T6]` | C06 PASS |
| G2 | C04 | [FD_C04_thin_cells](../foundations/prereg/FD_C04_thin_cells.md) | `b877d46` → `90c088c` | [ham kayıt](../olcumler/fd_c04_ilk_kosu.txt) | — | `test_tc1_forces_of_any_constant_stress`, `test_tc1_warped_cells_at_sixteen`, `test_tc2_cantilever_from_10_to_1000[0.3-in]`, `test_tc5_estimated_error[8]`, `test_tc5_estimated_error[16]`, `test_tc6_a_temperature_across_the_wall[1000]`, `test_tc9_more_layers_come_nearer_to_the_series` | C04 PASS |
| G2 | L02 | [FD_L02_layered_walls](../foundations/prereg/FD_L02_layered_walls.md) | `c1d4ae2` → `de41c3a` | [ham kayıt](../olcumler/fd_l02_ilk_kosu.txt) | — | `test_lm2_deflection_of_supported_plates[0/90-4-1]`, `test_lm2_deflection_of_supported_plates[0/90/90/0-4-1]`, `test_lm3_shear_between_plies_from_smooth_stresses`, `test_lm5_shear_between_angle_plies_from_smooth_stresses[angles0]`, `test_lm5_shear_between_angle_plies_from_smooth_stresses[angles1]`, `test_lm7_mean_of_the_smooth_stress` | L02 PASS |
| G2 | F05 | [FD_F05_cracks](../foundations/prereg/FD_F05_cracks.md) | `306e8f3` → `533142a` | [ham kayıt](../olcumler/fd_f05_ilk_kosu.txt) | — | — | F05 PASS |
| G2 | T06 | [FD_T06b_shells_shapes_stresses](../foundations/prereg/FD_T06b_shells_shapes_stresses.md) | `58d56b8` → `c196eaa` | [ham kayıt](../olcumler/fd_t06b_ilk_kosu.txt) | — | — | T06 PASS |
| G3 | C07 | [FD_C07_interface_map](../foundations/prereg/FD_C07_interface_map.md) | `29137ec` → `372e445` | [ham kayıt](../olcumler/fd_c07_ilk_kosu.txt) | — | — | C07 PASS |
| G3 | D01 | [FD_D01_common_dynamics](../foundations/prereg/FD_D01_common_dynamics.md) | `372e445` → `bdc7738` | [ham kayıt](../olcumler/fd_d01_ilk_kosu.txt) | — | — | D01 PASS |
| G3 | D02 | [FD_D02_component_modes](../foundations/prereg/FD_D02_component_modes.md) | `8403022` → `da269d7` | [ham kayıt](../olcumler/fd_d02_ilk_kosu.txt) | — | `test_cb4_the_band`, `test_cb8_two_dampings[twice]` | D02 PASS |
| G3 | T03 | [FD_T03_contact](../foundations/prereg/FD_T03_contact.md) | `a6d2713` → `216cad7` | [ham kayıt](../olcumler/fd_t03_ilk_kosu.txt) | — | `test_tf8_friction_in_space[H8-True]`, `test_tf8_friction_in_space[T10-True]` | T03 PASS |
| G3 | T04 | [FD_T04_connections](../foundations/prereg/FD_T04_connections.md) | `a6d2713` → `216cad7` | [ham kayıt](../olcumler/fd_t04_ilk_kosu.txt) | — | `test_bj2_without_contact[1e-08]` | T04 PASS |
| G3 | S07 | [FD_S07_adjoint_of_parts](../foundations/prereg/FD_S07_adjoint_of_parts.md) | `a19e2d9` → `86b4275` | [ham kayıt](../olcumler/fd_s07_ilk_kosu.txt) | — | — | S07 PASS |
| G3 | T07 | [FD_T07_life_from_states](../foundations/prereg/FD_T07_life_from_states.md) | `86b4275` → `cc61bae` | [ham kayıt](../olcumler/fd_t07_ilk_kosu.txt) | — | — | T07 PASS |
| G3 | V05 | [FD_V05_error_budget](../foundations/prereg/FD_V05_error_budget.md) | `cc61bae` → `3c45d66` | [ham kayıt](../olcumler/fd_v05_ilk_kosu.txt) | — | — | V05 PASS |
| G3 | V06 | [FD_V06_scatter](../foundations/prereg/FD_V06_scatter.md) | `a02fda3` → `660cb12` | [ham kayıt](../olcumler/fd_v06_ilk_kosu.txt) | — | `test_up4_draws_and_seeds[50]` | V06 PASS |
| G3 | M08 | [FD_M08_effective_cells](../foundations/prereg/FD_M08_effective_cells.md) | `b337b2e` → `369907a` | [ham kayıt](../olcumler/fd_m08_ilk_kosu.txt) | — | `test_rv9_the_scatter_falls[sizes0-12]` | M08 PASS |
| G3 | S06 | [FD_S06_ladder](../foundations/prereg/FD_S06_ladder.md) | `8d5b617` → `352f4df` | [ham kayıt](../olcumler/fd_s06_ilk_kosu.txt) | — | — | S06 PASS |
| G3 | F06 | [FD_F06_crack_growth](../foundations/prereg/FD_F06_crack_growth.md) | `a977d92` → `b17678a` | [ham kayıt](../olcumler/fd_f06_ilk_kosu.txt) | — | `test_cg5_one_overload[False]` | F06 PASS |
| G3 | F07 | [FD_F07_breaking](../foundations/prereg/FD_F07_breaking.md) | `fbbed35` → `41c11b6` | [ham kayıt](../olcumler/fd_f07_ilk_kosu.txt) | — | — | F07 PASS |
| G3 | D06 | [FD_D06_modal_test](../foundations/prereg/FD_D06_modal_test.md) | `0425ceb` → `2676788` | [ham kayıt](../olcumler/fd_d06_ilk_kosu.txt) | — | — | D06 PASS |
| G3 | D04 | [FD_D04_motion](../foundations/prereg/FD_D04_motion.md) | `8501d7a` → `0612db8` | [ham kayıt](../olcumler/fd_d04_ilk_kosu.txt) | — | — | D04 PASS |
| G1 | T01 | [FD_T01_held_edges](../foundations/prereg/FD_T01_held_edges.md) | `0f57665` → `a35a2d8` | [ham kayıt](../olcumler/fd_t01_kenar_ilk_kosu.txt) | — | — | T01 PASS |
| G3 | T03 | [FD_T03_far_sliding](../foundations/prereg/FD_T03_far_sliding.md) | `88d62fe` → `a35a2d8` | [ham kayıt](../olcumler/fd_t03_uzak_ilk_kosu.txt) | — | `test_fs4_the_force_along_the_wave[24]` | T03 PASS |
| G3 | L05 | [FD_L05_ply_fatigue](../foundations/prereg/FD_L05_ply_fatigue.md) | `0bfb0a1` → `db1db55` | [ham kayıt](../olcumler/fd_l05_ilk_kosu.txt) | — | — | L05 PASS |
| G3 | L04 | [FD_L04_sandwich_beam](../foundations/prereg/FD_L04_sandwich_beam.md) | `d846c04` → `2bb4070` | [ham kayıt](../olcumler/fd_l04_ilk_kosu.txt) | — | `test_sb3_a_core_with_holes[200.0-4]` | L04 PASS |
| G3 | L03 | [FD_L03_compression](../foundations/prereg/FD_L03_compression.md) | `e01065d` → `ad17a5f` | [ham kayıt](../olcumler/fd_l03a_ilk_kosu.txt) | — | `test_hc3_twice_the_length`, `test_hc5_the_laminate_without_a_hole`, `test_hc6_four_holes[25.4]`, `test_hc8_four_holes_with_the_energy_of_slit_tests[6.4]` | L03 PASS |
| G3 | L03 | [FD_L03_layers](../foundations/prereg/FD_L03_layers.md) | `1ce4884` → `ad17a5f` | [ham kayıt](../olcumler/fd_l03b_ilk_kosu.txt) | — | `test_ld3_stiffness_between_cracks[0.25-0.25]`, `test_ld7_strength_and_energy_with_the_size_of_the_cells` | L03 PASS |
| G4 | A01 A02 A03 | [FD_A01_sound](../foundations/prereg/FD_A01_sound.md) | `fd6be14` → `7ea748f` | [ham kayıt](../olcumler/fd_a01_ilk_kosu.txt) | — | — | A01 PASS; A02 PASS; A03 PASS |
| G4 | A04 A05 H05 | [FD_A04_wet_structures](../foundations/prereg/FD_A04_wet_structures.md) | `6fd6afc` → `7ea748f` | [ham kayıt](../olcumler/fd_a04_ilk_kosu.txt) | — | `test_va13_energy_of_a_very_stiff_slab`, `test_va13_the_front_half_a_metre_away`, `test_va13_order_for_a_push_at_once` | A04 PASS; A05 PASS; H05 PASS |
| G4 | E01 E02 E06 | [FD_E01_section](../foundations/prereg/FD_E01_section.md) | `b9ad0ac` → `7af4cd8` | [ham kayıt](../olcumler/fd_e01_ilk_kosu.txt) | — | `test_se16_a_fit_with_three_decays` | E01 PASS; E02 PASS; E06 PASS |
| G4 | E03 E04 E05 E06 | [FD_E03_wings](../foundations/prereg/FD_E03_wings.md) | `fe02db2` → `7af4cd8` | [ham kayıt](../olcumler/fd_e03_ilk_kosu.txt) | — | `test_ws2_rectangles_against_the_lifting_line[10.0-0.03]`, `test_ws2_drag_of_rectangles`, `test_wf2_two_lattices`, `test_wf5_the_flutter_frequency` | E03 PASS; E04 PASS; E05 PASS; E06 PASS |
| G4 | H03 | [FD_H03_radiation](../foundations/prereg/FD_H03_radiation.md) | `ac9386b` → `beb386b` | [ham kayıt](../olcumler/fd_h03_ilk_kosu.txt) | — | — | H03 PASS |
| G4 | H04 | [FD_H04_self_heating](../foundations/prereg/FD_H04_self_heating.md) | `528c7b7` → `beb386b` | [ham kayıt](../olcumler/fd_h04_ilk_kosu.txt) | — | `test_tm4_early_and_thickness`, `test_tm9_made_up_solution[Q9-3]`, `test_tm9_made_up_solution[T6-3]` | H04 PASS |
| G4 | L06 | [FD_L06_heated_laminates](../foundations/prereg/FD_L06_heated_laminates.md) | `2d6c3cc` → `beb386b` | [ham kayıt](../olcumler/fd_l06_ilk_kosu.txt) | — | `test_lp5_layered_solid` | L06 PASS |
| G5 | O01 | [FD_O01_responses](../foundations/prereg/FD_O01_responses.md) | `bb529ed` → `60bd97a` | [ham kayıt](../olcumler/fd_o01_ilk_kosu.txt) | — | `test_rc1_energy_as_registered` | O01 PASS |
| G5 | O07 | [FD_O07_optimality](../foundations/prereg/FD_O07_optimality.md) | `f8b5253` → `60bd97a` | [ham kayıt](../olcumler/fd_o07_ilk_kosu.txt) | — | `test_op1_an_exact_optimum[oc]`, `test_op1_an_exact_optimum[simpl]`, `test_op8_a_front_with_mma`, `test_op9_no_unit` | O07 PASS |
| G5 | O06 | [FD_O06_reliability](../foundations/prereg/FD_O06_reliability.md) | `8cc60ff` → `60bd97a` | [ham kayıt](../olcumler/fd_o06_ilk_kosu.txt) | — | `test_rb9_each_is_best_in_its_own_measure` | O06 PASS |
| G5 | O02 | [FD_O02_shape_and_sizes](../foundations/prereg/FD_O02_shape_and_sizes.md) | `93e4523` → `60bd97a` | [ham kayıt](../olcumler/fd_o02_ilk_kosu.txt) | — | `test_sh4_the_hole_of_even_stress[SH4]`, `test_sh4_the_hole_of_even_stress[SH4b]`, `test_sh5_lame[SH5-inner]`, `test_sh5_lame[SH5b-outer]`, `test_sh5_lame[SH5b-inner]` | O02 PASS |
| G5 | O03 | [FD_O03_black_and_white](../foundations/prereg/FD_O03_black_and_white.md) | `59c895c` → `ebc6fab` | [ham kayıt](../olcumler/fd_o03_ilk_kosu.txt) | — | `test_bw6_in_space[walls]` | O03 PASS |
| G5 | H06 | [FD_H06_heat_as_a_limit](../foundations/prereg/FD_H06_heat_as_a_limit.md) | `c932801` → `16a9091` | [ham kayıt](../olcumler/fd_h06_ilk_kosu.txt) | — | `test_tr4_against_the_other_solvers[1-0.5]`, `test_tr4_against_the_other_solvers[2-0.5]`, `test_tr6_the_returned_bracket_by_other_solvers[factor-0.05]` | H06 PASS |
| G5 | A06 | [FD_A06_sound_of_a_design](../foundations/prereg/FD_A06_sound_of_a_design.md) | `09060a9` → `deb2dab` | [ham kayıt](../olcumler/fd_a06_ilk_kosu.txt) | — | `test_sp9_light_quiet_and_stiff[mass]` | A06 PASS |
| G5 | E07 | [FD_E07_wings_as_a_design](../foundations/prereg/FD_E07_wings_as_a_design.md) | `71776d4` → `99bc0f2` | [ham kayıt](../olcumler/fd_e07_ilk_kosu.txt) | — | — | E07 PASS |
| G5 | O04 | [FD_O04_limit_states](../foundations/prereg/FD_O04_limit_states.md) | `99bc0f2` → `d7c3e35` | [ham kayıt](../olcumler/fd_o04_ilk_kosu.txt) | — | `test_ls1_a_third_each_time`, `test_ls9_with_their_real_widths_in_calculix[one]` | O04 PASS |
| G5 | O05 | [FD_O05_audit](../foundations/prereg/FD_O05_audit.md) | `99bc0f2` → `d7c3e35` | [ham kayıt](../olcumler/fd_o05_ilk_kosu.txt) | — | `test_ma3_beside_the_stiffest_bracket` | O05 PASS |
| G6 | V08 | [FD_V08_demonstrators](../foundations/prereg/FD_V08_demonstrators.md) | `2d12b7d` → `a602be4` | [ham kayıt](../olcumler/fd_v08_ilk_kosu.txt) | — | — | V08 PASS |

Kabul ölçütü karşılanan işler (84 / 84): V01, C01, V02, C02, C03, M01, S01, S02, T01, V03, V04, C04, C05, C06, C08, M02, M03, M04, M06, F01, F02, F03, F05, H01, L01, L02, M07, S03, S04, M05, S05, T02, H02, T05, T06, C07, D01, D02, D03, D05, D06, F04, F06, F07, L03, L04, L05, M08, S06, S07, T03, D04, T04, T07, V05, V06, A01, A02, A03, A04, A05, E01, E02, E03, E04, E05, E06, H03, H04, H05, L06, A06, D07, H06, O01, E07, O02, O03, O04, O05, O06, O07, V07, V08. Bunların bir bölümü bu daldan önce de karşılanıyordu; hangisi olduğu [AUDIT.md](AUDIT.md) içinde.
