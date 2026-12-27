# Teslim edilen dilimler

Planın teslim şablonundaki ([DELIVERY_TEMPLATE](plan/03_EXECUTION/DELIVERY_TEMPLATE.md)) alanların her biri bir yerde duruyor; aynı sayıyı iki yere yazmamak için bu sayfa yalnız yerlerini gösterir.

| Alan | Yeri |
|:---|:---|
| Görev, ebeveyn paket, bağımlılıklar | [AUDIT.md](AUDIT.md), her işin başlığında |
| Baz commit, ortam | bütün dal: `4a26224` (`main`); her dilimin kendi baz commit'i kaydının ilk satırında; ortam [AUDIT.md](AUDIT.md) içinde |
| Problem, başlangıçtaki durum | kayıtta *Need*; [AUDIT.md](AUDIT.md) içinde *Var* ve *Eksik* |
| Model, varsayımlar, birimler | kayıtta *Method*; modülün kendi açıklaması |
| Okunan kaynaklar ve ne kadarının okunduğu | kayıtta ve `src/toporlogy/references`; okunmayan kaynak "record level" diye yazılı |
| Eşik, metrik, falsifier | kayıtta *Checks* ve *Falsifiers*, ilk koşudan önceki commit'te |
| Değişen API | [CHANGES.md](CHANGES.md) |
| Testler ve ham log | aşağıdaki tablo; komut `python -m pytest TEST -q` |
| Analitik, MMS, bağımsız kod, deney ayrı ayrı | kayıtta *Result*; [katalog](../vv_katalog.md) içinde her satırın türü. Bu dalda deney verisi yok |
| Ağ, adım ve iterasyon yakınsaması | kayıtta *Result* |
| Türevler | bu dalda yeni tasarım türevi yok; `V01` listesindeki türevler değişmedi |
| Süre, bellek | kayıtta *Time*, ölçüldüyse |
| Kalan xfail ve NOT VERIFIED | [kütük](../vv_kutugu.md), kapı değerlendirmeleri [G0](gates/G0.md), [G1](gates/G1.md) |
| İddialar, risk haritası, uyumluluk | [vv_iddialar](../vv_iddialar.md), [vv_risk_kapsam](../vv_risk_kapsam.md), [vv_katalog](../vv_katalog.md) |
| Karar ve kalan işler | aşağıdaki tablo; [AUDIT.md](AUDIT.md) içinde *Eksik* |
| Gözden geçiren | atanmadı; kararı depo sahibi verir |

İlk commit, sınırların ve testlerin ilk koşudan önce yazıldığı commit; ikincisi sonucun yazıldığı. "Kaçan" sütunundaki testler ön kayıttaki sınırı tutturamadı ve kesin beklenen başarısızlık olarak duruyor.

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
| G2 | T06 | [FD_T06_crooked_parts](../foundations/prereg/FD_T06_crooked_parts.md) | `bf5b7ee` → `acde93b` | [ham kayıt](../olcumler/fd_t06_ilk_kosu.txt) | `test_crooked_parts.py` | — | T06 PARTIAL |
| G2 | C08 | [FD_C08_results](../foundations/prereg/FD_C08_results.md) | `988b4c0` → `4386fbd` | [ham kayıt](../olcumler/fd_c08_ilk_kosu.txt) | `test_result_files.py` | — | C08 PASS |
| G2 | S04 T06 | [FD_S04_beyond](../foundations/prereg/FD_S04_beyond.md) | `67444dd` → `02d50d7` | [ham kayıt](../olcumler/fd_s04b_ilk_kosu.txt) | `test_beyond.py` | `test_bl8_the_point_after_the_branch`, `test_bl8_the_largest_load_with_one_half_wave` | S04 PASS; T06 PARTIAL |
| G2 | F02 | [FD_F02_notches](../foundations/prereg/FD_F02_notches.md) | `7a61740` → `38682e7` | [ham kayıt](../olcumler/fd_f02_ilk_kosu.txt) | `test_notches.py` | `test_nt5_an_elliptic_hole[28-0.03]` | F02 PASS |
| G2 | M06 | [FD_M06_records](../foundations/prereg/FD_M06_records.md) | `1676c42` → `b330a2f` | [ham kayıt](../olcumler/fd_m06_ilk_kosu.txt) | `test_material_records.py` | `test_mr18_the_same_part[1e-12]` | M06 PASS |
| G2 | H01 | [FD_H01_heat](../foundations/prereg/FD_H01_heat.md) | `05b457b` → `3f079a4` | [ham kayıt](../olcumler/fd_h01_ilk_kosu.txt) | `test_heat_in_time.py` | `test_hl1_slab_with_a_table[T6]`, `test_hl13_the_hottest_moment[2.0-2000.0]` | H01 PASS |
| G2 | H02 | [FD_H02_thermal_stress](../foundations/prereg/FD_H02_thermal_stress.md) | `0410b4f` → `719aca6` | [ham kayıt](../olcumler/fd_h02_ilk_kosu.txt) | `test_thermal_stress.py` | `test_hq5_warm_column[1e-09]` | H02 PASS |
| G2 | F03 | [FD_F03_life](../foundations/prereg/FD_F03_life.md) | `6d42172` → `f5c07af` | [ham kayıt](../olcumler/fd_f03_ilk_kosu.txt) | `test_part_life.py` | `test_lp9_a_hole` | F03 PASS |
| G2 | C05 | [FD_C05_cad_meshes](../foundations/prereg/FD_C05_cad_meshes.md) | `f55e848` → `5e85914` | [ham kayıt](../olcumler/fd_c05_ilk_kosu.txt) | `test_cad_meshes.py` | `test_cm2_straight_cells[octant]`, `test_cm8_a_hollow_sphere[2.0-limits0]` | C05 PASS |

Kabul ölçütü karşılanan işler (34 / 84): V01, C01, V02, C02, C03, M01, S01, S02, T01, V03, V04, C05, C08, M02, M03, M04, M06, F01, F02, F03, H01, L01, M07, S03, S04, S05, T02, H02, T05, D03, D05, F04, D07, V07. Bunların bir bölümü bu daldan önce de karşılanıyordu; hangisi olduğu [AUDIT.md](AUDIT.md) içinde.
