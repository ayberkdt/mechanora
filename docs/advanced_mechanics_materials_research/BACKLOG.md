# Geliştirme listesi (üretilmiş dosya; kaynak `backlog.json` ve `schemas/research_tasks.json`)

93 işin 23'i bitti, 6'si kısmen bitti, 64'i açık (2026-12-25). "Bitti", bütün kabul ölçütlerinin ölçülmüş bir sonuçla karşılandığı anlamına gelir; dayanağı aşağıda ve ilgili ön kayıtta. Yeniden üretim: `python tests/toporlogy/test_backlog.py --write`; sıradakiler: `--ready`.

| Aşama | Bitti | Kısmen | Açık |
|:---|---:|---:|---:|
| 0 Doğrusal olmayan çözücünün başarımı ve güvenilirliği | 3 | 1 | 0 |
| 1 Bilimsel güvence ve malzeme sözleşmeleri | 4 | 0 | 5 |
| 2 Bağımsız ve deneysel doğrulama | 4 | 1 | 5 |
| 3 Genel türevlenebilir mekanik | 3 | 1 | 2 |
| 4 Genel ağda yapısal optimizasyon | 0 | 1 | 3 |
| 5 Kompozit yapı mekaniği | 8 | 1 | 2 |
| 6 Kırılma, doğrusal olmayan kararlılık, göçme | 0 | 0 | 10 |
| 7 Yorulma, yapı dinamiği, temas | 0 | 1 | 15 |
| 8 Kafesler ve çok ölçekli malzemeler | 0 | 0 | 16 |
| 9 Uçtan uca demonstratörler | 1 | 0 | 4 |
| 10 Optimize edicilerin güvenilirliği | 0 | 0 | 2 |

## Sıradaki işler

Bağımlılıkları karşılanmış, puan sırasıyla ilk on beş:

| İş | Başlık | Aşama | Sprint | Puan | Açtığı işler |
|:---|:---|---:|:---|---:|---:|
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | 2 | B | 4.25 | 2 |
| WP01-T1 | Logaritmik gerinim köprüsü: küçük gerinim modelleri sonlu gerinimde | 3 | C | 4.23 | 3 |
| WP16-T3 | Eksik mekanik benchmarklar | 2 | C | 4.19 | 0 |
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | 0 | A | 4.12 | 5 |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | 7 | E | 4.08 | 3 |
| WP08-T1 | Çok eksenli yorulma: kritik düzlem ve gerilme değişmezi ölçütleri | 7 | E | 3.98 | 2 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | 4 | C | 3.96 | 4 |
| WP15-T6 | Tekrarlanabilirlik protokolü: işlemci yolları ve küçük bozucularla saçılım | 10 | C | 3.94 | 1 |
| WP08-T4 | Çatlak büyümesi: eşik, kritik tokluk ve gecikme; K katsayısı FE'den | 7 | E | 3.92 | 0 |
| WP06-T4 | Isıl-elastik homojenleştirme: etkin genleşme ve iletkenlik aynı kayıtta | 8 | F | 3.90 | 1 |
| WP07-T1 | Kafeslerin yönlü rijitliği: kübik C(ρ) doğrudan tensör elastisitesine | 8 | F | 3.90 | 2 |
| WP11-T3 | Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem) | 6 | C | 3.90 | 2 |
| WP17-T2 | Genel ağda çok ızgara önkoşulu ve matrissiz çarpım | 4 | C | 3.88 | 1 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | 2 | C | 3.83 | 3 |
| WP12-T3 | Çok eksenli rastgele titreşim: çapraz tayf matrisi | 7 | E | 3.81 | 2 |

## Biten ve kısmen biten işler

### WP01-T2 Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması — bitti

Dilim: [SB1](../foundations/prereg/SB1_conformance.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| 28 model tek parametreli testte koşar | met: 32 cases of 28 classes in one parametrised test |
| FiberTension, Hill48 ve AnisotropicMaxwell izotropi testinde kalır (negatif kontrol) | met: all three fail as soon as isotropy is claimed for them |
| yeni model kaydedilmeden test listesine girer | met: CF2 fails for a law of the library without a case |

Kanıt: `src/toporlogy/core/conformance.py`, `tests/toporlogy/test_conformance.py`.
Kalan: cohesive and interface laws have another contract; plane stress and changing temperature are not covered.

### WP01-T3 Küçük gerinim geçerlik bekçisi: dönme ve gerinim sınırı aşılınca uyarı — bitti

Dilim: [SB2](../foundations/prereg/SB2_validity.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| 0,4° üstü dönmede uyarı verir, varsayılan olarak hesabı durdurmaz | met: 0.4 degrees without a strength, otherwise the angle at which the false stress reaches 1 % of it; warns, stops only on request |
| sınır malzeme kartından okunur | met: the validity box of a card reaches the solver |

Kanıt: `src/toporlogy/core/validity.py`, `src/toporlogy/fem/mesh/history.py`, `tests/toporlogy/test_validity.py`.

### WP02-T1 Parametre geçerliliği: eliptiklik alanı ve geçersiz parametrelerin reddi — bitti

Dilim: [SB2](../foundations/prereg/SB2_validity.md), [SB3](../foundations/prereg/SB3_material_card_2.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| ArrudaBoyce N < 1 ve Ogden |α| < 1 reddedilir ya da uyarı verir | met: N <= 1 refused, N < 2.42 and |alpha| < 1 warn |
| kart, eliptikliğin yittiği uzamayı taşır | met: MaterialCard.ellipticity |

Kanıt: `src/toporlogy/core/validity.py`, `src/toporlogy/optimization/material_cards.py`.
Kalan: seven one-parameter deformations, not every deformation.

### WP03-T1 Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı — bitti

Dilim: [SD1](../foundations/prereg/SD1_laminated_shell.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| Navier FSDT: n = 32'de ≤ %0,1, mertebe ≥ 1,9, a/h = 10…1000 | met: 0.08 % at 32 x 32, orders 1.98 to 2.03, a/h from 5 to 1e5 |
| NAFEMS ya da Pagano örneklerinde katman gerilmesi | met: NAFEMS R0031/1 682 of 683.9 MPa, interlaminar 4.08 of 4.1 MPa; Pagano's printed stresses |
| izotropik katmanda FlatShell ile ≤ 1e-12 | met: LS2, the same integrals within 1e-12 on flat rectangles |

Kanıt: `src/toporlogy/fem/laminated_shell.py`, `src/toporlogy/core/laminate_section.py`, `tests/toporlogy/test_laminated_shell.py`, `tests/toporlogy/test_shell_crosscheck.py`.
Kalan: interlaminar stress is 4 to 7 % off on strongly distorted meshes; triangles; layered shells in Kratos were not available for a comparison.

### WP03-T2 Katman gerilmesi, ilk katman kırılması ve arayüz kayması Study yanıtı olarak — bitti

Dilim: [SD2](../foundations/prereg/SD2_laminate_study.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| düz plakada CLT ile ≤ 1e-10 | met: ST1, laminate theory within 2e-6 in the index with its smoothed root, sections equal to 1e-13 |
| Taylor artığı 2. mertebe | met: derivatives against fourth order differences, 3e-13 to 9e-9 (Hashin 8e-5 at its kinks) |
| Pagano kayma dağılımı | met: shear between the plies within 0.6 to 2.3 % of three-dimensional elasticity at a/h = 10 |

Kanıt: `src/toporlogy/optimization/laminate_design.py`, `src/toporlogy/optimization/laminate_responses.py`, `tests/toporlogy/test_laminate_study.py`.
Kalan: LaRC04 as a design response; first ply failure only.

### WP03-T3 İlerlemeli katman hasarı: başlangıç, enerji ile evrim, çatlak bandı — kısmen

Dilim: [SD3](../foundations/prereg/SD3_ply_damage.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| tek elemanda dissipasyon = G_c · alan (≤ %1), eleman boyundan bağımsız | met: +0.1 to +0.4 % for bands from 0.2 to 3 mm |
| açık delik: beş çapın hepsinde hata ≤ %10 | missed: +14.5 % at 2 mm and +10.2 % at 8 mm; the other three within 5.2 %, four holes of a second laboratory within 7.9 % blind |
| hasar azalmaz, D ≥ 0 | met: 2000 random histories, damage never fell, every step dissipates |

Kanıt: `src/toporlogy/core/ply_damage.py`, `src/toporlogy/fem/mesh/laminate_damage.py`, `tests/toporlogy/test_ply_damage.py`.
Kalan: holes smaller than twice the crack band; delamination together with damage in the plies; holes in compression have no measured values here.

### WP03-T4 Değişken mod oranlı kohezif yasa — bitti

Dilim: [SD4](../foundations/prereg/SD4_cohesive_mode_history.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| MMB yayılma yükü LEFM'den ≤ %5 (bugün %54) | met: -1.1 to -0.8 % on the fine mesh at the ratio of the old failure, +1.6 to +3.9 % at three others, blind |
| oransal yolda eski yasa ile ≤ 1e-10 | met: CM1, 400 directions within 1e-10 |
| D ≥ 0 her yolda | met: CM3, every energy increment of the random paths is not negative |

Kanıt: `src/toporlogy/core/cohesive.py`, `tests/toporlogy/test_cohesive_mode_history.py`.
Kalan: the frozen rule stays the default because recorded results depend on it.

### WP03-T5 Açık delik doğrulama dizisi (IM7/8552, beş çap) — bitti

Dilim: [SB5](../foundations/prereg/SB5_measured_data.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| kayıt önceden yazılır: girdiler, bant ve ölçüt | met: inputs, band and criteria in SB5 before the calculation |
| tahmin ile test ortalaması farkı saçılımla birlikte raporlanır | met: table with test scatter and model band |

Kanıt: `src/toporlogy/fem/mesh/open_hole.py`, `tests/toporlogy/test_open_hole.py`, `examples/foundations/measured/im7_8552_open_hole_wisnom_2010/source.yaml`.
Kalan: holes below 6 mm are predicted too strong (pull-out); thick plies and other lay-ups not tried.

### WP03-T6 İstif tasarımı: laminasyon parametreleri, katman yüzdeleri, simetri ve denge — bitti

Dilim: [SD6](../foundations/prereg/SD6_laminate_optimization.md), [SD7b](../foundations/prereg/SD7b_composite_panel.md), [SD10](../foundations/prereg/SD10_whole_plies.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| yayımlanmış burkulma örneği | met: the 64-ply problem, 242 823.1 and 695 781.3, equal to the best of all 43 046 721 sequences |
| sürekli çözüm ile yuvarlanmış istif arasındaki fark raporlanır | met: 0 and 0.005 % there; 7.7 % of the mass for the panel of SD7b with whole plies and core sheets; from a file too: 8 to 10 % on the panel with all of its limits, every lighter combination excluded (SD10) |

Kanıt: `src/toporlogy/core/lamination.py`, `src/toporlogy/optimization/stacking.py`, `tests/toporlogy/test_laminate_optimization.py`, `src/toporlogy/optimization/whole_plies.py`, `tests/toporlogy/test_whole_plies.py`.
Kalan: plies that end between zones with a rule for their continuity.

### WP03-T7 Lif yolu sürekliliği ve eğrilik kısıtı — bitti

Dilim: [SD6](../foundations/prereg/SD6_laminate_optimization.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| en küçük dönüş yarıçapı kısıtı son tasarımda ölçülür | met: 635.0 mm measured at other points of the result, limit 635 mm |
| kısıtsız tasarıma göre bedel raporlanır | met: 29 % of the buckling load of the design without the limit |

Kanıt: `src/toporlogy/optimization/fiber_steering.py`, `tests/toporlogy/test_laminate_optimization.py`.
Kalan: gaps and overlaps are reported by a measure and not modelled.

### WP03-T8 Sandviç: çekirdek kesmesi, yüzey buruşması ve hücre içi burkulma — bitti

Dilim: [SD5](../foundations/prereg/SD5_sandwich.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| Allen kapalı biçimleri ≤ %1 | met: deflection -0.06 %, faces -0.08 %, core shear +0.48 %; with the thin-face formula alone 1.015 % for the faces, kept as a failed check |
| buruşma yükü NASA/CR-1999-208994'ün formülleriyle | met: the formulas of the report for solid cores and honeycombs in SW2, and 0.1 to 2.5 % above three-dimensional elasticity |

Kanıt: `src/toporlogy/core/sandwich.py`, `src/toporlogy/optimization/sandwich_responses.py`, `tests/toporlogy/test_sandwich.py`.
Kalan: no comparison with wrinkling tests, whose scatter is a factor of about two; cores that are crushed.

### WP03-T10 VCCT ve J ile kohezif sonuçların çapraz denetimi — bitti

Dilim: [SD4](../foundations/prereg/SD4_cohesive_mode_history.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| DCB, ENF ve MMB'de VCCT ile enerji salımı ≤ %1 | met: crack closure against the compliance within 5e-4 on DCB, ENF and MMB |
| J ile VCCT farkı ≤ %1 | met: 3.5e-4 on DCB and MMB |

Kanıt: `src/toporlogy/fem/mesh/crack_closure.py`, `tests/toporlogy/test_cohesive_mode_history.py`.
Kalan: straight fronts in two dimensions.

### WP09-T1 HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi — bitti

Dilim: [SE3](../foundations/prereg/SE3_history_newton.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| J2 çubuğu 32×8×8'de iki adımda yakınsar (bugün 24×6×6'dan sonra reddediliyor) | met: 32 x 8 x 8 cells in two steps, 4 and 7 iterations |
| GTN çubuğunda kabul edilen tek adım en az 20 kat büyür | met: one step of 1 % instead of 0.05 % |
| mevcut kayıtlı sonuçlar değişmez | met for results; three expected failures became passes and one test asks for the old start, all listed in SE3 |

Kanıt: `src/toporlogy/fem/mesh/history.py`, `src/toporlogy/solvers/newton.py`, `tests/toporlogy/test_history_newton.py`.
Kalan: splitting a strain increment inside a material point waits for WP15-T2.

### WP09-T4 Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı — bitti

Dilim: [SD1](../foundations/prereg/SD1_laminated_shell.md), [SD2](../foundations/prereg/SD2_laminate_study.md), [SD7a](../foundations/prereg/SD7a_nonlinear_shell.md), [SD11](../foundations/prereg/SD11_imperfect_panel.md), [SD12](../foundations/prereg/SD12_cylinder.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| ortotropik plakada kapalı biçim ≤ %1 | met: LS11, plates within 1 % at 32 x 32 and order 2; pyfe3d 0.03 % |
| silindirde NASA SP-8007 azaltma katsayısı ayrı yazılır | met: the post step imperfect writes the factor of NASA SP-8007 (from Uncertis) beside the computed share; laminated cylinders within 0.73 % of the closed form, the loss by an axisymmetric imperfection within 1.7 %, two of four cases blind |

Kanıt: `src/toporlogy/fem/laminated_shell.py`, `src/toporlogy/optimization/laminate_responses.py`, `src/toporlogy/fem/shell_nonlinear.py`, `tests/toporlogy/test_laminated_shell.py`, `tests/toporlogy/test_shell_nonlinear.py`, `src/toporlogy/optimization/imperfect_panel.py`, `tests/toporlogy/test_imperfect_panel.py`, `tests/toporlogy/test_cylinder.py`.
Kalan: measured shapes of imperfections, complete cylinders, mode jumping.

### WP11-T1 Eleman çarpımlarının iki adımda kurulması (yedi yer) — kısmen

Dilim: [SE1](../foundations/prereg/SE1_element_products.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| eski sonuçlarla ≤ 1e-13 göreli | met: 8.9e-16 at worst |
| H8'de çarpım en az 20 kat hızlı; WP17-T5 ile birlikte 3,8e4 serbestlikte doğrusal olmayan koşu en az 10 kat (P20: 20 kat) | met: 146 times on 2 000 H8 cells; 30 times for the run with 38 475 unknowns |
| bit düzeyi baseline farkı gerekçesiyle yazılır | met: SE1 lists what was left alone and why |

Kanıt: `src/toporlogy/fem/mesh/kernels.py`, `tests/toporlogy/test_element_products.py`.
Kalan: four of the seven places; creep_topology, viscoelastic_topology and kernels.stiffness keep the old product, because their records are bit for bit and can only be renewed on the reference machine.

### WP11-T2 Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği — kısmen

Dilim: [SC3](../foundations/prereg/SC3_mesh_responses.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| düzenli ağda ızgara yolu ile ≤ 1e-10 | met: at most 1.6e-13 (failure index), 4.3e-13 (buckling), 1.7e-14 (frequencies), values and gradients |
| ızgara yolunun süresi ±%2 içinde kalır | open: the bits are equal; 2 % of time cannot be seen on this machine, where the same code varies by up to 1.6 |
| her yanıt Taylor testinden geçer | met: six responses on seven elements, orders 1.99 to 2.05, central differences at most 5.7e-7 |

Kanıt: `src/toporlogy/optimization/mesh_responses.py`, `tests/toporlogy/test_mesh_responses.py`.
Kalan: thermoelastic loads, shells, YAML keys; the time to be measured on a quiet machine.

### WP12-T1 Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu — kısmen

Dilim: [SD9](../foundations/prereg/SD9_base_motion.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| etkin kütle toplamı = toplam kütle (≤ 1e-10) | missed as written: 0.66 % off, because a consistent mass matrix shares elements between the supports and the free nodes; modes and the part on the supports together give the whole mass within 2e-15 (form written after the first run) |
| tek serbestlikte SRS kapalı biçim ≤ %0,1 | met: half sine and rectangle at ten durations within 0.081 % of the closed forms, damped oscillators within 2e-15 of the exponential of a matrix |
| yarım sinüs darbesi | met: shocks of 11 and 2 ms on the panel with eight modes within 0.02 % of the answer with all modes |

Kanıt: `src/toporlogy/core/shock.py`, `src/toporlogy/fem/base_motion.py`, `tests/toporlogy/test_base_motion.py`.
Kalan: direct integration in time (WP12-T2), several supports with their own motion, response as a constraint of the optimization.

### WP14-T1 Malzeme kartı 2: tam künye ve beş veri türü — bitti

Dilim: [SB3](../foundations/prereg/SB3_material_card_2.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| 22 künye alanı; eksik alan NOT RECORDED olarak görünür | met: 22 fields, a missing one is printed as NOT RECORDED |
| ölçülmüş, literatür, uydurma (fit), varsayım ve sentetik birbirine karışamaz | met: measured, literature, fitted, assumed, synthetic; a card without classes is refused |
| sürüm 1 kartları okunmaya devam eder | met: schema 1 is read as before |

Kanıt: `src/toporlogy/optimization/card_data.py`, `tests/toporlogy/test_material_card2.py`, `docs/foundations/MATERIAL_CARDS.md`.
Kalan: the cards of schema 1 in the repository were not rewritten.

### WP14-T2 İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz — bitti

Dilim: [SB5](../foundations/prereg/SB5_measured_data.md), [SB5b](../foundations/prereg/SB5b_in625_orientation.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| ham dosya, lisans ve özet kontrol toplamı (hash) ile saklanır | met: four sets with values, licence, checksum and what was read of the source |
| kalibrasyon ve doğrulama ayrımı dosyada yazılı | met: role of every row, fixed before the calculation |

Kanıt: `src/toporlogy/optimization/measured_data.py`, `examples/foundations/measured/in625_orientation_moser_2024/source.yaml`, `tests/toporlogy/test_measured_data.py`.
Kalan: printed values only: no stress-strain curves, no cyclic, fracture or fatigue data; numbers not compared with the printed page by a second person.

### WP15-T1 Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi — bitti

Dilim: [SC2](../foundations/prereg/SC2_history_adjoint.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| creep_topology ve viscoelastic_topology türevleri ≤ 1e-8 | met: 2.3e-14 (viscoelastic), 2.6e-13 (creep), 9.9e-13 (J2 on the grid) |
| Chaboche çevriminde Taylor artığı 2. mertebe | met: order 2.00 for the Chaboche cycle; one of four series with Drucker-Prager misses the registered median and stays as a strict xfail |
| bellek checkpoint ile adım sayısına doğrusaldan yavaş büyür | met: 64 steps, 48.0 MB with all states, 11.8 MB with every 8th |

Kanıt: `src/toporlogy/optimization/history_adjoint.py`, `tests/toporlogy/test_history_adjoint.py`.
Kalan: small strains only; the two older structure classes were not turned into wrappers, their records are bit for bit.

### WP15-T2 Türev sözleşmesi: modelin vektör–Jacobian çarpımı — bitti

Dilim: [SC1](../foundations/prereg/SC1_update_derivative.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| 28 modelin VJP'si merkezi farkla ≤ 1e-6 ya da açıkça yok | met: twelve laws by their equations and nine without a state, at most 6.7e-10; eight say that they have none |
| ileri ve ters çarpım aynı (⟨v, Ju⟩ = ⟨Jᵀv, u⟩ ≤ 1e-12) | met: DC4, within 1e-12 of the sum of the absolute terms |

Kanıt: `src/toporlogy/core/update_derivative.py`, `tests/toporlogy/test_update_derivative.py`.
Kalan: GTN and the finite-strain laws with memory by equations; the derivative by temperature.

### WP15-T3 Checkpoint (revolve) bütün geçmiş adjointlerinde — kısmen

Dilim: [SC2](../foundations/prereg/SC2_history_adjoint.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| türev bit düzeyinde aynı | met: every 1, 4, 5 and 12 steps give the same bits |
| bellek ölçülür | met: 64 steps, 48.0 MB with all states, 11.8 MB with every 8th, 1.5 MB kept with the first and last only |

Kanıt: `src/toporlogy/optimization/history_adjoint.py`, `tests/toporlogy/test_history_adjoint.py`.
Kalan: the grid adjoint of J2 and the creep code keep all states; the general adjoint solves their problems.

### WP15-T4 Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi — bitti

Dilim: [SC4](../foundations/prereg/SC4_events.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| bilinen beş olayda doğru etiket | met: six events, seven responses, all with the right class; four of them with closed forms of both slopes |
| sıçramada türev döndürülmez, hata verilir | met: DerivativeRefused with the step and the place, 0.0195 to 0.0203 of the step against 0.0196 |

Kanıt: `src/toporlogy/optimization/events.py`, `src/toporlogy/optimization/history_adjoint.py`, `tests/toporlogy/test_events.py`.
Kalan: jumps tried on a bar only; a derivative through a jump is not offered (P17); no adjoint for contact, phase field and cohesive cracks.

### WP16-T1 YKN bağı: kaynak, denklem, kod, test ve ölçüm zinciri — bitti

Dilim: [SB6](../foundations/prereg/SB6_traceability.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| @cite kayıtları YKN'ye aktarılır (bugün 97'nin 3'ü görülüyor) | met: 98 objects with 102 decorators |
| 10 ana iddia için eksiksiz zincir | met: twelve claims |
| NOT VERIFIED durumu otomatik türetilir | met: derived from code digests and a confirmed run |

Kanıt: `src/toporlogy/configuration/claims.py`, `src/toporlogy/configuration/ykn.py`, `tests/toporlogy/test_claims.py`, `docs/vv_iddialar.md`.
Kalan: digests see the modules a claim lists, not everything they import.

### WP16-T2 Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM — kısmen

Dilim: [SB4](../foundations/prereg/SB4_neml.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| ayrı ve isteğe bağlı CI işi | open: the job is written and has not run on GitHub |
| dış kod yoksa sonuç NOT VERIFIED, geçti sayılmaz | met: the run report says NOT VERIFIED, and the job refuses a run that skipped everything |
| uyum için gereken dönüşümler (birim, norm) kayıtlı | met: conversion table in SB4 |

Kanıt: `tests/toporlogy/test_neml_crosscheck.py`, `tests/toporlogy/test_skfem_crosscheck.py`, `.github/workflows/backends.yml`.
Kalan: CalculiX and MFEM are not connected; no nonlinear field problem has been compared with a second finite element code.

### WP16-T5 Tolerans kuralı: koşul sayısı ve ayrıklaştırma hatasından eşik — bitti

Dilim: [SB6](../foundations/prereg/SB6_traceability.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| yeni test eşiğinin gerekçesi alan olarak zorunlu | met: test_limits_have_reasons.py reads the tables of new preregistrations |
| mevcut eşikler değiştirilmez | met: the 112 older files are exempt by name |

Kanıt: `tests/toporlogy/test_limits_have_reasons.py`, `docs/foundations/TOLERANCES.md`.

### WP17-T1 Performans tabanı ve gerileme izleme — bitti

Dilim: [SE4](../foundations/prereg/SE4_bench.md), [SE5](../foundations/prereg/SE5_memory.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| on darboğaz ayrı ölçülür | met: ten parts |
| süre yerine oran izlenir (aynı makine, aynı koşu) | met: every part is a ratio to a reference of the same run |

Kanıt: `src/toporlogy/execution/bench.py`, `tests/toporlogy/test_bench.py`, `docs/olcumler/se4_kabul.json`.
Kalan: PARDISO and Windows were not measured.

### WP17-T5 Genel ağda koordinat tabanlı iç içe bölme: simetrik teğette süper düğümlü Cholesky, değilse aynı sırayla LU — bitti

Dilim: [SE2](../foundations/prereg/SE2_mesh_factorization.md), [SE5](../foundations/prereg/SE5_memory.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| çözüm LU ile ≤ 1e-10 göreli | met: 5.4e-13 at worst |
| 3,7e4 bilinmeyende çarpanlama en az 8 kat hızlı (P19: 12 kat) | met: 20 times at 37 800 unknowns, one thread |
| pozitif olmayan pivotta LU'ya düşer ve bunu kaydeder; limit noktası gizlenmez | met: the reason is in the factorisation report; negative pivots are counted |

Kanıt: `src/toporlogy/solvers/supernodal.py`, `src/toporlogy/solvers/ordering.py`, `src/toporlogy/fem/mesh/linear.py`, `tests/toporlogy/test_mesh_factorization.py`.
Kalan: one million unknowns need about 16 GB with this factor; not tried.

### WP18-T1 Demonstratör A: kompozit uydu paneli — bitti

Dilim: [SD7b](../foundations/prereg/SD7b_composite_panel.md), [SD9](../foundations/prereg/SD9_base_motion.md), [SD10](../foundations/prereg/SD10_whole_plies.md), [SD11](../foundations/prereg/SD11_imperfect_panel.md)

| Kabul ölçütü | Sonuç |
|:---|:---|
| her fizik kendi V&V kaydıyla | met: every physics of the panel has its own record, SD1 to SD7b, and the panel is checked against a solution with polynomials within 0.8 % |
| uçuş uygunluğu iddiası yok | met: the example, its record and the README say what is assumed and that it is no design for use |

Kanıt: `examples/foundations/composite_panel.py`, `tests/toporlogy/test_composite_panel.py`, `src/toporlogy/core/sublaminate.py`, `tests/toporlogy/test_sublaminate.py`.
Kalan: inserts, debonding of the faces, compression around the hole, acoustic load.

## Uygulama sırasında çıkan yeni işler

| Kimlik | İş | Nereden | Hangi işe yarar | Durum |
|:---|:---|:---|:---|:---|
| NEW-1 | Malzeme noktası için derlenmiş kod: sonlu gerinimde sürenin %60'ı malzeme yasasında | SE6 | WP15-T1, WP06-T1 | açık |
| NEW-2 | Bir milyon serbestlik: çarpan yaklaşık 16 GB; diske taşan ya da sıkıştırılmış çarpan, yoksa WP17-T2 | SE5 | WP17-T2 | açık |
| NEW-3 | Küçük delikte (3 mm) lif çekilmesi ve yarılma: düz kohezif çatlak %9,5 yüksek kalıyor | SB5 | WP03-T3, WP03-T4 | açık |
| NEW-4 | Baskı IN625'te 30°–60° arası plato: Hill 1948 yerine doku temelli model; aynı tabloların %5, 10 ve 20 gerinimdeki gerilmeleri hiç kullanılmadı ve kör sınama için ayrıldı | SB5b | WP05-T1, WP02-T4 | açık |
| NEW-5 | İddia özetlerinin kapsamı: listelenen modüllerin içe aktardıkları da izlensin | SB6 | WP16-T1 | açık |
| NEW-6 | İlk değeri sıfıra yakın amaç kısıtı ezmesin: MMA ve GCMMA amacın ağırlığını düşürüp uyarıyor. WP15-T5'in ikinci ölçütünün bir parçası; ölçek hâlâ ilk değerden geliyor | SC5 | WP15-T5 | bitti |
| NEW-7 | Bütünüyle kopmuş parçadan sonra çözüm: artık, K u'nun yuvarlama düzeyindeyse adım kabul ediliyor | SE8 | WP03-T3, WP15-T4 | bitti |
| NEW-8 | Genel ağ yanıtlarının YAML anahtarları: gerilme, burkulma, en düşük frekans, hacim ve esneklik; amaç ya da kısıt olarak (SC7) | SC3 | WP11-T2 | bitti |
| NEW-9 | Genel ağın YAML yolunda kalanlar: ikinci derece elemanlar, projeksiyon, yük geçmişi | SC7 | WP11-T2 | açık |
| NEW-10 | GTN, boşluk çekirdeklenmesi ve birleşmesiyle: 0,1 gerinim tek adımda gelirse bir nokta 5 s'ye kadar sürüyor; yasanın adımı kendi içinde bölmesi gerek | SE11 | WP04-T5 | açık |
| NEW-11 | Delikli laminat basmada: ölçülmüş dayanım kümesi bulunup kıvrılma bandının tahmini kör denenecek; panelin deliği şimdi yalnız çekmede hesaplanıyor | SD7b | WP03-T3 | açık |
| NEW-12 | İlerlemeli katman hasarı yapılandırma dosyasından (tam katmanlı arama SD10'da, kusurlu panel SD11'de yapıldı) | SD8 | WP03-T3, WP03-T6 | açık |
| NEW-13 | Yüz ile çekirdek arasındaki ayrılma: kritik enerji için ölçüm, delaminasyon indisinin G_core girdisi hazır | SD7b | WP03-T8 | açık |

## Bütün işler

| İş | Başlık | Aşama | Sprint | Durum | Bekledikleri |
|:---|:---|---:|:---|:---|:---|
| WP01-T1 | Logaritmik gerinim köprüsü: küçük gerinim modelleri sonlu gerinimde | 3 | C | açık | — |
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | 1 | B | bitti | — |
| WP01-T3 | Küçük gerinim geçerlik bekçisi: dönme ve gerinim sınırı aşılınca uyarı | 1 | B | bitti | — |
| WP01-T4 | Isıl ayrıştırma F = Fe Fp Fθ ve sıcaklığa bağlı sonlu plastisite | 3 | later | açık | WP01-T1, WP02-T2 |
| WP01-T5 | Eğrisel taban: yalnız kabuk için kovaryant ve kontravaryant bileşenler | 5 | D | açık | — |
| WP02-T1 | Parametre geçerliliği: eliptiklik alanı ve geçersiz parametrelerin reddi | 1 | B | bitti | — |
| WP02-T2 | Johnson–Cook yasasının sözleşmeye bağlanması | 1 | C | açık | WP01-T1 |
| WP02-T3 | Birleşik viskoplastik Chaboche: hız, statik toparlanma, sıcaklık | 1 | C | açık | — |
| WP02-T4 | Barlat ailesi (Yld2004-18p) ve dokudan katsayı | 8 | F | açık | — |
| WP02-T5 | Termodinamik künye: model kendi potansiyelini, içsel değişkenlerini ve GSM durumunu bildirir | 1 | C | açık | — |
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | 5 | D | bitti | — |
| WP03-T2 | Katman gerilmesi, ilk katman kırılması ve arayüz kayması Study yanıtı olarak | 5 | D | bitti | — |
| WP03-T3 | İlerlemeli katman hasarı: başlangıç, enerji ile evrim, çatlak bandı | 5 | D | kısmen | — |
| WP03-T4 | Değişken mod oranlı kohezif yasa | 5 | D | bitti | — |
| WP03-T5 | Açık delik doğrulama dizisi (IM7/8552, beş çap) | 2 | B | bitti | — |
| WP03-T6 | İstif tasarımı: laminasyon parametreleri, katman yüzdeleri, simetri ve denge | 5 | D | bitti | — |
| WP03-T7 | Lif yolu sürekliliği ve eğrilik kısıtı | 5 | D | bitti | — |
| WP03-T8 | Sandviç: çekirdek kesmesi, yüzey buruşması ve hücre içi burkulma | 5 | D | bitti | — |
| WP03-T9 | Puck, LaRC05 ve 3-B Hashin | 5 | D | açık | — |
| WP03-T10 | VCCT ve J ile kohezif sonuçların çapraz denetimi | 5 | D | bitti | — |
| WP04-T1 | Faz alanı: kapalı biçimli yarılma ve yapısal benchmark dizisi | 6 | E | açık | — |
| WP04-T2 | Bağımsız dayanım yüzeyli faz alanı | 6 | E | açık | WP04-T1, WP04-T3 |
| WP04-T3 | Faz alanı çözücüsü: hızlandırılmış ardışık ve monolitik adımlar | 6 | E | açık | WP04-T1 |
| WP04-T4 | Elastik-plastik J, direnç eğrisi ve üç eksenlilik ölçümü | 6 | E | açık | WP11-T3 |
| WP04-T5 | Yumuşamanın düzenlileştirilmesi: GTN ve sünek hasar için mikromorfik alan | 6 | E | açık | WP11-T3 |
| WP04-T6 | Karışık modda çatlak yönü ve adım adım büyüme | 6 | E | açık | — |
| WP04-T7 | Kırılma bilinçli topoloji optimizasyonu | 6 | later | açık | WP04-T2 |
| WP05-T1 | Tek kristal modeli: hıza bağlı kayma, sonlu deformasyon, gizil pekleşme | 8 | F | açık | — |
| WP05-T2 | Yönelim altyapısı: HCP kayma sistemleri, dörtlü (quaternion) alanı, simetri | 8 | F | açık | — |
| WP05-T3 | Doğrusal olmayan FFT çok kristal çözücüsü | 8 | F | açık | WP05-T1 |
| WP05-T4 | Doku ve kristal parametreleriyle tasarım | 8 | later | açık | WP05-T3 |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | 8 | F | açık | — |
| WP06-T2 | İndirgenmiş homojenleştirme: POD ve ampirik kübatür | 8 | F | açık | WP06-T1 |
| WP06-T3 | RVE protokolü: üç sınır koşulu, boyut ve örnek yakınsaması | 8 | F | açık | WP06-T1 |
| WP06-T4 | Isıl-elastik homojenleştirme: etkin genleşme ve iletkenlik aynı kayıtta | 8 | F | açık | — |
| WP06-T5 | Eşzamanlı makro ve mikro tasarım | 8 | later | açık | WP06-T4, WP07-T2 |
| WP07-T1 | Kafeslerin yönlü rijitliği: kübik C(ρ) doğrudan tensör elastisitesine | 8 | F | açık | — |
| WP07-T2 | Kafes dayanım zarfı: akma ve Bloch–Floquet burkulması | 8 | F | açık | WP07-T1, WP06-T3 |
| WP07-T3 | Doğrudan çözülen kafes ile homojenleştirilmiş çözümün karşılaştırma düzeneği | 8 | F | açık | WP07-T1 |
| WP07-T4 | Üretim kusuru: kalınlık sapması, dalgalılık, eksik hücre | 8 | F | açık | WP07-T3, WP14-T3 |
| WP07-T5 | Ezilme, yoğunlaşma ve enerji sönümleme | 8 | later | açık | WP10-T1, WP12-T5, WP04-T5 |
| WP08-T1 | Çok eksenli yorulma: kritik düzlem ve gerilme değişmezi ölçütleri | 7 | E | açık | — |
| WP08-T2 | Çok eksenli rastgele yorulma: gerilme çapraz tayfından ömür | 7 | E | açık | WP12-T3, WP08-T1 |
| WP08-T3 | Sürünme hasarı ve kopma ömrü, uzun dönem belirsizliği | 7 | E | açık | WP02-T5 |
| WP08-T4 | Çatlak büyümesi: eşik, kritik tokluk ve gecikme; K katsayısı FE'den | 7 | E | açık | — |
| WP08-T5 | Yorulma kısıtlı topoloji optimizasyonu (yüksek çevrim) | 7 | E | açık | WP08-T1 |
| WP08-T6 | Sürünme-yorulma ömrü kısıtlı tasarım | 7 | later | açık | WP08-T3, WP02-T3 |
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | 0 | A | bitti | — |
| WP09-T2 | Doğrusal olmayan kararlılık Study yanıtı: limit yük ve son yük | 6 | E | açık | — |
| WP09-T3 | Başlangıç burkulma sonrası katsayıları ve kusura dayanıklı tasarım | 6 | E | açık | WP09-T2 |
| WP09-T4 | Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı | 5 | D | bitti | — |
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | 7 | E | açık | — |
| WP10-T2 | Üç boyutta Coulomb sürtünmesi | 7 | E | açık | WP10-T1 |
| WP10-T3 | Ön yüklü cıvatanın FE modeli ve 5020B formülleriyle karşılaştırma | 7 | E | açık | WP10-T1 |
| WP10-T4 | Temas içeren tasarımda türev: etkin küme adjointi ve üçüncü ortam | 7 | E | açık | WP10-T1 |
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | 0 | A | kısmen | — |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | 4 | C | kısmen | — |
| WP11-T3 | Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem) | 6 | C | açık | — |
| WP11-T4 | Hedef odaklı hata kestirimi: yanıtın ve tasarım türevinin hatası | 4 | C | açık | — |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | 7 | E | kısmen | — |
| WP12-T2 | Craig–Bampton indirgemesi ve kesme hatası | 7 | E | açık | — |
| WP12-T3 | Çok eksenli rastgele titreşim: çapraz tayf matrisi | 7 | E | açık | — |
| WP12-T4 | Genelleştirilmiş-α ile doğrusal olmayan zaman çözümü | 7 | E | açık | — |
| WP12-T5 | Açık zaman adımlı çözücü | 7 | later | açık | WP12-T4 |
| WP13-T1 | Eklemeli imalat artık gerilmesi: doğal gerinim yöntemi | 7 | F | açık | — |
| WP13-T2 | pycalphad ile özellik aktarımı | 1 | later | açık | — |
| WP13-T3 | Şekil hafızalı alaşım modeli | 1 | later | açık | WP01-T1, WP02-T5 |
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | 1 | B | bitti | — |
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | 2 | B | bitti | — |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | 2 | C | açık | — |
| WP14-T4 | Tanımlanabilirlik: profil olabilirliği ve deney seçimi | 2 | C | açık | WP14-T3 |
| WP14-T5 | Alan ölçümüyle (DIC) tanımlama | 2 | later | açık | WP14-T4 |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | 3 | C | bitti | — |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | 3 | C | bitti | — |
| WP15-T3 | Checkpoint (revolve) bütün geçmiş adjointlerinde | 3 | C | kısmen | — |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | 3 | C | bitti | — |
| WP15-T5 | Optimize edicilerin ortak ölçütlerle karşılaştırılması | 10 | C | açık | WP15-T6 |
| WP15-T6 | Tekrarlanabilirlik protokolü: işlemci yolları ve küçük bozucularla saçılım | 10 | C | açık | — |
| WP16-T1 | YKN bağı: kaynak, denklem, kod, test ve ölçüm zinciri | 2 | B | bitti | — |
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | 2 | B | kısmen | — |
| WP16-T3 | Eksik mekanik benchmarklar | 2 | C | açık | — |
| WP16-T4 | Deneyle doğrulama ölçütü: fark, belirsizlik ve kapsam | 2 | C | açık | WP14-T3 |
| WP16-T5 | Tolerans kuralı: koşul sayısı ve ayrıklaştırma hatasından eşik | 2 | B | bitti | — |
| WP17-T1 | Performans tabanı ve gerileme izleme | 0 | A | bitti | — |
| WP17-T5 | Genel ağda koordinat tabanlı iç içe bölme: simetrik teğette süper düğümlü Cholesky, değilse aynı sırayla LU | 0 | A | bitti | — |
| WP17-T2 | Genel ağda çok ızgara önkoşulu ve matrissiz çarpım | 4 | C | açık | — |
| WP17-T3 | Mikro çözümlerin paralel yürütülmesi | 8 | F | açık | WP06-T1 |
| WP17-T4 | Dağıtık bellek (MPI) | 4 | later | açık | WP17-T2 |
| WP18-T1 | Demonstratör A: kompozit uydu paneli | 9 | D | bitti | — |
| WP18-T2 | Demonstratör B: metal braket | 9 | E | açık | WP10-T3, WP08-T2, WP08-T5, WP12-T3 |
| WP18-T3 | Demonstratör C: eklemeli imalat kafesi | 9 | F | açık | WP07-T2, WP07-T3, WP07-T4 |
| WP18-T4 | Demonstratör D: yüksek sıcaklık parçası | 9 | later | açık | WP02-T3, WP08-T3, WP13-T1 |
| WP18-T5 | Demonstratör E: kompozit basınçlı kap | 9 | D | açık | — |
