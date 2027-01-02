# Denetim: planın 84 işi ve deponun durumu (üretilmiş dosya)

Kaynak `audit.json` ve `plan/06_BACKLOG/tasks.json`; yeniden üretim `python tests/toporlogy/test_foundation_plan.py --write`. Adı geçen her dosyanın, fonksiyonun, testin ve iddianın var olduğunu bir test denetler; kapıların durumu işlerden hesaplanır, elle yazılmaz.

*Önce*: denetlenen commit `4a26224` (26 Aralık 2026); *şimdi*: bu dal.

| Sınıf | Anlamı | Önce | Şimdi |
|:---|:---|---:|---:|
| MISSING | yok | 18 | 0 |
| PARTIAL | bir bölümü var | 56 | 0 |
| EXISTING_NOT_VERIFIED | var, bağımsız kanıtı yok | 0 | 0 |
| EXISTING_VERIFIED | var ve bağımsız kanıtı var | 10 | 84 |
| NOT_APPLICABLE | bu depoya uygun değil | 0 | 0 |

EXISTING_VERIFIED kapalı biçim, üretilmiş çözüm, yayımlanmış sayı ya da başka bir kodla karşılaştırma demektir; ölçümle doğrulama demek değildir.

## Kapılar

| Kapı | Hedef | Biten iş | Durum |
|:---|:---|---:|:---|
| G0 | denetim, ortak sözleşme, kıyas şeması | 3 / 3 | açık |
| G1 | temel: eleman, çözücü, malzeme noktası, doğrusal parça | 8 / 8 | açık |
| G2 | mekanik doğruluk: doğrusal olmama, burkulma, kabuk, yorulma ve kırılmanın başlangıcı | 24 / 24 | açık |
| G3 | dinamik ve ölçek | 21 / 21 | açık |
| G4 | akustik, aeroelastisite, ısı-yapı bağı | 15 / 15 | açık |
| G5 | tasarım | 11 / 11 | açık |
| G6 | tam doğrulama ve altı gösterim | 2 / 2 | açık |

Önkoşulları bitmiş işler, planın sırasıyla: yok.

## Denetimde koşulan iddialar

Sekiz paketten on iddianın testleri, denetlenen commit'te ve bütün bağımsız kodların kurulu olduğu ortamda (Python 3.11) koşuldu.

| İddia | Paket | Test | Sonuç |
|:---|:---|---:|:---|
| `mesh_elements` | WP01 | 11 | hepsi geçti |
| `large_models` | WP02 | 11 | hepsi geçti |
| `chaboche_update` | WP03 | 5 | hepsi geçti |
| `finite_j2` | WP03 | 4 | hepsi geçti |
| `part_analysis` | WP04 | 12 | hepsi geçti |
| `linear_buckling` | WP04 | 2 | hepsi geçti |
| `laminated_shell` | WP06 | 26 | hepsi geçti |
| `rotating_structures` | WP07 | 4 | hepsi geçti |
| `heat_in_parts` | WP10 | 8 | hepsi geçti |
| `mesh_responses` | WP11 | 14 | hepsi geçti |

## Ortam

| | |
|:---|:---|
| Commit | `4a26224ee376cbd015247e2c32cbe06b39e7c207` (`main`, PR #35 birleştikten sonra) |
| Talimat dosyası | AGENTS.md yok; kurallar README, `docs/mimari_plan.md` ve ön kayıtlarda |
| Dallar ve PR | sunucuda yalnız `main` var; açık PR ve CI sonucu buradan okunamadı: **NOT VERIFIED** |
| Makine | Linux, 2 çekirdek (Xeon 2,1 GHz), 8 GB bellek, GPU yok |
| Python ortamları | 3.13 (NumPy 2.5.3, SciPy 1.18.1, torch 2.16.0) ve desteklenen en eski sürümler: 3.11 (NumPy 1.26.4, SciPy 1.12.0, torch 2.2.2) |
| Bağımsız kodlar | CalculiX 2.21, NGSolve 6.2.2608, scikit-fem 12.0.2, pyfe3d 0.12.3, NEML 1.5.4 |
| Öteki arka uçlar | PARDISO (pypardiso 0.4.7) ve gmsh 5.0.0 var; CUDA yok: **NOT VERIFIED**; Windows'ta bu turda koşulmadı: **NOT VERIFIED** |
| Test takımı | bu denetim için yeniden koşulmadı. `src` ve `tests` ağacı `7cd6aad` ile aynı (fark tek belge satırı); hızlı takım ondan iki commit önce, `e6b54de` üzerinde koştu: 6782 geçti, 3 kaldı, 137 beklenen başarısızlık; kalan üç test `7cd6aad` üzerinde geçiyor |
| Sürüm | 0.2.0; paket, komut ve `import` adı `toporlogy` kalıyor (depo adı mechanora) |

## WP01 — Computational Mechanics Core

8 EXISTING_VERIFIED.

### C01 — Ortak model, field ve operatör sözleşmesi

G0 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V01

- **Var:** Bilinmeyenlerin tanımı, `LinearStructure` protokolü, ızgara ve kabuk uyarlayıcıları, her yapı için aynı çözüm ve aynı denetim, platformdan bağımsız model özeti; parça modeli (`ElasticModel`) protokolü doğrudan sağlıyor.
- **Eksik:** dinamik; bağ, referans noktası ve eğik mesnetli yapıyı D01 işine kadar reddediyor.
- **Bu programda:** Izgara, ağ ve kabuk aynı yedi soruyu cevaplıyor; aynı braket iki yoldan aynı K, M ve yükü veriyor, yedi farklı yapı aynı sekiz denetimden geçiyor, modelin özeti son basamaktaki değişikliği görüyor. Kayıtlı bir sınır (yer değiştirme 1e-12) kaçtı: 1,7e-11; sınırın kendisi yanlıştı. Karar: PASS.
- Dilim: [FD_C01_structure](../foundations/prereg/FD_C01_structure.md)
- Kod: `fem/structure.py:check_structure`, `fem/structure.py:static_solution`, `fem/structure.py:GridStructure`, `core/digest.py:digest`, `fem/mesh/model.py:ElasticModel`, `fem/modal_analysis.py:structural_model`
- Test: `test_structure.py`, `test_mesh_model.py`, `test_bc.py`, `test_modal_analysis.py`
- İddia: `part_analysis`
- Eski dilimler: GA4, GA7, DY8

### C02 — Element assembly, integration ve invariants

G1 · **EXISTING_VERIFIED** · önkoşul: C01, V02

- **Var:** Eleman türünü bilmeyen tek denetim (`check_element`): simetri, enerjisiz hareketler, sahte mod, yama, enerji, kütle ve atalet, yük bileşkesi, montaj, numaralama, döndürme, bozuk hücrenin reddi, yakınsama; yedi ağ hücresi (gerilme, şekil değiştirme, katı, ısı), dört ızgara elemanı ve katmanlı kabuk için durumlar; katalogda olup durumu olmayan eleman testi düşürür.
- **Eksik:** eğri kenarlı hücreler ve kilitlenme ayrı testlerde (elastisitede C02, akmada S04); büyük şekil değiştirme için karışık hücre yok.
- **Bu programda:** Bütün elemanlar artık aynı on iki denetimden geçiyor (24 durum); denetimlerin her biri kendisi için konmuş hatayı yakalıyor. Yedi hücre yamada 1e-15, scikit-fem ile 8e-14 içinde. Kayıtlı bir sınır kaçtı: T3'ün mertebesi 4, 8, 16 hücrede görünmüyor (1,63–1,67), 16, 24, 32 hücrede var. Karar: PASS.
- Dilim: [FD_C02_elements](../foundations/prereg/FD_C02_elements.md)
- Kod: `fem/element_checks.py:check_element`, `fem/element_checks.py:mesh_element`, `execution/independent_codes.py:scikit_fem_elasticity`, `fem/mesh/reference.py:get`, `fem/mesh/kernels.py:stiffness`, `fem/mesh/manufactured.py:Manufactured`
- Test: `test_element_checks.py`, `test_mesh_elements.py`, `test_mesh_assembly.py`, `test_mesh_verification.py`, `test_element_products.py`
- İddia: `mesh_elements`
- Eski dilimler: SE1, GA6

### C03 — Beam, bar ve axisymmetric elemanlar

G1 · **MISSING → EXISTING_VERIFIED** · önkoşul: C02

- **Var:** Tek esneklik matrisinden Euler–Bernoulli ve Timoshenko kirişi (eğik kesit, ağırlık ve kayma merkezi kaçıklığı, 31 Aralık 2026'dan beri tutulan çarpılma, mafsal, rijit kol, çizgisel yük, sıcaklık, kütle), çubuk, kesit özellikleri, kesit kuvveti ve gerilme; genel ağ hücrelerinde eksenel simetri (2πr, u/r, r = 0 koşulu), ısı iletimi, yapıştırma, hata tahmini ve analiz dosyasında `plane: axisymmetric`; ikisi de ortak yapı sözleşmesini sağlıyor.
- **Eksik:** eğri çubuk, büyük dönme; eksen çevresinde değişen yük (Fourier); çerçeve analiz dosyasından kurulamıyor.
- **Bu programda:** Çubuk, kiriş ve eksenel simetrik parça artık var. Kiriş yer değiştirmesi her narinlikte (L/h 1–10⁴) 2e-13 içinde kesin, pyfe3d ile 3e-14 içinde aynı. NAFEMS LE11 yarım kesitte 648 üçgenle NGSolve değerinin %0,013'ü içinde. Kayıtlı bir iddia kaçtı: kaymalı kirişin frekansı dördüncü değil ikinci mertebeden yakınsıyor; nedeni ifadeyle gösterildi. Karar: PASS.
- Dilim: [FD_C03_frames](../foundations/prereg/FD_C03_frames.md), [FD_C03_revolution](../foundations/prereg/FD_C03_revolution.md)
- Kod: `fem/frame.py:Frame`, `fem/frame.py:Section`, `fem/mesh/kernels.py:ring_strain_matrix`, `fem/mesh/quadrature.py:symmetric_rule`, `fem/mesh/model.py:ElasticModel`, `execution/independent_codes.py:pyfe3d_frame`, `execution/benchmark_cases.py:cantilever`
- Test: `test_frame.py`, `test_axisymmetric.py`, `test_element_checks.py`

### C04 — Plaka/kabuk ve solid-shell eleman kalitesi

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C02, M01

- **Var:** Katı-kabuk hücresi (kenar ortalarından kayma, köşelerden kalınlık şekil değiştirmesi, sekiz ek şekil değiştirme): gerilme, hata tahmini, titreşim, burkulma, sıcaklık, büyük yer değiştirmenin ilk terimleri; çizgi boyunca duvar ağı (`wall`); katmanlı MITC4 kabuk, düz yüzeyli kabuk, Mindlin plakası, orta dönmeli doğrusal olmayan kabuk.
- **Eksik:** düzleminde çok çarpık uzun hücre tek sırayla %26 katı (model denetimi böyle hücreleri adıyla söylüyor); ölçümle karşılaştırma yok. Yük geçmişi T06'da geldi.
- **Bu programda:** İnce H8 hücreleri (`mesh: {thin: true}`): 1/10–1/1000 incelikte plaka seriden en çok %0,9 ayrılıyor ve incelikle değişmiyor (sıradan H8 1/1000'de %0,3'ünü veriyor); çatı, yarım küre, burulmuş kiriş %0,5, sıkıştırılmış silindir %1,2; CalculiX'e %0,8, üçte bir bilinmeyenle; U kesitli çubuğun eğilme ve burulma burkulması ince duvar kuramına %1,5 ve %0,6. Dört kayıtlı sınır kaçırıldı, iki beklenti yanlıştı. Deneme sırasında kayıtlı hiçbir denetimin görmediği bir hata bulundu ve düzeltildi (dönen duvarda gerilme katılığı) Karar: PASS.
- Dilim: [FD_C04_thin_cells](../foundations/prereg/FD_C04_thin_cells.md)
- Kod: `fem/mesh/solid_shell.py:ThinCells`, `fem/mesh/solid_shell.py:wall_axis`, `fem/mesh/wall.py:wall_along`, `fem/laminated_shell.py:LaminatedShell`, `fem/shell.py:FlatShell`, `fem/plate.py:MindlinPlate`, `fem/shell_nonlinear.py:NonlinearShell`
- Test: `test_thin_cells.py`, `test_laminated_shell.py`, `test_shell.py`, `test_plate.py`, `test_shell_crosscheck.py`, `test_shell_nonlinear.py`
- İddia: `thin_cells`, `laminated_shell`
- Eski dilimler: SD1, SD7a

### C05 — Graded ve yüksek kaliteli body-fitted mesh

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C01, C02

- **Var:** Düzlemde yerel boyutlu üçgenler; itme ve döndürme; biçimlerden dörtyüzlü (tek boy) ve gmsh ile derecelendirilmiş dörtyüzlü; STEP okuma; gmsh, Abaqus, CalculiX dosyası; yüzey ve gövde adları; birim değişiminde aynı ağ; ince duvar ve bozuk hücre denetimi.
- **Eksik:** başka bir CAD programının yazdığı STEP dosyası denenmedi; bozuk geometriyi onarma ve ince duvarda istenen sayıda katman yok; gmsh yoksa serbest katılarda hücreler tek boyda.
- **Bu programda:** CAD programından çıkan STEP dosyası doğrudan parça olabiliyor: gmsh ayrı süreçte okuyor ve ağı kuruyor, yüzeyler numarası ve adıyla geliyor, gövdeler bölge oluyor. Dokuz katının hacmi en çok 1,2e-4, yüzey alanı 6e-4. İncelme artık katılarda da yere göre: aynı hata altıda bir bilinmeyenle. Tek hücre kalınlığındaki duvar söyleniyor; yüzeyi ya da hacmi eksik ağ reddediliyor. Karar: PASS.
- Dilim: [FD_C05_cad_meshes](../foundations/prereg/FD_C05_cad_meshes.md)
- Kod: `fem/mesh/cad.py:cad_mesh`, `fem/mesh/cad_worker.py:run`, `fem/mesh/findings.py:one_cell_walls`, `fem/mesh/planar.py:mesh_outline`, `fem/mesh/stuffing.py:tetrahedra`, `fem/mesh/files.py:read_mesh`, `fem/mesh/quality.py`
- Test: `test_cad_meshes.py`, `test_planar_mesher.py`, `test_solid_meshes.py`, `test_mesh_files.py`, `test_found_by_use.py`
- İddia: `cad_meshes`, `drawn_meshes`, `filled_solids`
- Eski dilimler: GA1, GA2, GA3, GA8, GA12

### C06 — Goal-oriented h/p adaptivity ve field transfer

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C02, C05, S01

- **Var:** Yumuşatılmış gerilmeden enerji hatası ve hedefe göre h-incelme; dosyadan istenen sayı (ortalama yer değiştirme, mesnet kuvveti, nokta hareketi, ortalama gerilme) için eşlenik çözüm; geçmişlerde gerilme ve şekil değiştirme hatasıyla incelme, baştan ya da yolda durum aktararak; karışık mertebe pilotu; Poisson için artık göstergesi, Dörfler işaretleme.
- **Eksik:** ikiden yüksek mertebe yok; geçmişler için hedef yok; hücreler yeniden büyümüyor; hata için garantili sınır yok (tahmin); düzlem şekil değiştirmede yük geri alındıktan sonra tahmin gerçek hatanın yarısına inebiliyor.
- **Bu programda:** Analiz dosyasından bir sayı için ağ: `solve: {error, goal: {displacement|reaction|point|stress}}`; tahminin gerçek hataya oranı ince hücrelerde 1,10–1,14, kaba T6'da 1,42'ye kadar (kayıtlı sınır 1,3, kaçırıldı). Geçmişler (plastisite, büyük yer değiştirme) artık `solve.error` ile kendi ağını buluyor: aynı büyüklükteki düzgün ağın hatasının 0,35–0,65'i; yolda ağ değiştirerek işin %45–70'i. Karışık mertebe (T6/T10 içinde doğrusal ve karesel hücre) pilotu %23 az bilinmeyenle %4 fazla hata veriyor ama zaman kazandırmıyor. Karar: PASS.
- Dilim: [FD_C06_goals_degrees_histories](../foundations/prereg/FD_C06_goals_degrees_histories.md)
- Kod: `fem/mesh/goals.py:Goal`, `fem/mesh/goals.py:mean_displacement`, `fem/mesh/goals.py:force_of_support`, `fem/mesh/goals.py:motion_of_point`, `fem/mesh/goals.py:mean_stress`, `fem/mesh/recovery.py:adapt`, `fem/mesh/recovery.py:goal_error`, `fem/mesh/adapt_history.py:history_error`, `fem/mesh/adapt_history.py:refine_history`, `fem/mesh/adapt_history.py:adapt_history`, `fem/mesh/degrees.py:adapt_degrees`, `fem/mesh/transfer.py:transfer_state`
- Test: `test_goals_degrees_histories.py`, `test_mesh_recovery.py`, `test_state_transfer.py`, `test_adaptivity.py`
- İddia: `estimated_error`, `error_of_a_goal`, `error_beyond_yield`, `state_on_another_mesh`
- Eski dilimler: GA5

### C08 — Mesh ve sonuç export determinism

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C01, C05

- **Var:** VTU yazma ve okuma (tam geri okuma, VTK ile karşılaştırılmış), gmsh ve Abaqus biçiminde gidiş dönüş, analizin JSON sonucu; kaynağın ve yüklerin özeti, alanların açıklaması, integrasyon noktası değerleri (`points.npz`), geçmişin adım tablosu ve kaldığı yerden sürdürme.
- **Bu programda:** Analizin sonuç dosyası artık onu hangi kodun ürettiğini (sürüm, commit, kaynağın özeti, kitaplık sürümleri) ve her alanın ne olduğunu söylüyor; ParaView dosyasında yumuşatılmış gerilmenin yanında hücrenin hesaplanan ortalaması var; istenirse integrasyon noktalarındaki gerilmeler kayıpsız yazılıyor. Geri okunan bütün diziler bit bit aynı. Karar: PASS.
- Dilim: [FD_C08_results](../foundations/prereg/FD_C08_results.md)
- Kod: `execution/analyse.py:made_by`, `execution/analyse.py:Outcome`, `core/vtu.py:write_cells_vtu`, `core/vtu.py:read_vtu`, `fem/mesh/files.py:write_mesh`
- Test: `test_result_files.py`, `test_vtu.py`, `test_mesh_files.py`, `test_part_history.py`
- Eski dilimler: GA1, GA7

### C07 — Assembly ve interface sanal iş korunumu

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C01, C02

- **Var:** Dört aktarım türü tek tabloda: harç, en yakın yer, katı yüzey (nokta → yüzey), ortalama (yüzey → nokta); hepsinde iş, katı hareket, kuvvet ve moment denetimi.
- **Eksik:** temas, akışkan ve sesin kendi kalıntısı bu nesnenin dışında (planın sınırı); zamanda aktarım yok.
- **Bu programda:** `InterfaceMap` iki ayrı model arasında yer değiştirmeyi T ile, kuvveti Tᵀ ile taşıyor: iş farkı 2e-16, kuvvet ve moment dengesi 1e-16, katı hareket 4e-15; düzgün çekme uymayan ağdan bozulmadan geçiyor (1e-14); yakınsama mertebesi doğrusal yüzeyde 1,95–2,00, karesel yüzeyde 2,97. Aralık üzerinden bağda moment kaybı vardı (F × aralık); artık yüzeyin dönüşü noktayı taşıyor, `tie` de bunu kullanıyor Karar: PASS.
- Dilim: [FD_C07_interface_map](../foundations/prereg/FD_C07_interface_map.md)
- Kod: `fem/interface_map.py:InterfaceMap`, `fem/interface_map.py:interface_map`, `fem/mesh/mortar.py:mortar_weights`, `fem/mesh/mortar.py:arms_over`, `fem/mesh/constraints.py:Reduction`, `fem/mesh/model.py:ElasticModel`
- Test: `test_interface_map.py`, `test_mesh_model.py`, `test_fem_assembly_constraints.py`, `test_found_by_use.py`
- İddia: `interface_transfer`, `part_analysis`
- Eski dilimler: GA4, GA13


## WP02 — High-performance Solvers & Numerical Linear Algebra

7 EXISTING_VERIFIED.

### S01 — Solver contract, matrix class ve residual

G1 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C01, V02

- **Var:** Matris sınıfını denetleyen tek çözücü kapısı (gerçek, karmaşık, simetrik, simetrik olmayan, bilinen boş uzay, sıfır yük), geriye dönük hataya bağlı kabul, tekil ve belirsiz matrisin bildirilmesi, eski beş raporun ortak rapora çevrilmesi; ortak yapı bu kapıdan çözüyor, parça çözümü ve `analyse` raporu taşıyor.
- **Eksik:** büyük ağların iç içe bölmeli çarpanlaması kendi nesnesinde kalıyor (raporu çevriliyor). `Factorization(A, 'spd')` belirsiz matrisi 31 Aralık 2026'dan beri geri çeviriyor (L2c).
- **Bu programda:** Tek kapı, tek rapor: bildirilen sınıf denetleniyor, uymayan yöntem reddediliyor, çözülmemiş sistemin cevabı okunamıyor. Altı gerçek matriste doğrudan çözüm 1,6e-16, yineleme en çok 4,3e-9 geriye dönük hata; 300 rastgele matriste tanımlılık kararı özdeğerlerle aynı. Karar: PASS.
- Dilim: [FD_S01_solvers](../foundations/prereg/FD_S01_solvers.md)
- Kod: `solvers/linear_system.py:LinearSolver`, `solvers/linear_system.py:LinearReport`, `solvers/linear_system.py:common_report`, `solvers/diagnostics.py:krylov_solve`, `fem/mesh/linear.py:Factorization`, `solvers/saddle.py:saddle_solve`, `solvers/amg.py:conjugate_gradients`
- Test: `test_linear_system.py`, `test_solver_diagnostics.py`, `test_mesh_factorization.py`, `test_saddle.py`, `test_residual.py`
- İddia: `mesh_factorisation`
- Eski dilimler: SE2, SE9

### S02 — Robust Krylov ve preconditioner

G1 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: S01, C02

- **Var:** Sınıfa göre yöntem seçimi, esnek GMRES (gerçek ve karmaşık, bellek sınırı, yeniden başlatma ve durma bildirimi), önkoşullayıcının tanımlılık denetimi; CG, MINRES, u-p için blok önkoşullayıcılar, elastisite için çok ızgara.
- **Eksik:** karmaşık ve belirsiz sistemler için eksik çarpan dışında önkoşullayıcı yok.
- **Bu programda:** Sınıfa göre CG, MINRES ya da esnek GMRES seçiliyor; ilgilenilen büyüklükler doğrudan çözümle en çok 1,3e-9 ayrı (hedef 1e-6). Adımdan adıma değişen önkoşullayıcıyla esnek GMRES 6e-11'e iniyor, SciPy'nin GMRES'i 2e-11 bildirirken gerçek kalan 0,24. Karar: PASS.
- Dilim: [FD_S01_solvers](../foundations/prereg/FD_S01_solvers.md)
- Kod: `solvers/linear_system.py:flexible_gmres`, `solvers/linear_system.py:LinearSolver`, `solvers/diagnostics.py:krylov_solve`, `solvers/saddle.py:block_diagonal_preconditioner`, `solvers/amg.py:SmoothedAggregation`
- Test: `test_linear_system.py`, `test_solver_diagnostics.py`, `test_saddle.py`, `test_multigrid.py`
- İddia: `large_models`
- Eski dilimler: GA6

### S03 — General-mesh AMG ve matrix-free MVP

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: S01, S02, C02

- **Var:** Genel ağlarda rijit hareketleri bilen çok ızgara; ikinci dereceden hücrelerde matris kurmadan çarpım ve en ince düzey; bağlı, eğik mesnetli ve yaylı hücrelerde küçük bir matris; bellek ve süre karşılaştırması; büyük ağda gerilme ve hata parça parça; ızgarada GPU çok ızgarası.
- **Eksik:** geçmişlerin teğeti, kauçuk, dönel cisim, frekans ve burkulma için matris hâlâ kuruluyor; GPU'da denenmedi.
- **Bu programda:** Kenarında düğümü olan hücrelerde (T6, T10, Q9) büyük parçalar rijitlik matrisi kurulmadan çözülüyor: aynı yineleme sayısı, belleğin onda biri. 540 675 bilinmeyende 0,32 GB (matrisle 2,83), 10,6 sn (15,8); 3,15 milyon bilinmeyen 8 GB'lık makinede 87 sn ve 3,23 GB. Koşullu işleç, sonraki düzey ve yumuşatıcı, matrisli yolla 1e-13. Moduller 1 : 10⁶ iken enerji sınırı kaçtı: sınır, iki çözümün yuvarlamasının altında. Karar: PASS.
- Dilim: [FD_S03_matrix_free](../foundations/prereg/FD_S03_matrix_free.md)
- Kod: `fem/mesh/matrix_free.py:CellProducts`, `fem/mesh/matrix_free.py:CellLevel`, `fem/mesh/iterative.py:solve_without_matrix`, `solvers/amg.py:SmoothedAggregation`, `fem/mesh/iterative.py:solve_with_multigrid`, `solvers/gmg.py:GMGSolver`
- Test: `test_matrix_free.py`, `test_multigrid.py`, `test_gmg.py`
- İddia: `large_models`
- Eski dilimler: GA6

### S04 — Nonlinear Newton, line search ve continuation

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: S01, S02, M01

- **Var:** Newton, çizgi araması, yük denetimi, yer değiştirme denetimi, yay uzunluğu (ızgara, kabuk ve parça), kritik noktanın bulunması, dal değiştirme (ızgara), reddedilen adımda geri dönüş; parçada adım denetimi, limit yük ve ötesi, dallanma uyarısı, tekil teğette yön.
- **Eksik:** güven bölgesi yöntemi (planda pilot olarak geçiyor, kabul ölçütünde yok); parçada dal izlenmiyor.
- **Bu programda:** Parça modeli artık limit yükün ötesini izliyor: bir yükün katsayısı bilinmeyen olur, yay uzunluğuyla yol limit yükü aşıp arkasından iner. Basık kemerin 50 noktası kapalı çözümden en çok %1,1 ayrılıyor, akan çubuk 2e-12, lastik balonun en büyük basıncı %0,5, ideal metal boru limit basınçta duruyor (0,99999); aynı yer değiştirme verildiğinde CalculiX ile fark 4e-7. Yanından geçilen dallanma aralık olarak söyleniyor, dal izlenmiyor. Önceki dilimde Newton'un dengesiz adımı kabul etmesi ve hacmi kilitlenen hücrelerin limit yük tanımaması düzeltilmişti. Teğet yuvarlamaya kadar tekil olduğunda yol artık geri dönmüyor; üç ortamda aynı sonuç. Karar: PASS.
- Dilim: [FD_S04_limit_loads](../foundations/prereg/FD_S04_limit_loads.md), [FD_S04_beyond](../foundations/prereg/FD_S04_beyond.md)
- Kod: `solvers/newton.py:newton`, `solvers/continuation.py:arc_length`, `solvers/continuation.py:locate_critical`, `fem/mesh/history.py:HistoryProblem`, `fem/mesh/part_history.py:PartHistory`, `fem/mesh/part_history.py:Beyond`
- Test: `test_beyond.py`, `test_path_direction.py`, `test_limit_loads.py`, `test_nonlinear_solvers.py`, `test_continuation_singular.py`, `test_bifurcation.py`, `test_history_newton.py`, `test_nonlinear_foundations.py`
- İddia: `history_newton`, `part_beyond_limit`
- Eski dilimler: SE3, SE8, SE10

### S05 — Sparse spectral solver ve mod kümeleri

G2 · **EXISTING_VERIFIED** · önkoşul: S01, C02

- **Var:** Sayılmış özdeğerler: eksik mod kalmaz, tekrarlı mod kümesi altuzay olarak; karesel problem; geriye dönük hata ve kütle normu; bantta bütün modlar; çok ızgaralı LOBPCG.
- **Eksik:** SLEPc yok (isteğe bağlı); simetrik olmayan problemde sayım kanıtı yok ve öyle söyleniyor.
- Kod: `solvers/eigen_count.py`, `solvers/eigen.py:eigen_report`, `solvers/polynomial_eigen.py`, `solvers/hermitian_modes.py`
- Test: `test_eigen_count.py`, `test_polynomial_eigen.py`, `test_eigen.py`, `test_multigrid.py`
- İddia: `counted_modes`
- Eski dilimler: DY4, DY5

### S06 — DOF scaling ve multi-backend performance

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: S03, S05, V02

- **Var:** `toporlogy bench --ladder`: her basamak ayrı süreç, kurma ve çözme ayrı, ikinci yük, bellek ve süre sınırı, JSON ve CSV; durumlar: ok, blocked, no result, less exact.
- **Eksik:** CUDA bu makinede yok (NOT VERIFIED); birden çok makine yok; doğrusal olmayan problemler `bench --bar` ile 256 000 serbestliğe kadar.
- **Bu programda:** 1 000'den 1 091 664 bilinmeyene, her basamakta aynı doğruluk (yükün işi 1e-8): çok ağlı çözücü 7–9 yerine 11 adım; T10 26 s ve 1,72 GB, H8 45 s ve 6,07 GB; doğrudan çözücü 90 000'de 5,3 s ve 3 GB, bir milyonda belleğe sığmıyor ve bunu söylüyor. İlk koşuda H8 bir milyonda 7 GB'a sığmadı; matrisin dört kopyası bire indirildi. SciPy'nin LOBPCG'si karşıtlığı yüksek blokta 2,4e-4 hatada takıldı; yerine blok Davidson geldi Karar: PASS.
- Dilim: [FD_S06_ladder](../foundations/prereg/FD_S06_ladder.md)
- Kod: `execution/ladder.py:run_ladder`, `fem/mesh/iterative.py:MeshMultigrid`, `execution/bench.py`
- Test: `test_ladder.py`, `test_multigrid.py`, `test_matrix_free.py`, `test_bench.py`
- İddia: `large_models`
- Eski dilimler: SE4, SE5, GA6

### S07 — Checkpoint ve discrete-adjoint memory

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: S04, C01

- **Var:** Denetim yanlıştı: genel ağda kontrol noktası SC2'den beri vardı. Eklenenler: durum özetleri, gizli bellekli yasanın yakalanması, `SolvedHistory.of_part`, yük durumlarına göre türev.
- **Eksik:** büyük şekil değiştirme, cıvata, ince hücre ve temasta türev yok; sıcaklığa göre türev yok.
- **Bu programda:** Bağlı, noktalı, yaylı, eğik mesnetli, dönel ve ısınan parçalarda geçmişin tam türevi: 12 türev farklara 3,2e-9, Taylor mertebesi 1,97–2,08. Seyrek saklanan durumlarla aynı bitler, bellek 0,30 katı; her adımın özeti raporunkiyle aynı; reddedilen 26 adım iz bırakmıyor. Kupon eğrisinden akma ve pekleşme dört düzeltmede geri bulundu (yapay veri) Karar: PASS.
- Dilim: [FD_S07_adjoint_of_parts](../foundations/prereg/FD_S07_adjoint_of_parts.md)
- Kod: `optimization/history_adjoint.py:SolvedHistory`, `optimization/checkpoint.py`, `optimization/implicit.py`, `core/digest.py`
- Test: `test_adjoint_of_parts.py`, `test_history_adjoint.py`, `test_checkpoint_adjoint.py`, `test_transient_checkpoint.py`, `test_checkpoint.py`, `test_implicit.py`
- İddia: `history_gradient`
- Eski dilimler: SC2, D3


## WP03 — Materials & Constitutive Mechanics

8 EXISTING_VERIFIED.

### M01 — Constitutive protocol, history ve tangent

G1 · **EXISTING_VERIFIED** · önkoşul: C01, V02

- **Var:** Tek protokol, salt okunur onaylı durum, deneme / onay / geri alma, fiziksel zaman, her yasa için aynı 17 denetim; her üç boyutlu yasa için düzlem gerilme (`PlaneStress`), küçük ve sonlu şekil değiştirme için tek nokta sürücüsü, yasaya sorularak çıkarılan yetenek tablosu, başka yasanın durumunu reddeden depo.
- **Eksik:** sonlu şekil değiştirmede düzleme dik kayan yasa ve sarılmış yasanın denklemlerinden türev yok.
- **Bu programda:** Üç boyutlu her yasa artık düzlem gerilmede kullanılabiliyor: 19 sarılmış yasa aynı denetimlerden geçiyor, bükülen ince boru kapalı biçime birinci mertebeyle yaklaşıyor, akmanın ötesindeki delikli şerit CalculiX ile %0,7 içinde. Tek nokta sürücüsü sonlu şekil değiştirmeyi de alıyor. İki kayıtlı sınır kaçtı. Karar: PASS.
- Dilim: [FD_M01_point](../foundations/prereg/FD_M01_point.md)
- Kod: `core/constitutive.py:StateStore`, `core/constitutive.py:drive_material_point`, `core/plane_stress.py:PlaneStress`, `core/capabilities.py:capabilities`, `core/conformance.py:check_law`, `core/tensor.py`
- Test: `test_material_point.py`, `test_conformance.py`, `test_material_contract.py`, `test_constitutive.py`, `test_frame_invariance.py`, `test_update_derivative.py`
- İddia: `chaboche_update`
- Eski dilimler: SB1, P01

### M02 — Metal hardening ve anisotropic yield

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: M01

- **Var:** J2, Voce, Chaboche, Hill 1948, Perzyna, Drucker–Prager; düzlem gerilmede herhangi bir yasa (`PlaneStress`); analiz dosyasında J2, Chaboche ve Hill, yönü ve bir düzlemdeki gerilmeyle; NEML ile 47 geçmiş; J2 ve Chaboche sayılarının deneyden bulunması; Hill katsayılarının ölçülen akma gerilmelerinden bulunması ve kör sınama (başarısız, kayıtlı).
- **Eksik:** Barlat yok (gerektiren veri yok); Hill ile kinematik pekleşme bir arada yok; yöne bağlı akmada büyük şekil değiştirme yok; Hill başka programla karşılaştırılmadı (NEML ve CalculiX'te bu yüzey yok).
- **Bu programda:** Analiz dosyasında yöne bağlı akma (Hill 1948): üç akma gerilmesi, üç r değeri ya da katsayılarla, eksenin yönüyle birlikte; bir düzlemdeki normal ve kayma gerilmesi sonuç ve sınır olarak. Açıyla kesilmiş şeritler kapalı biçimle 1e-11'de, normal anizotropisi 0,4, 1 ve 4 olan ideal metal borunun limit basıncı formülün 0,998 ile 1,000'ı. Hill yasasının gerçek metali ölçülen yönler arasında 23 MPa kaçırdığı kayıtta ve örnekte yazıyor. Karar: PASS.
- Dilim: [FD_M02_directional_yield](../foundations/prereg/FD_M02_directional_yield.md)
- Kod: `core/cyclic_plasticity.py:Hill48`, `core/cyclic_plasticity.py:hill48_from_ratios`, `core/cyclic_plasticity.py:hill48_from_yields`, `core/cyclic_plasticity.py:Chaboche`, `core/viscoplastic.py:PhysicalJ2`, `core/plane_stress.py:PlaneStress`, `execution/analyse.py:stress_measure`
- Test: `test_directional_yield.py`, `test_in625_orientation.py`, `test_neml_crosscheck.py`, `test_calibration.py`
- İddia: `directional_yield`, `chaboche_update`
- Eski dilimler: ASM C1, ASM C2, SB4, SB5b

### M03 — Finite-strain elastic/hyperelastic families

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: M01, C02

- **Var:** Neo-Hooke, Mooney–Rivlin, Yeoh, Gent, Arruda–Boyce, Ogden ve lif katkısı; enerjiden bağımsız türevle; Q4, Q9, T7, H8, T11'de hacim değişimi izdüşümlü (B̄ ve F̄), teğeti enerjiden; hacim ve ortalama gerilmenin hücre bilinmeyeni olduğu başlangıç turları; analiz dosyasında kendiliğinden.
- **Eksik:** dönel cisimde büyük şekil değiştirme yok (O-ring yok); Mullins yumuşaması, kopma ve ısı–mekanik kauçuk yok; ölçülmüş kauçukla karşılaştırma yok.
- **Bu programda:** Kauçuk benzeri malzemede (ν ≥ 0,45) hücrenin hacim değişimi tek sayıya ya da doğrusal fonksiyona indiriliyor; analiz dosyası T6 ve T10 yerine orta düğümlü T7 ve T11 kullanıyor. Aynı hücrelerle NGSolve'da kuvvet farkı 2e-14; Cook parçası büyük şekil değiştirmede NGSolve'a %0,1 ile %0,6. Eskiden ν = 0,4999'da doğrusal hücreler yer değiştirmenin %70'ini kaçırıyordu. Yeoh yasası eklendi. RU8 (referansın kendi hatası) ve RU11'in bir satırı kaçtı, iki yanlışlayıcı konuştu; hepsi yazıldı. Karar: PASS.
- Dilim: [FD_M03_rubber](../foundations/prereg/FD_M03_rubber.md)
- Kod: `core/hyperelastic.py:Yeoh`, `core/hyperelastic.py:MooneyRivlin`, `core/hyperelastic.py:Ogden`, `fem/mesh/kernels.py:mean_volume`, `fem/mesh/kernels.py:volume_degrees`, `fem/mesh/mesh.py:bubbled`, `fem/mesh/history.py:HistoryProblem`, `fem/mesh/part_history.py:PartHistory`, `core/validity.py:ellipticity_range`
- Test: `test_rubber.py`, `test_hyperelastic.py`, `test_fea_finite_history.py`, `test_validity.py`, `test_part_history.py`
- İddia: `nearly_incompressible`
- Eski dilimler: ASM H1, SB2

### M04 — Time-dependent plastic, viscoelastic ve creep

G2 · **EXISTING_VERIFIED** · önkoşul: M01, M02

- **Var:** Prony / genelleştirilmiş Maxwell (yönlü de), Norton, Norton–Bailey, Arrhenius, Perzyna, Eyring, kesirli türevli modeller; zaman adımında yakınsama, yitim, NEML ile örtüşen yasalar; geçerlilik aralığı dışında uyarı.
- **Eksik:** Anand yasası yok; polimer verisi yok.
- Kod: `core/viscoelastic.py`, `core/creep.py:NortonCreep`, `core/viscoplastic.py:Perzyna`, `core/creep_plasticity.py`
- Test: `test_viscoelastic.py`, `test_creep.py`, `test_viscoplastic.py`, `test_creep_plasticity.py`, `test_neml_crosscheck.py`, `test_conformance.py`
- İddia: `creep_gradient`
- Eski dilimler: V, C, R, C8

### M06 — Material data catalog, temperature ve provenance

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V01, M01

- **Var:** Sıcaklığa bağlı kayıtlar (NIST) ve A/B dayanımları (MIL-HDBK-5J), her sayının tablosu ve lisansı; analiz dosyasında bütün kayıt ya da tek değer (`@al_6061_t6.Fty`); malzeme kartının ikinci şeması: birim, geçerlilik kutusu, sayının sınıfı; metal, kompozit lamina, basılmış alaşım, kauçuk ve köpük kartları (son ikisi 'synthetic').
- **Eksik:** analiz dosyası kart okuyamıyor; yorulma ve kırılma için kaynaklı veri yok.
- **Bu programda:** Analiz dosyasında `material: {catalog: al_6061_t6}` bir kaydın bütün sayılarını birimleriyle alıyor; `at: 77 K` yalnız o sıcaklıkta yasası olanları kullanıyor, ötekiler doldurulmuyor ve söyleniyor. Sonuç dosyası ve sayfa her sayıyı özelliği, dayanağı, tablosu ve sayfasıyla tekrar ediyor. El kitabının basılı sayılarıyla 2e-16, NIST denklemiyle 2e-16. Karar: PASS.
- Dilim: [FD_M06_records](../foundations/prereg/FD_M06_records.md)
- Kod: `core/material_data.py:engineering_material`, `configuration/analysis.py:Analysis`, `optimization/card_data.py`, `optimization/material_cards.py`
- Test: `test_material_records.py`, `test_material_data.py`, `test_material_card2.py`, `test_material_cards.py`
- Eski dilimler: SB3, TMD T2, P05

### M07 — Parameter identification ve blind data validation

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: M01, M06

- **Var:** Beş kauçuk yasası (tek eksen, geniş şerit, iki eksen) ve J2 ile Chaboche (ileri geri çekilen çubuk); ağırlıklı en küçük kareler, birçok başlangıç, yasanın sınırı boyunca uydurma; çubuk, tablonun noktaları arasında hız denklemlerinin kesin çözümüyle; belirlenebilirlik, kovaryans ve eğriliği (`bend`), birbirini izleyen noktaların az sayılması (`counts`); ayrı tutulan deney, bir deney çıkarılarak uydurma; özetleri olan kayıt, aynı dosyayla aynı baytlar; kartın analizde kullanımı ve deney aralığının her adımda denetimi; Prony ve Norton uydurma (ayrı işlevler).
- **Eksik:** ölçülmüş kupon yok; hız, sıcaklık ve zaman içeren deneyler bu komutta yok; belirsizlik karttan parçaya kendiliğinden taşınmıyor; bütün eğride aynı olan ölçüm hatası (yük hücresi, kalınlık) hiçbir hata payında yok.
- **Bu programda:** `python -m toporlogy calibrate DOSYA`: numune tablolarından yasanın sayıları, hata payları, belirlenemeyen sayıların adı, uydurmaya hiç girmeyen deneyle karşılaştırma ve malzeme kartı; `material: {card: …}` kartı parça analizine veriyor, parça deneylerin ötesine geçerse söylüyor. Bilinen sayılar 4e-13'e geri geliyor, hata payları 60–120 çekilişte olması gerektiği kadar; NumPy normal denklemleri ve MINPACK ile fark hata payının 1,1e-4'ü. Dilim kapandıktan sonra ilkeden bir hata bulundu ve düzeltildi: çubuk, noktaların aralığı kadar adımla çözülüyordu ve Chaboche'nin C ile gamma'sı %25–30 büyük çıkıyordu; uydurma veri aynı adımla üretildiği için testler görmemişti. %1,5 saçılmalı tek çekmede J2 beklentisi kaçtı (deney pekleşmeyi görmüyor). Gerçek malzeme verisi yok: NOT VERIFIED. Karar: PASS.
- Dilim: [FD_M07_calibration](../foundations/prereg/FD_M07_calibration.md)
- Kod: `optimization/calibration.py:calibrate`, `optimization/calibration.py:answer`, `configuration/calibration_file.py:read_calibration_file`, `execution/calibrate.py:write_calibration`, `optimization/identification.py:identify`, `optimization/material_identification.py:identifiability_report`, `fem/mesh/history.py:HistoryProblem`, `fem/mesh/findings.py:check_history`
- Test: `test_calibration.py`, `test_identification.py`, `test_material_identification.py`, `test_measured_data.py`
- İddia: `material_calibration`, `open_hole_strength`
- Eski dilimler: D, SB5

### M05 — Finite-strain inelastic & regularized damage

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: M01, M02, M03, S04

- **Var:** Çarpımsal J2 (Hencky), sonlu Perzyna ve Gurson; bağımsız kodla büyük şekil değiştirmede karşılaştırma; çatlak bandı ile düzenlenmiş hasar, nesnelliği ve nesnel olmadığı yer ölçülmüş; faz alanı; durumun ağdan ağa aktarımı.
- **Eksik:** yerel olmayan (gradyanlı) hasar yok; çatlağın hücrelere eğik gittiği ağda yumuşama nesnel değil (kayıtlı sınır); bandı hücreden hücreye değişen yasaların durumu taşınmaz; duvarda iki hücreyle akmanın başladığı anda geçişten sonra yerleşme %10 (kayıtlı sınır 5; üç hücreden sonra tutuyor).
- **Bu programda:** Sonlu J2, boyun veren şeritte plastik şekil değiştirme 1,15'e kadar CalculiX ile 0,6 % içinde; üstüne bindirilen 90° ve 143° dönme sonucu 1e-11'den fazla değiştirmiyor; adım hatası birinci mertebe, hiçbir adım negatif enerji harcamıyor. Yırtılan çubuğun işi hücre genişliğiyle verilen çatlak bandında G_f × alan (1,001–1,002), sabit genişlikte ağla birlikte düşüyor. Parçanın durumu başka bir ağa taşınabiliyor (`transfer_state`): 12 yasada düzgün durum tam, köşeli parçada geçişten sonra yola devam eden hesap baştan ince ağla yapılanla 0,02 % (kuvvet). Karar: PASS.
- Dilim: [FD_M05_large_plasticity_and_transfer](../foundations/prereg/FD_M05_large_plasticity_and_transfer.md)
- Kod: `fem/mesh/transfer.py:transfer_state`, `fem/mesh/transfer.py:move_field`, `core/finite_plasticity.py:FiniteJ2Hencky`, `core/finite_plasticity.py:FinitePerzynaHencky`, `core/finite_plasticity.py:FiniteGTNHencky`, `core/damage.py:IsotropicDamage`, `fem/mesh/part_history.py:PartHistory`
- Test: `test_state_transfer.py`, `test_finite_plasticity.py`, `test_damage.py`, `test_fea_finite_history.py`, `test_phase_field.py`
- İddia: `finite_j2`, `state_on_another_mesh`
- Eski dilimler: ASM F1, ASM F2, ASM D1, ASM P1

### M08 — RVE ve homogenization genişletme

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C02, M01, M06, S03

- **Var:** `MaterialCell`, `CellPhase`, `Effective`; Hill–Mandel, simetri ve Reuss–Voigt denetimi her sonuçta; periyodik, sabit gerilme, sabit yer değiştirme; Hashin–Shtrikman yalnız karşılaştırma için.
- **Eksik:** hücrenin dayanımı ve akması yok (planın da sınırı); düzlem şekil değiştirmede sıcaklık yok; ölçülmüş bir kompozitle karşılaştırılmadı.
- **Bu programda:** Hücre için tek sözleşme (`fem/rve.py`): ağ ve Fourier yolu aynı sonucu veriyor (5e-14, karşıtlık 200, fazların Poisson oranı farklı); ısıl genleşme ek çözüm olmadan (Levin 6,5e-14, ayrı çözümle 5,8e-15); üç fazlı laminat 1e-13; dama tahtası 2,000006 (2). Hücre boyu taramasında küçük hücrelerin saçılımı beklenen güçle düşmedi (-0,21, sınır -1 ± 0,4): üç disk kümelenemiyor; büyüklerde -1,21 Karar: PASS.
- Dilim: [FD_M08_effective_cells](../foundations/prereg/FD_M08_effective_cells.md)
- Kod: `fem/rve.py:effective`, `fem/rve.py:size_sweep`, `fem/homogenization.py`, `fem/homogenization_fft.py`, `fem/mesh/homogenization.py`
- Test: `test_rve.py`, `test_homogenization.py`, `test_mesh_homogenization.py`, `test_mesh_bounds.py`, `test_lattice.py`
- İddia: `effective_cells`
- Eski dilimler: MH, MB, TMD T10


## WP04 — Structural Mechanics & Structural Stability

7 EXISTING_VERIFIED.

### T01 — Tek modelden doğrusal parça ve yük durumları

G1 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C01, C02, S01, M01, V02

- **Var:** `analyse`: çizimden ya da dosyadan ağa, mesnet, bağ, yük durumları ve birleşimleri, tepkiler, hata kestirimi, sınır kararı; kesit kuvvetleri, doğrusallaştırılmış gerilme ve buna konan sınır, yük durumu özetleri, değişmeyen matrisin çarpanlarını yeniden kullanma; CalculiX ile aynı ağda; NAFEMS LE1, LE10, LE11, T4, FV32.
- **Eksik:** başka programdan basınç ya da sıcaklık alanı okuma; uzayda köşeden başlayan duvar çizgisinde kuvvetten hesap (yalnız integral); kabuk ve çerçeve analiz dosyasından kurulamıyor; gerilme sınıfları ve tasarım kodu sınırları yok.
- **Bu programda:** Rapor artık bir kesitten geçen kuvvet ve momenti, duvar boyunca membran ve eğilme gerilmesini ve her yük durumunun özetini (digest) taşıyor. Kesit kuvveti her ağda yükle 1e-9 içinde dengede; keskin köşede en büyük gerilme ağ inceldikçe 111'den 585'e çıkarken duvar boyunca doğrusal gerilme 4 ± 84 MPa'da kalıyor (statiğin verdiği değer). İlk koşu iki gerçek açık buldu: yüke yakın kesitte %1,6 hata ve küçük hücrelerde bulunamayan noktalar. Kayıtlı bir sınır kaçtı: köşeden başlayan çizgide membran von Mises gerilmesi ağa %7–19 bağlı. Karar: PASS.
- Dilim: [FD_T01_linear_parts](../foundations/prereg/FD_T01_linear_parts.md)
- Kod: `fem/mesh/sections.py:section_forces`, `fem/mesh/sections.py:linearized`, `fem/mesh/model.py:ElasticModel`, `configuration/analysis.py:read_analysis`, `execution/analyse.py:run_analysis`
- Test: `test_sections.py`, `test_analysis_file.py`, `test_mesh_model.py`, `test_fe_benchmarks.py`, `test_wrong_files.py`
- İddia: `part_analysis`, `public_benchmarks`
- Eski dilimler: GA4, GA7, GA10, GA14

### T02 — Nonlinear static ve yük geçmişi entegrasyonu

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T01, S04, M02, M03

- **Var:** Parça modelinde ve analiz dosyasında yük geçmişi (`history`): adım denetimi, plastisite, kauçuk yasaları, büyük yer değiştirme, takip eden basınç ve teğeti, enerji dökümü, denetim noktası; Python'dan ayrıca sürünme, hasar ve hız etkisi.
- **Eksik:** dosyada temas, sürünme ve hız etkisi yok; geçici sıcaklık alanı geçmişe elle bağlanıyor (her zaman için bir yük durumu ve ona bir çizelge); büyük yer değiştirmede kesit ve çizgi sonucu yok.
- **Bu programda:** Analiz dosyasındaki parça artık yük geçmişi boyunca akabiliyor, geri yaylanabiliyor ve büyük yer değiştirme yapabiliyor (bağ, roller, referans noktası, cıvata ve yaylarla birlikte). CalculiX ile aynı hücrelerde 4e-7; elastika 1e-4; kalın tüpün limit yükü 0,9998. Kayıtlı bir sınır kaçtı: Newton'un ilk adım çifti yazdığım karesel sınırın üstünde. Karar: PASS.
- Dilim: [FD_T02_nonlinear_parts](../foundations/prereg/FD_T02_nonlinear_parts.md)
- Kod: `fem/mesh/part_history.py:PartHistory`, `fem/mesh/history.py:HistoryProblem`, `fem/mesh/history.py:follower_loads`, `core/regions.py:MaterialRegions`, `fem/nonlinear.py:NonlinearElasticity`, `execution/analyse.py:run_analysis`
- Test: `test_part_history.py`, `test_limit_loads.py`, `test_history_fem.py`, `test_history_newton.py`, `test_fea_finite_history.py`, `test_follower.py`, `test_history_time_convergence.py`
- İddia: `history_newton`
- Eski dilimler: H, SE3, ASM FE-A

### T05 — Buckling and prestressed equilibrium

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T01, S05, T02

- **Var:** Izgarada, genel ağda (tasarım yanıtı olarak) ve katmanlı kabukta doğrusal burkulma; parça modelinde ve analiz dosyasında burkulma katsayıları (dönen basınç, merkezkaç kuvveti, referans noktasının kolu, tekrarlı mod kümeleri, sayılmış özdeğerler, hata tahmini) ve yük altında frekanslar; geçmişte kararsız dengenin sayılması.
- **Eksik:** burkulma bir geçmişin durumundan başlatılamıyor (yalnız negatif özdeğer sayılıyor); eksenel simetrik parçada çevresel dalgalar, dosyadan kiriş ve katmanlı kabuk yok; çırpınma (flutter) aranmıyor.
- **Bu programda:** Analiz dosyası artık burkulma katsayısı, tutulan bir yük varken burkulma ve yük altında doğal frekans verebiliyor; hiçbir katsayının atlanmadığı sayılarak gösteriliyor. Beş kolon Euler'e %0,19, sudaki halka 3EI/R³'e %0,05 içinde; CalculiX ile beş hücrede 3e-7. Karşılaştırma yöntemde bir hata buldu: tutulan yük varken büyüyen yükün gerilmesi değişmiş rijitlikle hesaplanmalıydı (%1,6 fark), düzeltildi. Karar: PASS.
- Dilim: [FD_T05_stability](../foundations/prereg/FD_T05_stability.md)
- Kod: `fem/mesh/stability.py:buckling`, `fem/mesh/stability.py:modes_under`, `fem/buckling.py:LinearBuckling`, `optimization/mesh_responses.py:MeshBuckling`, `fem/laminated_shell.py:LaminatedShell`, `fem/modal_analysis.py:structural_model`
- Test: `test_stability.py`, `test_buckling.py`, `test_mesh_responses.py`, `test_laminated_shell.py`, `test_modal_analysis.py`, `test_buckling_geometry.py`
- İddia: `part_stability`, `linear_buckling`, `mesh_responses`
- Eski dilimler: SC3, DY4, DY8

### T06 — Postbuckling, geometric defects and limit load

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T02, T05, S04, C04

- **Var:** Koiter katsayıları, kusurlu yapının en büyük yükü ve en kötü kusur; yay uzunluğu; burkulma biçiminde ya da ölçülmüş (yer değiştirme, normal, tarama) sapma; dengelenmiş artık gerilme; ince hücrelerle büyük dönme ve akma; büyük yer değiştirmede sıcaklık; dallanan yolun adı; yer değiştirmeyle itilen parçanın en büyük kuvveti.
- **Eksik:** ikinci yol izlenmiyor (adı veriliyor, sapma oraya götürüyor); doğrusal hesapta ve burkulmada artık gerilme yok; ölçülmüş bir kabuk çökmesiyle karşılaştırma yok.
- **Bu programda:** İnce hücreler artık geçmişte de var: istenildiği kadar dönüyor ve her yasayla akıyor. Menteşeli çatının çökmesi yayımlanmış çizelgenin 0,977 ve 0,9987'si (12,7 ve 6,35 mm), geri sıçrama dahil; aynı çatı CalculiX katısıyla yol boyunca %1,2 içinde. Akan levhanın en büyük yükü CalculiX ile %0,5, kaynak gerilmesiyle %0,6. Bütün çatı, tepe yükünden önce başka bir yola ayrıldığını söylüyor (0,18; kalınlığın %1'i kadar sapmayla 0,180, sapmasız 0,206). Ölçülmüş sapma üç tür çizelgeden, kaynak gerilmesi dosyadan; dengeye ne kadarının girdiği yazılıyor Karar: PASS.
- Dilim: [FD_T06_crooked_parts](../foundations/prereg/FD_T06_crooked_parts.md), [FD_S04_beyond](../foundations/prereg/FD_S04_beyond.md), [FD_T06b_shells_shapes_stresses](../foundations/prereg/FD_T06b_shells_shapes_stresses.md)
- Kod: `fem/mesh/thin_history.py:ThinHistory`, `fem/mesh/part_history.py:PartHistory`, `fem/mesh/part_history.py:Settled`, `fem/mesh/part_history.py:Beyond`, `fem/mesh/measured.py:Measured`, `configuration/measured_section.py:read_deviation`, `fem/mesh/stability.py:deviated`, `fem/koiter.py:PostBuckling`, `fem/imperfect.py:ImperfectStructure`, `fem/shell_nonlinear.py:NonlinearShell`
- Test: `test_shells_shapes_stresses.py`, `test_crooked_parts.py`, `test_beyond.py`, `test_imperfections.py`, `test_imperfection.py`, `test_imperfect_panel.py`, `test_cylinder.py`
- İddia: `imperfection_sensitivity`, `imperfect_panel`, `part_beyond_limit`, `walls_that_turn_far`, `stresses_before_the_loads`
- Eski dilimler: DY21, SD11, SD12

### T03 — Contact mechanics production integration

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T01, S04, C07

- **Var:** `ElasticModel.contact(far=…)`, `floor`; dosyada `contact`, `sliding`; basınç, boşluk, kayma, kullanılan sürtünme sonuç ve sınır olarak; her birleşim kendi sırasıyla hesaplanıyor.
- **Eksik:** akma, büyük dönme, geçmiş ve titreşimle birlikte temas yok; ölçülmüş temas verisi NOT VERIFIED.
- **Bu programda:** Uymayan ağlarda, eğri yüzlerde, uzayda sürtünmeli temas dosyadan: Hertz en büyük basıncı %0,12–0,43; CalculiX %0,42 ve %1,29; sıkı geçme 1,8e-7. Yüzler artık hücreler boyunca kayabiliyor (`sliding: finite`): 3,37 kaydırılan blok orada çizilenle 5e-9–2e-7, dalgalı yolda gezen uç zarf yüksekliğine genliğin binde 0,75'i kadar yakın, sürtünme gidişte ve dönüşte 0,29999987. Kendine dokunan yüz ikiye ayrılıyor (yarık). İki kayıtlı sınır kaçtı: kaymanın yönü (4,8° ve 3,9°, sınır 2°) ve tek düğüme basan hafif uçta yol boyunca kuvvet (24 hücreyle %6,0, 96 hücreyle %1,1, sınır %2) Karar: PASS.
- Dilim: [FD_T03_far_sliding](../foundations/prereg/FD_T03_far_sliding.md)
- Kod: `fem/mesh/touching.py:solve_touching`, `fem/mesh/touching.py:ContactState`, `fem/mesh/mortar.py:mortar_pairs`, `fem/mesh/model.py:ElasticModel`
- Test: `test_touching.py`, `test_far_sliding.py`, `test_motion.py`
- İddia: `parts_that_touch`
- Eski dilimler: ASM Z13, ASM Z13b

### T04 — Mechanical connections: bolts, pins, ties, springs

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T01, T03, C07

- **Var:** `joint` (pim, küresel, rijit), noktalar arası yay, tork–çap–katsayıdan kuvvet, cıvata sonuçları ve NASA-STD-5020B etkileşimiyle yedek katsayısı; tork kabulü kayıtta ve raporda.
- **Eksik:** diş sıyrılması, eğilmeyi içeren etkileşim, tork saçılımı dosyadan; ölçülmüş bağlantı.
- **Bu programda:** Kuvvetle sıkılan cıvata öteki yüklerde boyunu koruyor: açılan bağlantı kapalı çözüme 4,2e-7, CalculiX'in dondurulmuş ön gerilmesine 5,0e-8; denge 1,3e-14; akan cıvata ön yükünü kaybediyor (1,5e-14). BJ2'nin 1e-8 sınırı kaçtı (5,5e-8) Karar: PASS.
- Dilim: [FD_T04_connections](../foundations/prereg/FD_T04_connections.md)
- Kod: `fem/mesh/model.py:ElasticModel`, `fem/mesh/model.py:ModelSolution`, `fem/mesh/part_history.py:PartHistory`
- Test: `test_connections.py`
- İddia: `bolts_keep_their_length`
- Eski dilimler: GA4, TMD T7

### T07 — Fatigue/strength/post-processing links to accepted state

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T02, T04, F01, F03

- **Var:** Dayanım ölçütleri, kesit payları, kabul edilmiş durumun özeti; ömür kaydında kullanılan durumların özetleri (raporunkiyle aynı); örnek `pressed_tube.yaml`.
- **Eksik:** dosyadan şekil değiştirme ömrü yok; çok çevrimli birikim yalnız hesaplanan geçmiş kadar görülüyor; ölçülmüş ömür karşılaştırılmadı.
- **Bu programda:** Yorulma ömrü artık kabul edilmiş durumlardan hesaplanabiliyor: geçmişin raporladığı zamanlar ya da temaslı birleşimler (`states`). Kütüphaneden elle sayımla 1e-15 aynı; bir kez aşırı yüklenen çentikli çubuk 5747, yüklenmeyen 630 program dayanıyor. Çevrim kapanmıyorsa, yük arada dönüyorsa, malzeme her geçişte akıyorsa ya da duruma varılmadıysa sonuç UNVERIFIED Karar: PASS.
- Dilim: [FD_T07_life_from_states](../foundations/prereg/FD_T07_life_from_states.md)
- Kod: `execution/part_fatigue.py:worst_life`, `configuration/fatigue_section.py`, `execution/analyse.py:Outcome`, `core/fatigue.py:rainflow`, `optimization/strength.py:Criterion`
- Test: `test_life_from_states.py`, `test_part_life.py`, `test_analysis_file.py`, `test_fatigue.py`, `test_strength.py`, `test_failure_limits.py`
- İddia: `part_life`
- Eski dilimler: ASM L1, DY19


## WP05 — Strength, Failure & Durability

7 EXISTING_VERIFIED.

### F01 — Stress measures, failure criteria and reserve factors

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T01, M01, M06

- **Var:** Von Mises, Tresca, en büyük asal gerilme (Rankine), Mohr–Coulomb, Drucker–Prager, Raghava, Tsai–Wu (tasarım yanıtları); Tsai–Wu dışındakiler analiz dosyasında sınır ve sonuç olarak, bölgeye göre dayanımla.
- **Eksik:** sıcaklığa, kalınlığa ya da yöne bağlı dayanım yok; katalog kaydı dosyadan okunamıyor (M06); ölçütün malzemeye uyduğunu gösteren deney verisi yok.
- **Bu programda:** Analiz dosyası artık çekme ve basma dayanımını ayrı alıyor; altı ölçütten biriyle her yeri kendi malzemesinin dayanımıyla karşılaştırıp rezerv katsayısı veriyor. Dayanım eksikse karar UNVERIFIED ve hangi malzemede olduğu yazıyor. Ölçütler 400 rastgele gerilmede kendi yazdığım özdeğer hesabıyla 4e-15 içinde. Karar: PASS.
- Dilim: [FD_F01_failure_limits](../foundations/prereg/FD_F01_failure_limits.md)
- Kod: `optimization/strength.py:Criterion`, `execution/analyse.py:failure_index`, `execution/analyse.py:stress_measure`
- Test: `test_failure_limits.py`, `test_strength.py`, `test_independent_stress.py`, `test_analysis_file.py`
- Eski dilimler: GA7

### F02 — Stress concentrations, notch and structural assessment

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: F01, C06

- **Var:** Delik kenarında gerilme yığılması, uyarlamalı ağda gerilmenin büyüyüp büyümediği, duvar içinden doğrusallaştırma; keskin köşenin bulunması ve büyüme üssü, malzeme içinde uzaklık üstünden ortalama gerilme ve belirsizliği, sonuçta ve sınırda.
- **Eksik:** kaynakta sıcak nokta yöntemi ve çentik duyarlığı yok (plan bunlar için kaynaklı veri istiyor); iki malzemenin köşesi, tutulan yüzün ucu ve tekil kuvvet bulunmuyor.
- **Bu programda:** Keskin iç köşeler hücrelerin açılarından bulunuyor (düzlemde düğüm, uzayda kenar; simetri düzleminde yarım çatlak da) ve oradaki en büyük gerilme artık yargılanmıyor: sınır, sayı ne olursa olsun UNVERIFIED. Bunun yerine verilen uzaklık içindeki ortalama gerilme isteniyor: Kirsch deliğinde kesin alanın ortalamasından %0,17, 270° köşenin kesin alanından en çok %0,54 ayrılıyor; uzaklığın varsayılan değeri yok. Karar: PASS.
- Dilim: [FD_F02_notches](../foundations/prereg/FD_F02_notches.md)
- Kod: `fem/mesh/notches.py:sharp_corners`, `fem/mesh/notches.py:ball_means`, `fem/mesh/notches.py:corner_exponent`, `fem/mesh/recovery.py:adapt`, `execution/analyse.py:Outcome`
- Test: `test_notches.py`, `test_mesh_model.py`, `test_analysis_file.py`
- İddia: `mean_stress`
- Eski dilimler: GA5

### F03 — Uniaxial fatigue and variable amplitude life

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: F01, M06

- **Var:** Yağmur akışı sayımı, Basquin ve ölçülmüş noktalarla eğri, şekil değiştirme-ömür, Goodman, Gerber, SWT, Miner; parça analizinde `fatigue` bölümü ve `life` sınırı; kayıt dosyasından yük geçmişi; veri aralığının dışı ve ağın belirsizliği ömrün alt ve üst değerinde.
- **Eksik:** kütüphanede ölçülmüş eğri ve ölçülmüş ömür yok; geçmişlerin (akan parça) şekil değiştirmesinden ömür yok; Walker, Morrow ve dağılım bandı yok.
- **Bu programda:** Analiz dosyasındaki parçanın ömrü hesaplanıyor: yük durumlarının katsayılarından bir program, bütün programın çevrim sayımı (bloklar arasındakiler dahil), en kötü yer ve düzlem, Goodman, Gerber, SWT, Miner. Sayım iki yayımlanmış kodla (rainflow, fatpack) 600 geçmişte aynı, 400 durumlu bir kaydın hasarı fatpack ile 2e-13. Eğrinin verisi yetmediğinde sınır UNVERIFIED. Karar: PASS.
- Dilim: [FD_F03_life](../foundations/prereg/FD_F03_life.md)
- Kod: `core/fatigue.py:rainflow`, `core/fatigue.py:closed_cycles`, `core/fatigue.py:LifeCurve`, `fem/mesh/life.py:part_life`, `configuration/fatigue_section.py:read_programmes`, `execution/part_fatigue.py:worst_life`
- Test: `test_part_life.py`, `test_fatigue.py`, `test_multiaxial_fatigue.py`
- İddia: `part_life`
- Eski dilimler: ASM L1

### F05 — Fracture energy, SIF and mixed-mode

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: F01, C05

- **Var:** Etkileşim integrali eğri cephede, uç yüzeyde ve yüzü basınçlı çatlakta; J; dört halka ile yayılma; tokluk sınırı küçük akma bölgesi ve kapanma denetimiyle; sanal çatlak kapanması, karışık modlu kohezif yasa, faz alanı.
- **Eksik:** farklı malzemeler arasında, dönel kesitte, sıcaklık ve ağırlık altında K yok (reddediliyor); yüzlerin teması yok; ölçülmüş K ile karşılaştırma yok; çatlak ilerlemesi F06'da.
- **Bu programda:** Herhangi bir ağda düz çatlak, dosyadan da (`lines`, `cracks`, `{crack: AD}`): K_I, K_II, K_III eğri cephe boyunca. Para biçimli çatlak: çekme %4,5, yüzde basınç %4,5, kayma %4,0 (en kötü düğüm; ince ağda %2,8 ve %2,1); kenar çatlağı 0,9915; 45° çatlak 1,003 ve 1,000; enerji dengesine J 0,994. Sınama, kütüphanede dört hata buldu (çok geniş halka, yüzdeki basınç, numaraya bağlı işaret, bölge adı); düzeltildi Karar: PASS.
- Dilim: [FD_F05_cracks](../foundations/prereg/FD_F05_cracks.md)
- Kod: `fem/mesh/crack_front.py:open_crack`, `fem/mesh/crack_front.py:crack_fronts`, `fem/mesh/crack_front.py:stress_intensities`, `fem/mesh/jintegral.py:domain_integrals`, `fem/mesh/crack_closure.py:crack_closure`, `core/cohesive.py`
- Test: `test_crack_front.py`, `test_jintegral.py`, `test_cohesive_mode_history.py`, `test_mmb.py`, `test_dcb.py`
- İddia: `stress_intensities`, `delamination_dcb`, `delamination_mixed_mode`
- Eski dilimler: ASM L2b, ASM Z1, SD4

### F04 — Multiaxial and spectral fatigue

G3 · **EXISTING_VERIFIED** · önkoşul: F03, D03

- **Var:** Kritik düzlem (Findley, Fatemi–Socie, Brown–Miller), Crossland, Sines, Dang Van; bağlı spektrumlarda α₀,₇₅² (öntanımlı), Tovo–Benasciutti ve Dirlik; benzetilmiş geçmişte sayımla karşılaştırma.
- **Eksik:** öntanımlı formül iki ayrık tepeli spektrumda da sayımın 0,955–1,043 katı (31 Aralık 2026'dan beri); Tovo–Benasciutti seçilirse 0,845 katı; ölçülmüş ömür yok.
- Kod: `core/critical_plane.py:EnduranceLimits`, `core/spectral_fatigue.py:damage_rate`
- Test: `test_multiaxial_fatigue.py`
- İddia: `multiaxial_fatigue`
- Eski dilimler: DY19

### F06 — Fatigue crack growth and residual life

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: F03, F05

- **Var:** Paris, Walker, Forman; değişken genlik (F03'ün programı); eşik, tokluk, veri sınırı, plastik bölge, durma olayları; dosyada `growth` bölümü ve `limits: growth`; düzlemde dönen çatlaklar için K.
- **Eksik:** ölçülmüş büyüme eğrisiyle karşılaştırma NOT VERIFIED (açık veri buradan indirilemiyor); katılarda cephe ilerlemiyor; NASGRO denklemi yok (kaynak okunmadı); kapanma ve kısa çatlak yok.
- **Bu programda:** Çatlak, çizimdeki çizgisi her adımda uzatılıp yeniden ağlanarak kendi yolunu buluyor: düzlemsel levhada ömür kapalı integralden %0,5, dönüş açıları kuramdan 0,03° ayrı; kaldığı yerden sürdürülünce 2e-5. Aşırı yük gecikmesi (Wheeler) kapalı çözümle 2,9e-3 (sınır 1e-3 kaçtı: tek döngüler akış değil; o terimle 4e-5). Ömrün üç sayısı: yasa, yalnız veriye dayanan alt değer, üst değer; aşırı yükün yararı hiçbir sınırı geçirmiyor Karar: PASS.
- Dilim: [FD_F06_crack_growth](../foundations/prereg/FD_F06_crack_growth.md)
- Kod: `core/crack_growth.py:GrowthLaw`, `core/crack_growth.py:grow`, `execution/part_growth.py:crack_growth`, `configuration/growth_section.py:read_growth`, `fem/mesh/crack_front.py:crack_fronts`
- Test: `test_crack_growth.py`, `test_fatigue.py`, `test_crack_front.py`
- İddia: `crack_growth`, `stress_intensities`
- Eski dilimler: ASM L1

### F07 — Damage evolution and component failure

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: M05, F02, F05

- **Var:** dosyada `material.fracture`, `breaking`, `limits: breaking`; kalan rijitlik, en büyük yük ve belirsizliği (çatlak genişliği ile hücre payı); hücre ve genişlik taraması; enerji denetimi; baştan var olan çatlaklar; çatlak bandı, kat hasarı ve kohezif ayrılma ayrı modüllerde.
- **Eksik:** ölçülmüş kırılma deneyiyle karşılaştırma NOT VERIFIED; sünek metalde yırtılma yok; kapanan çatlak, çok malzemeli parça, dayanımın saçılması (Weibull) yok.
- **Bu programda:** Kırılgan parça kopana kadar izleniyor; yük verilmiyor, çatlağın aldığı enerjiyi izliyor. Uzun çatlakta kırılma mekaniğinin 0,997'si, çentikli çubukta dayanımın 1,003–1,009'u, çentikli şeritte çatlak bandından %2,4 ayrı; geri gelmeyen iş çatlağın enerjisinin 0,99–1,0'ı. İlk koşuda uzun çatlak %16 fazla çıktı ve yanlışlama ölçütü konuştu: neden kodda bir ölçek hatasıydı (düğümün dengesi en büyük hücreyle ölçülüyordu), düzeltildi Karar: PASS.
- Dilim: [FD_F07_breaking](../foundations/prereg/FD_F07_breaking.md)
- Kod: `fem/mesh/breaking.py:Breaking`, `fem/mesh/breaking.py:until_it_breaks`, `core/phase_field.py:cohesive_degradation`, `execution/part_breaking.py:break_part`, `core/damage.py:IsotropicDamage`, `core/ply_damage.py:LaminateDamage`, `fem/mesh/phase_field.py`
- Test: `test_breaking.py`, `test_damage.py`, `test_ply_damage.py`, `test_open_hole.py`, `test_phase_field.py`, `test_cohesive.py`
- İddia: `breaking_parts`, `notched_laminate`, `phase_field_energy`
- Eski dilimler: ASM D1, SD3, ASM P1


## WP06 — Composite & Sandwich Structures

6 EXISTING_VERIFIED.

### L01 — Lamina/laminate tensor ve ABD

G2 · **EXISTING_VERIFIED** · önkoşul: M01, M06, C04

- **Var:** Klasik laminasyon: ABD, dönüşüm, ısıl bileşke, katman gerilmeleri, simetrik olmayan dizilim; iki ayrı integrasyonla ve kapalı biçimlerle.
- **Eksik:** nem genleşmesi ayrı bir girdi değil.
- Kod: `core/laminate.py`, `core/laminate_section.py`
- Test: `test_laminate.py`, `test_laminated_shell.py`
- İddia: `laminated_shell`
- Eski dilimler: SD1

### L02 — Shear-deformable, thick laminate ve solid-shell

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: L01, C04

- **Var:** Yönlü malzeme (hücre başına eksen takımı, eğri duvarda da), kat kat katı-kabuk, sandviç, kat eksenlerinde gerilme, iki bölge arasındaki gerilme (denge kuvvetlerinden) sonuç ve sınır olarak; kayma düzeltmeli birinci mertebe kabuk ve üç boyutlu tam çözüm.
- **Eksik:** kalın katlarda kat başına birden çok sıra gerekiyor ve hata tahmini bunu görmüyor; kat hasarı L03'te; ısı iletimi dosyadan yönlü değil; ölçümle karşılaştırma yok.
- **Bu programda:** Katmanlı duvarlar dosyadan: `material.orthotropic`, `wall.plies`, `extruded.layers.angle`. Kesin elastisiteye karşı a/h ≥ 10'da sehim %1,6, frekans %1,0; a/h = 4'te kat başına bir sıra %5,6 katı (kayıtlı %3 kaçırıldı), dört sırayla %1,3. Katlar arası gerilme hücre gerilmelerinden %5–82 yanlıştı; komşu katların birbirine uyguladığı kuvvetlerden (`joint`) bir sırayla bile %0,6–2. CalculiX ile aynı ağda 3e-7. Serbest kenarda sayı verilmiyor, uzaklık üzerinden ortalama veriliyor Karar: PASS.
- Dilim: [FD_L02_layered_walls](../foundations/prereg/FD_L02_layered_walls.md)
- Kod: `fem/mesh/directions.py:wall_frames`, `fem/mesh/directions.py:turned_stiffness`, `fem/mesh/joints.py:joint_stress`, `fem/mesh/solid_shell.py:ThinCells`, `fem/laminated_shell.py:LaminatedShell`, `core/laminate_elasticity.py`
- Test: `test_layered_solids.py`, `test_laminated_shell.py`
- İddia: `layered_walls`, `laminated_shell`
- Eski dilimler: SD1

### L03 — Ply failure, progressive damage, delamination

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: L01, F05, F07

- **Var:** LaRC04, Hashin, Tsai–Wu; çekmede ve basmada delikli laminat (`NotchedLaminate`); DCB, ENF, MMB; katman bandı hasarı; birlikte ilerleyen hasar ve ayrılma (`fem/mesh/laminate_layers.py`).
- **Eksik:** katman hasarıyla birlikte açılma (mod I), serbest kenarda soyulma, eğilme; tek başına ±θ katmanı çeyrek modelde olmaz; ayrılan bir laminatın ölçümüyle karşılaştırma NOT VERIFIED.
- **Bu programda:** Basmada delikli laminat, ölçüme bakmadan: 3,2–25,4 mm delikte +1,9, −0,5, +9,8 ve +13,9 % (sınır %10; sonuncusu kaçtı ve yanlışlama ölçütü konuştu: tabakalar, yarık deneylerinin laminat için verdiğinin iki katı enerji harcıyor). Katman hasarı ile delaminasyon artık birlikte ilerliyor: her katman kendi yer değiştirmesiyle, aralarında kayan ve ayrılan yüzler. Ayrılma kuvveti kapalı çözümden %0,2; on çatlak kesin çözümle aynı yerde ve sırada. İlk koşu eski yol izleyicide bir hata buldu: denge kaybolunca çatlaklar yanlış yere düşebiliyordu; düzeltildi. Kaçan sınırlar: eşit kalın katmanlarda rijitlik kaybı %14 (sınır %10), delikli ve ayrılan laminatta iki ağ arasında dayanım %3,4 (sınır %3) Karar: PASS.
- Dilim: [FD_L03_compression](../foundations/prereg/FD_L03_compression.md), [FD_L03_layers](../foundations/prereg/FD_L03_layers.md)
- Kod: `core/larc04.py`, `core/ply_damage.py:LaminateDamage`, `optimization/laminate_failure.py:first_ply_failure`, `fem/mesh/laminate_damage.py:NotchedLaminate`, `fem/mesh/laminate_layers.py:LayeredLaminate`, `fem/mesh/open_hole.py`, `fem/mesh/delamination.py`
- Test: `test_larc04.py`, `test_open_hole.py`, `test_ply_damage.py`, `test_ply_damage_compression.py`, `test_laminate_layers.py`, `test_mmb.py`, `test_enf_tie.py`
- İddia: `larc04`, `open_hole_strength`, `notched_laminate`, `pressed_laminate`, `layers_that_come_loose`
- Eski dilimler: SD3, SB5, ASM K1c

### L04 — Sandwich core mechanics ve face wrinkling

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: L02, M05, F01

- **Var:** `core/sandwich_beam.py`; yüz buruşması, hücre içi burkulma, kayma kırışması ve tasarım yanıtları (SD5); etkin çekirdek `homogenize_mesh_elasticity` ile.
- **Eksik:** silindir altında yüzün yerel göçmesi, yapışma ayrılması, petek duvarının burkulması; ölçülmüş kiriş NOT VERIFIED.
- **Bu programda:** Üç ve dört noktalı eğilme: rijitlik katı elemanlarla %0,2–3,9; akan çekirdekte %4,8; altı kırılma biçiminin yükü, hangisinin önce geldiği, yüz ve çekirdek kalınlığı üstünde harita ve eksik veriyi adıyla söyleyen kart. Ezilme ve kayma eğrileri yalnız ölçülmüş noktalardan (genel eğri yok). Kayıtlı sınır bir yerde kaçtı: delikleri tek tek çizilen kısa kirişte etkin malzeme %8,5 yumuşak (uzununda %4,0) Karar: PASS.
- Dilim: [FD_L04_sandwich_beam](../foundations/prereg/FD_L04_sandwich_beam.md)
- Kod: `core/sandwich_beam.py:SandwichBeam`, `core/sandwich_beam.py:CoreCurve`, `core/sandwich_beam.py:failure_map`, `core/sandwich.py:SandwichSection`
- Test: `test_sandwich_beam.py`, `test_sandwich.py`
- İddia: `sandwich_in_bending`
- Eski dilimler: SD5, SD7b

### L05 — Composite fatigue and stiffness degradation

G3 · **MISSING → EXISTING_VERIFIED** · önkoşul: L03, F03, F04, M06

- **Var:** `core/ply_fatigue.py`; veri dışına çıkan ömürler adıyla söylenir; ölçülmüş kuponlar `against` ile yan yana konur; metal yorulma eğrisi kabul edilmez.
- **Eksik:** ölçülmüş kupon verisi NOT VERIFIED (kümeler buradan indirilemiyor); delaminasyon, çatlak sayısı, sıcaklık ve nem, kürlenme gerilmesi; analiz dosyasından kullanım.
- **Bu programda:** Tabakaların tekrarlı yük altındaki ömrü ve yumuşaması: ölçülmüş S–N eğrilerinden sabit ömür diyagramı, elyaf ve matris ayrı, kalan dayanım ve rijitlik, yumuşayan tabakadan ötekilere geçen gerilme, sırayla kırılma, sönen enerji. İki kademeli yük kapalı formülle 1e-12, çapraz katlı laminat SciPy çözümüyle 1,2e-5 (mertebe 1,89), enerji iki yoldan 1e-10; yarı ömürdeki laminatın kabuk elemanlarıyla frekansı ilk halinin 0,943'ü. Kestirim iddiası yok: her sonuç `validated = False` taşır Karar: PASS.
- Dilim: [FD_L05_ply_fatigue](../foundations/prereg/FD_L05_ply_fatigue.md)
- Kod: `core/ply_fatigue.py:LaminateFatigue`, `core/ply_fatigue.py:ConstantLife`, `core/ply_fatigue.py:PlyFatigue`, `core/laminate_section.py:LaminateSection`
- Test: `test_ply_fatigue.py`
- İddia: `plies_that_wear`

### L06 — Layup, thermal prestress and modal coupling

G4 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: L02, D01, H02

- **Var:** `LaminatedShell.modes(N=…)`, `FrequencyRatio(under=…)`, dosyada `{type: frequency, under: [yük durumu]}`; bütün katlı arama da bunu kullanıyor.
- **Eksik:** eğilmiş (burkulma sonrası) şekil etrafında titreşim yok; ölçüm yok: NOT VERIFIED.
- **Bu programda:** Isıtılan ya da soğuyan laminatın titreşimi: serbest ısıl eğrilik klasik laminat kuramına 6e-11, iki metalli şerit Timoshenko'ya 3e-12; desteklenmiş çapraz katlı plakada dört frekans %0,6–1,0, burkulma sıcaklığında en alt frekans sıfıra iniyor, ötesinde eksi. Kat açısı ve kalınlığa türevler 6e-11 (plan 1e-5), burkulmuş hâlde de. Katmanlı katı hücrelerle kabuk iki ağın limitinde %0,17, ön gerilme altında %0,65. Kaçan sınır: kayıtlı ağlarda %3,7 ve %5,6 (sınır %2), ağ hatası Karar: PASS.
- Dilim: [FD_L06_heated_laminates](../foundations/prereg/FD_L06_heated_laminates.md)
- Kod: `fem/laminated_shell.py:LaminatedShell`, `optimization/laminate_responses.py:FrequencyRatio`, `optimization/laminate_responses.py:membrane_forces`, `optimization/laminate_design.py:LaminateModel`
- Test: `test_heated_laminates.py`, `test_laminate_study.py`, `test_laminate_yaml.py`
- İddia: `laminated_shell`, `heated_laminates`
- Eski dilimler: SD2, SD8


## WP07 — Structural Dynamics & Vibration

7 EXISTING_VERIFIED.

### D01 — Shared modal/FRF on beam shell solid and prestress

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T05, S05, C03, C04

- **Var:** Her doğrusal yapı için sayılmış modlar, kütle payları, çok girişli yanıt ve sınırı; malzeme başına kayıp katsayısı (modlar bağlaşır, küçük model kullanılır); dosyadan modlar, yanıt, sınırlar, noktaya kütle.
- **Eksik:** modları bağlayan tekil sönümleyici için modal yanıt yok (küçük model var); ölçülmüş bir frekans yanıtı karşılaştırılmadı.
- **Bu programda:** Modal analiz ve frekans yanıtı artık bağlı parça, referans noktası, eğik mesnet, mafsal ve kirişle çalışıyor; yük altındaki parça ve kiriş dahil. Kapalı çözümlerle %0,01–0,1 (serbest kiriş, çekilen kiriş, uçta kütle), ince plaka %0,8; CalculiX ile frekanslar 7e-5, %2 sönümlü yanıt 1e-4, ön yüklü frekanslar 3,4e-4. 6 modla yanıt doğrudan çözümden %0,98 ve hep sınırın içinde. Dosyada `response`: banttaki en büyük genlik kanıtlı aralıkla, rezonanslarda çevrimin en kötü anındaki gerilme Karar: PASS.
- Dilim: [FD_D01_common_dynamics](../foundations/prereg/FD_D01_common_dynamics.md)
- Kod: `fem/modal_analysis.py:StructuralModel`, `fem/frequency_response.py:FrequencyResponse`, `fem/mesh/stability.py:vibrating`, `fem/mesh/swing.py:worst_instant`, `fem/frame.py:Frame`, `execution/vibration.py:shake`
- Test: `test_common_dynamics.py`, `test_modal_analysis.py`, `test_frequency_response.py`, `test_fe_benchmarks.py`, `test_frame.py`
- İddia: `vibration_of_parts`, `counted_modes`, `largest_response_of_a_band`
- Eski dilimler: DY8, DY11, GA10

### D02 — Craig–Bampton, Guyan and component mode synthesis

G3 · **MISSING → EXISTING_VERIFIED** · önkoşul: D01, C07

- **Var:** Ayrı indirgenen, saklanan ve yeniden kullanılan parça; `InterfaceMap` ile bağ; parça başına sönüm; yanıttaki değişimin birinci mertebe kestirimi (farkın 0,96–1,14'ü); arayüz hareketi ve kuvveti geri alınıyor.
- **Eksik:** arayüzün kendisi indirgenmiyor; serbest arayüzlü modlar yok; yanıt için kanıtlı sınır yok, kestirim var.
- **Bu programda:** Parçalar ayrı ayrı indirgenip (Craig–Bampton, Guyan) uymayan ağlardan bağlanıyor; bütünün her frekansı için küçük matrislerden iki taraflı kanıtlı sınır (12 durum × 12 frekans, hepsi sınırın içinde). Durağan yanıt tam (4e-11). 'Bandın iki katı' kuralı yetmedi: frekans %3,2, yanıt %12,8 (ön kayıtlı sınır %2, kaçtı); sınırlardan seçilen modlarla 7,5e-5 ve 3,8e-4. 16 056 bilinmeyen 490'a iniyor, 40 yanıt 35 s yerine 15 s Karar: PASS.
- Dilim: [FD_D02_component_modes](../foundations/prereg/FD_D02_component_modes.md)
- Kod: `fem/component_modes.py:reduce_part`, `fem/component_modes.py:join_parts`, `fem/component_modes.py:synthesis`, `fem/component_modes.py:JoinedParts`
- Test: `test_component_modes.py`
- İddia: `parts_reduced_one_by_one`

### D03 — Random vibration, shock and multi-support excitation

G3 · **EXISTING_VERIFIED** · önkoşul: D01

- **Var:** Birbirine bağlı girdiler, taban ve ayrı mesnet hareketi, zarfla değişen girdi, Lyapunov ve benzetim ile; şok spektrumu ve mod birleştirme.
- **Eksik:** ölçülmüş titreşim yok.
- Kod: `fem/multi_axis_random.py:MultiAxisRandom`, `core/cross_spectra.py`, `core/shock.py:shock_spectrum`, `fem/base_motion.py:BaseMotion`
- Test: `test_multi_axis_random.py`, `test_base_motion.py`, `test_vibration.py`
- İddia: `random_vibration_on_several_axes`, `base_motion`
- Eski dilimler: DY16, SD9

### D05 — Rotor and rotating structures extension

G3 · **EXISTING_VERIFIED** · önkoşul: D01, C03

- **Var:** Dönen katılar: girdap, sayım, kritik hız, yataklar, dönmenin sertleştirmesi, Floquet; iki serbestlikli rotor, gerilmeli kiriş, Bryan halkası.
- **Eksik:** dönen kabuk reddediliyor; kiriş rotor yok.
- Kod: `fem/rotating.py:RotatingStructure`
- Test: `test_rotating.py`
- İddia: `rotating_structures`
- Eski dilimler: DY17

### D06 — Experimental modal analysis and model updating

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: D01, M07, V04

- **Var:** H1, H2, uyum, varyans; çok modlu uydurma; MAC ile eşleşme; `limits: modal_test`; ölçümün göremediği sayının adı söyleniyor (E ile ρ birlikte).
- **Eksik:** ölçülmüş plaka verisi NOT VERIFIED (açık küme buradan indirilemiyor); UFF okuma, yalnız çıkıştan tanılama yok.
- **Bu programda:** Kayıttan (çekiç ya da sürekli gürültü) tepkiye, tepkiden hata paylı modlara: 120 yapay ölçümün hepsinde beş mod, hatalar hata paylarının 0,98–1,04 katı; pencerenin rezonansı genişletmesi modelin içinde, iki çizgilik rezonansta sönüm %0,9. Dosyada `modal_test`: şekle göre eşleşme, ayrılan algılayıcı (%0,6 açıklanmıyor), dosyadaki sayının aranması (E 66,006; gerçeği 66). Bağımsız kod `sdypy-EMA` ile frekans 2,5e-6, sönüm 1,1e-4 Karar: PASS.
- Dilim: [FD_D06_modal_test](../foundations/prereg/FD_D06_modal_test.md)
- Kod: `solvers/modal_test.py:fit_modes`, `solvers/modal_test.py:frequency_responses`, `execution/part_modal_test.py:compare_with_test`, `configuration/modal_test_section.py:read_modal_tests`, `optimization/identification.py:identify`, `solvers/mode_identity.py`
- Test: `test_modal_test.py`, `test_mode_identity.py`, `test_reduced_response.py`
- İddia: `modes_of_a_test`
- Eski dilimler: DY13, DY9

### D04 — Time integration, nonlinear vibration and contact dynamics

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T03, S04, D01

- **Var:** Dosyada `motion` ve `floor`, sınır `motion`; adımın iki katıyla ikinci koşu belirsizliğe giriyor; genelleştirilmiş-α, Newmark, merkezi fark, harmonik denge, dallar, Floquet, ani yük önceden vardı.
- **Eksik:** harekette sürtünme, akma ve büyük dönme yok; ölçülmüş düşme deneyi NOT VERIFIED.
- **Bu programda:** Çarpan, sıçrayan ve zemine düşen parçalar: her adımda enerji dengesi son basamağa kadar kapanır (500 çarpmadan sonra 6e-13), çarpma hiçbir zaman enerji eklemez. Duvara çarpan çubuk (St Venant) kuvvet 1,0013, itme 0,994; kısa çubuk uzununa çarpınca momentumunun binde 1,4'ü kalır; aynı matrislerin olaydan olaya izlenmesiyle 2,5e-4 (birinci mertebe); CalculiX `*DYNAMIC` ile 100 adımda 1,4e-7. Yalnız iten rijit zemin (`floor`): Hertz silindiri −0,25 %, kaldırılan şerit 1,0009 Karar: PASS.
- Dilim: [FD_D04_motion](../foundations/prereg/FD_D04_motion.md)
- Kod: `fem/mesh/motion.py:Motion`, `fem/mesh/motion.py:impulses`, `execution/part_motion.py:follow`, `configuration/motion_section.py:read_motions`, `fem/mesh/model.py:ElasticModel`, `fem/transient.py`, `solvers/periodic.py`
- Test: `test_motion.py`, `test_nonlinear_vibration.py`, `test_vibration.py`
- İddia: `parts_in_motion`
- Eski dilimler: DY15, DY18

### D07 — Generalized vibration responses for design

G5 · **EXISTING_VERIFIED** · önkoşul: D01, D02, D03, S07

- **Var:** Bant tepesi, bant ortalaması, izlenen mod, gerilme ve yorulma yanıtları, tam türevleri; modların kesiştiği yerde de.
- **Eksik:** şok spektrumu yanıtı yok; kanıtlı sınırlar yalnız piksel ve voksel parçalarda.
- Kod: `optimization/band.py`, `optimization/mode_tracking.py`, `optimization/fatigue.py`
- Test: `test_band_design.py`, `test_mode_identity.py`, `test_multiaxial_fatigue.py`
- İddia: `design_for_a_band`
- Eski dilimler: DY14, DY9, DY19


## WP08 — Acoustics & Vibroacoustics

6 EXISTING_VERIFIED.

### A01 — Acoustic scalar FE and cavity modes

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: C02, S05, C05

- **Var:** Helmholtz sonlu elemanı, rijit ve yumuşak yüzler, hareketli duvar, nokta kaynak, kayıplı ve birden çok akışkan, ses düzeyi (`fem/mesh/acoustics.py`).
- **Eksik:** ölçülmüş bir ses alanıyla karşılaştırma NOT VERIFIED.
- **Bu programda:** Kapalı hacimlerin doğal frekansları sayılarak bulunuyor (on iki frekansta en çok %0,73; sıfır frekans tam sıfır), harmonik basınç alanı kapalı çözüme 2. ve 4. mertebede yaklaşıyor. NGSolve ile fark en çok 5,6e-4. Isı iletiminin elemanları ve matrisleri kullanıldı, ikinci bir eleman yazılmadı Karar: PASS.
- Dilim: [FD_A01_sound](../foundations/prereg/FD_A01_sound.md)
- Kod: `fem/mesh/acoustics.py:SoundModel`
- Test: `test_sound.py`
- İddia: `sound_in_a_fluid`

### A02 — Acoustic impedance, absorption and damping

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: A01, S02

- **Var:** `SoundModel.lining` (sayı ya da ω fonksiyonu), `SoundField.power` bilançosu.
- **Eksik:** gerçek kaplamaların empedansı kullanıcı girdisi; zaman uzayında yalnız sabit gerçek empedans.
- **Bu programda:** Karmaşık ve frekansa bağlı empedans: yansıma 3e-4 içinde, güçten hesaplanan yutma 6e-4 içinde ve hep 0 ile 1 arasında; güç bilançosu yuvarlamaya kadar kapanıyor. Gerçek kısmı eksi olan empedans reddediliyor Karar: PASS.
- Dilim: [FD_A01_sound](../foundations/prereg/FD_A01_sound.md)
- Kod: `fem/mesh/acoustics.py:SoundModel`
- Test: `test_sound.py`
- İddia: `sound_in_a_fluid`

### A03 — Exterior radiation and PML

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: A01, A02

- **Var:** küresel ve düzlem dalga sınırı, kutu ve küre için emici katman (PML), yüzey integraliyle uzak alan, rijit düzlemlerde görüntü.
- **Eksik:** sınır elemanı (BEM) yok: planda isteğe bağlı.
- **Bu programda:** Açık ortama ışıma: nefes alan küre ka = 0,5–5'te en çok %0,48, güç 5e-4, ağın dışındaki 5 m'de 2,2e-4; sallanan küre katmanla 2,4e-4 (tek dalga için yazılan sınır koşulu %8,6 yanılıyor). Emici katmanın kalınlığı ve frekansı tarandı Karar: PASS.
- Dilim: [FD_A01_sound](../foundations/prereg/FD_A01_sound.md)
- Kod: `fem/mesh/acoustics.py:SoundModel`, `fem/mesh/acoustics.py:SoundField`
- Test: `test_sound.py`
- İddia: `sound_in_a_fluid`

### A04 — Two-way vibroacoustic coupling

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: A01, C07, D01

- **Var:** `WetStructure`: parça, çerçeve, kabuk ya da dönel gövde ile akışkan; harmonik yanıt, ortak doğal frekans, zaman.
- **Eksik:** ölçülmüş bir yapıyla karşılaştırma NOT VERIFIED; serbest yüzey dalgası ve akış yok.
- **Bu programda:** Yapı ile akışkan aynı denklemlerde: su dolu kutunun üstündeki esnek duvarda beş ortak frekans en çok %0,22, denk düşmeyen ağlarla da; NGSolve ile fark %0,2. Islak yüzde iki yandan hesaplanan güç 4e-12 içinde aynı (plan 1e-5). Ortak frekanslar sayılıyor. İlk koşu, birlikte çözümde basıncın altı hanede kaldığını gösterdi (koşul sayısı 3e11); 80 bitlik artıkla düzeltildi Karar: PASS.
- Dilim: [FD_A04_wet_structures](../foundations/prereg/FD_A04_wet_structures.md)
- Kod: `fem/mesh/vibroacoustics.py:WetStructure`
- Test: `test_wet_structures.py`
- İddia: `structure_and_fluid_together`

### A05 — Transmission loss, sound power and vibroacoustic outputs

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: A03, A04

- **Var:** `passage` (gelen, dönen, geçen, yutulan güç; tablo, birimler, model bilgisi), `transmission_loss`, `insertion_loss`, `radiation_efficiency`, `directivity`, bantlar.
- **Eksik:** yalnız dik geliş; yayılı alan, sonlu panelin test açıklığı ve ölçülmüş iletim kaybı yok: NOT VERIFIED.
- **Bu programda:** Ses iletim kaybı: tek duvar kütle yasasına 7e-5 dB, çift duvar kesin katman çözümüne 3e-4 dB (plan 1 dB); duvara gömülü piston: ışıma verimi 1,3e-4. Bant değeri güçlerin toplamından; araya koyma kaybının başka bir sayı olduğu kapalı boruda 4 dB farkla gösterildi Karar: PASS.
- Dilim: [FD_A04_wet_structures](../foundations/prereg/FD_A04_wet_structures.md)
- Kod: `fem/mesh/vibroacoustics.py:passage`, `fem/mesh/vibroacoustics.py:Passage`
- Test: `test_wet_structures.py`
- İddia: `sound_through_a_wall`

### A06 — Acoustic and vibroacoustic design responses

G5 · **MISSING → EXISTING_VERIFIED** · önkoşul: A05, S07

- **Var:** `SoundingFrame`, `BandSound`, `between_frequencies`; örnek `examples/foundations/quiet_panel.py`.
- **Eksik:** yalnız çerçeve (düzlem şerit) kesitleri; uzayda plaka yok; ölçülmüş iletim kaybı yok; dağınık (her yönden gelen) ses yok; dosyadan (YAML) çalışmıyor.
- **Bu programda:** Ses artık tasarımın amacı ya da sınırı olabiliyor: bir yoldan geçen güç, bir yerdeki basınç düzeyi, yüzün hareketi, bir bandın iletim kaybı. Akışkan frekans başına bir kez yoğunlaştırılıyor, tasarım başına küçük bir sistem kalıyor. Kütle yasası ve türevi 2,6e-6, bütün türevler ≤ 4,3e-9. Aynı ağırlıkta basamaklı bir levha 100–300 Hz'de 17,2 yerine 21,2 dB geçiriyor (508 rastgele levhanın en iyisi 19,5); gerçek yüzleriyle T6 katı olarak 21,2 dB, NGSolve ile en çok 0,19 dB fark. 20 Hz aralıklı bir listenin, tepeyi 11,7 dB kaçırdığı gösterildi. Kaçırılan beklenti: eşit rijitlikte 2 dB kazanç hafiflik değil 3,3 % ağırlık getiriyor. Karar: PASS.
- Dilim: [FD_A06_sound_of_a_design](../foundations/prereg/FD_A06_sound_of_a_design.md)
- Kod: `optimization/sound.py:SoundingFrame`, `optimization/sound.py:BandSound`, `optimization/sizing.py:sizing_study`, `fem/mesh/vibroacoustics.py:WetStructure`
- Test: `test_sound_of_a_design.py`, `test_wet_structures.py`, `test_shape_and_sizes.py`
- İddia: `sound_as_a_limit`


## WP09 — Aeroelasticity

7 EXISTING_VERIFIED.

### E01 — Typical section: plunge/pitch and steady aerodynamics

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: D01, S05

- **Var:** `TypicalSection` (kütle, statik moment, atalet, yaylar, sönümleyiciler), `Aeroelastic.divergence`.
- **Eksik:** kumanda yüzeyi yok.
- **Bu programda:** İki yaylı kanat kesiti: ıraksama hızı 50 rastgele kesitte ve durağan akıştaki bütün kökler kapalı çözüme 2e-16; hava yoğunluğu ve hız sıfıra giderken doğru sınırlar. İşaret ve birim kuralları modül notunda Karar: PASS.
- Dilim: [FD_E01_section](../foundations/prereg/FD_E01_section.md)
- Kod: `fem/aeroelastic.py:TypicalSection`, `fem/aeroelastic.py:Aeroelastic`
- Test: `test_aeroelastic_section.py`
- İddia: `airfoil_on_two_springs`

### E02 — Unsteady typical section and flutter

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: E01

- **Var:** `theodorsen`, pozitif ağırlıklı gecikme terimleri, `Aeroelastic.flutter`, `follow`.
- **Eksik:** rüzgâr tüneli deneyi, kalın profil ve ayrılma yok: NOT VERIFIED.
- **Bu programda:** Çırpınma: levhadaki girdapların integral denklemiyle (Theodorsen kullanmadan) hesaplanan hız ve frekansla fark 5e-7. Büyüyen hareketlerin sayısı kesin denklem için Rouché koşuluyla sayılıyor: 120 sayımda yanlış yok. Hangi hızlara bakıldığı raporda yazıyor; dallar adını koruyor Karar: PASS.
- Dilim: [FD_E01_section](../foundations/prereg/FD_E01_section.md)
- Kod: `fem/aeroelastic.py:Aeroelastic`, `core/unsteady_airfoil.py:theodorsen`, `core/unsteady_airfoil.py:wagner_lags`
- Test: `test_aeroelastic_section.py`
- İddia: `airfoil_on_two_springs`

### E03 — Lifting-line/strip and VLM steady aero

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: E01, C07

- **Var:** `LiftingSurface` (ok açısı, sivrilme, ayna, Mach), `loads`, `StripAir`; `Frame.carries`, `interface_map` (section).
- **Eksik:** düzlem dışı kuyruk ve kanatçık, gövde yok.
- **Bu programda:** Girdap kafesi: DLR'nin PanelAero programıyla aynı kafeste basınçlar 4e-16 aynı; elipsin indüklenmiş sürüklemesi en küçük değerin %0,05'i içinde. Kuvvet, moment ve iş iki ağ arasında 1e-16 korunuyor. Kaçan sınırlar: açıklık oranı 10 dikdörtgende Prandtl çizgisinden %3,6 az taşıma (sınır %3), dikdörtgenlerde sürükleme %3–4 az (sınır %1); çizgi kare uçlarda kaba Karar: PASS.
- Dilim: [FD_E03_wings](../foundations/prereg/FD_E03_wings.md)
- Kod: `fem/lifting_surface.py:LiftingSurface`, `fem/flexible_wing.py:StripAir`, `fem/interface_map.py:interface_map`
- Test: `test_lifting_surface.py`
- İddia: `lift_of_wings`

### E04 — Static aeroelastic wing and divergence

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: E03, D02, T05

- **Var:** `FlexibleWing.deflected`, `divergence`, `Divergence.change`.
- **Eksik:** büyük yer değiştirme yok; yük altında değişen modlar yok.
- **Bu programda:** Kanat ıraksaması: burulan kanat kapalı çözüme 2,6e-4, ok açılı kanat (−0,35 ve 0,05 rad) polinomlu bağımsız çözüme 9e-5; açıklık boyunca burulma 5,7e-4; ıraksamanın rijitliğe türevi 7e-11. Kafesle ıraksama Prandtl çizgisine %1,3–2,0 Karar: PASS.
- Dilim: [FD_E03_wings](../foundations/prereg/FD_E03_wings.md)
- Kod: `fem/flexible_wing.py:FlexibleWing`, `fem/flexible_wing.py:Divergence`
- Test: `test_lifting_surface.py`
- İddia: `wings_that_give_way`

### E05 — DLM or rational unsteady lifting-surface coupling

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: E02, E03, D02

- **Var:** `LiftingSurface.normalwash`, `FlexibleWing.in_stream`, `RationalAir.fit`.
- **Eksik:** AGARD çırpınma hızı ve profil kalınlığı bellekten, Yates raporu okunmadı; transonik akış hariç.
- **Bu programda:** Salınan kanat (doublet kafesi, 0 ≤ M < 1): çekirdek modül notunda türetildi; ilk koşuda işareti yanlıştı, bunu Theodorsen ve PanelAero gösterdi. Şimdi kuvvetler PanelAero'ya en çok %0,54, sonsuz kanat Theodorsen'e %1,7. Goland kanadı: şeritlerle kesin çözüme %0,10, kafesle PanelAero matrislerine %0,06. AGARD 445.6 (M = 0,499): doğal frekanslar %4 içinde, çırpınma hızı deneyden %6 yüksek, frekansı %16 yüksek (sınır %10, kaçtı). Kaçan bir sınır daha: 4×10 ile 6×16 panel arasında %2,1 (sınır %2) Karar: PASS.
- Dilim: [FD_E03_wings](../foundations/prereg/FD_E03_wings.md)
- Kod: `fem/lifting_surface.py:LiftingSurface`, `fem/flexible_wing.py:FlexibleWing`, `fem/aeroelastic.py:RationalAir`
- Test: `test_lifting_surface.py`
- İddia: `lift_of_wings`, `wings_that_give_way`

### E06 — Gust response and aeroelastic time domain

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: E02, E04, D04

- **Var:** `Aeroelastic.response`, `gain`, `rms`; `one_minus_cosine`, `dryden`, `von_karman`; enerji kaydı.
- **Eksik:** kafes yöntemli kanatta sağanak kuvveti yok (yalnız şeritlerde); uçuş sertifikası iddiası yok.
- **Bu programda:** Sağanak: zaman çözümü kesin fonksiyonlu frekans çözümüyle kesitte %0,04, kanatta %0,02 (plan %3). Gecikme terimleri pozitif ağırlıklı, bu yüzden her terim sayısında kararlı ve nedensel. Tek sağanakta yük katsayısı bilinen formüle %1,5; Dryden türbülansı Lyapunov denklemine %0,07 Karar: PASS.
- Dilim: [FD_E01_section](../foundations/prereg/FD_E01_section.md), [FD_E03_wings](../foundations/prereg/FD_E03_wings.md)
- Kod: `fem/aeroelastic.py:Aeroelastic`, `core/unsteady_airfoil.py:kussner_lags`, `core/unsteady_airfoil.py:one_minus_cosine`
- Test: `test_aeroelastic_section.py`, `test_lifting_surface.py`
- İddia: `airfoil_on_two_springs`, `wings_that_give_way`

### E07 — Aeroelastic design and composite tailoring

G5 · **MISSING → EXISTING_VERIFIED** · önkoşul: E04, E05, L06, O01

- **Var:** `SpeedRatio`, `DesignedWing`, `Aeroelastic.change`, `FlexibleWing.whole`; örnek `examples/foundations/tailored_wing.py`.
- **Eksik:** ölçülmüş çırpınma hızı yok; tabakalar sürekli kalınlıklı; dış biçim tasarım değişkeni değil; ses altı ince kanat; dosyadan (YAML) çalışmıyor; uçuşa elverişlilik iddiası yok.
- **Bu programda:** Iraksama ve çırpınma hızları tasarımın sınırı olabiliyor; türevler tam yapının tam kuvvetli sınır noktasından geliyor (profilde ≤ 2,5e-11, şeritlerde 1,8e-11, kafeste 3,2e-11, tabakalarda ≤ 1,0e-6). Öne süpürülmüş plaka kanat: aynı 30 m/s ve 30 mm için yarı-izotrop 37,5 g, dengeli dizilim 26,3 g, serbest açılar 24,4 g; ince ağda en düşük hızlar 30,4–31,3 m/s. PanelAero ile çırpınma hızı farkı 0,26 %. İki hareketin eşitlendiği yerde (30,07°) değerin tek türevi var, sıralama değişince adıyla yazılıyor. Deniz düzeyinden 10 km'ye dört yoğunlukta 30 m/s altında büyüyen hareket yok. Karar: PASS.
- Dilim: [FD_E07_wings_as_a_design](../foundations/prereg/FD_E07_wings_as_a_design.md)
- Kod: `optimization/flutter.py:SpeedRatio`, `optimization/flutter.py:DesignedWing`, `fem/aeroelastic.py:Aeroelastic`, `fem/flexible_wing.py:FlexibleWing`
- Test: `test_wings_as_a_design.py`, `test_lifting_surface.py`, `test_aeroelastic_section.py`
- İddia: `wings_as_a_design`


## WP10 — Thermomechanics & Coupled Multiphysics

6 EXISTING_VERIFIED.

### H01 — Thermal operators and temperature-dependent materials

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: T01, M06, S01

- **Var:** Durağan ve zamanda ısı iletimi, parça ve dönel cisim, bölge başına k(T) ve c(T), eksenler boyunca iletkenlik, tutulan sıcaklık, taşınım, akı, kaynak; adım hatası, aşma ve en sıcak an sonuçlarda; bir zamanın sıcaklıkları yük olur.
- **Eksik:** zamanla değişen sınır koşulları, döndürülmüş eksenli iletkenlik, ışınım (H03), erime.
- **Bu programda:** Analiz dosyasında sıcaklığa bağlı `k` ve `c` (tablo ya da kayıt yasası), eksenler boyunca iletkenlik ve zamanda ısı (`heat.time`). Seriyle en çok %0,27, sonlu hacim + SciPy BDF ile %0,13, CalculiX ile %0,16; her adımda ısı dengesi 4e-11; adım hatası birinci mertebe ve kestirimi gerçeğin 1,01–1,02 katı. Tablonun dışındaki sıcaklık yeri ve zamanıyla reddediliyor. Karar: PASS.
- Dilim: [FD_H01_heat](../foundations/prereg/FD_H01_heat.md)
- Kod: `fem/mesh/heat_model.py:HeatModel`, `fem/mesh/nonlinear_heat.py:NonlinearHeat`, `configuration/analysis.py:Analysis`
- Test: `test_heat_in_time.py`, `test_heat_analysis.py`, `test_nonlinear_heat.py`, `test_fe_benchmarks.py`
- İddia: `heat_in_parts`, `heat_in_time`
- Eski dilimler: GA9, NH

### H02 — Thermal stress and prestress transfer

G2 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: H01, T02

- **Var:** Hesaplanan sıcaklık parçaya yük olur; serbest şekil değişimi α(T)'nin integrali; hücre başına E(T); akma gerilmesi yerinin sıcaklığında; ısıl ön gerilmeyle burkulma ve yük altında frekans; geçmişlerde α(T).
- **Eksik:** ν(T); geçmişlerde E(T) ve σ_y(T); bir dosyada birden çok rijitlik durumu; yöne bağlı genleşme dosyadan verilemiyor.
- **Bu programda:** `alpha`, `E` ve `yield` dosyada tablo ya da kayıt yasası olabiliyor. Serbest parça gerilmesiz (8e-13), ince halka kapalı çözümle %0,06 (α(T)) ve SciPy ile %0,34 (α(T) + E(T)), CalculiX ile %0,30, ısınan kolonun burkulması %0,13. Bir kaydın oda sıcaklığındaki α'sı %5'ten çok sapıyorsa söyleniyor. Karar: PASS.
- Dilim: [FD_H02_thermal_stress](../foundations/prereg/FD_H02_thermal_stress.md)
- Kod: `fem/mesh/model.py:ElasticModel`, `configuration/analysis.py:Analysis`, `fem/mesh/stability.py:modes_under`
- Test: `test_thermal_stress.py`, `test_heat_analysis.py`, `test_stability.py`, `test_mesh_model.py`
- İddia: `thermal_stress`, `heat_in_parts`
- Eski dilimler: GA9, P

### H03 — Surface radiation and thermal network

G4 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: H01, C05

- **Var:** `HeatModel.radiation`, `enclosure`, `joint`, `rooms`; `SurfaceExchange.network` (ısıl ağ iletkenleri); dosyada `heat.boundaries: radiation, room` ve `heat.joints`; raporda görüş ve bağlantı tabloları.
- **Eksik:** aynasal yansıma, dalga boyuna bağlı yayma, gaz ışıması, birbirini gören dönel yüzeyler yok; deney yok: NOT VERIFIED.
- **Bu programda:** Birbirini gören yüzeyler arasında ışıma genel ağda: görüş katsayıları kapalı çözümlere 2e-16–2e-7, araya giren levhayla %0,03; karşılıklılık ve satır toplamı düzeltmeden sonra 1e-12, düzeltmeden önceki hata raporda. Kapalı odada kayıp 5e-15 (plan 1e-5), iki gri levha sekiz yüzle %0,07–0,12 (plan %2). CalculiX'in kendi görüş katsayılarıyla farkı sıcaklık düşüşünün %0,12'si; scikit-fem 9e-13 K. Isı, ağları uymayan parçalar arasında bağlantı iletkenliğiyle geçiyor (3e-12 K) Karar: PASS.
- Dilim: [FD_H03_radiation](../foundations/prereg/FD_H03_radiation.md)
- Kod: `fem/mesh/radiation.py:SurfaceExchange`, `fem/mesh/radiation.py:view_factors`, `fem/mesh/heat_model.py:HeatModel`, `core/heat_transfer.py:Enclosure`
- Test: `test_radiation.py`, `test_heat_transfer.py`, `test_steady_heat.py`
- İddia: `heat_radiation`
- Eski dilimler: TMD T8, TMD T1

### H04 — Two-way thermomechanical and dissipation coupling

G4 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: H02, M04, S04, C07

- **Var:** `SelfHeating`, `HistoryProblem.trial/accept`, `NonlinearHeat.accept`, `solvers.fixed_point`; dosyada `history.heating`; raporda enerji tablosu; örnek `warm_coupon.yaml`.
- **Eksik:** büyük şekil değiştirme, sıcaklıkla değişen rijitlik ve akma, sürtünme ısısı yok; ölçülmüş sıcaklık artışı yok: NOT VERIFIED.
- **Bu programda:** Parça ile ısısı her adımda iki yönlü: plastik ya da viskoz iş ısıtıyor, ısı şekil değiştiriyor, çekilen parça soğuyor (Kelvin). Enerji dengesi her denemede 1e-9'un altında kapanıyor; sırayla çözüm (hızlandırılmış turlar) ile tek seferde Newton 1e-12 aynı. Ani basınç altındaki tabaka serisine 320 adımda %0,5; plastik şerit %0,16; viskoz ısı %0,27; uydurulmuş çözümde yer değiştirme 3. mertebe. Kaçan iki sınır: 80 adımda erken sıcaklık %1,7 (sınır %1), iletimsiz halde karesel hücrelerde sıcaklığın mertebesi 2 (beklenti 3 yanlıştı) Karar: PASS.
- Dilim: [FD_H04_self_heating](../foundations/prereg/FD_H04_self_heating.md)
- Kod: `fem/mesh/self_heating.py:SelfHeating`, `solvers/fixed_point.py:fixed_point`, `fem/mesh/history.py:Trial`, `core/thermomechanics.py:AdiabaticPerzyna`
- Test: `test_self_heating.py`, `test_adiabatic.py`, `test_cure_slab.py`
- İddia: `work_and_heat`
- Eski dilimler: R5, TS04

### H05 — Fluid-structure coupling pilot

G4 · **MISSING → EXISTING_VERIFIED** · önkoşul: C07, T03, D04, H01

- **Var:** `WetStructure.history` (yamuk kuralı, enerji ve artık kaydı), `in_turns`.
- **Eksik:** akış (Navier–Stokes), hareket eden akışkan ağı yok: planın sınırı; ölçüm NOT VERIFIED.
- **Bu programda:** Pilot olarak akustik akışkan yükü seçildi. Suyun eklediği kütle kapalı çözüme 5e-6; çelik boruda su darbesi: basınç 0,9999, dalganın varışı %0,4. İki ayrı çözücünün sıra ile çözümü zamanda da var: düz turların çarpanı kütle oranı (0,5 için 0,499; 2 için 1,990), adım küçültmek kurtarmıyor; turlar birleştirilince üç turda yakınsıyor, olmazsa `NotCoupled` hatası. Kaçan sınırlar: ani itişte yarım metre sonra dalga cephesi %3,2 (sınır %2), o deneyde mertebe 1,1 ve aşırı rijit parçada enerji 1,8e-8; yumuşak itişte mertebe 1,96–2,00 Karar: PASS.
- Dilim: [FD_A04_wet_structures](../foundations/prereg/FD_A04_wet_structures.md)
- Kod: `fem/mesh/vibroacoustics.py:WetStructure`, `fem/mesh/vibroacoustics.py:NotCoupled`
- Test: `test_wet_structures.py`
- İddia: `structure_and_fluid_together`

### H06 — Thermal/FSI design response and thermal fatigue

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: H02, H04, F03, S07

- **Var:** `thermoelastic`, `thermomechanical` ve yanıtları; `heat.time`; `fatigue … between`; ısıyla `buckling`; ızgara tasarımı için `returned_part`.
- **Eksik:** ısınan parçada ölçülmüş ömür yok; sıcaklıkla değişen malzeme tasarımda yok; dönen parçanın dış çizgisinde yorulma endeksi sınırın 0,7 % üstünde (pay ayrıca istenmeli); akışkan–yapı tasarımı yok (planda isteğe bağlı).
- **Bu programda:** Isıl burkulma, başlat–durdur yorulması ve ısınırken oluşan gerilme artık tasarımın sınırı olabiliyor. Duvarlar arasında ısınan çubuk kapalı çözümle 6e-14; ısınan kolon Euler'in 0,34 % altında, çerçeve T6 hücreli bağımsız çözücüyle 0,14 %; bütün türevler ≤ 2,1e-10 (sınır 1e-5). Braketin dönen parçası öteki çözücülerle yeniden hesaplandı: sıcaklık −2,1 %, yer değiştirme −2,4 %, yorulma endeksi −7,2 %, burkulma çarpanı +5,1 % (sınır 5 %: kaçırıldı). Yolda en büyük gerilme sondakinin 1,47 katı olan bir örnekte, yalnız sona göre yapılan tasarım sınırı 1,21 kat aşıyor, bütün zamanlara göre yapılan 0,914'te kalıyor. Bulunan eksik: delikli parçalarda (csg, stl) ısıl gerilme “tekil matris” diye duruyordu; düzeltildi. Karar: PASS.
- Dilim: [FD_H06_heat_as_a_limit](../foundations/prereg/FD_H06_heat_as_a_limit.md)
- Kod: `fem/thermomechanical.py:ThermoMechanicalInTime`, `fem/thermoelastic.py:ThermoElasticPhysics`, `optimization/fatigue.py:FatigueIndex`, `optimization/buckling.py`, `optimization/returned_part.py:returned_part`, `configuration/components/thermal.py`
- Test: `test_heat_as_a_limit.py`, `test_thermomechanical.py`, `test_multiaxial_fatigue.py`
- İddia: `heat_as_a_limit`
- Eski dilimler: TMD T4


## WP11 — Structural Design Optimization

7 EXISTING_VERIFIED.

### O01 — Unified response and derivative contract

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: C01, S07, V02

- **Var:** `Meaning` (büyüklük, türev, yer, varsayım); `describe_responses`, `check_responses`, `confirm_result`, `model_digest`; `toporlogy validate DOSYA --derivatives`; özet ve raporda birim, model özeti, varsayımlar.
- **Eksik:** kırık noktalarda optimizatörün kullanabileceği altgradyan kümesi yok (planın sınırı).
- **Bu programda:** Her yanıt ne olduğunu söylüyor: büyüklüğü (birim ondan çıkıyor), türevi, türevin nerede olmadığı, varsayımları. 71 yanıt sınıfı ve 14 fizik beyanlı; 13 yanıtın boyutu üç birim düzeninde 1e-13. Türevler uzatılmış farklarla: basit hallerde 1e-6, ısı ve akışla birlikte 1e-5 sınırının altında (ölçülen en çok 8e-10); katmanlı kiriş −%0,09 ve −%0,2, ısı duvarı 1e-11. Modelin özeti: başka yük, malzeme, mesnet ya da sınırla yazılmış sonuç ve kontrol noktası reddediliyor. İki eski açık bulundu ve kapandı: türevi kopmuş bir amaç “yakınsadı” diyordu, başka modelin kontrol noktası sessizce sürdürülüyordu. Kaçan sınır: ince kirişte enerji eşitliği 3,4e-10 (sınır 1e-10) Karar: PASS.
- Dilim: [FD_O01_responses](../foundations/prereg/FD_O01_responses.md)
- Kod: `optimization/contract.py:check_responses`, `optimization/contract.py:model_digest`, `optimization/contract.py:confirm_result`, `optimization/responses.py:Meaning`, `optimization/compose.py`, `optimization/implicit.py`, `optimization/events.py`, `optimization/checkpoint.py`
- Test: `test_response_contract.py`, `test_gradients.py`, `test_taylor_remainder.py`, `test_compose.py`, `test_implicit.py`, `test_events.py`, `test_checkpoint.py`
- İddia: `declared_derivatives`, `derivative_events`
- Eski dilimler: SC4

### O02 — Size, shape and multi-material design

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: O01, C05, M06

- **Var:** `shape_study`, `ShapeModel`, `motion_field`, `ShapeStress`, `ShapeVolume`; `sizing_study`, `SizedFrame`, `SizedGroup`, `FrameStress`, `FrameFrequency`; ayrıca katman kalınlığı ve açısı, çok fazlı malzeme, lif yönü.
- **Eksik:** dosyadan biçim ve kesit tasarımı yok (yalnız Python); profil listesinden seçim yok.
- **Bu programda:** Parçanın dış çizgisi ve çerçeve kesitlerinin ölçüleri artık tasarım değişkeni. Biçim: iki yönde çekilen levhada daire delik elipse dönüyor (a/b = 1,997, kuram 2), kenar gerilmesi 2,999 (kuram 3); iç basınçlı silindirde duvar Lamé'nin değerine 24 hücreyle 9e-5; sonuç yeniden ağlanınca enerji 1,8e-7, en büyük gerilme 3,046. Türevler 1e-10. Hücreleri katlayan tasarım reddediliyor. Kesitler: Svanberg'in konsolu 1,340 ve kapalı çözüme 4e-12; gerilme sınırındaki kademeli konsol 5e-8; frekans için en hafif çerçeve SLSQP'ye 1e-10. Kaçan sınırlar: kayıtlı ağda kenar gerilmesi %4,07 eşit (sınır %4), iç yarıçap 1,0005e-3 (sınır 1e-3); ağ ve terim sayısı hatası, incelince kapanıyor Karar: PASS.
- Dilim: [FD_O02_shape_and_sizes](../foundations/prereg/FD_O02_shape_and_sizes.md)
- Kod: `optimization/shape.py:shape_study`, `optimization/shape.py:ShapeModel`, `optimization/shape.py:motion_field`, `optimization/sizing.py:sizing_study`, `optimization/sizing.py:SizedFrame`, `fem/frame.py:Frame`, `optimization/laminate_design.py`, `design/phases.py`, `design/orientation.py`
- Test: `test_shape_and_sizes.py`, `test_frame.py`, `test_laminate_study.py`, `test_multi_material.py`, `test_material_design.py`
- İddia: `outline_and_sections_as_a_design`
- Eski dilimler: SD2

### O03 — General mesh black-white topology and manufacturing

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: O01, C06, C08

- **Var:** `cut_mesh`, `simplices`, `joined_cells`; `returned_part`, `measured_sizes`; süzgeçte `by_volume`; ağda `robust`, `schedule`, `heaviside_projection`; dosyada `returned_part` adımı (ağı yazar, sınırları yeniden hesaplar); voksel yolunda öteden beri var.
- **Eksik:** genel ağda çıkıntı (overhang) kısıtı ve bağlılık kısıtı yok; uzayda duvar kalınlığı denetimi küçük kutuda yakınsamadı.
- **Bu programda:** Genel ağda siyah-beyaz tasarım ve temsil ettiği gerçek parça. Parça, yoğunluk alanının dış çizgisi boyunca ağdan kesiliyor (daire ve küre kapalı çözümle, mertebe 2 ve 4; 40 rastgele yüzeyde hacim 3e-13), eski yüzlerin adları korunuyor, yükler ve mesnetler yeni ağda aynı adlarla bulunuyor. Yarım kiriş kareyle ve iki boylu üçgenlerle, aynı 2,4'lük duvarla: içeride gri yok, hacim 0,498 ve 0,501 (sınır 0,5), esneklikler %0,26 yakın, ortak alan %92, duvarlar 2,8, boşluklar 2,33–2,4; aynı parça CalculiX'te 3e-7. Kaçan sınır: uzayda üç hücrelik duvar koşuluyla bağlı tasarım bulunamadı; yalın izdüşümle esneklik yoğunluklarınkine %0,7, duvarlar yalnız ölçülüyor Karar: PASS.
- Dilim: [FD_O03_black_and_white](../foundations/prereg/FD_O03_black_and_white.md)
- Kod: `fem/mesh/cutting.py:cut_mesh`, `fem/mesh/cutting.py:simplices`, `optimization/returned_part.py:returned_part`, `optimization/returned_part.py:measured_sizes`, `optimization/robust.py`, `optimization/mesh_topology.py:MeshDensityFilter`, `configuration/mesh_post.py`, `post/pipeline.py`
- Test: `test_black_and_white.py`, `test_mesh_topology.py`, `test_mesh_yaml.py`, `test_robust.py`, `test_lengthscale.py`
- İddia: `part_of_a_design`
- Eski dilimler: MS, SC3

### O04 — Strength, buckling, fatigue and nonlinear limit responses

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: O01, T06, T07, F04

- **Var:** `CollapseLoad`, `ShapeDeviation`, `FatigueBlocks`, `MeshFatigueIndex`, `hold_on_the_part`, `limits_of_the_part`; YAML'de genel ağda `fatigue`, `buckling.exclude`, `returned_part.rounds`; örnekler `strong_mbb2d.yaml`, `arch_against_collapse.py`.
- **Eksik:** göçme sırasında akma (birim uzama akma sınırıyla karşılaştırılıyor); düzlem dışı burkulma; göçme yükü yalnız Python'dan; ölçülmüş dayanım, ömür veya göçme yok.
- **Bu programda:** Dayanım, yorulma, burkulma ve göçme yükü tasarımın sınırı; sınırlar yoğunluklarda değil, çizilen parçada ve hücreleri yarıya bölünen ağlarda tutuyor. Kirişte ilk parça izin verilenin 1,48 katı gerilmeyle çıktı, bir düzeltme turundan sonra 1,001 (alanın % 39,7'si). Sığ kemer kuramına göre göçme yükü L/h = 200'de % 0,12; genişliğe göre türev verilen sapmada ≤ 4,1e-10, en kötü sapmada ≤ 1,4e-6. Doğrusal burkulmayla tasarlanan 7,57 g kemer 100 N yerine 38,6 N taşıyor, göçme yüküyle tasarlanan 14,91 g kemer 100 N taşıyor (tek genişlik 16,56 g). CalculiX tuğlalarıyla fark + % 1,6 – + % 3,4; Poisson oranı olmadan ≤ % 0,10. Karar: PASS.
- Dilim: [FD_O04_limit_states](../foundations/prereg/FD_O04_limit_states.md)
- Kod: `optimization/collapse.py:CollapseLoad`, `optimization/returned_part.py:hold_on_the_part`, `optimization/mesh_responses.py:MeshFatigueIndex`, `optimization/fatigue.py:FatigueBlocks`, `configuration/mesh_post.py:limits_of_the_part`
- Test: `test_limit_states_of_a_design.py`, `test_imperfections.py`, `test_black_and_white.py`
- İddia: `limit_states_of_a_design`
- Eski dilimler: SC6, DY21

### O05 — Dynamic, acoustic and coupled design orchestration

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: O01, D07, A06, H06

- **Var:** `optimization.audit`: `audit`, `PartValue`, `at_equal_cost`; `quiet_panel.real_panel`.
- **Eksik:** üç fiziği birden taşıyan tek bir çalışma (ızgarada hem titreşen hem ısınan fizik yok); üç boyutlu parça; YAML'den çalışmıyor; ölçülmüş parça yok.
- **Bu programda:** Bitmiş bir tasarımın her yanıtı yeniden kurulan bir çalışmada, türevleri farklarla, değerleri çizilen parçada ve hata payıyla denetleniyor; saklanan değer kanıt sayılmıyor. Titreşen braket (150 Hz): yoğunluklarda % 0,49 iyi, parçada % 0,71 kötü, yani en katı brakete göre kazanç yok. Isınan braket: % 2 payla geçiyor, paysız dış hatta yorulma 0,1007/0,1 ile kalıyor; en katı rakip sıcaklığı % 2,1, yorulmayı % 3,1 aşıyor. Sessiz levha: 19,21 dB, gerçek yüzlerle 19,20 dB. Karar: PASS.
- Dilim: [FD_O05_audit](../foundations/prereg/FD_O05_audit.md)
- Kod: `optimization/audit.py:audit`, `optimization/audit.py:at_equal_cost`, `optimization/contract.py:confirm_result`
- Test: `test_audit_of_a_design.py`, `test_response_contract.py`
- Eski dilimler: DY14, TMD T4

### O06 — Robust, reliability and uncertainty-aware optimization

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: O01, M07, V06

- **Var:** `ReliableResponse`, `UncertainLimit`, `design_points`, `failure_probability`, `judge_probability`; dosyada yanıt `reliability` ve adım `reliability_check`; en kötü hal, ortalama, kuantil, CVaR.
- **Eksik:** ikinci mertebe düzeltme, zamanla yinelenen yük, rastgele biçim yok; Uncertis ile karşılaştırma NOT VERIFIED.
- **Bu programda:** Güvenilirlik kısıtı: sınırın aşılma olasılığı en çok p. Kapalı çözümlere 1e-15; 1e-6'lık olasılık 20 000 çekilişle %1,7 içinde; birinci mertebenin yarıya ve %0,2'ye düştüğü iki örnek gösteriliyor, bu yüzden dönen tasarım hep yeni çekilişlerle sınanıyor. p = 1e-3 için tasarım %35 ağır ve 0,00097 sıklıkta (0,00096–0,00098) aşıyor; ortalama yüke göre tasarım 0,497. 1000 çekilişte hiç aşım yoksa sonuç “karar verilemez” (üst uç 3,68e-3). Aralıklar 100 tekrarın 95'inde ve 96'sında doğru değeri içeriyor. Kaçan sınır: dışbükey olmayan örnekte ortalama için tasarım %0,7 geride (sınır %0,5), dışbükey hâlde değil Karar: PASS.
- Dilim: [FD_O06_reliability](../foundations/prereg/FD_O06_reliability.md)
- Kod: `optimization/reliability.py:ReliableResponse`, `optimization/reliability.py:UncertainLimit`, `optimization/reliability.py:failure_probability`, `optimization/reliability.py:judge_probability`, `optimization/uq.py`, `optimization/robust.py`
- Test: `test_reliability.py`, `test_uq.py`, `test_robust.py`, `test_viscoelastic_uncertain.py`
- İddia: `design_for_a_failure_probability`
- Eski dilimler: laminat_uq

### O07 — Optimizer convergence, feasibility and independent evaluation

G5 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: O01, O03

- **Var:** `Study.run(kkt_tol=…)`, `convex_bounds` (kanıtlı alt sınır ve en küçük aşım), `compare_starts`, `study_front`; bitiş nedenleri `kkt`, `infeasible`, `no_step`.
- **Eksik:** dışbükey olmayan problemde bütün uzaydaki en iyi iddiası yok (planın sınırı); ikinci mertebe koşulu sınanmıyor.
- **Bu programda:** Durma ölçütü artık birinci mertebe artığı olabiliyor (`run.kkt_tol`): biçilmiş dışbükey örnekte dört optimizatör de 1e-4'te duruyor ve kanıtlı alt sınırın en çok 4,1e-5 üstünde. Aynı dosya küçük adım ölçütüyle 0,052 artıkla “bitti” diyordu. Çözümü olmayan problem adıyla söyleniyor ve kalan aşım, mümkün olan en küçüğün (0,218) kanıtlı alt sınırı 0,210 ile veriliyor. Beş başlangıç arasında %3,7 fark; beş noktalı ödünleşim eğrisi sınırın en çok 5,7e-5 üstünde. Kaçan sınırlar: OC 3,0e-5 (sınır 1e-5), SiMPL %0,6, MMA iki noktada 1e-4'e inmiyor, ölçek değişince x 9,4e-6 oynuyor Karar: PASS.
- Dilim: [FD_O07_optimality](../foundations/prereg/FD_O07_optimality.md)
- Kod: `optimization/diagnostics.py:convex_bounds`, `optimization/benchmark.py:compare_starts`, `optimization/pareto.py:study_front`, `optimization/study.py`, `optimizers/mma.py`, `optimizers/gcmma.py`, `optimizers/oc.py`
- Test: `test_optimality.py`, `test_mma.py`, `test_gcmma.py`, `test_kkt_estimate.py`, `test_kkt_stop.py`, `test_benchmark.py`, `test_pareto.py`
- İddia: `optimum_and_its_bound`
- Eski dilimler: KS


## WP12 — Verification, Validation, Data and Scientific Assurance

8 EXISTING_VERIFIED.

### V01 — Baseline audit and capability reconciliation

G0 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: yok

- **Var:** İki eski program için makine-okur kayıt (93 iş ve 589 madde), iddia listesi, risk haritası, uyumluluk matrisi, bu programın 84 işinin kaydı; varsayım kaydı ve kaynakça, YKN sözleşmeleri ve kuramlarıyla bağlı.
- **Eksik:** DOI'ler Crossref ile karşılaştırılmadı (bu ortamın ağı izin vermiyor; CI işi hazır); 139 kaynak okunmadı.
- **Bu programda:** 84 işin hepsinin kaydı var ve her kaydın dayandığı dosya, fonksiyon, test ve iddia bir testle denetleniyor. 106 varsayımın her birinin tek adı var; iddialar, analiz raporları, kuramlar ve YKN aynı adı kullanıyor. Küçük yer değiştirme varsayımı artık her doğrusal çözümde hesaplanıyor. Her kaynağın ne kadarının okunduğu ayrı bir alanda; okunmamış kaynak YKN'de dayanak sayılmıyor. Karar: PASS.
- Dilim: [FD_V01_audit](../foundations/prereg/FD_V01_audit.md), [FD_V01b_assumptions_and_sources](../foundations/prereg/FD_V01b_assumptions_and_sources.md)
- Kod: `configuration/catalog.py`, `configuration/claims.py`, `configuration/assumptions.py:Assumption`, `configuration/bibliography.py:used_references`, `configuration/ykn_contracts.py:citation_contracts`, `execution/assumed.py:assumed`, `fem/mesh/second_order.py:second_order`
- Test: `test_foundation_plan.py`, `test_backlog.py`, `test_dynamics_program.py`, `test_catalog.py`, `test_claims.py`, `test_assumptions.py`, `test_ykn_contracts.py`
- İddia: `first_terms_of_large_displacements`
- Eski dilimler: SB6, DY

### V02 — Preregistration and benchmark manifest

G0 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V01

- **Var:** Birimleri ve boyutları denetlenen kıyas dosyaları (`science/benchmarks`), referansı görmeyen hesap fonksiyonları, bütün koşuları saklayan kayıt, `python -m toporlogy benchmarks` komutu; ayrıca 200'den fazla ön kayıt ve kıyas listesi.
- **Eksik:** planın 18 kıyasından beşi yazıldı; ötekiler kendi işleriyle gelecek.
- **Bu programda:** Beş kıyas ilk koşudan önce dosya olarak yazıldı ve hepsi sınırının içinde kaldı; birimsiz, referanssız, gerekçesiz ya da fazla iddialı dosya reddediliyor, çıkarılan ya da değiştirilen koşu fark ediliyor. Karar: PASS.
- Dilim: [FD_V02_benchmarks](../foundations/prereg/FD_V02_benchmarks.md)
- Kod: `configuration/benchmarks.py:read_manifest`, `execution/benchmark_runs.py:run_benchmark`, `execution/benchmark_cases.py:hole_in_a_plate`, `configuration/catalog.py:Benchmark`
- Test: `test_benchmark_manifests.py`, `test_limits_have_reasons.py`, `test_catalog.py`, `test_catalog_ledger.py`
- Eski dilimler: WP16, GA10

### V03 — Independent solver adapter and reproducible runs

G1 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V02, C01

- **Var:** CalculiX, NGSolve, scikit-fem, pyfe3d ve NEML ile karşılaştırmalar testlerin içinde; kullanıcı kendi analiz dosyasını `crosscheck` ile CalculiX'e hesaplatabiliyor: yer değiştirme, düğüm kuvveti, hücre gerilmesi, frekans; birim, yük, mesnet hatasını adıyla söyleyen rapor; bitmiş biçimde aktarılan her şey raporda yazılı.
- **Eksik:** temas, cıvata, yay, ısı iletimi ve doğrusal olmayan yasa aktarılmıyor; aynı komutun arkasında ikinci bir program yok; Abaqus yok (lisans).
- **Bu programda:** `python -m toporlogy crosscheck DOSYA` aynı parçayı CalculiX'e veriyor, sonucu her düğüm ve hücrede karşılaştırıyor ve girdi ile yanıtların özetini saklıyor. Depodaki on örnek (eğri hücre, yapıştırma, sıcaklık) yazılan bütün basamaklarda aynı: en çok 3,5e-7. Dosyaya elle konan on hatanın onu da bulundu, sekizinin nedeni sözle doğru söylendi. Program yoksa ya da parça aktarılamıyorsa NOT VERIFIED. Karar: PASS.
- Dilim: [FD_V03_other_program](../foundations/prereg/FD_V03_other_program.md)
- Kod: `execution/calculix.py:run_calculix`, `execution/calculix.py:with_its_points`, `execution/crosscheck.py:crosscheck`, `execution/crosscheck.py:likely_cause`, `execution/independent_codes.py:NotAvailable`
- Test: `test_crosscheck.py`, `test_mesh_model.py`, `test_fe_benchmarks.py`, `test_mesh_verification.py`, `test_neml_crosscheck.py`, `test_shell_crosscheck.py`
- İddia: `part_analysis`, `public_benchmarks`
- Eski dilimler: GA10, SB4

### V04 — Experimental data acquisition and calibration protocol

G1 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V02

- **Var:** Dört ölçüm kümesi dosyada (IM7/8552 katman ve iki delikli laminat, basılmış IN625), kaynağı ve ayrımı ile; yedi hazır ve üç engelli aday listede; indirilen dosyayı denetleyen komut; kümede sızıntı, birim ve eksik hücre denetimi.
- **Eksik:** hazır kümelerin dosyaları indirilmedi (ağ izni); sandviç eğilmesi için lisansı görülmüş küme yok.
- **Bu programda:** Ölçüm verilerinin tek listesi `science/datasets.yaml`: 14 küme, her birinin kaynağı, lisansı, koşulları, tekrar sayısı ve veri görülmeden yazılmış ayrımı var. Planın istediği yedi ailenin altısında kullanılabilir bir aday var; sandviç eğilmesinde lisans görülmediği için yok. Yeni bir ölçümle karşılaştırma YAPILMADI: çalışma ortamı zenodo.org'a erişemiyor. Karar: PASS.
- Dilim: [FD_V04_measured_data](../foundations/prereg/FD_V04_measured_data.md)
- Kod: `configuration/datasets.py:read_datasets`, `configuration/datasets.py:spot_check`, `optimization/measured_data.py:read_measured`
- Test: `test_datasets.py`, `test_measured_data.py`, `test_open_hole.py`, `test_ply_damage.py`, `test_in625_orientation.py`
- İddia: `open_hole_strength`
- Eski dilimler: SB5, SB5b

### V05 — Error budgets and engineering reporting

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V03, C06, S01

- **Var:** `ErrorBudget`, `mesh_study`, hücreleri bölen ve yeni düğümleri çizimin üstüne taşıyan `halved`; raporda tablo ve yakınsama eğrileri; üç ağın davranışı yoksa 'bilinmiyor'.
- **Eksik:** serbest katı, CAD ve kıvrık duvarda eğri yüz ilk ağın biçiminde kalıyor (raporda yazıyor); girdi saçılımı ve ölçüm payı dosyadan verilemiyor.
- **Bu programda:** Her sınırın hata payları altı kaynağa ayrı ayrı yazılıyor; bilinmeyen pay bilinmeyen kalıyor ve kararı açık bırakıyor. `analyse --meshes 3` iç içe ağlardan mertebe ve GCI veriyor: 112 kabul edilen çalışmanın %99,1'i gerçek değeri içeriyor; NAFEMS LE1 92,635 ± 0,041 (NGSolve 92,658); keskin köşede mertebe 1,091 (kuram 1,089). Zaman adımı payının ilk yolu kaçtı ve değiştirildi Karar: PASS.
- Dilim: [FD_V05_error_budget](../foundations/prereg/FD_V05_error_budget.md)
- Kod: `core/error_budget.py:ErrorBudget`, `core/error_budget.py:mesh_study`, `execution/mesh_study.py:study_meshes`, `fem/mesh/nested.py:halved`, `fem/mesh/recovery.py:estimate_error`, `core/verdict.py`, `execution/analyse.py:Outcome`
- Test: `test_error_budget.py`, `test_mesh_recovery.py`, `test_analysis_file.py`, `test_result_contract.py`
- İddia: `order_and_budget`, `estimated_error`
- Eski dilimler: GA5, GA7

### V06 — UQ, sensitivity and calibration bridge

G3 · **PARTIAL → EXISTING_VERIFIED** · önkoşul: V04, M07

- **Var:** Denetim yanlıştı: bağıntılı girdi U7'den beri vardı. Eklenenler: dosya bölümü, kupon tablosundan öngörü dağılımı, kısmi sıra bağıntıları, kalibrasyondan `ParameterSpace.of_fit`, hata bütçesine girdi payı, örnek.
- **Eksik:** ölçülmüş bir malzeme saçılımı yok (örneğin tablosu uydurma); nadir olay yöntemi ve uzayda saçılan alan yok.
- **Bu programda:** Dosyadaki sayılar saçılabiliyor (`scatter`, `--scatter`): sınırın kaçta kaç kez kaçtığı aralığıyla, karar olasılığa göre. Doğrusal ve bağıntılı lognormal durumlar kapalı çözümün %99,9 aralığında; beş kuponluk tablodan sonraki kupon %5,2 aşıyor (düz uydurmada %10,3); 40 sanal laboratuvarın 39'unda ölçülmemiş parçanın kuvveti aralıkta. UP4'ün eğimi 0,001 ile kaçtı Karar: PASS.
- Dilim: [FD_V06_scatter](../foundations/prereg/FD_V06_scatter.md)
- Kod: `execution/part_scatter.py:study_scatter`, `configuration/scatter_section.py:read_scatter`, `optimization/uq.py:ParameterSpace`
- Test: `test_part_scatter.py`, `test_uq.py`
- İddia: `numbers_that_scatter`
- Eski dilimler: laminat_uq

### V07 — Scientific claim and regression release audit

G6 · **EXISTING_VERIFIED** · önkoşul: V03, V05, O07

- **Var:** 45 ana iddia, dayandığı kodun özetiyle; kod değişince 'eski' olur; YKN sözleşmeleri; API anlık görüntüsü; CI'de dört ortam ve ayrı arka uçlar.
- **Eksik:** sürüm yayınlama ortamı ve temiz ortamda paket denemesi elle.
- Kod: `configuration/claims.py:claim_state`, `configuration/ykn_contracts.py`
- Test: `test_claims.py`, `test_ykn_contracts.py`, `test_api_surface.py`, `test_catalog_ledger.py`
- Eski dilimler: SB6, GA11

### V08 — Integrated demonstrators and validation freeze

G6 · **MISSING → EXISTING_VERIFIED** · önkoşul: V07, O04, O05, O06, E07, L05

- **Var:** `examples/demonstrators/` (altı betik, donmuş sayı ve hedef dosyaları), raporları `docs/foundation_plan/demos/`; `base_motion(follow=)`; düzensiz ağda `Bearing`; yükü sıfıra dönen sürtünmeli cıvata.
- **Eksik:** hiçbir gösterimde ölçüm yok; dosyalarda `open` olarak yazılı alanlar: A'da cıvata ve altı eksenli sarsma, B'de panel burkulması ve ok açılı kanatta sağanak, C'de petek çekirdek ve yüzey ayrılması, D'de ısıl çevrim ve ömür, E'de yorulma (cıvata verisi yok) ve diş, F'de üretim payına dayanıklı tasarım (dış çizgi biraz içeri alınınca parça ikiye ayrılıyor).
- **Bu programda:** Altı parça (cihaz taşıyıcısı, kompozit kanat, sandviç panel, diskli mil, cıvatalı bağlantı, eniyilenmiş braket) donmuş sayı ve hedeflerle yükten tasarıma kadar koştu: 77 hedefin 69'u tuttu (28 Aralık 2026'da 70; eniyileyicinin alt problemi sonuna kadar çözülünce braketin yolu değişti). Başka programlar aynı ağda: CalculiX dört dönme hareketinde % 0,03, taşıyıcı ve panelde yedi hane, braketin parçasında 2e-7; PanelAero çırpınma hızında % 0,25. Kaçan sekiz hedef: dengeli dizilimin bağı 0,55 (sınır 0,5), kritik hız kaba ağdan % 6,4 farklı (% 5), geriye yatma hareketi elle formülün % 8,4 altında (% 5), çekme bırakılınca cıvatada % 4,3 kayıp (% 2; CalculiX de aynı kaybı veriyor), sürtünmeli temasta CalculiX ile yer değiştirme % 5,5 (% 3; sürtünmesiz % 0,8), uzaydaki cıvatanın kısalması % 5,4 (% 2; hücreler kaba), braketin en iyilik artığı % 81 (% 2) ve en dar aralığı 0,28 mm (en az 1 mm). Kütüphanede beş hata bulundu ve düzeltildi. Karar: PASS.
- Dilim: [FD_V08_demonstrators](../foundations/prereg/FD_V08_demonstrators.md)
- Kod: `fem/base_motion.py:base_motion`, `fem/rotating.py:RotatingStructure`, `fem/mesh/touching.py:solve_touching`, `optimization/returned_part.py:hold_on_the_part`
- Test: `test_demonstrators.py`, `test_base_motion.py`, `test_rotating.py`, `test_connections.py`, `test_touching.py`, `test_limit_states_of_a_design.py`
