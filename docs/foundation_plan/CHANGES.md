# Var olan fonksiyonlarda değişenler

Planın kapsamında değişen imza, girdi ve sayılar. Yeni eklenenler burada değil, [AUDIT.md](AUDIT.md) içindedir.

| Dilim | Nerede | Değişen | Neden |
|:---|:---|:---|:---|
| [C01](../foundations/prereg/FD_C01_structure.md) | `fem.mesh.model.ElasticModel` | özel `_reduce(cases)` artık herkese açık `reduce(cases)`; yeni `unknowns`, `fingerprint`, `kind`, `grounded` | ortak sözleşme |
| C01 | `fem.modal_analysis.structural_model` | her `LinearStructure` nesnesini de alır; seçim olmayan koşulu açık hatayla reddeder | ortak sözleşme |
| [S01](../foundations/prereg/FD_S01_solvers.md) | `fem.structure.static_solution` | doğrusal çözüm `LinearSolver` üzerinden; yeni `method`; `info["solve"]` ortak raporu taşıyor; yeterince doğru olmayan çözüm `NotSolved` ile reddediliyor | ortak çözücü sözleşmesi |
| S01 | `fem.mesh.model.ElasticModel.solve` | sayılar aynı; `info["solve"]` ortak raporu ekliyor | ortak rapor |
| S01 | `execution.analyse` | sonuç dosyasının `solver` bölümünde yeni `status` ve `backward_error`; raporda "backward error" | ortak rapor |
| S01 | `solvers.diagnostics.krylov_solve` | `LinearOperator` da alıyor (simetrisi burada denetlenemez) | ortak çözücü sözleşmesi |
| [M01](../foundations/prereg/FD_M01_point.md) | `core.constitutive.drive_material_point` | düzlem gerilme yasası (üç bileşen) ve sonlu şekil değiştirme yasası da alıyor; küçük şekil değiştirmede aynı bitler; uymayan boyutları reddediyor; `MaterialPointHistory` yeni `F`, `S`, `cauchy` | tek nokta sürücüsü |
| M01 | `core.constitutive.StateStore.restore` | alanları ya da boyutları uymayan durumu reddediyor (önceden sessizce alıyordu) | yanlış yasanın durumuyla hesap yapılmasın |
| M01 | `core.conformance.check_law` | düzlem yasasında nesnellik denetimi düzlemdeki dönmelerle yapılıyor | düzlemde sonlu şekil değiştirme yasası ilk kez var |
| M01 | düzlem gerilmeyi reddeden yasaların iletileri | "wrap the law: PlaneStress(law)" diyor | artık yolu var |
| [C03](../foundations/prereg/FD_C03_revolution.md) | `fem.mesh.model.ElasticModel`, `HeatModel`, `ElasticProblem`, `HeatProblem` | yeni `plane="axisymmetric"` / `around=True`; düzlem ve katı parçalarda sayılar aynı | eksenel simetrik parça |
| C03 | `core.linear_elastic.check_positive_definite` | (4, 4) matrisi (xx, yy, zz, xy) de alıyor | eksenel simetrik elastisite |
| C03 | `fem.structure.static_solution` | çözülemeyen sistem içinde hareket edebilen bir yapıya aitse `MechanismError` yeri söylüyor (önceden `NotSolved`) | fazla mafsal ya da eksik çubuk en sık çerçeve hatası |
| C03 | `fem.body_motion.rigid_motions`, `fem.modal_analysis` | düzlemde düğüm başına üç bilinmeyen; katılım yalnız ötelemelerden (kabuk ve katıda aynı sayılar) | düzlem çerçeve |
| C03 | `configuration.formulas.Formula` | eksenel simetrik dosyada `r`, `x` demek (düzlemde başlangıca uzaklık kalıyor) | eksene uzaklık yanlış okunmasın |
| [T01](../foundations/prereg/FD_T01_linear_parts.md) | `fem.mesh.locate.inverse_map`, `locate` | **düzeltme**: başlangıçtan uzak küçük hücrelerde içerideki noktalar dışarıda sayılabiliyordu; koordinatlar hücrenin ortasından alınıyor | 0,05 mm hücrelerde 20 000 noktanın 15'i, 1 m ötede altıda biri bulunamıyordu |
| T01 | `fem.mesh.model.ElasticModel.solve` | matris değişmediyse çarpanlar yeniden kullanılıyor (`info["factors"]`); `forget()` bırakır | yeni yük durumunda yeniden ayrıştırma yok |
| T01 | analiz dosyası | yeni sonuçlar `section` ve `line`, yeni sınır `line`; `results.json` içinde `digests` ve değerin yanında `parts` | kesit kuvvetleri ve doğrusallaştırılmış gerilme |
| T01 | `examples/analysis/bracket.yaml` | kesit, çizgi ve çizgiye konan sınır eklendi | örnek |
| [V03](../foundations/prereg/FD_V03_other_program.md) | `fem.mesh.files.write_mesh` (.inp) | **düzeltme**: sayılar en çok 20 karakter; daha uzunlarını CalculiX reddediyordu (metre birimiyle küçük parçalar) | dosya yazılıyor ama okunamıyordu |
| V03 | `fem.mesh.model.ElasticModel` | mesnet ve yükleri istendikleri gibi saklıyor (`acts`); yeni `mass_degree`, `body_load`; sayılar aynı | başka bir program kendi yük integralini kurabilsin |
| V03 | `fem.mesh.problem.ElasticProblem.mass` | yeni isteğe bağlı `degree` | karşı programın nokta sayısıyla karşılaştırma |
| V03 | `core.digest` | yeni `file_digest` | girdi ve yanıt dosyalarının özeti |
| V03 | komut satırı | yeni `crosscheck DOSYA [--case AD] [--out KLASÖR]` | bağımsız hesap |
| [V04](../foundations/prereg/FD_V04_measured_data.md) | komut satırı | yeni `datasets [AD] [--check KLASÖR]` | ölçüm verilerinin listesi |
| V04 | `optimization.measured_data.MeasuredData` | yeni `names` | sütunların listesi |
| T01 | `fem.mesh.recovery`, `execution.analyse` | **düzeltme**: düzlem şekil değiştirmede ısınan parçada düzleme dik gerilme −E α ΔT terimi olmadan bulunuyordu; von Mises ve asal gerilmeler yanlıştı (düzlemde serbest genleşen parçada E α ΔT yerine 0). Yeni `ModelSolution.full_stress`, `RecoveredStress.full`, `across`; `stress()` eskisi gibi üç bileşen | T02'de aynı parça elastik bir geçmişle de hesaplanınca ortaya çıktı; ısınmayan parçalarda sayılar aynı |
| T01 | `fem.mesh.model.ModelSolution.energy` | **düzeltme**: aynı durumda ½ E α² ΔT² payı eksikti | aynı |
| V03 | `execution.calculix` | düzlem şekil değiştirmede düzleme dik gerilme de karşılaştırılıyor | yukarıdaki hatayı üç bileşenle bulamazdı |
| T01 | `configuration.analysis.Analysis.digest` | **düzeltme**: adı `.nan` olan bir girdi özet hesabını durduruyordu | tam hızlı takım buldu |
| [S04](../foundations/prereg/FD_S04_limit_loads.md) | `solvers.newton`, `solvers.continuation` | **düzeltme**: geriye dönük hata, yükün 1e-6'sından büyük bir artığı artık bağışlamıyor (`EXCUSED`) | çöküş yükünün ötesinde yer değiştirmeler 1e13 olunca yükün %4–100'ü dengesizken adım "yakınsadı" sayılıyordu; güvensiz yönde |
| S04 | `fem.mesh.history.HistoryProblem` | yeni `dilatation="full"|"projected"`; varsayılan eskisi gibi `full`, eski yol aynı bitleri veriyor | tam integralli hücrelerin çoğu akan metalde kilitleniyor ve limit yük tanımıyor |
| S04 | `fem.shell_nonlinear.NonlinearShell.load_steps` | artık, yükün yanında sıcaklığın ve sabit yüklerin kuvvetiyle de ölçülüyor (önceden yalnız yükle; yük yokken yükün 1e-12'siyle) | yeni kural bu ölçeği ortaya çıkardı; sonuçlar aynı |
| [T02](../foundations/prereg/FD_T02_nonlinear_parts.md) | analiz dosyası | yeni bölüm `history`, malzemede yeni `law`, sonuç ve sınırda `strain: plastic`; bu bölümü olmayan dosyalar aynı sayıları veriyor | parça akabilsin, geri yaylansın, çok yer değiştirsin ([ADR-004](adr/ADR-004_histories_in_the_analysis_file.md)) |
| T02 | `fem.mesh.part_history` | yeni modül: `Course`, `PartHistory`, `PartState`, `HistorySolution` | parça modeli ile yük geçmişi arasındaki tek bağ |
| T02 | `fem.mesh.history.HistoryProblem` | yeni `conditions`, `followers`, `free_strain`, `load`, `extra`, `added`, `plane="axisymmetric"`, `degree` bir kural da olabiliyor, `advance(watch=)`, `StepResult.load`; eski çağrılar aynı bitleri veriyor | mesnet, bağ, yay ve takip eden basınç |
| T02 | `fem.mesh.kernels.part_of`, `core.regions.MaterialRegions` | sayı dizisi de alıyor; yeni `plane_stress` | bölgeye göre yasa |
| T02 | `execution.crosscheck`, `fem.mesh.sections` | yük geçmişi olan dosyayı, büyük yer değiştirmeli kesiti açık sözle reddediyor | yanlış karşılaştırma olmasın |
| T02 | `execution.analyse` | `Outcome` yeni `history`; geçmişi olan dosyada `history.csv` ve raporda "Load history" | eğriler ve adımlar |
| [T05](../foundations/prereg/FD_T05_stability.md) | analiz dosyası | yeni bölüm `buckling`, `modes: {number, under}` (eski `modes: 4` aynı), yeni sınır `{buckling: durum, lower: katsayı}`; `results.json` içinde yeni `buckling` | burkulma ve yük altında frekans |
| T05 | `fem.mesh.stability` | yeni modül: `buckling`, `modes_under`, `added_stiffness`, `mode_errors`, `yielded_before` | tek yerde kararlılık |
| T05 | `fem.mesh.model.ElasticModel` | yeni `factors`, `modes(added=)`; `ModelSolution.made_of` birleşimin hangi durumlardan oluştuğunu söylüyor | aynı çarpanlar ve yükün parçaları gerekiyor |
| T05 | `fem.buckling.largest_inverse_factors` | yeni isteğe bağlı `patience`; verilmezse aynı | yalnız çeken bir yükte arama bitmiyordu |
| T05 | `fem.mesh.kernels.prestress_stiffness` | `MeshBuckling` içindeki çekirdek buraya taşındı; sayılar aynı | iki yerde aynı formül olmasın |
| T05 | `fem.mesh.history.follower_loads` | artık ağ ve kalınlık alıyor; yeni `pressure_at` | geçmiş dışında da kullanılıyor (ikisi de T02 ile bu dalda geldi) |
| T05 | `execution.calculix`, `crosscheck` | `*BUCKLE` ve yük altında `*FREQUENCY`; karşılaştırılamayanlar `left out` ile söyleniyor | bağımsız hesap |
| [F01](../foundations/prereg/FD_F01_failure_limits.md) | analiz dosyası | malzemede yeni `strength: {tension, compression, basis}`; yeni sınır ve sonuç `failure`; gerilme ölçüsü olarak yeni `tresca`, `mean` | gevrek malzeme ve birden çok malzemeli parça |
| F01 | `optimization.strength.CRITERIA` | yeni `max_principal`, `mohr_coulomb`; öbürleri aynı | asal gerilme ölçütleri yalnız analizde vardı ve tek dayanımla |
| F01 | `execution.analyse` | yeni `failure_index` | aynı ölçüt modülü analizde |
| [T06](../foundations/prereg/FD_T06_crooked_parts.md) | analiz dosyası | yeni bölüm `imperfection`; `results.json` geçmişte yeni `factors at the end` | eğri parçanın taşıdığı yük |
| T06 | `fem.mesh.model.OnMesh`, `ElasticModel` | yeni `drawn`: yerler sapmadan önceki ağda aranıyor; verilmezse aynı | `where: {x: max}` sapmış ağda başka düğümleri bulurdu |
| T06 | `fem.mesh.findings.check_history` | biten bir geçmiş için ileti değişti: yer değiştirmelerin başlangıca göre kaç kat hızlı büyüdüğünü söylüyor | limit yük mü, adım mı |
| [C08](../foundations/prereg/FD_C08_results.md) | `results.json`, `fields.vtu` | yeni `made by` ve `fields`; `fields.vtu` içinde yeni hücre dizisi `… stress of the cell`; `output: {points: true}` ile yeni `points.npz` | sonucun kaynağı ve hesaplanan değer ile yumuşatılmış değerin ayrımı |
| C08 | `fem.mesh.files.write_mesh` | yeni son bağımsız değişken `meta`; verilmezse eskisi gibi | dosyayı okuyan için açıklama |
| [S04](../foundations/prereg/FD_S04_beyond.md) | analiz dosyası | yeni `history.beyond: {case, displacement, points}`; `results.json` geçmişte yeni `beyond` (istenmezse `null`), `history.csv` son sütunda katsayı | limit yük ve ötesi |
| S04 | `PartHistory.run` | yeni son bağımsız değişken `beyond`; verilmezse aynı; `HistorySolution.beyond` | aynı |
| S04 | `solvers.continuation.arc_length` | problemin isteğe bağlı iki kancası: `load_at`, `accepted`; bunlar yoksa aynı işlemler; `DENSE_UP_TO` artık açık ad | yükü parçayla dönen ve kabul edilen adımın kaydını isteyen problem |
| S04 | `fem.mesh.history.HistoryProblem` | yeni `beyond`, `moves`; adımın kabulü tek işlevde | geçmiş ve yol aynı kodla kaydediyor |
| S04 | `solvers.continuation.arc_length` | **düzeltme**: teğet yuvarlamaya kadar tekil olduğunda (pekleşmesiz metal bütünüyle akarken) yol geri dönebiliyordu; artık adım genişletilmiş dizgeyle bulunuyor, geriye düşen adım reddediliyor (`turned_back`), adım uzunluğu da yakınsama ölçütünde. Testlerdeki 63 yolun 62'si bit bit aynı; öteki, en keskin dönüşünde bir adımı yarım boyla atıyor | eski NumPy ve SciPy ile koşunca ortaya çıktı: katsayı 1,997'den −1,991'e inip yine çıkıyor, limit yük diye 1,997 veriliyordu |
| S04 | `fem.mesh.part_history` | limit yük, dal ve dönüş aranırken katsayının 1e-7 katından küçük değişimleri sayılmıyor; `limit of …` durumu katsayının en büyük olduğu nokta | duran bir katsayının yuvarlama farkı yön değildir |
| [F02](../foundations/prereg/FD_F02_notches.md) | analiz dosyasının yargıları | **davranış değişikliği:** en büyük gerilmesi keskin bir iç köşede olan sınır (`stress`, `failure`) artık `PASS` ya da `FAIL` değil, gerekçesiyle `UNVERIFIED`; yeni bulgu `sharp_corner` | ağın sayısı parçanın gerilmesi değil |
| F02 | analiz dosyası | gerilme sonucunda ve sınırında yeni `average: uzaklık`; sınırlarda yeni `why` | keskin köşede de yakınsayan bir ölçü |
| F02 | `fem.mesh.notches` | yeni modül | aynı |
| [M06](../foundations/prereg/FD_M06_records.md) | analiz dosyası | malzemede yeni `catalog`, `at`, `basis`; `results.json` içinde, kayıt kullanıldıysa, yeni `records`; yeni bulgu `left_out` | her sayının kaynağı |
| [H01](../foundations/prereg/FD_H01_heat.md) | analiz dosyası | `material` altında `c`; `k` ve `c` için `{table: …}`, `{law: …}`, `k` için eksen başına sayı; `heat.start`, `heat.time`; yükte `from:` bir zamanın adı; yeni dosya `heat.csv`; bulgular `overshoot`, `time_steps` | sıcaklığa bağlı özellikler ve zaman |
| [H01](../foundations/prereg/FD_H01_heat.md) | `HeatSolution.conductivity` | yeni; `flux` ve hata kestirimi eksenler boyunca iletkenlikle çalışır. Durağan, sayılı hesapların sonuçları aynı (iki sayı 16. basamakta) | yönlü iletkenlik |
| [H01](../foundations/prereg/FD_H01_heat.md) | `NonlinearHeat` | bölge başına yasa, dönel cisim, eksen çarpanları, düğüm yükü; sabit özellikte tek çarpanlara ayırma; toplamlar matris çarpımıyla (sonuç 1e-15 içinde aynı) | ikinci bir çözücü yazmamak ve hız |
| [H01](../foundations/prereg/FD_H01_heat.md) | `core/material_data.py` | kayıt yasalarının integrali bütün noktalar için birlikte (tek tek hesapla fark 1,4e-11 altında) | hız |
| [H02](../foundations/prereg/FD_H02_thermal_stress.md) | analiz dosyası | `alpha`, `E`, `yield` için `{table: …}` ve `{law: …}`; `results.json` içinde, E(T) varsa, yeni `stiffness`; bulgular: kaydın tek sıcaklıktaki α'sı, bir hücre içinde değişen E | sıcaklığa bağlı genleşme ve rijitlik |
| [H02](../foundations/prereg/FD_H02_thermal_stress.md) | `ElasticModel` | yeni `factor` (hücre başına rijitlik); `temperature` artık (hücre, düğüm) dizisi de alır; `thermal` iki biçimde olabilir | yasaları olan malzemeler |
| [H02](../foundations/prereg/FD_H02_thermal_stress.md) | ısı özeti | her yerde aynı sıcaklıktaki parçada tahmini ısı akısı hatası artık 0; önce yuvarlama yuvarlamaya bölünüyor ve %45 hata söylenebiliyordu | yanlış uyarı |
| [F03](../foundations/prereg/FD_F03_life.md) | analiz dosyası | malzemede yeni `fatigue` (ömür eğrisi), yeni bölüm `fatigue` (yük programları), yeni sınır `life`; istenirse `results.json` içinde yeni `fatigue`, `fields.vtu` içinde en büyük genlik, raporda "Life under …"; bulgular `life`, `life_yields`, `endurance` | parça ne kadar dayanır |
| [F03](../foundations/prereg/FD_F03_life.md) | `core.fatigue` | yeni `gerber_amplitude`, `closed_cycles`, `LifeCurve`; eskiler aynı | çok noktada sayım, verisinin sınırını bilen eğri |
| [F03](../foundations/prereg/FD_F03_life.md) | `pyproject.toml` | `oracle` ekine `rainflow` ve `fatpack` eklendi (yalnız testler için) | bağımsız sayım |
| [C05](../foundations/prereg/FD_C05_cad_meshes.md) | analiz dosyası | yeni parça türü `step`; `mesh: {program: gmsh}`; `--check` CAD yüzeylerini listeler; `results.json` ağın altında `made by` | CAD parçası, yere göre hücre boyu |
| [C05](../foundations/prereg/FD_C05_cad_meshes.md) | analiz dosyası | **davranış değişikliği:** kendi dörtyüzlülerimizle dolan tek parçada `mesh.near` artık hata; önceden sessizce yok sayılıyordu | istenen boyutun verilmediği söylensin |
| [C05](../foundations/prereg/FD_C05_cad_meshes.md) | `fem.mesh.model.ElasticModel.bearing` | **düzeltme**: kuvveti deliğin ekseni boyunca olan pim reddediliyor; önceden yükün 1e6 katı kuvvet yalnız bir notla uygulanabiliyordu. Bileşkesi %5'ten çok sapan pim artık not değil uyarı | örnekte yanlış yüzey seçilince ortaya çıktı |
| [C05](../foundations/prereg/FD_C05_cad_meshes.md) | `fem.mesh.findings.check_mesh` | yeni bulgu `one_cell_wall` (dörtyüzlüler); eski örneklerin sayıları aynı | ince duvar |
| [M03](../foundations/prereg/FD_M03_rubber.md) | analiz dosyası | malzemelerden biri ν ≥ 0,45 ise (düzlem gerilme değilse) T6 ve T10 yerine T7 ve T11, bütün hücre türlerinde o malzemenin hacim değişimi izdüşümlü; `solve: {dilatation: full}` eski hesabı verir, `projected` her hücrede yapar. Yeni bulgu `incompressible`; T3 ve T4 adıyla uyarılıyor. Yeni yasa `yeoh` | ν = 0,4999'da doğrusal hücreler yer değiştirmenin %70'ini, ince yastıkta T6 rijitliğin 14 katını yanlış veriyordu |
| [M03](../foundations/prereg/FD_M03_rubber.md) | `HistoryProblem`, `PartHistory` | büyük şekil değiştirmede ve sünmede de akan hücrelerin hacim değişimi izdüşümlü (parça analizinde kendiliğinden; `HistoryProblem` varsayılanı aynı); adım, hacmi ve ortalama gerilmeyi hücrede çözen turlarla başlıyor, kabul eden yine Newton | κ/μ = 1667'de on adım 149 yerine 30 yineleme, köprü mesnedi 292 yerine 9 saniye |
| [M03](../foundations/prereg/FD_M03_rubber.md) | `fem.mesh` | yeni hücreler T7, T11; `bubbled`, `unbubbled`; `ElasticModel(dilatation=…)`; `symmetric_rule("tet", 5)`. LL6 ve AX1'in beklediği retler kalktı (testleri değişti) | iyi bir hacim–yer değiştirme çifti; 14 noktalı kural |
| [M03](../foundations/prereg/FD_M03_rubber.md) | `LinearConstraints.eliminate` | verilen en büyük değerin 1e-14'ünden küçük fark artık çelişki sayılmıyor | cos(π/2) = 6e-17 veren bir mesnet, 0 veren ötekiyle çelişiyor deniyordu |
| [M03](../foundations/prereg/FD_M03_rubber.md) | `examples/analysis/rubber_bush.yaml` | en büyük asal gerilme 4,430 → 4,450 MPa, yedek 1,354 → 1,348, enerji −%0,43, tahmin edilen hata %8,5 → %5,0; öteki on üç örneğin 1742 sayısı aynı | T6 yerine T7 |
