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
