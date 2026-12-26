# Baz durum ve öncelikli boşluklar

Snapshot: [4a26224](https://github.com/ayberkdt/mechanora/commit/4a26224ee376cbd015247e2c32cbe06b39e7c207). Baz değerlendirme repo dokümanlarının ve önceki PR #35 incelemesinin okunmasına dayanır. Testler yeniden çalıştırılmadı; sonuçlar repo tarafından raporlanmıştır. HEAD'i uygulama başında tekrar doğrula.

| Alan | Baz yetenek | Öncelikle kapatılacak boşluk | Yeni paket |
|---|---|---|---|
| FEM | Q4/Q9/T3/T6/H8/T4/T10, Taylor–Hood u-p; regular & general meshes, recovery | shell/solid-shell, beam, p/hp, kaliteli 3D mesh, locking ve gerçek parça pipeline | WP01 |
| Hesaplama | torch autograd, el yazımı adjoint, SuperLU/PARDISO, GPU GMG, AMG/LOBPCG | farklı fizik operatörleri ve büyük genel ağlar; solver benchmarking ve scalability | WP02 |
| Malzeme | tensor algebra, anizotropi, hiperelastisite, J2 ve inelastic laws; NEML check | parametre/kalibrasyon veri kayıtları, sonlu şekil değiştirme, model genişlemesi, state protokolü | WP03 |
| Parça analizi | geometri, mesh input, ties, yükler, ısı ve linear statik/modal; recovery | analyse yolunda plastikleşme, temas, burkulma ve yük geçmişi yok/limitli | WP04 |
| Dayanım | stress, damage, multiaxial fatigue, Paris sabit genlik; J-integral/cohesive/phase field | değişken genlik, mixed-mode, crack-growth coupling, veri belirsizliği, bağlantı mukavemeti | WP05 |
| Kompozit | CLT, laminated/sandwich shells, open-hole damage | solid-shell, through-thickness, fatigue, hasar sonrası mod, core nonlinear | WP06 |
| Dinamik | DY1–DY21, RB1–RB5; mod sayımı, FRF, sönüm, PSD, rotor, nonlinear vibration | CMS, modal model updating, ölçüm, temas dinamiği, termal prestress, birleşik montaj, ölçek | WP07 |
| Akustik | periyodik dalga/phononic altyapı akustik FEM/BEM yerine geçmez | cavity, radiation, electro olmayan vibroacoustics, coupling | WP08 |
| Aeroelastisite | roadmap'te başlanmadı |tipik kesit → beam → VLM/DLM → flutter/gust | WP09 |
| Termo-mekanik | conduction, transient heat, one-way thermoelastic; Python nonlinear heat | sıcaklığa bağlı history, iki yönlü coupling, thermal prestress, enclosure radiation | WP10 |
| Optimizasyon | OC/MMA/GCMMA/SiMPL, density/phase/angle, robust ve exploratory; sınırlı general mesh | general mesh siyah-beyaz, body-fitted reanalysis, design KKT, birleştirilmiş nonlinear/dynamic/strength responses | WP11 |
| V&V | preregistration, strict xfail ledger, claim ve compatibility matrix; bağımsız coded benchmarklar | deneysel validasyon ve fizik uyumu, release/uncertainty, tüm kombinasyonların açık durumu | WP12 |

## Baz kaynaklar
- [README](https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/README.md), mimari, Known limitations ve Verification.
- [Part analysis](https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/foundations/PART_ANALYSIS.md).
- [Dynamics roadmap](https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/structural_dynamics/DEVELOPMENT_ROADMAP.md), [capability matrix](https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/structural_dynamics/CURRENT_CAPABILITY_MATRIX.md).
- [Architecture](https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/mimari_plan.md), [research](https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/research/README.md).

## Uyarılar
- README'deki “6785 tests pass, 137 recorded failures” sayıları baz rapordur; temiz test koşusu değildir ve yeni görev kabulü için referans olarak yeterli değildir.
- DY/RB adı geçen bir yöntemin mevcut olması, her fizik + eleman + BC + malzeme kombinasyonuna destek anlamına gelmez.
- Pixel/voxel continuum spektral sınırları tüm geometrilere veya genel sönüme kendiliğinden genişletilmez. Appendix araştırması çekirdek gelişimini bekletmemelidir.
- Malzeme katalog verileri varsa bile gerçek üretim/sertifikasyon allowables yerine otomatik kullanılamaz.
- 206 sıfır sınıfı madde raporlanan eski dinamik programı, yeni 12 paketin kapsamıyla karıştırılmamalıdır.
