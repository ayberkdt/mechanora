# Yol haritası ve geçiş kapıları

Bu sıralama **önerilen release kapılarıdır**, takvim veya iş gücü taahhüdü değildir. Görevler JSON içinde bağımlılıklarıyla açılır. İş paketleri kısmen örtüşür; gate bir özelliği gereksiz yere yeniden yazdırmaz.

| Gate | Hedef | Geçiş kanıtı |
|---|---|---|
| G0 / Audit | WP12 audit, ortak sözleşme, capability map | head, mevcut test kanıtı ve known gaps; ADR; test/claim map; bağımlılıkların doğrulanması |
| G1 / Foundation | WP01 ve WP02 temel solver/mesh; WP03 malzeme state; WP04 linear unified | patch + MMS + direct/iterative karşılaştırma; material point tangent ve rollback; aynı modelden statik çözüm; CI |
| G2 / Mechanical truth | WP03–05 nonlinearity, buckling, initial fatigue/fracture; WP06 shell/composite; contact formulation audit | bağımsız solver + enerji, mesh convergence; load history; hata/invalid sonuç reddi; nonlinear part workflow |
| G3 / Dynamics & scale | WP02 büyük benchmark, WP07 CMS/modal/time/random; WP06 dinamik; WP04 contact/assembly | bağımsız modal/FRF, ölçüm hedefi, 10k–1M DOF ölçek planı; RAM/iteration verisi; tamamlanmış birleşik montaj |
| G4 / Physics | WP08 acoustics, WP09 aeroelastic, WP10 thermo/coupling | analitik cavity/plate radiation, typical section, heat; power/virtual work; independent references; scope limits |
| G5 / Design | WP11 generic responses/manufacturing/robust; demo entegrasyonu | gradient/active-set + KKT + remeshing, constraints on returned geometry, Pareto/robust evidence |
| G6 / Release | WP12 full V&V + 6 demo | tüm önemli kombinasyonlar açık sınıfta, bağımsız referans ve elde edilmiş deneyler, release reproducibility + known limitations |

## Önerilen ilk sprint (G0–G1)
1. V01 baseline audit; mevcut test/claims, risk map, top-level scripts.
2. C01 ortak model/operatör sözleşmesi; küçük backward-compatible ADR.
3. V02 benchmark preregistration ve sonuç şeması.
4. C02 element/assembly invariants + S01 solver contract + M01 material point contract.
5. T01 linear analysis integration; iki ayrı mesh/model aynı API; ilk PP pipeline.
6. G1 review; sonraki nonlinear ve history işleri açılmadan bu kısım yüksek güvenilirlikte çalışmalı.

## PR ve çalışma politikası
- Tek PR bir özellik veya açık refactor; bağımlı PR'ları açıkça linkle. Refactor'ın önce/sonra değer, units, API ve precision etkisini göster.
- Her görev bir uygulanabilir sonuç; gerekirse daha küçük alt dilimler. İş tahmini (S/M/L/XL) risk/karmaşıklık göstergesi, adam-gün değildir.
- İki modül aynı referans codepath'i test ediyorsa independent test değildir. Cross-check'i ayrı koda veya analitik veriye bağla.
- “NOT VERIFIED” gate'leri yalnız bağımsız kanıt tamamlandığında açılır. Fail-closed olduğundan kullanıcının sonucu yanlışlıkla PASS olmaz.
- Takvim belirlemek için gerçek benchmark süresi, veri erişimi, hesap/kadro kapasitesi ve PR review kaynağını ölç; tahmini tarihler bu aşamada uydurma.

## Ölçek ölçüm kapısı
Bir 1k/10k/100k/1M DOF merdiveni; 1M her fizik için aynı anda hedef değil. İlk elastic SPD + eigen low modes; sonra nonlinear, acoustics indefinite ve coupled. Aynı residual ve QoI accuracy, CPU wall time ve RAM; gerekirse stop budget. 1M çalışmazsa 100k ile ölçek iddiası yapma; gerçek sınırı yaz. UHEM/HPC kaynakları varsa Max RSS, walltime, threads, ranks ve node bilgilerini kaydet.
