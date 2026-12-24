# 00 — Yönetici özeti

Toporlogy araştırma ve geliştirme programı, 24 Aralık 2026. Denetlenen commit: `c592772`.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Uygulama durumu (24 Aralık 2026).** Bu belge araştırmanın yapıldığı andaki durumu anlatır. O günden beri olanlar: [BACKLOG.md](BACKLOG.md) (93 işin durumu, sonuçları ve sıradakiler), [17](17_PROTOTYPES_REVISITED.md) (P13, P17 ve P20'nin geçerli olduğu koşullar), [18](18_PROGRESS_REPORT.md) (ilerleme raporu). İlk üç sprint (çözücü, bilimsel temel, tasarıma bağlama) bitti; aşağıdaki "çözücü takılıyor", "20 kat yavaş" ve "ölçümle doğrulanmış satır yok" ifadeleri artık geçerli değil.

## Sonuç

Toporlogy'nin malzeme modelleri ve doğrulama disiplini güçlü; eksik olan, bunların **birleşmesi ve ölçümle sınanması**. Program yeni fizikle değil küçük bir onarımla başlıyor, çünkü bugünkü doğrusal olmayan çözücü ağ inceltilince takılıyor ve gereğinden 20 kat yavaş. Onarım, 107 163 serbestlikli J2 problemini tek iş parçacığında 104 saniyeye indiriyor [T].

## Bu çalışmada ölçülenler

| Bulgu | Sayı | Kanıt |
|---|---|---|
| 28 malzeme modeli nesnellik, teğet ve enerji sınamasından geçti; bünye modellerinde hata bulunmadı | nesnellik ≤ 1,3e-12 | P01 |
| Dört plastisite yasası bağımsız kodla (NEML) aynı | ≤ 2,7e-13 | P10 |
| Doğrusal olmayan çözücü, J2 çubuğunda 24×6×6 ağda ikinci adımı reddediyor; 20 satırlık öngörücü düzeltiyor | 5–8 iterasyon | P04 |
| İki küçük değişiklikle aynı çözüm, 20 kat hızlı | 38 475 serbestlikte 402,6 s → 19,7 s; yer değiştirme farkı (8 019'da ölçüldü) 1,2e-15 | P20 |
| Depodaki kohezif çözücü, delikli IM7/8552 laminatının dayanımını beş çapta tahmin etti | −%2 … +%6; ±45 lif varsayımı sonradan eklendi | P13 |
| Faz alanı kodu ilk yapısal sınamasını geçti | Griffith'in 0,994–0,999'u | P08 |
| Kırılma işinin türevinde ayrık adjoint **ters işaret** veriyor; kayıp terim eklenince düzeliyor | −0,50 yerine +0,50 | P17 |
| Aynı girdi başka işlemci yolunda 22 örneğin 2'sinde farklı tasarım verdi; dış pakette bu görülmedi | %1,7 ve %19; dışarıda ≤ %0,05 | P12, P16 |
| Başlangıç tasarımı, optimize edici seçimi kadar etkili | amaç %0,6–3,6; katı elemanların %14–93'ü | P21 |
| MMA ve GCMMA, ilk amaç değeri sıfıra yakınken kısıtı aşıyor; kütüphane bunu bildiriyor | hacim %46–58 fazla, 5 başlangıcın birinde | P21 |

## Bugünkü durum

110 yetenek satırının 16'sı uygulanmış ve doğrulanmış, 31'i yok, 22'si analizde var ama tasarıma bağlı değil. **Ölçümle doğrulanmış satır sayısı sıfır.** `main` dalının CI'ı kırmızı; düzeltmesi hazır, birleştirilmedi.

## Kararlar

**Alınacak:** çözücü onarımı; ölçülmüş veri ve bağımsız kod; türev sözleşmesi ve genel geçmiş adjointi; katmanlı kabuktan ilerlemeli hasara giden kompozit hat; genel ağda tasarım yanıtları; kritik düzlem yorulması; uzay aracı dinamik zinciri; kafeslerin yönlü rijitliği.

**Şimdilik alınmayacak:** MPI, GPU'da malzeme güncellemesi, XFEM, IGA, peridinamik, mikro yapı faz alanı, moleküler ölçek, yeni optimize edici, yeni kafes geometrisi, yeni istatistik kodu (Uncertis'te var). Gerekçeler `03` ve iş paketlerinin 22. bölümlerinde.

**Bekletilecek:** kırılma bilinçli ve sürünme-yorulma kısıtlı tasarım (P3): türev kuralı ve veri olmadan sonuç savunulamaz.

## Son soru: hangi adımlar, hangi sırayla, hangi kanıtla?

| Adım | Ne yapılır | Bitti sayılması için kanıt |
|---:|---|---|
| 1 | Eleman çarpımı iki adımda; genel ağda eleme sırası ve Cholesky; öngörücü ve çizgi arama; ortak uygunluk takımı | aynı çözüm (≤ 1e-12), en az 10 kat hız, 32×8×8 çubuk yakınsar, 28 model tek testte |
| 2 | Kart 2, ilk iki ölçülmüş set, NEML ve ikinci FE kodu, YKN zinciri, tolerans kuralı, saçılım protokolü | bir ön kayıtlı deney karşılaştırması; 10 iddiada eksiksiz zincir |
| 3 | Türev sözleşmesi, genel geçmiş adjointi, F-bar, genel ağ yanıtları, olay etiketi | üç eski adjointle ≤ 1e-8; Taylor 2. mertebe; ızgara süresi ±%2 |
| 4 | Katmanlı kabuk → katman gerilmesi → değişken modlu kohezif → ilerlemeli hasar | Navier ve Pagano; MMB ≤ %5; açık delik ≤ %10; ters boyut etkisinin işareti |
| 5 | J, K(a), çatlak yönü, faz alanı dizisi, çok eksenli yorulma | dokuz sınama probleminin beşi; ömür ×2 bandında |
| 6 | Etkin kütle ve SRS, çapraz tayf, mortar temas, FE cıvatası, limit yük | benzetimle ≤ %10; yama testi ≤ 1e-10; standartla fark raporu |
| 7 | Yönlü kafes, dayanım zarfı, FE² ve indirgenmiş model, tek kristal | doğrudan çözülen kafesle fark eğrisi; ROM ≤ %2; NEML ile ≤ 1e-6 |
| 8 | Demonstratörler A–E ve araştırma soruları | her fizik kendi kaydıyla; saçılım ve çıkarma çalışması; uçuş uygunluğu iddiası yok |

3 ile 4 aynı anda yürüyebilir. 93 iş, sekiz kilometre taşı ve durma kuralları `06` ve `07` numaralı belgelerde.

## Yayın açısından

Mevcut depo yeni yöntem içermiyor. En savunulabilir iki yeni soru bu çalışmanın ölçümlerinden çıktı: kırılma hedefinde olay düzeltmeli adjoint ve optimizasyon adımının kazancını hedef alan ağ uyarlaması. İşlemci yolu saçılımı fikri dış pakette tekrarlanmadığı için zayıfladı. Ayrıntı `15`.

## Bu paketin sınırları

- **Hiçbir makalenin tam metni baştan sona okunmadı.** 141 kaynağın 3'ü kısmen, otomatik okuyucuyla açıldı; 53'i yalnız arama özetiyle görüldü. [G] etiketli her denklem uygulamadan önce kaynağından doğrulanmalı.
- Prototiplerin hiçbiri ön kayıtlı değildi. P08, P13 ve P17 sonradan yapılmış sayılır.
- Süreler 2 çekirdekli, GPU'suz bir makineden; yalnız oranlar anlamlı.
- Puanlar değerlendirmedir. Hassasiyet aralıkları `06`'da.
- Üretim koduna dokunulmadı. Bütün denemeler `prototypes/` altında ve kütüphaneyi değiştirmeden koşuyor.

## İlk adım

`07`'nin sonundaki on commit'lik liste. İlk üçü (eleman çarpımı, eleme sırası, geçmişli çözücüye bağlanması) P20'nin kanıtını üretim koduna taşır ve başka hiçbir işi beklemez.

## Belgeler

| | | | |
|---|---|---|---|
| [01 Denetim](01_REPOSITORY_AUDIT.md) | [02 Yetenek matrisi](02_CURRENT_CAPABILITY_MATRIX.md) | [03 Eksikler](03_GAP_ANALYSIS.md) | [04 Mimari](04_SYSTEM_ARCHITECTURE.md) |
| [05 Bağımlılık](05_DEPENDENCY_GRAPH.md) | [06 Yol haritası](06_PRIORITIZED_ROADMAP.md) | [07 Kilometre taşları](07_IMPLEMENTATION_MILESTONES.md) | [08 Riskler](08_SCIENTIFIC_RISK_REGISTER.md) |
| [09 Benchmarklar](09_BENCHMARK_CATALOG.md) | [10 Deney verisi](10_EXPERIMENTAL_DATA_CATALOG.md) | [11 Dış çözücüler](11_EXTERNAL_SOLVER_COMPARISON.md) | [12 V&V planı](12_VERIFICATION_VALIDATION_PLAN.md) |
| [13 HPC](13_HPC_AND_PERFORMANCE_PLAN.md) | [14 Demonstratörler](14_AEROSPACE_DEMONSTRATORS.md) | [15 Yayın](15_RESEARCH_AND_PUBLICATION_OPPORTUNITIES.md) | [16 Uncertis, YKN](16_UNCERTIS_YKN_INTEGRATION.md) |
| [17 Prototipler yeniden](17_PROTOTYPES_REVISITED.md) | [18 İlerleme raporu](18_PROGRESS_REPORT.md) | [Geliştirme listesi](BACKLOG.md) | |

İş paketleri `work_packages/`, veri `schemas/`, kaynaklar `literature/`, diyagramlar `diagrams/`, prototipler [`prototypes/`](prototypes/README.md) içinde.
