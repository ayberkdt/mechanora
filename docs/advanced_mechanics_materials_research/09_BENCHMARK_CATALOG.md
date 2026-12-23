# 09 — Benchmark kataloğu

36 problem: 12 depoda koşuyor, 11 bu paketin prototipinde koştu, 11 planlı, 2 engelli. Makinece okunur hâli: [`schemas/benchmark_manifest.json`](schemas/benchmark_manifest.json).

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Kurallar

1. Referans değer ancak kaynağı açılıp satırı görülünce **kabul ölçütü** olur. "Sık anılan değer" etiketi taşıyanlar yalnız yön gösterir.
2. Eşik, sütundaki dayanaktan türer (WP16, Bölüm 4). Sonuç görülünce değişmez.
3. Her problem en az iki ağda koşar; tek ağdaki uyum kanıt değildir.
4. En büyük yük tek başına yetmez. Yol izleyen problemlerde eğri, yol, enerji ve kopma biçimi de karşılaştırılır.
5. Her katalog bölümünde en az bir **negatif kontrol** bulunur: kalması gereken bir model ya da eleman.

## 2. Tam liste

| Kimlik | Problem | Karşılaştırılan | Referans (türü) | Eşiğin dayanağı; yakınsama | Durum ve yer | Paket |
|---|---|---|---|---|---|---|
| B01 | Cook membranı<br>*düzlem gerilme elastisite; ikinci aşamada J2* | yüklenen kenarın orta noktasının sehimi | P15: Q9 dizisinin limiti 23,97; sık anılan 23,96 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) (kendi yakınsama dizisi) | son iki ağın farkı; köşe tekilliği yüzünden Q9'da ~1,1 | **prototip**<br>P15 | WP11, WP16 |
| B02 | Scordelis–Lo çatısı<br>*kabuk, öz ağırlık* | serbest kenar ortasının düşey sehimi | P15: 0,3010 (32×32), limit 0,3016; sık anılan 0,3024 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) (kendi yakınsama dizisi + kaynak) | %1; ölçülen 1,75 | **prototip**<br>P15 | WP03, WP11 |
| B03 | Diyaframlı sıkıştırılmış silindir<br>*kabuk, tekil yük* | yük altındaki sehim | P15: 1,858e-5 (64×64); sık anılan 1,8248e-5 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) (kendi yakınsama dizisi + kaynak) | ağ belirtilerek %2; tekil yük kayma esnek kabukta logaritmik büyür | **prototip**<br>P15 | WP03, WP11 |
| B04 | Açıklıklı yarım küre<br>*çift eğrilikli kabuk* | yük altındaki radyal yer değiştirme | MacNeal ve Harder 1985 açılacak (kaynak) | %2; mertebe 2 | **planlı**<br>FlatShell yalnız dikdörtgen yüz alıyor; WP03-T1 sonrası | WP03 |
| B05 | Neredeyse sıkışmaz blok<br>*düzlem gerinim elastisite, ν → 0,5* | L2 hatası, basınç | depodaki kilitlenme çalışması (üretilmiş çözüm) | ölçülen L2 hatası; Taylor–Hood'da kilitlenme yok | **depoda**<br>`test_mesh_locking.py` | WP11 |
| B06 | Kalın cidarlı basınçlı silindir<br>*elastisite; ikinci aşamada tam plastik limit* | radyal yer değiştirme, limit basınç | Lamé çözümü; von Mises limit basıncı 2σ_y ln(b/a)/√3 (kapalı biçim) | %1; mertebe 2 | **planlı**<br>WP11-T3 kabul testi | WP11, WP02 |
| B07 | Kirsch deliği<br>*düzlem gerilme elastisite* | delik kenarında çevresel gerilme | 3 (tam) (kapalı biçim) | h² · sabit; ölçülen 1,97 | **prototip**<br>P15 | WP11, WP16 |
| B08 | Timoshenko konsolu<br>*düzlem gerilme elastisite* | uç sehimi, enerji hatası | Timoshenko ve Goodier (kapalı biçim) | mertebe aralığı; mertebe 1,8–2,25 | **depoda**<br>`test_timoshenko_cantilever.py` | WP11 |
| B09 | Hertz teması<br>*temas, elastisite* | en büyük basınç, temas yarıçapı | Hertz 1882 (depo kaydı) (kapalı biçim) | %2; 1–2 (temas kenarına bağlı) | **planlı**<br>WP10-T1 kabul testi | WP10 |
| B10 | Sürtünmeli kayma<br>*temas, Coulomb* | kayma gecikmesi şeridi, yapışma sınırı | depodaki kayma gecikmesi çözümü (kapalı biçim) | mevcut eşikler; — | **depoda**<br>`test_friction.py` | WP10 |
| B11 | Taylor silindir çarpması<br>*sonlu plastisite, dinamik, temas* | son boy, mantar çapı | yayımlanmış veri henüz seçilmedi (deney ve dış kod) | deney saçılımı; — | **engelli**<br>WP12-T5 ve WP10-T1 olmadan yapılamaz | WP02, WP12 |
| B12 | Çevrimsel tek eksenli plastisite<br>*malzeme noktası* | gerilme, teğet, ratcheting | NEML 1.5.4 (P10): ≤ 2,7e-13 (kapalı biçim ve bağımsız kod) | yerel çözücü toleransı; geri Euler: 1 | **depoda**<br>`test_cyclic_plasticity.py` | WP02 |
| B13 | Oransal olmayan iki eksenli plastisite<br>*malzeme noktası* | gerilme yolu | NEML 1.5.4 (P10), dört yasa (bağımsız kod) | yerel çözücü toleransı; geri Euler: 1 | **prototip**<br>P10 | WP02, WP16 |
| B14 | Doğrusal olmayan burkulma<br>*yay–çubuk ve kiriş* | kritik yük, ikincil dal | depodaki yay–çubuk modeli (kapalı biçim) | 1e-8 göreli; — | **depoda**<br>`test_bifurcation.py` | WP09 |
| B15 | Ani geçiş (snap-through)<br>*sığ kafes, büyük yer değiştirme* | limit yük, yol | von Mises kafesi (kapalı biçim) | 1e-9; — | **depoda**<br>`test_continuation.py` | WP09 |
| B16 | DCB (mod I)<br>*kohezif delaminasyon* | yük–açılma eğrisi, çatlak boyu, enerji salımı, kopma biçimi | depo kaydı ASM Z3–Z3c (LEFM (aynı ayrıklaştırmanın kompliyansı)) | ön kayıtlı eşikler; kohezif bölge başına ≥ 3 eleman | **depoda**<br>`test_dcb.py` | WP03 |
| B17 | ENF (mod II)<br>*kohezif delaminasyon* | yük–yer değiştirme, çatlak boyu | depo kaydı ASM Z11b (LEFM ve kiriş kuramı) | ön kayıtlı eşikler; aynı | **depoda**<br>`test_enf_tie.py` | WP03 |
| B18 | MMB (karışık mod)<br>*kohezif delaminasyon* | yayılma yükü, mod oranı | depo kaydı ASM Z12: bugün %54 fazla (LEFM) | ≤ %5 (WP03-T4 kabulü); aynı | **depoda**<br>`test_mmb.py` | WP03 |
| B19 | Kompakt çekme numunesi<br>*LEFM ve elastik-plastik kırılma* | K(a), J, yük–açılma | Peterson/Tada tipi K bağıntısı (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) (el kitabı ve deney) | %1 (K); 2 (J) | **planlı**<br>WP08-T4 ve WP04-T4 | WP04, WP08 |
| B20 | Tek kenar çentikli numune<br>*LEFM* | K, J, yol bağımsızlığı | Gross ve Srawley 1964 (depo kaydı) (el kitabı) | ön kayıtlı eşikler; 2 (J) | **depoda**<br>`test_jintegral.py` | WP04 |
| B21 | Çentikli plakada faz alanı kırılması<br>*faz alanı AT1, AT2* | tepe yer değiştirmesi / Griffith, çatlak yolu, enerji | P08: ℓ = 0,02'de 0,999 (AT2) ve 0,994 (AT1) (aynı ağda J integrali) | yük adımı %2 δ_G; ℓ → 0 ve h/ℓ sabitken 1'e | **prototip**<br>P08 | WP04 |
| B22 | Gevrek kırılmanın dokuz problemi<br>*dayanım, tokluk ve aradaki geçiş* | kritik yükler, çatlak yeri | Kamarei ve diğerleri 2026; ağ ve eğri verisi Duke deposunda (kapalı biçim, sınır ve deney) | %5 (kapalı biçimliler); probleme göre | **planlı**<br>WP04-T1 (1, 2, 4, 5, 8) ve WP04-T2 (hepsi) | WP04 |
| B23 | Mikro yapı homojenleştirmesi<br>*periyodik elastisite* | etkin C, sınır sırası | depo kaydı MH, MB; Hashin–Shtrikman (bağımsız uygulama ve sınırlar) | 1e-14 (iki uygulama); ağ mertebesi | **depoda**<br>`test_mesh_homogenization.py` | WP06 |
| B24 | Çok kristal plastisitesi<br>*Taylor modeli* | M, doku şiddeti | P06: tane başına sapma 1/n (doğrusal program (depo) ve DAMASK) | %1; 1/n (hız duyarlılığı) | **prototip**<br>P06 | WP05 |
| B25 | Kafes basması<br>*sonlu plastisite, temas* | eğim, ilk tepe, plato, yoğunlaşma | açık veri seti henüz seçilmedi (deney ve dış kod) | deney saçılımı; — | **engelli**<br>WP07-T2 (tepe) ve WP07-T5 (gerisi) | WP07 |
| B26 | Ağdan bağımsız hasar<br>*çatlak bandı, mikromorfik alan* | dissipasyon, yük–yer değiştirme | G_c · alan (kapalı biçim) | %1; sabit | **depoda**<br>`test_damage.py` | WP02, WP04 |
| B27 | Açık delikli IM7/8552 laminat<br>*kohezif çatlak; ikinci aşamada katman hasarı* | beş çapta dayanım | Camanho, Maimí ve Dávila 2007 (NTRS 20070035071) (deney) | deney saçılımı %2,8–5,8; ağdan bağımsız (P13: %0,02) | **prototip**<br>P13 | WP03, WP14, WP16 |
| B28 | Ters boyut etkisi (kalın katman blokları)<br>*delaminasyon baskın kırılma* | çapla artan dayanım | Wisnom ve Hallett 2009 (deney) | eğilimin işareti; — | **planlı**<br>WP03-T3 ve T4'ün negatif kontrolü | WP03 |
| B29 | IN625 çekme, dört gerinim hızı<br>*hıza bağlı plastisite* | gerilme–gerinim eğrisi | AM Bench 2022, 10.18434/mds2-2760 (deney) | tekrar deneylerin saçılımı; — | **planlı**<br>WP14-T2 | WP14, WP02 |
| B30 | IN718 baskı kirişi<br>*artık gerilme* | sehim, gerinim alanı | AM Bench 2022, 10.18434/mds2-2711 (deney) | ölçüm belirsizliği; — | **planlı**<br>WP13-T1 | WP13 |
| B31 | Katmanlı plaka, Navier (FSDT)<br>*katmanlı kabuk elemanı* | orta sehim | w* = 0,6627 ([0/90/90/0], a/h = 10) (kapalı biçim (P05'te çözüldü)) | %0,1 (n = 32); 2,00 (ölçülen) | **prototip**<br>P05 | WP03 |
| B32 | Pagano'nun 3-B laminat çözümü<br>*katmanlar arası gerilme* | σ_xz, σ_zz dağılımı | Pagano 1970 açılacak (kapalı biçim (elastisite)) | %5 (a/h ≥ 10); — | **planlı**<br>WP03-T2 | WP03 |
| B33 | FE² tutarlılığı<br>*iki ölçekli plastisite* | Hill–Mandel, teğet, tek fazlı sınır | P07: 2,5e-13; 5,4e-9; 1,2e-15 (özdeşlik) | sonlu fark hatası; karesel (makro Newton) | **prototip**<br>P07 | WP06 |
| B34 | Yarım sinüs taban darbesi<br>*şok tepki spektrumu* | SRS | tek serbestlik derecesi (kapalı biçim) | %0,1; 2 (zaman) | **planlı**<br>WP12-T1 | WP12 |
| B35 | Sürünme altında konsol tasarımı<br>*Norton sürünme + TO* | sürünme uyumu: 4,29 / 91,0 / 1897 mJ | arXiv 2607.22833 (makine özeti; sayılar elle doğrulanacak) (yayımlanmış sonuç) | %5; önce ileri çözüm; — | **planlı**<br>WP08-T6 | WP08, WP15 |
| B36 | Aynı girdi, başka işlemci yolu<br>*topoloji optimizasyonu* | değişen katı oranı, amaç saçılımı | P12: 22 örnekte 16'sı 1e-6 içinde (kendi içinde) | sınıf (tek, birkaç, kararsız); — | **prototip**<br>P12 | WP15, WP16 |

## 3. Notlar ve lisans

| Kimlik | Problem | Not | Veri ve lisans |
|---|---|---|---|
| B12 | Çevrimsel tek eksenli plastisite | Bağımsız kod karşılaştırması prototypes/p10_independent_oracle_neml.py | — |
| B18 | MMB (karışık mod) | Bilinen başarısızlık; test silinmez | — |
| B22 | Gevrek kırılmanın dokuz problemi | — | veri lisansı indirmeden önce okunacak |
| B26 | Ağdan bağımsız hasar | Tek çubuk; yapısal hâli WP04-T5 | — |
| B27 | Açık delikli IM7/8552 laminat | — | NTRS'te kamuya açık el yazması; sayılar kaynak gösterilerek kullanılır |
| B28 | Ters boyut etkisi (kalın katman blokları) | — | sayılar açık kopyadan okunacak |
| B29 | IN625 çekme, dört gerinim hızı | — | NIST açık lisansı |
| B30 | IN718 baskı kirişi | — | NIST açık lisansı |

## 4. Programda istenen yirmi beş problem

| Problem | Kimlik | Durum |
|---|---|---|
| Cook membranı | B01 | prototip |
| Scordelis–Lo çatısı | B02 | prototip |
| Sıkıştırılmış silindir | B03 | prototip |
| Açıklıklı yarım küre | B04 | bekliyor: bugünkü kabuk eğik yüz almıyor |
| Neredeyse sıkışmaz blok | B05 | depoda |
| Kalın cidarlı kap | B06 | planlı |
| Kirsch deliği | B07 | prototip |
| Timoshenko konsolu | B08 | depoda |
| Hertz teması | B09 | planlı |
| Sürtünmeli kayma | B10 | depoda |
| Taylor çarpması | B11 | engelli: açık çözücü ve temas yok; kapsam dışı kalması öneriliyor |
| Çevrimsel tek eksenli plastisite | B12 | depoda + bağımsız kod |
| İki eksenli plastisite | B13 | prototip |
| Doğrusal olmayan burkulma | B14 | depoda |
| Ani geçiş | B15 | depoda |
| DCB, ENF, MMB | B16, B17, B18 | depoda; MMB bilinen başarısızlık |
| Kompakt çekme | B19 | planlı |
| Tek kenar çentikli numune | B20 | depoda |
| Faz alanı kırılması | B21, B22 | prototip; dokuz problem planlı |
| Mikro yapı homojenleştirmesi | B23 | depoda |
| Çok kristal plastisitesi | B24 | prototip (Taylor) |
| Kafes basması | B25 | engelli: veri seçilmedi |
| Ağdan bağımsız hasar | B26 | depoda (tek çubuk) |

Eklenen on bir problemin (B27–B36 ve B22) nedeni: deney (B27–B30), kompozit kabuk (B31, B32), iki ölçek (B33), şok (B34), dış yayın (B35), tekrarlanabilirlik (B36).

## 5. Bu çalışmada koşulan klasik problemler

| Problem | Eleman, ağ | Sonuç | Kendi limiti | Sık anılan değer [G] | Yorum |
|---|---|---:|---:|---:|---|
| Cook, orta kenar sehimi | Q9, 32×32 | 23,961 | 23,97 | 23,96 | uyumlu; referans sehim, yüklenen kenarın **orta** noktasına ait |
| Kirsch | Q4, 64 | 3,0022 | — | 3 (kapalı biçim) | mertebe 1,97 |
| Scordelis–Lo | düz yüzlü kabuk, 32×32 | 0,30097 | 0,3016 | 0,3024 | −%0,5 |
| Sıkıştırılmış silindir | düz yüzlü kabuk, 64×64 | 1,858e-5 | 1,876e-5 | 1,8248e-5 | +%1,8; tekil yük kayma esnek kabukta ağla büyür |

Son iki satırdaki sapmalar hata değil, kuram farkıdır; ama referans kaynağı (MacNeal ve Harder 1985) açılmadan "geçti" denmez.

## 6. NAFEMS ve telif

NAFEMS problemleri kitaplarda ve üyelere açık raporlarda yayımlanıyor; bu turda hiçbiri açılmadı. Politika:

- problem tanımı ve kendi ürettiğimiz yakınsama limiti yazılır,
- yayımlanmış hedef değer yalnız kaynağı ve satırı gösterilerek, kısa alıntı olarak kullanılır,
- tablo ya da şekil kopyalanmaz; paylaşım koşulu okunmadan veri dosyası depoya konmaz.
