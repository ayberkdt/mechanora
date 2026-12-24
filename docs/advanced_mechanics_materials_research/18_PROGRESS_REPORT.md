# 18 — İlerleme raporu: Sprint A, B ve C

24 Aralık 2026. Karşılaştırma noktası `main` dalının `d35af2e` commit'i. Uygulama programının istediği tablo ve on iki sorunun yanıtı burada durur ve her sprintin sonunda güncellenir. Her sayının ölçüldüğü kayıt `docs/foundations/prereg/` altındadır; kayıt adları köşeli parantezdedir. İşlerin tek tek durumu [BACKLOG.md](BACKLOG.md) içindedir.

Buradaki hiçbir sonuç uçuşa uygunluk ya da sertifikasyon iddiası değildir. Doğrusal burkulma katsayısı göçme yükü değildir; yakınsayan bir tasarımın en iyi tasarım olduğu gösterilmemiştir.

## Durum tablosu

| Alan | Başlangıç | Yeni durum | Kanıt | Kalan eksik |
|---|---|---|---|---|
| Doğrusal olmayan FEM | J2 çubuğu 24×6×6 ağda ikinci adımda reddediliyordu; adım P04'ün öngörücüsüyle geçirilince 38 475 serbestlik 431 s | 38 475 serbestlik 14,3 s (30 kat); 107 163 serbestlik 68 s ve 2,2–2,5 GB; 256 368 serbestlik 280 s ve 6,1 GB, tek iş parçacığı. Yük boşaltma, kopmuş parça ve neredeyse boş hücreler artık adımı reddettirmiyor | eski kütüphaneyle yer değiştirme farkı 1,5e-15; iş ve enerji dengesi; yedi yasa 40 basamaklı çözümle [SE1–SE6, SE8–SE11] | F-bar, yani plastik akışta hacim kilitlenmesine karşı eleman; geçmişte temas; bir milyon serbestlik (çarpan için kestirim 16 GB); sonlu gerinimde kazanç 6,5 kat |
| Malzeme modelleri | 28 yasa sınıfı, her biri kendi testiyle; ölçümle karşılaştırılmış yasa yok | Yeni yasa eklenmedi. 28 sınıf aynı 17 sınamadan geçiyor, sınırının dışında kullanılan yasa uyarı veriyor, kart her sayının kaynağını istiyor, 14 yasanın güncellemesinin türevi var | yerleştirilen 23 hatanın 23'ü bulundu; NEML 1.5.4 ile 47 yük geçmişinde gerilme ≤ 4,3e-13; IN625 ile kör sınama [SB1–SB4, SB5b, SC1] | Hill 1948 basılmış IN625'te **başarısız**: ortalama hata 23,4 MPa, yönden bağımsız yasanınki 10,2 MPa. Çevrimsel yükleme ve sürünme için ölçüm yok; tek kristal modeli yok |
| Kompozitler | Delikli laminat tahmini prototipteydi; üst sınırı sonuç görüldükten sonra seçilmişti | Model üretim kodunda. Başka bir grubun ikinci laminatında, hiçbir sayı ayarlanmadan, dört delikten üçü 2 standart sapmalık bandın içinde | ortalama hata %2,9; nokta gerilme yöntemi %9,5, içsel kusur yöntemi %8,6 [SB5] | 3,175 mm delikte %9,5 yüksek (**başarısız**). Katmanlı kabuk, katman gerilmesi, ilerlemeli katman hasarı, sandviç ve laminat optimizasyonu başlamadı (Sprint D) |
| Kırılma | Ani yük düşüşünde türev sessizce yanlış işaret verebiliyordu; tümüyle kopan parçadan sonra çözüm reddediliyordu | Yanıtın kırık ya da sıçramalı olduğu altı olay ayırt ediliyor. Yük geçmişindeki sıçrama bulunuyor ve türevi reddediliyor. Kopmuş çubuk çekilmeye devam edilebiliyor | sıçrama adımın 0,0195–0,0203'ünde bulundu, kapalı biçim 0,0196 [SC4, SE8] | Sıçramanın içinden geçen türev; sıçrama yalnız bir çubukta denendi. Yorulma, temas, şok ve değişken modlu kohezif yasa yok (Sprint E) |
| Optimizer | Geçmişe bağlı türev üç özel çözücüdeydi; genel ağda yalnız esneklik ve hacim | Tek adjoint, 14 küçük gerinim yasası ve bütün elemanlar için. Genel ağda gerilme, burkulma, frekans ve yük geçmişi `Study` içinde; ilk üçü YAML'dan da. İlk değeri sıfıra yakın amaçta kısıt artık çiğnenmiyor | üç eski adjointle fark ≤ 1e-12; yedi elemanda Taylor sınaması ≤ 5,7e-7; mekanizma örneği uygun, durağanlık artığı 1e-8 [SC2, SC3, SC5–SC7] | Sonlu gerinimde türev; ağ yolunda projeksiyon (kolon örneğinin %70'i gri); üç boyutlu demonstrasyon |

## On iki soru

**1. Hangi üretim modülleri geliştirildi?**

- Çözücü: `fem/mesh/` altında `kernels`, `linear`, `assembly`, `history`; `solvers/` altında `ordering`, `supernodal`, `direct`, `pardiso`, `newton`; ölçüm için `execution/bench`.
- Malzeme temeli: `core/` altında yeni `conformance`, `validity`, `update_derivative`, `least_squares`; `optimization/material_cards` (kart 2.0).
- Ölçümle karşılaştırma ve izlenebilirlik: yeni `optimization/measured_data`, `optimization/card_data`, `fem/mesh/open_hole`, `configuration/claims`, `configuration/ykn`.
- Tasarım: yeni `optimization/history_adjoint`, `optimization/mesh_responses`, `optimization/events`; `configuration/mesh_build` ve uyumluluk matrisi.

**2. Hangi fiziksel modeller eklendi?** Yeni bünye yasası eklenmedi. Eklenen iki şey: delikli laminatın dayanımı için yoğunlaştırılmış kohezif çatlak ve Hill 1948 katsayılarının üç yöndeki akma gerilmesinden bulunması. Program en etkili işten başlamayı istediği için önce var olan yasalar birleştirildi ve sınandı.

**3. Hangi mevcut hatalar düzeltildi?**

- Geçmiş çözücüsü, ağ inceltilince çözülebilir adımı reddediyordu [SE3].
- Tümüyle kopan parçadan sonra adım kabul edilmiyordu [SE8].
- Doymalı pekleşmesi olan yasalar ve sürünme yasaları, gerinimi %100'ü kat kat aşan, neredeyse boş hücrelerde yuvarlama yüzünden yanıt vermiyordu; on iki rastgele gri tasarımın ikisi bu yüzden reddediliyordu [SE11].
- MMA ve GCMMA, ilk amaç değeri sıfıra yakınken hacim kısıtını %58'e kadar aşıyordu [SC5].
- Birim hücre optimizasyonunda tek adım yük yolunu kesebiliyordu.
- PARDISO ile her çarpanlama MKL kitaplığını yeniden arıyordu: 0,4 ms'lik iş 146–233 ms. Yanlış bildirilen simetri sessizce kabul ediliyordu [SE9].
- SciPy 1.14.1'de Prony katsayılarını bulan en küçük kareler hiç bitmeyebiliyordu [SE9].
- CI'ın sonucu işlemciye bağlı testleri: yuvarlama düzeyinde olan ayrıldı, gerçek hata olan (birim hücre) onarıldı.

**4. Hangi prototipler üretim koduna taşındı?** P01 (uygunluk), P02 (geçerlilik), P04 (öngörücü), P09 (olaylar), P10 (NEML), P11, P19 ve P20 (hız), P13 (delik), P14 (YKN), P21 (amaç ölçeği). P17'nin yalnız reddetme kuralı taşındı, düzeltme terimi taşınmadı. Taşınmayanlar: P03, P05, P06, P07, P08, P12, P15, P16, P18. P13, P17 ve P20'nin geçerlilik koşulları [17](17_PROTOTYPES_REVISITED.md) numaralı belgede.

**5. Kaç test eklendi?** 5 211'den 6 091'e; hızlı takım 5 029'dan 5 907'ye. Hiçbir test silinmedi. Üç durum "desteklenmez" listesinden çıktı, çünkü artık destekleniyor.

**6. Hangi bağımsız yazılımlarla karşılaştırıldı?** NEML 1.5.4 (dokuz yasa, 47 geçmiş), Intel MKL PARDISO ve SuperLU (doğrusal çözüm), YKN (iddia zincirleri). Abaqus, CalculiX, Code_Aster gibi ikinci bir FE koduyla karşılaştırma yapılmadı.

**7. Hangi deneysel veriler kullanıldı?** Üç kaynak: Camanho ve ark. 2007 (IM7/8552 katman özellikleri ve delikli çekme), Wisnom ve ark. 2010 (aynı malzeme, başka laminat), Moser ve ark. 2024 (basılmış IN625, beş yön). Sayılar tablolardan aktarıldı; ikinci bir kişi basılı sayfayla karşılaştırmadı. Kaynak, lisans ve kullanım `examples/foundations/measured/` altında.

**8. Performans ne kadar değişti?** Küçük gerinimde 15–30 kat, sonlu gerinimde 6,5 kat; PARDISO'nun kurulu olması oranı değiştirmiyor, çünkü eski geçmiş çözücüsü onu kullanmıyordu. 2 000 bilinmeyenin altında çarpanlama hızlanmıyor. Bütün geçmişin gradyanı ileri çözümün 0,54–0,70 katı sürüyor [SE4, SE6, SC2].

**9. Gerileme oldu mu?** Bulunmadı.

| Sınama | Sonuç | Kayıt (`docs/olcumler/`) |
|---|---|---|
| hızlı takım, güncel sürümler | 5 696 geçti, 0 başarısız, 78 atlandı, 128 beklenen başarısızlık | `tam_takim_064636a.txt` |
| hızlı takım, kullanıcının sürümleri ve PARDISO | 5 699 geçti, 0 başarısız, 75 atlandı, 131 beklenen başarısızlık | `se9_tam_takim_2.txt` |
| hızlı takım, desteklenen en eski sürümler, NEML ve YKN kurulu | 5 754 geçti, 18 atlandı, 131 beklenen başarısızlık, **1 başarısız**: `main`'de de vardı, testin kendi referansındaydı, onarıldı | `se9_tam_takim_3.txt` |
| 184 yavaş test | 148 geçti, 30 beklenen başarısızlık, 1 beklenmeyen geçiş; 4'ü CUDA ya da gmsh istediği için atlandı, 1'i 6 GB'a sığmadığı için koşulamadı | `yavas_takim_24_aralik.txt` |
| `main`'deki 27 YAML örneği, aynı ortamda onar iterasyon | hepsi bitine kadar aynı | `ornekler_main_ile_ayni.txt` |

Beklenen başarısızlık olarak duran iki eski sınama (GTN çubuğu DX02, Mooney–Rivlin A03) artık geçiyor. Davranışı bilerek değişenler: bir adımın varsayılan başlangıcı (eskisi `start="boundary"` ile istenebilir), yanlış bildirilen simetrinin reddi, geçerlilik sınırında uyarı.

**10. Neler doğrulanmadı?** Windows (hiç koşulmadı), Windows'ta PARDISO, CUDA, gmsh yolu, 6 GB'tan çok bellek isteyen bir yavaş test, bu dalın GitHub CI'ı ve ondaki iki yeni iş (NEML, YKN), bir milyon serbestlik, ızgara çözücüsünün süresinin ±%2 içinde kaldığı (bu makinede ölçüm saçılımı daha büyük).

**11. Yeni araştırma soruları.**

- Ani yük düşüşünün içinden geçen türev: tek çubukta kapalı biçimi var, genel bir FE modelinde kritik durumun nasıl bulunacağı açık.
- Küçük delikte dayanım: düz kohezif çatlak 6 mm'nin üstünde tutuyor, 3 mm'de %9,5 yüksek. Eksik olan lif çekilmesi ve yarılma olabilir.
- Plastik tasarımda gri hücrelerin payı: parça kesilip çıkarılınca tepe yer değiştirmesindeki kazanç %16'dan %7'ye, kalıcı sarkmadaki %93'ten %78'e iniyor [SC6].
- Basılmış metalde 30° ile 60° arası: Hill 1948 tutmuyor. Aynı kaynağın %5, 10 ve 20 gerinimdeki gerilmeleri hiç kullanılmadı ve kör sınama için ayrıldı.

**12. Sıradaki darboğaz.** Katmanlı MITC4 kabuk (WP03-T1): altısı doğrudan, dördü dolaylı olmak üzere on açık iş onu bekliyor ve kendi ön koşulları tamam. Ölçekte sıradaki sınır çarpanın belleği. Üçüncüsü ölçülmüş veri: iki malzeme ve üç kaynak var.

## `main` için hazır olan ve olmayan

Dalın bütün commit'leri `main`'in üstüne düz eklenir. Kod, testler ve kayıtlar alınmaya hazır; yalnız Windows'ta hiç koşulmadığı için önce bir PR açılıp CI sonucunun görülmesi gerekir. Doğrulanmış sayılmaması gerekenler: IN625 için Hill kartı, 6 mm'den küçük delikler, YAML'dan gelen genel ağ tasarımlarının hacmi (projeksiyon yok).
