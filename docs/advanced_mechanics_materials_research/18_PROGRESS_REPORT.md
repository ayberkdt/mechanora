# 18 — İlerleme raporu: Sprint A, B, C ve D

25 Aralık 2026. Karşılaştırma noktası `main` dalının `d35af2e` commit'i. Uygulama programının istediği tablo ve on iki sorunun yanıtı burada durur ve her sprintin sonunda güncellenir. Her sayının ölçüldüğü kayıt `docs/foundations/prereg/` altındadır; kayıt adları köşeli parantezdedir. İşlerin tek tek durumu [BACKLOG.md](BACKLOG.md) içindedir.

Buradaki hiçbir sonuç uçuşa uygunluk ya da sertifikasyon iddiası değildir. Doğrusal burkulma katsayısı göçme yükü değildir; yakınsayan bir tasarımın en iyi tasarım olduğu gösterilmemiştir.

## Durum tablosu

| Alan | Başlangıç | Yeni durum | Kanıt | Kalan eksik |
|---|---|---|---|---|
| Doğrusal olmayan FEM | J2 çubuğu 24×6×6 ağda ikinci adımda reddediliyordu; adım P04'ün öngörücüsüyle geçirilince 38 475 serbestlik 431 s | 38 475 serbestlik 14,3 s (30 kat); 107 163 serbestlik 68 s ve 2,2–2,5 GB; 256 368 serbestlik 280 s ve 6,1 GB, tek iş parçacığı. Yük boşaltma, kopmuş parça ve neredeyse boş hücreler artık adımı reddettirmiyor. **D:** laminat kabukta büyük sehim, limit noktası, düz olmayan panel; yük denetiminde sıçrama tanjantın negatif özdeğerinden anlaşılıyor | eski kütüphaneyle yer değiştirme farkı 1,5e-15; iş ve enerji dengesi; yedi yasa 40 basamaklı çözümle [SE1–SE6, SE8–SE11]; eğri kolon kapalı biçimden en çok %0,40, devrilen kemer 0,989, kusurlu silindir %1,7 [SD7a, SD11, SD12] | F-bar, yani plastik akışta hacim kilitlenmesine karşı eleman; geçmişte temas; bir milyon serbestlik (çarpan için kestirim 16 GB); sonlu gerinimde kazanç 6,5 kat; kabukta dönme 10 derecenin altında olmalı, ölçülmüş kusur yok |
| Malzeme modelleri | 28 yasa sınıfı, her biri kendi testiyle; ölçümle karşılaştırılmış yasa yok | 28 sınıf aynı 17 sınamadan geçiyor, sınırının dışında kullanılan yasa uyarı veriyor, kart her sayının kaynağını istiyor, 14 yasanın güncellemesinin türevi var. **D:** ilk yeni yasa, katmanların ilerlemeli hasarı (dört kırılma türü, çatlak bandı, kıvrılma bandı); uygunluk takımı artık düzlem gerilme yasalarını da sınıyor | yerleştirilen 23 hatanın 23'ü bulundu; NEML 1.5.4 ile 47 yük geçmişinde gerilme ≤ 4,3e-13; IN625 ile kör sınama [SB1–SB4, SB5b, SC1] | Hill 1948 basılmış IN625'te **başarısız**: ortalama hata 23,4 MPa, yönden bağımsız yasanınki 10,2 MPa. Çevrimsel yükleme ve sürünme için ölçüm yok; tek kristal modeli yok |
| Kompozitler | Laminat tek noktada hesaplanıyordu, kabuk izotropikti; delikli laminat tahmini prototipteydi | **D:** katmanlı MITC4 kabuk (durağan, ısıl, titreşim, burkulma), katman ve katmanlar arası gerilme, sandviç kararsızlıkları, basınç altında delaminasyon, istif araması, lif yolu, hepsi tasarım kısıtı; YAML'dan tam katmanlı istife ve düz olmayan panele kadar; uçtan uca uydu paneli | plaka %0,08, NAFEMS R0031 iki örnek, pyfe3d %0,02–0,03 [SD1]; 43 046 721 dizilişin en iyisi [SD6]; dokuz delikli deney, ikinci laminat kör: −%1,1 ile +%7,9 [SD3]; panel çözümü bağımsız polinom çözümünden en çok %0,8 [SD7b] | 2 ve 8 mm delikte %14,5 ve %10,2 yüksek (**%10 ölçütü tutmadı**). Yüz kararsızlıkları deneyle karşılaştırılmadı; bal peteği verisi varsayım; yüz–çekirdek ayrılması, bağlantı ve basınçta delik yok |
| Kırılma | Ani yük düşüşünde türev sessizce yanlış işaret verebiliyordu; tümüyle kopan parçadan sonra çözüm reddediliyordu | Yanıtın kırık ya da sıçramalı olduğu altı olay ayırt ediliyor. Yük geçmişindeki sıçrama bulunuyor ve türevi reddediliyor. Kopmuş çubuk çekilmeye devam edilebiliyor. **D:** mod oranı yolda değişen kohezif yasa, kapanma tekniği (VCCT), ince delaminasyonun açabileceği enerjiye her boy ve biçim için üst sınır | sıçrama adımın 0,0195–0,0203'ünde bulundu, kapalı biçim 0,0196 [SC4, SE8]; MMB'de yayılma yükü dört mod oranında kırılma mekaniğinden −%1,1 ile +%3,9, eski kuralda %54 [SD4]; daire ve elips 7e-12 [SD7b] | Sıçramanın içinden geçen türev; sıçrama yalnız bir çubukta denendi. Yorulma ve çatlak büyümesi, geçmişte temas (Sprint E); kohezif yasanın varsayılanı eski kural |
| Optimizer | Geçmişe bağlı türev üç özel çözücüdeydi; genel ağda yalnız esneklik ve hacim | Tek adjoint, 14 küçük gerinim yasası ve bütün elemanlar için. Genel ağda gerilme, burkulma, frekans ve yük geçmişi `Study` içinde; ilk üçü YAML'dan da. İlk değeri sıfıra yakın amaçta kısıt artık çiğnenmiyor. **D:** katman kalınlığı ve açısı bölge bölge; istif, tam katman ve çekirdek levhası için üst sınırlı arama | üç eski adjointle fark ≤ 1e-12; yedi elemanda Taylor sınaması ≤ 5,7e-7; mekanizma örneği uygun, durağanlık artığı 1e-8 [SC2, SC3, SC5–SC7]; laminat türevleri ≤ 1,1e-8, SLSQP ile 1e-8 aynı tasarım [SD1, SD2]; 252 laminat tek tek hesaplanarak [SD10] | Sonlu gerinimde türev; ağ yolunda projeksiyon (kolon örneğinin %70'i gri); düz olmayan panelin sınırı tasarımın içinde değil, sonradan bakılıyor; bölgeler arasında biten katmanlar |

## On iki soru

**1. Hangi üretim modülleri geliştirildi?**

- Çözücü: `fem/mesh/` altında `kernels`, `linear`, `assembly`, `history`; `solvers/` altında `ordering`, `supernodal`, `direct`, `pardiso`, `newton`; ölçüm için `execution/bench`.
- Malzeme temeli: `core/` altında yeni `conformance`, `validity`, `update_derivative`, `least_squares`; `optimization/material_cards` (kart 2.0).
- Ölçümle karşılaştırma ve izlenebilirlik: yeni `optimization/measured_data`, `optimization/card_data`, `fem/mesh/open_hole`, `configuration/claims`, `configuration/ykn`.
- Tasarım: yeni `optimization/history_adjoint`, `optimization/mesh_responses`, `optimization/events`; `configuration/mesh_build` ve uyumluluk matrisi.
- Kompozit (D): `core/` altında yeni `laminate_section`, `laminate_elasticity`, `lamination`, `sandwich`, `sublaminate`, `ply_damage`, `shock`; `fem/` altında yeni `laminated_shell`, `shell_nonlinear`, `base_motion`, `mesh/laminate_damage`, `mesh/crack_closure`; `optimization/` altında yeni `laminate_design`, `laminate_responses`, `sandwich_responses`, `stacking`, `whole_plies`, `imperfect_panel`, `fiber_steering`; `configuration/laminate_build` (YAML `domain: {type: laminate}`). `core/cohesive`, `fem/mesh/history`, `solvers/continuation` ve `core/conformance` geliştirildi; ızgara kodunun rastgele titreşimi artık `base_motion` ile ortak.

**2. Hangi fiziksel modeller eklendi?** A–C'de yeni bünye yasası yok; delikli laminatın dayanımı için yoğunlaştırılmış kohezif çatlak ve Hill 1948 katsayılarının üç yöndeki akma gerilmesinden bulunması eklendi. D'de eklenenler:

- katmanlı kabuk: birinci mertebe kayma kuramı, kesme rijitliği denge gerilmelerinin enerjisinden, katmanlar arası gerilme dengeden [SD1];
- katmanların ilerlemeli hasarı: lif ve matris, çekme ve basınç; enerji çatlak bandının boyundan bağımsız [SD3];
- mod oranının o anki değerini kullanan kohezif eşik; çatlak kapanma integrali [SD4];
- sandviç: buruşma, hücre içi burkulma, kesme kırışması, çekirdek kesmesi [SD5];
- basınç altında delaminasyonun açabileceği enerji için üst sınır; büyüme ölçütü düz şerit için tam, öteki biçimler için kestirim [SD7b];
- şok tepki spektrumu ve hareket eden mesnet [SD9]; düz olmayan panel ve kusurlu silindir, büyük sehim [SD7a, SD11, SD12].

**3. Hangi mevcut hatalar düzeltildi?**

- Geçmiş çözücüsü, ağ inceltilince çözülebilir adımı reddediyordu [SE3].
- Tümüyle kopan parçadan sonra adım kabul edilmiyordu [SE8].
- Doymalı pekleşmesi olan yasalar ve sürünme yasaları, gerinimi %100'ü kat kat aşan, neredeyse boş hücrelerde yuvarlama yüzünden yanıt vermiyordu; on iki rastgele gri tasarımın ikisi bu yüzden reddediliyordu [SE11].
- MMA ve GCMMA, ilk amaç değeri sıfıra yakınken hacim kısıtını %58'e kadar aşıyordu [SC5].
- Birim hücre optimizasyonunda tek adım yük yolunu kesebiliyordu.
- PARDISO ile her çarpanlama MKL kitaplığını yeniden arıyordu: 0,4 ms'lik iş 146–233 ms. Yanlış bildirilen simetri sessizce kabul ediliyordu [SE9].
- SciPy 1.14.1'de Prony katsayılarını bulan en küçük kareler hiç bitmeyebiliyordu [SE9].
- CI'ın sonucu işlemciye bağlı testleri: yuvarlama düzeyinde olan ayrıldı, gerçek hata olan (birim hücre) onarıldı.
- D: MMB'deki %54 sapmanın nedeni ağ ya da eleman değildi, ilk hasar anındaki tokluğu dondurup saklayan kuraldı [SD4]. Eski kural varsayılan olarak duruyor, çünkü kayıtlı sonuçlar ona dayanıyor.
- D: eğri kabukta sonucu %0,6–21 değiştiren yapay dönme rijitliği yeni elemanda yok (en çok %0,009); eski `FlatShell` olduğu gibi duruyor, belgede uyarı var [SD1, risk R08].
- D sırasında bütün testler PARDISO ile koşulunca çıktı, `main`'de de var: bir süreçte ilk yüzey hesaplandığında numba, Linux'ta torch'un ve PARDISO'nun iş parçacığı sayısını da çekirdek sayısına çıkarıyordu, kullanıcı ne seçmiş olursa olsun. Bir taramanın sonraki koşuları meşgul makinede 10–25 kat yavaşlıyor ve başka yuvarlıyordu [SE12].
- D: kendi yazdıklarımda bulunanlar: panelin kusurlu hesabı yalnız katmanlara ve buruşmaya bakıyordu, kalan sınır payı 1,29 değil **1,07** [SD11]; yük denetimli çözücü devrilmiş kemerden fark etmeden devam ediyordu [SD11]; etkin kütle ölçütü tutarlı kütle matrisi için yanlış yazılmıştı [SD9].

**4. Hangi prototipler üretim koduna taşındı?** P01 (uygunluk), P02 (geçerlilik), P04 (öngörücü), P09 (olaylar), P10 (NEML), P11, P19 ve P20 (hız), P13 (delik), P14 (YKN), P21 (amaç ölçeği). P17'nin yalnız reddetme kuralı taşındı, düzeltme terimi taşınmadı. D'de P05 (katmanlı eleman) taşındı. Taşınmayanlar: P03, P06, P07, P08, P12, P15, P16, P18. P13, P17 ve P20'nin geçerlilik koşulları [17](17_PROTOTYPES_REVISITED.md) numaralı belgede.

**5. Kaç test eklendi?** 5 211'den A–C sonunda 6 091'e, D sonunda 6 463'e; hızlı takım 5 029'dan 5 907'ye ve 6 267'ye. Hiçbir test silinmedi. Üç durum "desteklenmez" listesinden çıktı, çünkü artık destekleniyor. D'nin on üç kaydında ilk koşuda kalan sınamalar duruyor: gerçek sapmalar beklenen başarısızlık olarak, testin kendi kusurları kayıtta.

**6. Hangi bağımsız yazılımlarla karşılaştırıldı?** NEML 1.5.4 (dokuz yasa, 47 geçmiş), Intel MKL PARDISO ve SuperLU (doğrusal çözüm), YKN (iddia zincirleri). D: pyfe3d 0.12.3 (kabuk; frekans %0,02, burkulma %0,03), SciPy'nin SLSQP'si (aynı tasarım problemleri), Uncertis (Koiter yasası: küçük kusurda %0,6 içinde aynı, duvarın onda birinde %6,0 yüksek, yani güvensiz yanda [SD12]). NAFEMS R0031'in iki laminat örneği basılı hedeflerle. Abaqus, CalculiX, Code_Aster gibi ikinci bir FE koduyla doğrusal olmayan karşılaştırma yapılmadı.

**7. Hangi deneysel veriler kullanıldı?** Üç kaynak: Camanho ve ark. 2007 (IM7/8552 katman özellikleri ve delikli çekme), Wisnom ve ark. 2010 (aynı malzeme, başka laminat), Moser ve ark. 2024 (basılmış IN625, beş yön). D yeni veri getirmedi: aynı iki laminat bu kez tek tek katmanlardan hesaplandı, ikincisi kör. Sayılar tablolardan aktarıldı; ikinci bir kişi basılı sayfayla karşılaştırmadı. Kaynak, lisans ve kullanım `examples/foundations/measured/` altında.

**8. Performans ne kadar değişti?** Küçük gerinimde 15–30 kat, sonlu gerinimde 6,5 kat; PARDISO'nun kurulu olması oranı değiştirmiyor, çünkü eski geçmiş çözücüsü onu kullanmıyordu. 2 000 bilinmeyenin altında çarpanlama hızlanmıyor. Bütün geçmişin gradyanı ileri çözümün 0,54–0,70 katı sürüyor [SE4, SE6, SC2]. D hız işi değildi; yeni yolun süresi: 396 294 bilinmeyenli laminat kabuk 14,4 s ve 4,6 GB [SD1], örnek panelin dosyadan tasarımı 45 s, tam katmanlı arama 20 s, kusurlu panel 2 s (tek iş parçacığı).

**9. Gerileme oldu mu?** Bulunmadı.

| Sınama | Sonuç | Kayıt (`docs/olcumler/`) |
|---|---|---|
| hızlı takım, güncel sürümler | 5 696 geçti, 0 başarısız, 78 atlandı, 128 beklenen başarısızlık | `tam_takim_064636a.txt` |
| hızlı takım, kullanıcının sürümleri ve PARDISO | 5 699 geçti, 0 başarısız, 75 atlandı, 131 beklenen başarısızlık | `se9_tam_takim_2.txt` |
| hızlı takım, desteklenen en eski sürümler, NEML ve YKN kurulu | 5 754 geçti, 18 atlandı, 131 beklenen başarısızlık, **1 başarısız**: `main`'de de vardı, testin kendi referansındaydı, onarıldı | `se9_tam_takim_3.txt` |
| 184 yavaş test | 148 geçti, 30 beklenen başarısızlık, 1 beklenmeyen geçiş; 4'ü CUDA ya da gmsh istediği için atlandı, 1'i 6 GB'a sığmadığı için koşulamadı | `yavas_takim_24_aralik.txt` |
| `main`'deki 27 YAML örneği, aynı ortamda onar iterasyon | hepsi bitine kadar aynı | `ornekler_main_ile_ayni.txt` |
| **D:** hızlı takım, kullanıcının sürümleri ve PARDISO | ilk koşuda 5 başarısız: numba'nın iş parçacığı hatası (3), yanlış fark adımı (1), yuvarlamaya bağlı eski bir beklenen başarısızlık (1) [SE12]. Onarımdan sonra 6 051 geçti, 1 başarısız, 75 atlandı, 137 beklenen başarısızlık | `sd_tam_takim_1.txt`, `sd_tam_takim_2.txt` |
| **D:** hızlı takım, güncel sürümler | 6 041 geçti, 1 başarısız, 85 atlandı, 135 beklenen başarısızlık | `sd_tam_takim_3.txt` |
| **D:** 196 yavaş test | 156 geçti, 33 beklenen başarısızlık, 1 beklenmeyen geçiş (yuvarlama düzeyinde), 0 başarısız; 3'ü gmsh, 1'i CUDA istediği, 2'si 6 GB'a sığmadığı için koşulamadı | `sd_yavas_takim.txt` |
| **D:** `main`'deki 27 YAML örneği, aynı ortamda onar iterasyon | hepsi yine bitine kadar aynı | `sd_ornekler_main_ile_ayni.txt` |
| **D:** 19 test dosyası, en eski sürümler | 499 geçti, 1 başarısız (aynı fark adımı, onarıldı), 6 atlandı, 12 beklenen başarısızlık | `sd_en_eski_surumler.txt` |

D'nin iki tam koşusunda kalan tek başarısızlık aynıdır: atlanan testlerin listesinde yeni bir kontrol eksikti; liste tamamlandı ve o dosya geçiyor. Beklenen başarısızlık olarak duran iki eski sınama (GTN çubuğu DX02, Mooney–Rivlin A03) artık geçiyor. Davranışı bilerek değişenler: bir adımın varsayılan başlangıcı (eskisi `start="boundary"` ile istenebilir), yanlış bildirilen simetrinin reddi, geçerlilik sınırında uyarı.

**10. Neler doğrulanmadı?** Windows (hiç koşulmadı), Windows'ta PARDISO, CUDA, gmsh yolu, 6 GB'tan çok bellek isteyen iki yavaş test, bu dalların GitHub CI'ı, ondaki üç yeni iş (NEML, YKN, pyfe3d) ve testleri çekirdek sayısı kadar süreçte koşan yeni CI komutu, bir milyon serbestlik, ızgara çözücüsünün süresinin ±%2 içinde kaldığı (bu makinede ölçüm saçılımı daha büyük).

D için ayrıca: yüz kararsızlıkları ve delaminasyon sınırı hiçbir deneyle karşılaştırılmadı; bal peteğinin bütün verisi, katmanın yoğunluğu, genleşmesi ve üçüncü yönü varsayım; panelin yükleri uydurma; kusurun büyüklüğü (0,5 mm) varsayım, ölçülmüş kusur biçimi yok; NASA SP-8007 katsayısı Uncertis'ten isteniyor ve testte onun yerine bir vekil var (gerçek paketle bir kez elle bakıldı); pyfe3d testleri yalnız onun kurulu olduğu ortamda koşuyor.

**11. Yeni araştırma soruları.**

- Doğrusal sınırlarla bulunan en iyi panelin kendi kusuruna payı kalmıyor: sürekli tasarım 0,5 mm kusurla yükün 1,31 katında sınıra varıyor, 1,5 gerekirken. Kusurlu yolun türevi tasarımın içine alınabilir mi [SD11]?
- Çatlak bandının yüksekliği 0,8–3,3 mm arasında sonucu %2'den az değiştiriyor, altında laminat fazla dayanıklı çıkıyor. Bu uzunluk ölçülebilir mi, başka malzemede nereye düşer [SD3]?
- Delaminasyonun büyüme sınırı 4/3 R düz şerit için kanıtlı. Başka biçimlerde cephe boyunca en büyük değer için bir kanıt ya da karşı örnek yok [SD7b].
- Lif yolu tasarımında kazancın çoğu dönüş yarıçapıyla gidiyor: serbest tasarım +%64, 635 mm ile +%16. İstif aramasındaki gibi bir üst sınır burada yok [SD6].

- Ani yük düşüşünün içinden geçen türev: tek çubukta kapalı biçimi var, genel bir FE modelinde kritik durumun nasıl bulunacağı açık.
- Küçük delikte dayanım: düz kohezif çatlak 6 mm'nin üstünde tutuyor, 3 mm'de %9,5 yüksek. Eksik olan lif çekilmesi ve yarılma olabilir.
- Plastik tasarımda gri hücrelerin payı: parça kesilip çıkarılınca tepe yer değiştirmesindeki kazanç %16'dan %7'ye, kalıcı sarkmadaki %93'ten %78'e iniyor [SC6].
- Basılmış metalde 30° ile 60° arası: Hill 1948 tutmuyor. Aynı kaynağın %5, 10 ve 20 gerinimdeki gerilmeleri hiç kullanılmadı ve kör sınama için ayrıldı.

**12. Sıradaki darboğaz.** Ölçülmüş veri: kompozit tarafında artık hesaplanabilen çok şey var, karşılaştırılacak deney yok (sandviç panel, basınçta delik, kusurlu silindir). Kodda sıradaki sprint E: çok eksenli yorulma (WP08-T1), çatlak büyümesi (WP08-T4), çok eksenli rastgele titreşim (WP12-T3); üçünün de ön koşulları tamam. Ölçekte sıradaki sınır çarpanın belleği.

## `main` için hazır olan ve olmayan

İki dal da `main`'in üstüne düz eklenir: önce `feat/solver-engineering` (A–C), üstünde `feat/composite-structures` (D). Kod, testler ve kayıtlar alınmaya hazır; yalnız Windows'ta hiç koşulmadığı için önce bir PR açılıp CI sonucunun görülmesi gerekir. `main`'in CI'ı 23 Aralık'ta kırmızı: Windows'ta 4 891 test geçti, biri yuvarlama yüzünden beklenmedik biçimde geçtiği için başarısız sayıldı. Haftalık işte de üç test başarısız. Dördü `feat/solver-engineering` dalında ele alındı, ama CI'da henüz görülmedi. Doğrulanmış sayılmaması gerekenler: IN625 için Hill kartı; düz çatlak modelinde 6 mm'den, katman hasarında 3 mm'den küçük delikler; YAML'dan gelen genel ağ tasarımlarının hacmi (projeksiyon yok); sandviç yüzlerinin buruşma ve hücre içi burkulma yükü (azaltma katsayısı kullanıcının); varsayılmış bal peteği verisiyle bulunan panel kütlesi.
