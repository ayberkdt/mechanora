# 07 — Uygulama kilometre taşları

Sekiz basamak; her birinin giriş koşulu, çıkış kanıtı ve durma kuralı var. Takvim verilmiyor: büyüklükler `S/M/L` ve depoda bitmiş benzer işlerin satır sayısıyla tarif edildi.

Her kutunun son satırı, sonraki basamağı açan kapıdır. Kaynak: [`diagrams/development_roadmap.mmd`](diagrams/development_roadmap.mmd).

```mermaid
flowchart TB
  classDef tas fill:#e8eaf6,stroke:#4a5699,color:#1b1b1b
  M0["<b>M0 Onarım ve ölçüm tabanı</b><br/>8 iş: P0 8<br/>Kapı: 20 kat hızlı, aynı sonuç"]:::tas
  M1["<b>M1 Kanıt altyapısı ve ilk deney karşılaştırması</b><br/>11 iş: P0 10, P2 1<br/>Kapı: ölçülmüş veri, bağımsız kod, YKN zinciri"]:::tas
  M2["<b>M2 Türevlenebilir doğrusal olmayan çekirdek</b><br/>12 iş: P0 3, P1 7, P2 2<br/>Kapı: Taylor 2. mertebe, genel ağ yanıtları"]:::tas
  M3["<b>M3 Kompozit hat</b><br/>14 iş: P1 8, P2 6<br/>Kapı: açık delik ≤ %10, MMB ≤ %5"]:::tas
  M4["<b>M4 Kırılma ve ömür</b><br/>10 iş: P1 6, P2 4<br/>Kapı: dokuz problemin beşi, ömür ×2 bandı"]:::tas
  M5["<b>M5 Uzay aracı dinamiği, bağlantılar ve kararlılık</b><br/>11 iş: P1 8, P2 3<br/>Kapı: mortar yama testi, demonstratör B"]:::tas
  M6["<b>M6 Ölçekler arası: kafes, RVE, kristal</b><br/>15 iş: P1 9, P2 6<br/>Kapı: doğrudan kafesle fark eğrisi, ROM ≤ %2"]:::tas
  M7["<b>M7 Araştırma ufku</b><br/>12 iş: P2 6, P3 6<br/>Kapı: her soru için kayıtlı sonuç"]:::tas
  M0 --> M1
  M0 --> M2
  M1 --> M3
  M0 --> M6
  M2 --> M4
  M3 --> M4
  M2 --> M5
  M2 --> M6
  M3 --> M7
  M4 --> M7
  M5 --> M7
  M6 --> M7
```

M2 ile M3 aynı anda yürüyebilir. M6'nın kafes kısmı (WP07-T1, T3) M0 biter bitmez başlayabilir.

## Her iş için aynı kapı

1. Ön kayıt: soru, ölçüt, beklenen sonuç, negatif kontrol. Dosya `docs/foundations/prereg/` altında.
2. Kaynak: denklemin alındığı bölüm okunur ve numarası yazılır. Okunamıyorsa iş durur.
3. Kod, uygunluk takımı, bağımsız karşılaştırma.
4. Sonuç, ön kayıtla aynı dosyaya eklenir; başarısızlık da.
5. Katalog, YKN notu ve durum belgesi güncellenir.

Bir iş ancak beşi de tamamsa biter. "Kod var, doğrulaması eksik" bir ara durumdur ve öyle etiketlenir.

## M0 — Onarım ve ölçüm tabanı

**Amaç.** Mevcut doğrusal olmayan yolu dayanıklı ve hızlı yapmak; hiçbir sonucu değiştirmeden.

**Giriş koşulu:**

- `fix/rounding-across-cpus` dalı birleştirilmiş, CI üç platformda yeşil
- P04, P19 ve P20 prototipleri kullanıcının makinesinde bir kez tekrarlanmış

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | P0 | S | — |
| WP17-T5 | Genel ağda koordinat tabanlı iç içe bölme: simetrik teğette süper düğümlü Cholesky, değilse aynı sırayla LU | P0 | S | — |
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | P0 | S | — |
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | P0 | S | WP01-T2 |
| WP01-T3 | Küçük gerinim geçerlik bekçisi: dönme ve gerinim sınırı aşılınca uyarı | P0 | S | — |
| WP16-T5 | Tolerans kuralı: koşul sayısı ve ayrıklaştırma hatasından eşik | P0 | S | — |
| WP17-T1 | Performans tabanı ve gerileme izleme | P0 | S | WP11-T1 |
| WP02-T1 | Parametre geçerliliği: eliptiklik alanı ve geçersiz parametrelerin reddi | P0 | S | WP01-T2 |

**Çıkış kanıtı:**

- P20'deki iki koşu üretim kodunda en az 10 kat hızlı, yer değiştirme farkı ≤ 1e-12
- 32×8×8 J2 çubuğu iki adımda yakınsıyor
- 28 modelin tamamı ortak uygunluk takımında
- bütün mevcut testler ve 152 kesin beklenen başarısızlık aynı durumda; değişen bit düzeyi kayıtlar tek listede gerekçeli

**Durma kuralı.** İki değişiklikten biri kayıtlı bir tasarımın topolojisini değiştirirse durulur; önce WP15-T6 ile bunun saçılım içinde kaldığı gösterilir.

## M1 — Kanıt altyapısı ve ilk deney karşılaştırması

**Amaç.** Bundan sonra eklenen her modelin bağımsız kod, ölçüm ve izlenebilir zincirle doğmasını sağlamak.

**Giriş koşulu:**

- M0 çıkışı

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | P0 | M | — |
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | P0 | S | WP14-T1 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | P0 | S | WP14-T1 |
| WP16-T1 | YKN bağı: kaynak, denklem, kod, test ve ölçüm zinciri | P0 | M | — |
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | P0 | M | — |
| WP16-T3 | Eksik mekanik benchmarklar | P0 | M | WP09-T1 |
| WP16-T4 | Deneyle doğrulama ölçütü: fark, belirsizlik ve kapsam | P0 | S | WP14-T2, WP14-T3 |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | P0 | S | — |
| WP15-T6 | Tekrarlanabilirlik protokolü: işlemci yolları ve küçük bozucularla saçılım | P0 | S | — |
| WP03-T5 | Açık delik doğrulama dizisi (IM7/8552, beş çap) | P0 | S | WP14-T2 |
| WP02-T5 | Termodinamik künye: model kendi potansiyelini, içsel değişkenlerini ve GSM durumunu bildirir | P2 | S | WP01-T2 |

**Çıkış kanıtı:**

- en az iki ölçülmüş veri seti depoda; biri doğrulama rolünde ve ön kayıtlı
- en az üç yasa NEML ile, en az iki alan problemi ikinci bir FE koduyla karşılaştırılmış
- 10 ana iddia için eksiksiz YKN zinciri; eksik olanlar kendiliğinden NOT VERIFIED
- her yayımlanan tasarım karşılaştırması saçılımla

**Durma kuralı.** Ön kayıtlı açık delik sınaması P13'ten belirgin kötü çıkarsa (iki çapta > %20) kompozit hat (M3) başlamadan nedeni bulunur.

## M2 — Türevlenebilir doğrusal olmayan çekirdek

**Amaç.** Fizik ile tasarım arasındaki en büyük boşluğu kapatmak: geçmişe bağlı problemin genel ağda türevi.

**Giriş koşulu:**

- M0 çıkışı
- WP15-T4 olay etiketleri çalışıyor

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP01-T1 | Logaritmik gerinim köprüsü: küçük gerinim modelleri sonlu gerinimde | P0 | S | WP01-T2 |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | P0 | M | WP01-T2 |
| WP11-T3 | Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem) | P0 | M | WP09-T1 |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | P1 | L | WP15-T2, WP09-T1, WP11-T1 |
| WP15-T3 | Checkpoint (revolve) bütün geçmiş adjointlerinde | P2 | S | WP15-T1 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | P1 | L | WP11-T1 |
| WP17-T2 | Genel ağda çok ızgara önkoşulu ve matrissiz çarpım | P1 | M | WP11-T2, WP17-T1 |
| WP15-T5 | Optimize edicilerin ortak ölçütlerle karşılaştırılması | P1 | M | WP15-T6 |
| WP14-T4 | Tanımlanabilirlik: profil olabilirliği ve deney seçimi | P1 | S | WP14-T2, WP14-T3, WP15-T2 |
| WP02-T3 | Birleşik viskoplastik Chaboche: hız, statik toparlanma, sıcaklık | P1 | M | WP01-T2, WP16-T2 |
| WP11-T4 | Hedef odaklı hata kestirimi: yanıtın ve tasarım türevinin hatası | P1 | M | WP11-T2 |
| WP02-T2 | Johnson–Cook yasasının sözleşmeye bağlanması | P2 | S | WP01-T1, WP01-T2 |

**Çıkış kanıtı:**

- mevcut üç adjoint yeni genel adjointle ≤ 1e-8
- Chaboche ve ilişkisiz Drucker–Prager'da Taylor artığı 2. mertebe
- genel ağda gerilme, burkulma ve modal yanıt; ızgara yolunun süresi ±%2
- F-bar ile kalın halka limit yükü ≤ %1

**Durma kuralı.** Genel adjoint belleği checkpoint ile bile 10⁵ serbestlikte 8 GB'ı aşarsa kapsam 2-B ve küçük 3-B ile sınırlanır ve yazılır.

## M3 — Kompozit hat

**Amaç.** Katmanlı kabuktan ölçümle karşılaştırılmış ilerlemeli kırılmaya.

**Giriş koşulu:**

- M1 çıkışı
- WP09-T1 üretimde

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | P1 | L | — |
| WP03-T2 | Katman gerilmesi, ilk katman kırılması ve arayüz kayması Study yanıtı olarak | P1 | M | WP03-T1 |
| WP03-T4 | Değişken mod oranlı kohezif yasa | P1 | S | — |
| WP03-T10 | VCCT ve J ile kohezif sonuçların çapraz denetimi | P1 | S | — |
| WP03-T3 | İlerlemeli katman hasarı: başlangıç, enerji ile evrim, çatlak bandı | P1 | L | WP03-T1, WP09-T1, WP01-T2 |
| WP03-T6 | İstif tasarımı: laminasyon parametreleri, katman yüzdeleri, simetri ve denge | P2 | M | WP03-T1 |
| WP03-T8 | Sandviç: çekirdek kesmesi, yüzey buruşması ve hücre içi burkulma | P1 | M | WP03-T1 |
| WP03-T7 | Lif yolu sürekliliği ve eğrilik kısıtı | P2 | M | WP03-T2 |
| WP09-T4 | Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı | P1 | M | WP03-T1 |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | P1 | M | — |
| WP01-T5 | Eğrisel taban: yalnız kabuk için kovaryant ve kontravaryant bileşenler | P2 | S | WP03-T1 |
| WP03-T9 | Puck, LaRC05 ve 3-B Hashin | P2 | M | WP03-T2 |
| WP18-T1 | Demonstratör A: kompozit uydu paneli | P2 | L | WP03-T3, WP03-T4, WP03-T6, WP03-T8, WP09-T4, WP12-T1 |
| WP18-T5 | Demonstratör E: kompozit basınçlı kap | P2 | L | WP03-T3, WP03-T7, WP09-T4 |

**Çıkış kanıtı:**

- Navier, Pagano ve sandviç kapalı biçimleri
- MMB yayılma yükü LEFM'den ≤ %5
- açık delik: katman hasarı modeli beş çapta ≤ %10, ön kayıtlı
- ters boyut etkisi (kalın katman) işareti doğru ya da model sınırı yazılı
- demonstratör A'nın üç basamağı

**Durma kuralı.** Çatlak bandı üç ağda dissipasyonu %1 içinde tutamazsa ilerlemeli hasar tasarımda kullanılmaz; yalnız son denetim olur.

## M4 — Kırılma ve ömür

**Amaç.** Çatlağın büyüyüp büyümeyeceğini ve parçanın ne kadar yaşayacağını söylemek.

**Giriş koşulu:**

- M2'nin WP11-T3'ü
- M3'ün WP03-T10'u

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP04-T1 | Faz alanı: kapalı biçimli yarılma ve yapısal benchmark dizisi | P1 | S | WP11-T1 |
| WP08-T1 | Çok eksenli yorulma: kritik düzlem ve gerilme değişmezi ölçütleri | P1 | M | — |
| WP08-T4 | Çatlak büyümesi: eşik, kritik tokluk ve gecikme; K katsayısı FE'den | P1 | S | WP03-T10 |
| WP04-T6 | Karışık modda çatlak yönü ve adım adım büyüme | P1 | M | WP03-T10 |
| WP04-T4 | Elastik-plastik J, direnç eğrisi ve üç eksenlilik ölçümü | P1 | M | WP01-T2, WP11-T3 |
| WP04-T3 | Faz alanı çözücüsü: hızlandırılmış ardışık ve monolitik adımlar | P2 | M | WP04-T1 |
| WP04-T2 | Bağımsız dayanım yüzeyli faz alanı | P2 | M | WP04-T1, WP04-T3 |
| WP04-T5 | Yumuşamanın düzenlileştirilmesi: GTN ve sünek hasar için mikromorfik alan | P2 | L | WP09-T1, WP11-T3 |
| WP08-T5 | Yorulma kısıtlı topoloji optimizasyonu (yüksek çevrim) | P1 | M | WP08-T1, WP15-T4 |
| WP08-T3 | Sürünme hasarı ve kopma ömrü, uzun dönem belirsizliği | P2 | M | WP14-T1, WP02-T5 |

**Çıkış kanıtı:**

- dokuz sınama probleminin beşi (1, 2, 4, 5, 8) koşulmuş; AT1'in 2'de kalması dahil
- çok eksenli ömür yayımlanmış bir veri setinde ×2 bandında
- K(a) el kitabıyla ≤ %1
- yorulma kısıtlı tasarım bağımsız ağda denetlenmiş

**Durma kuralı.** Çok eksenli ömür için açık veri seti bulunamazsa ölçüt NOT VERIFIED etiketiyle kalır ve tasarım kısıtı olarak açılmaz.

## M5 — Uzay aracı dinamiği, bağlantılar ve kararlılık

**Amaç.** Metal braketin gerçek denetim zinciri: titreşim, şok, cıvata, limit yük.

**Giriş koşulu:**

- M2 çıkışı
- WP12-T1 üretimde

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP12-T2 | Craig–Bampton indirgemesi ve kesme hatası | P1 | M | WP12-T1 |
| WP12-T3 | Çok eksenli rastgele titreşim: çapraz tayf matrisi | P1 | S | WP12-T1 |
| WP08-T2 | Çok eksenli rastgele yorulma: gerilme çapraz tayfından ömür | P1 | S | WP12-T3, WP08-T1 |
| WP12-T4 | Genelleştirilmiş-α ile doğrusal olmayan zaman çözümü | P1 | M | WP09-T1 |
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | P1 | L | WP11-T2 |
| WP10-T3 | Ön yüklü cıvatanın FE modeli ve 5020B formülleriyle karşılaştırma | P1 | M | WP10-T1 |
| WP10-T2 | Üç boyutta Coulomb sürtünmesi | P2 | M | WP10-T1 |
| WP09-T2 | Doğrusal olmayan kararlılık Study yanıtı: limit yük ve son yük | P1 | M | WP15-T4 |
| WP09-T3 | Başlangıç burkulma sonrası katsayıları ve kusura dayanıklı tasarım | P1 | L | WP09-T2 |
| WP10-T4 | Temas içeren tasarımda türev: etkin küme adjointi ve üçüncü ortam | P2 | L | WP10-T1, WP15-T4 |
| WP18-T2 | Demonstratör B: metal braket | P2 | L | WP10-T3, WP08-T2, WP08-T5, WP12-T3, WP11-T2 |

**Çıkış kanıtı:**

- üç eksenli rastgele yorulma benzetimle ≤ %10
- eşleşmeyen ağda yama testi ≤ 1e-10 ve Hertz ≤ %2
- FE cıvatası ile standart formül farkı raporlanmış
- limit yük türevi ≤ 1e-6
- demonstratör B

**Durma kuralı.** Mortar temas etkin küme döngüsünde takılırsa sürtünme (WP10-T2) açılmaz.

## M6 — Ölçekler arası: kafes, RVE, kristal

**Amaç.** Mikro yapının bilgisini yapı hesabına, hatası bilinen biçimde taşımak.

**Giriş koşulu:**

- M0 çıkışı (kafes rijitliği için)
- M2 çıkışı (FE² ve kristal için)

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP07-T1 | Kafeslerin yönlü rijitliği: kübik C(ρ) doğrudan tensör elastisitesine | P1 | S | — |
| WP06-T4 | Isıl-elastik homojenleştirme: etkin genleşme ve iletkenlik aynı kayıtta | P1 | S | — |
| WP07-T3 | Doğrudan çözülen kafes ile homojenleştirilmiş çözümün karşılaştırma düzeneği | P1 | S | WP07-T1 |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | P1 | M | WP09-T1, WP11-T1 |
| WP06-T3 | RVE protokolü: üç sınır koşulu, boyut ve örnek yakınsaması | P1 | S | WP06-T1 |
| WP07-T2 | Kafes dayanım zarfı: akma ve Bloch–Floquet burkulması | P1 | L | WP07-T1, WP06-T3 |
| WP07-T4 | Üretim kusuru: kalınlık sapması, dalgalılık, eksik hücre | P2 | S | WP07-T3, WP14-T3 |
| WP06-T2 | İndirgenmiş homojenleştirme: POD ve ampirik kübatür | P1 | M | WP06-T1 |
| WP17-T3 | Mikro çözümlerin paralel yürütülmesi | P2 | S | WP06-T1 |
| WP05-T2 | Yönelim altyapısı: HCP kayma sistemleri, dörtlü (quaternion) alanı, simetri | P2 | S | — |
| WP05-T1 | Tek kristal modeli: hıza bağlı kayma, sonlu deformasyon, gizil pekleşme | P1 | L | WP01-T2, WP16-T2 |
| WP05-T3 | Doğrusal olmayan FFT çok kristal çözücüsü | P2 | L | WP05-T1 |
| WP13-T1 | Eklemeli imalat artık gerilmesi: doğal gerinim yöntemi | P1 | M | WP14-T2, WP09-T1 |
| WP02-T4 | Barlat ailesi (Yld2004-18p) ve dokudan katsayı | P2 | M | WP01-T2 |
| WP18-T3 | Demonstratör C: eklemeli imalat kafesi | P2 | L | WP07-T2, WP07-T3, WP07-T4 |

**Çıkış kanıtı:**

- kafes tasarımı yönlü rijitlikle; izotropik yasanın hatası raporda
- 2, 4, 8 hücrelik doğrudan çözümle fark eğrisi
- FE² referansı ve en az 50 kat hızlı, hata göstergeli indirgenmiş model
- tek kristal yasası NEML ile ≤ 1e-6
- demonstratör C

**Durma kuralı.** İndirgenmiş modelin eğitim dışı hatası %2'yi aşarsa tasarımda kullanılmaz; FE² yalnız referans kalır.

## M7 — Araştırma ufku

**Amaç.** Yalnız önceki basamakların kanıtı varsa açılan sorular.

**Giriş koşulu:**

- ilgili sorunun yazılı ön kaydı
- 15 numaralı belgedeki özgünlük taramasının yenilenmesi

**İşler:**

| İş | İçerik | Grup | Boyut | Önce |
|---|---|:---:|:---:|---|
| WP01-T4 | Isıl ayrıştırma F = Fe Fp Fθ ve sıcaklığa bağlı sonlu plastisite | P2 | M | WP01-T1, WP02-T2 |
| WP13-T2 | pycalphad ile özellik aktarımı | P2 | S | WP14-T1 |
| WP13-T3 | Şekil hafızalı alaşım modeli | P2 | M | WP01-T1, WP02-T5 |
| WP14-T5 | Alan ölçümüyle (DIC) tanımlama | P2 | L | WP14-T4, WP15-T1 |
| WP18-T4 | Demonstratör D: yüksek sıcaklık parçası | P2 | L | WP02-T3, WP08-T3, WP13-T1, WP15-T1 |
| WP08-T6 | Sürünme-yorulma ömrü kısıtlı tasarım | P3 | L | WP08-T3, WP02-T3, WP15-T1 |
| WP04-T7 | Kırılma bilinçli topoloji optimizasyonu | P3 | L | WP04-T2, WP15-T1, WP15-T4 |
| WP05-T4 | Doku ve kristal parametreleriyle tasarım | P3 | L | WP05-T3, WP15-T1 |
| WP06-T5 | Eşzamanlı makro ve mikro tasarım | P3 | L | WP06-T4, WP07-T2 |
| WP07-T5 | Ezilme, yoğunlaşma ve enerji sönümleme | P3 | XL | WP10-T1, WP12-T5, WP04-T5 |
| WP12-T5 | Açık zaman adımlı çözücü | P2 | L | WP12-T4 |
| WP17-T4 | Dağıtık bellek (MPI) | P3 | XL | WP17-T2 |

**Çıkış kanıtı:**

- her soru için olumlu ya da olumsuz sonuç, ikisi de kayıtlı

**Durma kuralı.** Aynı sonucu veren bir yayın çıkarsa soru kapatılır; kod yazılmaz.

## İlk on commit için öneri

| Sıra | İçerik | Beklenen fark |
|---:|---|---|
| 1 | `btcb` çekirdeği ve yedi çağrı yeri | ≤ 1,3e-15 göreli; H8'de 82 kat |
| 2 | `mesh_dissection_blocks` + `Factorization(order=, blocks=)` | aynı çözüm; 12 kat |
| 3 | `HistoryProblem` simetrik teğette yeni yolu kullanır, LU'ya düşüşü kaydeder | P20'nin tekrarı |
| 4 | Öngörücü (seçenek, kapalı) ve P04 testi | 32×8×8 yakınsar |
| 5 | Ortak `solvers/newton.py` çizgi araması | GTN'de 20–100 kat büyük adım |
| 6 | Öngörücü varsayılan; değişen kayıtların listesi | yalnız yuvarlama |
| 7 | Uygunluk takımı testi (28 model, üç negatif kontrol) | yeni test |
| 8 | Parametre geçerliliği: Ogden, Arruda–Boyce | iki yeni ret |
| 9 | Küçük gerinim bekçisi | uyarı |
| 10 | `bench` komutu ve ilk kayıt | on satırlık tablo |
