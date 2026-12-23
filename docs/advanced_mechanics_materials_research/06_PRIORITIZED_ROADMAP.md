# 06 — Önceliklendirilmiş yol haritası

93 iş on iki ölçütle puanlandı. Gruplar elle değil kuralla atandı; kuralın sonucu ve hassasiyeti aşağıda.

## 1. Ölçütler

Bütün ölçütlerde 5 **iyidir**: "uygulama kolaylığı 5" kolay, "düşük hesap maliyeti 5" ucuz demektir.

| Kısaltma | Ölçüt | Ağırlık | 5 ne demek |
|---|---|---:|---|
| K1 | bilimsel değer | 1.5 | yanıtı bilinmeyen bir soruyu açar |
| K2 | mühendislik faydası | 1.5 | bir parçanın kararını değiştirir |
| K3 | mimari uyum | 1.0 | sözleşme ya da protokol hazır |
| K4 | matematiksel yenilik | 0.5 | yeni bir yöntem gerekir |
| K5 | literatür olgunluğu | 0.75 | yerleşik, ders kitabı |
| K6 | bağımsız benchmark | 1.25 | kapalı biçim ya da çalışan bağımsız kod var |
| K7 | gerçek veri | 1.0 | açık lisanslı ölçüm elde |
| K8 | uygulama kolaylığı | 0.75 | 100 satırın altında |
| K9 | düşük hesap maliyeti | 0.5 | saniyeler |
| K10 | düşük kararlılık riski | 0.75 | koşulsuz kararlı |
| K11 | optimizasyona bağlama kolaylığı | 0.75 | yanıt olarak doğrudan bağlanır |
| K12 | temel olma niteliği | 1.75 | en az üç paket buna bağlı |

Puanlar 1–5 arasındadır ve değerlendirmedir, ölçüm değil. Bu yüzden her sıranın yanında, ağırlıklar ±%50 rastgele değiştirildiğinde (2 000 çekiliş) sıranın %5–95 aralığı verildi. Aralığı geniş olan işin yeri tartışmaya açıktır.

## 2. Gruplar

| Grup | Anlamı | Kural | İş sayısı |
|---|---|---|---:|
| P0 | temel | temel niteliği ≥ 4, bağımsız benchmark ≥ 4, uygulama kolaylığı ≥ 3, boyut S ya da M, bağımlılık derinliği ≤ 3 | 21 |
| P1 | yüksek etki | bilim + mühendislik ortalaması ≥ 3,5, mühendislik ≥ 4 ve benchmark ≥ 4; ya da bilim ≥ 4, benchmark ≥ 4 ve temel niteliği ≥ 3 | 38 |
| P2 | ileri | geri kalanı ve bütün demonstratörler | 28 |
| P3 | keşif | literatür olgunluğu ≤ 2 ya da (temel niteliği 1 ve uygulama kolaylığı ≤ 2) | 6 |

Ek kural: bir iş, bağlı olduğu işten daha yüksek bir gruba konmaz. Üç iş bu yüzden indi: WP04-T2, WP08-T3, WP17-T2.

## 3. P0 — temel (21 iş)

| İş | İçerik | K1 | K2 | K3 | K4 | K5 | K6 | K7 | K8 | K9 | K10 | K11 | K12 | Puan | Sıra | Taş |
|---|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|---:|:---:|:---:|
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | 4 | 5 | 5 | 1 | 4 | 5 | 5 | 5 | 5 | 5 | 3 | 5 | **4.52** | 1 (1–2) | M1 |
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | 4 | 4 | 5 | 2 | 5 | 5 | 3 | 5 | 5 | 5 | 5 | 5 | **4.46** | 2 (1–3) | M0 |
| WP03-T5 | Açık delik doğrulama dizisi (IM7/8552, beş çap) | 4 | 5 | 5 | 2 | 4 | 5 | 5 | 4 | 5 | 4 | 4 | 4 | **4.35** | 3 (2–8) | M1 |
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | 3 | 5 | 5 | 1 | 5 | 5 | 2 | 5 | 5 | 5 | 4 | 5 | **4.27** | 5 (3–11) | M0 |
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | 3 | 5 | 5 | 1 | 5 | 4 | 4 | 4 | 5 | 5 | 4 | 5 | **4.27** | 6 (4–11) | M1 |
| WP16-T4 | Deneyle doğrulama ölçütü: fark, belirsizlik ve kapsam | 4 | 5 | 5 | 1 | 5 | 4 | 5 | 4 | 5 | 5 | 3 | 4 | **4.27** | 7 (4–14) | M1 |
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | 4 | 4 | 5 | 1 | 5 | 5 | 3 | 4 | 4 | 5 | 4 | 5 | **4.25** | 8 (4–10) | M1 |
| WP01-T1 | Logaritmik gerinim köprüsü: küçük gerinim modelleri sonlu gerinimde | 4 | 4 | 5 | 2 | 4 | 5 | 3 | 5 | 4 | 4 | 4 | 5 | **4.23** | 9 (5–12) | M2 |
| WP02-T1 | Parametre geçerliliği: eliptiklik alanı ve geçersiz parametrelerin reddi | 3 | 4 | 5 | 2 | 5 | 5 | 3 | 5 | 5 | 5 | 5 | 4 | **4.19** | 10 (6–14) | M0 |
| WP16-T3 | Eksik mekanik benchmarklar | 4 | 4 | 5 | 1 | 5 | 5 | 3 | 4 | 4 | 5 | 3 | 5 | **4.19** | 11 (8–15) | M1 |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | 4 | 4 | 5 | 3 | 4 | 5 | 2 | 3 | 5 | 4 | 5 | 5 | **4.17** | 12 (7–16) | M2 |
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | 2 | 5 | 5 | 1 | 5 | 5 | 1 | 5 | 5 | 5 | 5 | 5 | **4.12** | 13 (7–20) | M0 |
| WP16-T5 | Tolerans kuralı: koşul sayısı ve ayrıklaştırma hatasından eşik | 4 | 3 | 5 | 2 | 5 | 5 | 1 | 5 | 5 | 5 | 4 | 5 | **4.10** | 14 (9–21) | M0 |
| WP17-T5 | Genel ağda koordinat tabanlı iç içe bölme: simetrik teğette süper düğümlü Cholesky, değilse aynı sırayla LU | 2 | 5 | 5 | 1 | 5 | 5 | 1 | 5 | 5 | 4 | 5 | 5 | **4.06** | 16 (11–26) | M0 |
| WP01-T3 | Küçük gerinim geçerlik bekçisi: dönme ve gerinim sınırı aşılınca uyarı | 2 | 4 | 5 | 1 | 5 | 5 | 3 | 5 | 5 | 5 | 5 | 4 | **4.02** | 17 (14–25) | M0 |
| WP16-T1 | YKN bağı: kaynak, denklem, kod, test ve ölçüm zinciri | 4 | 4 | 4 | 2 | 3 | 4 | 3 | 4 | 5 | 5 | 4 | 5 | **4.02** | 19 (14–26) | M1 |
| WP15-T6 | Tekrarlanabilirlik protokolü: işlemci yolları ve küçük bozucularla saçılım | 5 | 4 | 5 | 3 | 3 | 4 | 1 | 4 | 3 | 5 | 5 | 4 | **3.94** | 23 (16–36) | M1 |
| WP11-T3 | Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem) | 4 | 4 | 4 | 1 | 5 | 5 | 2 | 3 | 4 | 4 | 3 | 5 | **3.90** | 27 (19–38) | M2 |
| WP17-T1 | Performans tabanı ve gerileme izleme | 2 | 4 | 5 | 1 | 5 | 5 | 1 | 5 | 5 | 5 | 3 | 5 | **3.88** | 28 (19–44) | M0 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | 4 | 4 | 4 | 2 | 4 | 4 | 3 | 4 | 4 | 4 | 4 | 4 | **3.83** | 33 (26–39) | M1 |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | 4 | 4 | 5 | 3 | 3 | 4 | 1 | 4 | 5 | 4 | 5 | 4 | **3.83** | 34 (23–42) | M1 |

**Neden bunlar?** Üçte biri mevcut kodun onarımı, üçte biri kanıt altyapısı, geri kalanı bütün modellerin geçeceği kapılar. Hiçbiri yeni bir fizik göstermez; hepsi sonrakilerin güvenilirliğini belirler.

## 4. P1 — yüksek etki (38 iş)

| İş | İçerik | K1 | K2 | K3 | K4 | K5 | K6 | K7 | K8 | K9 | K10 | K11 | K12 | Puan | Sıra | Taş |
|---|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|---:|:---:|:---:|
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | 4 | 5 | 5 | 1 | 5 | 5 | 3 | 3 | 4 | 4 | 5 | 5 | **4.31** | 4 (3–8) | M3 |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | 3 | 5 | 5 | 1 | 5 | 5 | 4 | 4 | 5 | 5 | 4 | 3 | **4.08** | 15 (9–21) | M3 |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | 5 | 5 | 4 | 3 | 4 | 4 | 2 | 2 | 3 | 3 | 5 | 5 | **4.02** | 18 (12–30) | M2 |
| WP08-T1 | Çok eksenli yorulma: kritik düzlem ve gerilme değişmezi ölçütleri | 4 | 5 | 5 | 1 | 5 | 4 | 4 | 4 | 5 | 4 | 3 | 3 | **3.98** | 20 (14–28) | M4 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | 3 | 5 | 4 | 1 | 5 | 5 | 2 | 2 | 4 | 4 | 5 | 5 | **3.96** | 21 (17–34) | M2 |
| WP03-T10 | VCCT ve J ile kohezif sonuçların çapraz denetimi | 3 | 4 | 5 | 1 | 5 | 5 | 3 | 5 | 5 | 5 | 4 | 3 | **3.94** | 22 (18–29) | M3 |
| WP08-T4 | Çatlak büyümesi: eşik, kritik tokluk ve gecikme; K katsayısı FE'den | 3 | 5 | 5 | 1 | 5 | 4 | 4 | 4 | 5 | 5 | 3 | 3 | **3.92** | 24 (17–33) | M4 |
| WP06-T4 | Isıl-elastik homojenleştirme: etkin genleşme ve iletkenlik aynı kayıtta | 3 | 4 | 5 | 1 | 5 | 5 | 3 | 5 | 4 | 5 | 4 | 3 | **3.90** | 25 (20–34) | M6 |
| WP07-T1 | Kafeslerin yönlü rijitliği: kübik C(ρ) doğrudan tensör elastisitesine | 3 | 4 | 5 | 1 | 5 | 5 | 3 | 4 | 4 | 5 | 5 | 3 | **3.90** | 26 (20–33) | M6 |
| WP17-T2 | Genel ağda çok ızgara önkoşulu ve matrissiz çarpım | 3 | 5 | 4 | 2 | 5 | 5 | 1 | 3 | 5 | 4 | 5 | 4 | **3.88** | 29 (21–38) | M2 |
| WP07-T3 | Doğrudan çözülen kafes ile homojenleştirilmiş çözümün karşılaştırma düzeneği | 4 | 4 | 5 | 2 | 5 | 5 | 3 | 4 | 2 | 5 | 3 | 3 | **3.85** | 30 (22–37) | M6 |
| WP03-T2 | Katman gerilmesi, ilk katman kırılması ve arayüz kayması Study yanıtı olarak | 3 | 5 | 5 | 2 | 5 | 4 | 3 | 4 | 4 | 4 | 4 | 3 | **3.83** | 31 (25–38) | M3 |
| WP08-T5 | Yorulma kısıtlı topoloji optimizasyonu (yüksek çevrim) | 4 | 5 | 5 | 2 | 4 | 4 | 3 | 4 | 4 | 3 | 4 | 3 | **3.83** | 32 (23–38) | M4 |
| WP12-T3 | Çok eksenli rastgele titreşim: çapraz tayf matrisi | 3 | 4 | 5 | 1 | 5 | 5 | 3 | 4 | 5 | 5 | 3 | 3 | **3.81** | 35 (27–40) | M5 |
| WP03-T3 | İlerlemeli katman hasarı: başlangıç, enerji ile evrim, çatlak bandı | 5 | 5 | 4 | 3 | 4 | 4 | 4 | 2 | 3 | 2 | 2 | 4 | **3.79** | 36 (21–47) | M3 |
| WP03-T4 | Değişken mod oranlı kohezif yasa | 4 | 4 | 5 | 2 | 5 | 4 | 4 | 4 | 4 | 3 | 3 | 3 | **3.79** | 37 (27–42) | M3 |
| WP04-T1 | Faz alanı: kapalı biçimli yarılma ve yapısal benchmark dizisi | 4 | 3 | 5 | 2 | 5 | 5 | 3 | 5 | 3 | 4 | 3 | 3 | **3.77** | 38 (27–45) | M4 |
| WP12-T2 | Craig–Bampton indirgemesi ve kesme hatası | 3 | 5 | 4 | 1 | 5 | 5 | 2 | 4 | 5 | 5 | 3 | 3 | **3.77** | 39 (30–44) | M5 |
| WP03-T8 | Sandviç: çekirdek kesmesi, yüzey buruşması ve hücre içi burkulma | 3 | 5 | 4 | 1 | 5 | 4 | 3 | 4 | 5 | 4 | 4 | 3 | **3.75** | 40 (32–45) | M3 |
| WP09-T4 | Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı | 3 | 5 | 4 | 1 | 5 | 5 | 3 | 3 | 4 | 4 | 4 | 3 | **3.75** | 41 (33–45) | M3 |
| WP07-T2 | Kafes dayanım zarfı: akma ve Bloch–Floquet burkulması | 4 | 5 | 4 | 3 | 4 | 4 | 3 | 2 | 3 | 3 | 3 | 4 | **3.71** | 42 (34–50) | M6 |
| WP08-T2 | Çok eksenli rastgele yorulma: gerilme çapraz tayfından ömür | 3 | 5 | 5 | 1 | 4 | 4 | 3 | 4 | 5 | 4 | 3 | 3 | **3.71** | 43 (37–47) | M5 |
| WP02-T3 | Birleşik viskoplastik Chaboche: hız, statik toparlanma, sıcaklık | 4 | 4 | 5 | 2 | 4 | 5 | 3 | 3 | 4 | 3 | 3 | 3 | **3.69** | 44 (39–47) | M2 |
| WP15-T5 | Optimize edicilerin ortak ölçütlerle karşılaştırılması | 4 | 4 | 5 | 2 | 4 | 5 | 1 | 3 | 2 | 5 | 5 | 3 | **3.69** | 45 (35–50) | M2 |
| WP10-T3 | Ön yüklü cıvatanın FE modeli ve 5020B formülleriyle karşılaştırma | 3 | 5 | 5 | 1 | 4 | 4 | 3 | 4 | 4 | 4 | 3 | 3 | **3.67** | 46 (41–50) | M5 |
| WP14-T4 | Tanımlanabilirlik: profil olabilirliği ve deney seçimi | 4 | 3 | 5 | 2 | 5 | 4 | 3 | 4 | 4 | 4 | 3 | 3 | **3.65** | 47 (40–49) | M2 |
| WP09-T2 | Doğrusal olmayan kararlılık Study yanıtı: limit yük ve son yük | 4 | 5 | 4 | 3 | 4 | 4 | 2 | 3 | 3 | 3 | 3 | 3 | **3.54** | 51 (47–57) | M5 |
| WP04-T4 | Elastik-plastik J, direnç eğrisi ve üç eksenlilik ölçümü | 4 | 4 | 4 | 1 | 5 | 4 | 3 | 3 | 4 | 4 | 2 | 3 | **3.52** | 52 (49–57) | M4 |
| WP05-T1 | Tek kristal modeli: hıza bağlı kayma, sonlu deformasyon, gizil pekleşme | 4 | 3 | 5 | 2 | 5 | 5 | 3 | 3 | 3 | 2 | 3 | 3 | **3.52** | 53 (47–57) | M6 |
| WP11-T4 | Hedef odaklı hata kestirimi: yanıtın ve tasarım türevinin hatası | 5 | 3 | 4 | 3 | 5 | 4 | 1 | 3 | 4 | 4 | 3 | 3 | **3.50** | 55 (47–61) | M2 |
| WP06-T3 | RVE protokolü: üç sınır koşulu, boyut ve örnek yakınsaması | 4 | 3 | 5 | 2 | 5 | 4 | 2 | 4 | 3 | 4 | 2 | 3 | **3.46** | 57 (52–60) | M6 |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | 4 | 3 | 5 | 2 | 5 | 5 | 2 | 4 | 1 | 3 | 2 | 3 | **3.42** | 59 (53–65) | M6 |
| WP12-T4 | Genelleştirilmiş-α ile doğrusal olmayan zaman çözümü | 3 | 4 | 4 | 1 | 5 | 5 | 2 | 3 | 3 | 3 | 3 | 3 | **3.38** | 61 (57–65) | M5 |
| WP06-T2 | İndirgenmiş homojenleştirme: POD ve ampirik kübatür | 4 | 3 | 4 | 3 | 4 | 4 | 2 | 3 | 4 | 3 | 3 | 3 | **3.33** | 62 (59–68) | M6 |
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | 3 | 4 | 4 | 2 | 5 | 5 | 3 | 2 | 3 | 2 | 2 | 3 | **3.31** | 63 (59–69) | M5 |
| WP13-T1 | Eklemeli imalat artık gerilmesi: doğal gerinim yöntemi | 3 | 4 | 4 | 2 | 4 | 4 | 5 | 3 | 3 | 3 | 2 | 2 | **3.29** | 66 (58–69) | M6 |
| WP04-T6 | Karışık modda çatlak yönü ve adım adım büyüme | 3 | 4 | 3 | 1 | 5 | 4 | 4 | 3 | 4 | 4 | 2 | 2 | **3.25** | 67 (62–71) | M4 |
| WP09-T3 | Başlangıç burkulma sonrası katsayıları ve kusura dayanıklı tasarım | 5 | 4 | 4 | 4 | 3 | 4 | 2 | 2 | 3 | 2 | 2 | 2 | **3.19** | 68 (64–75) | M5 |

## 5. P2 ve P3 (28 + 6 iş)

| İş | İçerik | K1 | K2 | K3 | K4 | K5 | K6 | K7 | K8 | K9 | K10 | K11 | K12 | Puan | Sıra | Taş |
|---|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|---:|:---:|:---:|
| WP02-T2 | Johnson–Cook yasasının sözleşmeye bağlanması | 3 | 4 | 5 | 1 | 5 | 3 | 4 | 4 | 5 | 3 | 3 | 3 | **3.56** | 48 (45–57) | M2 |
| WP05-T2 | Yönelim altyapısı: HCP kayma sistemleri, dörtlü (quaternion) alanı, simetri | 2 | 3 | 5 | 1 | 5 | 5 | 3 | 4 | 5 | 5 | 3 | 3 | **3.56** | 49 (44–57) | M6 |
| WP02-T5 | Termodinamik künye: model kendi potansiyelini, içsel değişkenlerini ve GSM durumunu bildirir | 3 | 3 | 5 | 2 | 4 | 4 | 2 | 4 | 5 | 5 | 4 | 3 | **3.54** | 50 (47–56) | M1 |
| WP15-T3 | Checkpoint (revolve) bütün geçmiş adjointlerinde | 2 | 3 | 5 | 1 | 5 | 5 | 1 | 4 | 5 | 5 | 5 | 3 | **3.52** | 54 (45–61) | M2 |
| WP03-T6 | İstif tasarımı: laminasyon parametreleri, katman yüzdeleri, simetri ve denge | 3 | 5 | 4 | 2 | 4 | 3 | 2 | 3 | 5 | 4 | 4 | 3 | **3.48** | 56 (49–61) | M3 |
| WP04-T2 | Bağımsız dayanım yüzeyli faz alanı | 5 | 3 | 4 | 4 | 3 | 5 | 3 | 3 | 2 | 2 | 2 | 3 | **3.42** | 58 (50–66) | M4 |
| WP08-T3 | Sürünme hasarı ve kopma ömrü, uzun dönem belirsizliği | 3 | 4 | 5 | 1 | 4 | 4 | 3 | 4 | 5 | 3 | 3 | 2 | **3.38** | 60 (55–64) | M4 |
| WP17-T3 | Mikro çözümlerin paralel yürütülmesi | 2 | 3 | 5 | 1 | 5 | 5 | 1 | 5 | 5 | 5 | 3 | 2 | **3.31** | 64 (56–72) | M6 |
| WP03-T7 | Lif yolu sürekliliği ve eğrilik kısıtı | 3 | 4 | 5 | 3 | 4 | 3 | 2 | 3 | 4 | 4 | 4 | 2 | **3.29** | 65 (59–69) | M3 |
| WP18-T1 | Demonstratör A: kompozit uydu paneli | 4 | 5 | 4 | 2 | 4 | 3 | 3 | 2 | 3 | 3 | 4 | 1 | **3.19** | 69 (62–74) | M3 |
| WP18-T2 | Demonstratör B: metal braket | 4 | 5 | 4 | 2 | 4 | 3 | 3 | 2 | 3 | 3 | 4 | 1 | **3.19** | 70 (63–75) | M5 |
| WP04-T3 | Faz alanı çözücüsü: hızlandırılmış ardışık ve monolitik adımlar | 3 | 3 | 4 | 3 | 4 | 4 | 2 | 3 | 4 | 2 | 3 | 3 | **3.15** | 71 (66–75) | M4 |
| WP07-T4 | Üretim kusuru: kalınlık sapması, dalgalılık, eksik hücre | 3 | 4 | 4 | 2 | 3 | 3 | 3 | 4 | 3 | 4 | 3 | 2 | **3.15** | 72 (68–74) | M6 |
| WP04-T5 | Yumuşamanın düzenlileştirilmesi: GTN ve sünek hasar için mikromorfik alan | 4 | 4 | 3 | 3 | 4 | 3 | 3 | 2 | 3 | 2 | 2 | 3 | **3.12** | 73 (67–77) | M4 |
| WP01-T4 | Isıl ayrıştırma F = Fe Fp Fθ ve sıcaklığa bağlı sonlu plastisite | 3 | 3 | 4 | 2 | 4 | 3 | 2 | 3 | 4 | 3 | 3 | 3 | **3.06** | 74 (70–79) | M7 |
| WP18-T5 | Demonstratör E: kompozit basınçlı kap | 4 | 4 | 4 | 2 | 4 | 3 | 3 | 2 | 3 | 3 | 4 | 1 | **3.06** | 75 (71–79) | M3 |
| WP01-T5 | Eğrisel taban: yalnız kabuk için kovaryant ve kontravaryant bileşenler | 2 | 3 | 3 | 1 | 5 | 4 | 2 | 4 | 5 | 4 | 3 | 2 | **3.00** | 76 (72–82) | M3 |
| WP02-T4 | Barlat ailesi (Yld2004-18p) ve dokudan katsayı | 3 | 3 | 4 | 2 | 4 | 3 | 3 | 3 | 4 | 3 | 3 | 2 | **3.00** | 77 (75–79) | M6 |
| WP18-T3 | Demonstratör C: eklemeli imalat kafesi | 4 | 4 | 4 | 3 | 3 | 3 | 3 | 2 | 2 | 3 | 4 | 1 | **3.00** | 78 (73–82) | M6 |
| WP13-T2 | pycalphad ile özellik aktarımı | 2 | 2 | 4 | 1 | 5 | 4 | 4 | 4 | 5 | 5 | 2 | 1 | **2.98** | 79 (70–83) | M7 |
| WP05-T3 | Doğrusal olmayan FFT çok kristal çözücüsü | 4 | 2 | 4 | 2 | 4 | 4 | 3 | 2 | 3 | 3 | 2 | 2 | **2.94** | 80 (75–82) | M6 |
| WP14-T5 | Alan ölçümüyle (DIC) tanımlama | 4 | 3 | 3 | 3 | 4 | 3 | 3 | 2 | 2 | 3 | 3 | 2 | **2.94** | 81 (77–82) | M7 |
| WP03-T9 | Puck, LaRC05 ve 3-B Hashin | 3 | 3 | 4 | 1 | 4 | 2 | 3 | 3 | 5 | 3 | 3 | 2 | **2.90** | 82 (79–83) | M3 |
| WP10-T2 | Üç boyutta Coulomb sürtünmesi | 3 | 3 | 4 | 1 | 4 | 4 | 2 | 3 | 3 | 2 | 2 | 2 | **2.81** | 83 (81–86) | M5 |
| WP10-T4 | Temas içeren tasarımda türev: etkin küme adjointi ve üçüncü ortam | 4 | 3 | 3 | 4 | 3 | 3 | 1 | 2 | 3 | 2 | 3 | 2 | **2.73** | 84 (83–88) | M5 |
| WP13-T3 | Şekil hafızalı alaşım modeli | 3 | 3 | 4 | 2 | 4 | 3 | 3 | 3 | 4 | 2 | 2 | 1 | **2.73** | 85 (83–88) | M7 |
| WP18-T4 | Demonstratör D: yüksek sıcaklık parçası | 4 | 4 | 4 | 3 | 3 | 2 | 2 | 2 | 2 | 2 | 3 | 1 | **2.69** | 86 (83–88) | M7 |
| WP12-T5 | Açık zaman adımlı çözücü | 2 | 3 | 2 | 1 | 5 | 4 | 3 | 2 | 2 | 3 | 1 | 2 | **2.56** | 90 (85–90) | M7 |
| WP04-T7 | Kırılma bilinçli topoloji optimizasyonu | 5 | 4 | 3 | 4 | 2 | 3 | 2 | 2 | 1 | 2 | 1 | 1 | **2.65** | 87 (83–90) | M7 |
| WP06-T5 | Eşzamanlı makro ve mikro tasarım | 4 | 3 | 3 | 3 | 3 | 3 | 2 | 2 | 2 | 3 | 3 | 1 | **2.65** | 88 (86–89) | M7 |
| WP08-T6 | Sürünme-yorulma ömrü kısıtlı tasarım | 4 | 4 | 4 | 4 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | **2.60** | 89 (87–90) | M7 |
| WP07-T5 | Ezilme, yoğunlaşma ve enerji sönümleme | 4 | 4 | 2 | 2 | 3 | 3 | 3 | 1 | 1 | 1 | 1 | 1 | **2.38** | 91 (91–92) | M7 |
| WP17-T4 | Dağıtık bellek (MPI) | 2 | 3 | 1 | 1 | 5 | 4 | 1 | 1 | 4 | 3 | 2 | 1 | **2.25** | 92 (91–93) | M7 |
| WP05-T4 | Doku ve kristal parametreleriyle tasarım | 4 | 2 | 3 | 3 | 2 | 2 | 2 | 2 | 1 | 2 | 2 | 1 | **2.19** | 93 (92–93) | M7 |

## 6. Önerilen sıra

```text
1  WP11-T1  WP17-T5  WP01-T2           aynı sonuç, 20 kat hız; bütün modeller tek takımda
2  WP09-T1  WP16-T5  WP17-T1  WP01-T3  WP02-T1
3  WP03-T1                             kompozit hattın ilk işi; onarımı beklemez
4  WP14-T1 → WP14-T2 → WP03-T5         kart 2, ilk veri, ön kayıtlı açık delik
5  WP16-T1  WP16-T2  WP15-T4  WP15-T6  WP14-T3 → WP16-T4  WP16-T3
6  WP01-T1  WP15-T2 → WP15-T1          türevli geçmiş
   WP11-T3  WP11-T2
7  WP03-T4  WP03-T10  WP03-T2 → WP03-T3 → demonstratör A
8  M4, M5, M6 ayrı ayrı; M7 ancak kanıt varsa
```

Tek kişi çalışırken aynı anda en çok iki hat açılmalı: biri çekirdek (1, 2, 6), biri kompozit (3, 4, 7).

## 7. Programın kendi önceliğiyle çatışma

Program "kompozit en yüksek önceliklerden biridir" diyor; puanlama WP03-T1'i P1'e koyuyor. Çatışma görünüştedir: WP03-T1, P1 içinde en yüksek puanlı iştir ve hiçbir P0 işini beklemez. Ama ilerlemeli hasar (WP03-T3) P0'dan önce yapılırsa, bugün 24×6×6 ağda takılan bir çözücünün üstüne yazılmış olur.

WP16 için de aynı: "bütün fizikten bağımsız çok yüksek öncelik" isteği, beş işinin beşinin de P0'da olmasıyla karşılanıyor.

## 8. Bilerek sona bırakılanlar

| İş | Neden |
|---|---|
| WP04-T7 kırılma bilinçli TO | türev kuralı ve dayanım yüzeyi olmadan sonucu savunulamaz; alan kalabalık |
| WP08-T6 sürünme-yorulma tasarımı | veri yok; yakın rakip temmuzda yayımlandı |
| WP17-T4 MPI | tek düğümün sınırı henüz ölçülmedi |
| WP05-T4 doku ile tasarım | sorusu yazılmadı |
| WP07-T5 ezilme | temas ve açık çözücü ister |
| WP06-T5 eşzamanlı iki ölçekli tasarım | önce tek ölçekte hata sınırı |
