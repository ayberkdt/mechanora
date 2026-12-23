# 05 — Bağımlılık grafiği

93 iş, döngüsüz bir grafik. Kaynak: [`schemas/research_tasks.json`](schemas/research_tasks.json). Aşağıdaki tablolar oradan üretildi.

## 1. Omurga

En çok işin beklediği görevler ve zincirlerin vardığı yerler. Yeşil P0, sarı P1, mavi P2, mor P3. Kaynak: [`diagrams/dependency_backbone.mmd`](diagrams/dependency_backbone.mmd).

```mermaid
flowchart LR
  classDef P0 fill:#dfeee3,stroke:#3b7a57,color:#1b1b1b
  classDef P1 fill:#fff3d6,stroke:#b7791f,color:#1b1b1b
  classDef P2 fill:#e8eaf6,stroke:#4a5699,color:#1b1b1b
  classDef P3 fill:#f3e8f0,stroke:#8a4a78,color:#1b1b1b
  WP01_T2["WP01-T2<br/>Uygunluk takımı"]:::P0
  WP11_T1["WP11-T1<br/>İki adımlı çarpım"]:::P0
  WP14_T1["WP14-T1<br/>Malzeme kartı 2"]:::P0
  WP03_T1["WP03-T1<br/>Katmanlı kabuk"]:::P1
  WP15_T4["WP15-T4<br/>Olay kuralı"]:::P0
  WP09_T1["WP09-T1<br/>Öngörücü, çizgi arama"]:::P0
  WP15_T2["WP15-T2<br/>Türev sözleşmesi"]:::P0
  WP14_T2["WP14-T2<br/>İlk ölçülmüş veri"]:::P0
  WP14_T3["WP14-T3<br/>Uncertis köprüsü"]:::P0
  WP11_T2["WP11-T2<br/>Genel ağ yanıtları"]:::P1
  WP15_T1["WP15-T1<br/>Genel geçmiş adjointi"]:::P1
  WP03_T3["WP03-T3<br/>Katman hasarı"]:::P1
  WP03_T5["WP03-T5<br/>Açık delik dizisi"]:::P0
  WP16_T4["WP16-T4<br/>Deney ölçütü"]:::P0
  WP06_T1["WP06-T1<br/>FE² referansı"]:::P1
  WP09_T2["WP09-T2<br/>Limit yük"]:::P1
  WP10_T1["WP10-T1<br/>Mortar temas"]:::P1
  WP11_T3["WP11-T3<br/>F-bar, u–p"]:::P0
  WP18_T1["WP18-T1<br/>Uydu paneli"]:::P2
  WP18_T2["WP18-T2<br/>Metal braket"]:::P2
  WP04_T7["WP04-T7<br/>Kırılmaya duyarlı tasarım"]:::P3
  WP06_T2["WP06-T2<br/>İndirgenmiş model"]:::P1
  WP03_T1 --> WP03_T3
  WP09_T1 --> WP03_T3
  WP01_T2 --> WP03_T3
  WP14_T2 --> WP03_T5
  WP15_T1 --> WP04_T7
  WP15_T4 --> WP04_T7
  WP09_T1 --> WP06_T1
  WP11_T1 --> WP06_T1
  WP06_T1 --> WP06_T2
  WP01_T2 --> WP09_T1
  WP15_T4 --> WP09_T2
  WP11_T2 --> WP10_T1
  WP11_T1 --> WP11_T2
  WP09_T1 --> WP11_T3
  WP14_T1 --> WP14_T2
  WP14_T1 --> WP14_T3
  WP15_T2 --> WP15_T1
  WP09_T1 --> WP15_T1
  WP11_T1 --> WP15_T1
  WP01_T2 --> WP15_T2
  WP14_T2 --> WP16_T4
  WP14_T3 --> WP16_T4
  WP03_T3 --> WP18_T1
  WP11_T2 --> WP18_T2
```

Bütün P0 ve P1 işlerinin grafiği [`diagrams/physics_dependency_graph.mmd`](diagrams/physics_dependency_graph.mmd) dosyasında; geniş olduğu için ayrı pencerede büyütülerek okunur. Dört P0 işi hiçbir işi beklemez ve hiçbir işi açmaz: WP01-T3, WP16-T1, WP16-T5, WP17-T5.

## 2. Dalgalar

Bir dalgadaki işler yalnız önceki dalgalara bağlıdır; aynı dalgadakiler birbirini beklemez.

| Dalga | İş | P0 | P1 | P2 | P3 |
|:---:|---:|---|---|---|---|
| 1 | 18 | WP01-T2, WP14-T1, WP16-T2, WP11-T1, WP16-T5, WP17-T5, WP01-T3, WP16-T1, WP15-T6, WP15-T4 | WP03-T1, WP12-T1, WP08-T1, WP03-T10, WP06-T4, WP07-T1, WP03-T4 | WP05-T2 | — |
| 2 | 27 | WP14-T2, WP09-T1, WP01-T1, WP02-T1, WP15-T2, WP17-T1, WP14-T3 | WP11-T2, WP08-T4, WP07-T3, WP03-T2, WP08-T5, WP12-T3, WP04-T1, WP12-T2, WP03-T8, WP09-T4, WP02-T3, WP15-T5, WP09-T2, WP05-T1, WP04-T6 | WP02-T5, WP03-T6, WP01-T5, WP02-T4, WP13-T2 | — |
| 3 | 23 | WP03-T5, WP16-T4, WP16-T3, WP11-T3 | WP15-T1, WP17-T2, WP03-T3, WP08-T2, WP14-T4, WP11-T4, WP06-T1, WP12-T4, WP10-T1, WP13-T1, WP09-T3 | WP02-T2, WP08-T3, WP03-T7, WP04-T3, WP07-T4, WP05-T3, WP03-T9, WP13-T3 | — |
| 4 | 19 | — | WP10-T3, WP04-T4, WP06-T3, WP06-T2 | WP15-T3, WP04-T2, WP17-T3, WP18-T1, WP04-T5, WP01-T4, WP18-T5, WP14-T5, WP10-T2, WP10-T4, WP18-T4, WP12-T5 | WP08-T6, WP17-T4, WP05-T4 |
| 5 | 4 | — | WP07-T2 | WP18-T2 | WP04-T7, WP07-T5 |
| 6 | 2 | — | — | WP18-T3 | WP06-T5 |

En uzun zincir (kritik yol):

WP01-T2 → WP09-T1 → WP06-T1 → WP06-T3 → WP07-T2 → WP06-T5

## 3. En çok işi açanlar

| İş | İçerik | Doğrudan açtığı | Dolaylı dahil | Grup |
|---|---|---:|---:|:---:|
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | 11 | 39 | P0 |
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | 5 | 28 | P0 |
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | 8 | 25 | P0 |
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | 4 | 13 | P0 |
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | 6 | 10 | P1 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | 4 | 9 | P1 |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | 2 | 8 | P0 |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | 6 | 6 | P1 |
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | 4 | 6 | P0 |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | 4 | 6 | P0 |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | 3 | 6 | P1 |
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | 2 | 6 | P0 |
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | 4 | 5 | P1 |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | 3 | 5 | P1 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | 3 | 5 | P0 |

Üç gözlem:

- **WP01-T2 (uygunluk takımı)** en çok işi açıyor, çünkü her yeni malzeme yasası ona girerek doğuyor. Prototipi 18 saniyede koşuyor (P01).
- **WP11-T1 ve WP09-T1** küçük değişiklikler ama arkalarında 28 ve 25 iş var. WP17-T5 grafikte hiçbir işin önkoşulu değil; yine de P0'dadır, çünkü sonuçları mümkün kılmaz ama süresini 20 kat değiştirir.
- **Kompozit hattın ilk işi (WP03-T1) hiçbir şey beklemiyor.** Onarımla aynı anda başlayabilir.

## 4. Fizik düzeyinde bağımlılık

| Fizik | Olmadan başlanmaması gereken |
|---|---|
| İlerlemeli katman hasarı | katmanlı kabuk, öngörücülü Newton, uygunluk takımı |
| Sünek kırılma | F-bar, düzenlileştirme |
| Kırılma bilinçli tasarım | olay kuralı, genel adjoint, dayanım yüzeyli faz alanı |
| FE² ile tasarım | FE² referansı, indirgenmiş model, türev sözleşmesi |
| Sürünme-yorulma tasarımı | birleşik viskoplastisite, kopma verisi, genel adjoint |
| Cıvatalı montajda tasarım | mortar temas, genel ağ yanıtları, çok eksenli yorulma |
| Kristal plastisitesiyle doku | tek kristal yasası, HCP aileleri, bağımsız kod |

## 5. Bütün bağlar

| İş | İçerik | Önce | Açtığı |
|---|---|---|---|
| WP01-T1 | Logaritmik gerinim köprüsü: küçük gerinim modelleri sonlu gerinimde | WP01-T2 | WP01-T4, WP02-T2, WP13-T3 |
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | — | WP01-T1, WP02-T1, WP02-T2, WP02-T3, WP02-T4, WP02-T5, WP03-T3, WP04-T4, WP05-T1, WP09-T1, WP15-T2 |
| WP01-T3 | Küçük gerinim geçerlik bekçisi: dönme ve gerinim sınırı aşılınca uyarı | — | — |
| WP01-T4 | Isıl ayrıştırma F = Fe Fp Fθ ve sıcaklığa bağlı sonlu plastisite | WP01-T1, WP02-T2 | — |
| WP01-T5 | Eğrisel taban: yalnız kabuk için kovaryant ve kontravaryant bileşenler | WP03-T1 | — |
| WP02-T1 | Parametre geçerliliği: eliptiklik alanı ve geçersiz parametrelerin reddi | WP01-T2 | — |
| WP02-T2 | Johnson–Cook yasasının sözleşmeye bağlanması | WP01-T1, WP01-T2 | WP01-T4 |
| WP02-T3 | Birleşik viskoplastik Chaboche: hız, statik toparlanma, sıcaklık | WP01-T2, WP16-T2 | WP08-T6, WP18-T4 |
| WP02-T4 | Barlat ailesi (Yld2004-18p) ve dokudan katsayı | WP01-T2 | — |
| WP02-T5 | Termodinamik künye: model kendi potansiyelini, içsel değişkenlerini ve GSM durumunu bildirir | WP01-T2 | WP08-T3, WP13-T3 |
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | — | WP01-T5, WP03-T2, WP03-T3, WP03-T6, WP03-T8, WP09-T4 |
| WP03-T2 | Katman gerilmesi, ilk katman kırılması ve arayüz kayması Study yanıtı olarak | WP03-T1 | WP03-T7, WP03-T9 |
| WP03-T3 | İlerlemeli katman hasarı: başlangıç, enerji ile evrim, çatlak bandı | WP03-T1, WP09-T1, WP01-T2 | WP18-T1, WP18-T5 |
| WP03-T4 | Değişken mod oranlı kohezif yasa | — | WP18-T1 |
| WP03-T5 | Açık delik doğrulama dizisi (IM7/8552, beş çap) | WP14-T2 | — |
| WP03-T6 | İstif tasarımı: laminasyon parametreleri, katman yüzdeleri, simetri ve denge | WP03-T1 | WP18-T1 |
| WP03-T7 | Lif yolu sürekliliği ve eğrilik kısıtı | WP03-T2 | WP18-T5 |
| WP03-T8 | Sandviç: çekirdek kesmesi, yüzey buruşması ve hücre içi burkulma | WP03-T1 | WP18-T1 |
| WP03-T9 | Puck, LaRC05 ve 3-B Hashin | WP03-T2 | — |
| WP03-T10 | VCCT ve J ile kohezif sonuçların çapraz denetimi | — | WP04-T6, WP08-T4 |
| WP04-T1 | Faz alanı: kapalı biçimli yarılma ve yapısal benchmark dizisi | WP11-T1 | WP04-T2, WP04-T3 |
| WP04-T2 | Bağımsız dayanım yüzeyli faz alanı | WP04-T1, WP04-T3 | WP04-T7 |
| WP04-T3 | Faz alanı çözücüsü: hızlandırılmış ardışık ve monolitik adımlar | WP04-T1 | WP04-T2 |
| WP04-T4 | Elastik-plastik J, direnç eğrisi ve üç eksenlilik ölçümü | WP01-T2, WP11-T3 | — |
| WP04-T5 | Yumuşamanın düzenlileştirilmesi: GTN ve sünek hasar için mikromorfik alan | WP09-T1, WP11-T3 | WP07-T5 |
| WP04-T6 | Karışık modda çatlak yönü ve adım adım büyüme | WP03-T10 | — |
| WP04-T7 | Kırılma bilinçli topoloji optimizasyonu | WP04-T2, WP15-T1, WP15-T4 | — |
| WP05-T1 | Tek kristal modeli: hıza bağlı kayma, sonlu deformasyon, gizil pekleşme | WP01-T2, WP16-T2 | WP05-T3 |
| WP05-T2 | Yönelim altyapısı: HCP kayma sistemleri, dörtlü (quaternion) alanı, simetri | — | — |
| WP05-T3 | Doğrusal olmayan FFT çok kristal çözücüsü | WP05-T1 | WP05-T4 |
| WP05-T4 | Doku ve kristal parametreleriyle tasarım | WP05-T3, WP15-T1 | — |
| WP06-T1 | FE² referansı: RVE'nin malzeme sözleşmesi üstünden çağrılması | WP09-T1, WP11-T1 | WP06-T2, WP06-T3, WP17-T3 |
| WP06-T2 | İndirgenmiş homojenleştirme: POD ve ampirik kübatür | WP06-T1 | — |
| WP06-T3 | RVE protokolü: üç sınır koşulu, boyut ve örnek yakınsaması | WP06-T1 | WP07-T2 |
| WP06-T4 | Isıl-elastik homojenleştirme: etkin genleşme ve iletkenlik aynı kayıtta | — | WP06-T5 |
| WP06-T5 | Eşzamanlı makro ve mikro tasarım | WP06-T4, WP07-T2 | — |
| WP07-T1 | Kafeslerin yönlü rijitliği: kübik C(ρ) doğrudan tensör elastisitesine | — | WP07-T2, WP07-T3 |
| WP07-T2 | Kafes dayanım zarfı: akma ve Bloch–Floquet burkulması | WP07-T1, WP06-T3 | WP06-T5, WP18-T3 |
| WP07-T3 | Doğrudan çözülen kafes ile homojenleştirilmiş çözümün karşılaştırma düzeneği | WP07-T1 | WP07-T4, WP18-T3 |
| WP07-T4 | Üretim kusuru: kalınlık sapması, dalgalılık, eksik hücre | WP07-T3, WP14-T3 | WP18-T3 |
| WP07-T5 | Ezilme, yoğunlaşma ve enerji sönümleme | WP10-T1, WP12-T5, WP04-T5 | — |
| WP08-T1 | Çok eksenli yorulma: kritik düzlem ve gerilme değişmezi ölçütleri | — | WP08-T2, WP08-T5 |
| WP08-T2 | Çok eksenli rastgele yorulma: gerilme çapraz tayfından ömür | WP12-T3, WP08-T1 | WP18-T2 |
| WP08-T3 | Sürünme hasarı ve kopma ömrü, uzun dönem belirsizliği | WP14-T1, WP02-T5 | WP08-T6, WP18-T4 |
| WP08-T4 | Çatlak büyümesi: eşik, kritik tokluk ve gecikme; K katsayısı FE'den | WP03-T10 | — |
| WP08-T5 | Yorulma kısıtlı topoloji optimizasyonu (yüksek çevrim) | WP08-T1, WP15-T4 | WP18-T2 |
| WP08-T6 | Sürünme-yorulma ömrü kısıtlı tasarım | WP08-T3, WP02-T3, WP15-T1 | — |
| WP09-T1 | HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi | WP01-T2 | WP03-T3, WP04-T5, WP06-T1, WP11-T3, WP12-T4, WP13-T1, WP15-T1, WP16-T3 |
| WP09-T2 | Doğrusal olmayan kararlılık Study yanıtı: limit yük ve son yük | WP15-T4 | WP09-T3 |
| WP09-T3 | Başlangıç burkulma sonrası katsayıları ve kusura dayanıklı tasarım | WP09-T2 | — |
| WP09-T4 | Katmanlı kabukta geometrik rijitlik ve burkulma yanıtı | WP03-T1 | WP18-T1, WP18-T5 |
| WP10-T1 | Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar) | WP11-T2 | WP07-T5, WP10-T2, WP10-T3, WP10-T4 |
| WP10-T2 | Üç boyutta Coulomb sürtünmesi | WP10-T1 | — |
| WP10-T3 | Ön yüklü cıvatanın FE modeli ve 5020B formülleriyle karşılaştırma | WP10-T1 | WP18-T2 |
| WP10-T4 | Temas içeren tasarımda türev: etkin küme adjointi ve üçüncü ortam | WP10-T1, WP15-T4 | — |
| WP11-T1 | Eleman çarpımlarının iki adımda kurulması (yedi yer) | — | WP04-T1, WP06-T1, WP11-T2, WP15-T1, WP17-T1 |
| WP11-T2 | Genel ağda fizik operatörü: gerilme, burkulma, modal ve yük durumu desteği | WP11-T1 | WP10-T1, WP11-T4, WP17-T2, WP18-T2 |
| WP11-T3 | Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem) | WP09-T1 | WP04-T4, WP04-T5 |
| WP11-T4 | Hedef odaklı hata kestirimi: yanıtın ve tasarım türevinin hatası | WP11-T2 | — |
| WP12-T1 | Uzay aracı zinciri: etkin modal kütle, taban uyarımı, şok tepki spektrumu | — | WP12-T2, WP12-T3, WP18-T1 |
| WP12-T2 | Craig–Bampton indirgemesi ve kesme hatası | WP12-T1 | — |
| WP12-T3 | Çok eksenli rastgele titreşim: çapraz tayf matrisi | WP12-T1 | WP08-T2, WP18-T2 |
| WP12-T4 | Genelleştirilmiş-α ile doğrusal olmayan zaman çözümü | WP09-T1 | WP12-T5 |
| WP12-T5 | Açık zaman adımlı çözücü | WP12-T4 | WP07-T5 |
| WP13-T1 | Eklemeli imalat artık gerilmesi: doğal gerinim yöntemi | WP14-T2, WP09-T1 | WP18-T4 |
| WP13-T2 | pycalphad ile özellik aktarımı | WP14-T1 | — |
| WP13-T3 | Şekil hafızalı alaşım modeli | WP01-T1, WP02-T5 | — |
| WP14-T1 | Malzeme kartı 2: tam künye ve beş veri türü | — | WP08-T3, WP13-T2, WP14-T2, WP14-T3 |
| WP14-T2 | İlk ölçülmüş veri setleri: IN625 çekme, IM7/8552 delikli ve deliksiz | WP14-T1 | WP03-T5, WP13-T1, WP14-T4, WP16-T4 |
| WP14-T3 | Uncertis köprüsü: kalibrasyon, belirsizlik ve güvenilirlik | WP14-T1 | WP07-T4, WP14-T4, WP16-T4 |
| WP14-T4 | Tanımlanabilirlik: profil olabilirliği ve deney seçimi | WP14-T2, WP14-T3, WP15-T2 | WP14-T5 |
| WP14-T5 | Alan ölçümüyle (DIC) tanımlama | WP14-T4, WP15-T1 | — |
| WP15-T1 | Genel geçmiş adjointi: HistoryProblem'in tasarım ve parametre türevi | WP15-T2, WP09-T1, WP11-T1 | WP04-T7, WP05-T4, WP08-T6, WP14-T5, WP15-T3, WP18-T4 |
| WP15-T2 | Türev sözleşmesi: modelin vektör–Jacobian çarpımı | WP01-T2 | WP14-T4, WP15-T1 |
| WP15-T3 | Checkpoint (revolve) bütün geçmiş adjointlerinde | WP15-T1 | — |
| WP15-T4 | Olay kuralı: düzgün, kırık ve sıçramalı yanıtların etiketi | — | WP04-T7, WP08-T5, WP09-T2, WP10-T4 |
| WP15-T5 | Optimize edicilerin ortak ölçütlerle karşılaştırılması | WP15-T6 | — |
| WP15-T6 | Tekrarlanabilirlik protokolü: işlemci yolları ve küçük bozucularla saçılım | — | WP15-T5 |
| WP16-T1 | YKN bağı: kaynak, denklem, kod, test ve ölçüm zinciri | — | — |
| WP16-T2 | Bağımsız kod düzeneği: NEML, scikit-fem, CalculiX, MFEM | — | WP02-T3, WP05-T1 |
| WP16-T3 | Eksik mekanik benchmarklar | WP09-T1 | — |
| WP16-T4 | Deneyle doğrulama ölçütü: fark, belirsizlik ve kapsam | WP14-T2, WP14-T3 | — |
| WP16-T5 | Tolerans kuralı: koşul sayısı ve ayrıklaştırma hatasından eşik | — | — |
| WP17-T1 | Performans tabanı ve gerileme izleme | WP11-T1 | WP17-T2 |
| WP17-T5 | Genel ağda koordinat tabanlı iç içe bölme: simetrik teğette süper düğümlü Cholesky, değilse aynı sırayla LU | — | — |
| WP17-T2 | Genel ağda çok ızgara önkoşulu ve matrissiz çarpım | WP11-T2, WP17-T1 | WP17-T4 |
| WP17-T3 | Mikro çözümlerin paralel yürütülmesi | WP06-T1 | — |
| WP17-T4 | Dağıtık bellek (MPI) | WP17-T2 | — |
| WP18-T1 | Demonstratör A: kompozit uydu paneli | WP03-T3, WP03-T4, WP03-T6, WP03-T8, WP09-T4, WP12-T1 | — |
| WP18-T2 | Demonstratör B: metal braket | WP10-T3, WP08-T2, WP08-T5, WP12-T3, WP11-T2 | — |
| WP18-T3 | Demonstratör C: eklemeli imalat kafesi | WP07-T2, WP07-T3, WP07-T4 | — |
| WP18-T4 | Demonstratör D: yüksek sıcaklık parçası | WP02-T3, WP08-T3, WP13-T1, WP15-T1 | — |
| WP18-T5 | Demonstratör E: kompozit basınçlı kap | WP03-T3, WP03-T7, WP09-T4 | — |
