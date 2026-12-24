# 08 — Bilimsel risk kütüğü

Depodaki `docs/foundations/risk_register.json` (R01–R13) yaşamaya devam eder. Bu belge programın kendi risklerini ekler; kimlikler S ile başlar.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

Olasılık ve etki 1–5; puan çarpımları yalnız sıralama içindir. Hepsi değerlendirmedir, ölçüm değil. "Belirti" sütunu, riskin gerçekleştiğini gösteren **ölçülebilir** işarettir.

## 1. Fizik ve model riskleri

| # | Risk | O | E | Puan | Belirti | Önlem | İş |
|---|---|:---:|:---:|:---:|---|---|---|
| S01 | Doğru çözülen yanlış model: doğrulanmış denklem ölçümü tutturmaz | 4 | 5 | 20 | E, u_val'dan büyük | ölçüm her modelden önce; geçerlik alanı | WP14-T2, WP16-T4 |
| S02 | Az veriyle çok parametre (GTN, Chaboche, Puck) | 4 | 4 | 16 | profil olabilirliği düz | tanımlanamayan parametre karta yazılmaz | WP14-T4 |
| S03 | Yumuşamada ağ bağımlılığı | 4 | 4 | 16 | tepe sonrası eğri üç ağda ayrılır | çatlak bandı, mikromorfik alan; kapalıyken ölçülür | WP03-T3, WP04-T5 |
| S04 | Faz alanı uzunluğunun hem dayanım hem tokluk için ayarlanması | 3 | 4 | 12 | iki eksenli çekme sınamasında kalma | dayanım yüzeyi; AT1 negatif kontrol | WP04-T1, T2 |
| S05 | Homojenleştirmenin 3–4 hücreden ince parçada kullanılması | 4 | 3 | 12 | doğrudan çözümle fark > %10 | ölçek ayrımı ölçütü | WP07-T3 |
| S06 | Sürünme verisinin ölçülen sürenin çok ötesine taşınması | 3 | 5 | 15 | hedef süre > 3 × en uzun deney | kartta dış değerleme sınırı | WP08-T3 |
| S07 | Küçük gerinim yasasının dönen parçada kullanılması | 4 | 3 | 12 | dönme > 0,4° | bekçi, logaritmik köprü | WP01-T3, T1 |
| S08 | Delaminasyonsuz modelin kalın katmanda yanlış yönde tahmini | 3 | 4 | 12 | boyut etkisinin işareti ters | ters boyut etkisi negatif kontrolü (B28) | WP03-T3 |

## 2. Sayısal riskler

| # | Risk | O | E | Puan | Belirti | Önlem | İş |
|---|---|:---:|:---:|:---:|---|---|---|
| S09 | Olay noktasında geçersiz türev | 4 | 4 | 16 | tek yanlı farklar ayrı; merkezi fark 1/h ile büyür | olay kuralı, `DerivativeRefused` | WP15-T4 |
| S10 | Ani yük düşüşünde ayrık adjointin ters işareti | 5 | 4 | 20 | P17 tipi sınama | sıçrama terimi ya da çözünür viskoz düzenlileştirme | WP04-T7, WP09-T2 |
| S11 | Son tasarımın yuvarlamaya duyarlı olması | 4 | 4 | 16 | üç işlemci yolunda farklı katı oranı | saçılım raporu | WP15-T6 |
| S12 | Hız değişikliğinin kayıtlı sonuçları bozması | 3 | 3 | 9 | baseline farkı > 1e-12 | seçenek kapalı başlar; fark listesi | WP11-T1, WP17-T5 |
| S13 | Cholesky'nin LU'ya sessiz düşmesi, kararsız dengeyi gizlemesi | 2 | 4 | 8 | pivot olayı kaydı yok | olay zorunlu alan | WP17-T5 |
| S14 | İndirgenmiş modelin eğitim dışında kullanılması | 3 | 4 | 12 | artık göstergesi eşik üstü | gösterge + tam çözüme dönüş | WP06-T2 |
| S15 | Bağımsız koda "uydurma" | 3 | 4 | 12 | fark gerekçesiz kapanır | önce dönüşüm yazılır; kod sonra | WP16-T2 |

## 3. Veri ve hukuk riskleri

| # | Risk | O | E | Puan | Belirti | Önlem |
|---|---|:---:|:---:|:---:|---|---|
| S16 | Lisanslı tablonun (MMPDS, CMH-17) depoya girmesi | 2 | 5 | 10 | künyede lisans alanı boş | lisans alanı zorunlu; gözden geçirme |
| S17 | Yanlış okunmuş makale sayısının karşılaştırmaya girmesi | 3 | 4 | 12 | kaynak "makine özeti" etiketli | gözle kontrol; üç kısmi kaynak için şart |
| S18 | GPL ya da AGPL kodun kopyalanması | 2 | 5 | 10 | içe aktarma ya da benzer kod | yalnız ayrı süreçte çalıştırma |
| S19 | Bir kısmı makineyle yazılmış kodun yayında bildirilmemesi | 2 | 4 | 8 | beyan bölümü yok | dergi kuralı kontrolü, açık beyan |

## 4. Program riskleri

| # | Risk | O | E | Puan | Belirti | Önlem |
|---|---|:---:|:---:|:---:|---|---|
| S20 | Genişleme: her pakette biraz iş, hiçbirinde kanıt | 5 | 4 | 20 | açık iş sayısı > 2 | kilometre taşı kapıları; en çok iki hat |
| S21 | Tek kişinin bakım yükü (68 bin satır) | 5 | 4 | 20 | CI kırmızı kalır | Uncertis ile örtüşen kod dondurulur; dış bağımlılık yerine ince köprü |
| S22 | Özgünlük iddiasının geç kalması | 4 | 3 | 12 | yeni yayın aynı soruyu yanıtlar | her sorudan önce arama; `15` numaralı belgede durma kuralı |
| S23 | Demonstratörün uçuşa uygun sanılması | 2 | 5 | 10 | dış paylaşımda uyarı satırı yok | rapor şablonunun ilk satırı değiştirilemez |
| S24 | Lisanssız depo: dış kullanıcı ve hakem erişemez | 5 | 3 | 15 | "all rights reserved" | kullanıcının kararı |

## 5. Gerçekleşmiş riskler

Bu çalışma sırasında dördü zaten gerçekleşmiş durumda bulundu:

- **S09 ve S10:** beş olayda kırık, birinde sıçrama; kopma işinde ters işaret (P09, P17).
- **S11:** iki örnekte %1'in üstünde, yakınsamamış uzun koşularda %45–71 (P12). Dış pakette dört örnekte görülmedi (P16).
- **S21:** `main` CI'ı kırmızı; haftalık `backends` işi üç haftadır başarısız.
- **S15'in tuzağı:** NEML ile ilk karşılaştırmada %4,7 fark çıktı; neden norm tanımıydı, kod hatası değil (P10).

## 5a. 24 Aralık 2026'da A–C sprintlerinden sonra

| # | Ne değişti | Şimdiki durum | Dayanak |
|---|---|---|---|
| S01 | İki model yayımlanmış deneyle karşılaştırıldı | Gerçekleşti: Hill 1948 basılı IN625'te kör sınamayı kaybetti. Delikli laminatta üç delik bandın içinde, en küçüğü dışında | SB5, SB5b |
| S07 | Küçük gerinim çözümü 0,4° dolayındaki dönmede uyarıyor ya da duruyor | Bekçi var; logaritmik köprü (WP01-T1) yok | SB2 |
| S09 | Türev, akma sınırındaki nokta sayısını ve sınıfını birlikte veriyor | Küçük gerinimli yük geçmişinde kapandı; temas ve faz alanında adjoint yok | SC4 |
| S10 | Yolu sıçrayan adım aranıyor, türev `DerivativeRefused` ile reddediliyor | Yanlış işaretli sayı artık verilmiyor. Düzeltilmiş türev yok. Gerinim değişiminin dörtte birinden azını taşıyan sıçrama görülmez | SC4 |
| S12 | Izgara kodu ayrıldı, özetler bit düzeyinde aynı; değişen kayıtlar SE3'te listelendi | Denetimde | SE3, SC3 |
| S13 | Çarpanlama raporu yöntemi, yedeğe düşme nedenini ve negatif özdeğer sayısını yazıyor | Kapandı | SE2 |
| S15 | NEML karşılaştırmasında önce dönüşümler yazıldı | Denetimde | SB4 |
| S16 | Kart ve ölçüm kümelerinde lisans alanı zorunlu | Denetimde | SB3, SB5 |
| S17 | Tablolardan alınan sayılar basılı sayfayla ikinci bir kişi tarafından karşılaştırılmadı | **Açık** | SB5, SB5b |
| S20 | 93 işin 14'ü bitti, 4'ü kısmen; her biri ölçütleriyle kayıtlı | Denetimde | `BACKLOG.md` |

Uygulama sırasında çıkan yeni riskler:

| # | Risk | O | E | Puan | Belirti | Önlem | İş |
|---|---|:---:|:---:|:---:|---|---|---|
| S25 | Doğrusal burkulma katsayısının göçme yükü sanılması; artık genel ağda kısıt olarak da var | 4 | 5 | 20 | raporda yalnız katsayı, kusurlu yol yok | belge ve örnekte uyarı; SC6'da ayrı satır; kusurlu yol WP09 | WP09-T2 |
| S26 | Gri hücreli tasarımın kazancının parçanın kazancı sanılması | 4 | 4 | 16 | kesilmiş parçada fark küçülür (SC6: %16 → %7) | her tasarım 0/1 kesilip ince ağda yeniden hesaplanır | WP11-T2 |
| S27 | Elastik–plastik tasarım döngüsünün göçmüş bir tasarıma adım atması | 3 | 3 | 9 | `StepRejected` ile biten çalışma | sabit hacimle yer değiştirme; hacim enküçüklemede GCMMA adayı reddeder; proje keskinliği değişince yine olabilir | WP15-T5 |

## 6. Gözden geçirme kuralı

Her kilometre taşı kapısında kütük okunur. Puanı 15 ve üstü olan riskin belirtisi o basamakta **ölçülmüş** olmalıdır; ölçülmediyse kapı açılmaz.
