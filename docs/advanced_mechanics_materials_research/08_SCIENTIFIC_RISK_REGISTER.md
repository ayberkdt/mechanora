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

## 6. Gözden geçirme kuralı

Her kilometre taşı kapısında kütük okunur. Puanı 15 ve üstü olan riskin belirtisi o basamakta **ölçülmüş** olmalıdır; ölçülmediyse kapı açılmaz.
