# 14 — Havacılık ve uzay demonstratörleri

**Bu örnekler araştırma demonstratörüdür. Uçuşa uygun (flight-qualified) ya da sertifikasyona hazır (certification-ready) değildir.** Bu cümle her raporun ilk satırıdır ve şablondan silinemez.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

Her demonstratör üç basamaklıdır. Bir basamak, kullandığı fiziğin kendi doğrulama kaydı yoksa açılmaz. Yük seviyeleri depoda varsayılan olarak bulunmaz; kullanıcı kaynağıyla girer ya da "varsayım" etiketi alır.

## A — Kompozit uydu paneli

Parça: 1,0 × 0,6 m sandviç panel; IM7/8552 yüzeyler, bal peteği çekirdek, dört insert.

| Basamak | Fizik | Tasarım değişkeni | Kısıt | Önkoşul işler |
|---|---|---|---|---|
| A1 rijitlik | katmanlı kabuk, sandviç kesmesi, modal | yüzey ve çekirdek kalınlığı, istif yüzdeleri | f₁, kütle, simetri, denge | WP03-T1, T6, T8; WP12-T1 |
| A2 dayanım | katman gerilmesi, ısıl yük, buruşma, burkulma | + açı alanı | ilk katman indisi, buruşma, λ (özdeğer) | WP03-T2; WP09-T4 |
| A3 hasar | ilerlemeli katman hasarı, insert çevresinde delaminasyon | değişken yok: son denetim | kalan dayanım bandı | WP03-T3, T4 |

- **Karşılaştırma:** Navier ve sandviç kapalı biçimleri; kupon düzeyinde açık delik (P13'ün ön kayıtlı tekrarı).
- **Çıkarma çalışması:** burkulma kısıtı olmadan kütle; çekirdek kesmesi ihmal edilince f₁ hatası.
- **Açık veri boşluğu:** bal peteği sabitleri; bulunana kadar "varsayım" ve duyarlılık taraması.
- **Söylenmeyecek:** delaminasyon büyümesinin yorulma altındaki davranışı; darbe dayanımı.

## B — Hafif metal braket

Parça: dört cıvatayla bağlı braket, Al 6061-T6 ya da Ti-6Al-4V (değerler MIL-HDBK-5J, depoda [R]).

| Basamak | Fizik | Tasarım | Kısıt | Önkoşul |
|---|---|---|---|---|
| B1 statik | elastik, gerilme kısıtlı TO, çok yük durumu | yoğunluk, düzenli ızgara | σ_vM, sehim, üretim | bugün var; + WP15-T6 saçılım |
| B2 dinamik | genel ağ, üç eksen rastgele titreşim, çok eksenli yorulma | yoğunluk, cıvata delikleri geometriye uygun | RMS gerilme, D ≤ 1/s | WP11-T2, WP12-T3, WP08-T2, T5 |
| B3 bağlantı ve kırılma | FE cıvatası, temas, elastoplastik son denetim, K(a) | değişken yok | ayrılma, kayma, çatlak büyümesi | WP10-T1, T3; WP08-T4; WP11-T3 |

- **Karşılaştırma:** cıvata yükü FE ile NASA-STD-5020B formülü; fark rapora yazılır, "uyuyor" kabul ölçütü değildir.
- **Çıkarma çalışması:** tek eksen von Mises ömrü ile kritik düzlem ömrü aynı tasarımda.
- **Isıl yük:** `hot_bracket2d` örneğinin genel ağ karşılığı.
- **Söylenmeyecek:** cıvata yorulması, diş sıyrılması (standardın ilgili bölümü okunmadı).

## C — Eklemeli imalat kafesi

Parça: konsol; gyroid levha dolgu, ikinci sürümde octet.

| Basamak | Fizik | Tasarım | Kısıt | Önkoşul |
|---|---|---|---|---|
| C1 yönlü rijitlik | kübik C(ρ) | yoğunluk alanı | uyum, kütle, en küçük duvar | WP07-T1 |
| C2 dayanım | akma ve Bloch burkulması zarfı | aynı | σ zarfı, λ (özdeğer) | WP07-T2 |
| C3 gerçek geometri | doğrudan çözülen kafes, kusur örnekleri | değişken yok | fark eğrisi, %5 alt sınır | WP07-T3, T4 |

- **Karşılaştırma:** 2, 4 ve 8 hücrelik parçada homojen model ile doğrudan çözüm; ölçek ayrımının sınırı.
- **Çıkarma çalışması:** izotropik yasa ile aynı kütledeki tasarımın doğrudan çözülen rijitliği.
- **Enerji sönümleme:** programda isteniyor, bu üç basamakta **yok**. Ezilme, temas ve açık çözücü ister (WP07-T5, P3).
- **Söylenmeyecek:** baskı parametresinden kusura giden ilişki.

## D — Yüksek sıcaklık parçası

Parça: ince cidarlı, basınçlı ve sıcaklık gradyanlı kesit.

| Basamak | Fizik | Tasarım | Önkoşul |
|---|---|---|---|
| D1 sürünme uyumu | Norton, verilen sıcaklık alanı | yoğunluk | bugün var; arXiv 2607.22833 konsoluyla karşılaştırma |
| D2 birleşik viskoplastisite | sıcaklığa bağlı Chaboche, ısıl çevrim | yalnız analiz | WP02-T3 |
| D3 ömür | kopma + yorulma, artık gerilme başlangıcı | yalnız analiz, bant olarak | WP08-T3, WP13-T1 |

- **Engel:** IN718 için sıcaklığa bağlı akma ve sürünme verisi yok. D2 ve D3 veri gelene kadar "yöntem gösterimi" etiketi taşır ve sayı yerine duyarlılık verir.
- **Uzun dönem:** ölçülen sürenin 3 katından öteye tahmin yapılmaz.
- **Söylenmeyecek:** oksidasyon ve kaplama etkisi; parçanın kaç saat dayanacağı.

## E — Kompozit basınçlı kap

Parça: silindir + kubbe, IM7/8552; R = 0,2 m.

| Basamak | Fizik | Tasarım | Kısıt | Önkoşul |
|---|---|---|---|---|
| E1 silindir | katmanlı kabuk, ilk katman | helisel açı, iki kalınlık | ilk katman, kütle | WP03-T1, T2 |
| E2 lif yolu | açı alanı, dönüş yarıçapı | açı + kalınlık | sarılabilirlik, f₁, dış yükte burkulma | WP03-T7, WP09-T4 |
| E3 patlama | ilerlemeli hasar | değişken yok | patlama basıncı bandı | WP03-T3 |

- **El hesabı** (ağ kuramı): 45 MPa patlama basıncında, 15° helisel sarımda 2,07 mm helisel + 3,73 mm çevresel katman [T]. Optimizasyon bunun altına inerse önce lif dayanımı azaltma katsayısına bakılır.
- **Duyarlılık:** lif dayanımı, açı sapması ve kalınlık; Uncertis Sobol.
- **Burkulma:** özdeğer yükü ve azaltma katsayısı ayrı satırda; katsayı Uncertis'teki NASA/SP-8007-2020/REV 2 uygulamasından (izotropik silindir için yazılmıştır; kompozitte yalnız gösterge).
- **Söylenmeyecek:** hidrojen, kriyojenik sıcaklık, gömlek (liner) yorulması.

## Ortak rapor şablonu

```text
1  Araştırma demonstratörüdür; uçuşa uygun ya da sertifikasyona hazır değildir.
2  Yükler ve kaynakları                       (kaynaksız satır "varsayım")
3  Malzeme kartları: veri türü, geçerlik alanı
4  El hesabı başlangıcı
5  Tasarım: üç işlemci yolu × beş bozucu; kütle ve amaç aralığı
6  Son denetim (bağımsız ağ): yük × kısıt × pay × model × doğrulama düzeyi
7  Çıkarma çalışması: kısıt kaldırıldığında kütle ve yeni ihlaller
8  Bu raporun söylemediği şeyler
```

## Sıra ve ilişki

A1 ve B1 en erken gösterilebilenlerdir. C1 kafes hattı hazır olunca kendi başına çıkar. E, A'nın kabuğunu kullanır. D en sona kalır.
