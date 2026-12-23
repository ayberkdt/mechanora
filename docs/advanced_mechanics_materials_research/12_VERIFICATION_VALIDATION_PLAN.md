# 12 — Doğrulama ve deneyle doğrulama planı

Yöntem WP16'da; burada **hangi fizikten hangi düzeyin istendiği** ve durum var.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Düzeyler

| # | Düzey | # | Düzey |
|---:|---|---:|---|
| 1 | matematiksel değişmez | 11 | tutarlı teğet |
| 2 | malzeme noktası | 12 | gradyan |
| 3 | tek eleman | 13 | Taylor artığı |
| 4 | yama testi | 14 | korunum |
| 5 | analitik çözüm | 15 | negatif kontrol |
| 6 | üretilmiş çözüm (MMS) | 16 | gerileme |
| 7 | ağ yakınsaması | 17 | platformlar arası tekrar |
| 8 | zaman adımı yakınsaması | 18 | başarım ve ölçek |
| 9 | bağımsız çözücü | 19 | uçtan uca tasarım |
| 10 | deney | | |

## 2. Fizik başına zorunlu düzeyler ve bugünkü durum

`●` var, `◐` bu paketin prototipinde ölçüldü ama depoda test değil, `○` zorunlu ama yok, `·` bu fizik için istenmiyor. 9. sütunda `▲`: yalnız depodaki ikinci bir uygulamayla karşılaştırılmış, dış kod yok.

| Fizik | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| Doğrusal elastik (ızgara, ağ) | ● | ● | ● | ● | ● | ● | ● | · | ● | ○ | ● | ● | ● | ● | ● |
| J2, Perzyna, Drucker–Prager (FE) | ◐ | ● | ● | · | ● | ○ | ○ | ● | ◐ | ○ | ● | ○ | ○ | ◐ | ◐ |
| Chaboche, Hill48 | ◐ | ● | ○ | · | ● | · | ○ | ● | ◐ | ○ | ● | ○ | ○ | ◐ | ◐ |
| GTN | ◐ | ● | ● | · | ● | · | ○ | ● | ▲ | ○ | ● | · | · | ◐ | ○ |
| Sürünme ve viskoelastisite (tasarımla) | ● | ● | ● | · | ● | · | ● | ● | ▲ | ○ | ● | ● | ● | ● | ● |
| Hiperelastik ve sonlu plastisite | ● | ● | ● | · | ● | ○ | ○ | ● | ▲ | ○ | ● | ○ | ○ | ◐ | ● |
| İlk katman kırılması, CLT | ● | ● | · | · | ● | · | · | · | ▲ | ○ | · | ● | ● | · | ● |
| Katmanlı kabuk | ○ | · | ○ | ○ | ◐ | ○ | ◐ | · | ○ | ○ | · | ○ | ○ | ○ | ◐ |
| Kohezif, delaminasyon | ● | ● | ● | · | ● | · | ● | · | ○ | ◐ | ● | · | · | ● | ● |
| Faz alanı | ● | ● | ● | · | ● | · | ◐ | · | ○ | ○ | ● | · | · | ● | ○ |
| J integrali | ● | · | · | · | ● | · | ● | · | ○ | · | · | · | · | ● | ● |
| Doğrusal burkulma (tasarımla) | ● | · | ● | · | ● | · | ● | · | ▲ | ○ | · | ● | ● | · | ● |
| Yol izleme, limit noktası | ● | · | · | · | ● | · | ○ | · | ▲ | ○ | · | ○ | ○ | · | ● |
| Temas ve sürtünme | ● | · | ● | ● | ● | · | ○ | · | ▲ | ○ | · | ○ | ○ | ● | ● |
| Modal, harmonik, rastgele | ● | · | ● | · | ● | · | ● | ● | ▲ | ○ | · | ● | ● | ● | ○ |
| Homojenleştirme (doğrusal) | ● | · | · | ● | ● | · | ● | · | ▲ | ○ | · | ● | ● | ● | ● |
| FE² | ◐ | ◐ | · | · | ◐ | · | ○ | ○ | ○ | ○ | ◐ | ○ | ○ | ◐ | ◐ |
| Kafes (rijitlik) | ● | · | · | · | ● | · | ● | · | ▲ | ○ | · | ● | ● | · | ○ |

16–19 bütün fizikler için ortaktır: 16 var; 17 testlerde var, tasarımda yok; 18 az; 19 örneklerin çoğunda var.

Tablo elle dolduruldu ve depodaki test adlarına dayanır; WP16-T1 onu test işaretlerinden **üretecek**. Üretilen tablo elle olandan farklı çıkarsa üretilen geçerlidir.

**En çarpıcı sütun 10:** bugün hiç `●` yok, tek `◐` P13.

## 3. Eşik nasıl seçilir

| Sınama türü | Dayanak | Örnek eşik |
|---|---|---|
| Özdeşlik (dönme, izdüşüm, enerji eşleniği) | κ(A)·ε | 1e-12 göreli, κ büyükse κε·10 |
| Teğet, sonlu farkla | kesme + yuvarlama: ε^(2/3) (merkezi) | 1e-7 – 1e-6 |
| Ağ yakınsaması | mertebe | ölçülen ≥ beklenen − 0,2 |
| Alan problemi, referansla | son iki ağın farkı | farkın 3 katı |
| Bağımsız kod, aynı adım | iki kodun yerel toleransı | toleransın 10 katı |
| Bağımsız kod, farklı ağ | iki ayrıklaştırma hatasının toplamı | hesaplanır, yazılır |
| Taylor artığı | eğim | 1,9–2,1 |
| Deney | u_val | eşik değil, rapor: E, u_val, E/u_val |

`_anchors.py` içindeki `rounding()` yalnız yuvarlama satırı içindir; ayrıklaştırma hatasını gevşetmek için kullanılmaz.

## 4. Ön kayıt ile sonradan yapılanın ayrımı

| Tür | Tanım | Raporda |
|---|---|---|
| Ön kayıtlı | ölçüt koşudan önce commit edildi | ana sonuç |
| Ön kayıtlı, sapmalı | yöntem değişti; sapma ve nedeni yazıldı | ana sonuç + sapma satırı |
| Sonradan (post hoc) | ölçüt sonuç görülünce yazıldı | ayrı bölüm, "sonradan" etiketi |
| Keşif | ölçüt yok | yalnız gözlem |

Bu paketin **bütün** prototipleri keşif ya da sonradan sınıfındadır. İçlerinde ön kayıtlı olan yok. P08, P13, P17 ve P20'nin ön kayıtlı tekrarı ilgili işin ilk adımıdır.

## 5. Deneyle karşılaştırma raporunun zorunlu satırları

```text
büyüklük, koşullar            açık delik dayanımı, d = 6 mm, w/d = 6, oda sıcaklığı
tahmin S, u_num, u_input      431,7 MPa; 0,1 MPa; NOT RECORDED (tokluk belirsizliği yok)
ölçüm D, n, saçılım, u_D      438,7 MPa; 5; 25,3 MPa; 11,3 MPa
E = S − D                     −7,0 MPa (−1,6 %)
u_val, E/u_val                hesaplanamadı
rol, ön kayıt                 doğrulama; ön kayıt YOK
ayarlanan parametre           yok
modelin bu yükte sınırı       delaminasyon yok; ±45 liflerinin kırıldığı varsayıldı (sonradan eklendi)
sonuç sözcüğü                 karşılaştırıldı
```

## 6. CI düzeni

| İş | İçerik | Ne zaman |
|---|---|---|
| hızlı | bugünkü hızlı paket + uygunluk takımı | her itme |
| yavaş | bugünkü yavaş paket, parçalara bölünmüş | gece |
| işlemci yolları | hızlı paket, üç yol | haftalık |
| dış kodlar | NEML, scikit-fem; varsa CalculiX | haftalık |
| tasarım saçılımı | altı temsilci örnek × üç yol × beş bozucu | sürüm öncesi |
| başarım | on darboğaz, oran | haftalık |
| kanıt | YKN `check`, katalog bütünlüğü | her itme |

`backends` işinin üç haftadır kırmızı olması, haftalık işlerin izlenmediğini gösteriyor: kırmızı kalan haftalık iş, bir sonraki kilometre taşı kapısını kapatır.
