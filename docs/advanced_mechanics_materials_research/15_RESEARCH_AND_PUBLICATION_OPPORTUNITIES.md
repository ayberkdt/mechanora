# 15 — Araştırma ve yayın olanakları

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

Bu belgedeki "literatür" satırları arama özetlerine dayanır; hiçbir makalenin tam metni okunmadı. Özgünlük iddiası yazılmadan önce ilgili bölümdeki arama yenilenmeli ve en yakın üç makale baştan sona okunmalıdır.

## 1. Dürüst özet

- Depo bugün hâliyle **yeni bir yöntem** içermiyor; iyi bir uygulama ve olağanüstü bir doğrulama disiplini içeriyor. Mevcut bir yöntemin Python'da yazılması tek başına yenilik değildir.
- Programdaki on bir kesişimin çoğu 2025–2026'da kalabalıklaştı. Dördünde (kırılma, çok malzemeli plastisite, sürünme, akma + burkulma) doğrudan rakip var.
- Bu çalışmanın prototipleri iki yeni soru üretti: ani yük düşüşünde ayrık adjointin ters işareti (P17) ve optimizasyon adımının öngörülen kazancını hedef alan ağ uyarlaması (WP11). İkisi de küçük problemde gösterilebilir ve pahalı veri istemez.
- İşlemci yolu saçılımı üzerine yayın fikri bu turda **zayıfladı**: dış pakette dört örnekte etki görülmedi (P16).

| Sıra | Soru | Neden | Özgünlük riski | İlk deney |
|---:|---|---|:---:|---|
| 1 | Kırılma hedefinde olay düzeltmeli adjoint (Bölüm 2.1) | sonuç nicel ve yanlışlanabilir; araçlar depoda | orta | iki çentikli plaka, faz alanı, tek düşüş |
| 2 | Tasarım adımı hedefli uyarlama (2.9) | tek ek çözüm; ucuz | orta | 2-B konsol, uyum ve gerilme |
| 3 | Topoloji optimizasyonunda bildirilen kazançlar saçılımdan büyük mü? (3) | alanın kendisi hakkında | orta–yüksek | 3 paket × 10 problem |
| 4 | ±45 katman lif kırılmasının payı (2.8) | P13 iki sınır arasını açık bıraktı | yüksek | ikinci veri seti |

## 2. On bir kesişim

### 2.1 Kırılma bilinçli topoloji optimizasyonu

| | |
|---|---|
| Var olan çözümler | Yoğunluk tabanlı kırılma TO (Jia, Lopez-Pamies, Zhang), seviye kümesi (Noii 2023; Desai, Allaire, Jouve), gerilme kısıtı ile karşılaştırma (Jia 2025), rastgele alanlı ve türevlenebilir CRAX (arXiv 2611.41498), bellek etkili gradyan (arXiv 2612.19607) [A] |
| Açık problem | Ani yük düşüşünde ayrık adjoint, kopma işinin türevinde bir terimi kaçırıyor. P17'de işaret ters: −0,5 yerine +0,5. Düzgünlük varsayımının geçmediği yazılmış (arXiv 2403.04937 [A]); düzeltilmiş bir adjoint, bakılan on özette görülmedi |
| Yöntem | $dW/dp$ = adjoint + $(F^--F^+)\,d\delta_c/dp$; $d\delta_c/dp$ kritik noktanın sıfır vektöründen tek iç çarpımla (WP09). Düşüş sayısı kadar kritik nokta |
| Gerçekleştirilebilirlik | yüksek: faz alanı, sınırlı sistem ve kritik nokta bulucu depoda |
| Yeni modüller | WP15-T4 olay kuralı, WP15-T1 adjoint, faz alanında kritik nokta |
| Karşılaştırma | düzeltmesiz adjoint; viskoz düzenlileştirme; gradyansız yöntem; gerilme kısıtlı tasarım |
| Doğrulama | kapalı biçimli tek çubuk (P17), sonlu fark (üç adım boyu), bağımsız faz alanı analizi |
| Özgünlük riski | **orta**: sıçrama terimi melez dinamik sistemlerde klasiktir [G]; yenilik onun kırılma TO'sunda gerekliliği ve maliyeti olur |
| Hesaplama bütçesi | ileri çözüm P08'de 71–333 s; kapalı yarılmayla ~60 s varsayılırsa 150 iterasyon × 2 çözüm = 5 saat/tasarım; 3 problem × 5 başlangıç × 3 yol ≈ 225 çekirdek-saat |
| Dergi, konferans | CMAME, IJNME, SMO; WCSMO |

### 2.2 İlerlemeli hasar kısıtlı kompozit tasarım

| | |
|---|---|
| Var olan | Puck tabanlı ilerlemeli hasar + açı değişkeni (SMO 68:128, 2025); hasar + polinom kaosu + optimizasyon (Peng 2026) [A] |
| Açık problem | İlk katman kısıtı ile son dayanım kısıtı **farklı istif** seçiyor mu, fark deney saçılımından büyük mü? |
| Yöntem | İki tasarım aynı kütlede; ikisi de ayrılmış veride kalibre edilmiş hasar modeliyle ve üretim toleransıyla değerlendirilir |
| Gerçekleştirilebilirlik | orta: katmanlı kabuk ve hasar yok |
| Yeni modüller | WP03-T1, T3, T6 |
| Karşılaştırma | ilk katman (Tsai–Wu, LaRC04), nokta gerilmesi, yayımlanmış tasarım |
| Doğrulama | açık delik dizisi, ters boyut etkisi |
| Özgünlük riski | yüksek |
| Bütçe | kabuk 10⁴ serbestlik, hasarlı ileri çözüm ~1–2 dk (tahmin); 200 değerlendirme × 10 durum ≈ 50 saat |
| Dergi | Composite Structures, Composites Part B; ICCM |

### 2.3 Yorulmaya duyarlı çok ölçekli TO

| | |
|---|---|
| Var olan | Mikro yapıda yüksek çevrimli yorulma ve artırılmış Lagrange (arXiv 2602.19662); plastik yorulma, çok malzemeli (arXiv 2502.02052) [A] |
| Açık problem | Homojenleştirilmiş ömür tahmini, kafes düğümündeki gerçek ömrü hangi hücre sayısından sonra tutturuyor? |
| Yöntem | Mikro gerilme yoğunlaştırma tensöründen kritik düzlem hasarı; doğrudan geometriyle hata eğrisi |
| Gerçekleştirilebilirlik | düşük–orta: iki ölçekli gerilme geri kazanımı ve çok eksenli ölçüt gerekir |
| Yeni modüller | WP07-T2, T3; WP08-T1, T5 |
| Karşılaştırma | gerilme kısıtlı tasarım, tek ölçekli tasarım |
| Doğrulama | doğrudan çözüm; AM yorulma verisi **yok** |
| Özgünlük riski | orta; veri eksikliği asıl risk |
| Bütçe | doğrudan geometri 10⁶ serbestlik, GMG ile ~30 s/çözüm; 100 çözüm < 1 saat; tasarım 20–50 saat |
| Dergi | International Journal of Fatigue, SMO |

### 2.4 Mikro yapıya duyarlı yapı optimizasyonu

| | |
|---|---|
| Var olan | JAX tabanlı kristal plastisitesi ve gradyanla mikro yapı tasarımı (arXiv 2606.17390'da anılıyor) [A] |
| Açık problem | Dokuyu tasarım değişkeni yapmanın kazancı, doku ölçüm belirsizliğinden büyük mü? |
| Yöntem | Hill48/Yld2004 katsayısı üzerinden yapı duyarlılığı; ölçülmüş doku saçılımıyla karşılaştırma |
| Gerçekleştirilebilirlik | orta: katsayı hesabı var, malzeme FE'ye bağlı değil |
| Yeni modüller | WP01-T1, WP02-T4, WP05-T1 |
| Karşılaştırma | izotropik tasarım; sabit doku |
| Doğrulama | AM Bench IN625, iki yön |
| Özgünlük riski | orta; olumsuz sonuç olası ve değerli |
| Bütçe | anizotropik plastisite, 10⁴–10⁵ serbestlik; 30–60 saat |
| Dergi | Mechanics of Materials, Materials & Design |

### 2.5 Kafes dayanımı ve burkulması

| | |
|---|---|
| Var olan | Akma + burkulma birlikte, çok ölçekli TO (arXiv 2505.04353); Bloch burkulmalı dolgu (CMAME 2023); uç malzemeler (arXiv 2210.00003); gerilme kısıtlı heterojen kafes ve baskı (Materials & Design 2025) [A] |
| Açık problem | Akma ve burkulmanın yarıştığı yoğunlukta kusur duyarlılığı en yüksek mi, optimizasyon oraya yığılıyor mu? |
| Yöntem | Zarf + kusur örnekleri + doğrudan çözüm; tasarımın yoğunluk dağılımı ile duyarlılık eğrisinin çakışması |
| Gerçekleştirilebilirlik | orta |
| Yeni modüller | WP07-T1–T4 |
| Karşılaştırma | zarfsız (rijitlik) tasarım, arXiv 2505.04353 tipi kısıt |
| Doğrulama | doğrudan geometri; açık basma verisi seçilmedi |
| Özgünlük riski | orta–yüksek |
| Bütçe | tablo üretimi 50–200 saat (ölçülmedi), tasarım 20 saat |
| Dergi | SMO, International Journal of Solids and Structures |

### 2.6 Türevlenebilir kristal plastisitesi

| | |
|---|---|
| Var olan | JAX-CPFEM, JAX-FEM-ANISO (arXiv 2606.17390); doğrudan duyarlılık (LLNL 2026); yarı türevlenebilir yeniden ağ (arXiv 2608.15842) [A] |
| Açık problem | Hangi deney kristal parametrelerini (q, n) tanımlanabilir kılıyor? |
| Yöntem | Profil olabilirliği + D-optimal deney, türevli Taylor modeli |
| Gerçekleştirilebilirlik | düşük–orta |
| Yeni modüller | WP05-T1, WP15-T2, WP14-T4 |
| Karşılaştırma | yalnız çekme verisiyle kalibrasyon |
| Doğrulama | sentetik geri kazanım; IN625 HEDM |
| Özgünlük riski | **yüksek**; türevin kendisi artık yeni değil |
| Bütçe | Taylor 500 tane, 10³ değerlendirme: saatler |
| Dergi | International Journal of Plasticity (zor), Mechanics of Materials |

### 2.7 Termomekanik ömür optimizasyonu

| | |
|---|---|
| Var olan | Isı bağlı Norton sürünmesiyle TO (arXiv 2607.22833, Temmuz 2026) [K, makine özeti]; ısıl-mekanik yorulma kısıtlı TO ve deney (CMAME 2025) [A] |
| Açık problem | Uzun dönem dış değerleme belirsizliği tasarımı değiştiriyor mu, yoksa yalnız kütleyi mi büyütüyor? |
| Yöntem | Sürünme parametrelerinin sonsal dağılımı altında CVaR; mevcut tam adjoint |
| Gerçekleştirilebilirlik | orta–yüksek: `creep_topology` ve risk ölçütü depoda |
| Yeni modüller | WP08-T3, WP14-T3 |
| Karşılaştırma | nominal parametreyle tasarım; arXiv 2607.22833 problemi |
| Doğrulama | ileri çözüm yayımlanmış sayılarla; kopma verisi yok |
| Özgünlük riski | orta |
| Bütçe | 2-B, 20 000 eleman; örnek başına 10 adım; 64 örnek × 100 iterasyon ≈ 30–60 saat (tahmin) |
| Dergi | SMO, International Journal of Mechanical Sciences |

### 2.8 Belirsizlik altında kompozit kırılma tahmini

| | |
|---|---|
| Var olan | NTRS makalesinin hasar modeli (hata −3,7 … +10,5 %) [K]; ölçekli deneyler (Wisnom, Hallett) [A] |
| Açık problem | ±45 katmanların lif kırılma enerjisi laminat tokluğuna ne kadar katılıyor? P13: yalnız 0° lifleri −13 … −21 %, ±45 lifleri de −1,6 … +6,2 % |
| Yöntem | Katılım payı bir parametre; beş çap üstünde sonsal; ikinci laminatta kör tahmin |
| Gerçekleştirilebilirlik | yüksek: P13 koşuyor |
| Yeni modüller | WP14-T1–T3, WP16-T4 |
| Karşılaştırma | nokta gerilmesi, NTRS modeli |
| Doğrulama | Wisnom–Hallett ölçekli seti; ters boyut etkisi |
| Özgünlük riski | **yüksek**: çatlak benzeşimi ve laminat tokluğu ölçümü geniş bir alan |
| Bütçe | koşu başına dakikalar; 10³ değerlendirme vekille ≈ 20 saat |
| Dergi | Composites Part A, Composite Structures; ECCM |

### 2.9 Hedef odaklı uyarlanabilir TO

| | |
|---|---|
| Var olan | Hedef odaklı hata denetimli uyarlanabilir TO (Bruggi ve Verani 2011); gerilme kısıtlı uyarlama (Salazar de Troya ve Tortorelli 2018) [A] |
| Açık problem | Uyumun değil, **optimizasyon adımının öngörülen kazancının** hatası hedef alınabilir mi? |
| Yöntem | $G=\sum v_e\,\partial J/\partial\rho_e$; $Kw=\partial G/\partial u$; göstergenin adım kabulüne bağlanması |
| Gerçekleştirilebilirlik | orta: göstergeler Poisson'da, elastisiteye taşınmalı |
| Yeni modüller | WP11-T2, T4 |
| Karşılaştırma | tekdüze ağ; uyum hedefli; ZZ |
| Doğrulama | etkinlik indeksi; aynı son amaç için toplam serbestlik-çözüm |
| Özgünlük riski | orta: bu biçim için özel arama **yapılmadı** |
| Bütçe | 2-B; 10–20 saat |
| Dergi | SMO, Finite Elements in Analysis and Design, IJNME |

### 2.10 Doğrusal olmayan kararlılık optimizasyonu

| | |
|---|---|
| Var olan | Başlangıç burkulma sonrası katsayısıyla kafes tasarımı (Ferrari ve Sigmund 2025); sürekli ortamda Koiter (SMO 69:155, 2026) [A] |
| Açık problem | Özdeğer kısıtlı tasarımın kusura duyarlılığı, limit yük kısıtlı tasarımınkinden ne kadar fazla? |
| Yöntem | Aynı kütle, aynı kusur ailesi; limit yük türevi tek iç çarpım |
| Gerçekleştirilebilirlik | yüksek: yol izleme ve kusur araçları depoda |
| Yeni modüller | WP09-T2, T3 |
| Karşılaştırma | özdeğer + KS; b katsayısı kısıtı |
| Doğrulama | kapalı biçimli kafes; bağımsız yol izleme |
| Özgünlük riski | orta–yüksek |
| Bütçe | iterasyon başına 15–40 çözüm; 2-B 2·10⁴ serbestlik; 40–80 saat |
| Dergi | SMO, Thin-Walled Structures |

### 2.11 Deneyle yönlendirilen model seçimi

| | |
|---|---|
| Var olan | TO ile numune tasarımı ve Bayesçi deney tasarımı (arXiv 2607.16865); geçmişe bağlı yasalar için bilgi ölçütü (CMAME 2026); ICC (Ricciardi 2024) [A] |
| Açık problem | Hangi **en küçük standart** deney kümesi Voce, Chaboche ve Perzyna'yı ayırır? |
| Yöntem | Bayes çarpanı + D-optimal sıralama; AM Bench'in iki hızı üstünde (düzeltme: dört değil; hız yasalarını ayırmaya yetmez, ek hız gerekir) |
| Gerçekleştirilebilirlik | yüksek: üç yasa ve Uncertis hazır |
| Yeni modüller | WP14-T1–T4 |
| Karşılaştırma | BIC, çapraz doğrulama |
| Doğrulama | ayrılmış hız; sentetik gerçek |
| Özgünlük riski | orta |
| Bütçe | malzeme noktası; < 10 saat |
| Dergi | Mechanics of Materials, International Journal of Solids and Structures |

## 3. On ikinci fikir: bildirilen kazançlar saçılımdan büyük mü?

| | |
|---|---|
| Var olan | Kritik noktalar yakınında duyarlılık (White ve Voronin 2019), karşılaştırma ölçütleri (Sigmund 2022) [A, depo kaydı] |
| Açık problem | Yayınlarda %1–5 diye bildirilen iyileşmeler, aynı problemin yuvarlama ve başlangıç saçılımının üstünde mi? |
| Elimizdeki kanıt | **İşlemci yolu:** toporlogy'de 22 örnekten 2'sinde katının %1'inden fazlası değişiyor; yakınsayan bir örnekte uzun koşuda %10,2 (P12). topoptlab'da 4 örnekte en çok %0,05 (P16). **Başlangıç:** aynı yöntemde beş başlangıç amacı %0,6–3,6, katı elemanların %14–93'ünü değiştiriyor (P21) |
| Ne değişti | İşlemci yolu etkisi ikinci pakette görülmedi; toporlogy'ye özgü olabilir (gerilme AL, izdüşüm sürekliliği). Başlangıç saçılımı ise bildirilen kazançlarla aynı büyüklükte. Soru bu yüzden ayakta, ama ağırlığı başlangıca kaydı. Başlangıç duyarlılığı bilinen bir olgu; yenilik ancak yayımlanmış kazançlarla sayısal karşılaştırmadan gelir |
| Karar eşiği | Dış paketlerin en az birinde yakınsayan bir problemde %1'in üstünde değişim çıkmazsa makale yok; sonuç depo notu olarak kalır |
| Bütçe | 3 paket × 10 problem × 3 yol × 5 bozucu = 450 koşu × ~5 dk ≈ 40 saat |
| Olası sonuç | olumsuz sonuç da kısa bir teknik not olur |

## 4. Durma kuralları

1. Aynı soruyu yanıtlayan bir yayın bulunursa kod yazılmaz; fark tek cümleyle yazılamıyorsa fikir kapanır.
2. İlk deney (tablodaki sütun) olumsuzsa ikinci bir problemle tekrarlanır, sonra kapanır.
3. Bir fikrin en yakın üç makalesi baştan sona okunmadan ön kayıt açılmaz.

## 5. Yayından önce çözülecekler

- **Lisans.** Depo "all rights reserved". JOSS açık lisans ister; hakem de kodu çalıştıramaz. Uncertis ve YKN'nin BSD-3-Clause olması tutarlı bir seçenek gösteriyor; karar kullanıcınındır.
- **Beyan.** Kodun bir bölümü ve bu paket yapay zekâ yardımıyla yazıldı. Dergilerin çoğu bunun açıkça bildirilmesini ister; hedef derginin güncel kuralı başvurudan önce okunmalıdır.
- **Tekrar.** Bir makalenin sayıları, tek komutla ve üç işlemci yolunda yeniden üretilebilmelidir (WP15-T6, WP16-T1).
