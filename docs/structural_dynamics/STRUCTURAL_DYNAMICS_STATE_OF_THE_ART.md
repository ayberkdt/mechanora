# Yöntemler ve kaynaklar

**Okuma etiketi.** [K] kaynağın belirtilen bölümü bu programda okundu · [Ö] yalnız özet, içindekiler ya da arama özeti görüldü · [G] genel bilgi, bellekten; kodda kullanılan her biçim ayrıca türetilir ya da bağımsız sınanır. Okunmamış bir kaynağa formül atfedilmez.

## 1. Özdeğer problemleri

| Konu | Yerleşik yöntem | Karar | Kaynak |
|:---|:---|:---|:---|
| Simetrik K φ = λ M φ, büyük ve seyrek | ötelenmiş tersle Lanczos; sayım için LDLᵀ ataleti; bandı dilimleme | ARPACK kalır, üstüne sönümlenmiş ikinci geçiş ve sayım konur | Grimes, Lewis, Simon 1994 [G] |
| Karesel problem, yoğun | ikinci yoldaş biçim, Fan–Lin–Van Dooren ölçeği, sıfır ve sonsuz özdeğerlerin QR ile ayrılması | aynı yapı, kendi yazımımız | Hammarling, Munro, Tisseur 2013, [MIMS 2011.86](https://eprints.maths.manchester.ac.uk/2061/01/covered/MIMS_ep2011_86.pdf) [K: algoritma, ölçek, hata tanımları]; Drmač, Šain Glibić 2019, [arXiv 1904.05418](https://arxiv.org/abs/1904.05418) [Ö] |
| Karesel problem, seyrek | doğrusallaştırılmış Arnoldi, yalnız Q(σ) çarpanı | aynı; sonra Newton ile iyileştirme | Tisseur, Meerbergen 2001 [G] |
| Hata ölçüsü | geriye dönük hata ve koşul sayısı, polinom katsayılarıyla | aynı | Tisseur 2000 [G], tanımlar MIMS 2011.86 içinde [K] |
| Özdeğer sınırı | artık sınırı, Kato–Temple; aralık sayımla kanıtlanır | aynı | [G], DY4'te türetildi |
| Özvektör türevi | Nelson; kenarlanmış sistem; küme için altuzay türevi | kenarlanmış sistem: tekrarlı özdeğerde de iyi koşullu | Nelson 1976 [G] |

## 2. Mod kimliği

| Konu | Yöntem | Karar | Kaynak |
|:---|:---|:---|:---|
| Eşleme | MAC ve atama problemi | var; küme altuzayı ve enerji ağırlıklı MAC eklenir | [G] |
| Kesişme mi, sapma mı | κ = φ_kᵀ(K′ − λM′)φ_i; bağlaşım bölümü (CSQ), bağımlılık çarpanı (MDF), sapma indisi | aynı tanımlar | du Bois, Lieven, Adhikari 2009, [IMAC bildirisi](https://userweb.eng.gla.ac.uk/sondipon.adhikari/fulltext/conference/ftc55.pdf) [K: tanımlar ve iki serbestlikli örnek]; 2011 makalesi [Ö] |

## 3. Frekans alanı

| Konu | Yöntem | Karar | Kaynak |
|:---|:---|:---|:---|
| Banttaki en büyük kazanç | H∞ normu: seviye kümesinin sanal eksendeki özdeğerleri; karesel yakınsar | ikinci mertebe sisteme doğrudan uygulanır, banda sınırlanır | Boyd, Balakrishnan, Kabamba 1989 [Ö]; Bruinsma, Steinbuch 1990 [G]; Benner, Mitchell 2018, [arXiv 1707.02497](https://arxiv.org/abs/1707.02497) [Ö] |
| Uyarlamalı tarama | açgözlü indirgenmiş taban ve artık; AAA oransal yaklaşım | ikisi sınanır, biri kalır | Nakatsukasa, Sète, Trefethen 2018 [G] |
| Modal kesme | durağan artık (mode acceleration) | var; hesaplanabilir hata sınırı eklenir | [G], DY11'de türetilir |
| Sönüm | oransal, modal, oransal olmayan, viskoelastik iç değişken | iç değişken: karmaşık modülle **tam** eşdeğer doğrusal sistem | [G] |

## 4. Kütle, atalet, dönme

| Konu | Yöntem | Karar | Kaynak |
|:---|:---|:---|:---|
| Gerçekleştirilebilirlik | sözde atalet matrisi [[Σ, h], [hᵀ, m]] ⪰ 0 | aynı | Wensing, Kim, Slotine 2018, [arXiv 1701.04395](https://arxiv.org/pdf/1701.04395) [K: Tanım 7 ve Σ = ½ iz(I)·1 − I bağıntısı] |
| Çokyüzlünün ataleti | işaretli dörtyüzlüler, kapalı biçim | aynı; yerel merkeze göre toplanır | [G], türetildi |
| Serbest dönme | Jacobi eliptik fonksiyonları | referans çözüm | Landau, Lifshitz, Mekanik §37 [G], türevle sınanır |
| İntegratör | ayrılma (splitting), ayrık Moser–Veselov, Lie grubu Runge–Kutta | üçü karşılaştırılır | Lee, Leok, McClamroch 2007 [G] |

## 5. Zaman, rastgele titreşim, yorulma

| Konu | Yöntem | Karar | Kaynak |
|:---|:---|:---|:---|
| Zaman integrasyonu | genelleştirilmiş-α; Newmark ve HHT onun özel hâlleri | tek aile, tek parametre ρ∞ | Chung, Hulbert 1993 [G] |
| Çok eksenli rastgele | S_yy = H S_aa Hᴴ; Lyapunov ile kapalı kovaryans | ikisi birbirini sınar | [G] |
| Spektral yorulma | Dirlik (var), Tovo–Benasciutti | DY17+ | [G] |

## 5b. Kanıtlı sınırlar (RB1–RB5)

| Konu | Yöntem | Karar | Kaynak |
|:---|:---|:---|:---|
| Sürekli ortamın bantları | piksel başına eşitsizlik ve sayım; tümleyen enerjili eleman | burada türetildi | en yakın akrabalar [PRIOR_ART](../../research/01_certified_band_gaps/PRIOR_ART.md): Hoang, Plum, Wieners 2009 (özetten); Carstensen, Ern, Puttkammer 2021 (yalnız özet); physics-commons PC-90051, Aralık 2026 (arama sonucundaki satırlar) |
| Parçanın banttaki tepkisi | iki yönlü çözüm, bilinmeyen ağırlıklar üzerinde doğrusal program | burada türetildi | literatür araması **yapılmadı** ([hat 2](../../research/02_certified_peaks/README.md)) |

## 6. Standart ve el kitapları

| Belge | Sürüm | Kapsam | Okunan |
|:---|:---|:---|:---|
| ECSS-E-HB-32-26A | 19 Şubat 2013; CEN/TR 17603-32-26:2022 olarak da yayımlandı | uzay aracı mekanik yük çözümlemesi; **tavsiye** niteliğinde el kitabı | [tanıtım sayfası](https://ecss.nl/hbstms/ecss-e-hb-32-26a-spacecraft-mechanical-loads-analysis-handbook/) ve içindekiler [Ö] |
| NASA-HDBK-7005 | 13 Mart 2001; NASA-STD-5002B metni "7005A" sürümüne gönderme yapıyor | dinamik çevre ölçütleri | kapak ve önsöz [Ö] |
| NASA-STD-5002B | 10 Mart 2026 | uzay aracı ve yük için yük çözümlemesi gerekleri | değişiklik listesi [Ö]: test ve analiz modlarının çapraz dikliği, test kütlesi ve ağırlık merkezi raporu isteniyor |

Seviye (g²/Hz, SRS) bu belgelerden alınmadı; kod varsayılan bir tayf içermez.

## 7. Bağımsız kodlar

scikit-fem 12 (kütle, rijitlik), pyfe3d 0.12.3 (kabuk frekansı), SciPy (yoğun QZ, DOP853), mpmath (yüksek basamak). SLEPc, FEniCSx, CalculiX ve Code_Aster bu ortamda kurulu değil; onlarla karşılaştırma **NOT VERIFIED**. Abaqus yalnız belgesinde basılmış sayılarla ([FV32](https://docs.software.vt.edu/abaqusv2023/English/SIMACAEBMKRefMap/simabmk-c-fv32.htm)).
