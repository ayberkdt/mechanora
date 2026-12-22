# Literatür taraması — ısıl, malzeme ve mekanik tasarım (22 Aralık 2026)

`feat/thermal-materials-design` dalı için yapıldı; önceki tarama: [`literatur_2026-11-21.md`](literatur_2026-11-21.md).
"Okundu" metnin kendisine bakıldığını, "kayıt" yalnızca künyenin ya da özetin görüldüğünü, "bellek" hiçbir kaynağa
bakılmadan yazıldığını söyler.

## Uygulananlar

| Konu | Kaynak | Durum | Depodaki karşılığı |
|---|---|---|---|
| Akışta topoloji optimizasyonu | Alexandersen 2022, *A detailed introduction to density-based topology optimisation of fluid flow problems with implementation in MATLAB* ve kodu | okundu | T3; yayımlanan altı tasarım son basamağına kadar aynı |
| Akış, Darcy direnci | Borrvall & Petersson 2003; Gersborg-Hansen, Sigmund & Haber 2005 | kayıt | T3 |
| Isı iletiminde topoloji | Gersborg-Hansen, Bendsøe & Sigmund 2006 | kayıt | T1 |
| Arızaya dayanıklı tasarım | Jansen ve diğ. 2014; Zhou & Fleury 2016 (örtüşmeyen yamalar: çok daha az durum, benzer tasarım) | kayıt | T5 |
| Rastgele titreşim | Miles 1954; Segalman ve diğ. 2000; Preumont & Piéfort 1994; Dirlik 1985 | bellek | T6; Dirlik formülü yağmur akışı sayımı ve ortalama menzil özdeşliğiyle doğrulandı |
| Cıvatalı bağlantı | NASA-STD-5020B (2021, Ocak 2026'da yeniden onaylanmış) | Bölüm 4.4'e kadar okundu | T7; kayma payı burada türetildi, Ek A.10 okunmadı |
| Yüksek hızda dayanım ve kopma | Kay 2003, DOT/FAA/AR-03/57 (Johnson–Cook sabitleri) | okundu | T9 |
| Çok kristalli akma | Taylor 1938; Bishop & Hill 1951 | bellek | T9; ortalama Taylor katsayısı 3,0667 |
| Malzeme verisi | NIST kriyojenik tabloları, MIL-HDBK-5J, CMB-S4 derlemesi | okundu | T2; yedi satır basılı basamak yetersizliğinden çıkarıldı |
| FFT ile homojenleştirme | Ladecký ve diğ. 2023 | bellek, türetildi | T10; doğrudan çözücüyle 4e-15 |
| Yerleşim optimizasyonu | Michell 1904; Dorn ve diğ. 1964; Gilbert & Tyas 2003; Zegard & Paulino 2014 (GRAND) | bellek; sonuncusu kayıt | T11 |

## Bakılan ama uygulanmayanlar

| Konu | Kayıt | Neden şimdi değil |
|---|---|---|
| Eşlenik ısı geçişinde topoloji optimizasyonu derlemesi | IJTS 2026, S1290072926004333 | türbülans ve iki akışkan ayrı çözücüler ister; laminer çekirdek önce |
| İletim + yüzeyden yüzeye ışınım | arXiv 2607.28534 | görüş katsayılarının tasarımla değişmesi gerekir; T8 yalnızca sabit yüzeyler için |
| Hava soğutmalı ısı emiciler | arXiv 2612.24937 | doğal taşınım (Boussinesq) yok |
| Düzey kümesiyle eşlenik ısı geçişi | S1359431125022185 | yoğunluk yöntemi seçildi |
| İki akışkanlı ısı değiştirici | Høghøj ve diğ. 2020 | iki akış alanı ve ayırıcı duvar kısıtı |
| STORX | arXiv 2606.17291 | karşılaştırma için sırada |
| Arızaya dayanıklılıkta yeni yöntemler | s00158-021-02984-2, s00158-021-02969-1, s00158-026-04362-2 | büyük modellerde hasar durumu seçimi için gerekli |
| TPMS mekaniği | s41598-026-35201-5; 10.1080/15397734.2022.2107538; 10.1080/15376494.2024.2340066; arXiv 2506.04028 | dayanım ve ölçümle karşılaştırma T10'un devamı |

## Açık kalan boşluklar, önem sırasıyla

1. **Deneyle karşılaştırma yok.** İlk aday: yayımlanmış bir gyroid basma deneyi (T10) ya da bir titreşim masası testi (T6).
2. Kafeslerde dayanım ve duvar burkulması; ortotropik eleman yasası.
3. Doğal taşınım ve türbülans; iki akışkan.
4. Yüzeyden yüzeye ışınımın tasarımla değişmesi.
5. Büyük üç boyutlu modellerde akış (yinelemeli çözücü) ve arıza durumu seçimi.
6. Cıvatada kaldırma kuvveti ve yorulma.
