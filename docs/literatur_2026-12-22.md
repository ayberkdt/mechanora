# toporlogy — ısıl tasarım, malzeme ve mekanik tasarım için literatür taraması (22 Aralık 2026)

`feat/thermal-materials-design` dalındaki on bir dilim bu taramaya dayanır. Dilimlerin kanıtları ve açık noktaları
[`foundations/THERMAL_MATERIALS_DESIGN_STATUS.md`](foundations/THERMAL_MATERIALS_DESIGN_STATUS.md) sayfasındadır. Bir
önceki tarama [`literatur_2026-11-21.md`](literatur_2026-11-21.md) dosyasındadır.

**Etiketler.** **[O]** metin ya da kod okundu. **[K]** yalnızca künye ya da özet görüldü. **[H]** formül bellekten yazıldı,
kaynağa bakılmadı. **[Ö]** sonuç bu dalda ölçüldü.

## 1. Kodda karşılığı olan kaynaklar

| Dilim | Kaynak | Kullanım |
|---|---|---|
| T1 ısı iletimi | Gersborg-Hansen, Bendsøe & Sigmund 2006 [K]; Bruns 2007 ve Alexandersen 2011 [K] | Son iki çalışmanın kayıtlarında geçen, tasarımla değişen yüzeyde taşınım fikri uygulandı. Yüzeyi bulan ağırlık bu depoda seçildi |
| T2 malzeme verisi | NIST kriyojenik malzeme sayfaları, MIL-HDBK-5J tabloları, CMB-S4 derlemesi [O] | 21 malzeme eklendi. Basılı basamakları yetmeyen yedi satır alınmadı |
| T3 akış | Alexandersen 2022, makale ve MATLAB kodu [O]; Borrvall & Petersson 2003, Gersborg-Hansen, Sigmund & Haber 2005 [K] | Yayımlanan altı tasarımın amaç değeri ve yineleme sayısı basılı her basamakta elde edildi [Ö] |
| T5 arızaya dayanıklılık | Jansen ve diğ. 2014; Zhou & Fleury 2016 [K] | Kare yama kaybı modeli ve örtüşmeyen yamalar kullanıldı |
| T6 titreşim | Miles 1954; Segalman ve diğ. 2000; Dirlik 1985 [H] | Dirlik yoğunluğu, benzetilmiş gerilme geçmişlerinde sayılan yağmur akışı çevrimleriyle karşılaştırıldı: hasar farkı en çok %9 [Ö] |
| T7 cıvatalı bağlantı | NASA-STD-5020B, Bölüm 4.4'e kadar [O] | Ön yük aralığı ve emniyet payları standarttan alındı. Kayma payı burada türetildi, standardın kaymayı anlatan A.10 eki okunmadı |
| T8 ısıl bağıntılar | Incropera ve diğ.; Howell ve diğ.; Yovanovich [H] | Her bağıntı bağımsız bir hesapla sınandı. İki bağıntı ön kayıtlı eşiğin dışında kaldı (HT6, HT7) |
| T9 metaller | Kay 2003, DOT/FAA/AR-03/57 [O]; Taylor 1938, Bishop & Hill 1951, Hill 1948 [H] | Ti-6Al-4V ve 2024-T3 için Johnson–Cook sabitleri rapordan alındı. Rastgele yönlenmiş yüzey merkezli kübik metalde ortalama Taylor katsayısı 3,0667 bulundu [Ö] |
| T10 kafesler | Ladecký ve diğ. 2023 [H] | FFT ile ön koşullandırma burada yeniden türetildi. Sonuç doğrudan çözücüden en çok 4e-15 ayrılıyor [Ö] |
| T11 kafes kiriş yerleşimi | Michell 1904; Dorn ve diğ. 1964; Gilbert & Tyas 2003 [H]; Zegard & Paulino 2014 [K] | Doğrusal program ve çubuk ekleme uygulandı. En iyilik her koşuda ikil çözümle kanıtlanıyor |

T4 (sıcaklığı tasarımla değişen termoelastisite) ders kitabı denklemlerinden türetildi ve scikit-fem ile doğrulandı.

## 2. İncelenen ama uygulanmayan çalışmalar

Bu bölümdeki kaynakların hepsi [K] düzeyindedir.

| Konu | Kayıt | Uygulanmama nedeni |
|---|---|---|
| Eşlenik ısı geçişinde topoloji optimizasyonu, derleme | IJTS 2026, S1290072926004333 | Türbülans ve iki akışkan ayrı çözücüler gerektiriyor |
| İletim ile yüzeyden yüzeye ışınım | arXiv 2607.28534 | Görüş katsayılarının tasarımla birlikte değişmesi gerekiyor. T8 yalnızca sabit yüzeyler için yazıldı |
| Hava soğutmalı ısı emici | arXiv 2612.24937 | Akış çözücüsünde kaldırma kuvveti yok |
| Düzey kümesiyle eşlenik ısı geçişi | S1359431125022185 | Depo yoğunluk yöntemi üzerine kurulu |
| İki akışkanlı ısı değiştirici | Høghøj ve diğ. 2020 | İki akış alanı ve bunları ayıran duvar kısıtı gerekiyor |
| STORX | arXiv 2606.17291 | Karşılaştırma yapılmadı |
| Arızaya dayanıklılıkta hasar durumu seçimi | s00158-021-02984-2, s00158-021-02969-1, s00158-026-04362-2 | Küçük modellerde bütün hasar durumları çözülebiliyor |
| Üçlü periyodik minimal yüzeylerin mekaniği | s41598-026-35201-5; 10.1080/15397734.2022.2107538; 10.1080/15376494.2024.2340066; arXiv 2506.04028 | T10 yalnızca rijitliği içeriyor |

## 3. Açık boşluklar

Sıra öneme göredir.

1. Hiçbir dilim deneyle karşılaştırılmadı. İlk aday, yayımlanmış bir gyroid basma deneyi (T10) ya da bir titreşim
   masası deneyidir (T6).
2. Kafeslerin dayanımı ve duvar burkulması hesaplanmıyor. Rijitlik yasası izotropik ortalamayı kullanıyor.
3. Akış laminer ve kararlıdır. Doğal taşınım, türbülans ve ikinci akışkan yok.
4. Parçanın kendi yüzeyleri arasındaki ışınım tasarıma girmiyor.
5. Büyük üç boyutlu modellerde akış için yinelemeli çözücü, arızaya dayanıklılık için hasar durumu seçimi gerekiyor.
6. Cıvatada kaldırma kuvveti, yorulma ve diş sıyırması hesaplanmıyor.
