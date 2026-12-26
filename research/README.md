# Araştırma hatları

Bu klasör, kütüphanenin üstünde kurulan üç araştırma hattının iddialarını, ispatlarını, deney protokollerini ve sonuçlarını tutar. Kod `src/toporlogy` altındadır ve her dilimi önce kaydedilmiş, sonra koşulmuştur (`docs/foundations/prereg/RB1` … `RB5`). Buradaki deneyler ise başka bir soruyu sorar: yöntem işe yarıyor mu? İspat ve sonuç dosyaları, makaleye dönüşecekleri için İngilizcedir.

| Hat | Soru | Durum (26 Aralık 2026) | Karar |
|---|---|---|---|
| [1. Hata sınırlı bant boşluğu](01_certified_band_gaps/README.md) | Bir hücrenin bant boşluğu bütün yönler ve ortamın kendisi için kanıtlanabilir mi; tasarım bu kanıtla yapılabilir mi? | teori, kod, yedi deney | **askıda**: yenilik kapısı kapalı, tasarımdaki kazanç küçük (E4) |
| [2. Hata sınırlı rezonans tepesi](02_certified_peaks/README.md) | Bir parçanın bir frekans bandındaki en büyük tepkisi, ağ hatası dahil kanıtlanabilir mi? | teori ve kod (RB3–RB5), ilk deney (P1); bu sınırla tasarım yok | **öne alındı**; sıradaki iş yenilik araması |
| [3. Kusurlara dayanıklı göçme](03_imperfect_collapse/README.md) | Göçme olasılığı doğrudan küçültülebilir mi? | yalnız DY21'in temeli | bekliyor; kapı belgesi yazıldı |

## Birinci hattı değiştiren iki bulgu

**Önceki iş.** Elastik ortamda bütün dalga vektörleri için kanıtlanmış bant boşluğu artık var. GitHub'daki OpenRSI-Foundation/physics-commons deposu 14 Aralık 2026'dan beri üç boyutlu, sürekli ortam için böyle boşluklar yayımlıyor; 23 Aralık'taki değer epoksi ve tungsten karbür için %44,48. Yalnız arama sonuçlarındaki birkaç satırı gördüm, depoyu okuyamadım. Bu yüzden:

* "İlk kez kanıtlandı" denemez.
* Kalan adaylar (iki yönlü ve düzgün dalgalar için dördüncü mertebe sınır, toleransla yavaş büyüyen kanıt maliyeti, sınırın kendisini büyüten tasarım) o depo okunmadan yeni sayılmaz.
* Hat 2 için aynı arama yapılmadı.

**E4.** Sınırın kendisini büyüten tasarım, ağa bakarak yapılana göre 12 durumun 7'sinde daha dar, 2'sinde aynı, 3'ünde daha geniş bir kanıtlı boşluk verdi. Kritik dalga vektörleri tasarımı dürüst yapıyor: kenarlara bakan tasarım 12 durumun 7'sinde fazla vaat ediyor (en çok 0,11), kritik vektörle yapılan hiçbirinde. Ama kazandırdığı boşluk ortancada yalnız 0,008. İncelemenin "doğrulamayı optimizasyonun içine almak" önerisi bu yüzden makalenin taşıyıcısı olamıyor; en ucuz doğru yol, kritik vektörle tasarlayıp sonda kanıtlamak.

## İki hattın bu turda gösterdiği

* **Hat 1:** kanıt ucuz (yalnız eğime bakan sınamanın 148'de biri), üç boyutta da çalışıyor ve bütün yönleri kapsıyor; tasarımdaki getirisi küçük (E1, E4, E6, [sonuçlar](01_certified_band_gaps/RESULTS.md)).
* **Hat 2:** DY14'ün sessiz tasarımı kendi ağında ikinci rezonansını bandın %5 üstünde gösteriyordu; parçada bu rezonans **bandın içinde** (P1, [sonuçlar](02_certified_peaks/RESULTS.md)). Aynı deney sınırın zayıf yerini de gösterdi: hemen hiç uyarılmayan bir modda ince ağların gösterdiği değerin üç katını kanıtlayabiliyor.

## Kapılar

Bir hat için makale yazmaya ancak şu dört kapı geçilince başlanır. Her hattın README dosyasında hangisinin açık olduğu yazar.

1. **Önceki işler.** `PRIOR_ART.md` içinde ▲ ile işaretli kaynakların tamamı okundu, iddialar onlara göre yazıldı.
2. **Doğruluk.** İspat ikinci bir kişi tarafından okundu; sayılar bağımsız bir kodla ya da kapalı formla karşılaştırıldı.
3. **Değer.** Protokoldeki deneyler yöntemin bir şeyi değiştirdiğini gösterdi: daha iyi tasarım, daha ucuz kanıt ya da yanlış bir sonucun yakalanması.
4. **Dürüst sınır.** Kanıtın neyi kapsamadığı (yuvarlama, sönüm, üretim) makalede yazılı.

## Kurallar

* Deneyin sorusu, beklentisi ve onu çürütecek sonuç koşudan önce `PROTOCOL.md` dosyasına yazılır. Tutmayan beklenti silinmez, `RESULTS.md` içinde tutmadı diye kalır.
* Okunmamış kaynak okunmuş gibi gösterilmez; ne kadarının okunduğu yanında yazar.
* "Kanıt" sözcüğü burada kesin aritmetik demek değildir: eşitsizlikler ispatlı, hesap çift duyarlıklıdır ve pay bırakır, aralık aritmetiği yoktur.

## İnceleme metnindeki üç düzeltme

Hatların çıkış noktası olan inceleme metni genel yönde haklıydı. Üç yeri değişti:

* *"İkinci mertebe sınır 13,8 kat ucuz"*: aynı işi yapan yeni sınama, aynı bağıl toleransta ondan da az çözüm istiyor. Yalnız eğimi bilen sınama ile fark %1 toleransta 148 kattır (E1).
* *"Bant boşluğu %38,7–42,7"*: bu sınırlar hücrenin ağı içindi, ortamın kendisi için değil. RB1 ağ hatasını da sınırlar.
* *"Sonlu eleman hatası ayrıca incelenmeli"*: artık ayrı bir inceleme değil, kanıtın parçası.
