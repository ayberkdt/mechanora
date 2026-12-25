# Sprint raporu: Sprint D'nin doğrusal bölümü (DY14), bant için tasarım

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY14_band_design.md`.

**1. Yeni problemler:** bir bandın tamamı için en küçük tepe, karesel ortalama, gerilme ve "bu bantta doğal frekans olmasın" kısıtı; çalışma dosyasında `band_peak`, `band_rms`, `band_stress`, `excluded_band` ve `frequency_response` adımı.

**2. Artan güvenilirlik:** listedeki frekanslara göre tasarımda iyileştirici rezonansı iki frekansın arasına saklayabiliyordu; bu yanıtlar bandı görüyor.

**3. Matematiksel katkı:** tepe türevi için yerin değerden Q kat iyi bilinmesi gerektiği (altın oran araması 1,8e-5, analitik eğimin kökü 1,5e-9 hata veriyor); türevin bütün frekanslar üzerinde küçük bir matrisle toplanması.

**4. Üretime giren:** `optimization/band.py`.

**5. Referans hatası:** türevler 1,5e-9; tepeler kanıtlı aralık içinde 1,8e-8; karesel ortalama 2,4e-13.

**6. Başarısız testler:** 8 kontrolün 5'i ilk koşuda. İki kod onarımı, bir tanım değişikliği (kareli yasak bant ortada türevsizdi), iki anlamsız deney düzeni (yüksüz uç, titreşen boşluk).

**7. Deneyle doğrulanan:** yok.

**8. Performans:** türev, ek tam çözüm istemiyor; her yük için altı gerçel çözüm.

**9. Bulunan hatalar:** boşluk rijitliği 1e-9 iken yüzen ince parçalar sahte mod veriyor; `emin_ratio` 1e-3 gerekiyor (belgelendi).

**10. Makale potansiyeli:** "en yüksek ilk frekans" ile "en küçük tepe"nin karşılaştırması: eşit hacimde uç ivmesi 46,5'e karşı 0,232 (200 kat), statik uygunluk 135'e karşı 478. Tek örnek ve bant bilerek seçildi.

**11. Gösterilmeyen:** üç boyutlu ve çok yüklü durumda aynı kazanç; belirsizlik altında sağlamlık; üretilmiş parçada ölçüm.

**12. Sonraki kritik iş:** zaman alanı ve rastgele titreşim (Sprint C).
