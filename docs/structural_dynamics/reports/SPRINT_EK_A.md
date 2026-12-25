# Sprint raporu: EK paketi ve Sprint A (DY1–DY6, DY8, DY9)

Tarih: 2026-12-25. Dal: `feat/structural-dynamics`. Ayrıntı ve bütün sayılar: `docs/foundations/prereg/DY*.md`; ilk ve son koşu kütükleri: `docs/olcumler/dy*_kosu.txt`.

**1. Hangi yeni fiziksel problemler çözülebiliyor?**
- Kütle, ağırlık merkezi, atalet tensörü, asal eksenler: kapalı yüzey, ızgara, genel ağ, kabuk, montaj ve tasarım yoğunluğu için; eksen belirsizliği, balans ve yatak kuvvetleriyle.
- Rijit cismin serbest dönmesi kapalı biçimde (yönelim dahil), torklu dönme, spin kararlılığı, yerçekimi gradyanı librasyonu.
- Esnek cismin doğrusal ve açısal momentumu, ortalama eksenleri; mesnetsiz (uçuştaki) cismin elastostatiği ve bununla topoloji optimizasyonu (`free_body`).
- Karesel özdeğer problemi (sönüm, jiroskopik, sirkülatör, tekil matris).
- Altı yönde etkin kütle, yerelleşme, ön gerilmeli titreşim, taşınan rijit cisim, yer yayları; bir modun hareketine bağlı tasarım (`tracked_frequency`).

**2. Hangi mevcut yöntemlerin doğruluğu veya güvenilirliği arttı?**
- Özdeğer çözücü tekrarlı modun kopyasını atlayabiliyordu (900 durumun 2'si), burkulma çözücüsü de (210'un 11'i). Şimdi ikisinde de 0 ve frekans sayısı Sylvester yasasıyla sayılabiliyor.
- Tabandan sarsılan yapının yükünde bir eleman sırasının ataleti eksikti; ilk mod payı 2, 4, 8 elemanlı derinlikte %1,68, %0,82, %0,40 fazlaydı. Şimdi kirişle fark −%0,014 ile −%0,018.
- İki altuzay arasındaki açı 1e-8'in altında görünmüyordu; şimdi 1e-15.

**3. Matematiksel katkı nedir?** Ayrılma eğrisinin yanında basamak kaybetmeyen serbest dönme çözümü (1−m taşınıyor); kütlesiz serbestlikte de geçerli özdeğer sınırları (ters biçim); küme türevleri için eşlenik formül; izlenen frekansın harmonik ortalama olarak yazılması (özdeğer çözümü istemiyor). İlki ve sonuncusu dışında bilinen araçların bir araya getirilmesi.

**4. Üretim koduna giren yöntemler:** `core/mass_properties`, `core/rigid_motion`, `fem/body_motion`, `fem/free_body`, `fem/modal_analysis`, `solvers/eigen_count`, `solvers/polynomial_eigen`, `solvers/eigen_derivatives`, `solvers/mode_identity`, `TrackedFrequency`; çalışma dosyasında `free_body`, `modal_report`, `mass_properties`, `tracked_frequency`.

**5. Bağımsız referanslarla hata:** çokyüzlü 1,1e-15; serbest dönme DOP853 ile 4,3e-10; Montgomery açısı 5e-15; 20 000 adımda momentum 4,9e-14; bisiklet kıyası 44 özdeğer 8,6e-13; NAFEMS FV32 (Q9) en çok %0,007; kiriş +%0,0016; plaka %1,04; türevler 6,9e-14 (sınırlı sistem).

**6. Hangi testler başarısız oldu?** İlk koşularda 105 testin 28'i. Bunlardan beş gerçek kusur çıktı ve onarıldı (DY2'de ayrılma eğrisi, DY4'te kaymaya bitişik eşit değerler ve reddedilmeyen sayım, DY8'de kütlesiz bilinmeyenler ve örtüşen aralıklar); iki tanım kötüydü ve değiştirildi (DM10 eğim açısı, DI5 aritmetik ortalama); kalanı sınır ya da test hatasıydı. Tutmayan önkayıt sınırları "missed as registered" diye duruyor.

**7. Deneyle doğrulanan sonuç:** yok. ED1 plakası için kör tahmin yazıldı (76,6; 110,5; 143,6; 195,1; 203,2; 335,4 Hz). **NOT VERIFIED.**

**8. Performans:** özdeğer çözümü %9 ile %34 daha uzun (eksik mod denetiminin bedeli; anahtarı yok). Serbest dönmede kapalı çözüm adımlamadan hızlı. 336 bilinmeyenli karesel problem 77 s'den 6 s'ye (aynı dilim içinde).

**9. Mevcut kodda bulunan hatalar:** F1, F2, F4, F7 (onarıldı); F6 (sırayla mod optimizasyonu, seçenek eklendi). F3 eksiklikti.

**10. Makale potansiyeli:** sayılmış modlar ve optimizasyonda sırayla izlemenin salınımı (%63 ve %87'ye karşı %0,2) tek küçük örnekle gösterildi; yayımlanacak bir iddia için sistemli karşılaştırma gerekir.

**11. Henüz gösterilmeyen:** izlenen frekansın daha iyi tasarım verdiği (0/1 tasarımlarda fark %0–2); özdeğer çözücülerinin karşılaştırması (DY7 yapılmadı); 1e5'in üstünde bilinmeyenle davranış.

**12. Sonraki kritik iş:** sönüm ve frekans yanıtı (Sprint B).
