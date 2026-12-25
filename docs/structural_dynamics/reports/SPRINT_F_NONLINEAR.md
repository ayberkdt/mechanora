# Rapor: genliğe bağlı titreşim (DY18, WP04 bölüm 4.2)

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY18_nonlinear_vibration.md`.

**1. Yeni problemler:** büyük genlikte frekans yanıtı eğrileri, dönüş noktalarıyla (aynı frekansta iki kararlı hareket); hareketin kararlılığı; alt ve üst harmonik rezonans; periyot katlanması; serbest titreşim frekansının genlikle değişimi; ince parçaların büyük yer değiştirmesi az bilinmeyenle; bir kemerin ani yükte göçmesi.

**2. Artan güvenilirlik:** doğrusal frekans yanıtının nerede bittiği artık hesaplanabiliyor. İki ucu tutulu kirişte doğrusal tepe bir kalınlık ise gerçek tepe 0,848 kalınlık ve 1,177 kat yüksek frekanstadır; onda bir kalınlığın altında doğrusal yanıt %0,3 doğrudur.

**3. Matematiksel katkı:** St. Venant–Kirchhoff katısının modlar ve statik türevleri üzerindeki enerjisi tam bir dördüncü derece polinomdur; katsayılar elemanlardan doğrudan toplanır, örnekleme ya da uydurma yoktur. Bilinen kuramın ağ düzeyinde ve sınanmış biçimi.

**4. Üretime giren:** `solvers/periodic`, `solvers/sudden_load`, `fem/cubic_model`. YAML adımı yok; Python'dan kullanılır.

**5. Referans hatası:** kapalı eliptik çözüm 3,9e-12 (sertleşen, 15 harmonik); atış yöntemi 7,9e-12, Floquet çarpanları 2,0e-10; Mathieu kararlılık haritasında 24 noktanın 24'ü; mafsallı kirişin üç genlikteki frekansı 9e-9; polinom 1e-15; enerji ölçütüyle ani yük 1e-7.

**6. Başarısız testler:** 11 kontrolün 6'sı ilk koşuda. İkisi modül kusuru: eğri ağda dinlenme rijitliği başka bir integrasyonla kuruluyordu (2,7e-4); ani yükte eşiğin aşılıp aşılmadığı yanlış yerden okunuyordu. **Tutmayan sınır:** yumuşayan yayda 15 harmonikle 4,8e-9 (istenen 1e-9); 21 harmonikle 2,6e-12.

**7. Deneyle doğrulanan:** yok.

**8. Performans (aynı doğrulukta):** kemerin statik eğrisi 90 bilinmeyen yerine 9 ile, sınır noktasına yakın %0,006 farkla. Süre karşılaştırması ölçülmedi.

**9. Bulunan hatalar:** mevcut kodda yok.

**10. Makale potansiyeli:** statik türevler olmadan sertleşmenin 2,3–2,8 kat fazla çıkması bilinen bir olgudur; yeni değil. Ani yük sınırının az boyutlu modelle bulunması karşılaştırma literatürüyle birlikte bir nota yeter, makaleye yetmez.

**11. Gösterilmeyen:** temasla titreşim, plastik titreşim, enerji–momentum koruyan integratör, doğrusal olmayan dinamik tasarım (4.3), kabuk ve plaka elemanları (yalnız katı), dayanıklılık.

**12. Sonraki kritik iş:** yorulma (WP07) — yapıldı, [rapor](WP07_FATIGUE.md).
