# Rapor: dönen yapılar (DY17, WP06 bölüm 6.1 ve EK paketi)

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY17_rotating.md`.

**1. Yeni problemler:** Coriolis terimi, merkezkaç sertleşme ve yumuşama ile hıza bağlı modlar; ileri ve geri girdap; kritik hızlar; dengesizlik yanıtı; duran yataklar (çapraz bağlı ve yöne göre farklı dahil); milin iç sönümüyle kararsızlık; yuvarlak olmayan rotor; **uzayda serbest dönen esnek cismin nütasyonu ve enerji kaybıyla eksenini terk etme hızı**.

**2. Artan güvenilirlik:** `core/rigid_motion` en büyük moment ekseni kuralını yalnız hüküm olarak veriyordu; şimdi zaman sabiti var.

**3. Matematiksel katkı:** girdap frekanslarının sayılması (Hermit dinamik rijitliğin negatif özdeğerleri, iki katı boyutlu gerçel simetrik matriste); kritik hızın burkulma biçiminde özdeğer olarak bulunması. Bilinen kuramın ağ düzeyinde, kanıtlı biçimi.

**4. Üretime giren:** `solvers/gyroscopic`, `fem/rotating`, `campbell` adımı.

**5. Referans hatası:** iki serbestlik dereceli jiroskopik rotor 4,5e-7; dönen kiriş (gerilmeli kuram) 5,5e-5; kritik hız 1e-6'dan iyi; iç sönüm eşiği 2e-5; Hill yöntemi zaman integrasyonuna karşı 7,9e-9; Bryan halkası en çok %0,06; serbest cismin rijit sınırı 5e-9; büyüme hızı kayıp enerjiyle 3,9e-6; 39 sayımda 0 yanlış.

**6. Başarısız testler:** 10 kontrolün 3'ü ilk koşuda; üçü de test hatası (burulmayı eğilmeyle karşılaştırmak, kaba halka ağı). Bir test de ilk hâliyle hiçbir şey göstermiyordu (yatağı hissetmeyen üsler); değiştirildi ve öyle yazıldı.

**7. Deneyle doğrulanan:** yok.

**8. Performans:** ölçülmedi.

**9. Bulunan hatalar:** yok.

**10. Makale potansiyeli:** yuvarlak olmayan rotor ile yöne göre farklı yatağın aynı ağda çözümü; literatür taranmadı.

**11. Gösterilmeyen:** kabuk elemanlar (dönel kütlesi yönlü, reddediliyor), akışkan filmi, hız boyunca mod takibi, farklı hızda dönen parçalar.

**12. Sonraki kritik iş:** genliğe bağlı titreşim (WP04 4.2).
