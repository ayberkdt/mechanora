# Rapor: yorulma (DY19, WP07)

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY19_fatigue.md`.

**1. Yeni problemler:** bileşenleri farklı fazda değişen gerilmede yorulma (Findley, Crossland, Sines, Dang Van; Brown–Miller ve Fatemi–Socie parametreleri); çok eksenli rastgele gerilmede en kötü düzlem ve oradaki hasar; verilen bir yük programı için **ömre göre tasarım** (`fatigue` yanıtı).

**2. Artan güvenilirlik:** rastgele titreşimde hasar şimdiye kadar von Mises spektrumundan hesaplanabiliyordu. Sallanan plakada bu yöntem en sıcak elemanda düzlemin hasarının 0,77 katını, başka yerlerde 13 katını veriyor.

**3. Matematiksel katkı:** düzlem momentleri λ_j = aᵀΛ_j a: her düzlemin bütün spektrumu yerine dört küçük matris. Hasar indeksi I = D^{1/k}: yükle birinci dereceden büyür, I ≤ 1 ile D ≤ 1 aynıdır. İkisi de bilinen fikirlerin birleşimidir.

**4. Üretime giren:** `core/critical_plane`, `core/spectral_fatigue`, `optimization/fatigue`; `fatigue` yanıtı, `fatigue_check` adımı, `multi_axis_random` adımında `sn_C`, `sn_k`, `sn_on`.

**5. Referans hatası:** en küçük küre 1,2e-13; ölçütlerin kapalı biçimi 4e-16; bulunan düzlem 800 000 düzlemin en iyisinden iyi; Miner elle 1,3e-15; türev 2,0e-11. Benzetilmiş geçmişte yağmur akışı sayımına karşı: tek tepede 1,00–1,05, düz bantta 0,81–0,94, iki tepede 0,76–0,98.

**6. Başarısız testler:** 10 kontrolün 3'ü ilk koşuda; biri test hatası (720 anlık geçmiş elipsten küçük), biri hem test hatası hem sınır, biri sınır. **Tutmayan iki sınır:** iki tepeli spektrumda k = 5 için 0,845 (istenen 0,85); en kötü düzlemdeki kesmede 0,816. İkisi de Tovo–Benasciutti uydurmasının kendi sapmasıdır ve **güvensiz taraftadır**; strict xfail olarak kütükte duruyor. Dar bant hasarı güvenli taraftadır (en çok %67 fazla).

**7. Deneyle doğrulanan:** yok. Hiçbir ömür ölçümle karşılaştırılmadı: **NOT VERIFIED**.

**8. Performans:** Dirlik formülü artık bütün düzlemler için birlikte hesaplanıyor; hızlanma ölçülmedi.

**9. Bulunan hatalar:** ilk yazımda `fatigue` yanıtı ısıl şekil değiştirmeyi çıkarmıyordu; ısıl fizikler ve büyük yer değiştirme artık kurulurken reddediliyor (bir blok gerilmeyi genlikle ölçekler, ısıl gerilme ölçeklenmez).

**10. Makale potansiyeli:** L parçasında aynı hacimde ömür 5,7 kat (1,16'ya karşı 6,58 program), ama eleman merkezinde ve köşe yarıçapı kadar elemanla. Bunu yayımlamak için ince ağ, ölçülmüş S–N verisi ve deney gerekir.

**11. Gösterilmeyen:** değişken genlikli orantısız yükte sayım, normal ve kesmenin birlikte spektral hasarı, çentik duyarlılığı, dağılım ve güvenilirlik, kompozit yorulması (7.4), çatlak ilerlemesi.

**12. Sonraki kritik iş:** ömür tahmininin ölçümle karşılaştırılması; hesap tarafında periyodik yapıların dalgaları (WP11).
