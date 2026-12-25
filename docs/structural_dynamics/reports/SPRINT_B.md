# Sprint raporu: Sprint B (DY10–DY13), sönüm ve frekans yanıtı

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY10…DY13`.

**1. Yeni problemler:** gevşeyen (viskoelastik), kesirli, viskoz, sabit kayıplı ve yapısal sönüm bir arada; her malzemenin kendi sönümü; FRF ailesi (receptance, mobility, accelerance, empedans, görünür kütle), mesnet hareketi ve noktada verilen hareket; bir banttaki en büyük yanıt kanıtıyla; sönümlü kutuplar, antirezonanslar, yarı güç genişliği.

**2. Artan güvenilirlik:** `HarmonicResponse` yalnız verilen frekansları görüyordu (F5). Artık bant tepesi alt ve üst sınırla bulunuyor. Keskin tepede 100, 1000, 10 000 noktalı tarama tepenin %68, %96, %97'sini gördü.

**3. Matematiksel katkı:** dışarıda bırakılan modların frekans yanıtına etkisi için Cauchy–Schwarz sınırı (sürüş noktasında hatanın 1,02–1,08 katı); aralık üzerinde birinci dereceden kapsama ile bant maksimumu; pasif sönümde indirgenmiş modelin hatası için iki kalıntının çarpımı biçiminde sınır.

**4. Üretime giren:** `core/damping`, `solvers/dynamic_stiffness`, `solvers/enclosure`, `solvers/nonlinear_eigen`, `solvers/reduced_response`, `solvers/rational`, `fem/frequency_response`, `fem/resonance`.

**5. Bağımsız referans hatası:** Kramers–Kronig 1,2e-11; iç değişkenli doğrusal sistemle kutuplar 2,1e-14; enerji dengesi 2,6e-14; kesirli modüllü çubukta mertebe 1,99; bant tepesi, düzey kümesi yöntemiyle 8,6e-7; iki malzemeli konsolun on kutbu 1,7e-13.

**6. Başarısız testler:** ilk koşularda 32 kontrolün 12'si. Gerçek kusurlar: çift kutuplarda rezidü (%6,6 yanlıştı) ve iki başlangıcın aynı vektöre yakınsaması (DY12), onarıldı. Kalanı referans ya da sınır hatası. AAA ile gürültülü veri: %0,1 gürültüde beş moddan ikisi %7 kaçıyor, **sınır tutmadı** ve öyle yazıldı.

**7. Deneyle doğrulanan:** yok.

**8. Performans (aynı doğrulukta):** 20 250 bilinmeyende mod ve küçük model 31,6 s, sonra 1000 frekans 0,007 s; bir tam çözüm 3,2 s. Doğru parçalarla 1e-4'e inmek 100 000'den çok frekans isterdi; küçük model 5, AAA 14 tam çözümle aynı işi görüyor.

**9. Bulunan hatalar:** F5; ayrıca yapısal sönümün nedensel olmadığı durumlar ölçüldü (η = 0,3 dört dekatta hiçbir pasif katıyla %24'ten iyi uyuşmuyor).

**10. Makale potansiyeli:** kanıtlı bant tepesi ve indirgenmiş modelin sınırı birlikte; benzer işlerle karşılaştırma ve literatür taraması yapılmadan yenilik iddiası yok.

**11. Gösterilmeyen:** hiç kaybı olmayan parçada sınır (yok, yalnız kestirim); genlikle değişen sönüm; ölçülmüş FRF'den kestirim.

**12. Sonraki kritik iş:** bunları tasarıma bağlamak (DY14).
