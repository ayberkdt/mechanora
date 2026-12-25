# Rapor: burkulma sonrası, kusur ve taşınan yük (DY21, WP09)

Tarih: 2026-12-25. Ayrıntı: `docs/foundations/prereg/DY21_imperfections.md`.

**1. Yeni problemler:** bir yapının kusura duyarlı olup olmadığı; birden çok modun birlikte ne yaptığı; verilen büyüklükte en kötü biçim; rastgele ya da birkaç noktada ölçülmüş biçimle yükün dağılımı; en büyük yükün genişliklere ve biçime göre türevi; taşınan yüke göre tasarım.

**2. Artan güvenilirlik:** burkulma öncesi eğilme hesaba giriyor (yükü tepeden alan kemer burkulmadan önce yüksekliğinin dörtte biri kadar çöküyor). Limit noktası olan yapıda (L çerçeve) katsayı vermek yerine reddediliyor. Yolu yana doğru terk eden yapıda en büyük yük verilmiyor.

**3. Matematiksel katkı:** yük, küçük enerjide bir yön daha olarak alınıyor; böylece asimetrik noktalarda ikinci katsayı da tam (terimler atılınca denemede fark %3,4). Kusurun kritik yükü değiştiren kısmı (κ) ile rastgele biçimlerde küçük enerjinin hatası 7,6e-3'ten 6,6e-4'e iniyor. Hepsi burada türetildi; **literatür taranmadı, yenilik iddiası yok** (arXiv 2505.09373 aynı katsayıları kafes ve çerçeve tasarımında kısıt olarak kullanıyor; yalnız özeti ve girişi görüldü).

**4. Üretime giren:** `fem/koiter` (`critical_state`, `PostBuckling`, `shape_fields`), `fem/imperfect` (`ImperfectStructure`, `LimitPoint`). Yalnız Python arayüzü; YAML yanıtı yok.

**5. Referans hatası:** Euler yükü ve elastika katsayısı, inceliğin karesiyle azalan fark, ekstrapolasyonla 9e-7 ve 4e-5; kapalı biçimi bilinen yol 6e-11; iki katsayı tam çözümün dalına göre 1,8e-5 ve 5,4e-5; üçgen çerçevenin çift modu kiriş kuramının 1,00003 katı; L çerçeve 1,0022 katı; türevler 1e-8.

**6. Başarısız testler:** 11 kontrolün 6'sı ilk koşuda. Dördü modüllerde kusurdu (aşağıda), biri kaba ağdı (birleşimlerde %2,2), biri tutmayan bir sınırdı: en kötü biçim ile mod arasındaki açı narinlik 40'ta istenen 1e-5 yerine 3,2e-5 ve narinliğin karesiyle azalıyor. İki kontrol (geri dönen yol, uzayda kolon) sonradan eklendi ve öyle işaretli.

**7. Deneyle doğrulanan:** yok. **NOT VERIFIED.** Kusurun büyüklüğü ve düzgünlüğü varsayımdır; sonuç bu seçime bağlıdır.

**8. Performans:** 300 serbestlikli kemerde kritik durum ve katsayılar 0,5 s, bir limit noktası 0,3 s, en kötü biçim 0,3 s daha; 4000 rastgele kusur küçük enerjide birkaç saniye, tam çözümle yaklaşık 20 dakika sürerdi (tek limit noktasının süresinden hesap).

**9. Bulunan hatalar:** çift modun yuvarlamayla ayrılan iki kopyası ayrı mod sayılıyordu; iki modlu yolda son adım fazla uzundu (1,5e-3); en büyük yük araması tek başarısız adımda bırakıyordu; kusursuz kolon yanlış iletiyle reddediliyordu. Dördü de düzeltildi.

**10. Makale potansiyeli:** tek başına düşük; yöntem bilinen parçalardan kurulu. İlginç olabilecek sonuç, doğrusal burkulmaya göre tasarımın gerçek yükü artırmaması; bunun için kabuk örneği ve ölçülmüş biçim gerekir.

**11. Gösterilmeyen:** ince kabuk (Demonstrasyon C kabuk istiyor, burada düzlem kemer var); plastiklik; artık gerilme; en kötü biçimin gerçekten bütün biçimlerin en kötüsü olduğu; genişlik yerine kalınlık tasarımı.

**12. Sonraki kritik iş:** ölçümle karşılaştırma (WP15) ve kabuk için aynı türevler.

## Programın sorusu

*İdeal geometrinin doğrusal burkulma özdeğeri yerine, kusurlu yapının göçme kapasitesine göre tasarım yapılabilir mi?* Bu kemer için evet (açıklık 100, yükseklik 10, kalınlık 1, yük tepede, 16 genişlik, eşit hacim; eşit genişlikli kemere göre):

| Tasarım | doğrusal analizin vaat ettiği | kusursuza yakın yapının taşıdığı | en kötü sapmayla (0,1 kalınlık) taşıdığı |
|:---|---:|---:|---:|
| doğrusal burkulma yüküne göre | +%13,1 | −%2,8 | +%0,8 |
| taşınan yüke göre | +%9,6 | +%7,7 | +%8,1 |

Doğrusal analizi büyütmek kemeri burkulmadan önce daha esnek yapıyor; kemer daha çok çöküyor ve kazancı kaybediyor. Bu tek bir yapıdır; genelleme değildir.

## Dalın regresyon koşusu

`f30fe8c`, 25 Aralık 2026, Linux, Python 3.13, iki çekirdek, 8 GB bellek, tek iş parçacığı. Bu commit'ten sonra yalnız `fem/imperfect.py`, onun testi ve belgeler değişti; onlar yeniden koşuldu.

| Küme | Geçen | Beklenen hata | Beklenmeden geçen | Atlanan | Kalan | Koşamayan |
|:---|---:|---:|---:|---:|---:|---:|
| hızlı testler (316 dosya + DY21) | 6400 | 137 | 5 | 75 | 0 | 0 |
| yavaş testler (189) | 149 | 34 | 0 | 4 | 1 | 1 |
| `-m baseline`: saklanan örnek sonuçları (8 örnek) | 8 | – | – | – | 0 | 0 |

* **Kalan:** `test_cell_projection.py::test_ip3_square_cell_with_projection`. Hacim 0,50000378 çıkıyor, sınır 0,5000005. `main` (`e88f961`) aynı ortamda aynı sayıyla kalıyor; bu dalın işi değil, düzeltilmedi.
* **Koşamayan:** `test_fem_rates_investigation.py::test_f4_4b_third_solved_level_when_memory_allows[T4]`, 8 GB belleğe sığmıyor.
* **Atlananlar:** gmsh, CUDA, PARDISO ve `ykn` bu ortamda yok. NEML ile karşılaştırma ayrı bir Python 3.11 ortamında koşuldu: 86 geçti, 1 beklenen hata.
* **Örnekler:** saklanan sonuçlarla en büyük göreli fark 4,9e-10 (izin 1e-6); ortam farklı olduğu için bit bit aynılık aranmıyor.
* **Windows** denenmedi.
* **En eski sürümler, birleştirmeden sonra denendi** (Python 3.11, NumPy 1.26.4, SciPy 1.12.0, torch 2.2.2; yalnız bu programın 21 yeni test dosyası, hızlı testler): 225 testin 12'si kaldı. Yedisi `nonlinear_eigen` içindeki tek bir kusurdandı: SciPy 1.12'nin `sqrtm` fonksiyonu genişletilmiş hassasiyet döndürüyor, NumPy bunu kabul etmiyor; sönümlü kutup, antirezonans, rapor ve bant adımı o sürümlerde çalışmıyordu. Biri `polynomial_eigen` içinde yakınsamayan bir ARPACK koşusuydu; artık daha büyük bir uzayla yineleniyor. Kalan üçü testlerdi: işareti yuvarlama olan bir sıfır (RO6), SciPy sürümüne bağlı bir kontrol (DE2), referans çözücünün kendi saçılımından sıkı bir sınır (DR1, ayrık hareketin yanında 2,4e-9; başlangıcın son basamağı oynatılınca referans kendisi 1,5e-9 oynuyor). Biri de yalnız o ortamda `numba` kurulu olmadığı için kaldı (`post` eki); kurulunca geçiyor. CI en eski sürümleri koşmuyor.
