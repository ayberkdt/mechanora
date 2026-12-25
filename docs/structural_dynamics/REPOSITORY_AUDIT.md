# Depo denetimi: yapısal dinamik

Denetlenen durum: `main`, `e88f961` (25 Aralık 2026). Genel denetim [önceki programda](../advanced_mechanics_materials_research/01_REPOSITORY_AUDIT.md) yapılmıştı; burada yalnız dinamiğe, özdeğerlere, kütleye ve dönmeye bakıldı.

## 1. Neye bakıldı

| Ölçü | Değer |
|:---|:---|
| Kaynak kod | 82 941 satır, 277 dosya |
| Testler | 6 463 (hızlı 6 267, yavaş 196), önceki programın sayımı |
| Dinamikle ilgili kod | `fem/modal`, `fem/harmonic`, `fem/random_response`, `fem/base_motion`, `fem/dynamics_newmark`, `solvers/eigen`, `core/random_vibration`, `core/shock`, `core/mass_properties`, `optimization/{dynamics, harmonic, transient, mode_tracking, mass_responses}`, `optimization/mesh_responses:MeshModal`, `fem/laminated_shell:modes` |
| Bu denetimde koşulan testler | dinamiğin 12 test dosyası: 135 geçti, 4 beklenen başarısızlık, 2 atlandı (Python 3.13, NumPy 2.5.3, SciPy 1.18.1, torch 2.16, 2 çekirdek) |
| Koşulmayanlar | tam takım bu commit'te yeniden koşulmadı; Windows, CUDA ve gmsh yok |

## 2. Sağlam bulunanlar

- **Özdeğer raporu** (`solvers/eigen.eigen_report`): geriye dönük hata, Rayleigh tutarlılığı, M-diklik ve küme altuzayı var; program WP01'in istediği raporun çekirdeği hazır.
- **Mesnetten uyarım** (`fem/base_motion`): atılan modların durağan payı ek bir şekil olarak taşınıyor; az modla kaplanan yanıt bütün modlarla karşılaştırılmış.
- **Şok spektrumu**: tek serbestlik adımı parçalı doğrusal girdide kesin.
- **Üstel ve logaritma eşlemesi** (`core/tensor`): 50 basamaklı hesapla karşılaştırıldı; 1e-9 ile π − 1e-12 arasında hata en çok 8e-16. Yeniden yazılmayacak.
- **Türevler**: basit özdeğerin ve kümenin simetrik fonksiyonlarının türevi doğru kurulmuş; tek tek tekrarlı özdeğer için uyarı var.

## 3. Bulunan hatalar

| No | Bulgu | Kanıt | Önem |
|:---|:---|:---|:---|
| F1 | `fem/modal.lowest_modes` tekrarlı özdeğerin bir kopyasını sessizce atlayabiliyor. Tek başlangıç vektörlü Lanczos, tam aritmetikte her özuzaydan bir vektör görür; öteki kopyalar yuvarlamayla gelir ve gelmeyebilir. Aynı fonksiyonu `Modal`, `MeshModal` ve `LaminatedShell` kullanıyor | yoğun çözümle karşılaştırılan 900 koşunun 2'si: ankastre küp 6³, k = 10 (dokuzuncu özdeğer 1,05184 yerine 1,07810); serbest küp 3³, k = 12 | yüksek: "en düşük k mod" listesinde eksik mod var, hiçbir uyarı yok **Onarıldı: DY4.** |
| F2 | İki mod aynı altuzayı gerdiğinde `mode_tracking.subspace_angle` 1e-8 gösteriyor, çünkü açıyı arkkosinüsle buluyor; `solvers/eigen.subspace_angles` aynı işi 1e-15'e kadar yapıyor | kod; iki kopya | düşük **Onarıldı: DY9.** |
| F3 | Kütlenin dönmeye ilişkin yanı yalnız ızgarada ve yalnız atalet tensörü bileşeni olarak var: asal eksen, asal moment, momentum, serbest cisim, ağ ve yüzey yok | kod | eksik |
| F4 | Izgaranın `random_response` fonksiyonu kütle matrisinin yalnız serbest bloğunu veriyor. Tutulan düğümlerle paylaşılan atalet yükten düşüyor, etkin kütle payı da serbest düğümlerin kütlesine bölünüyor | konsol, 1. mod: 10×2 ağda pay 0,657, bütün kütleyle 0,614; 80×16 ağda 0,618 ve 0,613; kiriş kuramı 0,6131 | orta: ince ağda kaybolur, kaba ağda "kütlenin %90'ı" kuralını yanlış tarafta sağlatır **Onarıldı: DY3.** |
| F5 | `HarmonicResponse` verilen frekanslarda değerlendiriyor. Tepe iki nokta arasındaysa amaç onu görmüyor; ne kadar kaçtığı raporlanmıyor | kod; ölçümü DY12 diliminde | orta **Onarıldı: DY12** (analiz) ve DY14 (tasarım: `band_peak`, `band_rms`). `harmonic_*` yanıtları verilen frekanslarda kalıyor. |
| F6 | Mod optimizasyonu sıra numarasıyla: `Eigenvalue(k)` k'inci özdeğeri izler, k'inci modu değil | kod; ölçümü DY9 diliminde | orta. `tracked_frequency` eklendi; sıraya bağlı yanıtlar aynen duruyor: DY9 |
| F7 | Burkulma çözücüsü `largest_inverse_factors` de tekrarlı çarpanların kopyasını atlıyor (DY4 yazılırken bulundu) | kare kolon ve plakalarda 210 durumun 11'i, yoğun cebire göre; en düşük çarpan hiçbirinde etkilenmedi | yüksek: simetrik tasarımda mod kümesi eksik, toplulaştırılmış kısıtın türevi yanlış olabilir. **Onarıldı: DY4.** |

## 4. Hiç olmayanlar

Karesel ve polinom özdeğer problemi, simetrik olmayan özdeğer problemi, karmaşık modlar, frekansa bağlı rijitlikle dinamik, FRF ailesi (mobilite, akselerans, empedans, MIMO), sıfırlar ve antirezonans, bir banttaki en büyük yanıtın kanıtı, çapraz spektrum, denetimli sayısal sönüm, doğrusal olmayan titreşim, jiroskopik terimler, Bloch dalgaları. Madde madde liste [yetenek matrisinde](CURRENT_CAPABILITY_MATRIX.md).

## 5. Kurallar ve kalıplar

Yeni kod şunlara uyar: katman kuralları (`test_architecture.py`), tek ad kuralı (iki modülde aynı açık ad yok), kaynak kaydı (`references`, `cite`), ilk koşudan önce yazılan sınırlar ve her sınırın gerekçesi (`test_limits_have_reasons.py`), beklenen başarısızlık defteri (`docs/vv_kutugu.json`), API ve bileşen listesi anlık görüntüleri, `ruff` ve hatasız `mypy`.

## 6. Komşu depolar

- **Uncertis 0.27.0** (BSD-3, `a96ba78`): jiroskop verisinden atalet tensörü tanımlama (`inverse/identification/inertia.py`), modal verilerden Bayesçi model güncelleme (`inverse/identification/modal.py`). Bu işler Toporlogy'ye alınmayacak; Toporlogy o modüllerin istediği K, M ve atalet değerlerini üretir.
- **YKN**: iddia zinciri için kullanılıyor; dinamik iddialar aynı yoldan eklenir.
