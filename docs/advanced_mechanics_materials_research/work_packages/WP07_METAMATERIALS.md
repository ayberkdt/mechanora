# WP07 — Kafes yapılar ve mekanik metamalzemeler

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Yeni kafes eklenmeyecek; eldeki 11 kafesin **yönlü** rijitliği tasarıma bağlanacak. Tasarım bugün izotropik bir ortalama kullanıyor ve depo bunun sınırını biliyor: Zener oranı 0,75–1,35 dışına çıkan kafesi reddediyor. Sonuçta 11 kafesten yalnız biri (gyroid levha) tasarımda açık. Reddi `anisotropic: true` ile aşan kullanıcının hatası ölçüldü: bağıl yoğunluk 0,3'te 8 kafeste bir yönde %20'den büyük, en kötüsünde iki kat (P18). Sonra dayanım: akma her yoğunlukta, burkulma düşük yoğunlukta. Ezilme ve enerji sönümleme P3; temas ve açık çözücü olmadan yapılamaz.

## 1. Problemin tanımı

Etkin rijitlik dayanım değildir. Bir hücrenin E(ρ) değeri doğru olsa bile hangi yükte akacağı, hangi çubuğun burkulacağı ve kaç hücrelik parçada bu değerin geçerli olduğu ayrı sorulardır. Program üç katmanı sırayla kurar: yönlü rijitlik → dayanım zarfı → sonlu parçada geçerlik.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C080 | On bir kafes, E(ρ) yasası, kademeli dolgu | 5, 6 | `core/lattice.py:LatticeLaw`<br>`core/lattice.py:cubic_moduli`<br>+2<br>`test_lattice.py`<br>`prereg/TMD_T10_lattice.md` | Yönlü rijitlik hesaplanıyor, tasarım izotropik ortalamayı kullanıyor; Zener oranı uzak olan on kafes reddediliyor. |
| C081 | Kafes dayanımı, yerel burkulma, ezilme, kusur | 7 | — | Etkin rijitlik dayanım değildir. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

İstenen listenin karşılığı:

| İstenen | Durum ve yeri |
|---|---|
| Çekme ve eğilme baskın kafes, Gibson–Ashby ölçeklemesi | üsler ölçüldü (Bölüm 4) |
| TPMS levha ve ağ (network), octet | on bir kafes var [R] |
| Auxetic hücre | WP06'nın ters tasarımından; hazır geometri eklenmez |
| Yönlü etkin tensör | tabloda var, tasarımda yok → T1 |
| Çubuk ve duvar burkulması, akma yüzeyi | yok → T2 |
| Boyut etkisi, doğrudan karşılaştırma | yok → T3 |
| Üretim kusuru | yok → T4 |
| En küçük duvar kalınlığı ve çubuk çapı | yoğunluğun alt sınırı olarak girer: t_min ve hücre boyu ρ_min'i belirler; T1'in parametresi |
| Isıl iletkenlik | aynı kayıtta (WP06-T4) |
| Plato gerilmesi, yoğunlaşma, ezilme, ilerlemeli çökme, enerji sönümleme (emilimi) | T5 (P3): öz temas ve açık çözücü ister |
| Dinamik yanıt | yalnız homojen modal model; geçerlilik frekansı WP12'nin açık sorusu |
| Yorulma, yüzey pürüzlülüğü, hiyerarşik ve rastgele köpük | alınmaz (Bölüm 22) |

## 3. Eksik olan yetenek

1. **Yön:** C₁₁, C₁₂, C₄₄ tabloda var, tasarımda yok; bu yüzden on kafes tasarımda kapalı.
2. **Dayanım:** hücre içi en büyük gerilme ve burkulma yükü hesaplanmıyor.
3. **Sonlu boyut:** homojenleştirilmiş çözüm ile doğrudan çözülen kafes arasında sistematik karşılaştırma yok.
4. **Kusur:** kalınlık sapması, dalgalılık, eksik hücre.
5. **Ortak kayıt:** rijitlik, dayanım, burkulma, iletkenlik ve genleşme aynı kartta değil.

## 4. Matematiksel temel

Kübik hücrede yöne bağlı modül ($n$ birim vektör):

$$\frac1{E(n)}=S_{11}-2\big(S_{11}-S_{12}-\tfrac12S_{44}\big)\big(n_1^2n_2^2+n_2^2n_3^2+n_3^2n_1^2\big)$$

Uç değerler ⟨100⟩ ve ⟨111⟩ yönlerindedir. Tasarımın kullandığı izotropik ortalamaya oranları [T], ρ = 0,3:

| Kafes | Zener A | E₁₀₀/E | E₁₁₁/E | İzotropik yasa bu yoğunlukta kullanılabilir mi? |
|---|---:|---:|---:|---|
| gyroid (levha) | 1,14 | 0,94 | 1,04 | evet |
| diamond (levha) | 0,85 | 1,09 | 0,95 | evet |
| IWP (levha) | 0,76 | 1,14 | 0,91 | sınırda |
| octet | 1,61 | 0,78 | 1,17 | hayır |
| gyroid (ağ) | 1,64 | 0,77 | 1,18 | hayır |
| diamond (ağ) | 2,06 | 0,69 | 1,27 | hayır |
| primitive (levha) | 1,99 | 0,69 | 1,26 | hayır |
| primitive (ağ) | 0,36 | 1,59 | 0,70 | hayır |
| bcc | 4,51 | 0,44 | 1,64 | hayır |
| simple cubic | 0,23 | 1,96 | 0,56 | hayır |
| IWP (ağ) | 0,21 | 2,02 | 0,54 | hayır |

Yoğunluk azaldıkça hata büyür: bcc'de ρ = 0,1'de E₁₀₀/E = 0,15. Deponun reddi, tablonun **bütün** yoğunluk aralığındaki Zener oranına baktığı için diamond levhayı da kapatıyor; yönlü yasa bu ayrımı gereksiz kılar.

**Çekme mi eğilme mi baskın?** Üs $d\ln E/d\ln\rho$, tablonun en düşük iki yoğunluğu arasında [T]: levhalar 1,13–1,21; octet 1,24; bcc 1,39; simple cubic 1,43; ağ yapılar 1,97–2,47. Gibson–Ashby'nin 1 (çekme) ve 2 (eğilme) sınıflarıyla uyumlu. bcc'nin yön ortalamasında 1,39 çıkması yanıltıcıdır: ⟨100⟩ yönünde üs 2,37, yani eğilme baskın.

**Dayanım zarfı.** Mikro gerilme makro gerilmeye doğrusal bağlıdır:

$$\sigma(y)=\mathbb A(y):\Sigma,\qquad f_y(\Sigma,\rho)=\max_{y}\sigma_{vM}\big(\mathbb A(y):\Sigma\big)\le\sigma_y$$

**Yerel burkulma.** Bloch–Floquet koşuluyla $k$ dalga vektörü üzerinde özdeğer taraması: $\big[K(k)+\lambda K_\sigma(k;\Sigma)\big]\phi=0$, $\lambda_{cr}=\min_k\lambda(k)$. Bu bir özdeğer sonucudur, göçme yükü değildir.

**Burkulma ne zaman belirler?** Çubuk için Euler ile akmanın eşitlendiği yoğunluk; düğüm hacmi, kusur ve eğilme ihmal edilen bir el hesabı [T]:

| Akma gerinimi σ_y/E | simple cubic (mafsallı) | octet (mafsallı) |
|---|---:|---:|
| %0,77 (Ti-6Al-4V mertebesi [G]) | 0,030 | 0,084 |
| %0,70 (Al 7075-T6 mertebesi [G]) | 0,027 | 0,076 |
| %2,5 (sert polimer mertebesi) | 0,095 | 0,27 |

Yani metal kafeste, üretilebilir yoğunluklarda (ρ ≳ 0,1) mükemmel çubukta akma önce gelir; burkulma polimerde ve ince duvarlı levhada belirleyicidir. T2'nin ilk işi bu tahmini sınamaktır.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Yazarı görülmedi, 2025 | Yield and Buckling Stress Limits in Topology Optimization of Multiscale Structures | arama özeti | Akma ve burkulmanın çok ölçekli TO'da birlikte ele alındığı ilk çalışma olduğunu söylüyor; baz çizgisi. | [adres](https://arxiv.org/abs/2505.04353) |
| Wang, F. and Sigmund, O. 2022 | Architecting materials for extremal stiffness, yield and buckling strength | arama özeti | Düşük yoğunlukta burkulma, yüksekte akma belirler. | [adres](https://arxiv.org/abs/2210.00003) |
| Yazarı görülmedi, 2023 | (başlık görülmedi: izotropik gözenekli dolgulu çok ölçekli yapılarda burkulma) | arama özeti | Bloch–Floquet ile yerel burkulma, yoğunluğa bağlı Willam–Warnke yüzeyi. | [adres](https://backend.orbit.dtu.dk/ws/files/312120981/1_s2.0_S0045782523000920_main.pdf) |
| Yazarı görülmedi, 2025 | Stress-constrained topology optimization of heterogeneous lattice structures for additive manufacturing | arama özeti | Değiştirilmiş Tsai–Hill, tam ölçekli çözüm ve baskı deneyi. | [adres](https://www.sciencedirect.com/science/article/pii/S0264127525012122) |
| Gibson ve Ashby 1997 | Cellular Solids: Structure and Properties | depo kaydı (burada açılmadı) | Ölçekleme yasaları. | — |
| Yazarı görülmedi, 2026 | Stress-constrained Topology Optimization for Metamaterial Microstructure Design | arama özeti | Yüksek çevrimli yorulma ve artırılmış Lagrange. | [adres](https://arxiv.org/abs/2602.19662) |

Erişim: arama özeti — 5; depo kaydı (burada açılmadı) — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Seçenek | Maliyet | Doğruluk | Karar |
|---|---|---|---|
| İzotropik E(ρ) | ~0 | yukarıdaki tablo | yalnız üç levha kafeste kalır |
| Kübik C(ρ), sabit eksen | aynı | doğrusal elastikte tam | **P1**; varsayılan olur |
| Kübik C(ρ) + yerel dönme | döndürme değişkeni | dönmüş hücrelerin birleşimi belirsiz | P2, üretim geometrisi çözülünce |
| Doğrudan mikro geometri | milyonlarca serbestlik | referans | karşılaştırma düzeneği (T3) |
| Kiriş ağı | düşük | ρ < 0,1'de iyi, düğümde kötü | yalnız burkulma ön taraması |
| Veriye dayalı hücre seçimi | eğitim | eğitim dışında belirsiz | alınmaz |

Dayanım yüzeyi için: (i) örneklenmiş zarf + destek fonksiyonu, (ii) Hill/Tsai–Wu uyumu, (iii) Willam–Warnke tipi yüzey. (ii)'de çekme–basma farkı kolay taşınır ama burkulmayı kötü temsil eder; (i) doğrudan hesaplanan noktaları korur. Öneri (i), türevi p-norm ile.

## 7. Önerilen algoritma

1. **T1:** `LatticeInterpolation` üç katsayıyı ρ'nun fonksiyonu olarak verir; fizik `TensorElasticity`. Pozitif tanımlılık her ρ'da denetlenir.
2. **T2:** Her kafes ve 6 yoğunluk için: 6 birim makro gerilmede mikro gerilme alanı; örnek yönlerde akma; aynı yönlerde Bloch burkulması. Tablo kaynağıyla karta yazılır.
3. **T3:** 2, 4, 8 hücrelik küp; üç yük; homojen çözümle fark ve sınır tabakası kalınlığı.
4. **T4:** Kusurlu hücre örnekleri; ortalama ve %5 alt sınır; dağılım ya veriyle ya "varsayım" etiketiyle.

## 8. Pseudocode

```text
strength_table(lattice, densities, directions):
    for rho in densities:
        cell ← lattice_cell(lattice, rho, n);  A ← stress localisation from 6 periodic solves
        for Σ̂ in directions (unit, 6-D):
            s_yield[rho, Σ̂] ← σ_y / quantile(σ_vM(A : Σ̂), 99.9 %)       # voxel corners: max is not mesh convergent
            s_buckle[rho, Σ̂] ← min_k smallest positive λ of [K(k) + λ K_σ(k; Σ̂)]
    check: two voxel sizes; report the change; mark cells whose value has not converged
    return card section {C(ρ), s_yield, s_buckle, κ(ρ), α, provenance}
```

## 9. Modül ve API taslağı

```python
# design/interp.py (genişletme)      class CubicLatticeInterpolation: ...   # ρ → (C11, C12, C44), türevi
# fem/lattice.py (genişletme; tablo üreticisi zaten orada)
def lattice_strength(name, density, sigma_y, directions, n=48) -> StrengthPoints: ...
def bloch_buckling(E, nu, macro_stress, k_points) -> BlochSpectrum: ...
# post/lattice.py (genişletme)
def compare_with_direct(design, lattice, cells, loads) -> SeparationReport: ...
```

## 10. Veri tipleri

- `StrengthPoints`: yoğunluk (nr,), yön (nd, 6), akma ve burkulma çarpanı (nr, nd), voksel boyu, yakınsama işareti.
- Kart bölümü `lattice:`; alanlar C(ρ), dayanım, burkulma, κ, α, en küçük duvar, en küçük çubuk çapı, geçerli yoğunluk aralığı.

## 11. Differentiability

C(ρ) düzgün. Akma zarfı p-norm ile düzgün; hata sınırı $N^{1/p}-1$ ile raporlanır. Burkulma: en küçük özdeğer iki kez olursa kırık (P09) → KS toplaması (depoda var). Akma ve burkulmanın kesiştiği yoğunlukta zarfın kendisi kırık; iki kısıt ayrı tutulur, min alınmaz.

## 12. Sayısal riskler

- Voksel köşelerinde gerilme ağla yakınsamaz: en büyük değer yerine nicelik (quantile) ve iki çözünürlük.
- Bloch taramasında seyrek k ızgarası uzun dalga modunu kaçırır; k = 0 komşuluğu ayrıca taranır.
- Kademeli yoğunlukta komşu hücreler uyuşmaz; graded_gyroid3d örneğinde duvar sürekliliği var, dayanım ölçülmedi.
- Homojenleştirme, parça kalınlığı 3–4 hücrenin altına inince geçersizleşir; eşik T3'ten okunur, varsayılmaz.

## 13. Parametre ve birim gereksinimleri

Hücre boyu (m), en küçük duvar ve çubuk çapı (m, üretim), σ_y ve E (Pa), κ (W/(m·K)), α (1/K). Yüzey pürüzlülüğü yalnız yorulmada (WP08) gerekir. Eklemeli imalat malzemesinin σ_y'si kütük malzemeden alınmaz.

## 14. Doğrulama problemleri

- Kübik formül: C'den doğrudan hesaplanan E(n) ile.
- Akma: tek eksenli yükte ince çubuklu simple cubic için $\Sigma_y\approx\sigma_y\,\pi r^2/l^2$.
- Burkulma: kare hücreli ince duvarda yayımlanmış Bloch sonucu; kaynak seçilecek.
- T3 dizisi: hücre sayısı 2, 4, 8.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B25 | Kafes basması | eğim, ilk tepe, plato, yoğunlaşma | açık veri seti henüz seçilmedi | deney saçılımı | engelli |

## 15. Beklenen yakınsama davranışı

Etkin C vokselle yaklaşık h¹ (ara vokselde kısmi doluluk). Sonlu parçadaki fark 1/N hücre. Burkulma çarpanı üstten yakınsar.

## 16. Performans beklentisi ve ölçümü

Tablo üretimi çevrimdışı: 11 kafes × 6 yoğunluk × 6 çözüm; mevcut FFT ile yapılabilir. Bloch burkulması pahalı kısım: 48³ hücrede 3,3·10⁵ karmaşık serbestlik ve onlarca k noktası; süre ölçülmeden yazılmıyor, ilk ölçüm 24³ ile. Tasarım sırasında ek maliyet yalnız TensorElasticity'nin skaler yola göre farkıdır; ölçülür.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP04-T5 (Yumuşamanın düzenlileştirilmesi), WP06-T3 (RVE protokolü), WP10-T1 (Eşleşmeyen ağlarda yüzey-yüzey temas (küçük kayma, dual mortar)), WP12-T5 (Açık zaman adımlı çözücü), WP14-T3 (Uncertis köprüsü). Bu paketin açtığı işler: WP06-T5, WP18-T3.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP07-T1 | Kafeslerin yönlü rijitliği: kübik C(ρ) doğrudan tensör elastisitesine | S (T10 kafes (520/241/15) dilimi) | — | P1 | 3.90 | M6 |
| WP07-T3 | Doğrudan çözülen kafes ile homojenleştirilmiş çözümün karşılaştırma düzeneği | S (graded_gyroid3d örneği) | WP07-T1 | P1 | 3.85 | M6 |
| WP07-T2 | Kafes dayanım zarfı: akma ve Bloch–Floquet burkulması | L (T10 kafes + burkulma (375 satır)) | WP07-T1, WP06-T3 | P1 | 3.71 | M6 |
| WP07-T4 | Üretim kusuru: kalınlık sapması, dalgalılık, eksik hücre | S (burkulma kusur dilimi (204 satır)) | WP07-T3, WP14-T3 | P2 | 3.15 | M6 |
| WP07-T5 | Ezilme, yoğunlaşma ve enerji sönümleme | XL (açık araştırma) | WP10-T1, WP12-T5, WP04-T5 | P3 | 2.38 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP07-T1** — izotropik ortalamanın hatası on bir kafeste raporlanır; Taylor artığı 2. mertebe.
- **WP07-T2** — yayımlanmış hücrede akma ve burkulma ≤ %5; düşük yoğunlukta burkulma, yüksekte akma belirler.
- **WP07-T3** — hücre sayısı 2, 4, 8 dizisinde rijitlik farkı ve sınır tabakası; ölçek ayrımı ölçütü.
- **WP07-T4** — ortalama ve %5 alt sınır raporlanır; kusur modeli veriyle ya da varsayım etiketiyle.
- **WP07-T5** — dış kodla başlanır; kütüphaneye eklenmesi ayrı karardır.

## 20. Mimariye uyum

Yeni interpolasyon, mevcut kafes interpolasyonuna `stiffness: cubic` seçeneğiyle girer. Eski YAML'lar aynı sonucu verir; izotropik seçenek ve bugünkü ret kuralı kalır, rapor yönlü hatayı da yazar.

## 21. Açık bilimsel sorular

- Akma ile burkulmanın yarıştığı yoğunlukta kusur duyarlılığı en yüksek midir (mod etkileşimi) ve tasarım buraya yığılıyor mu?
- Kademeli kafeste yerel periyodiklik hatası yoğunluk gradyanından önceden kestirilebilir mi?
- Çok ölçekli TO'da akma ve burkulma birlikte yayımlandı (arXiv 2505.04353 [A]); geriye üretilebilir geometriyle ve kusurla sınanmış karşılaştırma kalıyor.

## 22. Kapsam dışı

Ezilme platosu, yoğunlaşma, enerji sönümleme, dinamik kafes yanıtı (önce dış kod); elastik bant aralığı; hiyerarşik ve rastgele köpük; yeni TPMS geometrileri; kafes yorulması (yüzey verisi olmadan anlamsız).
