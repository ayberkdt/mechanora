# WP05 — Kristal plastisitesi ve çok kristalli malzemeler

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Tek kristal yasası sözleşme modeli olarak yazılır (P2). DAMASK ya da başka bir çok kristal çözücüsü yeniden yazılmaz; önce NEML ve DAMASK karşılaştırma için kullanılır. FFT çok kristal çözücüsü ancak tek kristal yasası bağımsız kodla doğrulandıktan sonra açılır. Kristal parametresiyle tasarım P3'tür.

## 1. Problemin tanımı

Depoda yönelimden **akma** hesaplanıyor: Schmid çarpanı, Taylor çarpanı, doku, r-değeri, Hill48 katsayısı. Bunların hiçbiri kristal plastisitesi değildir. Aradaki fark:

| | Depodaki hesap | Kristal plastisitesi |
|---|---|---|
| Soru | bu dokuda ilk akma nerede? | yük geçmişi boyunca gerilme, pekleşme ve doku nasıl değişir? |
| Bilinmeyen | kayma oranları (doğrusal program) | F^p, her sistemin direnci g^α, kafes dönmesi |
| Sonuç | tek sayı ya da akma yüzeyi | gerilme–gerinim yolu, artık gerilme, yeni doku |
| Veri | τ_c oranı | h₀, g₀, g_∞, q, n: tek kristal ya da çok kristal eğrileri |

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C060 | Schmid ve Taylor çarpanı, doku, r-değeri, Hill48 katsayısı | 3, 6 | `core/crystal.py:taylor_factor`<br>`core/crystal.py:texture`<br>+1<br>`test_crystal.py`<br>`prereg/TMD_T9_materials.md` | Kayma evrimi yok: bu kristal plastisitesi değildir. |
| C061 | Kristal plastisitesi: kayma, pekleşme, kafes dönmesi | 7 | — | Prototip P06: hıza bağlı kayma Taylor LP'ye 1/n ile yaklaşıyor. |
| C062 | Çok kristal çözücüsü (FFT, öz-tutarlı), HCP kayma sistemleri | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

1. Kayma evrimi, gizil pekleşme ve kafes dönmesi olan sonlu gerinim yasası.
2. HCP aileleri (bazal, prizmatik, piramidal) ve c/a girdisi. Ti-6Al-4V bunsuz modellenemez. Bugün yalnız fcc, bcc12, bcc24, bcc48 var.
3. Yönelim temsilinin ortak dili: Euler açısı kuralı (Bunge), kuaterniyon ve simetri indirgemesi.
4. Çok kristal ortalaması için çözücü.
5. Alan ölçekli veri okuyucusu (EBSD).

## 4. Matematiksel temel

$$F=F^eF^p,\quad \dot F^pF^{p-1}=\sum_\alpha\dot\gamma^\alpha\,s_0^\alpha\otimes m_0^\alpha,\quad \tau^\alpha=(C^eS^e):(s_0^\alpha\otimes m_0^\alpha)$$

$$\dot\gamma^\alpha=\dot\gamma_0\Big|\frac{\tau^\alpha}{g^\alpha}\Big|^{n}\operatorname{sgn}\tau^\alpha,\qquad \dot g^\alpha=\sum_\beta q^{\alpha\beta}h_0\Big|1-\frac{g^\beta}{g_\infty}\Big|^{a}\operatorname{sgn}\!\Big(1-\frac{g^\beta}{g_\infty}\Big)|\dot\gamma^\beta|$$

Kinematik Asaro 1983, pekleşme Kalidindi, Bronkhorst ve Anand 1992 ile bilinir; ikisi de açılmadı [G]. q = 1 aynı düzlemdeki, 1,4 öteki sistemler için sık kullanılan değerdir [G]; kaynağı karta yazılmadan kullanılmaz.

**Hızdan bağımsız sınır.** n büyüdükçe hıza bağlı çözüm Taylor doğrusal programına yaklaşır. P06 [T], 400 rastgele FCC tane, tane başına en büyük sapma:

| n | 5 | 10 | 20 | 50 | 100 | 200 |
|---|---:|---:|---:|---:|---:|---:|
| sapma | 0,208 | 0,110 | 0,057 | 0,023 | 0,0116 | 0,0058 |

Sapma 1/n ile azalıyor; ⟨M⟩ = 3,055 (n = 200), doğrusal program 3,063. Bu, yasanın depodaki mevcut koda karşı **bağımsız** sınamasıdır: iki yol ortak kod kullanmaz.

Hızdan bağımsız kaymada etkin sistem kümesi tek değildir (FCC'de beşten çok sistem aynı anda etkin; P06'da ortalama 6,3). Bu yüzden hıza bağlı biçim önerilir.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Asaro 1983 | Crystal Plasticity | yalnız künye | Kristal plastisitesinin kinematiği. | — |
| Kalidindi ve diğerleri 1992 | Crystallographic texture evolution in bulk deformation processing of FCC metals | yalnız künye | Pekleşme yasası ve doku benchmark'ı (WP05-T1). | — |
| Roters ve diğerleri 2010 | Overview of constitutive laws, kinematics, homogenization and multiscale methods in crystal plasticity finite-element modeling: Theory, experiments, applications | yalnız künye | Yasa seçimi için derleme. | — |
| Wulfinghoff ve Böhlke 2015 | Gradient crystal plasticity including dislocation-based work-hardening and dislocation transport | yalnız künye | Gradyan genişletmesi (P3). | [10.1016/j.ijplas.2014.12.003](https://doi.org/10.1016/j.ijplas.2014.12.003) |
| Yazarı görülmedi, 2026 | JAX-FEM-ANISO: Differentiable GPU-Accelerated Finite Element Framework for Inverse Identification of Finite-Strain Anisotropic Plasticity | arama özeti | Türevlenebilir anizotropik plastisite ve JAX-CPFEM'in varlığı: özgünlük riski. | [adres](https://arxiv.org/abs/2606.17390) |
| Yan ve diğerleri 2026 | OmniRemesh: Adaptive and Quasi-differentiable Remeshing for Crystal Plasticity | arama özeti | Yeniden ağ örmede türevin kopması. | [adres](https://arxiv.org/abs/2608.15842) |
| Yazarı görülmedi, 2026 | Direct Sensitivity Analysis on the Parameterization of Crystal Plasticity Models | arama özeti | Kristal plastisitesinde doğrudan duyarlılık. | [adres](https://www.osti.gov/pages/servlets/purl/3013297) |
| Ladecky ve diğerleri 2023 | An optimal preconditioned FFT-accelerated finite element solver for homogenization | depo kaydı (burada açılmadı) | homogenization_fft'nin kaynağı; doğrusal olmayan genişletme. | — |
| Amouzou-Adoun ve diğerleri | A robust and versatile parallel FFT-based mechanical solver for general non-periodic and periodic boundary conditions | yalnız künye | FFT çözücüsünün periyodik olmayan sınırlara genişlemesi. | [10.2139/ssrn.7075197](https://doi.org/10.2139/ssrn.7075197) |

Erişim: yalnız künye — 5; arama özeti — 3; depo kaydı (burada açılmadı) — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

**Parametre kaynakları.** Bu turda hiçbir kristal parametresi seti açılıp okunmadı; bu yüzden sayı verilmiyor. Aday kaynaklar ve durumları:

| Malzeme | Aday | Durum |
|---|---|---|
| Nikel süperalaşımı (IN625) | AM-Bench 2022, sıcaklıkta basma sırasında HEDM/XRD, 10.18434/mds2-2768; çekme 10.18434/mds2-2760 | açık veri, sayfa görüldü, dosya indirilmedi |
| Inconel 718 | mikro yapı 10.18434/mds2-2692, artık gerinim 10.18434/mds2-2711 | aynı |
| FCC metaller (bakır) | Kalidindi, Bronkhorst ve Anand 1992 | künye var, metin açılmadı |
| Alüminyum alaşımları | — | bu turda aranmadı |
| Ti-6Al-4V | — | bu turda aranmadı; HCP ailesi (T2) bitmeden başlanmaz |

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Varsayım | Maliyet (tane başına) | Doğruluk | Karar |
|---|---|---|---|---|
| Sachs | her tanede aynı gerilme yönü | en az | alt sınır; uyumsuz | sınır olarak |
| Taylor | her tanede aynı F | 1 malzeme noktası | üst sınır; doku fazla keskin | **ilk çok kristal modeli** |
| Öz-tutarlı (VPSC) | tane etkin ortamda elipsoit | onlarca | iyi doku | alınmaz: ayrı bir kod tabanı, dış kod var |
| CPFEM | tane ağda çözülür | eleman sayısı kadar | referans | HistoryProblem ile kendiliğinden gelir |
| CP-FFT | periyodik ızgara | düzenli ızgarada CPFEM'den ucuz | referans | P2 (T3); DAMASK ile karşılaştırılır |

Öteki konuların yeri:

| Konu | Karar |
|---|---|
| Yönelim dağılım fonksiyonu (ODF) | ağırlıklı tane listesi yeterli ve var [R]; sürekli ODF alınmaz |
| Temsili ve istatistiksel hacim (RVE, SVE) | WP06-T3 protokolü: tek büyük hacim yerine N küçük hacmin ortalaması ve saçılımı |
| Tane ölçeğinde saçılım, tane sınırı, gerilme yığılması | yalnız CP-FFT ve CPFEM görür; Taylor modeli göremez, rapor bunu yazar |
| Mikro yapıya duyarlı yorulma | T3'ten sonra gösterge: tane başına birikmiş kayma. Ömür denklemi veri olmadan yazılmaz |
| Süreç kaynaklı anizotropi | ölçülmüş doku → Hill48 ya da Yld2004 katsayısı; sürecin kendisi benzetilmez |
| Yönelimle tasarım | P3 (T4); önce "doku fark ettiriyor mu" sorusu (Bölüm 21) |

Yerel integrasyon: bilinmeyen olarak S^e (6) ve g^α; dıştaki Newton 6 bilinmeyenli, g^α sabit nokta ile. Bütün γ^α'ları bilinmeyen almak 12–48 boyutlu sistem getirir ve kazancı yoktur.

## 7. Önerilen algoritma

1. $F^{e}_{tr}=F_{n+1}F_n^{p-1}$; deneme gerilmesi.
2. S^e için sınırlandırılmış Newton: artık $S^e-S^e_{tr}+\sum_\alpha\Delta\gamma^\alpha C^\alpha$; büyük n'de $(\tau/g)^n$ logaritmada hesaplanır.
3. g^α güncellemesi; 2'ye dön, ikisi de yakınsayana kadar.
4. F^p izokorik kalacak biçimde ölçeklenir; det F^p ≠ 1 sapması raporlanır.
5. Tutarlı teğet kapalı fonksiyon türeviyle.
6. Kafes yönelimi $R^e$ kutupsal ayrışımdan; doku çıktısı isteğe bağlı.

## 8. Pseudocode

```text
crystal.evaluate(F, committed{Fp, g}, request):
    Fe_tr ← F Fp⁻¹;  C_tr ← Fe_trᵀ Fe_tr
    S ← ½ ℂ : (C_tr − I)
    repeat (hardening loop)
        solve R(S) = S − S_tr + Σ_α Δγ^α(S, g) C^α = 0         # Newton 6×6, step halved if |Δγ| too large
        g_new ← g_n + Σ_β h^{αβ} |Δγ^β|
    until |g_new − g| ≤ tol·g₀
    Fp ← (I + Σ Δγ^α s⊗m) Fp;  Fp ← Fp / det(Fp)^{1/3}
    P, tangent ← pull back; implicit derivative of R
    D ← Σ_α τ^α Δγ^α − stored hardening energy ≥ 0
```

## 9. Modül ve API taslağı

```python
# core/crystal_plasticity.py (yeni)
class CrystalPlasticity:              # sözleşme: kinematics "finite"
    def __init__(self, C_cubic, family: str, *, gamma0, n, g0, ginf, h0, a, q=1.4, c_over_a=None): ...
# core/orientation_map.py (yeni, küçük)
def from_bunge(phi1, Phi, phi2, degrees=True) -> np.ndarray: ...     # (n, 3, 3), v_kristal = g v_numune
def disorientation(g1, g2, symmetry: str) -> np.ndarray: ...
# core/polycrystal.py (yeni)
class TaylorPolycrystal:              # sözleşme modeli: makro nokta = N tane, ağırlıklar
    def __init__(self, crystal: CrystalPlasticity, orientations, weights=None): ...
```

`TaylorPolycrystal`, malzeme kartından tane ölçeğine ve oradan yapıya giden köprünün en küçük parçasıdır. Mimari:

```text
kart (alaşım, doku, kristal parametreleri) → CrystalPlasticity → TaylorPolycrystal ─┬→ HistoryProblem (yapı)
                                                              └→ Hill48/Yld2004 katsayısı ─→ hızlı yapı hesabı
```

Alt yol bilgi kaybeder; iki yolun aynı yükte farkı raporlanır.

## 10. Veri tipleri

- Durum: `Fp` (n, 3, 3), `g` (n, ns); çok kristalde (n·N, …), bellek 8·(9 + ns)·n·N bayt. 10⁴ nokta ve 500 tanede FCC için 0,84 GB: yapı hesabında tane sayısı sınırlayıcıdır.
- Yönelim: döndürme matrisi saklanır; kuaterniyon yalnız giriş/çıkışta.
- Parametreler: g₀, g_∞, h₀ Pa; γ̇₀ 1/s.

## 11. Differentiability

Hıza bağlı yasa n > 1 için düzgündür; akma eşiği yoktur, dolayısıyla kırık da yoktur. Büyük n'de türevler $n/\tau$ ile büyür. Yönelime göre türev döndürme grubunda alınır (üç bileşenli eksen vektörü); Euler açısı Φ = 0'da tekildir, tasarım değişkeni olmaz. Türevlenebilir kristal plastisitesi yayımlandı (JAX-CPFEM, JAX-FEM-ANISO [A]); türevin varlığı tek başına yenilik değildir.

## 12. Sayısal riskler

- n ≥ 50'de sertlik: adım yarılama ve logaritmik ölçek olmadan taşma.
- Doğrusal program ile karşılaştırmada yön kuralı (kristal ← numune) ters çevrilirse ⟨M⟩ değişmez ama doku yanlış döner; sınama tek tane ve bilinen dönmeyle yapılır.
- Taylor modelinde Δγ toplamı büyük adımda birinci mertebe hata verir; adım dizisi zorunlu.

## 13. Parametre ve birim gereksinimleri

C₁₁, C₁₂, C₄₄ (Pa); g₀, g_∞, h₀ (Pa); a, q, n (—); γ̇₀ (1/s); c/a (—). Hiçbiri tek bir çekme eğrisinden güvenle tanımlanmaz: tek eğri g₀ ve h₀'ı verir, q ile n'yi vermez (WP14-T4 bunu raporlar).

## 14. Doğrulama problemleri

- Taylor doğrusal programı (yukarıdaki tablo).
- Doku, gerinim 1'de [T]: FCC çekmede ekseni ⟨111⟩ ya da ⟨100⟩'e 15° içinde olan tane payı 0,26 → 0,93; basmada ⟨110⟩ payı 0,18 → 0,67. Yönü doğru, sayısal karşılaştırma kaynağı seçilmedi.
- NEML 1.5.4 kristal modülü: eşit adımda gerilme.
- DAMASK 3.1.0: aynı Voronoi RVE. DAMASK AGPL-3.0 lisanslı; kodu alınmaz, yalnız çalıştırılır.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B24 | Çok kristal plastisitesi | M, doku şiddeti | P06: tane başına sapma 1/n | %1 | prototip |

## 15. Beklenen yakınsama davranışı

Zaman adımında birinci mertebe; hız üssünde 1/n; tane sayısında ⟨M⟩ için 1/√N (400 tanede standart hata ölçülüp yazılır).

## 16. Performans beklentisi ve ölçümü

P06 rijit-viskoplastik sürüm; tam yasanın nokta maliyeti ölçülmedi. Alt sınır, 6×6 yerel sistemi olan bugünkü yasalardır: sonlu GTN 45 µs/nokta (P11). Tahmin 100–300 µs/nokta ve bir varsayımdır. Kabul edilen ölçüm: 20 000 nokta, P11 düzeneği.

## 17. Bağımlılıklar

orix yalnız karşılaştırma için isteğe bağlı. Başka paketlerden beklenen: WP01-T2 (Uygunluk takımı), WP15-T1 (Genel geçmiş adjointi), WP16-T2 (Bağımsız kod düzeneği). Bu paketin açtığı işler: yok.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP05-T1 | Tek kristal modeli: hıza bağlı kayma, sonlu deformasyon, gizil pekleşme | L (D2 GTN (745/748/17)) | WP01-T2, WP16-T2 | P1 | 3.52 | M6 |
| WP05-T2 | Yönelim altyapısı: HCP kayma sistemleri, dörtlü (quaternion) alanı, simetri | S (Z1 kohezif yasa (204/256/9)) | — | P2 | 3.56 | M6 |
| WP05-T3 | Doğrusal olmayan FFT çok kristal çözücüsü | L (T10 kafes (520/241/15) + WP05-T1) | WP05-T1 | P2 | 2.94 | M6 |
| WP05-T4 | Doku ve kristal parametreleriyle tasarım | L (açık araştırma) | WP05-T3, WP15-T1 | P3 | 2.19 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP05-T1** — NEML 1.5.4 kristal modeliyle eşit adımda ≤ 1e-6; n → ∞ sınırında Taylor LP'ye 1/n ile yaklaşma; uygunluk takımı.
- **WP05-T2** — orix ile yönelim uzaklıkları ≤ 1e-10; HCP c/a oranı girdi olur.
- **WP05-T3** — DAMASK 3.1.0 ile aynı RVE'de ortalama gerilme ≤ %1; FE RVE ile ≤ %1.
- **WP05-T4** — önce soru ve baz çizgisi yazılır, uygulama sonra.

## 20. Mimariye uyum

`core/crystal.py` değişmez; yeni sınıf ondan kayma sistemlerini alır. `CrystalPlasticity` sözleşme modeli olduğu için HistoryProblem, LogStrain dışındaki bütün araçlar (uygunluk takımı, FE²) kendiliğinden çalışır. Study bağı yok.

## 21. Açık bilimsel sorular

- Yapı tasarımında doku ne kadar fark ettirir? İlk deney: aynı braket, izotropik ve Hill48 (ölçülmüş doku) ile; kütle farkı saçılımdan (WP15-T6) büyük mü?
- Eklemeli imalat dokusu parça içinde değişirken, tasarım değişkenine bağlı bir malzeme alanı tutarlı biçimde nasıl tanımlanır?

## 22. Kapsam dışı

İkizlenme, dislokasyon yoğunluğu, gradyan kristal plastisitesi, tane sınırı kayması; VPSC; EBSD görüntü işleme; süreç benzetiminden dokuya giden ICME zincirinin tamamı (yalnız doku **girdisi** alınır). Bunlar için DAMASK ve NEML vardır.
