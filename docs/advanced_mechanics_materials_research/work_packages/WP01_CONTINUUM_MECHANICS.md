# WP01 — İleri sürekli ortam mekaniği ve tensör matematiği

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Tensör altyapısı bu programın ihtiyacını karşılıyor; yeniden yazılmayacak. Tek büyük eksik, küçük gerinim yasalarını sonlu gerinimde kullanacak köprüydü. Prototip P03 bu köprünün depodaki iki fonksiyonla kurulabildiğini gösterdi. Nesnel gerilme hızları ve genel eğrisel koordinatlar önerilmiyor.

## 1. Problemin tanımı

Depoda, varyantlarıyla sayınca, 17 küçük gerinim modeli ve yalnız 11 sonlu gerinim modeli var. Bir braketin plastik göçmesi, ince cidarın burkulması ya da kafesin ezilmesi büyük dönme içerir. Küçük gerinim yasası dönen elemanda sahte gerilme üretir. Ölçüm [T]: K = 160 GPa, G = 80 GPa, σ_y = 400 MPa olan metalde saf dönme 0,405°'de akma gerilmesinin %1'ine, 4,05°'de tamamına eşit von Mises gerilmesi doğuruyor (P02).

İkinci sorun denetim. Nesnellik, izotropi ve enerji eşlenikliği bugün model model yazılmış testlerde duruyor. Yeni eklenen bir yasa bu sınamalardan kendiliğinden geçmiyor.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C001 | Tensör cebiri: Voigt, Mandel, izdüşüm, değişmez, döndürme | 1 | `core/tensor.py:stress_to_voigt`<br>`core/tensor.py:stiffness_to_mandel`<br>+3<br>`test_tensor.py`<br>+1<br>`foundations/TENSOR_CONTRACT.md` | Üçüncü mertebe tensör işlemi yok; bugün ihtiyaç da yok. |
| C002 | Spektral tensör fonksiyonları: tekrarlı özdeğer, birinci ve ikinci Fréchet türevi, VJP, HVP | 1 | `core/spectral.py:spectral_function`<br>`core/spectral.py:spectral_frechet`<br>+3<br>`test_spectral.py`<br>+1<br>`prereg/T_spectral.md` | Logaritmik gerinim köprüsünün iki yapı taşı hazır. |
| C003 | Sonlu deformasyon kinematiği: F, kutupsal ayrışım, gerinim ve gerilme ölçüleri | 1 | `core/tensor.py:deformation_state`<br>`core/tensor.py:polar_decomposition`<br>+2<br>`test_tensor.py`<br>+2<br>`foundations/TENSOR_CONTRACT.md`<br>+1 | Biot gerinimi ayrı fonksiyon değil; U − I olarak bir satır. |
| C004 | Çarpımsal ayrıştırma F = Fe Fp (J2, Perzyna, GTN) | 4, 6 | `core/finite_plasticity.py:FiniteJ2Hencky`<br>`core/finite_plasticity.py:FinitePerzynaHencky`<br>+1<br>`test_finite_plasticity.py`<br>+2<br>`prereg/ASM_F1_finite_j2.md`<br>+1 | Isıl çarpan Fθ yok. |
| C005 | Eğrisel koordinatlar, kovaryant ve kontravaryant bileşenler | 7 | — | Yalnız eğri kabuk isterse gerekli. |
| C006 | Nesnel gerilme hızları (Jaumann, Green–Naghdi, logaritmik) | 7 | — | Hipoelastik yol yok; Hencky ve çarpımsal formülasyon onu gereksiz kılıyor. |
| C007 | Küçük gerinim yasalarının sonlu gerinime taşınması | 7 | — | Prototip P03: 17 model, yaklaşık 45 satır. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

İstenen 1.1 ve 1.2 listesinin karşılığı:

| İstenen | Durum |
|---|---|
| İkinci ve dördüncü mertebe tensör, Voigt/Mandel (Kelvin), izdüşüm, değişmez, deviatorik ayrım | var [R] |
| Spektral ayrışım, tekrarlı özdeğer, Fréchet türevi, JVP, VJP, HVP | var [R] |
| Üçüncü ve daha yüksek mertebe tensör | yok; yalnız gerinim gradyanı kuramları (WP13) isterse gerekir |
| Kovaryant/kontravaryant bileşen | yok; yalnız eğri kabuk (WP01-T5) |
| Push-forward, pull-back | gerilme ölçüleri arasında var [R] |
| F, kutupsal ayrışım, Green–Lagrange, Almansi, Hencky | var [R]; Biot gerinimi U − I ile bir satır |
| F = Fe Fp | J2, Perzyna, GTN için var; viskoz çarpan `FiniteMaxwellHencky` içinde [R]. Isıl çarpan WP01-T4; dönüşüm gerinimi yalnız WP13-T3 açılırsa |
| Genel koordinatlarda dönüşüm | dik dönmeler (`rotate2`, `rotate4`) var [R]; eğrisel taban yalnız kabukta |
| Temsil teoremi, izotropik ve anizotropik tensör fonksiyonu | izotropik fonksiyon özdeğerler üzerinden genel [R]; anizotropide yalnız lif değişmezi I₄. Yapı tensörlü genel değişmez kümesi, ancak onu isteyen bir yasa gelirse yazılır |
| Jaumann, Green–Naghdi, logaritmik hız | yok; önerilmiyor (Bölüm 6) |
| Sıkışmazlık | doğrusal karma u–p var; geçmişe bağlı malzemede yok → WP11-T3 |

## 3. Eksik olan yetenek

1. Küçük gerinim yasası → sonlu gerinim köprüsü (WP01-T1).
2. Bütün modelleri tarayan uygunluk takımı (WP01-T2).
3. Küçük gerinim çözücüsünde dönme bekçisi (WP01-T3).
4. Isıl çarpan Fθ (WP01-T4).

## 4. Matematiksel temel

Köprü, sağ Cauchy–Green tensöründen logaritmik gerinimi kurar, küçük gerinim yasasını onunla çağırır ve gerilmeyi geri taşır. Türetim burada yapıldı ve sonlu farkla sınandı [T]; aynı yapı Miehe, Apel ve Lambrecht (2002) ile bilinir, tam metin okunmadı.

$$E = \tfrac12 \ln C,\qquad T = \frac{\partial \psi}{\partial E},\qquad S = 2\,\frac{\partial \psi}{\partial C} = \mathbb{L}(C)[T],\qquad \mathbb{L} = D\ln(C)$$

$$\mathbb{C} = 2\,\frac{\partial S}{\partial C} = \mathbb{L} : \mathbb{E} : \mathbb{L} + 2\,D^2\ln(C)[T,\cdot\,],\qquad \mathbb{E} = \frac{\partial T}{\partial E}$$

$T$ küçük gerinim yasasının gerilmesi, $\mathbb E$ onun tutarlı teğeti, $\mathbb L$ logaritmanın birinci, $D^2\ln$ ikinci Fréchet türevidir. İki türev de `core/spectral.py` içinde, tekrarlı özdeğerde de geçerli.

Enerji eşlenikliği kendiliğinden sağlanır: $S:\tfrac12\dot C = T:\dot E$. Bu eşitlik köprünün doğru kurulduğunun en kısa sınamasıdır.

Uygunluk takımının ölçtükleri:

$$\text{nesnellik: } S(QF) = S(F),\qquad \text{izotropi: } S(FQ^{\mathsf T}) = Q\,S(F)\,Q^{\mathsf T},\qquad \text{teğet: } \Big\|\frac{\Delta S}{\Delta E}-\mathbb C\Big\|$$

$$\text{dissipasyon: } \mathcal D\ge 0,\qquad \text{enerji dengesi: } \Delta\psi + \mathcal D - \int S:dE \to 0$$

Isıl ayrıştırmada $F = F^e F^p F^\theta$, izotropik genleşmede $F^\theta = e^{\alpha(\theta-\theta_0)} I$; bu yalnız hacimsel logaritmik gerinimden $3\alpha(\theta-\theta_0)$ çıkarmak demektir [G].

**Kinematik ölçülerin karşılaştırması.** Hepsi F'den türer; U sağ uzama tensörü, l hız gradyanı, w onun antisimetrik kısmı.

| Ölçü | Tanım | Eşleniği | Fiziksel anlam | Geçerlilik ve hassasiyet | Sınama |
|---|---|---|---|---|---|
| Green–Lagrange E | ½(FᵀF − I) | S | malzeme eksenlerinde uzama karesi | dönmede tam sıfır; SVK ile basmada geçersiz (λ < 0,71) | S(QF) = S(F) |
| Almansi e | ½(I − F⁻ᵀF⁻¹) | — (nesnel; σ ile güç eşleniği hızda) | güncel eksenlerde | det F → 0'da F⁻¹ büyür | E = Fᵀ e F |
| Biot | U − I | ½(RᵀP + PᵀR) | mühendislik uzaması | kutupsal ayrışım; U tekrarlı özdeğerde de tek | küçük gerinim sınırı |
| Hencky | ln U | T (dönmüş Kirchhoff, izotropide) | toplanabilir uzama; iz = ln J | ln'nin türevi özdeğer farkına bölünür → Fréchet formülü | iz(ln U) = ln J |
| Fᵉ, Fᵖ | F = Fᵉ Fᵖ | Mandel gerilmesi | ara yapı; dönme payı belirsiz | izotropide belirsizlik etkisiz | det Fᵖ = 1 |
| Jaumann hızı | σ̇ − wσ + σw | — | dönen eksende gerilme hızı | basit kaymada salınan gerilme verir; elastik çevrimde dissipasyon | alınmaz |
| Green–Naghdi hızı | Ω = ṘRᵀ ile | — | R ile dönen eksen | salınım yok; hiperelastik değil | alınmaz |
| Logaritmik hız | Ω^log ile | — | Hencky'nin hızı | integre edilebilir; ln U formülasyonuyla aynı sonuca varır | gereksiz |

Büyük dönme ile büyük gerinim ayrı sorunlardır. İlki için nesnel ölçü yeter (köprü); ikincisi için çarpımsal plastisite gerekir (Bölüm 6'daki tablo).

**İhlali yakalayan sınamalar.** (i) S(QF) = S(F) 200 rastgele dönmeyle: Jaumann tipi sayısal integrasyon burada kalır. (ii) Kapalı elastik çevrimde net iş: hipoelastik yasa burada kalır. (iii) S:½Ċ = P:Ḟ: yanlış eşlenik çift burada kalır. (iv) Küçük gerinim modeli, 5° saf dönme: bilerek kalan negatif kontrol (P02).

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Miehe ve diğerleri 2002 | Anisotropic additive plasticity in the logarithmic strain space: modular kinematic formulation and implementation based on incremental minimization principles for standard materials | yalnız künye | Logaritmik gerinim köprüsünün (WP01-T1) kaynağı; denklemler P03'te bağımsız türetildi. | [10.1016/S0045-7825(02)00438-3](https://doi.org/10.1016/S0045-7825(02)00438-3) |
| Miehe ve diğerleri 2009 | Finite viscoplasticity of amorphous glassy polymers in the logarithmic strain space | yalnız künye | Köprünün viskoplastik yasalarla kullanımı. | [10.1016/j.ijsolstr.2008.08.029](https://doi.org/10.1016/j.ijsolstr.2008.08.029) |
| Simo ve Miehe 1992 | Associative coupled thermoplasticity at finite strains: Formulation, numerical analysis and implementation | yalnız künye | Isıl ayrıştırma (WP01-T4). | [10.1016/0045-7825(92)90170-O](https://doi.org/10.1016/0045-7825(92)90170-O) |
| Xiao ve diğerleri 2000 | The choice of objective rates in finite elastoplasticity: general results on the uniqueness of the logarithmic rate | yalnız künye | Nesnel hızların neden alınmadığının kaynağı: elastik yasanın integre edilebildiği hız. | [10.1098/rspa.2000.0591](https://doi.org/10.1098/rspa.2000.0591) |
| Bažant ve Vorel 2014 | Energy-conservation error due to use of Green-Naghdi objective stress rate in commercial finite-element codes and its compensation | yalnız künye | Hipoelastik yolun enerji hatası; ticari kodlarla fark çıkarsa ilk bakılacak yer. | — |
| Freed 2014 | Hencky strain and logarithmic rates in Lagrangian analysis | yalnız künye | Hencky gerinimi ile logaritmik hızın bağı. | — |

Erişim: yalnız künye — 6. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yol | Avantaj | Sakınca | Karar |
|---|---|---|---|
| Logaritmik gerinim köprüsü | mevcut 17 yasa ve teğetleri değişmeden çalışır; her F için nesnel | büyük plastik kaymada çarpımsal modelden ayrılır (aşağıdaki tablo) | **P0** |
| Çarpımsal model (yasa yasa) | büyük plastik gerinimde temel çözüm | her yasa için ayrı türetim ve teğet | J2, Perzyna, GTN için var; gerektiğinde eklenir |
| Hipoelastik yasa + nesnel hız | açık çözücülerde yaygın | elastik kapalı çevrimde sahte dissipasyon; ayrı zaman integrasyonu | önerilmiyor |
| Eşdönel (corotational) eleman | büyük dönme, küçük gerinim | eleman biçimine bağlı; H8'de kazancı yok | yalnız kabukta düşünülür (WP09) |

Köprünün geçerlik sınırı (basit kayma, J2, pekleşme 2 GPa) [T]:

| Kayma γ | 0,1 | 0,25 | 0,5 | 1 | 2 | 4 |
|---|---:|---:|---:|---:|---:|---:|
| Köprü / çarpımsal gerilme | 1,0000 | 0,9998 | 0,9975 | 0,9695 | 0,800 | 0,441 |

Yani yapısal göçme hesabında köprü yeterli, derin şekillendirmede değil.

## 7. Önerilen algoritma

1. $C = F^{\mathsf T}F$ kur, spektral ayrıştır.
2. $E = \frac12\ln C$; küçük gerinim modeline gerinim olarak ver.
3. Modelin gerilmesi $T$ ve teğeti $\mathbb E$ gelir; durum değişkenleri değişmeden taşınır.
4. $S = \mathbb L[T]$; teğet iki terimle toplanır.
5. Diagnostik olarak logaritmik gerinimin normu ve dönme açısı yazılır; kartın geçerlik kutusu bu iki sayıyı denetler.

## 8. Pseudocode

```text
evaluate(grad, committed, request):
    F ← I + grad;  C ← Fᵀ F
    E ← ½ spectral_function(C, ln)
    r ← small.evaluate(Kinematics(E, "small"), committed, request)   # T, 𝔼, trial
    S ← spectral_frechet(C, ln, ln′)[T]                              # = 𝕃[T]
    if request.tangent:
        L6 ← 𝕃 as 6×6 (six unit directions)
        ℂ  ← L6 · 𝔼 · L6ᵀ + 2 · spectral_second(C, ln, …)[T, ·]
    return MaterialResponse(S, ℂ, energy = r.energy, trial_state = r.trial_state,
                            dissipation = r.dissipation,
                            diagnostics = r.diagnostics + {hencky_norm, rotation_angle})
```

## 9. Modül ve API taslağı

```python
# src/toporlogy/core/log_strain.py  (yeni, yaklaşık 120 satır)
class LogStrain:                       # malzeme sözleşmesine uyar, kinematics = "finite"
    def __init__(self, small: ConstitutiveModel, max_hencky: float | None = None) -> None: ...
    def initial_state(self, n: int) -> dict[str, np.ndarray]: ...
    def evaluate(self, kin, params, committed, request) -> MaterialResponse: ...

# tests/toporlogy/test_constitutive_conformance.py  (yeni)
CONFORMANCE_MODELS: dict[str, ConformanceCase]   # model, gerinim genliği, süre, gerilme ölçeği
```

`HistoryProblem` değişmez: köprü sonlu gerinimli bir model gibi görünür. YAML'da `kinematics: log_strain` seçeneği ancak P0 tamamlandıktan sonra açılır ve varsayılan olmaz.

## 10. Veri tipleri

- Giriş: `Kinematics.grad` (n, 3, 3), float64, yer değiştirme gradyanı.
- Gerilme Voigt (n, 6), teğet (n, 6, 6); mühendislik kayması ayrımı `TENSOR_CONTRACT.md`'ye göre.
- Durum: sarılan modelin alan adları aynen. Yeni durum değişkeni yok; bu yüzden checkpoint ve YAML biçimi değişmez.

## 11. Differentiability

Köprü düzgün: $\ln$ pozitif tanımlı $C$'de analitiktir. Tekrarlı özdeğer türevi bozmaz; ikinci Fréchet türevi bölünmüş farkları limitleriyle kullanır [R]. Türevlenmezlik yalnız sarılan yasadan gelir (akma başlangıcı, WP15-T4). Ters mod için `spectral_vjp` ve `spectral_hvp` hazırdır.

## 12. Sayısal riskler

- Özdeğer oranı büyüyünce $D^2\ln$ iptal hatası; mevcut uygulama bunu durum ayrımıyla çözüyor, sınır koşul testine alınmalı.
- $\det F \le 0$: `DeformationError` ailesi zaten var, köprü onu iletmeli.
- Hencky elastisitesi büyük uzamada güçlü eliptikliğini yitirir: izokorik çekmede λ = 3,36, basmada 0,265, basit kaymada γ = 2,22 (P02) [T]. Bu, gerçek malzeme kararsızlığı değil model sınırıdır; kart bu değerleri taşır.

## 13. Parametre ve birim gereksinimleri

Yeni malzeme parametresi yok. `max_hencky` birimsiz; varsayılan uyarı eşiği 0,5 (yukarıdaki tablodan). Dönme bekçisi eşiği derece cinsinden, varsayılan 0,4°.

## 14. Doğrulama problemleri

| Sınama | Ölçülen (P01, P03) |
|---|---|
| Nesnellik, 11 sonlu gerinim modeli | ≤ 1,3e-12 göreli |
| Köprülenen 17 model: nesnellik, teğet | ≤ 8,2e-13 ve ≤ 1,6e-7 |
| İzotropi; negatif kontroller | izotropiklerde ≤ 1e-12; FiberTension 0,01, Hill48 0,05, AnisotropicMaxwell 0,91 |
| Enerji dengesi | adım inceldikçe sıfıra; ölçülen mertebe 1,0–3,8 |
| FE çubuğu, LogStrain(Chaboche) | adım başına 4–5 Newton, gerilme yayılımı 2,2e-13 |

Bu pakete bağlı katalog problemi yok; doğrulama, prototiplerin ve kullanan paketlerin problemleriyle yapılır.

## 15. Beklenen yakınsama davranışı

Nesnellik ve izotropi yuvarlama düzeyinde sağlanır; mertebe aranmaz. Enerji açığı adım boyuyla geri Euler yasalarında birinci, köşegen gevşemede ikinci mertebeyle kapanır. Newton, tutarlı teğetle kareseldir; bu, uzaklık küçükken ardışık artık oranlarından okunur.

## 16. Performans beklentisi ve ölçümü

Bugünkü taban (P11, 20 000 nokta, tek iş parçacığı, gerilme + teğet): PhysicalJ2 0,68 µs/nokta, FiniteJ2Hencky 37,1 µs/nokta. Köprü iki spektral türev ekler; beklenti 30–60 µs/nokta aralığıdır ve bir varsayımdır. Ölçüm P11'in `materials` satırına eklenir. Malzeme güncellemesi bugün Newton süresinin %1'inden az; optimizasyonu gereksiz.

## 17. Bağımlılıklar

Yeni paket yok. Başka paketlerden beklenen: WP02-T2 (Johnson–Cook yasasının sözleşmeye bağlanması), WP03-T1 (Katmanlı MITC4 kabuk). Bu paketin açtığı işler: WP02-T1, WP02-T2, WP02-T3, WP02-T4, WP02-T5, WP03-T3, WP04-T4, WP05-T1, WP09-T1, WP13-T3, WP15-T2.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP01-T2 | Uygunluk takımı: her sözleşme modeli için nesnellik, izotropi, teğet, enerji ve dissipasyon sınaması | S (Z1 kohezif yasa (204/256/9)) | — | P0 | 4.46 | M0 |
| WP01-T3 | Küçük gerinim geçerlik bekçisi: dönme ve gerinim sınırı aşılınca uyarı | S (R3 tipi küçük dilim (< 100 satır)) | — | P0 | 4.02 | M0 |
| WP01-T1 | Logaritmik gerinim köprüsü: küçük gerinim modelleri sonlu gerinimde | S (K1c LaRC04 (265/270/11)) | WP01-T2 | P0 | 4.23 | M2 |
| WP01-T5 | Eğrisel taban: yalnız kabuk için kovaryant ve kontravaryant bileşenler | S (Z1 kohezif yasa (204/256/9)) | WP03-T1 | P2 | 3.00 | M3 |
| WP01-T4 | Isıl ayrıştırma F = Fe Fp Fθ ve sıcaklığa bağlı sonlu plastisite | M (F1–F2 sonlu plastisite (273/1155/34)) | WP01-T1, WP02-T2 | P2 | 3.06 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP01-T1** — 17 küçük gerinim modeli uygunluk takımından geçer (nesnellik ≤ 1e-11 göreli, teğet ≤ 1e-6); basit kaymada γ ≤ 0,5 için FiniteJ2Hencky'den sapma ≤ %0,5; HistoryProblem çubuğunda 5 Newton adımı ya da daha az.
- **WP01-T2** — 28 model tek parametreli testte koşar; FiberTension, Hill48 ve AnisotropicMaxwell izotropi testinde kalır (negatif kontrol); yeni model kaydedilmeden test listesine girer.
- **WP01-T3** — 0,4° üstü dönmede uyarı verir, varsayılan olarak hesabı durdurmaz; sınır malzeme kartından okunur.
- **WP01-T4** — serbest ısınmada gerilme ≤ 1e-12 E; adyabatik kayma örneği enerji dengesinde birinci mertebe.
- **WP01-T5** — dik ve eğik tabanda aynı enerji (≤ 1e-13 göreli).

## 20. Mimariye uyum

`core` içinde kalır, `fem` ya da `optimization` içe aktarmaz (`test_architecture.py`). Ön kayıt `docs/foundations/prereg/` altında, durum satırı `ADVANCED_SOLID_MECHANICS_STATUS.md`'de açılır.

## 21. Açık bilimsel sorular

- Köprünün çarpımsal modelden ayrıldığı bölgeyi önceden bildiren bir gösterge kurulabilir mi? Aday: plastik logaritmik gerinimin ana yönlerinin dönmesi.
- Hencky elastisitesinin eliptiklik sınırı, düşük yoğunluklu (boşluk) elemanlarda enerji ara değerlemesiyle birlikte Newton'u ne zaman bozuyor?

## 22. Kapsam dışı

Hipoelastik yasalar; genel eğrisel koordinat kitaplığı; üçüncü mertebe tensör sınıfı; otomatik türevli tensör dili. Hiçbiri kapattığı bir açığı gösterilmeden eklenmez.
