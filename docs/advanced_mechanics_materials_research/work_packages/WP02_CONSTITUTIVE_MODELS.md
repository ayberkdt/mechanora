# WP02 — İleri malzeme modelleri

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Model sayısı artırılmayacak; var olanlar güvenceye alınacak ve iki gerçek açık kapatılacak: Johnson–Cook'un sözleşmeye bağlanması ve yüksek sıcaklık için birleşik viskoplastik Chaboche. Barlat ailesi sac parça talebi doğunca; Yeoh, Holzapfel–Gasser–Ogden ve CPB06 şimdilik alınmıyor.

## 1. Problemin tanımı

Depoda fiziksel birimli plastisite, sürünme, viskoelastisite, gözeneklilik ve hiperelastisite yasaları var. Asıl sorun modelin eksikliği değil, üç zayıf halka: bağımsız kodla karşılaştırılmamış olmaları, geçerlik alanlarının yazılı olmaması ve FE'ye bağlanmamış olanlar (Chaboche, Hill48, Johnson–Cook).

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C010 | Doğrusal elastisite: izotropik, ortotropik, genel anizotropik; koşul sayısı ve eliptiklik | 1 | `core/linear_elastic.py:ElasticTensor`<br>`core/linear_elastic.py:strong_ellipticity`<br>+1<br>`test_linear_elastic.py`<br>+2<br>`foundations/ELASTIC_CONDITIONING.md` | Yön uç değerleri örnekleme ve iyileştirmeyle; kanıtlanmış sınır değil (risk R03). |
| C011 | Hiperelastik yasalar: Mooney–Rivlin, Gent, Arruda–Boyce, Ogden, FiberTension | 4, 6 | `core/hyperelastic.py:MooneyRivlin`<br>`core/hyperelastic.py:Gent`<br>+3<br>`test_hyperelastic.py`<br>+1<br>`prereg/ASM_H1_hyperelastic.md` | FE denemesi MooneyRivlin ile. ArrudaBoyce N < 1 ve Ogden \|α\| < 1 sessizce kabul ediliyor (P02). |
| C012 | Büyük yer değiştirmeli topoloji optimizasyonu (SVK, neo-Hooke) | 5 | `fem/nonlinear.py:NonlinearElasticity`<br>`optimization/nonlinear.py:EndCompliance`<br>+1<br>`test_nonlinear.py`<br>+1<br>`foundations/NONLINEAR_CONTINUUM.md` | Düzenli ağ, birim modül ölçeği, sıfırdan farklı verilen yer değiştirme yok. |
| C013 | J2 plastisitesiyle topoloji optimizasyonu, yola bağlı adjoint | 5 | `core/constitutive.py:J2Plasticity`<br>`optimization/nonlinear.py:PlasticDissipation`<br>`test_plastic_sensitivity.py`<br>`docs/vv_katalog.json` | Akma gerilmesi eleman modülüyle ölçeklenir (risk R09). |
| C014 | Fiziksel birimli plastisite ve viskoplastisite: J2, Perzyna, Drucker–Prager | 4, 6 | `core/viscoplastic.py:PhysicalJ2`<br>`core/viscoplastic.py:Perzyna`<br>+1<br>`test_viscoplastic.py`<br>+2<br>`foundations/RATE_DEPENDENT_CONSTITUTIVE.md` | NEML 1.5.4 ile ≤ 2,7e-13 (P10). |
| C015 | Çevrimsel ve anizotropik plastisite: Chaboche, Hill48 | 3, 6 | `core/cyclic_plasticity.py:Chaboche`<br>`core/cyclic_plasticity.py:Hill48`<br>`test_cyclic_plasticity.py`<br>`prereg/ASM_C1C2_cyclic_hill.md` | Depoda FE testi yok. P03 Chaboche'u LogStrain üstünden FE çubuğunda koşturdu. |
| C016 | Gözenekli plastisite: GTN, çekirdeklenme ve birleşme | 2, 6 | `core/porous_plasticity.py:GTN`<br>`core/porous_plasticity.py:porosity_limit`<br>`test_gtn.py`<br>+3<br>`prereg/ASM_D2_gtn.md`<br>+1 | FE'de Newton ıraksaması kayıtlı (DX02), düzenlileştirme ve veri yok. |
| C017 | İzotropik hasar, çatlak bandı | 4, 6 | `core/damage.py:IsotropicDamage`<br>`core/damage.py:crack_band_width`<br>`test_damage.py`<br>`prereg/ASM_D1_damage.md` | Skaler hasar; yönlü hasar yok. |
| C018 | Johnson–Cook dayanım ve kopma | 3, 6 | `core/johnson_cook.py:JohnsonCook`<br>`core/johnson_cook.py:JohnsonCookFailure`<br>`test_johnson_cook.py`<br>`prereg/TMD_T9_materials.md` | Malzeme sözleşmesine bağlı değil, kendi durumunu taşıyor. |
| C019 | Viskoelastik topoloji optimizasyonu, sıcaklık kaydırmasıyla | 5, 6 | `core/viscoelastic.py:GeneralizedMaxwell`<br>`core/viscoelastic.py:WLFShift`<br>+1<br>`test_viscoelastic.py`<br>+2<br>`foundations/RHEOLOGY.md`<br>+1 | Kendi yapı sınıfı; Study dışında. |
| C020 | Sonlu gerinimli viskoelastisite | 4, 6 | `core/finite_viscoelastic.py:FiniteMaxwellHencky`<br>`test_finite_viscoelastic.py`<br>`prereg/ASM_H2_finite_maxwell.md` | Hacimsel gevşeme yok. |
| C021 | Anizotropik ve kesirli viskoelastisite | 3, 6 | `core/viscoelastic_aniso.py:AnisotropicMaxwell`<br>`core/fractional.py:fractional_zener_modulus`<br>`test_viscoelastic_aniso.py`<br>+1<br>`foundations/ANISOTROPIC_VISCOELASTICITY.md`<br>+1 | — |
| C022 | Termodinamik denetim: enerji, dissipasyon, teğet | 5 | `core/constitutive.py:drive_material_point`<br>`core/constitutive.py:energy_oracle`<br>`test_material_contract.py`<br>+1<br>`foundations/MATERIAL_CONTRACT.md` | Model model yazılmış testler; hepsini tarayan ortak takım yok (P01 28 modeli taradı, kusur bulmadı). |
| C023 | Barlat ve CPB06 aileleri; statik toparlanmalı birleşik viskoplastisite | 7 | — | Barlat yalnız sac için gerekli; birleşik model yüksek sıcaklık için gerekli. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

İstenen adayların durumu:

| Aday | Durum | Karar |
|---|---|---|
| Birleşik izotropik–kinematik pekleşme, Armstrong–Frederick, Voce, Bauschinger, ratcheting | Chaboche sınıfında var [R] | FE testi ve veri eklenecek |
| Prager | γ = 0 ile Chaboche'un özel hâli | ayrı sınıf yazılmaz |
| Çevrimsel yumuşama | yok: `Chaboche` Q ≥ 0 istiyor | WP02-T3'te Q < 0; toplam akma gerilmesi pozitif kalmazsa kart reddedilir |
| Oransal olmayan yükte ek pekleşme | yok | yalnız ölçümü olan alaşımda; şimdilik alınmaz |
| Hill48 | var [R] | sonlu gerinim köprüsüyle kullanılır (WP01-T1) |
| Barlat Yld89, Yld2000, Yld2004 | yok | yalnız Yld2004-18p; ötekiler onun alt durumları [G] → P2 |
| CPB06 (çekme–basma farkı) | yok | HCP levha verisi olmadan başlanmaz |
| Hıza bağlı plastisite | Perzyna (küçük ve sonlu) [R] | — |
| Johnson–Cook | malzeme noktası, sözleşme dışı | WP02-T2 |
| Mooney–Rivlin, Ogden, Gent, Arruda–Boyce | var [R] | parametre denetimi (WP02-T1) |
| Yeoh, HGO | yok | talep yok; üçüncü mertebeli polinom ve lif ailesi gerekirse 40'ar satır |
| Görünür viskohiperelastisite | FiniteMaxwellHencky [R] | hacimsel gevşeme eksik |
| Karma u–p | doğrusal | WP11-T3 |

## 3. Eksik olan yetenek

1. Parametre geçerliliğinin denetimi: P02'de 26 geçersiz ya da olağan dışı kümeden 22'si reddedildi. ArrudaBoyce N < 1 ve Ogden |α| < 1 sessizce geçti; kohezif yasada G_IIc < G_Ic ve NortonCreep n < 1 de kabul ediliyor (matematiksel olarak geçerli, fiziksel olarak uyarı gerekir) [T].
2. Johnson–Cook ve kopması FE'de kullanılamıyor.
3. Statik toparlanma ve sıcaklığa bağlı kinematik pekleşme yok; türbin ve egzoz parçası bunu ister.
4. Hiçbir yasa ölçülmüş eğriyle karşılaştırılmadı.

## 4. Matematiksel temel

Mevcut Chaboche yasasının genişletilmesi [G; kaynak: Chaboche 1989 ve 2008, okunmadı]:

$$f = \sqrt{\tfrac32}\,\lVert \operatorname{dev}\sigma - \textstyle\sum_i X_i\rVert - R(p,\theta) - \sigma_y(\theta),\qquad \dot p = \Big\langle \frac{f}{K(\theta)}\Big\rangle^{n(\theta)}$$

$$\dot X_i = \tfrac23 C_i(\theta)\,\dot\varepsilon^p - \gamma_i(\theta) X_i\,\dot p - \underbrace{b_i(\theta)\,J(X_i)^{m_i-1}X_i}_{\text{statik toparlanma}} + \frac{1}{C_i}\frac{dC_i}{d\theta}\dot\theta\,X_i$$

Geri Euler'le, toparlanma üssü $m_i = 1$ iken bütün geri gerilmeler $\Delta p$'nin fonksiyonu olur ve tek skaler denklem kalır:

$$X_i = a_i\big(X_i^n + \tfrac23 C_i\,\Delta\varepsilon^p\big),\qquad a_i = \frac{1}{1+\gamma_i\Delta p + b_i\Delta t}$$

$m_i > 1$ için $J(X_i)$ bilinmeyenleri eklenir; yerel sistem 1 + m bilinmeyenlidir. Mevcut sınıfın teğet türetimi (`cyclic_plasticity.py`) $a_i$'nin yeni türeviyle aynı kalıpta sürer.

Johnson–Cook: $\sigma_f = (A + B\,\bar\varepsilon^{\,n})(1 + C\ln\dot\varepsilon^*)(1 - T^{*m})$. Hız çarpanı $\dot\varepsilon^* < 1$'de kesilir; bu, teğette bir kırık demektir (WP15-T4 etiketi: kırık). Adyabatik ısınma $\rho c\,\dot\theta = \chi\,\sigma:\dot\varepsilon^p$ aynı yerel denkleme girer.

Termodinamik sınıf her modelde beyan edilir:

$$\mathcal D = \sigma:\dot\varepsilon^p + \sum_k A_k\,\dot\alpha_k \ge 0,\qquad A_k = -\frac{\partial\psi}{\partial\alpha_k}$$

| Sınıf | Anlamı | Depodaki örnek |
|---|---|---|
| GSM | tek potansiyel çifti (ψ, Φ) hem durum hem evrim yasasını verir; teğet simetrik | PhysicalJ2, Perzyna, genelleştirilmiş Maxwell, Norton |
| ilişkisiz | akma ve akış potansiyeli farklı; D ≥ 0 ayrıca gösterilir | Drucker–Prager (a_flow ≠ a), Chaboche (dinamik toparlanma) |
| yalnız dissipasyon | enerjisi ölçümden, evrimi deneysel | GTN, Johnson–Cook |

Ölçülen teğet asimetrisi bu sınıflamayı doğruluyor [T]: Drucker–Prager ilişkisiz 8,3e-2; Chaboche 3,3e-3; GTN 1,4e-5–2,6e-4; ötekiler ≤ 1e-14.

**Hangi potansiyel, hangi eşitsizlik?** Gerinimi girdi alan bütün yasalar Helmholtz enerjisi $\psi(\varepsilon,\alpha,\theta)$ ile yazılır. Gibbs enerjisi (gerilme girdili) yalnız katman hasarında kullanılır (WP03), çünkü orada hasar esnekliğe girer. Clausius–Duhem iki parçaya ayrılır ve ikisi ayrı sınanır:

$$\mathcal D_{m}=\sigma:\dot\varepsilon-\dot\psi-s\,\dot\theta\ge0,\qquad \mathcal D_{q}=-\tfrac1\theta\,q\cdot\nabla\theta\ge0$$

İkincisini Fourier yasası κ > 0 ile kendiliğinden sağlar. Entropi üretimi $(\mathcal D_m+\mathcal D_q)/\theta$ ayrı bir yasa değil, bu ikisinin toplamıdır.

**Isı ile mekanik: bölerek mi, birlikte mi?**

| Şema | Kararlılık [G] | Depoda | Karar |
|---|---|---|---|
| İzotermal bölme (mekanik, sonra ısı) | koşullu | ısı → mekanik tek yönlü bağ [R] | zayıf bağda yeterli |
| Adyabatik bölme | koşulsuz | yok | ısınma gerilmeyi belirliyorsa |
| Birlikte (monolitik) | koşulsuz | nokta düzeyinde `AdiabaticPerzyna` [R] | FE'de önce adyabatik sınır; ısı iletimiyle birlikte WP01-T4 sonrası |

**Hiperelastisitede kararlılık.** Dört koşul birbirini içerir: dışbükeylik ⇒ çokdışbükeylik ⇒ mertebe-bir dışbükeylik ⇔ güçlü eliptiklik (düzgün W, kesin eşitsizlikle) [G]. F'de tam dışbükeylik nesnellikle bağdaşmaz; bu yüzden aranan çokdışbükeyliktir. Ölçülen, akustik tensörün en küçük özdeğeridir: $\min_{|n|=1}\lambda_{min}\big(Q_{ij}=A_{iPjQ}n_Pn_Q\big)>0$.

| Yasa | Çokdışbükeylik koşulu [G] | P02'de ölçülen eliptiklik sınırı (ν = 0,3 ya da denk) [T] |
|---|---|---|
| Saint Venant–Kirchhoff | yok | tek eksenli gerinim basmasında λ = 0,705 (ayrı elle hesap: 0,7056, yön 36°) |
| neo-Hooke, Mooney–Rivlin | katsayılar ≥ 0 | uzama 0,2–4 ve kayma 4 aralığında kayıp yok |
| Ogden | μ_pα_p > 0 ve α_p ≥ 1 (α < 0 için Cof F terimiyle) | aynı aralıkta yok; \|α\| < 1 bugün sessizce kabul |
| Gent, Arruda–Boyce | katsayılar > 0; zincir sınırı içinde | aynı aralıkta yok; N < 1 bugün sessizce kabul |
| FiberTension | lif yalnız çekmede | aynı aralıkta yok |
| Hencky (sonlu plastisitenin elastik kısmı) | yok | izokorik çekme 3,36; basma 0,265; kayma 2,22 |

Son satırın pratik sonucu yok: metalde elastik uzama %1 mertebesindedir. Elastomer için Hencky kullanılmaz.

**Otomatik termodinamik sınamalar.** Sekiz koşulun her biri uygunluk takımında ayrı satırdır: enerji dengesi (adım yarılanınca azalan açık), D ≥ 0, kabul edilebilirlik (f ≤ 0), durum güncellemesinin saflığı (aynı girdi, aynı çıktı; committed değişmez), sıfır yük, elastik sınıra dönüş, hızsız sınır, zaman adımı mertebesi. P01 bunların ilk dördünü 28 modelde ölçtü; kusur bulunmadı.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Miehe ve diğerleri 2002 | Anisotropic additive plasticity in the logarithmic strain space: modular kinematic formulation and implementation based on incremental minimization principles for standard materials | yalnız künye | Logaritmik gerinim köprüsünün (WP01-T1) kaynağı; denklemler P03'te bağımsız türetildi. | [10.1016/S0045-7825(02)00438-3](https://doi.org/10.1016/S0045-7825(02)00438-3) |
| Simo ve Miehe 1992 | Associative coupled thermoplasticity at finite strains: Formulation, numerical analysis and implementation | yalnız künye | Isıl ayrıştırma (WP01-T4). | [10.1016/0045-7825(92)90170-O](https://doi.org/10.1016/0045-7825(92)90170-O) |
| Simo ve Hughes 2006 | Computational inelasticity | yalnız künye | Dönüş eşlemesi ve tutarlı teğetin ders kitabı kaynağı. | — |
| Chaboche 1989 | Constitutive equations for cyclic plasticity and cyclic viscoplasticity | yalnız künye | Statik toparlanma ve hız terimleri (WP02-T3). | [10.1016/0749-6419(89)90015-6](https://doi.org/10.1016/0749-6419(89)90015-6) |
| Chaboche 2008 | A review of some plasticity and viscoplasticity constitutive theories | yalnız künye | Ratcheting için model seçimi. | [10.1016/j.ijplas.2008.03.009](https://doi.org/10.1016/j.ijplas.2008.03.009) |
| Chaboche ve diğerleri 2012 | Cyclic inelastic constitutive equations and their impact on the fatigue life predictions | yalnız künye | Çevrimsel yasa seçiminin ömür tahminine etkisi. | [10.1016/j.ijplas.2012.01.010](https://doi.org/10.1016/j.ijplas.2012.01.010) |
| Armstrong ve Frederick 1966 | A mathematical representation of the multiaxial Bauschinger effect | yalnız künye | Mevcut Chaboche sınıfının geri gerilme yasası. | — |
| Barlat ve diğerleri 2005 | Linear transfomation-based anisotropic yield functions | yalnız künye | Yld2004 ailesi (WP02-T4). | [10.1016/j.ijplas.2004.06.004](https://doi.org/10.1016/j.ijplas.2004.06.004) |
| Yoon ve diğerleri 2006 | Prediction of six or eight ears in a drawn cup based on a new anisotropic yield function | yalnız künye | Barlat için bağımsız deneysel karşılaştırma adayı. | [10.1016/j.ijplas.2005.03.013](https://doi.org/10.1016/j.ijplas.2005.03.013) |
| Bergström ve Boyce 1998 | Constitutive modeling of the large strain time-dependent behavior of elastomers | yalnız künye | Elastomer talebi doğarsa. | [10.1016/S0022-5096(97)00075-6](https://doi.org/10.1016/S0022-5096(97)00075-6) |
| Kay 2003 | Failure modeling of titanium 6Al-4V and aluminum 2024-T3 with the Johnson-Cook material model | depo kaydı (burada açılmadı) | Johnson–Cook sabitleri depoda (TMD-T9'da okunmuş). | — |
| NIST 2022 | AM Bench 2022 ASTM E8 Macroscale Tension at Different Strain Rates on As-built IN625 | arama özeti | Hıza bağlı plastisite için ilk açık çekme eğrileri. | [10.18434/mds2-2760](https://doi.org/10.18434/mds2-2760) |

Erişim: yalnız künye — 10; depo kaydı (burada açılmadı) — 1; arama özeti — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yerel integrasyon | Ne zaman | Toporlogy'de |
|---|---|---|
| Radyal dönüş / tek skaler denklem | J2 ailesi | var; Chaboche dahil |
| En yakın nokta izdüşümü (vektör Newton) | anizotropik akma, GTN | Hill48 (özdeğer dönüşümüyle), GTN (4×4) |
| Kesme düzlemi | teğeti türetmek istenmediğinde | alınmaz: tutarlı teğet karesel yakınsama ve adjoint için şart |
| Alt adımlama | sert yumuşama | son çare; teğet zinciri uzar |
| Yarı kapalı | açık çözücü | açık çözücü yok |
| Otomatik + kapalı türev | yeni yasanın ilk hâli | karşılaştırma kâhini olarak (`energy_oracle` örneği) |

GTN'nin "arama" yolu (200 başlangıç) doğru sonucu buluyor ama P04'te nokta başına maliyeti yüzünden adım 40 s sınırını aştı. Önerilen sıra: öngörücü ile küçük adım (WP09-T1), sonra Levenberg–Marquardt (Shterenlikht ve Alexander 2012, okunmadı), en son çoklu başlangıç.

## 7. Önerilen algoritma (birleşik viskoplastik model)

1. Deneme durumu; ısıl terimle ölçeklenmiş $X_i^n$.
2. $m_i = 1$ ise tek denklem: $\Delta p - \Delta t\,\langle f(\Delta p)/K\rangle^n = 0$, sınırlandırılmış Newton (mevcut Perzyna kalıbı).
3. $m_i > 1$ ise dış döngüde $J(X_i)$, içte adım 2; iki döngü birlikte ayrı bir Newton'a alınabilir.
4. Tutarlı teğet: kapalı fonksiyon türeviyle.
5. Rapor: $\Delta p$, aşırı gerilme, toparlanan geri gerilme payı.

## 8. Pseudocode

```text
update(eps, committed, request):
    dt, T ← request.step.dt, request.step.T
    s_tr, X_n ← trial(eps, committed);  X_n ← X_n · C(T)/C(T_n)
    if f(s_tr, Σ X_n) ≤ 0: elastic step with static recovery of X only
    solve φ(Δp) = Δp − dt·⟨f(Δp)/K(T)⟩ⁿ⁽ᵀ⁾ on (0, f*/Ξ]          # bracketed Newton
        where a_i = 1/(1 + γ_i Δp + b_i dt),  ξ = s* − Σ a_i X_i
    n̂ ← ξ/‖ξ‖;  Δε_p ← Δp·√(3/2)·n̂;  X_i ← a_i (X_i + ⅔ C_i Δε_p)
    ψ, D ← energies;  assert D ≥ −tol
    return HistoryUpdate(σ, ℂ, {ε_p, p, X}, diagnostics, ψ, D)
```

## 9. Modül ve API taslağı

```python
# core/viscoplastic_chaboche.py  (yeni)
class UnifiedChaboche:            # sözleşme: kinematics "small", state: plastic_strain, alpha, backstress
    def __init__(self, K, G, yield_stress, C, gamma, *, Q=0.0, b=0.0, drag, n,
                 recovery=None, recovery_exponent=None): ...   # her değer sayı ya da PropertyFunction(T)

# core/johnson_cook.py  (genişletme, yeni dosya yok)
class JohnsonCookModel:           # var olan JohnsonCook sabitlerini sözleşmeye bağlar
    def __init__(self, law: JohnsonCook, adiabatic: bool = False): ...

# her modele iki öznitelik (WP02-T5)
thermo: Literal["gsm", "nonassociated", "dissipation_only"]
validity: Mapping[str, tuple[float, float]]       # örn. {"stretch": (0.265, 3.36)}
```

## 10. Veri tipleri

Durum: `plastic_strain` (n, 3, 3), `alpha` (n,), `backstress` (n, m, 3, 3), isteğe bağlı `temperature` (n,). Malzeme parametreleri SI; sıcaklığa bağlı olanlar mevcut `PropertyFunction` nesneleri. Kart tarafı WP14'teki sürüm 2 şemasına uyar.

## 11. Differentiability

Akma başlangıcında gerilme sürekli, teğet sıçrar: parametreye göre türev kırık. P09 ölçümü: sabit yük altındaki çubukta son gerinimin kesit alanına türevi soldan −2,14e-2, sağdan −1,94e-3. Viskoplastik yasada n > 1 için bu kırık yuvarlanır (yanıt C¹). Bu, optimizasyonda viskoplastik düzenlileştirme için somut bir gerekçedir. Parametre türevleri WP15-T2'deki VJP ile verilir.

## 12. Sayısal riskler

- Büyük n (> 20) ve küçük Δt'de üs taşması: mevcut Perzyna'nın logaritmik ölçeklemesi kullanılmalı.
- Sıcaklık değişiminde $dC/d\theta$ terimi unutulursa çevrimde sahte ratcheting; sıcaklık çevrimi testi şart.
- Johnson–Cook'un $\ln\dot\varepsilon^*$ terimi zaman adımına bağlılık getirir; rapora yazılır.
- Bağımsız kodla karşılaştırmada norm tuzağı: NEML Perzyna akışını Frobenius normuyla yazar; dönüşüm yapılmadığında aynı yasa %4,7 farklı görünüyor (P10) [T].

## 13. Parametre ve birim gereksinimleri

| Sembol | Birim | Nereden |
|---|---|---|
| σ_y, Q, C_i | Pa | tek eksenli çekme ve çevrim |
| γ_i, b | — | gerinim denetimli çevrim, en az iki genlik |
| K (drag), n | Pa·s^(1/n), — | en az üç gerinim hızı |
| b_i, m_i | 1/s, — | bekletmeli çevrim ya da gevşeme |
| A, B, n, C, m (JC) | Pa, Pa, —, —, — | DOT/FAA/AR-03/57 [R] |

Üç gerinim hızı koşulu AM Bench IN625 setiyle (mds2-2760) karşılanabiliyor; çevrim verisi yok. Bu yüzden geri gerilmeler o setten tanımlanamaz (WP14-T4 bunu raporlamalı).

## 14. Doğrulama problemleri

- NEML 1.5.4 ile eşit adımlı karşılaştırma, P10 [T]: J2 doğrusal ≤ 6,3e-15, Voce ≤ 8,0e-14, iki geri gerilmeli Chaboche ≤ 2,7e-13, Perzyna (m = 5) ≤ 9,4e-14 göreli. Yollar: kapalı oransal olmayan çevrim ve üç kayma çevrimi, 240 adım.
- Çok eksenli çevrim, yol değişimi, boşalt–yükle ve dönme sınamaları uygunluk takımında.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B06 | Kalın cidarlı basınçlı silindir | radyal yer değiştirme, limit basınç | Lamé çözümü; von Mises limit basıncı 2σ_y ln(b/a)/√3 | %1 | planlı |
| B11 | Taylor silindir çarpması | son boy, mantar çapı | yayımlanmış veri henüz seçilmedi | deney saçılımı | engelli |
| B12 | Çevrimsel tek eksenli plastisite | gerilme, teğet, ratcheting | NEML 1.5.4 (P10): ≤ 2,7e-13 | yerel çözücü toleransı | depoda |
| B13 | Oransal olmayan iki eksenli plastisite | gerilme yolu | NEML 1.5.4 (P10), dört yasa | yerel çözücü toleransı | prototip |
| B26 | Ağdan bağımsız hasar | dissipasyon, yük–yer değiştirme | G_c · alan | %1 | depoda |
| B29 | IN625 çekme, dört gerinim hızı | gerilme–gerinim eğrisi | AM Bench 2022, 10.18434/mds2-2760 | tekrar deneylerin saçılımı | planlı |

## 15. Beklenen yakınsama davranışı

Geri Euler birinci mertebe; ölçülen sürünme mertebesi depoda 1,05–1,10 [R]. Yerel Newton karesel. Hızsız sınırda (K → 0) fark, aşırı gerilmeyle doğru orantılı kapanır.

## 16. Performans beklentisi ve ölçümü

P11 [T], µs/nokta (gerilme + teğet): PhysicalJ2 0,68; Perzyna 0,83; Chaboche 3,9; GTN 7,2–7,5; Hill48 41,6; Ogden 60,8; FiniteMaxwellHencky 68,8. Hill48 ve sonlu gerinim yasaları J2'den 50–100 kat pahalı ama bugün toplam sürede payları %1'in altında. Eleman çarpımı hızlandırılınca (WP11-T1) pay yeniden ölçülür; o zamana kadar yasalar hızlandırılmaz.

## 17. Bağımlılıklar

NEML yalnız ayrı bir Python 3.11 ortamında, isteğe bağlı karşılaştırma olarak. Başka paketlerden beklenen: WP01-T1 (Logaritmik gerinim köprüsü), WP01-T2 (Uygunluk takımı), WP16-T2 (Bağımsız kod düzeneği). Bu paketin açtığı işler: WP01-T4, WP08-T3, WP08-T6, WP13-T3, WP18-T4.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP02-T1 | Parametre geçerliliği: eliptiklik alanı ve geçersiz parametrelerin reddi | S (Z1 kohezif yasa (204/256/9)) | WP01-T2 | P0 | 4.19 | M0 |
| WP02-T3 | Birleşik viskoplastik Chaboche: hız, statik toparlanma, sıcaklık | M (C1–C2 Chaboche, Hill48 (388/599/24)) | WP01-T2, WP16-T2 | P1 | 3.69 | M2 |
| WP02-T5 | Termodinamik künye: model kendi potansiyelini, içsel değişkenlerini ve GSM durumunu bildirir | S (Z1 kohezif yasa (204/256/9)) | WP01-T2 | P2 | 3.54 | M1 |
| WP02-T4 | Barlat ailesi (Yld2004-18p) ve dokudan katsayı | M (C1–C2 Chaboche, Hill48 (388/599/24)) | WP01-T2 | P2 | 3.00 | M6 |
| WP02-T2 | Johnson–Cook yasasının sözleşmeye bağlanması | S (K1c LaRC04 (265/270/11)) | WP01-T1, WP01-T2 | P2 | 3.56 | M2 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP02-T1** — ArrudaBoyce N < 1 ve Ogden |α| < 1 reddedilir ya da uyarı verir; kart, eliptikliğin yittiği uzamayı taşır.
- **WP02-T2** — mevcut tek eksenli eğri birebir (≤ 1e-10); uygunluk takımı; FE çubuğu ile malzeme noktası aynı.
- **WP02-T3** — NEML ile göreli fark ≤ 1e-9 (eşit adım); hızsız sınırda mevcut Chaboche'a dönüş; zaman adımı mertebesi ölçülür; Q < 0 ile çevrimsel yumuşama kapalı biçimle; pozitif olmayan akma gerilmesi reddedilir.
- **WP02-T4** — Hill48'e indirgenen parametrelerde ≤ 1e-10; yayımlanmış bir alaşımın r-değerleri ve akma gerilmeleri.
- **WP02-T5** — her model için gsm / ilişkisiz / yalnız dissipasyon sınıfı; simetri beyanı ile ölçülen teğet simetrisi çelişmez.

## 20. Mimariye uyum

Sözleşme değişmez; `thermo` ve `validity` isteğe bağlı özniteliklerdir ve olmayan modelde `NOT RECORDED` görünür. YAML kartı olmayan model Study'ye giremez.

## 21. Açık bilimsel sorular

- Az veriyle (tek yönlü çekme, üç hız) hangi model karmaşıklığı haklı? WP14-T3 ve T4 bunu Bayes çarpanı ve profil olabilirliğiyle yanıtlayabilir.
- Dinamik toparlanmanın doğurduğu küçük teğet asimetrisi (3e-3) adjointte ihmal edilirse türev hatası ne olur?

## 22. Kapsam dışı

CPB06, Yld89, HGO, Yeoh; tablo tabanlı "genel" malzeme; kullanıcı Fortran alt programı arayüzü; sinir ağı yasaları (yalnız WP06'da vekil olarak ve o etiketle).
