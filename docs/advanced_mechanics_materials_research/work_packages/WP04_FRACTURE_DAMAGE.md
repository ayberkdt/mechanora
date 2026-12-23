# WP04 — Kırılma ve hasar mekaniği

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** Önce var olan faz alanı kodu hızlandırılacak ve ilk yapısal sınamasından geçirilecek; bu çalışmada geçti (P08). Ardından iki yol ayrılıyor: bilinen çatlak için J, VCCT ve büyüme (düşük maliyet, yüksek mühendislik faydası), çekirdeklenme için bağımsız dayanım yüzeyli faz alanı. XFEM, GFEM, peridinamik ve dinamik kırılma alınmıyor. Kırılma bilinçli topoloji optimizasyonu P3'te: ani yük düşüşünde ayrık adjointin **yanlış işaret** verdiği burada gösterildi (P17).

## 1. Problemin tanımı

Üç ayrı soru var ve depoda üçü de "hasar" adıyla geçebiliyor:

| Soru | Yöntem | Depoda |
|---|---|---|
| Bir parça kopup gitse kalan yapı yükü taşır mı? | fail-safe topoloji optimizasyonu: önceden seçilmiş bölgeler silinir | var, [R] (C056) |
| Malzeme noktası ne kadar yumuşadı? | sürekli ortam hasarı, GTN | var, malzeme noktası ve küçük FE [R] |
| Çatlak ne zaman ve nereye ilerler? | LEFM, kohezif, faz alanı | kısmen [R] |

İlk satır çatlak ilerlemesi değildir: enerji dengesi, tokluk ve yol içermez. Fail-safe sonucuna "kırılmaya dayanıklı" denmez.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C050 | Gerilme şiddeti, J ve etkileşim integrali (2-B, doğrusal) | 4 | `fem/mesh/jintegral.py:domain_integrals`<br>`fem/mesh/jintegral.py:williams_displacement`<br>+1<br>`test_jintegral.py`<br>`prereg/ASM_L2b_jintegral.md` | 3-B, elastik-plastik, çatlak yönü ve büyüme yok. |
| C051 | Faz alanı kırılması: AT1, AT2, spektral yarılma, tersinmezlik | 2, 6 | `core/phase_field.py:split_energy`<br>`fem/mesh/phase_field.py:PhaseFieldProblem`<br>`test_phase_field.py`<br>`prereg/ASM_P1_phase_field.md` | Depoda yapısal benchmark yok. P08: Griffith yükü %0,1 (AT2) ve %0,6 (AT1) içinde. |
| C052 | Bağımsız dayanım yüzeyli faz alanı | 7 | — | Klasik model çekirdeklenmeyi uzunluk parametresine bağlar. |
| C053 | Karışık modda çatlak yönü ve büyümesi, 3-B çatlak | 7 | — | — |
| C054 | Elastik-plastik kırılma: J direnci, CTOD, HRR | 7 | — | — |
| C055 | Yumuşamanın düzenlileştirilmesi (yerel olmayan, gradyan, mikromorfik) | 7 | — | Çatlak bandı yalnız C017'de. |
| C056 | Hasara dayanıklı (fail-safe) topoloji optimizasyonu | 5 | `optimization/fail_safe.py:FailSafeCompliance`<br>`optimization/fail_safe.py:damage_patches`<br>`test_fail_safe.py`<br>`prereg/TMD_T5_fail_safe.md` | Parça kaybı modeli; çatlak ilerlemesi ya da hasar mekaniği değildir. |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

Mevcut GTN'nin denetimi [R]:

- **Parametreler:** q₁, q₂, q₃, f₀, f_N, ε_N, s_N, f_c, f_F kullanıcıdan geliyor; hiçbiri ölçümden tanımlanmadı. Çekme eğrisi tek başına q ile f₀'ı ayıramaz (WP14-T4'ün ilk örneği).
- **İntegrasyon:** geri Euler, dört bilinmeyenli yerel Newton; başarısız olursa 200 başlangıçlı arama. Doğru ama adım büyüyünce çok yavaş (P04).
- **FE bağı:** küçük ve sonlu gerinimde var. Bugün tek adımda 5e-4 gerinime kadar kesintisiz kabul ediliyor; öngörücüyle 1e-2'ye, çekirdeklenme ve birleşme açıkken öngörücü ve çizgi aramayla 5e-2'ye çıkıyor. Yalın GTN'de 2e-2 süre sınırında kaldı [T].
- **Düzenlileştirme yok:** yumuşama başladıktan sonra yük eğrisi ağa bağlıdır.

## 3. Eksik olan yetenek

1. Faz alanında yapısal benchmark, dayanım yüzeyi ve ucuz çözücü.
2. Çatlak yönü, büyüme, eşik ve gecikme (yorulma tarafı WP08-T4).
3. Elastik-plastik J, direnç eğrisi, CTOD.
4. Yumuşamanın düzenlileştirilmesi.
5. 3-B çatlak. Talep olana kadar açılmıyor.

## 4. Matematiksel temel

**Doğrusal kırılma.** Alan integrali ve K bağı (2-B'si depoda [R]):

$$J=\int_A\big(\sigma_{ij}u_{j,1}-W\delta_{1i}\big)q_{,i}\,dA,\qquad J=\frac{K_I^2+K_{II}^2}{E'}+\frac{K_{III}^2}{2\mu}$$

En büyük çevresel gerilme yönü [G]: $\tan\frac{\theta_c}{2}=\frac14\Big[\frac{K_I}{K_{II}}-\operatorname{sgn}(K_{II})\sqrt{(K_I/K_{II})^2+8}\Big]$; salt mod II'de ∓70,5°. Bu, WP04-T6'nın ilk sınaması.

**Elastik-plastik kırılma.** HRR alanı $\sigma\sim\sigma_0\big(J/(\alpha\varepsilon_0\sigma_0 I_n r)\big)^{1/(n+1)}$ ve $\delta_t=d_nJ/\sigma_0$ [G]. J, boşalma olan yerde yol bağımsızlığını yitirir; bu yüzden J_R eğrisi yalnız denetimli büyüme bölgesinde raporlanır. Plastik bölge boyu $r_p\approx\frac{1}{2\pi}(K/\sigma_y)^2$ [G] çatlak boyu ve kalan bağ ile karşılaştırılıp yazılır; küçük değilse K değil J kullanılır. Çatlak ucu kısıtlanması (constraint) ayrı bir parametreyle değil üç eksenlilikle izlenir: $\eta=\sigma_m/\sigma_{eq}$ ve Lode açısı kırılma noktasında kaydedilir; Rice–Tracey ($\dot R/R\approx0{,}283\,e^{1{,}5\eta}\dot{\bar\varepsilon}^p$ [G]) ve Johnson–Cook kopması yalnız **gösterge** olarak bu kayda bağlanır.

**Faz alanı.** Depodaki işlevsel, Griffith enerjisinin Ambrosio–Tortorelli düzenlileştirmesi [R]:

$$\mathcal E(u,d)=\int_\Omega\big[g(d)\,\psi^+(\varepsilon)+\psi^-(\varepsilon)\big]dV+\frac{G_c}{4c_w}\int_\Omega\Big(\frac{w(d)}{\ell}+\ell\,|\nabla d|^2\Big)dV,\quad d_{n+1}\ge d_n$$

AT1: $w=d,\ c_w=\tfrac23$. AT2: $w=d^2,\ c_w=\tfrac12$.

Bir boyutta homojen çözümün tepe gerilmesi, yani modelin dayattığı dayanım [T: işlevselden elle türetildi]:

$$\sigma_c^{AT1}=\sqrt{\frac{3EG_c}{8\ell}},\qquad \sigma_c^{AT2}=\frac{9}{16}\sqrt{\frac{EG_c}{3\ell}}\quad\Longrightarrow\quad \ell_{AT1}=\tfrac38\,\ell_I,\ \ \ell_I=\frac{EG_c}{\sigma_{ts}^2}$$

**Programdaki yedi soru:**

| Soru | Cevap |
|---|---|
| ℓ fiziksel mi, sayısal mı? | Klasik AT modelinde ikisi birden olamaz. ℓ → 0 alınırsa Griffith'e yakınsar ama dayanım sonsuza gider; ℓ dayanımdan seçilirse yalnız tek eksenli çekmeyi tutturur. Örnek [T]: cam için E = 70 GPa, G_c = 10 N/m, σ_ts = 40 MPa verilince 3ℓ_I/8 = 0,164 mm; dokuz problem makalesinin AT1 için uydurduğu değer 0,16 mm [K]. |
| Tokluk ile dayanım ilişkisi? | Bağımsız iki malzeme verisi. ℓ_I, ikisinin yönettiği çatlak boyları arasındaki geçiş uzunluğudur. |
| h/ℓ ne olmalı? | h ≤ ℓ/4. Ayrık tokluk h/(2ℓ) (AT2) ya da 3h/(8ℓ) (AT1) kadar büyür; P08 bu düzeltmeyle %1 içinde. |
| Tersinmezlik nasıl korunur? | Depoda varyasyonel eşitsizlik doğrudan çözülüyor: d ≥ dₙ alt sınırı, izdüşümlü Newton ve etkin kümeyle; KKT artığı raporlanıyor [R]. Geçmiş alanı (H) seçeneği varyasyonel yapıyı bozar; yalnız karşılaştırma için. |
| Enerji dengesi nasıl denetlenir? | Dış iş = elastik + kırılma enerjisi + ani düşüşte kaybolan enerji. Üçüncü terim ayrı yazılır, sıfıra zorlanmaz. |
| Çekirdeklenme ile ilerleme nasıl ayrılır? | Sınama problemini ayırarak: düzgün gerilme → dayanım; uzun çatlak → tokluk; kısa çatlak → geçiş. |
| Ağ ve adım hassasiyeti? | İki ayrı dizi: h/ℓ sabitken ℓ; ℓ sabitken h. Yük adımı üçüncü eksendir ve sonuçla birlikte yazılır. |

**Düzenlileştirme (GTN, sünek hasar).** Mikromorfik alan $\bar p$ [G]: $\psi\mathrel{+}=\tfrac{H_\chi}{2}(p-\bar p)^2+\tfrac{A}{2}|\nabla\bar p|^2$, uzunluk $\ell_\chi=\sqrt{A/|H_{soft}|}$ mertebesinde. Yerel yasa değişmeden kalır; yalnız akma gerilmesine $H_\chi(p-\bar p)$ eklenir.

**Uç tekilliği.** Çeyrek düğümlü (quarter-point) eleman eklenmez. Alan integrali uçtaki 1/√r gerilmesini doğrudan okumaz; sıradan Q9 ağında depodaki K hatası %0,1–0,2 [R].

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Gurson 1977 | Continuum Theory of Ductile Rupture by Void Nucleation and Growth: Part I - Yield Criteria and Flow Rules for Porous Ductile Media | yalnız künye | Mevcut GTN sınıfının kaynağı. | — |
| Tvergaard ve Needleman 1984 | Analysis of the cup-cone fracture in a round tensile bar | yalnız künye | GTN'nin yuvarlak çubuk problemi (düzenlileştirme sınaması). | — |
| Shterenlikht ve Alexander 2012 | Levenberg-Marquardt vs Powell's dogleg method for Gurson-Tvergaard-Needleman plasticity model | yalnız künye | GTN yerel çözücüsünün dayanıklılığı. | [10.1016/j.cma.2012.04.018](https://doi.org/10.1016/j.cma.2012.04.018) |
| Bourdin ve diğerleri 2000 | Numerical experiments in revisited brittle fracture | yalnız künye | Mevcut modelin varyasyonel temeli. (Kullanılan .bib kaydında cilt 28 yazıyor; 48 olarak düzeltildi, yayımcı sayfasından kontrol edilmeli.) | — |
| Miehe ve diğerleri 2010 | Thermodynamically consistent phase-field models of fracture: Variational principles and multi-field FE implementations | yalnız künye | Spektral yarılma. | [10.1002/nme.2861](https://doi.org/10.1002/nme.2861) |
| Miehe ve diğerleri 2010 | A phase field model for rate-independent crack propagation: Robust algorithmic implementation based on operator splits | yalnız künye | Geçmiş alanı seçeneği (karşılaştırma için). | [10.1016/j.cma.2010.04.011](https://doi.org/10.1016/j.cma.2010.04.011) |
| Amor ve diğerleri 2009 | Regularized formulation of the variational brittle fracture with unilateral contact: Numerical experiments | yalnız künye | Hacimsel–deviatorik yarılma. | [10.1016/j.jmps.2009.04.011](https://doi.org/10.1016/j.jmps.2009.04.011) |
| Ambati ve diğerleri 2015 | A review on phase-field models of brittle fracture and a new fast hybrid formulation | yalnız künye | Çentikli plaka benchmark'ının yaygın kaynağı. | [10.1007/s00466-014-1109-y](https://doi.org/10.1007/s00466-014-1109-y) |
| Gerasimov ve De Lorenzis 2019 | On penalization in variational phase-field models of brittle fracture | yalnız künye | Tersinmezliğin ceza ile kurulması; kütüphane sınırlı Newton kullanıyor. | [10.1016/j.cma.2019.05.038](https://doi.org/10.1016/j.cma.2019.05.038) |
| Bharali ve diğerleri 2022 | A robust monolithic solver for phase-field fracture integrated with fracture energy based arc-length method and under-relaxation | yalnız künye | Tek parça çözücü adayı (WP04-T3). | [10.1016/j.cma.2022.114927](https://doi.org/10.1016/j.cma.2022.114927) |
| Kumar ve diğerleri 2020 | Revisiting nucleation in the phase-field approach to brittle fracture | yalnız künye | Dayanım yüzeyli model (WP04-T2). | [10.1016/j.jmps.2020.104027](https://doi.org/10.1016/j.jmps.2020.104027) |
| Larsen ve diğerleri 2024 | A variational formulation of Griffith phase-field fracture with material strength | yalnız künye | Dayanımın varyasyonel biçimde eklenmesi. | — |
| Kamarei ve diğerleri 2026 | Nine circles of elastic brittle fracture: A series of challenge problems to assess fracture models | kısmen, otomatik okuyucuyla | WP04-T1 ve T2'nin sınama dizisi. | [10.1016/j.cma.2025.118449](https://doi.org/10.1016/j.cma.2025.118449) |
| Dolbow ve diğerleri 2025 | Data from: Nine circles of elastic brittle fracture | arama özeti | gmsh ağları ve eğri verisi; lisans sayfası indirmeden önce okunacak. | [adres](https://research.repository.duke.edu/record/401) |
| Hageman, T. 2026 | Cohesive phase-field fracture with an explicit strength surface: an eigenstrain-based return-mapping formulation | arama özeti | Dayanım yüzeyini dönüş eşlemesiyle kuran seçenek. | [10.1016/j.engfracmech.2026.112292](https://doi.org/10.1016/j.engfracmech.2026.112292) |
| Carrara ve diğerleri 2020 | A framework to model the fatigue behavior of brittle materials based on a variational phase-field approach | yalnız künye | Yorulmalı faz alanı (P3). | [10.1016/j.cma.2019.112731](https://doi.org/10.1016/j.cma.2019.112731) |
| Borden ve diğerleri 2012 | A phase-field description of dynamic brittle fracture | yalnız künye | Dinamik kırılma (kapsam dışı, referans). | [10.1016/j.cma.2012.01.008](https://doi.org/10.1016/j.cma.2012.01.008) |
| Rice 1968 | A Path Independent Integral and the Approximate Analysis of Strain Concentration by Notches and Cracks | yalnız künye | J integrali. | [10.1115/1.3601206](https://doi.org/10.1115/1.3601206) |
| Lorentz ve Andrieux 1999 | A variational formulation for nonlocal damage models | yalnız künye | Yumuşama düzenlileştirmesi (WP04-T5). | [10.1016/S0749-6419(98)00057-6](https://doi.org/10.1016/S0749-6419(98)00057-6) |
| Peerlings ve diğerleri 2001 | A critical comparison of nonlocal and gradient-enhanced softening continua | yalnız künye | Yerel olmayan ve gradyan modellerin farkı. | — |
| Ortiz ve Pandolfi 1999 | Finite-deformation irreversible cohesive elements for three-dimensional crack-propagation analysis | yalnız künye | Sonlu deformasyonlu kohezif eleman (gerekirse). | — |
| Jia 2025 | Stress-constrained versus fracture-based topology optimization: A comparative study | arama özeti | Kırılma bilinçli TO'nun en yakın baz çizgisi. | [adres](https://www.sciencedirect.com/science/article/pii/S004578252500221X) |
| Yazarı görülmedi, 2026 | Isotropic Failure Without Symmetry: Stochastic Fracture Topology Optimization Converges on and Rivals Bioinspired Architected Materials | arama özeti | Faz alanı kırılması içinden türev alan JAX çatısı (CRAX): özgünlük riskinin ana kaynağı. | [adres](https://arxiv.org/abs/2611.41498) |
| Yazarı görülmedi, 2026 | Memory-aware gradient enhancement for fracture-resistant topology optimization | arama özeti | Yarışan çatlak yollarında gradyanın yetersizliği. | [adres](https://arxiv.org/abs/2612.19607) |
| Yazarı görülmedi, 2026 | From stiffness to strength: brittle fracture of graded structures obtained by topology optimization | arama özeti | Kırılmayı yalnız tasarım sonrası değerlendiren çalışma. | [10.1007/s00419-026-03223-0](https://doi.org/10.1007/s00419-026-03223-0) |
| Yazarı görülmedi, 2024 | Adaptive topology optimization for enhancing resistance to brittle fracture using the phase field model | arama özeti | Uyarlanabilir ağ + faz alanı + TO. | [adres](https://www.sciencedirect.com/science/article/abs/pii/S0045782524004936) |
| Jia ve diğerleri | Controlling the fracture response of structures via topology optimization: From delaying fracture nucleation to maximizing toughness | arama özeti | Yoğunluk tabanlı, kırılma yanıtını denetleyen TO: WP04-T7'nin baz çizgisi. | [adres](https://par.nsf.gov/servlets/purl/10492195) |
| Noii ve diğerleri 2023 | Level-Set Topology Optimization for Ductile and Brittle Fracture Resistance Using the Phase-Field Method | arama özeti | Seviye kümesi + faz alanı + adjoint; sünek ve gevrek. | [adres](https://arxiv.org/abs/2302.12583) |
| Desai ve diğerleri | Topology optimization of structures undergoing brittle fracture | arama özeti | Francfort–Marigo modeliyle şekil türevi; cezalı tersinmezlik. | [adres](https://katalog.lib.cas.cz/KNAV/EdsRecord/edsair,edsair.doi.dedup.....748c6b6ac6e465a1b8eb51f593e346a6) |
| Yazarı görülmedi, 2024 | Gradient-free neural topology optimization: Towards effective fracture-resistant designs | arama özeti | Önceki adjoint türetimlerinin düzgün hedef varsaydığını, kırılmada bunun geçmediğini yazıyor: P17'nin nitel karşılığı. | [adres](https://arxiv.org/abs/2403.04937) |
| Yazarı görülmedi | (başlık görülmedi: kayma düzeltmeli GTN ile sünek kırılmaya dayanıklı TO, sonlu gerinim, yola bağlı adjoint) | arama özeti | GTN'li tasarım zaten yayımlanmış. | [adres](https://par.nsf.gov/servlets/purl/10325096) |
| Yazarı görülmedi, 2022 | On tailoring fracture resistance of brittle structures | arama özeti | Enerji salımını toplayan, arayüzle zenginleştirilmiş seviye kümesi TO. | [adres](https://repository.tudelft.nl/record/uuid:eb65ef6d-b2da-4aa7-b52d-0cad956218d6) |
| Forest 2009 | Micromorphic approach for gradient elasticity, viscoplasticity, and damage | yalnız künye | Yumuşamanın düzenlileştirilmesi (WP04-T5). | — |

Erişim: yalnız künye — 19; arama özeti — 13; kısmen, otomatik okuyucuyla — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

## 6. Alternatif yöntemlerin karşılaştırması

| Yöntem | Uygulama büyüklüğü (depoya göre) | Doğruluk | Maliyet | 3-B | Tasarım türevi | Karar |
|---|---|---|---|---|---|---|
| J, etkileşim integrali, VCCT | S (J var) | K'da %1 altı | tek doğrusal çözüm | çatlak cephesi ağı gerekir | düzgün, çatlak sabitken | **P1** |
| Kohezif arayüz | S (var) | yol biliniyorsa çok iyi (P13) | bölge başına ≥ 3 eleman | uygun | olaylarda kırık | **P1** |
| Faz alanı, AT1/AT2 | var | büyüme iyi, çekirdeklenme ℓ'ye bağlı | h ≤ ℓ/4; 100 mm parçada ℓ_I = 1 mm için 1,1e6 (2-B), 1,2e9 (3-B) eleman [T] | pratikte küçük parça | sıçrama (P17) | **P1**, 2-B |
| Faz alanı + dayanım yüzeyi | M | ikisi birden | aynı | aynı | aynı | P2 |
| Gradyan / yerel olmayan hasar | L | sünek yumuşama | ek bir alan | uygun | düzgün, sıçrama yoksa | P2 (T5) |
| Ayrık çatlak + yeniden ağ örme | M | K'da çok iyi | yeniden ağ | zor | ağ değişiminde kopar | yalnız 2-B büyüme (T6) |
| XFEM, GFEM | XL | iyi | integrasyon ve koşul sorunu | çatlak birleşmesi zor | bilinmiyor | alınmaz |
| Gömülü süreksizlik | L | orta | düşük | yol izleme ister | — | alınmaz |
| Peridinamik | XL | çekirdeklenme parametre ister | en yüksek | uygun | — | alınmaz; gerekirse dış kod |

Uyarlamalı ağ bu tabloda ayrı satır değil: yalnız faz alanının maliyetini düşürür ve durum taşımayı gerektirir; WP11-T4 bittikten sonra 2-B'de denenir.

**Kırılmaya duyarlı tasarım: hangi hedef?**

| Hedef | Ne ölçer | Türev | Karar |
|---|---|---|---|
| Varsayımsal çatlakta G ya da K sınırı | verilen çatlak büyür mü | düzgün: çatlak sabit | **ilk adım**; çatlak yerleri küme olarak verilir, KS ile toplanır |
| Tepe yük | limit noktası | kapalı formül (WP09-T2) | ikinci adım |
| Kopma işi | bütün yol | sıçrama terimi gerekir (P17) | T7, araştırma |
| Hasar birikimi | hasar alanının integrali | başlangıçta kırık | yalnız tepe yükten önce anlamlı |
| Kalan rijitlik, kalan taşıma yükü | hasarlı yapının yanıtı | hasar yolu sabitse düzgün | son denetim |
| Yerel kusura dayanıklılık | bir bölge yok olursa | düzgün | **var** (fail-safe); enerji ve tokluk içermez |
| Çatlak durdurma, kırılma yolu | çatlağın nereye gittiği | yol değişince yok | alınmaz; ayrık seçenekler karşılaştırılır |

Çatlağın yolu parametreyle ayrık biçimde değişirse (başka bir deliğe sapma) tepe yük kırılır, kopma işi sıçrar. Her yolun kendi türevi vardır; en iyi yolun tek bir türevi yoktur.

Faz alanının varsayılan çözüm **olmadığı** iki durum: yol önceden biliniyorsa kohezif daha ucuz ve daha doğru; yalnız "bu çatlak büyür mü" soruluyorsa J yeterli.

## 7. Önerilen algoritma

1. **T1:** `split_energy`'nin düzlem gerinim hâli kapalı biçimde (2×2 özdeğer): teğet nokta başına 12,8 µs → 0,57 µs, fark 3e-16 [T]. Sonra dokuz problemin 1, 2, 4, 5 ve 8'i.
2. **T3:** Ardışık çözüme aşırı gevşetme ve Anderson ivmesi; yakınsamazsa enerji inişli tek parça Newton. Hedef: adım başına en çok 227 olan ardışık iterasyonu en az 3 kat azaltmak.
3. **T2:** Dayanım yüzeyli modelde ek dış kuvvet terimi $c_e$; katsayıları kaynağın denklemi okunmadan yazılmaz.
4. **T4–T6:** J'nin gerilme gücü biçimi, yön ölçütü, 2-B'de adım adım büyüme.
5. **T5:** Mikromorfik alan, HistoryProblem'in yanına ikinci bir skaler alan olarak ve ardışık çözülür.

## 8. Pseudocode

```text
phase_field_step(δ_{n+1}, u_n, d_n):
    u, d ← u_n + affine predictor, d_n
    for it in 1..max:
        u ← newton_u(d; split energy, closed form)
        d* ← bound_newton_d(u; lower = d_n, upper = 1)          # KKT residual reported
        d ← d + ω (d* − d), clipped to [d_n, 1]                 # ω > 1 over-relaxation, ω ← 1 if the energy rises
        if E(u, d) did not fall: ω ← 1; repeat from the last accepted pair
        stop if |ΔE| / E ≤ 1e-8 and ‖r_u‖, KKT below their own scales
    report: E_el, E_frac, external work, lost energy = ΔW_ext − ΔE_el − ΔE_frac
```

## 9. Modül ve API taslağı

```python
# core/phase_field.py (genişletme)
def split_energy(eps, lam, mu, split="spectral" | "volumetric_deviatoric", plane: bool = False) -> SplitEnergy: ...
# fem/mesh/phase_field.py (genişletme)
class PhaseFieldProblem:
    def step(self, prescribed, *, relaxation: float | None = None, monolithic: bool = False) -> PhaseFieldStep: ...
# fem/mesh/crack_growth.py (yeni, T6)
def kink_angle(K_I, K_II, criterion="max_hoop") -> float: ...
def grow(mesh_builder, law: ParisLaw, a0, load, max_steps) -> CrackPath: ...
# core/strength_surface.py (yeni, T2)
class DruckerPragerStrength: ...        # sigma_ts, sigma_cs -> yüzey; ölçülmüş değer kaynağıyla
```

## 10. Veri tipleri

- Alanlar: `u` (nn, d), `d` (nn,), alt sınır `d_n` (nn,). Yarılma sonucu `SplitEnergy(psi_plus, psi_minus, s_plus, C_plus)`.
- `CrackPath`: uç koordinatları, a, K_I, K_II, ΔN; JSON'a yazılır.
- Dayanım: σ_ts, σ_cs (Pa), tokluk N/m, uzunluk m.

## 11. Differentiability

Kırılma, bu programın türev bakımından en sorunlu fiziği. Ölçümler:

- **Hasar başlangıcı:** kırık (P09).
- **Sabit yük altında limit noktası:** sıçrama; türev yok (P09).
- **Kopma işi W = ∫F dδ (P17)** [T]. Elastik çubuk ve kırılgan kesit; tam türev +0,500. Ayrık adjoint, 50 ile 6400 adımın hepsinde −0,495 … −0,500 veriyor. Adımı küçültmek düzeltmiyor, çünkü eksik olan terim başka:

$$\frac{dW}{dp}=\underbrace{\int\frac{\partial F}{\partial p}\,d\delta}_{\text{ayrık adjoint}}+\underbrace{(F^--F^+)\frac{d\delta_c}{dp}}_{\text{kayıp terim}}$$

İkinci terim eklenince +0,500 çıkıyor. $d\delta_c/dp$, limit noktası duyarlılığıdır ve depodaki sınırlı (bordered) sistemle hesaplanabilir (WP09-T2).

- **Viskoz düzenlileştirme** işareti ancak adım, düşüş genişliğinden küçükse düzeltir. Oran r = adım / düşüş genişliği iken hata: r ≤ 0,07'de en çok %2; 0,08–0,16'da %7–15; 0,2–0,8'de sonuç güvenilmez (0,5 yerine +0,03 … +1,35); r > 1'de işaret yanlış. Ayrıca işi büyütür: 0,505 yerine 0,531–0,709.

Bu yüzden "adjoint sonlu farkla doğrulandı" cümlesi, düşüşü içeren bir adım aralığında ve en az üç adım boyuyla gösterilmeden kabul edilmez. Klasik gradyanın kırılmada düzgün olmayan hedefe uygulandığı literatürde de yazılıyor (arXiv 2403.04937 [A]).

## 12. Sayısal riskler

- Ardışık çözümün erken durdurulması: enerji hâlâ düşerken adımı kabul etmek tepe yükünü büyütür.
- Boşluk elemanlarında sahte çatlak: yoğunluk düşükken G_c ve E aynı üsle azalmazsa σ_c değişir. Tasarımda ikisinin üssü birlikte seçilir.
- Yarılmanın ağ yönü etkisi: yapısal ağda 45° çatlakta tokluk artar; dönmüş ağ sınaması.
- GTN'de f → f_F: yerel sistem tekilleşir; öğe silme yok, son geçerli durum raporlanır.

## 13. Parametre ve birim gereksinimleri

| Parametre | Birim | Deney |
|---|---|---|
| K_Ic, J_Ic | Pa·√m, N/m | ASTM E399, E1820 (standart metni açılmadı; numara genel bilgi) |
| G_c (gevrek) | N/m | DCB, SENB |
| σ_ts, σ_cs | Pa | çekme (yüzey kusuru saçılımıyla), basma |
| ℓ | m | AT1/AT2'de seçim; dayanımdan türetilirse yazılır |
| q₁, q₂, q₃, f₀, f_N, ε_N, s_N, f_c, f_F | — | çentikli çubuk dizisi + boşluk ölçümü |

## 14. Doğrulama problemleri

P08 [T], çentikli plaka, depodaki J ile hesaplanan Griffith yer değiştirmesine oran:

| ℓ | AT2 | AT1 |
|---:|---:|---:|
| 0,04 | 1,018 | 0,975 |
| 0,02 | 0,999 | 0,994 |

Yük adımı Griffith yer değiştirmesinin %2'si, yani sonuçların çözünürlüğü de o mertebede. Sınama önceden kayıtlı değildi; WP04-T1 bunu ön kayıtla ve üçüncü bir ℓ ile tekrarlar.

Dokuz problemden bugünkü kodla koşulabilenler: 1 (tek eksenli çekme), 2 (iki eksenli çekme), 4 (saf kayma kırılması), 5 (kenar çentiği), 8 (DCB). Yazarların AT1 için bulduğu: 1'i ancak ℓ uydurulunca tutturuyor, 2'de kalıyor, 4'te birkaç yüzde, 8'de yaklaşık doğru [K]. Bizim AT1 de 2'de kalmalı; kalmazsa hata bizdedir (negatif kontrol).

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B19 | Kompakt çekme numunesi | K(a), J, yük–açılma | Peterson/Tada tipi K bağıntısı (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | %1 (K) | planlı |
| B20 | Tek kenar çentikli numune | K, J, yol bağımsızlığı | Gross ve Srawley 1964 (depo kaydı) | ön kayıtlı eşikler | depoda |
| B21 | Çentikli plakada faz alanı kırılması | tepe yer değiştirmesi / Griffith, çatlak yolu, enerji | P08: ℓ = 0,02'de 0,999 (AT2) ve 0,994 (AT1) | yük adımı %2 δ_G | prototip |
| B22 | Gevrek kırılmanın dokuz problemi | kritik yükler, çatlak yeri | Kamarei ve diğerleri 2026; ağ ve eğri verisi Duke deposunda | %5 (kapalı biçimliler) | planlı |
| B26 | Ağdan bağımsız hasar | dissipasyon, yük–yer değiştirme | G_c · alan | %1 | depoda |

## 15. Beklenen yakınsama davranışı

J: h² (ölçülmüş [R]). Faz alanı enerjisi: h/ℓ'de birinci mertebe (ayrık tokluk düzeltmesi), ℓ/L'de birinci mertebe. Tepe yer değiştirmesi yük adımından küçük çözünmez. Mikromorfik alanla yük eğrisi üç ağda çakışır; düzenlileştirme kapalıyken çakışmaz ve bu da ölçülür.

## 16. Performans beklentisi ve ölçümü

P08 [T]: 3920 Q4'te sürenin %69'u yarılmada, %17'si hasar çözümünde, %6'sı çarpanlamada. Kapalı yarılmayla ilk pay 22 kat küçülür; bundan sonra sınır ardışık iterasyon sayısıdır. Ölçülecekler: adım başına ardışık iterasyon, nokta başına yarılma süresi, tepe belleği. Tek koşu bugün 71–333 s.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP01-T2 (Uygunluk takımı), WP03-T10 (VCCT ve J ile kohezif sonuçların çapraz denetimi), WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi), WP11-T1 (Eleman çarpımlarının iki adımda kurulması (yedi yer)), WP11-T3 (Sıkışmaz plastik akış için F-bar ya da karma u–p (HistoryProblem)), WP15-T1 (Genel geçmiş adjointi), WP15-T4 (Olay kuralı). Bu paketin açtığı işler: WP07-T5.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP04-T1 | Faz alanı: kapalı biçimli yarılma ve yapısal benchmark dizisi | S (P1 faz alanı (474/537/8)) | WP11-T1 | P1 | 3.77 | M4 |
| WP04-T6 | Karışık modda çatlak yönü ve adım adım büyüme | M (L2b J integrali (221/278/8)) | WP03-T10 | P1 | 3.25 | M4 |
| WP04-T4 | Elastik-plastik J, direnç eğrisi ve üç eksenlilik ölçümü | M (L2b J integrali (221/278/8)) | WP01-T2, WP11-T3 | P1 | 3.52 | M4 |
| WP04-T3 | Faz alanı çözücüsü: hızlandırılmış ardışık ve monolitik adımlar | M (P1 faz alanı (474/537/8)) | WP04-T1 | P2 | 3.15 | M4 |
| WP04-T2 | Bağımsız dayanım yüzeyli faz alanı | M (P1 faz alanı (474/537/8)) | WP04-T1, WP04-T3 | P2 | 3.42 | M4 |
| WP04-T5 | Yumuşamanın düzenlileştirilmesi: GTN ve sünek hasar için mikromorfik alan | L (P1 faz alanı (474/537/8) + D2 GTN) | WP09-T1, WP11-T3 | P2 | 3.12 | M4 |
| WP04-T7 | Kırılma bilinçli topoloji optimizasyonu | L (Sürünme TO (263/344/14) + P1) | WP04-T2, WP15-T1, WP15-T4 | P3 | 2.65 | M7 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP04-T1** — mevcut sonuçlarla ≤ 1e-12; çentikli plakada Griffith yükü ≤ %3 (ℓ → 0 dizisi); dokuz sınama probleminin 1, 2, 4, 5 ve 8'i koşar, kalanı açıkça NOT VERIFIED.
- **WP04-T2** — iki eksenli çekmede kapalı biçim ≤ %5; AT1 aynı problemde kalır (negatif kontrol).
- **WP04-T3** — aynı çözüm (enerji ≤ 1e-8 göreli); adım başına ardışık iterasyon en az 3 kat azalır (bugün 227'ye kadar).
- **WP04-T4** — yol bağımsızlığı (monoton yükte) ≤ %1; HRR alanının üssü; küçük ölçekli akmada K²/E'.
- **WP04-T5** — üç ağda yük–yer değiştirme eğrisi tepe sonrasında ≤ %3 farklı; düzenlileştirme kapalıyken ağ bağımlılığı ölçülür (negatif kontrol).
- **WP04-T6** — eğik çatlakta kapalı biçim yön ≤ 1°; yayımlanmış bir eğri yol.
- **WP04-T7** — gerilme kısıtlı tasarıma karşı bağımsız faz alanı analizinde iş artışı; başlangıç ve işlemci yolu taraması ile saçılım.

## 20. Mimariye uyum

`PhaseFieldProblem` ve `HistoryProblem` ayrı kalır; ortak olan öngörücü ve çizgi aramadır (`solvers/newton.py`). J, yalnız `ElasticProblem` ve `HistoryProblem` sonuçlarını okur. Faz alanı Study yanıtı **olmaz**; tasarım bağı WP04-T7'de ayrı bir araştırma kaydıyla açılır.

## 21. Açık bilimsel sorular

- Sıçrama terimi eklenmiş adjoint, çok boyutlu faz alanında ve birden çok ani düşüşte kullanılabilir mi? Hangi çatlağın önce ilerlediği değişince $\delta_c$'nin kendisi kırılır.
- Dayanım yüzeyli modelde h/ℓ gereği AT1'dekiyle aynı mı?
- Eklemeli imalat yüzey kusuru, dayanım yüzeyine mi yoksa başlangıç çatlağına mı yazılmalı?

## 22. Kapsam dışı

XFEM, GFEM, gömülü süreksizlik, peridinamik; dinamik ve yorulmalı faz alanı; anizotropik ve termomekanik kırılma; 3-B çatlak büyümesi; ağırlık fonksiyonu ve T-gerilmesi (el kitabı yeterli); Lemaitre modeli (GTN ve çatlak bandı varken üçüncü bir hasar yasası gereksiz). Fail-safe optimizasyonun kırılma mekaniği diye sunulması.
