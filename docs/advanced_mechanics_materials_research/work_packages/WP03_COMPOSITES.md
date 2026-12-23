# WP03 — Kompozit malzemeler ve katmanlı yapılar

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

**Karar.** En yüksek mühendislik önceliği bu pakette. Bugün depo bir laminatın rijitliğini ve ilk katman kırılmasını tek noktada hesaplıyor; yapı ölçeğinde kompozit kabuk yok. Sıra: katmanlı kabuk → katman gerilmesi → ilerlemeli hasar → delaminasyonla birlikte. İlk deneysel karşılaştırma bu çalışmada yapıldı: depodaki kohezif çözücü, delikli numuneden hiçbir ayar almadan IM7/8552 dayanımını beş çapta −%2 ile +%6 arasında tahmin etti, ama bu sonuç yalnız ±45 katmanların lifleri de kırılıyor varsayımıyla geçerli (P13).

## 1. Problemin tanımı

İki kavram sürekli karıştırılıyor:

| | İlk katman kırılması | İlerlemeli kırılma |
|---|---|---|
| Soru | Hangi yükte bir katmanın ölçütü 1'e ulaşır? | Laminat hangi yükte taşıyamaz hâle gelir? |
| Hesap | doğrusal gerilme + ölçüt | hasar evrimi, yük dağılımı, yumuşama |
| Boyut etkisi | yok | var (kırılma enerjisi bir uzunluk getirir) |
| Depoda | var (nokta) [R] | yok |

Aradaki fark ölçülebilir. P13 [T], delikli [90/0/±45]3s, w/d = 6:

| d (mm) | Deney (MPa) | İlk lif kırılması (kenar gerilmesi) | Nokta gerilmesi (6 mm'ye ayarlı) | Kohezif, yalnız 0° lifleri | Kohezif, ±45 lifleri de |
|---:|---:|---:|---:|---:|---:|
| 2 | 555,7 ± 15,3 | 273,9 (−%51) | 639,9 (+%15) | 460,0 (−%17) | 563,1 (+%1) |
| 4 | 480,6 ± 21,4 | 273,9 (−%43) | 505,5 (+%5) | 381,1 (−%21) | 482,4 (+%0,4) |
| 6 | 438,7 ± 25,3 | 273,9 (−%38) | 438,7 (ayar) | 346,8 (−%21) | 431,7 (−%2) |
| 8 | 375,7 ± 15,1 | 273,9 (−%27) | 400,8 (+%7) | 328,4 (−%13) | 398,9 (+%6) |
| 10 | 373,7 ± 14,1 | 273,9 (−%27) | 376,8 (+%1) | 317,1 (−%15) | 376,3 (+%1) |

Son sütunun tokluk varsayımı ilk koşudan sonra eklendi, yani sonuç önceden kayıtlı bir tahmin değildir. WP03-T5 bunu ön kayıtla ve ikinci bir veri setiyle (Wisnom ve Hallett) tekrarlayacak.

## 2. Depodaki karşılığı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C030 | Klasik laminasyon kuramı: A, B, D, ısıl bileşenler, açı ve kalınlık türevleri | 3, 6 | `core/laminate.py:Laminate`<br>`core/laminate.py:abd_design_derivatives`<br>+1<br>`test_laminate.py`<br>`docs/vv_katalog.json` | Hiçbir plaka ya da kabuk elemanına bağlı değil. |
| C031 | İlk katman kırılması: Tsai–Wu, düzlem gerilmeli Hashin, LaRC04 (doğrusal kayma) | 3, 6 | `optimization/laminate_failure.py:first_ply_failure`<br>`core/larc04.py:LaRC04LinearShear`<br>`test_tsai_wu_admissibility.py`<br>+2<br>`prereg/ASM_K1c_larc04.md` | 3-B Hashin kaynak engeliyle duruyor; Puck ve LaRC05 yok. |
| C032 | Katmanlı plaka ve kabuk elemanı | 7 | — | Prototip P05: katmanlı MITC4, FSDT çözümüne ikinci mertebe yakınsıyor. |
| C033 | İzotropik Mindlin–Reissner plaka | 5 | `fem/plate.py:MindlinPlate`<br>`fem/plate.py:navier_deflection`<br>`test_plate.py`<br>`docs/vv_katalog.json` | Düzenli dikdörtgen ağ, tek malzeme. |
| C034 | İzotropik düz yüzlü kabuk | 5 | `fem/shell.py:FlatShell`<br>`optimization/shell_study.py:ShellPhysics`<br>`test_shell.py`<br>+3<br>`docs/vv_katalog.json` | Dikdörtgen yüzler; delme serbestliği ölçeği kapanmamış (risk R08). |
| C035 | Yoğunluk ve lif açısı tasarımı (2-B, 3-B) | 5 | `design/orientation.py:OrientedEmbed`<br>`fem/tensor_elastic.py:TensorElasticity`<br>+1<br>`test_angle3d.py`<br>+2<br>`docs/registry.md` | Yalnız uyum, hacim, kütle, maliyet; dayanım ve eğrilik kısıtı yok. |
| C036 | İlerlemeli katman hasarı | 7 | — | First-ply indeksi hasar evrimi değildir. |
| C037 | Sandviç panel, bal peteği çekirdek | 7 | — | Kaynaklar kayıtlı (Allen, NASA/CR-1999-208994), kod yok. |
| C038 | İstif tasarımı, laminasyon parametreleri, katman düşürme | 7 | — | abd_design_derivatives ilk adım için yeterli. |
| C039 | Kohezif yasa ve sıfır kalınlıklı arayüz elemanı | 4, 6 | `core/cohesive.py:CohesiveLaw`<br>`fem/mesh/interface.py:InterfaceElements`<br>+1<br>`test_cohesive.py`<br>+1<br>`prereg/ASM_Z1_cohesive.md`<br>+1 | Küçük yer değiştirme, doğrusal gövde. P13'te sınır durumları %1 içinde. |
| C040 | DCB, ENF ve MMB sürücüleri | 2, 6 | `fem/mesh/delamination.py:dcb_model`<br>`fem/mesh/delamination.py:enf_model`<br>+1<br>`test_dcb.py`<br>+3<br>`prereg/ASM_Z3_dcb.md`<br>+1 | MMB'de yayılma yükü LEFM'nin %54 üstünde: mod oranı başlangıçta donuyor. |
| C041 | VCCT ve yorulmayla delaminasyon | 7 | — | — |

Sınıflar: 1 uygulanmış ve doğrulanmış; 2 uygulanmış, doğrulaması eksik; 3 yalnız malzeme noktası ya da bölge hesabı; 4 sonlu eleman analizi var, optimizasyon bağı yok; 5 optimizasyonda var, kapsamı sınırlı; 6 deneysel ya da endüstriyel doğrulama yok; 7 yok. Bütün referanslar `02_CURRENT_CAPABILITY_MATRIX.md` içinde.

## 3. Eksik olan yetenek

- **Yapı:** katmanlı plaka/kabuk (A, B, D, kesme), sandviç, eğik ve çift eğrilikli yüz, katman gerilmesi geri kazanımı, higrotermal yük.
- **Hasar:** katman ölçeğinde evrim, çatlak bandı, boşalt–yükle, basmada lif kıvrılması, mod etkileşimi.
- **Delaminasyon:** mod oranı değişen yolda doğru enerji (MMB bugün %54 fazla), VCCT ile çapraz denetim, yorulma.
- **Tasarım:** istif, kalınlık, laminasyon parametresi, dönüş yarıçapı, katman yüzdesi, katman düşürme.

## 4. Matematiksel temel

**Katmanlı kabuk (FSDT).** Bileşkeler ve katman geri kazanımı [G]:

$$\begin{bmatrix}N\\ M\end{bmatrix}=\begin{bmatrix}A&B\\ B&D\end{bmatrix}\begin{bmatrix}\varepsilon^0\\ \kappa\end{bmatrix}-\begin{bmatrix}N_\theta\\ M_\theta\end{bmatrix},\qquad Q = k_s A_s\,\gamma,\qquad \sigma^{(k)}(z)=\bar Q^{(k)}\big(\varepsilon^0+z\kappa-\bar\alpha^{(k)}\Delta\theta\big)$$

$A, B, D$ depoda `abd_matrix` ile hazır [R]. Kesme düzeltmesi $k_s$: tek sayı (5/6) homojen kesitte doğrudur; sandviçte ve kalın farklı katmanlarda enerji eşitliğinden hesaplanır:

$$\frac{1}{(k_s A_s)_{\text{eff}}}\,Q^2 = \int_{-h/2}^{h/2} \frac{\tau(z)^2}{G(z)}\,dz,\qquad \tau(z) = -\int_{-h/2}^{z}\frac{\partial\sigma_{xx}}{\partial x}\,d\zeta$$

**İlerlemeli katman hasarı.** Düzlem gerilmede, tamamlayıcı serbest enerjiyle (Camanho, Maimí ve Dávila 2007'nin yapısı; el yazması otomatik özetle okundu [K]):

$$G = \frac{\sigma_{11}^2}{2(1-d_1)E_1}+\frac{\sigma_{22}^2}{2(1-d_2)E_2}-\frac{\nu_{12}}{E_1}\sigma_{11}\sigma_{22}+\frac{\sigma_{12}^2}{2(1-d_6)G_{12}},\qquad \varepsilon=\frac{\partial G}{\partial\sigma},\qquad \mathcal D=\sum_M \frac{\partial G}{\partial d_M}\dot d_M\ge0$$

Eşik $r_M = \max(1, \max_\tau \phi_M(\tau))$; $\phi_M$ LaRC04 indisi. Evrim $d_M(r_M)$ öyle seçilir ki eleman boyu $\ell^*$ ile harcanan enerji sabit kalsın:

$$\int_1^\infty \frac{\partial G}{\partial d_M}\frac{\partial d_M}{\partial r_M}\,dr_M = \frac{G_M}{\ell^*},\qquad \ell^* < \frac{2E_M G_M}{X_M^2}$$

Sağdaki koşul eleman boyuna üst sınırdır. IM7/8552 lif yönünde: 2 · 171,42 GPa · 81,5 kJ/m² / (2326,2 MPa)² = 5,2 mm; enine çekmede (yerinde dayanım 160,2 MPa, 0,2774 kJ/m²): 0,20 mm. İkinci sınır pratikte sağlanamaz; literatürdeki çözüm büyük elemanda dayanımı düşürmektir ve bu, rapora yazılması gereken bir kabuldür.

**Değişken mod oranlı kohezif yasa.** Bugünkü yasa λ₀, λ_f ve mod oranı B'yi hasar başlarken donduruyor. Yeni yasa hasarı enerji oranı olarak taşır, eşik ve son ayrılmayı her adımda güncel B ile hesaplar:

$$r = \max_\tau \frac{\lambda_f(B)\,(\lambda-\lambda_0(B))}{\lambda\,(\lambda_f(B)-\lambda_0(B))},\qquad d=\min(r,1),\qquad G_c(B)=G_{Ic}+(G_{IIc}-G_{Ic})B^\eta$$

Oransal yolda eski yasayla aynıdır; değişen yolda $\dot d\ge0$ tanımdan gelir.

## 5. Literatür araştırması

| Kaynak | Başlık | Erişim | Bu pakete katkısı | Bağlantı |
|---|---|---|---|---|
| Camanho ve diğerleri 2007 | Prediction of size effects in notched laminates using continuum damage mechanics | kısmen, otomatik okuyucuyla | İlk deneysel doğrulama seti: beş delik çapı, bütün girdiler aynı yazıda (P13). | [adres](https://ntrs.nasa.gov/citations/20070035071) |
| Wisnom ve Hallett 2009 | The Role of Delamination in Strength, Failure Mechanism and Hole Size Effect in Open Hole Tensile Tests | arama özeti | Kalın katman bloklarında dayanımın çapla ARTTIĞI ters boyut etkisi: delaminasyonsuz modelin yanılacağı negatif kontrol. | [adres](https://research-information.bris.ac.uk/en/publications/the-role-of-delamination-in-strength-failure-mechanism-and-hole-s/) |
| Wisnom ve diğerleri 2010 | Scaling effects in notched composites | arama özeti | Ölçekli çekme ve basma deney programı; açık kopyası var. | [adres](https://core.ac.uk/download/29025863.pdf) |
| Green ve diğerleri 2004 | Tensile Scaling Effects In Notched Composites | arama özeti | Deney matrisi: (45/90/-45/0)s, w/d = 5, delik 3,175–25,4 mm. | [adres](https://www.bristol.ac.uk/composites/media/comptest2004/proceedings/presentations/comptest_19.pdf) |
| Clarkson 2019 | Hexcel 8552 IM7 Unidirectional Prepreg 190 gsm & 35%RC Qualification Statistical Analysis Report | arama özeti | Katman ve laminat dayanımlarının istatistiği; dağıtım beyanı A (kamuya açık). | [adres](https://wichita.edu/industry_and_defense/NIAR/Documents/NCP-RP-2009-028-Rev-B-HEXCEL-8552-IM7-Uni-SAR-4-16-2019.pdf) |
| Bathe ve Dvorkin 1985 | A four-node plate bending element based on Mindlin/Reissner plate theory and a mixed interpolation | depo kaydı (burada açılmadı) | MITC4 kesme bağı; FlatShell'de var, P05 katmanlı hâlini sınadı. | [10.1002/nme.1620210213](https://doi.org/10.1002/nme.1620210213) |
| Dvorkin ve Bathe 1984 | A continuum mechanics based four-node shell element for general non-linear analysis | yalnız künye | Genel (eğik, doğrusal olmayan) MITC4. | — |
| Reddy 2004 | Mechanics of Laminated Composite Plates and Shells: Theory and Analysis | depo kaydı (burada açılmadı) | FSDT Navier çözümleri ve kayma düzeltme çarpanları. | — |
| Hashin 1980 | Failure criteria for unidirectional fiber composites | depo kaydı (burada açılmadı) | 3-B ölçüt için denklem numarası okunmadan uygulanmayacak (ASM K1a engeli). | [10.1115/1.3153664](https://doi.org/10.1115/1.3153664) |
| Puck ve Schürmann 2002 | Failure analysis of FRP laminates by means of physically based phenomenological models | depo kaydı (burada açılmadı) | WP03-T9. | [10.1016/S0266-3538(01)00208-1](https://doi.org/10.1016/S0266-3538(01)00208-1) |
| Pinho ve diğerleri 2005 | Failure Models and Criteria for FRP Under In-Plane or Three-Dimensional Stress States Including Shear Non-Linearity | depo kaydı (burada açılmadı) | LaRC04; kayma doğrusal olmayışı eklenmesi. | — |
| Camanho ve Dávila 2002 | Mixed-Mode Decohesion Finite Elements for the Simulation of Delamination in Composite Materials | yalnız künye | Değişken mod oranlı yumuşama (WP03-T4). | — |
| Benzeggagh ve Kenane 1996 | Measurement of mixed-mode delamination fracture toughness of unidirectional glass/epoxy composites with mixed-mode bending apparatus | yalnız künye | Mevcut CohesiveLaw'un tokluk ölçütü. | — |
| Hammer ve diğerleri 1997 | Parametrization in laminate design for optimal compliance | depo kaydı (burada açılmadı) | Laminasyon parametreleriyle dışbükey tasarım (WP03-T6). | [10.1016/0020-7683(96)00023-6](https://doi.org/10.1016/0020-7683(96)00023-6) |
| Allen 1969 | Analysis and Design of Structural Sandwich Panels | depo kaydı (burada açılmadı) | Sandviç kiriş ve plaka kapalı biçimleri. | — |
| Ley ve diğerleri 1999 | Facesheet Wrinkling in Sandwich Structures | depo kaydı (burada açılmadı) | Buruşma formüllerinin karşılaştırması. | — |
| Peng 2026 | Progressive Damage Analysis and Structural Optimization of Composite Laminates under Probabilistic Uncertainty | arama özeti | İlerlemeli hasar + PCE + optimizasyon birleşiminin yayımlandığını gösterir. | [10.1002/qre.70273](https://doi.org/10.1002/qre.70273) |
| Yazarı görülmedi, 2025 | (başlık görülmedi: çentikli laminatlarda ilk katman ve son dayanım, Puck tabanlı ilerlemeli hasar) | arama özeti | Açı değişkenli, ilerlemeli hasarlı tasarımın yakın örneği. | [10.1007/s00158-025-04041-8](https://doi.org/10.1007/s00158-025-04041-8) |
| Yazarı görülmedi, 2025 | Topology and fiber path optimization of composite structures: A critical review | arama özeti | Lif yolu tasarımının durumu. | [adres](https://www.researchgate.net/publication/389111753) |
| Ortiz ve Pandolfi 1999 | Finite-deformation irreversible cohesive elements for three-dimensional crack-propagation analysis | yalnız künye | Sonlu deformasyonlu kohezif eleman (gerekirse). | — |
| Schapery 1968 | Thermal expansion coefficients of composite materials based on energy principles | depo kaydı (burada açılmadı) | Etkin genleşme sınırları (WP06-T4). | [10.1177/002199836800200308](https://doi.org/10.1177/002199836800200308) |

Erişim: depo kaydı (burada açılmadı) — 9; arama özeti — 7; yalnız künye — 4; kısmen, otomatik okuyucuyla — 1. Hiçbir kaynağın tam metni baştan sona okunmadı; denklemler etiketleriyle verilmiştir.

NASA CompDam_DGD (2.7.0) bir Abaqus alt programıdır; bağımsız çalışmaz ve kodu alınmaz. Yalnız yayımlanmış sonuçları karşılaştırma adayıdır.

## 6. Alternatif yöntemlerin karşılaştırması

**Kabuk kuramı**

| Kuram | Serbestlik | Doğruluk alanı | Karar |
|---|---|---|---|
| CLT (Kirchhoff) | C¹ gerekir | a/h > 50 | yalnız kapalı biçim denetim |
| FSDT + MITC4 | 6/düğüm | a/h ≥ 10; global yanıt | **seçildi**; FlatShell'in MITC bağı ve P05 hazır |
| Yüksek mertebe kesme | 7–9/düğüm | kalın laminat | alınmaz: katman gerilmesini denge ile geri kazanmak daha ucuz |
| Katman katman (layerwise) | katmanla büyür | serbest kenar, delik çevresi | yerel 3-B model + kohezif arayüz bu işi görür |
| Sürekli ortam kabuğu | 3-B düğüm | temas, delaminasyon | WP10 sonrası yeniden değerlendirilir |

**Kırılma ölçütleri**

| Ölçüt | Ayırdığı mod | Parametre ve deney | Türev | Karar |
|---|---|---|---|---|
| Azami gerilme/gerinim | ayrı ayrı, etkileşimsiz | 5 dayanım (ASTM D3039, D6641, D3518) | kırık (max) | karşılaştırma tabanı |
| Tsai–Hill, Tsai–Wu | mod ayırmaz | 5 dayanım + F₁₂ | düzgün | var; başlangıç taraması |
| Hashin (düzlem) | 4 mod | 6 dayanım | mod içinde düzgün | var; 3-B hâli kaynak bekliyor |
| LaRC04 | kıvrılma, kırılma açısı, yerinde dayanım | + tokluk, kırılma açısı | açı aramasında kırık | **başlangıç ölçütü** (var) |
| Puck, LaRC05 | kırılma düzlemi | + eğim parametreleri | düzlem araması | P2, denklemi okunmadan yazılmaz |

**Ölçütlerin ayrıntısı.** Denklemler düzlem gerilme içindir. [R] depoda uygulanmış; [G] uygulanmadan önce kaynağından okunacak.

| Ölçüt | Başlangıç denklemi (indis = 1'de kırılma) | Parametreler ve deneyi | Güvenilir olduğu durum | Bağımsız sınama |
|---|---|---|---|---|
| Azami gerilme [G] | max(σ₁₁/X, σ₂₂/Y, \|τ₁₂\|/S_L) | X, Y (çekme, basma), S_L (±45) | tek eksene yakın | elle hesap |
| Tsai–Hill [G] | (σ₁₁/X)² − σ₁₁σ₂₂/X² + (σ₂₂/Y)² + (τ₁₂/S_L)² | aynı | çekme–basma farkı az | yayımlanmış zarf |
| Tsai–Wu [R] | F_iσ_i + F_ijσ_iσ_j | + F₁₂ (iki eksenli deney; −0,5 yalnız alışkanlık) | ön tarama; mod söylemez | kabul edilebilirlik testi |
| Hashin, lif [R] | çekme: (σ₁₁/X_T)² + (τ₁₂/S_L)²; basma: (σ₁₁/X_C)² | X_T, X_C, S_L | lif baskın | elle hesap |
| Hashin, matris [R] | çekme: (σ₂₂/Y_T)² + (τ₁₂/S_L)²; basma: (σ₂₂/2S_T)² + [(Y_C/2S_T)² − 1]σ₂₂/Y_C + (τ₁₂/S_L)² | + S_T (enine kesme) | enine çekme | elle hesap |
| LaRC04 #1, matris çekme [R] | (1−g)σ₂₂/Y_is + g(σ₂₂/Y_is)² + (τ₁₂/S_is)², g = G_Ic/G_IIc | + tokluk, katman kalınlığı | gömülü katman | raporun zarfları |
| LaRC04 #2, matris basma [R] | max_α (τᵀ/(S_T − η_Tσ_n))² + (τᴸ/(S_is − η_Lσ_n))² | + α₀ ≈ 53° | enine basma + kayma | raporun zarfları |
| LaRC04 #4, lif kıvrılması [R] | (τ₁ₘ₂ₘ/(S_is − η_Lσ₂ₘ₂ₘ))², sapmış eksende | X_C, S_is | eksenel basma + kayma | raporun zarfları |
| Puck [G] | lif arası üç mod (A, B, C), eğim p | + p⁺, p⁻ | enine basma | WWFE noktaları |
| LaRC03, LaRC05 [G] | aynı ailenin önceki ve 3-B, basınca duyarlı hâlleri | + basınçlı deney | 3-B gerilme | kaynağı açılacak |

Depodaki Hashin, Abaqus 2025 belge sayfasından yazılmış; Hashin'in 1980 makalesi okunmamış [R]. CompDam'ın hasar mekanizmaları (matris çatlağı, lif kıvrılması, lif çekme) LaRC ailesiyle aynı temeldedir; kodu alınmaz, yayımlanmış sonuçları karşılaştırma adayıdır.

Matris çatlağı ile kayma hasarı ayrı değildir: ikisi de d₂ ve d₆'yı artırır. Lif–matris etkileşimi yalnız iki yerde kurulur: lif kırılınca katmanın enine rijitliği de düşer; matris basma hasarı kıvrılma dayanımını (S_L^is) düşürür.

Kabuk kuramları için ince/kalın sorunları: *kesme kilitlenmesi* MITC ile çözülü (P05, a/h = 1000'de 0,999); *zar kilitlenmesi* yalnız eğri elemanda çıkar, düz yüzde yoktur ve bedeli geometri hatasıdır (P15 silindir +%1,8); *delme serbestliği* yapay rijitlik ister, ölçeği açık (R08).

**Delaminasyon**

| Yöntem | Çatlak başlangıcı | Çatlak yolu | Maliyet | Karar |
|---|---|---|---|---|
| Kohezif eleman | var | önceden bilinen arayüz | bölge başına ≥ 3 eleman | temel yöntem |
| VCCT | yok | ağ boyunca | ucuz | çapraz denetim (WP03-T10) |
| Faz alanı | var | serbest | yüksek | arayüz için gereksiz |

Yasa biçimi: çift doğrusal (bilineer) yasa ve Benzeggagh–Kenane ölçütü depoda [R]. Üstel yasa aynı enerjiyle başka bir yumuşama biçimi verir; ölçülmüş çekme–ayrılma eğrisi olmadan aralarında seçim yapılamaz. Üs yasalı karma mod ölçütü ancak MMB verisi isterse eklenir. Basmada arayüz hasarsız ceza rijitliğiyle ve sürtünmesiz kapanıyor [R]; sürtünmeli kapanma ve yorulmayla delaminasyon veri seçilmeden alınmaz.

**Kompozit tasarım**

| Konu | Seçenek | Türev | Karar |
|---|---|---|---|
| İstif sırası | laminasyon parametreleri, sonra gerçek istife arama. Simetrik laminatta 8 parametre; dengeliyse düzlem içi 2, eğilme 4 [G] | düzgün; ikinci adım ayrık | **P2** (T6). İki adımın farkı rapora yazılır |
| Katman kalınlığı | açı grubu başına sürekli kalınlık, sonra tam katman sayısı | var (`abd_design_derivatives`) | T6 içinde; yuvarlamadan sonra bütün kısıtlar yeniden denetlenir |
| Ayrık malzeme (DMO) | aday açı başına ağırlık ve ceza | düzgün | alınmaz: lif açısı değişkeni var, gri ağırlığın fiziksel karşılığı yok |
| Tam sayılı program | tek laminat, az katman | yok | alınmaz; T6'daki aramayla aynı iş |
| Lif yolu, değişken rijitlik (tow steering) | sürekli θ(x) alanı | açı türevi var [R] | **P2** (T7): yol eğriliği ≤ 1/R_min |
| Yolun sürekliliği, boşluk ve bindirme | yolların ayrışması | düzgün | T7'de gösterge; büyükse kalınlık sabit sayılamaz |
| En az katman yüzdesi, simetri, denge | doğrusal eşitsizlik; simetri ve denge kuruluşla | düzgün | T6 |
| Katman düşürme, bölgeler arası uyum (blending) | alt laminat kuralı | ayrık | alınmaz; çok bölgeli panel gelince. Rapor komşu bölgelerin ortak katman sayısını yazar |
| Ortak kısıtlar | frekans, burkulma (WP09-T4), ilk katman (T2) | düzgün ya da kırık | bu sırayla. Delaminasyon ve ilerlemeli hasar son denetimdir (Bölüm 11) |

Lif yolunun iki ölçüsü, θ(x, y) alanından doğrudan çıkar [T]:

$$\kappa_{yol}=\cos\theta\,\theta_{,x}+\sin\theta\,\theta_{,y},\qquad \kappa_{ayr}=-\sin\theta\,\theta_{,x}+\cos\theta\,\theta_{,y}$$

İlki şeridin bükülme eğriliğidir ve makinenin en küçük yarıçapıyla sınırlanır. İkincisi komşu yolların birbirinden uzaklaşma hızıdır; sıfır değilse boşluk ya da bindirme doğar.

## 7. Önerilen algoritma

1. **T1:** MITC4 katmanlı yüz: eleman matrisi `B_mᵀAB_m + B_mᵀBB_b + B_bᵀBB_m + B_bᵀDB_b + B_sᵀA_sB_s`; dörtgen (dikdörtgen olmayan) yüz; çarpıklık düzeltmesi.
2. **T2:** Gauss noktasında ε⁰, κ → her katmanın üst ve altında gerilme → LaRC04 / Hashin indisi → `LocalField` olarak AL ya da p-norm kısıtı; katmanlar arası kesme dengeden.
3. **T4:** Kohezif yasa; MMB kaydı yeniden koşulur.
4. **T3:** Katman hasar yasası sözleşme modeli olarak (düzlem gerilme bayrağıyla); eleman boyu `ℓ*` durumdan değil geometriden gelir.
5. **T5:** Açık delik dizisi, ön kayıtla.

## 8. Pseudocode

```text
ply_damage.evaluate(eps_ply, committed r_M, ell):
    σ̃ ← Q0 : (eps − α Δθ)                                   # effective stress
    φ_M ← larc04_indices(σ̃, in-situ strengths)
    r_M ← max(r_M_n, φ_M, 1)                                  # irreversible
    d_M ← 1 − exp(A_M(ell)(1 − r_M))/r_M      (softening law; A_M from G_M/ell, closed form or 1-D root)
    H(d) ← compliance with (1 − d_M);   σ ← H(d)⁻¹ : (eps − α Δθ)
    ℂ ← H⁻¹ + Σ_M (∂σ/∂d_M) ⊗ (∂d_M/∂r_M) (∂φ_M/∂eps)         if loading, else H⁻¹
    D ← Σ_M Y_M Δd_M ≥ 0
```

## 9. Modül ve API taslağı

```python
# fem/laminated_shell.py  (yeni; FlatShell'in çözücüsünü ve ağ sınıfını kullanır)
class LaminateSection:                       # A, B, D, A_s, kütle/alan, katman geri kazanımı
    @classmethod
    def from_laminate(cls, lam: Laminate, shear="energy") -> "LaminateSection": ...
class LaminatedShell(FlatShell): ...         # yüz başına kesit; solve() aynı autograd sözleşmesi
def ply_stresses(shell, u) -> PlyField: ...  # (ne, nq, nply, 2, 3), malzeme eksenlerinde

# core/ply_damage.py  (yeni)      class PlyDamage: ...       # sözleşme modeli, plane="stress"
# core/cohesive.py    (genişletme) CohesiveLaw(..., history="frozen" | "current")   # varsayılan "frozen"
# optimization/laminate_design.py (yeni)  LaminationParameters, PlyPercentage, Balance, TurningRadius
```

Yeni kohezif seçenek doğrulanana kadar varsayılan olmaz; mevcut kayıtlar bit düzeyinde aynı kalır.

## 10. Veri tipleri

- `LaminateSection`: A, B, D (3, 3), A_s (2, 2); yüz başına indeks (ne,), kesit tablosu küçük.
- Katman durumu: `r` (np, nply, 5): lif çekme/basma, matris çekme/basma, kayma.
- Arayüz durumu: mevcut beş alan yerine `r`, `B_last` ve birikmiş dissipasyon.

## 11. Differentiability

- Kabuk ve katman gerilmesi düzgün; açı ve kalınlık türevleri depoda (`abd_design_derivatives`).
- LaRC04'te kırılma açısı aramasıdır: indis sürekli, türev açı sıçradığında kırık. Açı parametreli p-norm ile yumuşatılabilir; hata sınırı ⌊indis · (N^{1/p} − 1)⌋ ölçülür.
- Hasar başlangıcında gerilme ve dissipasyonun türevi kırık (P09: soldan 1,015, sağdan 0) [T]; göçme yükünün türevi limit noktasında yoktur. Bu yüzden ilerlemeli hasar, tasarımda önce **son denetim** olarak kullanılır, kısıt olarak değil.

## 12. Sayısal riskler

- Kesme kilitlenmesi: tam integrasyonda a/h = 100'de çözüm 0,834'e, 1000'de 0,048'e düşüyor; MITC4'te 0,999 (P05) [T].
- Yumuşama + yer değiştirme denetimi: geri dönüş (snap-back). DCB'de depo bunu yerel açılma denetimiyle çözmüştü; genel hâli `continuation.py`'ye bağlanır.
- Yüksek ceza rijitliği arayüzde gerilme salınımı üretir: P13'te arayüz çekmesinden okunan gerilme yığılması 3,15–3,32 çıktı, kapalı biçim 3,09. Kenar gerilmesi arayüzden okunmaz.
- Delme (drilling) serbestliği ölçeği depoda açık (R08); katmanlı kabukta A₆₆ ile ölçeklenir ve duyarlılığı raporlanır.

## 13. Parametre ve birim gereksinimleri

IM7/8552 için bu pakette kullanılan küme (NTRS 20070035071 [K]): E₁ 171,42 GPa; E₂ 9,08 GPa; G₁₂ 5,29 GPa; ν₁₂ 0,32; X_T 2326,2; X_C 1200,1; Y_T 62,3; Y_C 199,8; S_L 92,3 MPa; yerinde (gömülü katman) Y_T 160,2, S_L 130,2 MPa; G₁₊ 81,5; G₁₋ 106,3; G₂₊ 0,2774; G₆ 0,7879 kJ/m². Yerinde dayanım katman kalınlığına bağlıdır; karta kalınlık olmadan yazılmaz. NCAMP istatistik raporu (105 s.) ayrı bir üretimin değerleridir ve bu kümeyle karıştırılmaz.

## 14. Doğrulama problemleri

P05 [T], [0/90/90/0], kare plaka, Navier FSDT'ye oran (n = 32): a/h = 10, 100, 1000 için 0,99977 / 0,99925 / 0,99924, mertebe 2,00; bozuk ağda 0,9995 / 0,9989 / 0,9989; [0/90] için 0,99945 / 0,99923 / 0,99923. P15 [T]: mevcut izotropik kabuk Scordelis–Lo'da −%0,5, sıkıştırılmış silindirde +%1,8.

| Kimlik | Problem | Karşılaştırılan | Referans | Eşiğin dayanağı | Durum |
|---|---|---|---|---|---|
| B02 | Scordelis–Lo çatısı | serbest kenar ortasının düşey sehimi | P15: 0,3010 (32×32), limit 0,3016; sık anılan 0,3024 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | %1 | prototip |
| B03 | Diyaframlı sıkıştırılmış silindir | yük altındaki sehim | P15: 1,858e-5 (64×64); sık anılan 1,8248e-5 (genel bilgi; kaynağı açılmadan kabul ölçütü olmaz) | ağ belirtilerek %2 | prototip |
| B04 | Açıklıklı yarım küre | yük altındaki radyal yer değiştirme | MacNeal ve Harder 1985 açılacak | %2 | planlı |
| B16 | DCB (mod I) | yük–açılma eğrisi, çatlak boyu, enerji salımı, kopma biçimi | depo kaydı ASM Z3–Z3c | ön kayıtlı eşikler | depoda |
| B17 | ENF (mod II) | yük–yer değiştirme, çatlak boyu | depo kaydı ASM Z11b | ön kayıtlı eşikler | depoda |
| B18 | MMB (karışık mod) | yayılma yükü, mod oranı | depo kaydı ASM Z12: bugün %54 fazla | ≤ %5 (WP03-T4 kabulü) | depoda |
| B27 | Açık delikli IM7/8552 laminat | beş çapta dayanım | Camanho, Maimí ve Dávila 2007 (NTRS 20070035071) | deney saçılımı %2,8–5,8 | prototip |
| B28 | Ters boyut etkisi (kalın katman blokları) | çapla artan dayanım | Wisnom ve Hallett 2009 | eğilimin işareti | planlı |
| B31 | Katmanlı plaka, Navier (FSDT) | orta sehim | w* = 0,6627 ([0/90/90/0], a/h = 10) | %0,1 (n = 32) | prototip |
| B32 | Pagano'nun 3-B laminat çözümü | σ_xz, σ_zz dağılımı | Pagano 1970 açılacak | %5 (a/h ≥ 10) | planlı |

DCB, ENF ve MMB'de dört eğri birlikte karşılaştırılır: yük–açılma, çatlak boyu, enerji salımı, kopma biçimi. Yalnız en büyük yük yetmez; Z12 bulgusu tam da yük tepesi makulken yayılmanın yanlış olabildiğini gösterdi.

## 15. Beklenen yakınsama davranışı

Kabuk sehmi h² (ölçülen 2,00), katman gerilmesi h¹–h². Kohezif çözüm, bölge başına en az üç elemanda ağdan bağımsız; P13'te ağ yarıya inince %0,02 değişti. İlerlemeli hasarda dissipasyon ağdan bağımsız, çatlak yolu ağ yönüne bağımlı kalır (çatlak bandının bilinen sınırı).

## 16. Performans beklentisi ve ölçümü

Kabuk, aynı yanıtta 3-B modele göre iki mertebe az serbestlik ister; bu bir beklentidir. Ölçülecekler: yüz başına matris süresi, katman sayısıyla geri kazanım süresi, hasarlı adımda Newton sayısı. Taban P11 düzeneğine eklenir. 24 katmanlı 64×64 yüzde katman durumu 64²·4·24·5·8 B ≈ 16 MB; bellek sınır değil.

## 17. Bağımlılıklar

Başka paketlerden beklenen: WP01-T2 (Uygunluk takımı), WP09-T1 (HistoryProblem'de teğet öngörücü, çizgi arama ve adım denetimi), WP14-T2 (İlk ölçülmüş veri setleri). Bu paketin açtığı işler: WP01-T5, WP04-T6, WP08-T4, WP09-T4, WP18-T1, WP18-T5.

## 18. Aşamalı uygulama planı

| İş | İçerik | Boyut (benzer iş: kod/test/test sayısı) | Önce | Grup | Puan | Kilometre taşı |
|---|---|---|---|:---:|---:|:---:|
| WP03-T5 | Açık delik doğrulama dizisi (IM7/8552, beş çap) | S (Z3–Z12 delaminasyon deneylerinin bir dilimi) | WP14-T2 | P0 | 4.35 | M1 |
| WP03-T1 | Katmanlı MITC4 kabuk: A, B, D, kesme rijitliği ve katman geri kazanımı | L (Kabuk FlatShell + Study (486/1150/37)) | — | P1 | 4.31 | M3 |
| WP03-T10 | VCCT ve J ile kohezif sonuçların çapraz denetimi | S (L2b J integrali (221/278/8)) | — | P1 | 3.94 | M3 |
| WP03-T4 | Değişken mod oranlı kohezif yasa | S (Z1 kohezif yasa (204/256/9)) | — | P1 | 3.79 | M3 |
| WP03-T2 | Katman gerilmesi, ilk katman kırılması ve arayüz kayması Study yanıtı olarak | M (K1c LaRC04 (265/270/11) + Study bağı) | WP03-T1 | P1 | 3.83 | M3 |
| WP03-T8 | Sandviç: çekirdek kesmesi, yüzey buruşması ve hücre içi burkulma | M (T7 cıvata (339/215/9)) | WP03-T1 | P1 | 3.75 | M3 |
| WP03-T3 | İlerlemeli katman hasarı: başlangıç, enerji ile evrim, çatlak bandı | L (D2 GTN (745/748/17)) | WP03-T1, WP09-T1, WP01-T2 | P1 | 3.79 | M3 |
| WP03-T6 | İstif tasarımı: laminasyon parametreleri, katman yüzdeleri, simetri ve denge | M (T11 kafes sistem yerleşimi (221/211/11)) | WP03-T1 | P2 | 3.48 | M3 |
| WP03-T7 | Lif yolu sürekliliği ve eğrilik kısıtı | M (açı alanı dilimi (design/orientation.py)) | WP03-T2 | P2 | 3.29 | M3 |
| WP03-T9 | Puck, LaRC05 ve 3-B Hashin | M (K1c LaRC04 (265/270/11)) | WP03-T2 | P2 | 2.90 | M3 |

Boyut, depoda bitmiş benzer bir dilimin satır sayısıyla verilir; takvim süresi verilmez.

## 19. Kabul ölçütleri

- **WP03-T1** — Navier FSDT: n = 32'de ≤ %0,1, mertebe ≥ 1,9, a/h = 10…1000; NAFEMS ya da Pagano örneklerinde katman gerilmesi; izotropik katmanda FlatShell ile ≤ 1e-12.
- **WP03-T2** — düz plakada CLT ile ≤ 1e-10; Taylor artığı 2. mertebe; Pagano kayma dağılımı.
- **WP03-T3** — tek elemanda dissipasyon = G_c · alan (≤ %1), eleman boyundan bağımsız; açık delik: beş çapın hepsinde hata ≤ %10; hasar azalmaz, D ≥ 0.
- **WP03-T4** — MMB yayılma yükü LEFM'den ≤ %5 (bugün %54); oransal yolda eski yasa ile ≤ 1e-10; D ≥ 0 her yolda.
- **WP03-T5** — kayıt önceden yazılır: girdiler, bant ve ölçüt; tahmin ile test ortalaması farkı saçılımla birlikte raporlanır.
- **WP03-T6** — yayımlanmış burkulma örneği; sürekli çözüm ile yuvarlanmış istif arasındaki fark raporlanır.
- **WP03-T7** — en küçük dönüş yarıçapı kısıtı son tasarımda ölçülür; kısıtsız tasarıma göre bedel raporlanır.
- **WP03-T8** — Allen kapalı biçimleri ≤ %1; buruşma yükü NASA/CR-1999-208994'ün formülleriyle.
- **WP03-T9** — kaynak denklemi okunmadan başlanmaz; yayımlanmış zarf noktaları.
- **WP03-T10** — DCB, ENF ve MMB'de VCCT ile enerji salımı ≤ %1; J ile VCCT farkı ≤ %1.

## 20. Mimariye uyum

`LaminatedShell`, `ShellPhysics` ile aynı Study arayüzünü kullanır; mevcut izotropik `FlatShell` değişmez ve tek katmanlı izotropik kesitte ona eşit olduğu test edilir. Katman hasarı malzeme sözleşmesindedir, çözücü bilmez. Kullanıcı arayüzü: `material: {laminate: {plies: [...], card: im7_8552}}`.

## 21. Açık bilimsel sorular

- ±45 katmanların lif kırılması hangi delik çapında ve katman kalınlığında devreye giriyor? P13'ün iki sınırı arasındaki fark (20,8–49,7 kJ/m²) bu sorudur.
- Kırılma açısı aramasının yarattığı kırıklık, artırılmış Lagrange'da gerçekten yakınsamayı bozuyor mu?
- Delaminasyon ile katman hasarı ayrı ağlarda çözüldüğünde enerji paylaşımı nasıl denetlenir?

## 22. Kapsam dışı

Darbe sonrası basma (CAI) benzetimi: temas ve açık çözücü ister; ayrıca NCAMP'ın 2008 CAI verisinde darbe düzeneği hatası bildirilmiş (CAM-RP-2013-020). Dokuma kumaş mezo modeli, üretim (kür dışı) akış benzetimi, sertifikasyon allowable'ı üretimi, kapalı ticari alt programların taklidi.
