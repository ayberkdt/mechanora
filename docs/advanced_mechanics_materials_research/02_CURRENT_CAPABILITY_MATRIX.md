# 02 — Mevcut yetenek matrisi

Her satır denetlenen commit'teki (`c592772`) kod sembolüne, teste ve belgeye bağlıdır. Referansların varlığı betikle kontrol edildi. Makinece okunur hâli: [`schemas/capability_matrix.json`](schemas/capability_matrix.json).

**Bu tablo denetim günündeki durumdur ve değiştirilmez.** 24 Aralık 2026'da sınıfı değişen kompozit ve dinamik satırları:

| Kimlik | Yetenek | Denetimde | Şimdi | Kayıt |
|---|---|:---:|:---:|---|
| C030, C031 | Laminasyon kuramı, ilk katman kırılması | 3 | 5 | SD1, SD2: kabuğun her katmanı için tasarım kısıtı |
| C032 | Katmanlı kabuk elemanı | 7 | 5 | SD1, SD2, SD8; ikinci bir ekibin kodu (pyfe3d) ve NAFEMS R0031 ile karşılaştırıldı |
| C036 | İlerlemeli katman hasarı | 7 | 4 | SD3; dokuz delikli deneyle karşılaştırıldı, %10 ölçütü iki delikte tutmadı |
| C037 | Sandviç panel | 7 | 5 | SD5; deneyle karşılaştırılmadı |
| C038 | İstif tasarımı, laminasyon parametreleri | 7 | 5 | SD6; katman düşürme yok |
| C039, C040 | Kohezif yasa, MMB | 4 | 4 | SD4: %54 sapma kapandı; kırılma mekaniğiyle fark %4'ün altında |
| C041 | Kapanma tekniği (VCCT) ve yorulmayla delaminasyon | 7 | 4 | SD4 yalnız kapanma tekniği; yorulma yok |
| C106 | Kabuk ve kompozit burkulması, kusura duyarlılık | 7 | 4 | SD1, SD11, SD12; Koiter katsayıları (a, b) hesaplanmıyor, yol izleniyor |
| C133 | Şok tepki spektrumu, etkin kütle, taban hareketi | 7 | 4 | SD9; Craig–Bampton ve çok eksenli tayf yok |

Öteki değişiklikler [18_PROGRESS_REPORT.md](18_PROGRESS_REPORT.md) içinde.

## Sınıflar

| Sınıf | Anlamı | Satır |
|:---:|---|---:|
| 1 | uygulanmış ve doğrulanmış | 16 |
| 2 | uygulanmış, doğrulaması eksik | 4 |
| 3 | yalnız malzeme noktası ya da bölge hesabı | 9 |
| 4 | sonlu eleman analizi var, optimizasyon bağı yok | 22 |
| 5 | optimizasyonda var, kapsamı sınırlı | 25 |
| 6 | deneysel ya da endüstriyel doğrulama yok | 3 |
| 7 | yok | 31 |

Toplam 110 satır. Sınıf 6 (deneysel doğrulama eksik) ikinci etiket olarak da kullanıldı; birlikte sayınca 27 satır.

Sınıf, yeteneğin **bugünkü sınırını** söyler, değerini değil. "4" etiketli kohezif arayüz, "1" etiketli bir yardımcı fonksiyondan çok daha ileri bir iştir.

Yollar kısaltılmıştır: kod `src/toporlogy/`, testler `tests/toporlogy/`, `prereg/` ise `docs/foundations/prereg/` altındadır.

## Paketlere dağılım

| Paket | Konu | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [WP01](work_packages/WP01_CONTINUUM_MECHANICS.md) | Sürekli ortam ve tensör | 3 | · | · | 1 | · | · | 3 |
| [WP02](work_packages/WP02_CONSTITUTIVE_MODELS.md) | Malzeme modelleri | 1 | 1 | 3 | 4 | 4 | · | 1 |
| [WP03](work_packages/WP03_COMPOSITES.md) | Kompozit | · | 1 | 2 | 1 | 3 | · | 5 |
| [WP04](work_packages/WP04_FRACTURE_DAMAGE.md) | Kırılma ve hasar | · | 1 | · | 1 | 1 | · | 4 |
| [WP05](work_packages/WP05_CRYSTAL_PLASTICITY.md) | Kristal plastisitesi | · | · | 1 | · | · | · | 2 |
| [WP06](work_packages/WP06_MULTISCALE.md) | Çok ölçek | · | · | 1 | 2 | 2 | · | 2 |
| [WP07](work_packages/WP07_METAMATERIALS.md) | Kafes | · | · | · | · | 1 | · | 1 |
| [WP08](work_packages/WP08_FATIGUE_CREEP.md) | Yorulma ve sürünme | · | · | 1 | 2 | 1 | · | 1 |
| [WP09](work_packages/WP09_NONLINEAR_STABILITY.md) | Kararlılık | · | · | · | 3 | 3 | · | 1 |
| [WP10](work_packages/WP10_CONTACT_JOINTS.md) | Temas ve bağlantı | · | · | 1 | 1 | · | · | 1 |
| [WP11](work_packages/WP11_ADVANCED_FEM.md) | İleri FE | 3 | · | · | 3 | 1 | · | 1 |
| [WP12](work_packages/WP12_STRUCTURAL_DYNAMICS.md) | Dinamik | · | · | · | 1 | 3 | · | 2 |
| [WP13](work_packages/WP13_MATERIAL_SCIENCE.md) | Malzeme bilimi | · | · | · | 2 | 2 | · | 1 |
| [WP14](work_packages/WP14_IDENTIFICATION_DATA.md) | Tanımlama ve veri | 1 | · | · | · | · | 3 | 1 |
| [WP15](work_packages/WP15_DIFFERENTIABLE_MECHANICS.md) | Türev ve optimizasyon | 4 | · | · | · | 4 | · | 2 |
| [WP16](work_packages/WP16_SCIENTIFIC_ASSURANCE.md) | Bilimsel güvence | 3 | · | · | · | · | · | 1 |
| [WP17](work_packages/WP17_HPC.md) | HPC | 1 | 1 | · | 1 | · | · | 1 |
| [WP18](work_packages/WP18_DEMONSTRATORS.md) | Demonstratör | · | · | · | · | · | · | 1 |

Okuma: ilk sınıf (uygulanmış ve doğrulanmış) tensör, eleman, çözücü ve optimize edicide toplanıyor. Malzeme, kompozit ve ömürde ağırlık 3 ve 4'te: yasa var, tasarıma bağ yok. Kristal, dinamik ve demonstratörde 7 baskın.

## Tam tablo

### WP01 — Sürekli ortam ve tensör

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C001 | Tensör cebiri: Voigt, Mandel, izdüşüm, değişmez, döndürme | 1 | `core/tensor.py:stress_to_voigt`<br>`core/tensor.py:stiffness_to_mandel`<br>`core/tensor.py:volumetric_projector`<br>`core/tensor.py:rotate4`<br>`core/tensor.py:lode_angle`<br>`test_tensor.py`<br>`test_invariants.py`<br>`foundations/TENSOR_CONTRACT.md` | Üçüncü mertebe tensör işlemi yok; bugün ihtiyaç da yok. |
| C002 | Spektral tensör fonksiyonları: tekrarlı özdeğer, birinci ve ikinci Fréchet türevi, VJP, HVP | 1 | `core/spectral.py:spectral_function`<br>`core/spectral.py:spectral_frechet`<br>`core/spectral.py:spectral_vjp`<br>`core/spectral.py:spectral_second`<br>`core/spectral.py:spectral_hvp`<br>`test_spectral.py`<br>`test_spectral_second.py`<br>`prereg/T_spectral.md` | Logaritmik gerinim köprüsünün iki yapı taşı hazır. |
| C003 | Sonlu deformasyon kinematiği: F, kutupsal ayrışım, gerinim ve gerilme ölçüleri | 1 | `core/tensor.py:deformation_state`<br>`core/tensor.py:polar_decomposition`<br>`core/tensor.py:hencky_strain`<br>`core/tensor.py:cauchy_from_pk2`<br>`test_tensor.py`<br>`test_tensor_cofactor.py`<br>`test_frame_invariance.py`<br>`foundations/TENSOR_CONTRACT.md`<br>`foundations/NONLINEAR_CONTINUUM.md` | Biot gerinimi ayrı fonksiyon değil; U − I olarak bir satır. |
| C004 | Çarpımsal ayrıştırma F = Fe Fp (J2, Perzyna, GTN) | 4, 6 | `core/finite_plasticity.py:FiniteJ2Hencky`<br>`core/finite_plasticity.py:FinitePerzynaHencky`<br>`core/finite_plasticity.py:FiniteGTNHencky`<br>`test_finite_plasticity.py`<br>`test_finite_perzyna.py`<br>`test_fea_finite_history.py`<br>`prereg/ASM_F1_finite_j2.md`<br>`prereg/ASM_F2_finite_perzyna.md` | Isıl çarpan Fθ yok. |
| C005 | Eğrisel koordinatlar, kovaryant ve kontravaryant bileşenler | 7 | — | Yalnız eğri kabuk isterse gerekli. |
| C006 | Nesnel gerilme hızları (Jaumann, Green–Naghdi, logaritmik) | 7 | — | Hipoelastik yol yok; Hencky ve çarpımsal formülasyon onu gereksiz kılıyor. |
| C007 | Küçük gerinim yasalarının sonlu gerinime taşınması | 7 | — | Prototip P03: 17 model, yaklaşık 45 satır. |

### WP02 — Malzeme modelleri

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C010 | Doğrusal elastisite: izotropik, ortotropik, genel anizotropik; koşul sayısı ve eliptiklik | 1 | `core/linear_elastic.py:ElasticTensor`<br>`core/linear_elastic.py:strong_ellipticity`<br>`core/anisotropy.py:directional_extrema`<br>`test_linear_elastic.py`<br>`test_anisotropy.py`<br>`test_elastic_conditioning.py`<br>`foundations/ELASTIC_CONDITIONING.md` | Yön uç değerleri örnekleme ve iyileştirmeyle; kanıtlanmış sınır değil (risk R03). |
| C011 | Hiperelastik yasalar: Mooney–Rivlin, Gent, Arruda–Boyce, Ogden, FiberTension | 4, 6 | `core/hyperelastic.py:MooneyRivlin`<br>`core/hyperelastic.py:Gent`<br>`core/hyperelastic.py:ArrudaBoyce`<br>`core/hyperelastic.py:Ogden`<br>`core/hyperelastic.py:FiberTension`<br>`test_hyperelastic.py`<br>`test_fea_finite_history.py`<br>`prereg/ASM_H1_hyperelastic.md` | FE denemesi MooneyRivlin ile. ArrudaBoyce N < 1 ve Ogden \|α\| < 1 sessizce kabul ediliyor (P02). |
| C012 | Büyük yer değiştirmeli topoloji optimizasyonu (SVK, neo-Hooke) | 5 | `fem/nonlinear.py:NonlinearElasticity`<br>`optimization/nonlinear.py:EndCompliance`<br>`fem/nonlinear.py:EnergyInterpolation`<br>`test_nonlinear.py`<br>`test_nonlinear_foundations.py`<br>`foundations/NONLINEAR_CONTINUUM.md` | Düzenli ağ, birim modül ölçeği, sıfırdan farklı verilen yer değiştirme yok. |
| C013 | J2 plastisitesiyle topoloji optimizasyonu, yola bağlı adjoint | 5 | `core/constitutive.py:J2Plasticity`<br>`optimization/nonlinear.py:PlasticDissipation`<br>`test_plastic_sensitivity.py`<br>`docs/vv_katalog.json` | Akma gerilmesi eleman modülüyle ölçeklenir (risk R09). |
| C014 | Fiziksel birimli plastisite ve viskoplastisite: J2, Perzyna, Drucker–Prager | 4, 6 | `core/viscoplastic.py:PhysicalJ2`<br>`core/viscoplastic.py:Perzyna`<br>`core/viscoplastic.py:DruckerPrager`<br>`test_viscoplastic.py`<br>`test_history_physical.py`<br>`test_history_more_models.py`<br>`foundations/RATE_DEPENDENT_CONSTITUTIVE.md` | NEML 1.5.4 ile ≤ 2,7e-13 (P10). |
| C015 | Çevrimsel ve anizotropik plastisite: Chaboche, Hill48 | 3, 6 | `core/cyclic_plasticity.py:Chaboche`<br>`core/cyclic_plasticity.py:Hill48`<br>`test_cyclic_plasticity.py`<br>`prereg/ASM_C1C2_cyclic_hill.md` | Depoda FE testi yok. P03 Chaboche'u LogStrain üstünden FE çubuğunda koşturdu. |
| C016 | Gözenekli plastisite: GTN, çekirdeklenme ve birleşme | 2, 6 | `core/porous_plasticity.py:GTN`<br>`core/porous_plasticity.py:porosity_limit`<br>`test_gtn.py`<br>`test_gtn_nucleation_coalescence.py`<br>`test_gtn_search.py`<br>`test_fea_gtn.py`<br>`prereg/ASM_D2_gtn.md`<br>`prereg/ASM_D2e_fea_gtn.md` | FE'de Newton ıraksaması kayıtlı (DX02), düzenlileştirme ve veri yok. |
| C017 | İzotropik hasar, çatlak bandı | 4, 6 | `core/damage.py:IsotropicDamage`<br>`core/damage.py:crack_band_width`<br>`test_damage.py`<br>`prereg/ASM_D1_damage.md` | Skaler hasar; yönlü hasar yok. |
| C018 | Johnson–Cook dayanım ve kopma | 3, 6 | `core/johnson_cook.py:JohnsonCook`<br>`core/johnson_cook.py:JohnsonCookFailure`<br>`test_johnson_cook.py`<br>`prereg/TMD_T9_materials.md` | Malzeme sözleşmesine bağlı değil, kendi durumunu taşıyor. |
| C019 | Viskoelastik topoloji optimizasyonu, sıcaklık kaydırmasıyla | 5, 6 | `core/viscoelastic.py:GeneralizedMaxwell`<br>`core/viscoelastic.py:WLFShift`<br>`optimization/viscoelastic_topology.py:ViscoelasticStructure`<br>`test_viscoelastic.py`<br>`test_viscoelastic_topology.py`<br>`test_viscoelastic_temperature.py`<br>`foundations/RHEOLOGY.md`<br>`prereg/VO_viscoelastic_topology.md` | Kendi yapı sınıfı; Study dışında. |
| C020 | Sonlu gerinimli viskoelastisite | 4, 6 | `core/finite_viscoelastic.py:FiniteMaxwellHencky`<br>`test_finite_viscoelastic.py`<br>`prereg/ASM_H2_finite_maxwell.md` | Hacimsel gevşeme yok. |
| C021 | Anizotropik ve kesirli viskoelastisite | 3, 6 | `core/viscoelastic_aniso.py:AnisotropicMaxwell`<br>`core/fractional.py:fractional_zener_modulus`<br>`test_viscoelastic_aniso.py`<br>`test_fractional.py`<br>`foundations/ANISOTROPIC_VISCOELASTICITY.md`<br>`foundations/FRACTIONAL_VISCOELASTICITY.md` | — |
| C022 | Termodinamik denetim: enerji, dissipasyon, teğet | 5 | `core/constitutive.py:drive_material_point`<br>`core/constitutive.py:energy_oracle`<br>`test_material_contract.py`<br>`test_constitutive.py`<br>`foundations/MATERIAL_CONTRACT.md` | Model model yazılmış testler; hepsini tarayan ortak takım yok (P01 28 modeli taradı, kusur bulmadı). |
| C023 | Barlat ve CPB06 aileleri; statik toparlanmalı birleşik viskoplastisite | 7 | — | Barlat yalnız sac için gerekli; birleşik model yüksek sıcaklık için gerekli. |

### WP03 — Kompozit

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C030 | Klasik laminasyon kuramı: A, B, D, ısıl bileşenler, açı ve kalınlık türevleri | 3, 6 | `core/laminate.py:Laminate`<br>`core/laminate.py:abd_design_derivatives`<br>`core/laminate.py:complementary_energy`<br>`test_laminate.py`<br>`docs/vv_katalog.json` | Hiçbir plaka ya da kabuk elemanına bağlı değil. |
| C031 | İlk katman kırılması: Tsai–Wu, düzlem gerilmeli Hashin, LaRC04 (doğrusal kayma) | 3, 6 | `optimization/laminate_failure.py:first_ply_failure`<br>`core/larc04.py:LaRC04LinearShear`<br>`test_tsai_wu_admissibility.py`<br>`test_larc04.py`<br>`test_laminate.py`<br>`prereg/ASM_K1c_larc04.md` | 3-B Hashin kaynak engeliyle duruyor; Puck ve LaRC05 yok. |
| C032 | Katmanlı plaka ve kabuk elemanı | 7 | — | Prototip P05: katmanlı MITC4, FSDT çözümüne ikinci mertebe yakınsıyor. |
| C033 | İzotropik Mindlin–Reissner plaka | 5 | `fem/plate.py:MindlinPlate`<br>`fem/plate.py:navier_deflection`<br>`test_plate.py`<br>`docs/vv_katalog.json` | Düzenli dikdörtgen ağ, tek malzeme. |
| C034 | İzotropik düz yüzlü kabuk | 5 | `fem/shell.py:FlatShell`<br>`optimization/shell_study.py:ShellPhysics`<br>`test_shell.py`<br>`test_shell_drilling.py`<br>`test_shell_reference.py`<br>`test_shell_study.py`<br>`docs/vv_katalog.json` | Dikdörtgen yüzler; delme serbestliği ölçeği kapanmamış (risk R08). |
| C035 | Yoğunluk ve lif açısı tasarımı (2-B, 3-B) | 5 | `design/orientation.py:OrientedEmbed`<br>`fem/tensor_elastic.py:TensorElasticity`<br>`design/phases.py:TensorPhases`<br>`test_angle3d.py`<br>`test_material_design.py`<br>`test_phase_angle.py`<br>`docs/registry.md` | Yalnız uyum, hacim, kütle, maliyet; dayanım ve eğrilik kısıtı yok. |
| C036 | İlerlemeli katman hasarı | 7 | — | First-ply indeksi hasar evrimi değildir. |
| C037 | Sandviç panel, bal peteği çekirdek | 7 | — | Kaynaklar kayıtlı (Allen, NASA/CR-1999-208994), kod yok. |
| C038 | İstif tasarımı, laminasyon parametreleri, katman düşürme | 7 | — | abd_design_derivatives ilk adım için yeterli. |
| C039 | Kohezif yasa ve sıfır kalınlıklı arayüz elemanı | 4, 6 | `core/cohesive.py:CohesiveLaw`<br>`fem/mesh/interface.py:InterfaceElements`<br>`fem/mesh/interface.py:CohesiveProblem`<br>`test_cohesive.py`<br>`test_interface.py`<br>`prereg/ASM_Z1_cohesive.md`<br>`prereg/ASM_Z2_interface.md` | Küçük yer değiştirme, doğrusal gövde. P13'te sınır durumları %1 içinde. |
| C040 | DCB, ENF ve MMB sürücüleri | 2, 6 | `fem/mesh/delamination.py:dcb_model`<br>`fem/mesh/delamination.py:enf_model`<br>`fem/mesh/delamination.py:propagate_mmb`<br>`test_dcb.py`<br>`test_dcb_separation.py`<br>`test_enf_tie.py`<br>`test_mmb.py`<br>`prereg/ASM_Z3_dcb.md`<br>`prereg/ASM_Z12_mmb.md` | MMB'de yayılma yükü LEFM'nin %54 üstünde: mod oranı başlangıçta donuyor. |
| C041 | VCCT ve yorulmayla delaminasyon | 7 | — | — |

### WP04 — Kırılma ve hasar

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C050 | Gerilme şiddeti, J ve etkileşim integrali (2-B, doğrusal) | 4 | `fem/mesh/jintegral.py:domain_integrals`<br>`fem/mesh/jintegral.py:williams_displacement`<br>`fem/mesh/jintegral.py:crack_mesh`<br>`test_jintegral.py`<br>`prereg/ASM_L2b_jintegral.md` | 3-B, elastik-plastik, çatlak yönü ve büyüme yok. |
| C051 | Faz alanı kırılması: AT1, AT2, spektral yarılma, tersinmezlik | 2, 6 | `core/phase_field.py:split_energy`<br>`fem/mesh/phase_field.py:PhaseFieldProblem`<br>`test_phase_field.py`<br>`prereg/ASM_P1_phase_field.md` | Depoda yapısal benchmark yok. P08: Griffith yükü %0,1 (AT2) ve %0,6 (AT1) içinde. |
| C052 | Bağımsız dayanım yüzeyli faz alanı | 7 | — | Klasik model çekirdeklenmeyi uzunluk parametresine bağlar. |
| C053 | Karışık modda çatlak yönü ve büyümesi, 3-B çatlak | 7 | — | — |
| C054 | Elastik-plastik kırılma: J direnci, CTOD, HRR | 7 | — | — |
| C055 | Yumuşamanın düzenlileştirilmesi (yerel olmayan, gradyan, mikromorfik) | 7 | — | Çatlak bandı yalnız C017'de. |
| C056 | Hasara dayanıklı (fail-safe) topoloji optimizasyonu | 5 | `optimization/fail_safe.py:FailSafeCompliance`<br>`optimization/fail_safe.py:damage_patches`<br>`test_fail_safe.py`<br>`prereg/TMD_T5_fail_safe.md` | Parça kaybı modeli; çatlak ilerlemesi ya da hasar mekaniği değildir. |

### WP05 — Kristal plastisitesi

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C060 | Schmid ve Taylor çarpanı, doku, r-değeri, Hill48 katsayısı | 3, 6 | `core/crystal.py:taylor_factor`<br>`core/crystal.py:texture`<br>`core/crystal.py:hill48_coefficients`<br>`test_crystal.py`<br>`prereg/TMD_T9_materials.md` | Kayma evrimi yok: bu kristal plastisitesi değildir. |
| C061 | Kristal plastisitesi: kayma, pekleşme, kafes dönmesi | 7 | — | Prototip P06: hıza bağlı kayma Taylor LP'ye 1/n ile yaklaşıyor. |
| C062 | Çok kristal çözücüsü (FFT, öz-tutarlı), HCP kayma sistemleri | 7 | — | — |

### WP06 — Çok ölçek

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C070 | Periyodik homojenleştirme ve duyarlılığı (ızgara, genel ağ), üç sınır koşulu | 5 | `fem/homogenization.py:homogenize_elasticity`<br>`fem/mesh/homogenization.py:homogenize_mesh_elasticity`<br>`fem/homogenization.py:homogenize_conduction`<br>`test_homogenization.py`<br>`test_mesh_homogenization.py`<br>`test_mesh_bounds.py`<br>`prereg/MH_mesh_homogenization.md`<br>`prereg/MB_mesh_bounds.md` | Doğrusal elastik ve iletim. |
| C071 | FFT önkoşullu homojenleştirme | 4 | `fem/homogenization_fft.py:homogenize_fft`<br>`test_lattice.py`<br>`prereg/TMD_T10_lattice.md` | Doğrusal elastik. |
| C072 | Ortalama alan kuramları ve sınırlar | 3 | `core/micromechanics.py:mori_tanaka_sphere`<br>`core/micromechanics.py:hs_bounds`<br>`core/micromechanics.py:required_interpolation_parameters`<br>`test_micromechanics.py`<br>`foundations/MICROMECHANICS.md` | İzotropik fazlar, küresel katkı. |
| C073 | Ters homojenleştirme (hücre tasarımı) | 5 | `optimization/cell_topology.py:optimize_cell`<br>`optimization/homogenization_responses.py:EffectiveStiffness`<br>`test_cell_topology.py`<br>`test_auxetic_cell.py`<br>`test_cell_auxetic_bounded.py`<br>`prereg/IH_inverse_homogenization.md`<br>`prereg/IAc_auxetic_bounded.md` | Doğrusal elastik hedefler; dayanım yok. |
| C074 | FE² ve doğrusal olmayan homojenleştirme | 7 | — | Prototip P07: sözleşmeye uyan RVE modeli, Hill–Mandel 2,5e-13. |
| C075 | İndirgenmiş model: POD–Galerkin, hata sınırıyla | 4 | `optimization/rom.py:PODModel`<br>`test_rom.py`<br>`docs/vv_katalog.json` | Doğrusal elastik, parametrik; hiper indirgeme yok. |
| C076 | Etkin ısıl genleşme | 7 | — | İletkenlik var (C070). |

### WP07 — Kafes

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C080 | On bir kafes, E(ρ) yasası, kademeli dolgu | 5, 6 | `core/lattice.py:LatticeLaw`<br>`core/lattice.py:cubic_moduli`<br>`design/interp.py:LatticeInterpolation`<br>`post/lattice.py:GradedLattice`<br>`test_lattice.py`<br>`prereg/TMD_T10_lattice.md` | Yönlü rijitlik hesaplanıyor, tasarım izotropik ortalamayı kullanıyor; Zener oranı uzak olan on kafes reddediliyor. |
| C081 | Kafes dayanımı, yerel burkulma, ezilme, kusur | 7 | — | Etkin rijitlik dayanım değildir. |

### WP08 — Yorulma ve sürünme

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C090 | Tek eksenli yorulma: S–N, ε–N, SWT, Goodman, rainflow, Miner; Paris büyümesi | 3, 6 | `core/fatigue.py:rainflow`<br>`core/fatigue.py:strain_life`<br>`core/fatigue.py:swt_amplitude`<br>`core/fatigue.py:paris_life`<br>`test_fatigue.py`<br>`prereg/ASM_L1_fatigue.md` | Çok eksenli ölçüt yok. |
| C091 | Rastgele titreşim yorulması: RMS von Mises, dar bant, Dirlik | 4, 6 | `core/random_vibration.py:dirlik_damage_rate`<br>`core/random_vibration.py:rms_von_mises`<br>`fem/random_response.py:random_response`<br>`test_vibration.py`<br>`prereg/TMD_T6_vibration.md` | Bir seferde tek eksen. |
| C092 | Sürünme: Norton, Norton–Bailey, sürünme-plastisite | 4, 6 | `core/creep.py:NortonCreep`<br>`core/creep.py:NortonBaileyCreep`<br>`core/creep_plasticity.py:CreepPlasticJ2`<br>`test_creep.py`<br>`test_creep_plasticity.py`<br>`test_history_more_models.py`<br>`foundations/CREEP_FORMULATIONS.md`<br>`foundations/CREEP_PLASTICITY.md` | Üçüncül sürünme ve kopma yok. |
| C093 | Sürünme altında topoloji optimizasyonu, tam geçmiş adjointi | 5, 6 | `optimization/creep_topology.py:CreepStructure`<br>`optimization/creep_topology.py:pnorm_creep_strain`<br>`test_creep_topology.py`<br>`test_creep_constraint.py`<br>`test_creep_temperature.py`<br>`prereg/CO_creep_topology.md`<br>`prereg/CT_creep_temperature.md` | Norton, 2-B, kendi sınıfı. |
| C094 | Çok eksenli yorulma, sürünme kopması, yorulma kısıtlı tasarım | 7 | — | — |

### WP09 — Kararlılık

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C100 | Newton, yük adımı, yay uzunluğu, yer değiştirme denetimi (ızgara) | 5 | `solvers/newton.py:newton`<br>`solvers/continuation.py:arc_length`<br>`solvers/continuation.py:displacement_control`<br>`test_nonlinear_solvers.py`<br>`test_continuation.py`<br>`docs/olcumler/nonlineer_cozucu.md` | Study içinde yalnız yük denetimi. |
| C101 | Limit ve çatallanma noktası, dal değiştirme | 4 | `solvers/continuation.py:locate_critical`<br>`solvers/continuation.py:switch_branch`<br>`solvers/continuation.py:TangentSpectrum`<br>`test_bifurcation.py`<br>`test_locate_zero.py`<br>`test_continuation_singular.py`<br>`prereg/R07_bordered.md`<br>`prereg/R07c_locate_zero.md` | Kafes ve ızgara modellerinde. |
| C102 | Kusur duyarlılığı | 4 | `solvers/imperfection.py:imperfection_study`<br>`solvers/imperfection.py:southwell`<br>`test_imperfection.py`<br>`docs/olcumler/burkulma_kusur_onkayit.md` | Analiz; tasarım yanıtı değil. |
| C103 | Doğrusal burkulma kısıtlı topoloji optimizasyonu | 5 | `fem/buckling.py:LinearBuckling`<br>`optimization/buckling.py:BucklingLoadFactor`<br>`optimization/buckling.py:BucklingKS`<br>`test_buckling.py`<br>`test_buckling_physics.py`<br>`test_independent_buckling.py`<br>`test_fs2019_column.py`<br>`docs/vv_katalog.json` | Özdeğer yükü göçme yükü değildir. |
| C104 | Takipçi basınç | 5 | `fem/follower.py:FollowerPressure`<br>`test_follower.py`<br>`docs/vv_katalog.json` | Tek yük durumu. |
| C105 | Genel ağda geçmişe bağlı çözücü (küçük ve sonlu gerinim) | 4 | `fem/mesh/history.py:HistoryProblem`<br>`test_history_fem.py`<br>`test_fea_finite_history.py`<br>`test_history_time_convergence.py`<br>`prereg/H_history.md`<br>`prereg/ASM_FEA_finite_history.md` | Verilen yer değiştirmede öngörücü yok: J2 çubuğu 24×6×6 ağda ikinci adımda reddediliyor (P04). |
| C106 | Başlangıç burkulma sonrası (Koiter), kabuk ve kompozit burkulması | 7 | — | — |

### WP10 — Temas ve bağlantı

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C110 | Düğümden düğüme temas, 2-B Coulomb sürtünmesi | 4 | `fem/mesh/contact.py:solve_contact`<br>`fem/mesh/contact.py:solve_friction`<br>`fem/mesh/contact.py:node_pairs`<br>`test_contact.py`<br>`test_friction.py`<br>`prereg/ASM_Z13_contact.md`<br>`prereg/ASM_Z13b_friction.md` | Eşleşen düz arayüz, küçük yer değiştirme, doğrusal gövde. |
| C111 | Ön yüklü cıvata: rijitlik, ön yük aralığı, emniyet payları, desen | 3, 6 | `core/bolted_joint.py:BoltedJoint`<br>`core/bolted_joint.py:bolt_margins`<br>`core/bolted_joint.py:pattern_loads`<br>`test_bolted_joint.py`<br>`prereg/TMD_T7_bolted_joint.md` | NASA-STD-5020B Bölüm 4.4'e kadar okundu; diş sıyrılması, levye etkisi ve yorulma yok. |
| C112 | Eşleşmeyen ağda temas, sonlu kayma, 3-B sürtünme, temaslı tasarım | 7 | — | — |

### WP11 — İleri FE

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C120 | Izgara elemanları Q4, H8 ve uyumsuz modlar | 1 | `fem/elements.py:ke_h8`<br>`fem/elements.py:ke_q4im_from_D`<br>`fem/elastic.py:Elasticity`<br>`test_fem_mms.py`<br>`test_timoshenko_cantilever.py`<br>`test_skfem_crosscheck.py`<br>`test_independent_matrices.py`<br>`docs/vv_katalog.json` | — |
| C121 | Genel ağ elemanları Q4, Q9, H8, T3, T6, T4, T10 | 1 | `fem/mesh/problem.py:ElasticProblem`<br>`fem/mesh/reference.py:ReferenceElement`<br>`fem/mesh/kernels.py:geometry`<br>`test_mesh_elements.py`<br>`test_mesh_verification.py`<br>`test_mesh_locking.py`<br>`test_fem_rates_investigation.py`<br>`foundations/MESH_TOPOLOGY.md`<br>`foundations/F4_RATES.md` | Analiz için; tasarım bağı C122. |
| C122 | Genel ağda topoloji optimizasyonu | 5 | `optimization/mesh_study.py:MeshElasticity`<br>`optimization/mesh_topology.py:optimize_mesh`<br>`test_mesh_topology.py`<br>`test_mesh_yaml.py`<br>`foundations/MESH_TOPOLOGY.md` | Yalnız uyum ve hacim. |
| C123 | Karma u–p: Taylor–Hood, Q1–P0 (B-bar eşdeğeri), sıkışmaz elastisite | 4 | `fem/mesh/mixed.py:MixedElasticity`<br>`fem/mesh/mixed.py:MixedKG`<br>`test_mixed_kg.py`<br>`test_mesh_locking.py`<br>`foundations/MIXED_FEM.md` | Doğrusal; geçmişe bağlı malzemede yok. |
| C124 | Uyarlanabilir ağ ve hata göstergeleri | 4 | `fem/mesh/adaptivity.py:solve_adaptive_poisson`<br>`fem/mesh/adaptivity.py:zz_indicators`<br>`test_adaptivity.py`<br>`foundations/ADAPTIVITY.md` | 2-B Poisson, T3; elastisite ve hedef odaklı kestirim yok. |
| C125 | Son geometrinin T10 ile bağımsız çözümü | 4 | `post/verify.py:reverify`<br>`post/verify.py:mesh_convergence`<br>`test_post_verify.py`<br>`test_t10_convergence.py`<br>`docs/olcumler/dogrulama_turu.md` | gmsh isteğe bağlı. |
| C126 | F-bar, EAS, hedef odaklı kestirim, IGA, XFEM | 7 | — | İlk ikisi gerekli, son ikisi değil (WP11). |
| C127 | Doğrusal bağlar: periyodik, eşleşmeyen düğüm, makro sıçrama | 1 | `fem/mesh/constraints.py:LinearConstraints`<br>`fem/mesh/constraints.py:periodic`<br>`test_fem_assembly_constraints.py`<br>`foundations/ASSEMBLY_CONSTRAINTS.md` | Mortar bağının oturacağı altyapı. |

### WP12 — Dinamik

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C130 | Özfrekans ve tasarımı, mod izleme | 5 | `fem/modal.py:Modal`<br>`optimization/dynamics.py:MinEigenvalueKS`<br>`optimization/mode_tracking.py:track_modes`<br>`test_modal.py`<br>`test_mode_tracking.py`<br>`test_eigen.py`<br>`foundations/EIGEN_RELIABILITY.md` | Statik u durumu yok; ızgara. |
| C131 | Harmonik yanıt ve tasarımı, hareketli taban | 5 | `fem/harmonic.py:HarmonicElasticity`<br>`fem/harmonic.py:modal_response`<br>`optimization/harmonic.py:HarmonicResponse`<br>`test_vibration.py`<br>`prereg/TMD_T6_vibration.md` | Taban uyarımı yalnız analizde. |
| C132 | Newmark ile doğrusal zaman çözümü ve dinamik uyum | 5 | `fem/dynamics_newmark.py:Newmark`<br>`optimization/transient.py:DynamicCompliance`<br>`test_newmark.py`<br>`docs/vv_katalog.json` | Sayısal sönümsüz; doğrusal. |
| C133 | Şok tepki spektrumu, Craig–Bampton, çok eksenli tayf, dönme eksenlerinde etkin kütle | 7 | — | — |
| C135 | Etkin modal kütle: bir ötelenme ekseni, statik artık düzeltmesiyle | 4 | `fem/random_response.py:RandomResponse`<br>`test_vibration.py`<br>`prereg/TMD_T6_vibration.md` | Kiriş sonucu 0,6131 ile sınanmış; altı rijit yön ve genel ağ yok. |
| C134 | Doğrusal olmayan dinamik, açık zaman adımı | 7 | — | — |

### WP13 — Malzeme bilimi

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C140 | Kür, kristallenme ve plakada artık gerilme | 4, 6 | `core/cure.py:KamalSourour`<br>`fem/mesh/cure_slab.py:CureSlab`<br>`core/thermoplastic.py:CrystallisingThermoElasticPoint`<br>`test_cure.py`<br>`test_cure_slab.py`<br>`test_thermoplastic.py`<br>`foundations/CURE_AND_CRYSTALLISATION.md`<br>`foundations/CURE_SLAB.md` | — |
| C141 | Kararlı ve zamana bağlı ısı, akış, birleşik ısı geçişi tasarımı | 5 | `fem/steady_heat.py:SteadyHeat`<br>`fem/transient_heat.py:TransientHeat`<br>`fem/flow.py:Flow`<br>`test_steady_heat.py`<br>`test_transient_heat.py`<br>`test_flow.py`<br>`foundations/THERMAL_MATERIALS_DESIGN_STATUS.md` | Bu programın kapsamı dışında, bağımlılık olarak kullanılır. |
| C142 | Faz dönüşümü, şekil hafızası, gradyan plastisitesi, gözenekli ortam, AM artık gerilmesi | 7 | — | Yalnız sonuncusu için hem talep hem veri var. |
| C143 | Isıl-elastik ve termomekanik tasarım | 5 | `fem/thermoelastic.py:ThermoElasticPhysics`<br>`fem/thermomechanical.py:ThermoMechanicalPhysics`<br>`test_thermoelastic_study.py`<br>`test_thermomechanical.py`<br>`prereg/TMD_T4_thermomechanical.md` | Doğrusal elastik; ızgara. |
| C144 | Sıcaklığa bağlı özellikler, adyabatik ısınma, doğrusal olmayan ısı | 4, 3, 6 | `core/properties.py:PropertyFunction`<br>`core/thermomechanics.py:AdiabaticPerzyna`<br>`fem/mesh/nonlinear_heat.py:NonlinearHeat`<br>`test_properties.py`<br>`test_adiabatic.py`<br>`test_nonlinear_heat.py`<br>`foundations/TEMPERATURE_PROPERTIES.md`<br>`foundations/ADIABATIC_HEATING.md`<br>`foundations/NONLINEAR_HEAT.md` | Adyabatik ısınma malzeme noktasında. |

### WP14 — Tanımlama ve veri

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C150 | Malzeme kartları: sekiz model, birim denetimi, geçerlik kutusu | 6 | `optimization/material_cards.py:load_material_card`<br>`optimization/material_identification.py:ValidityBox`<br>`test_material_cards.py`<br>`foundations/MATERIAL_CARDS.md` | Kartların tümü sentetik; künyede kalite, test yöntemi, parti ve belirsizlik alanı yok. |
| C151 | Mühendislik malzemeleri: NIST yasaları, MIL-HDBK-5J değerleri | 6 | `core/material_data.py:EngineeringMaterial`<br>`core/material_data.py:DataSource`<br>`core/material_selection.py:rank_materials`<br>`test_material_data.py`<br>`prereg/TMD_T2_material_data.md` | Elastik ve dayanım değerleri; pekleşme, yorulma ve kompozit yok. |
| C152 | Parametre tanımlama ve tanımlanabilirlik | 6 | `optimization/identification.py:identify`<br>`optimization/material_identification.py:identifiability_report`<br>`optimization/material_identification.py:fit_norton_nonlinear`<br>`test_identification.py`<br>`test_material_identification.py`<br>`foundations/MATERIAL_IDENTIFICATION.md` | Yalnız sentetik veriyle sınandı. |
| C153 | Belirsizlik yayılımı, Sobol, vekil model, tasarım uzayı arama | 1 | `optimization/uq.py:sobol_indices`<br>`optimization/uq.py:propagate`<br>`optimization/surrogate.py:GaussianProcess`<br>`optimization/exploration.py:explore`<br>`optimization/history_matching.py:implausibility`<br>`test_uq.py`<br>`test_surrogate.py`<br>`test_exploration.py`<br>`test_history_matching.py`<br>`docs/vv_katalog.json` | Uncertis ile örtüşüyor; yeni istatistik burada büyütülmemeli. |
| C154 | Ölçülmüş inelastik ya da kırılma verisi | 7 | — | P13 ilk veri setiyle karşılaştırmayı gösterdi. |

### WP15 — Türev ve optimizasyon

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C160 | Tasarım zinciri ve doğrusal çözücü adjointi | 1 | `design/chain.py:Chain`<br>`fem/elastic.py:Elasticity`<br>`optimization/diagnostics.py:gradcheck`<br>`test_gradients.py`<br>`test_taylor_remainder.py`<br>`docs/mimari_plan.md` | — |
| C161 | Kapalı türev aracı | 1 | `optimization/implicit.py:ImplicitState`<br>`test_implicit.py`<br>`docs/vv_katalog.json` | Genel geçmiş adjointinin çekirdeği olabilir. |
| C162 | Geçmiş adjointi: viskoelastik, sürünme, J2 | 5 | `optimization/viscoelastic_topology.py:ViscoelasticStructure`<br>`optimization/creep_topology.py:norton_update_torch`<br>`test_checkpoint_adjoint.py`<br>`test_creep_topology.py`<br>`test_plastic_sensitivity.py`<br>`prereg/D3_checkpoint.md` | Üç ayrı uygulama; HistoryProblem türevsiz. |
| C163 | Sözleşme modellerinin parametre ve durum türevi | 7 | — | — |
| C164 | Optimize ediciler: OC, MMA, GCMMA, SiMPL | 1 | `optimizers/oc.py:OC`<br>`optimizers/mma.py:MMA`<br>`optimizers/gcmma.py:GCMMA`<br>`optimizers/simpl.py:SiMPL`<br>`test_mma.py`<br>`test_gcmma.py`<br>`test_simpl.py`<br>`docs/deriving_methods.md` | Küresel yakınsama iddiası yok; doğru. MMA ve GCMMA amacı ilk değerine bölüyor: ilk değer sıfıra yakınsa kısıt aşılıyor ve sonuç uygun değil diye işaretleniyor (P21). |
| C165 | Yerel kısıtlar, artırılmış Lagrange, dayanıklı ve güvenli formülasyonlar | 5 | `optimization/local.py:AugmentedLagrangian`<br>`optimization/robust.py:RobustCompliance`<br>`optimization/uq.py:ScenarioCompliance`<br>`test_stress_regions.py`<br>`test_robust.py`<br>`test_viscoelastic_robust.py`<br>`docs/deriving_methods.md` | — |
| C167 | Gerilme ve kırılma indeksi kısıtları, bölgesel toplama | 5 | `optimization/stress.py:VonMises`<br>`optimization/stress.py:FailureIndex`<br>`optimization/strength.py:Criterion`<br>`optimization/stress_regions.py:RegionField`<br>`test_stress.py`<br>`test_independent_stress.py`<br>`test_strength.py`<br>`test_stress_lbracket.py`<br>`docs/vv_katalog.json`<br>`docs/deriving_methods.md` | Izgara; genel ağda yok. Yakınsamamış koşular işlemci yoluna duyarlı (P12). |
| C168 | Üretim, uzunluk ölçeği ve bağlantılılık | 5 | `design/manufacturing.py:AMFilter`<br>`optimization/lengthscale.py:LocalVolume`<br>`optimization/connectivity.py:analyse_connectivity`<br>`test_manufacturing.py`<br>`test_lengthscale.py`<br>`test_connectivity.py`<br>`docs/vv_katalog.json` | Izgara. |
| C169 | Kafes sistem yerleşimi (doğrusal program) | 1 | `optimization/truss_layout.py:truss_layout`<br>`optimization/truss_layout.py:michell_number`<br>`test_truss_layout.py`<br>`prereg/TMD_T11_truss_layout.md` | Verilen düğüm kümesinde küresel en iyi; topoloji sonuçlarına bağımsız alt sınır. |
| C166 | Olay noktalarında türev kuralı, işlemci yolu saçılımı | 7 | — | Prototipler P09 ve P12. |

### WP16 — Bilimsel güvence

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C170 | Ön kayıt, hata kütüğü, katalog, katman matrisi | 1 | `configuration/catalog.py:check_build`<br>`configuration/catalog.py:Rule`<br>`test_catalog.py`<br>`test_catalog_ledger.py`<br>`test_compatibility.py`<br>`docs/vv_katalog.json`<br>`docs/vv_kutugu.json`<br>`docs/vv_risk_kapsam.md` | 100 kayıt, 152 kesin beklenen başarısızlık. |
| C171 | Bağımsız çözücüyle karşılaştırma (doğrusal) | 1 | `references/__init__.py:cite`<br>`test_skfem_crosscheck.py`<br>`test_published_values.py`<br>`test_independent_vv.py`<br>`docs/vv_katalog.json` | Doğrusal olmayan fizik için bağımsız kod yok. |
| C173 | Adil karşılaştırma: eşiklenmiş tasarım, çözüm sayımı, gerilme tepesinin yakınsaması | 1 | `optimization/benchmark.py:compare_runs`<br>`optimization/stress_singularity.py:assess_peak`<br>`test_benchmark.py`<br>`test_stress_singularity.py`<br>`docs/vv_katalog.json` | — |
| C172 | Doğrusal olmayan bağımsız kod, deneyle doğrulama, YKN zinciri | 7 | — | Prototipler P10, P13 ve P14. |

### WP17 — HPC

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C180 | Doğrudan çözücüler: süper düğümlü Cholesky, iç içe bölme, PARDISO | 1 | `solvers/supernodal.py:SupernodalCholesky`<br>`solvers/ordering.py:nested_dissection_dofs`<br>`solvers/direct.py:DirectSolver`<br>`test_ordering.py`<br>`test_speedups.py`<br>`docs/olcumler/cozucu_siralama.md` | — |
| C181 | Geometrik çok ızgara (CPU ve CUDA) | 2 | `solvers/gmg.py:GMGSolver`<br>`fem/elastic_gmg.py:ElasticityGMG`<br>`test_gmg.py`<br>`docs/olcumler/A2.md` | CPU yolu doğrulanmış; CUDA CI'da koşmuyor (NOT VERIFIED). Yalnız 3-B ızgara. |
| C182 | Genel ağda önkoşullu çözüm, eyer noktası önkoşulları | 4 | `fem/mesh/linear.py:jacobi_pcg`<br>`solvers/saddle.py:BlockPreconditioner`<br>`test_mesh_assembly.py`<br>`test_saddle.py`<br>`foundations/SADDLE_POINT.md`<br>`foundations/SOLVER_CONTRACT.md` | Çok ızgara yok; doğrudan çözücü belleği sınır. |
| C183 | MPI, GPU'da malzeme güncellemesi, paralel RVE | 7 | — | — |

### WP18 — Demonstratör

| Kimlik | Yetenek | Sınıf | Kod, test, belge | Not |
|---|---|:---:|---|---|
| C190 | Havacılık ve uzay demonstratörleri | 7 | — | Yirmi iki örnek dosyası var; hiçbiri beş demonstratörün kapsamını taşımıyor. |

## Sınıflandırmada tartışmalı satırlar

- **C016 (GTN)** 2 sayıldı, 4 değil: FE bağı var ama kayıtlı ıraksama açık.
- **C051 (faz alanı)** 2 sayıldı: P08 ilk yapısal sınamayı geçti, ama sınama ön kayıtlı değildi ve depoda durmuyor.
- **C133 ve C135:** etkin modal kütle bir ötelenme ekseni için var. Önceki okumamda bunu "yok" saymıştım; kod ve test (0,6131 kiriş değeri) aksini gösteriyor.
- **C153 (belirsizlik)** 1 sayıldı, ama Uncertis ile örtüşüyor. Doğrulanmış olması büyütülmesi gerektiği anlamına gelmez.
- **C181 (çok ızgara)** 2 sayıldı, çünkü CUDA yolu CI'da hiç koşmuyor.
