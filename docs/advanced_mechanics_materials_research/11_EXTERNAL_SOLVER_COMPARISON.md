# 11 — Dış çözücülerle karşılaştırma

Amaç, her fizik için en az bir **gerçekten bağımsız** kodla karşılaştırma yolu göstermek. Sürüm ve lisanslar 23 Aralık 2026'da depo dosyalarından ya da PyPI'dan okundu. İlgili modelin varlığı, 24 Aralık 2026'da kaynak dosya listelerinden kontrol edildi; dosyanın var olması modelin doğru çalıştığını göstermez.

**Kanıt etiketleri.** [K] kaynak okundu, hangi bölümü olduğu yazılı · [R] depoda uygulanmış ve test edilmiş · [T] bu paketin prototipinde ölçüldü ya da burada türetildi · [G] genel bilgi; uygulamadan önce kaynağından doğrulanacak · [A] yalnız özet ya da arama sonucu görüldü. P01–P21 prototipleri `prototypes/`, iş kimlikleri `schemas/research_tasks.json` içindedir.

## 1. Yazılımlar

| Yazılım | Sürüm (23 Aralık 2026) | Lisans | Erişim | Paket | Karşılaştırmanın yapılışı |
|---|---|---|---|---|---|
| Abaqus | — | ticari | erişim yok | WP03, WP04, WP10 | Yayımlanmış sonuçlarla dolaylı karşılaştırma; dosya ya da kod kopyalanmaz. |
| ANSYS Mechanical | — | ticari | erişim yok | WP10, WP18 | Kullanıcının lisansı varsa son parça denetimi. |
| COMSOL Multiphysics | — | ticari | erişim yok | — | Bu programda gerekli değil. |
| CalculiX | 2.24 | GPL-2.0 | [depo](https://github.com/Dhondtguido/CalculiX) | WP03, WP09, WP10, WP12 | Kabuk, temas, modal ve plastisite için girdi dosyasıyla karşılaştırma. |
| Code_Aster | kontrol edilmedi | GPL (kontrol edilmedi) | erişim denenmedi | WP04 | Kırılma ve sürünme testleri; sürüm ve lisans kullanımdan önce doğrulanacak. |
| MOOSE | v1.0.0 etiketi; HEAD 86446eb (22 Aralık 2026) | LGPL-2.1 | [depo](https://github.com/idaholab/moose) | WP02, WP04, WP05 | Kohezif, kristal ve faz alanı modülleri; kurulum ağır. |
| deal.II | 9.8.0 | LGPL-2.1 ya da üstü / Apache-2.0 (LICENSE.md okunmalı) | [depo](https://github.com/dealii/dealii) | WP11, WP17 | Uyarlanabilir ağ ve matrissiz çözümün ölçütü. |
| MFEM | 4.10 (PyPI mfem 4.10.0.3) | BSD-3-Clause | [depo](https://github.com/mfem/mfem) | WP11, WP17 | pip ile kurulur; yüksek mertebe ve çok ızgara karşılaştırması. |
| FEniCSx (dolfinx) | 0.12.0 | LGPL-3.0 | [depo](https://github.com/FEniCS/dolfinx) | WP04, WP11 | PyPI'da yok; conda ya da docker ister. |
| SfePy | 2026.3 | BSD | [depo](https://github.com/sfepy/sfepy) | WP06 | Homojenleştirme örnekleri. |
| scikit-fem | 12.0.2 | BSD | [depo](https://github.com/kinnala/scikit-fem) | WP11, WP16 | Depoda bağımsız karşılaştırma olarak zaten kullanılıyor. |
| OpenSees | 3.8.0 (openseespy 3.8.0.0) | UC Regents lisansı (kısıtlı; okunmalı) | [depo](https://github.com/OpenSees/OpenSees) | WP09, WP12 | Çerçeve, doğrusal olmayan dinamik. |
| FEBio | 4.13 | MIT | [depo](https://github.com/febiosoftware/FEBio) | WP02, WP10 | Hiperelastik ve temas; ikili dağıtım kaydı ister. |
| Elmer FEM | HEAD 68acf15 (23 Aralık 2026) | GPL-2.0 / LGPL-2.1 (LICENSE.md) | [depo](https://github.com/ElmerCSC/elmerfem) | WP13 | Isı ve katı birleşik. |
| DAMASK | 3.1.0 | AGPL-3.0 | [depo](https://github.com/damask-multiphysics/DAMASK) | WP05 | Çok kristal referansı; ayrı süreçte çalıştırılır. |
| OOF2 | 2.1.12 | lisans dosyası bulunamadı | [depo](https://github.com/usnistgov/OOF2) | — | Güncel gereksinim yok. |
| NEML | 1.5.4 | MIT | [depo](https://github.com/Argonne-National-Laboratory/neml) | WP02, WP05, WP16 | P10'da kullanıldı; wheel yalnız Python 3.11. |
| NEML2 | 3.2.0 | MIT (kontrol edilmeli) | [depo](https://pypi.org/project/neml2/) | WP15 | Türevlenebilir yasalar (torch). |
| NASA CompDam_DGD | 2.7.0 | NASA Open Source Agreement 1.3 | [depo](https://github.com/nasa/CompDam_DGD) | WP03 | Abaqus alt programı; bağımsız çalışmaz, yalnız yayımlanmış sonuçları kullanılır. |
| JAX-FEM | 0.1.0 (PyPI) | GPL-3.0 | [depo](https://github.com/deepmodeling/jax-fem) | WP15, WP08 | Sürünme TO ve türev karşılaştırması. |
| torch-fem | 0.16.0 | MIT (PyPI alanı eksik; kontrol edilmeli) | [depo](https://github.com/meyer-nils/torch-fem) | WP15 | Türevlenebilir katı mekaniği. |
| Scikit-Topt | 0.3.15 | Apache-2.0 | [depo](https://github.com/kevin-tofu/scikit-topt) | WP15 | Topoloji optimizasyonu karşılaştırması. |
| topoptlab | 1.0.0 | GPL-3.0 | [depo](https://github.com/stefanhiemer/topoptlab) | WP15 | Topoloji optimizasyonu karşılaştırması; P12'de kullanıldı. |
| pycalphad | 0.12.1 | MIT | [depo](https://github.com/pycalphad/pycalphad) | WP13 | Faz dengesi. |
| orix | 0.15.0 | GPL-3.0 | [depo](https://pypi.org/project/orix/) | WP05 | Yönelim cebiri karşılaştırması. |
| LAMMPS | kararlı sürüm etiketi okunmadı | GPL-2.0 | [depo](https://github.com/lammps/lammps) | WP13 | Yalnız veri kaynağı; bağ yok. |

## 2. İlgili model gerçekten var mı?

| Yazılım (denetlenen commit) | Bizim için gereken model | Kaynakta görülen dosya | Koşturuldu mu |
|---|---|---|---|
| NEML 1.5.4 | J2, Voce, Chaboche, Perzyna, tek kristal, sürünme, Larson–Miller | `neml` tekerleği: `cp`, `creep`, `walker`, `larsonmiller` | **evet**, dört yasa (P10) |
| scikit-fem | doğrusal elastisite, karma, uyarlanabilir | `docs/examples` altında 57 örnek | **evet**, depoda (doğrusal) |
| topoptlab | topoloji optimizasyonu | `examples/topology_optimization` | **evet** (P16) |
| MOOSE 86446eb | karışık modlu kohezif | `BilinearMixedModeCohesiveZoneModel.C` | hayır |
| | kristal plastisitesi | `CrystalPlasticityKalidindiUpdate.C`, ikizlenme, HCP | hayır |
| | mortar temas, kabuk, faz alanı, J | `NormalMortarMechanicalContact.C`, `ComputeLinearElasticPFFractureStress.C`, `JIntegral.C` | hayır |
| | Chaboche | bulunamadı | — |
| DAMASK 542fc77 | çok kristal, spektral çözücü | `grid_mech_spectral_basic.f90`, `phase_mechanical_plastic_phenopowerlaw.f90`; hazır çekme ve kayma örneği | hayır |
| CalculiX ca981bc | plastisite, sürünme, mortar temas, modal, tek kristal | `incplas.f`, `creep.f`, `contactmortar.c`, `arpackbu.c`, `umat_single_crystal.f` | hayır |
| MFEM a0b0200 | elastisite, hiperelastik, temas | `ex2.cpp`, `ex10.cpp`, `miniapps/contact` | hayır |
| deal.II 1fe9780 | hedef odaklı kestirim, sıkışmaz hiperelastik, elastoplastik temas | `step-14`, `step-44`, `step-42` | hayır |
| SfePy fabdbed | doğrusal olmayan homojenleştirme | `nonlinear_homogenization.py`, `nonlinear_hyperelastic_mM.py` | hayır |
| OpenSees 7c26b36 | MITC4 kabuk, 3-B plastisite | `ShellMITC4.cpp`, `ASDShellQ4.cpp`, `ASDPlasticMaterial3D` | hayır |
| FEBio 1eb2ea6 | hiperelastik (HGO dahil), temas | `FEHolzapfelGasserOgden.cpp`, `FEMooneyRivlin.cpp` | hayır |
| Elmer 68acf15 | kabuk, doğrusal olmayan elastisite | `ShellSolver.F90`, `ElasticSolve.F90` | hayır |
| CompDam_DGD b003b3e | IM7/8552 katman hasarı, kohezif | `fiberDamage.for`, `cohesive.for`, `tests/IM7-8552-C3D.inp`, DCB örneği | hayır: Abaqus ister |
| dolfinx 2619247 | kendi formülasyonunu yazma ortamı | `demo_elasticity.py` | hayır |
| Code_Aster, OOF2 | — | bakılmadı / güncel gereksinim yok | hayır |
| Abaqus, ANSYS, COMSOL | geniş | ticari; erişimimiz yok | hayır |

CompDam deposundaki IM7/8552 girdi dosyaları (NASA Open Source Agreement 1.3) ayrıca bir **malzeme sabiti kaynağıdır**; lisansı okunup künyeye yazıldıktan sonra NTRS kümesiyle karşılaştırılabilir.

## 3. Fizik başına ilk tercih

| Fizik | İlk tercih | Yedek | Neden |
|---|---|---|---|
| Küçük gerinim plastisite, çevrim, viskoplastisite | NEML | CalculiX | aynı zaman integrasyonu, malzeme noktası, MIT |
| Tek kristal | NEML | DAMASK | aynı |
| Çok kristal | DAMASK | — | alanın referansı |
| Hiperelastik, sonlu gerinim | FEBio | deal.II step-44 | hazır yasalar |
| Katmanlı kabuk, burkulma, modal | CalculiX | OpenSees MITC4 | girdi dosyasıyla çalışır |
| Kohezif, delaminasyon | MOOSE | CompDam'ın yayımlanmış sonuçları | açık, karışık modlu |
| Faz alanı | MOOSE | dokuz problemin yayımlanmış eğrileri | — |
| Temas, mortar | CalculiX | MFEM | iki ayrı mortar uygulaması |
| Doğrusal olmayan homojenleştirme | SfePy | — | örnek hazır |
| Uyarlama, hedef kestirimi | deal.II step-14 | — | DWR'nin öğretici kodu |
| Sürünme altında TO | arXiv 2607.22833 problemi (JAX-FEM) | — | aynı yasa |
| Topoloji optimizasyonu | topoptlab, Scikit-Topt | — | Python, aynı makinede koşar |

## 4. Karşılaştırma protokolü

1. **Tek değişken:** aynı ağ (ya da dışa aktarılan ağ), aynı zaman adımı, aynı integrasyon. Mümkün değilse iki kodun kendi limitleri karşılaştırılır.
2. **Dönüşüm tablosu** önce yazılır: birim, Voigt sırası, kayma katsayısı, gerilme ölçüsü, normların tanımı.
3. **Uyum ölçütü** ön kayıtta. Malzeme noktasında yerel çözücü toleransı; alan probleminde ayrıklaştırma hatası.
4. **Fark çıkarsa** önce dönüşüm, sonra girdi, sonra dış kodun belgesi, en son kendi kodumuz incelenir. Hangi adımda kapandığı yazılır.
5. **Kod yoksa** test atlanır ve sonuç `NOT VERIFIED` olur; "geçti" sayılmaz.
6. **Lisans:** GPL ve AGPL kodlar ayrı süreçte çalıştırılır. Girdi ve çıktı bizimdir; kaynak kodu okunup aktarılmaz. Ticari kodun iç yöntemi taklit edilmez.

## 5. Bu çalışmada elde edilenler

**NEML 1.5.4 (P10).** Kapalı, oransal olmayan bir gerinim yolu ve üç kayma çevrimi, 240 adım, geri Euler:

| Yasa | En büyük göreli gerilme farkı |
|---|---:|
| J2, doğrusal pekleşme | ≤ 6,3e-15 |
| J2, Voce | ≤ 8,0e-14 |
| Chaboche, iki geri gerilme | ≤ 2,7e-13 |
| Perzyna, m = 5 | ≤ 9,4e-14 |

Perzyna'da dönüşüm yapılmadan fark %4,7 çıkıyor: NEML akışı Frobenius normuyla tanımlıyor, toporlogy eşdeğer gerilmeyle. $\eta=s\,(2/3)^{(n+1)/(2n)}$ dönüşümünden sonra iki kod aynı. Bu, 4. bölümdeki ikinci kuralın nedeni.

**topoptlab (P16).** Dört örnek, üç işlemci yolu:

| Örnek | İterasyon | Amaç saçılımı | Değişen katı eleman |
|---|---:|---:|---:|
| ısı plakası | 229 | 3,5e-11 | %0 |
| MBB kirişi | 151 | 3,3e-12 | %0 |
| ters çevirici | 250 | 3,5e-4 | %0,05 |
| gerilme, L-kirişi | 400 (sınır) | 1,7e-6 | %0 |

Fark iterasyonla büyüyor ama son tasarım aynı. Toporlogy'nin örneklerinde görülen yüzde düzeyindeki değişim burada tekrarlanmadı; bu, `15` numaralı belgedeki yayın fikrini zayıflatan bir sonuçtur ve orada ele alındı.
