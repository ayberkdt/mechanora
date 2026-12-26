# Yetenek matrisi (üretilmiş dosya)

Kaynak `capability_matrix.json`; yeniden üretim `python tests/toporlogy/test_dynamics_program.py --write`. Her satır [PROGRAM.md](PROGRAM.md) içindeki bir maddedir (EK satırları programa ek istektir). *Önce*: denetlenen commit `e88f961`; *şimdi*: bu dal. Adı geçen kod ve test dosyalarının varlığını bir test denetler.

| Sınıf | Anlamı |
|:---:|:---|
| 3 | üretimde, bağımsız referansla doğrulandı |
| 2 | üretimde, kapsamı sınırlı |
| 1 | yalnız nokta ya da kesit hesabı, ya da dolaylı |
| 0 | yok |

Sınıf 3 deneysel doğrulama anlamına gelmez: referans kapalı biçim, ikinci bir kod ya da yayımlanmış sayıdır.

| Paket | Konu | Madde | Önce 3 / 2 / 1 / 0 | Şimdi 3 / 2 / 1 / 0 |
|:---|:---|---:|:---:|:---:|
| [WP01](#wp01) | Spektral mekanik ve modal analiz | 71 | 13 / 16 / 6 / 36 | 51 / 8 / 2 / 10 |
| [WP02](#wp02) | Rezonans ve frekans alanı | 52 | 1 / 7 / 6 / 38 | 43 / 7 / 0 / 2 |
| [WP03](#wp03) | Sönüm | 22 | 0 / 4 / 7 / 11 | 19 / 3 / 0 / 0 |
| [WP04](#wp04) | Zaman alanı ve doğrusal olmayan dinamik | 46 | 0 / 3 / 3 / 40 | 27 / 6 / 1 / 12 |
| [WP05](#wp05) | Rastgele titreşim ve şok | 25 | 5 / 7 / 1 / 12 | 21 / 4 / 0 / 0 |
| [WP06](#wp06) | Rotor, aeroelastisite, bağlaşık dinamik | 26 | 0 / 0 / 0 / 26 | 11 / 0 / 0 / 15 |
| [WP07](#wp07) | Yorulma | 50 | 0 / 0 / 20 / 30 | 17 / 5 / 13 / 15 |
| [WP08](#wp08) | Kırılma ve çatlak büyümesi | 23 | 0 / 9 / 1 / 13 | 0 / 9 / 1 / 13 |
| [WP09](#wp09) | Kusura duyarlı tasarım | 16 | 3 / 5 / 0 / 8 | 11 / 4 / 0 / 1 |
| [WP10](#wp10) | Kompozit ve sandviç | 30 | 1 / 4 / 3 / 22 | 1 / 4 / 3 / 22 |
| [WP11](#wp11) | Dinamik metamalzeme | 23 | 0 / 0 / 0 / 23 | 14 / 4 / 1 / 4 |
| [WP12](#wp12) | Dinamik topoloji optimizasyonu | 30 | 5 / 9 / 2 / 14 | 11 / 8 / 1 / 10 |
| [WP13](#wp13) | Genel ağda üretilebilirlik | 17 | 4 / 8 / 1 / 4 | 4 / 9 / 1 / 3 |
| [WP14](#wp14) | Başarım | 45 | 4 / 6 / 3 / 32 | 5 / 6 / 3 / 31 |
| [WP15](#wp15) | Doğrulama ve validasyon | 66 | 15 / 6 / 5 / 40 | 18 / 6 / 4 / 38 |
| [WP16](#wp16) | Bilimsel güvence, YKN, Uncertis | 13 | 0 / 3 / 0 / 10 | 0 / 3 / 0 / 10 |
| [WP17](#wp17) | Demonstrasyonlar | 21 | 0 / 0 / 0 / 21 | 5 / 1 / 0 / 15 |
| [EK](#ek) | Kütle, atalet, momentum ve dönme (programa ek istek) | 13 | 0 / 3 / 0 / 10 | 12 / 1 / 0 / 0 |

## WP01

Spektral mekanik ve modal analiz.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Simetrik genelleştirilmiş özdeğer problemleri. | 2 | 2 | `fem/modal.py:lowest_modes`<br>`solvers/eigen.py:shift_invert_modes` | `test_modal.py`<br>`test_eigen.py` | — | F1: tekrarlı özdeğerin kopyaları sessizce kaçabiliyor |
| Simetrik olmayan özdeğer problemleri. | 0 | 3 | `solvers/polynomial_eigen.py:quadratic_modes` | `test_polynomial_eigen.py` | DY5 | — |
| Karmaşık özdeğerler. | 0 | 3 | `solvers/polynomial_eigen.py:quadratic_modes` | `test_polynomial_eigen.py` | DY5 | — |
| Quadratic eigenvalue problems. | 0 | 3 | `solvers/polynomial_eigen.py:quadratic_modes`<br>`solvers/polynomial_eigen.py:quadratic_modes_near` | `test_polynomial_eigen.py` | DY5 | — |
| Polynomial eigenvalue problems. | 0 | 1 | `solvers/polynomial_eigen.py:quadratic_modes` | `test_polynomial_eigen.py` | DY5 | yalnız ikinci derece |
| Sönümlü sistemlerin özdeğer problemleri. | 0 | 3 | `solvers/polynomial_eigen.py:quadratic_modes` | `test_polynomial_eigen.py` | DY5 | — |
| Singüler kütle ve rijitlik matrisleri. | 0 | 3 | `solvers/polynomial_eigen.py:quadratic_modes`<br>`solvers/eigen_count.py:SpectrumCounter` | `test_polynomial_eigen.py`<br>`test_eigen_count.py` | DY5 | — |
| Rijit cisim modları. | 2 | 3 | `solvers/eigen.py:shift_invert_modes`<br>`fem/body_motion.py:rigid_motions`<br>`fem/body_motion.py:BodyMotion` | `test_eigen.py`<br>`test_body_motion.py` | DY3 | serbest cismin modlarının momentumu ölçülür |
| Sıfıra yakın frekanslı modlar. | 2 | 3 | `solvers/eigen.py:shift_invert_modes`<br>`solvers/eigen_count.py:modes_in_band` | `test_eigen.py`<br>`test_eigen_count.py` | DY4 | — |
| Tekrarlı özdeğerler. | 2 | 3 | `solvers/eigen.py:eigen_report`<br>`fem/modal.py:find_clusters`<br>`solvers/eigen_count.py:with_missed`<br>`fem/modal.py:lowest_modes`<br>`fem/buckling.py:largest_inverse_factors` | `test_eigen.py`<br>`test_modal.py`<br>`test_eigen_count.py` | DY4 | F1 ve F7 onarıldı |
| Birbirine yakın özdeğer kümeleri. | 2 | 3 | `solvers/eigen.py:eigen_report`<br>`solvers/eigen_count.py:enclosures`<br>`solvers/eigen_derivatives.py:mode_derivatives` | `test_eigen.py`<br>`test_eigen_count.py`<br>`test_eigen_derivatives.py` | DY4 | — |
| Modların ayrışması ve birleşmesi. | 1 | 3 | `solvers/eigen.py:track_sweep`<br>`solvers/mode_identity.py:follow_modes` | `test_eigen.py`<br>`test_mode_identity.py` | DY9 | yalnız MAC ile kesişme |
| Özdeğerlerin koşulluluğu. | 0 | 3 | `solvers/polynomial_eigen.py:QuadraticModes` | `test_polynomial_eigen.py` | DY5 | — |
| Spektral pertürbasyon teorisi. | 0 | 3 | `solvers/eigen_derivatives.py:group_rates`<br>`solvers/eigen_derivatives.py:eigenvalue_hessian` | `test_eigen_derivatives.py` | DY6 | — |
| Özdeğer ve özvektör duyarlılıkları. | 2 | 3 | `fem/modal.py:Modal`<br>`solvers/eigen_derivatives.py:mode_adjoint`<br>`solvers/eigen_derivatives.py:mode_derivatives` | `test_modal.py`<br>`test_eigen_derivatives.py` | DY6 | özdeğer türevi var, özvektör türevi yok |
| Özalana ait türevler. | 0 | 3 | `solvers/eigen_derivatives.py:mode_derivatives` | `test_eigen_derivatives.py` | DY6 | — |
| Spektral projektörler. | 0 | 2 | `solvers/eigen_derivatives.py:mode_derivatives` | `test_eigen_derivatives.py` | DY6 | projektörün türevi; projektörün kendisi yoğun cebirle, testte |
| Eigenvalue bounds ve hata tahminleri. | 0 | 3 | `solvers/eigen_count.py:enclosures` | `test_eigen_count.py` | DY4 | — |
| Özdeğer artığı. | 3 | 3 | `solvers/eigen.py:eigen_report` | `test_eigen.py` | — | — |
| Normalize edilmiş backward error. | 3 | 3 | `solvers/eigen.py:eigen_report` | `test_eigen.py` | — | — |
| Rayleigh quotient tutarlılığı. | 3 | 3 | `solvers/eigen.py:eigen_report` | `test_eigen.py` | — | — |
| Ortogonallik hatası. | 3 | 3 | `solvers/eigen.py:eigen_report` | `test_eigen.py` | — | — |
| Kütle normalizasyonu. | 3 | 3 | `solvers/eigen.py:eigen_report`<br>`fem/modal.py:lowest_modes` | `test_eigen.py`<br>`test_modal.py` | — | — |
| Özdeğer koşulluluğu. | 0 | 3 | `solvers/polynomial_eigen.py:QuadraticModes` | `test_polynomial_eigen.py` | DY5 | — |
| Spektral ayrım. | 0 | 2 | `solvers/eigen_count.py:enclosures` | `test_eigen_count.py` | DY4 | simetrik problem |
| Mod kümesi güvenilirliği. | 2 | 3 | `solvers/eigen.py:eigen_report`<br>`solvers/eigen_count.py:certified_modes` | `test_eigen.py`<br>`test_eigen_count.py` | DY8 | kümenin tam olduğu kanıtlanmıyor |
| Fiziksel yorumlama sınırları. | 0 | 0 | — | — | — | — |
| Lanczos. | 3 | 3 | `fem/modal.py:lowest_modes` | `test_modal.py` | — | ARPACK, tek vektör |
| Arnoldi. | 0 | 3 | `solvers/polynomial_eigen.py:quadratic_modes_near` | `test_polynomial_eigen.py` | DY5 | kopyaları tamamlayan ikinci koşuyla |
| Shift-and-invert. | 3 | 3 | `solvers/eigen.py:shift_invert_modes` | `test_eigen.py` | — | — |
| LOBPCG. | 0 | 3 | `fem/mesh/iterative.py:modes_with_multigrid` | `test_multigrid.py` | GA6 | genel ağlarda, çokluağlı önkoşulla; tutulmuş ve serbest cisim |
| Block Krylov methods. | 0 | 0 | — | — | — | — |
| Jacobi–Davidson. | 0 | 0 | — | — | — | — |
| Subspace iteration. | 0 | 0 | — | — | — | — |
| Rayleigh quotient iteration. | 0 | 0 | — | — | — | — |
| Spectrum slicing. | 0 | 3 | `solvers/eigen_count.py:SpectrumCounter`<br>`solvers/eigen_count.py:modes_in_band` | `test_eigen_count.py` | DY4 | — |
| Preconditioned eigensolvers. | 0 | 0 | — | — | — | — |
| Matrix-free modal analysis. | 0 | 0 | — | — | — | — |
| Natural frequencies. | 3 | 3 | `fem/modal.py:Modal`<br>`optimization/mesh_responses.py:MeshModal`<br>`fem/laminated_shell.py:LaminatedShell` | `test_modal.py`<br>`test_mesh_responses.py`<br>`test_laminated_shell.py` | — | üç ayrı yol |
| Mode shapes. | 3 | 3 | `fem/modal.py:Modal` | `test_modal.py` | — | — |
| Modal mass. | 1 | 3 | `fem/modal.py:lowest_modes`<br>`fem/modal_analysis.py:modal_analysis` | `test_modal.py`<br>`test_modal_analysis.py` | DY8 | yalnız kütle normalizasyonu |
| Modal stiffness. | 0 | 3 | `fem/modal_analysis.py:modal_analysis` | `test_modal_analysis.py` | DY8 | kütleye göre normlu modda λ |
| Modal damping. | 1 | 2 | `fem/harmonic.py:modal_response`<br>`solvers/polynomial_eigen.py:QuadraticModes` | `test_vibration.py`<br>`test_polynomial_eigen.py` | DY5 | sönüm oranı karmaşık modlardan |
| Modal participation factors. | 2 | 3 | `fem/base_motion.py:base_motion`<br>`fem/modal.py:Modal` | `test_base_motion.py`<br>`test_body_motion.py` | DY3 | ötelenme ve taban dönmesi |
| Effective modal mass. | 2 | 3 | `fem/base_motion.py:BaseMotion`<br>`fem/modal.py:Modal` | `test_base_motion.py`<br>`test_body_motion.py` | DY3 | F4 onarıldı; altı yönlü rapor DY8 |
| Cumulative effective mass. | 0 | 3 | `fem/modal_analysis.py:ModalReport` | `test_modal_analysis.py` | DY8 | — |
| Modal orthogonality. | 3 | 3 | `solvers/eigen.py:eigen_report` | `test_eigen.py` | — | — |
| Modal strain energy. | 2 | 2 | `fem/modal.py:Modal` | `test_modal.py` | — | ızgara ve ağ, eleman başına |
| Modal kinetic energy. | 2 | 2 | `fem/modal.py:Modal` | `test_modal.py` | — | — |
| Modal energy localization. | 1 | 3 | `optimization/buckling.py:BucklingKS`<br>`fem/modal_analysis.py:ModalReport` | `test_buckling.py`<br>`test_modal_analysis.py` | DY8 | yalnız burkulma modunda |
| Modal stress recovery. | 1 | 1 | `fem/random_response.py:random_response` | `test_vibration.py` | — | rastgele titreşimin içinde |
| Modal displacement recovery. | 0 | 0 | — | — | — | — |
| Prestressed modal analysis. | 0 | 3 | `fem/modal_analysis.py:modal_analysis`<br>`configuration/components/mechanical.py:register_mechanical` | `test_modal_analysis.py` | DY8 | — |
| Thermally prestressed modal analysis. | 0 | 0 | — | — | — | — |
| Geometrik olarak doğrusal olmayan denge durumlarının çevresinde modal analiz. | 0 | 0 | — | — | — | — |
| Serbest-serbest sistemler. | 2 | 3 | `solvers/eigen.py:shift_invert_modes`<br>`solvers/eigen_count.py:certified_modes` | `test_eigen.py`<br>`test_modal_analysis.py` | DY8 | — |
| Elastik mesnetli yapılar. | 0 | 3 | `fem/modal_analysis.py:ground_springs` | `test_modal_analysis.py` | DY8 | — |
| Noktasal kütleler ve dönel ataletler. | 2 | 3 | `fem/modal.py:Modal`<br>`fem/laminated_shell.py:LaminatedShell`<br>`fem/modal_analysis.py:carried_mass` | `test_modal.py`<br>`test_laminated_shell.py`<br>`test_modal_analysis.py` | DY8 | dönel atalet yalnız kabukta |
| Tutarlı ve lumped mass formulasyonlarının karşılaştırılması. | 1 | 3 | `fem/mesh/problem.py:ElasticProblem`<br>`fem/modal_analysis.py:lumped_mass` | `test_mesh_elements.py`<br>`test_modal_analysis.py` | DY8 | HRZ matrisi var, modal karşılaştırma yok |
| Modal Assurance Criterion — MAC. | 3 | 3 | `solvers/eigen.py:mac` | `test_eigen.py`<br>`test_mode_tracking.py` | — | — |
| Complex MAC. | 0 | 3 | `solvers/eigen.py:mac` | `test_mode_identity.py` | DY9 | — |
| Coordinate MAC. | 0 | 3 | `solvers/mode_identity.py:coordinate_mac` | `test_mode_identity.py` | DY9 | — |
| Modal strain energy-based tracking. | 0 | 2 | `solvers/eigen.py:mac`<br>`solvers/mode_identity.py:follow_modes` | `test_mode_identity.py` | DY9 | M yerine K verilerek |
| Subspace MAC. | 0 | 3 | `solvers/mode_identity.py:subspace_mac` | `test_mode_identity.py` | DY9 | — |
| Principal angles. | 3 | 3 | `solvers/eigen.py:subspace_angles` | `test_eigen.py` | — | ikinci bir kopyası arccos ile (F2) |
| Mode clustering. | 3 | 3 | `solvers/eigen.py:eigen_report` | `test_eigen.py` | — | — |
| Mode crossing. | 2 | 3 | `solvers/eigen.py:track_sweep`<br>`solvers/mode_identity.py:follow_modes`<br>`solvers/mode_identity.py:interaction` | `test_eigen.py`<br>`test_mode_identity.py` | DY9 | — |
| Mode veering. | 0 | 3 | `solvers/mode_identity.py:interaction` | `test_mode_identity.py` | DY9 | — |
| Eigenvalue switching. | 2 | 3 | `solvers/eigen.py:track_sweep`<br>`optimization/mode_tracking.py:track_modes`<br>`solvers/mode_identity.py:follow_modes`<br>`optimization/dynamics.py:TrackedFrequency` | `test_eigen.py`<br>`test_mode_tracking.py`<br>`test_mode_identity.py` | DY9 | — |
| Mode localization. | 0 | 2 | `fem/modal_analysis.py:ModalReport` | `test_modal_analysis.py` | DY8 | pay ölçüsü; yerelleşme olgusunun incelemesi yok |
| Mode correspondence. | 2 | 3 | `optimization/mode_tracking.py:track_modes`<br>`solvers/mode_identity.py:follow_modes` | `test_mode_tracking.py`<br>`test_mode_identity.py` | DY9 | optimizasyonda yalnız burkulmada raporlanıyor |

## WP02

Rezonans ve frekans alanı.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Receptance. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Mobility. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Accelerance. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Mechanical impedance. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Frequency response functions — FRF. | 1 | 3 | `fem/harmonic.py:HarmonicElasticity`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | ızgara, genel ağ, tabakalı kabuk |
| Transfer functions. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Frequency response matrices. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| MIMO frequency response. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Dynamic stiffness. | 2 | 3 | `fem/harmonic.py:HarmonicElasticity`<br>`solvers/dynamic_stiffness.py:DynamicStiffness` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | ızgara; oransal ve yapısal sönüm |
| Direct harmonic response. | 2 | 3 | `fem/harmonic.py:HarmonicElasticity`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | yalnız ızgara |
| Modal harmonic response. | 2 | 3 | `fem/harmonic.py:modal_response`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | kesme hatasının sınırıyla |
| Base excitation. | 3 | 3 | `fem/base_motion.py:base_motion` | `test_base_motion.py` | — | — |
| Force excitation. | 2 | 3 | `fem/harmonic.py:HarmonicElasticity`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | — |
| Prescribed displacement excitation. | 0 | 3 | `fem/frequency_response.py:FrequencyResponse`<br>`solvers/dynamic_stiffness.py:DynamicStiffness` | `test_frequency_response.py` | DY11 | — |
| Distributed excitation. | 2 | 3 | `fem/harmonic.py:HarmonicElasticity`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | — |
| Complex-valued displacement, velocity and acceleration fields. | 0 | 3 | `fem/frequency_response.py:FrequencyResponse` | `test_frequency_response.py` | DY11 | — |
| Resonance peak detection. | 0 | 3 | `fem/resonance.py:band_peak`<br>`fem/resonance.py:resonances`<br>`fem/pixel_response.py:part_peak` | `test_resonance.py`<br>`test_part_response.py` | DY12 | bandın tamamı için kanıtla |
| Antiresonance detection. | 0 | 3 | `solvers/nonlinear_eigen.py:zeros_near` | `test_resonance.py` | DY12 | — |
| Repeated resonance. | 0 | 3 | `solvers/nonlinear_eigen.py:damped_poles`<br>`fem/frequency_response.py:Transfer` | `test_resonance.py` | DY12 | — |
| Closely spaced resonances. | 0 | 3 | `fem/resonance.py:ResonanceReport` | `test_resonance.py` | DY12 | örtüşme ölçüsü |
| Resonant amplification factors. | 0 | 3 | `fem/resonance.py:band_peak` | `test_resonance.py` | DY12 | — |
| Dynamic amplification factors. | 1 | 3 | `core/random_vibration.py:sdof_transmissibility`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | tek serbestlik |
| Half-power bandwidth. | 0 | 3 | `fem/resonance.py:half_power`<br>`fem/resonance.py:damping_from_width` | `test_resonance.py` | DY12 | — |
| Quality factor. | 1 | 3 | `fem/base_motion.py:BaseMotion`<br>`fem/resonance.py:ResonanceReport` | `test_base_motion.py`<br>`test_resonance.py` | DY12 | — |
| Frequency separation margins. | 0 | 3 | `fem/resonance.py:separation` | `test_resonance.py` | DY12 | — |
| Frequency-dependent transmissibility. | 0 | 3 | `fem/frequency_response.py:FrequencyResponse` | `test_frequency_response.py` | DY11 | — |
| Rezonans altında gerilme alanları. | 0 | 3 | `fem/frequency_response.py:cycle_peak`<br>`fem/frequency_response.py:phasor` | `test_frequency_response.py` | DY11 | — |
| Rezonans altında yerel enerji yoğunluğu. | 0 | 0 | — | — | — | — |
| Harmonik yük altında kritik noktaların tespiti. | 0 | 3 | `fem/frequency_response.py:cycle_peak`<br>`optimization/band.py:BandStress` | `test_frequency_response.py`<br>`test_band_design.py` | DY11, DY14 | bir frekansta alanın en büyüğü; bant boyunca değil |
| Frekans aralığı boyunca maksimum tepki. | 0 | 3 | `fem/resonance.py:band_peak`<br>`solvers/enclosure.py:largest_over`<br>`fem/pixel_response.py:part_peak` | `test_resonance.py`<br>`test_part_response.py` | DY12 | alt ve üst sınırla; pikselli parçada ağ hatası dahil (RB4) |
| Phase response. | 0 | 3 | `fem/frequency_response.py:Transfer` | `test_frequency_response.py` | DY11 | — |
| Pole-zero analysis. | 0 | 3 | `solvers/nonlinear_eigen.py:damped_poles`<br>`solvers/nonlinear_eigen.py:zeros_near` | `test_resonance.py` | DY12 | — |
| Rezonans kaynaklarının modal ayrıştırılması. | 0 | 3 | `fem/frequency_response.py:ModalExpansion`<br>`solvers/nonlinear_eigen.py:DampedPoles` | `test_resonance.py` | DY12 | — |
| Adaptive frequency sampling. | 0 | 3 | `solvers/reduced_response.py:reduce_response` | `test_reduced_response.py` | DY13 | — |
| Error-controlled frequency refinement. | 0 | 3 | `solvers/reduced_response.py:reduce_response`<br>`solvers/enclosure.py:largest_over` | `test_reduced_response.py`<br>`test_resonance.py` | DY13 | — |
| Pole-guided sampling. | 0 | 3 | `solvers/reduced_response.py:ReducedResponse` | `test_reduced_response.py` | DY13 | — |
| Rational interpolation. | 0 | 2 | `solvers/rational.py:rational_fit` | `test_reduced_response.py` | DY13 | gürültüsüz örnekler için; %0,1 gürültüde modların bir bölümü kaçıyor |
| Krylov-based frequency response approximation. | 0 | 3 | `solvers/reduced_response.py:reduce_response` | `test_reduced_response.py` | DY13 | — |
| Adaptive rational approximation. | 0 | 2 | `solvers/rational.py:rational_fit` | `test_reduced_response.py` | DY13 | AAA; en küçük kareler değil |
| Reduced-order frequency response. | 0 | 3 | `solvers/reduced_response.py:ReducedResponse` | `test_reduced_response.py` | DY13 | pasif sönümde kanıtlı sınırla |
| Gerektiğinde direkt çözümle otomatik doğrulama. | 0 | 2 | `solvers/reduced_response.py:ReducedResponse` | `test_reduced_response.py` | DY13 | sınır her frekansta hesaplanır; ayrıca doğrudan çözüm isteğe bağlı |
| Belirli modların doğal frekansını artırma. | 2 | 2 | `optimization/dynamics.py:MinEigenvalueKS`<br>`optimization/dynamics.py:Eigenvalue` | `test_modal.py` | — | sıra numarasıyla, mod kimliğiyle değil |
| Bir frekans aralığından doğal frekansları uzaklaştırma. | 0 | 3 | `optimization/band.py:ExcludedBand`<br>`fem/pixel_structure.py:PixelStructure` | `test_band_design.py`<br>`test_pixel_structure.py` | DY14 | tasarım ağ için; bitmiş parçada bandın boş olduğu iki sayımla kanıtlanır (RB3) |
| Frekans ayırma marjını maksimum yapma. | 1 | 2 | `optimization/dynamics.py:EigenvalueGap`<br>`optimization/band.py:ExcludedBand` | `test_modal.py`<br>`test_band_design.py` | DY14 | bant verilir; genişliği en büyüklenmez |
| Maksimum FRF tepkisini minimize etme. | 1 | 3 | `optimization/harmonic.py:HarmonicResponse`<br>`optimization/band.py:BandPeak` | `test_vibration.py`<br>`test_band_design.py` | DY14 | ızgara; tepe noktalar arasında da bulunur |
| Frekans bandı boyunca integre dinamik tepkiyi minimize etme. | 2 | 3 | `optimization/harmonic.py:HarmonicResponse`<br>`optimization/band.py:BandMeanSquare` | `test_vibration.py`<br>`test_band_design.py` | DY14 | — |
| Harmonik gerilme tepkisini minimize etme. | 0 | 3 | `optimization/band.py:BandStress` | `test_band_design.py` | DY14 | — |
| Harmonik ivmeyi minimize etme. | 0 | 3 | `optimization/band.py:BandPeak` | `test_band_design.py` | DY14 | — |
| Rezonans altında enerji yoğunluğunu minimize etme. | 0 | 0 | — | — | — | — |
| Titreşim iletimini azaltma. | 0 | 3 | `optimization/band.py:BandPeak` | `test_band_design.py` | DY14 | hareketli taban, mutlak ivme |
| Belirsiz uyarım frekanslarına karşı robust design. | 0 | 2 | `optimization/band.py:BandPeak` | `test_band_design.py` | DY14 | belirsizlik bant olarak; olasılık dağılımı yok |
| Çok sayıda uyarım içeren min-max dynamic design. | 1 | 2 | `optimization/harmonic.py:HarmonicResponse`<br>`optimization/band.py:BandPeak` | `test_vibration.py`<br>`test_band_design.py` | DY14 | birden çok bant ve yük durumu, p-norm ile |

## WP03

Sönüm.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Rayleigh damping. | 2 | 3 | `fem/harmonic.py:Damping`<br>`fem/dynamics_newmark.py:Newmark`<br>`core/damping.py:Caughey`<br>`fem/frequency_response.py:FrequencyResponse` | `test_vibration.py`<br>`test_newmark.py`<br>`test_damping.py`<br>`test_frequency_response.py` | DY10 | — |
| Caughey damping. | 0 | 3 | `core/damping.py:Caughey` | `test_damping.py` | DY10 | — |
| Modal damping. | 2 | 3 | `fem/base_motion.py:BaseMotion`<br>`fem/frequency_response.py:FrequencyResponse` | `test_base_motion.py`<br>`test_frequency_response.py` | DY11 | — |
| Non-proportional damping. | 0 | 3 | `solvers/dynamic_stiffness.py:DynamicStiffness`<br>`core/damping.py:internal_variables` | `test_damping.py`<br>`test_frequency_response.py` | DY11 | — |
| Hysteretic damping. | 1 | 3 | `fem/harmonic.py:Damping`<br>`core/damping.py:StructuralLoss`<br>`core/damping.py:ConstantLoss` | `test_vibration.py`<br>`test_damping.py` | DY10 | tek kayıp katsayısı |
| Structural loss factor. | 2 | 3 | `fem/harmonic.py:Damping`<br>`core/damping.py:StructuralLoss`<br>`core/damping.py:energy_loss` | `test_vibration.py`<br>`test_damping.py` | DY10 | — |
| Complex stiffness. | 2 | 3 | `fem/harmonic.py:Damping`<br>`solvers/dynamic_stiffness.py:DynamicStiffness` | `test_vibration.py`<br>`test_frequency_response.py` | DY11 | her malzemeye kendi modülü |
| Viscoelastic damping. | 0 | 3 | `core/damping.py:Relaxation` | `test_damping.py`<br>`test_frequency_response.py` | DY10 | — |
| Generalized Maxwell models. | 1 | 3 | `core/viscoelastic.py:GeneralizedMaxwell`<br>`core/damping.py:Relaxation`<br>`core/damping.py:internal_variables` | `test_viscoelastic.py`<br>`test_damping.py` | DY10 | dinamik çözücüye bağlı değil |
| Kelvin–Voigt models. | 1 | 3 | `core/viscoelastic.py:kelvin_voigt_creep`<br>`core/damping.py:KelvinVoigt` | `test_viscoelastic.py`<br>`test_damping.py` | DY10 | kapalı biçim |
| Standard Linear Solid. | 1 | 3 | `core/viscoelastic.py:sls_relaxation`<br>`core/damping.py:Relaxation` | `test_viscoelastic.py`<br>`test_damping.py` | DY10 | tek dallı Relaxation |
| Fractional viscoelastic damping. | 1 | 3 | `core/fractional.py:fractional_zener_modulus`<br>`core/damping.py:FractionalZener` | `test_fractional.py`<br>`test_damping.py`<br>`test_frequency_response.py` | DY10 | malzeme noktası |
| Frequency-dependent damping. | 0 | 3 | `core/damping.py:Relaxation`<br>`solvers/dynamic_stiffness.py:DynamicStiffness` | `test_frequency_response.py` | DY11 | — |
| Temperature-dependent damping. | 1 | 2 | `core/viscoelastic.py:WLFShift`<br>`core/damping.py:Relaxation` | `test_viscoelastic_temperature.py`<br>`test_damping.py` | DY10 | kaydırma katsayısıyla, malzeme başına tek sıcaklık |
| Amplitude-dependent damping. | 0 | 2 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | hızın karesiyle sürtünme; malzeme modeli değil |
| Nedensellik. | 0 | 3 | `core/damping.py:structural_precursor`<br>`core/damping.py:ConstantLoss` | `test_damping.py` | DY10 | — |
| Pasiflik. | 1 | 3 | `core/fractional.py:is_passive`<br>`core/damping.py:active_bands` | `test_fractional.py`<br>`test_damping.py` | DY10 | yalnız kesirli modülde |
| Enerji disipasyonu. | 0 | 3 | `solvers/dynamic_stiffness.py:DynamicStiffness`<br>`solvers/dynamic_stiffness.py:work_given` | `test_frequency_response.py` | DY11 | — |
| Fiziksel olmayan negatif sönüm. | 0 | 3 | `core/damping.py:active_bands`<br>`core/damping.py:Caughey` | `test_damping.py` | DY10 | — |
| Sönüm matrisi koşulluluğu. | 0 | 3 | `core/damping.py:Caughey` | `test_damping.py` | DY10 | — |
| Sönüm parametrelerinin deneysel tanımlanabilirliği. | 0 | 3 | `core/damping.py:relaxation_spread` | `test_damping.py` | DY10 | verilen modelde Cramér–Rao sınırı |
| Farklı sönüm modellerinin geçerlilik aralıkları. | 0 | 2 | `core/damping.py:relaxation_fit` | `test_damping.py` | DY10 | bant içi uyum ve nedensellik; malzeme verisi yok |

## WP04

Zaman alanı ve doğrusal olmayan dinamik.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Newmark-beta. | 2 | 3 | `fem/dynamics_newmark.py:Newmark`<br>`solvers/time_schemes.py:Scheme`<br>`fem/transient.py:TransientResponse` | `test_newmark.py`<br>`test_transient_response.py` | DY15 | yalnız ortalama ivme, ızgara |
| HHT-alpha. | 0 | 3 | `solvers/time_schemes.py:Scheme` | `test_transient_response.py` | DY15 | — |
| Generalized-alpha. | 0 | 3 | `solvers/time_schemes.py:Scheme` | `test_transient_response.py` | DY15 | — |
| Central difference. | 0 | 3 | `fem/transient.py:TransientResponse` | `test_transient_response.py` | DY15 | — |
| Explicit dynamics. | 0 | 2 | `fem/transient.py:TransientResponse`<br>`solvers/time_schemes.py:largest_eigenvalue` | `test_transient_response.py` | DY15 | doğrusal, elastik |
| Implicit dynamics. | 2 | 3 | `fem/dynamics_newmark.py:Newmark`<br>`fem/transient.py:TransientResponse` | `test_newmark.py`<br>`test_transient_response.py` | DY15 | doğrusal |
| Energy-momentum methods. | 0 | 0 | — | — | — | — |
| Adaptive time integration. | 0 | 3 | `fem/transient.py:TransientResponse` | `test_transient_response.py` | DY15 | adım hatası kestirimdir |
| Lie-group integration, uygun dönel sistemlerde. | 0 | 3 | `core/rigid_motion.py:integrate_rotation` | `test_rigid_motion.py` | DY2 | katı cisim |
| Kararlılık. | 1 | 3 | `fem/dynamics_newmark.py:Newmark`<br>`solvers/time_schemes.py:Scheme` | `test_newmark.py`<br>`test_transient_response.py` | DY15 | — |
| Sayısal sönüm. | 0 | 3 | `solvers/time_schemes.py:Scheme` | `test_transient_response.py` | DY15 | — |
| Faz hatası. | 0 | 3 | `solvers/time_schemes.py:Scheme` | `test_transient_response.py` | DY15 | — |
| Enerji korunumu. | 2 | 3 | `fem/dynamics_newmark.py:Newmark`<br>`fem/transient.py:History` | `test_newmark.py`<br>`test_transient_response.py` | DY15 | — |
| Momentum korunumu. | 0 | 3 | `fem/transient.py:TransientResponse` | `test_transient_response.py` | DY15 | — |
| Yüksek frekans davranışı. | 0 | 3 | `solvers/time_schemes.py:Scheme` | `test_transient_response.py` | DY15 | — |
| Rijit sistemlerde performans. | 0 | 2 | `solvers/time_schemes.py:Branches` | `test_transient_response.py` | DY15 | çok hızlı gevşeme; mekanik kısıt yok |
| Nonlineer problemlerde yakınsama. | 0 | 0 | — | — | — | — |
| Zaman adımı hassasiyeti. | 0 | 3 | `fem/transient.py:TransientResponse` | `test_transient_response.py` | DY15 | — |
| Geometric nonlinearity. | 1 | 3 | `fem/nonlinear.py:NonlinearElasticity`<br>`fem/shell_nonlinear.py:NonlinearShell`<br>`fem/cubic_model.py:StVKSolid`<br>`fem/cubic_model.py:CubicModel` | `test_nonlinear.py`<br>`test_shell_nonlinear.py`<br>`test_nonlinear_vibration.py` | DY18 | dinamikte küçük model; malzeme elastik |
| Material nonlinearity. | 1 | 1 | `fem/mesh/history.py:HistoryProblem` | `test_history_fem.py` | — | yalnız durağan benzeri |
| Nonlinear normal modes. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Amplitude-dependent frequencies. | 0 | 3 | `solvers/periodic.py:HarmonicBalance`<br>`fem/cubic_model.py:CubicModel` | `test_nonlinear_vibration.py` | DY18 | — |
| Duffing-type responses. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Hardening and softening behavior. | 0 | 3 | `solvers/periodic.py:HarmonicBalance`<br>`fem/cubic_model.py:CubicModel` | `test_nonlinear_vibration.py` | DY18 | — |
| Harmonic balance. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Multi-harmonic balance. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Shooting methods. | 0 | 3 | `solvers/periodic.py:shoot` | `test_nonlinear_vibration.py` | DY18 | — |
| Periodic orbit continuation. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Floquet stability analysis. | 0 | 3 | `solvers/periodic.py:multipliers` | `test_nonlinear_vibration.py` | DY18 | — |
| Parametric resonance. | 0 | 2 | `solvers/periodic.py:multipliers` | `test_nonlinear_vibration.py` | DY18 | Mathieu ile; yapı için hazır bağlantı yok |
| Internal resonance. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | iki modlu sistemde |
| Subharmonic and superharmonic resonance. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Jump phenomena. | 0 | 3 | `solvers/periodic.py:HarmonicBalance` | `test_nonlinear_vibration.py` | DY18 | — |
| Snap-through dynamics. | 0 | 2 | `solvers/sudden_load.py:motion_from_rest` | `test_nonlinear_vibration.py` | DY18 | duruştaki şekillerle küçük model; atladıktan sonrası için değil |
| Dynamic buckling. | 0 | 2 | `solvers/sudden_load.py:sudden_load_limit` | `test_nonlinear_vibration.py` | DY18 | ani yük; tek serbestlikte enerji ölçütüyle doğrulandı |
| Transient nonlinear structural instability. | 0 | 2 | `solvers/sudden_load.py:motion_from_rest` | `test_nonlinear_vibration.py` | DY18 | küçük model |
| Contact-induced vibration, mevcut temas altyapısı yeterli olduğunda. | 0 | 0 | — | — | — | — |
| Maksimum transient displacement. | 0 | 0 | — | — | — | — |
| Maksimum transient acceleration. | 0 | 0 | — | — | — | — |
| Maksimum dinamik gerilme. | 0 | 0 | — | — | — | — |
| Kalıcı deformasyon. | 0 | 0 | — | — | — | — |
| Dinamik burkulma sınırı. | 0 | 0 | — | — | — | — |
| Plastik enerji disipasyonu. | 0 | 0 | — | — | — | — |
| Dinamik yük altında hasar. | 0 | 0 | — | — | — | — |
| Belirli bir yük geçmişinin tamamı boyunca dayanım. | 0 | 0 | — | — | — | — |
| Şok sonrası yapısal performans. | 0 | 0 | — | — | — | — |

## WP05

Rastgele titreşim ve şok.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Power spectral density — PSD. | 3 | 3 | `core/random_vibration.py:PSD` | `test_vibration.py` | — | — |
| Cross spectral density — CSD. | 0 | 3 | `core/cross_spectra.py:CrossSpectra` | `test_multi_axis_random.py` | DY16 | — |
| Çok eksenli rastgele titreşim. | 0 | 3 | `fem/multi_axis_random.py:MultiAxisRandom` | `test_multi_axis_random.py` | DY16 | — |
| Korelasyonlu uyarımlar. | 0 | 3 | `core/cross_spectra.py:CrossSpectra`<br>`fem/multi_axis_random.py:MultiAxisRandom` | `test_multi_axis_random.py` | DY16 | — |
| Çoklu mesnet uyarımı. | 0 | 3 | `fem/multi_axis_random.py:separate_supports` | `test_multi_axis_random.py` | DY16 | — |
| Stationary random processes. | 2 | 3 | `core/random_vibration.py:gaussian_history`<br>`fem/base_motion.py:BaseMotion`<br>`fem/multi_axis_random.py:MultiAxisRandom` | `test_vibration.py`<br>`test_base_motion.py`<br>`test_multi_axis_random.py` | DY16 | — |
| Nonstationary random processes. | 0 | 2 | `core/irregular_noise.py:modulated_covariance`<br>`fem/multi_axis_random.py:MultiAxisRandom` | `test_multi_axis_random.py` | DY16 | düzey zamanla değişir, spektrumun biçimi değişmez |
| Gaussian ve non-Gaussian yükler. | 0 | 2 | `core/irregular_noise.py:blow_kurtosis` | `test_multi_axis_random.py` | DY16 | darbe dizisinin basıklığı; başka dağılım yok |
| RMS displacement. | 2 | 3 | `fem/base_motion.py:BaseMotion`<br>`fem/multi_axis_random.py:MultiAxisRandom` | `test_base_motion.py`<br>`test_multi_axis_random.py` | DY16 | — |
| RMS velocity. | 0 | 3 | `fem/multi_axis_random.py:MultiAxisRandom` | `test_multi_axis_random.py` | DY16 | — |
| RMS acceleration. | 2 | 3 | `fem/base_motion.py:BaseMotion`<br>`fem/random_response.py:random_response`<br>`fem/multi_axis_random.py:MultiAxisRandom` | `test_base_motion.py`<br>`test_vibration.py`<br>`test_multi_axis_random.py` | DY16 | — |
| RMS stress. | 2 | 3 | `core/random_vibration.py:rms_von_mises`<br>`fem/multi_axis_random.py:RandomStress` | `test_vibration.py`<br>`test_multi_axis_random.py` | DY16 | — |
| Spectral moments. | 3 | 3 | `core/random_vibration.py:spectral_moments` | `test_vibration.py` | — | — |
| Autocorrelation functions. | 0 | 3 | `core/cross_spectra.py:autocorrelation` | `test_multi_axis_random.py` | DY16 | — |
| Coherence. | 0 | 3 | `core/cross_spectra.py:CrossSpectra`<br>`fem/multi_axis_random.py:RandomAnswer` | `test_multi_axis_random.py` | DY16 | — |
| Peak response estimation. | 0 | 3 | `core/stress_peaks.py:StressProcess`<br>`core/cross_spectra.py:largest_of` | `test_multi_axis_random.py` | DY16 | aşım hızı kesin, en büyük değer kestirim |
| Shock response spectrum — SRS. | 3 | 3 | `core/shock.py:shock_spectrum` | `test_base_motion.py` | — | — |
| Pseudo-velocity shock spectrum. | 0 | 3 | `core/cross_spectra.py:pseudo_velocity` | `test_multi_axis_random.py` | DY16 | — |
| Modal transient response. | 3 | 3 | `fem/base_motion.py:BaseMotion`<br>`fem/transient.py:TransientResponse` | `test_base_motion.py`<br>`test_transient_response.py` | DY15 | — |
| Random vibration fatigue. | 2 | 2 | `core/random_vibration.py:dirlik_damage_rate` | `test_vibration.py` | — | tek eksenli eşdeğer gerilme |
| Modal combination methods. | 2 | 3 | `core/shock.py:combine_modes`<br>`core/cross_spectra.py:combine_correlated` | `test_base_motion.py`<br>`test_multi_axis_random.py` | DY16 | abs, SRSS, NRL, CQC |
| SRSS ve CQC. | 1 | 3 | `core/shock.py:combine_modes`<br>`core/cross_spectra.py:cqc_correlation` | `test_base_motion.py`<br>`test_multi_axis_random.py` | DY16 | — |
| Missing-mass correction. | 2 | 2 | `fem/base_motion.py:base_motion` | `test_base_motion.py` | — | — |
| Residual flexibility correction. | 3 | 3 | `fem/base_motion.py:base_motion` | `test_base_motion.py` | — | — |
| Modal truncation error estimation. | 0 | 3 | `fem/transient.py:TransientResponse`<br>`fem/frequency_response.py:ModalExpansion` | `test_transient_response.py`<br>`test_frequency_response.py` | DY15 | sınır; yer değiştirme için |

## WP06

Rotor, aeroelastisite, bağlaşık dinamik.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Gyroscopic matrices. | 0 | 3 | `fem/rotating.py:RotatingStructure`<br>`solvers/gyroscopic.py:whirl_modes` | `test_rotating.py` | DY17 | — |
| Coriolis effects. | 0 | 3 | `fem/rotating.py:RotatingStructure` | `test_rotating.py` | DY17 | — |
| Centrifugal stiffening. | 0 | 3 | `fem/rotating.py:RotatingStructure` | `test_rotating.py` | DY17 | dönmenin gerilmesinde birinci mertebe |
| Rotating beam dynamics. | 0 | 3 | `fem/rotating.py:RotatingStructure` | `test_rotating.py` | DY17 | katı eleman; kabuk yok |
| Rotor unbalance response. | 0 | 3 | `fem/rotating.py:RotatingStructure` | `test_rotating.py` | DY17 | — |
| Critical speeds. | 0 | 3 | `fem/rotating.py:RotatingStructure` | `test_rotating.py` | DY17 | — |
| Forward and backward whirl. | 0 | 3 | `fem/rotating.py:RotatingModes` | `test_rotating.py` | DY17 | — |
| Campbell diagrams. | 0 | 3 | `fem/rotating.py:Campbell` | `test_rotating.py` | DY17 | nokta kümesi; hız boyunca mod takibi yok |
| Anisotropic bearings. | 0 | 3 | `fem/rotating.py:Bearing` | `test_rotating.py` | DY17 | — |
| Rotor stability. | 0 | 3 | `fem/rotating.py:RotatingStructure`<br>`solvers/gyroscopic.py:whirl_count` | `test_rotating.py` | DY17 | — |
| Speed-dependent modal analysis. | 0 | 3 | `fem/rotating.py:RotatingStructure` | `test_rotating.py` | DY17 | — |
| Reduced-order aerodynamic loading. | 0 | 0 | — | — | — | — |
| Static divergence. | 0 | 0 | — | — | — | — |
| Flutter. | 0 | 0 | — | — | — | — |
| Vibration–aerodynamic coupling. | 0 | 0 | — | — | — | — |
| Unsteady aerodynamic models. | 0 | 0 | — | — | — | — |
| Added mass. | 0 | 0 | — | — | — | — |
| Fluid-induced vibration. | 0 | 0 | — | — | — | — |
| Lock-in behavior. | 0 | 0 | — | — | — | — |
| Aeroelastic stability boundaries. | 0 | 0 | — | — | — | — |
| Thermoelastic damping. | 0 | 0 | — | — | — | — |
| Thermally induced modal changes. | 0 | 0 | — | — | — | — |
| Fluid–structure interaction. | 0 | 0 | — | — | — | — |
| Piezoelectric structural dynamics. | 0 | 0 | — | — | — | — |
| Aktif ve pasif titreşim kontrolü. | 0 | 0 | — | — | — | — |
| Taşıyıcı yapıyla titreşim izolatörünün eş zamanlı tasarımı. | 0 | 0 | — | — | — | — |

## WP07

Yorulma.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Stress-life methods. | 1 | 1 | `core/fatigue.py:stress_life` | `test_fatigue.py` | — | — |
| Strain-life methods. | 1 | 1 | `core/fatigue.py:strain_life` | `test_fatigue.py` | — | — |
| S–N curves. | 1 | 1 | `core/fatigue.py:basquin_life` | `test_fatigue.py` | — | — |
| ε–N curves. | 1 | 1 | `core/fatigue.py:strain_life` | `test_fatigue.py` | — | — |
| Basquin. | 1 | 1 | `core/fatigue.py:basquin_life` | `test_fatigue.py` | — | — |
| Coffin–Manson. | 1 | 1 | `core/fatigue.py:strain_life_amplitude` | `test_fatigue.py` | — | — |
| Morrow. | 0 | 0 | — | — | — | — |
| Smith–Watson–Topper. | 1 | 1 | `core/fatigue.py:swt_parameter` | `test_fatigue.py` | — | — |
| Goodman. | 1 | 1 | `core/fatigue.py:goodman_amplitude` | `test_fatigue.py` | — | — |
| Gerber. | 0 | 0 | — | — | — | — |
| Haigh diagrams. | 0 | 0 | — | — | — | — |
| Mean stress corrections. | 1 | 1 | `core/fatigue.py:goodman_amplitude` | `test_fatigue.py` | — | — |
| High-cycle fatigue. | 1 | 2 | `core/fatigue.py:stress_life`<br>`core/critical_plane.py:EnduranceLimits`<br>`optimization/fatigue.py:FatigueIndex` | `test_fatigue.py`<br>`test_multiaxial_fatigue.py` | DY19 | ölçülmüş ömürle karşılaştırma yok |
| Low-cycle fatigue. | 1 | 1 | `core/fatigue.py:strain_life` | `test_fatigue.py` | — | — |
| Variable-amplitude fatigue. | 1 | 1 | `core/fatigue.py:miner_damage` | `test_fatigue.py` | — | — |
| Rainflow counting. | 1 | 1 | `core/fatigue.py:rainflow` | `test_fatigue.py` | — | ASTM E1049 ile aynı olduğu iddia edilmiyor |
| Palmgren–Miner damage accumulation. | 1 | 3 | `core/fatigue.py:miner_damage`<br>`optimization/fatigue.py:FatigueIndex` | `test_fatigue.py`<br>`test_multiaxial_fatigue.py` | DY19 | bloklar; sıra etkisi yok |
| Critical plane methods. | 0 | 3 | `core/critical_plane.py:worst_plane` | `test_multiaxial_fatigue.py` | DY19 | — |
| Findley criterion. | 0 | 3 | `core/critical_plane.py:EnduranceLimits` | `test_multiaxial_fatigue.py` | DY19 | — |
| Brown–Miller. | 0 | 2 | `core/critical_plane.py:strain_parameters` | `test_multiaxial_fatigue.py` | DY19 | parametre; ömür denklemi yok |
| Fatemi–Socie. | 0 | 2 | `core/critical_plane.py:strain_parameters` | `test_multiaxial_fatigue.py` | DY19 | parametre; ömür denklemi yok |
| Dang Van. | 0 | 3 | `core/critical_plane.py:EnduranceLimits` | `test_multiaxial_fatigue.py` | DY19 | — |
| Crossland. | 0 | 3 | `core/critical_plane.py:EnduranceLimits` | `test_multiaxial_fatigue.py` | DY19 | — |
| Sines. | 0 | 3 | `core/critical_plane.py:EnduranceLimits` | `test_multiaxial_fatigue.py` | DY19 | — |
| Non-proportional loading. | 0 | 3 | `core/critical_plane.py:smallest_ball`<br>`core/critical_plane.py:worst_plane` | `test_multiaxial_fatigue.py` | DY19 | değişken genlikte sayım yok |
| Phase differences between stress components. | 0 | 3 | `core/critical_plane.py:worst_plane`<br>`core/spectral_fatigue.py:plane_damage` | `test_multiaxial_fatigue.py` | DY19 | — |
| Multiaxial strain histories. | 0 | 2 | `core/critical_plane.py:strain_parameters` | `test_multiaxial_fatigue.py` | DY19 | tekrarlı geçmiş |
| Cyclic plasticity coupling. | 0 | 0 | — | — | — | — |
| Spectral fatigue. | 1 | 3 | `core/random_vibration.py:dirlik_damage_rate`<br>`core/spectral_fatigue.py:damage_rate` | `test_vibration.py`<br>`test_multiaxial_fatigue.py` | DY19 | iki tepede az hasar verir |
| Narrow-band approximation. | 1 | 3 | `core/random_vibration.py:narrow_band_damage_rate`<br>`core/spectral_fatigue.py:damage_rate` | `test_vibration.py`<br>`test_multiaxial_fatigue.py` | DY19 | — |
| Dirlik method. | 1 | 3 | `core/random_vibration.py:dirlik_damage_rate`<br>`core/spectral_fatigue.py:damage_rate` | `test_vibration.py`<br>`test_multiaxial_fatigue.py` | DY19 | — |
| Tovo–Benasciutti. | 0 | 3 | `core/spectral_fatigue.py:tovo_benasciutti_damage_rate` | `test_multiaxial_fatigue.py` | DY19 | iki tepede k = 5 için kayıtlı sınır tutmadı |
| Wide-band fatigue. | 1 | 3 | `core/random_vibration.py:dirlik_damage_rate`<br>`core/spectral_fatigue.py:damage_rate` | `test_vibration.py`<br>`test_multiaxial_fatigue.py` | DY19 | — |
| Multiaxial spectral fatigue. | 0 | 3 | `core/spectral_fatigue.py:plane_damage`<br>`fem/multi_axis_random.py:RandomStress` | `test_multiaxial_fatigue.py` | DY19 | düzlemde tek bileşen; normal ve kesme birlikte değil |
| FFT-based fatigue analysis. | 0 | 0 | — | — | — | — |
| PSD-to-damage methods. | 1 | 3 | `core/random_vibration.py:dirlik_damage_rate`<br>`core/spectral_fatigue.py:damage_rate`<br>`fem/multi_axis_random.py:RandomStress` | `test_vibration.py`<br>`test_multiaxial_fatigue.py` | DY19 | — |
| Ply-level fatigue. | 0 | 0 | — | — | — | — |
| Progressive stiffness degradation. | 1 | 1 | `core/ply_damage.py:LaminateDamage` | `test_ply_damage.py` | — | durağan yükte, çevrim sayısıyla değil |
| Residual strength. | 0 | 0 | — | — | — | — |
| Matrix cracking. | 0 | 0 | — | — | — | — |
| Fiber fatigue. | 0 | 0 | — | — | — | — |
| Delamination fatigue. | 0 | 0 | — | — | — | — |
| Çok eksenli kompozit yorulması. | 0 | 0 | — | — | — | — |
| Sıcaklık ve çevresel etkiler. | 0 | 0 | — | — | — | — |
| Yük oranına bağlı davranış. | 0 | 0 | — | — | — | — |
| Minimize mass subject to fatigue lifetime. | 0 | 2 | `optimization/fatigue.py:FatigueIndex` | `test_multiaxial_fatigue.py` | DY19 | kısıt olarak var; amaç olarak denendi |
| Maximize predicted lifetime. | 0 | 3 | `optimization/fatigue.py:FatigueIndex` | `test_multiaxial_fatigue.py` | DY19 | eleman merkezinde, iki boyutlu örnek |
| Minimize accumulated fatigue damage. | 0 | 3 | `optimization/fatigue.py:FatigueIndex` | `test_multiaxial_fatigue.py` | DY19 | — |
| Robust fatigue design. | 0 | 0 | — | — | — | — |
| Fatigue reliability constraints. | 0 | 0 | — | — | — | — |

## WP08

Kırılma ve çatlak büyümesi.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Linear elastic fracture mechanics. | 2 | 2 | `fem/mesh/jintegral.py:domain_integrals` | `test_jintegral.py` | — | 2-B |
| Stress intensity factors. | 2 | 2 | `fem/mesh/jintegral.py:domain_integrals` | `test_jintegral.py` | — | 2-B |
| Mode I, Mode II, Mode III. | 0 | 0 | — | — | — | — |
| Mixed-mode fracture. | 2 | 2 | `fem/mesh/jintegral.py:domain_integrals`<br>`core/cohesive.py:CohesiveLaw` | `test_jintegral.py`<br>`test_mmb.py` | — | — |
| J-integral. | 2 | 2 | `fem/mesh/jintegral.py:domain_integrals` | `test_jintegral.py` | — | 2-B, doğrusal |
| Interaction integral. | 2 | 2 | `fem/mesh/jintegral.py:domain_integrals` | `test_jintegral.py` | — | — |
| VCCT. | 2 | 2 | `fem/mesh/crack_closure.py:energy_release` | `test_cohesive_mode_history.py` | — | — |
| R-curves. | 0 | 0 | — | — | — | — |
| Crack initiation. | 2 | 2 | `core/cohesive.py:CohesiveLaw`<br>`fem/mesh/phase_field.py:PhaseFieldProblem` | `test_cohesive.py`<br>`test_phase_field.py` | — | — |
| Crack propagation. | 2 | 2 | `fem/mesh/delamination.py:propagate_mmb` | `test_mmb.py` | — | verilen yolda |
| Crack closure. | 0 | 0 | — | — | — | — |
| Paris law. | 1 | 1 | `core/fatigue.py:paris_life` | `test_fatigue.py` | — | sabit genlik, sabit Y |
| Walker law. | 0 | 0 | — | — | — | — |
| Forman law. | 0 | 0 | — | — | — | — |
| NASGRO-type crack growth models. | 0 | 0 | — | — | — | — |
| Fatigue thresholds. | 0 | 0 | — | — | — | — |
| Near-instability crack growth. | 0 | 0 | — | — | — | — |
| Variable-amplitude crack growth. | 0 | 0 | — | — | — | — |
| Load sequence effects. | 0 | 0 | — | — | — | — |
| Crack retardation. | 0 | 0 | — | — | — | — |
| Cohesive fatigue. | 0 | 0 | — | — | — | — |
| Phase-field fatigue. | 0 | 0 | — | — | — | — |
| Delamination propagation. | 2 | 2 | `fem/mesh/delamination.py:propagate_mmb` | `test_mmb.py` | — | — |

## WP09

Kusura duyarlı tasarım.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Nonlinear buckling. | 2 | 3 | `fem/shell_nonlinear.py:NonlinearShell`<br>`fem/nonlinear.py:NonlinearElasticity`<br>`fem/koiter.py:critical_state` | `test_shell_nonlinear.py`<br>`test_nonlinear.py`<br>`test_imperfections.py` | DY21 | — |
| Post-buckling response. | 2 | 3 | `solvers/imperfection.py:imperfection_study`<br>`fem/koiter.py:PostBuckling` | `test_imperfection.py`<br>`test_imperfections.py` | DY21 | — |
| Limit point detection. | 3 | 3 | `solvers/continuation.py:locate_critical`<br>`fem/imperfect.py:ImperfectStructure` | `test_bifurcation.py`<br>`test_imperfections.py` | DY21 | — |
| Bifurcation tracking. | 2 | 2 | `solvers/continuation.py:locate_critical` | `test_bifurcation.py` | DY21 | çatallanma yük boyunca bulunuyor; bir parametre değişirken izlenmiyor |
| Branch switching. | 2 | 2 | `solvers/continuation.py:switch_branch` | `test_bifurcation.py` | — | — |
| Arc-length continuation. | 3 | 3 | `solvers/continuation.py:arc_length` | `test_continuation.py` | — | — |
| Snap-through. | 3 | 3 | `solvers/continuation.py:arc_length` | `test_continuation.py` | — | — |
| Snap-back. | 0 | 3 | `solvers/continuation.py:arc_length` | `test_imperfections.py` | DY21 | — |
| Koiter perturbation theory. | 0 | 3 | `fem/koiter.py:PostBuckling` | `test_imperfections.py` | DY21 | — |
| Imperfection sensitivity. | 2 | 3 | `solvers/imperfection.py:imperfection_study`<br>`optimization/imperfect_panel.py:imperfect_panel`<br>`fem/koiter.py:PostBuckling`<br>`fem/imperfect.py:ImperfectStructure` | `test_imperfection.py`<br>`test_imperfect_panel.py`<br>`test_imperfections.py` | DY21 | analiz; tasarım yanıtı değil |
| Worst-case imperfections. | 0 | 2 | `fem/imperfect.py:ImperfectStructure` | `test_imperfections.py` | DY21 | durağan noktadır; bütün biçimlerin en kötüsü olduğu kanıtlanmıyor, 60 rastgele biçimle sınandı |
| Multiple-mode imperfections. | 0 | 3 | `fem/koiter.py:PostBuckling` | `test_imperfections.py` | DY21 | — |
| Random imperfection fields. | 0 | 3 | `fem/koiter.py:shape_fields` | `test_imperfections.py` | DY21 | — |
| Measured imperfection fields. | 0 | 2 | `fem/koiter.py:shape_fields` | `test_imperfections.py` | DY21 | alan ölçülen noktalara koşullanıyor; ölçülmüş gerçek bir biçim denenmedi |
| Manufacturing-induced residual stresses. | 0 | 0 | — | — | — | — |
| Collapse load sensitivity. | 0 | 3 | `fem/imperfect.py:LimitPoint` | `test_imperfections.py` | DY21 | — |

## WP10

Kompozit ve sandviç.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Layerwise theories. | 0 | 0 | — | — | — | — |
| Higher-order shear deformation theories. | 0 | 0 | — | — | — | — |
| Continuum shell elements. | 0 | 0 | — | — | — | — |
| Solid-shell elements. | 0 | 0 | — | — | — | — |
| Interlaminar stress recovery. | 3 | 3 | `fem/laminated_shell.py:LaminatedShell` | `test_laminated_shell.py` | — | — |
| Ply-level progressive damage. | 2 | 2 | `core/ply_damage.py:LaminateDamage` | `test_ply_damage.py` | — | — |
| Hashin. | 2 | 2 | `optimization/laminate_failure.py:first_ply_failure` | `test_laminate.py` | — | — |
| Puck. | 0 | 0 | — | — | — | — |
| LaRC04 ve uygun ileri kırılma kriterleri. | 1 | 1 | `core/larc04.py:LaRC04LinearShear` | `test_larc04.py` | — | — |
| Fiber kinking. | 0 | 0 | — | — | — | — |
| Matrix cracking. | 2 | 2 | `core/ply_damage.py:LaminateDamage` | `test_ply_damage.py` | — | — |
| Delamination initiation and growth. | 2 | 2 | `core/cohesive.py:CohesiveLaw`<br>`core/sublaminate.py:Sublaminate` | `test_cohesive.py`<br>`test_sublaminate.py` | — | — |
| Compression-after-impact. | 0 | 0 | — | — | — | — |
| Open-hole compression. | 0 | 0 | — | — | — | — |
| Bearing failure. | 0 | 0 | — | — | — | — |
| Face–core debonding. | 0 | 0 | — | — | — | — |
| Core crushing. | 0 | 0 | — | — | — | — |
| Honeycomb anisotropy. | 1 | 1 | `core/sandwich.py:CoreData` | `test_sandwich.py` | — | veri varsayım |
| Insert modeling. | 0 | 0 | — | — | — | — |
| Sandwich joint failures. | 0 | 0 | — | — | — | — |
| Ply drops. | 0 | 0 | — | — | — | — |
| Manufacturing residual stress. | 1 | 1 | `fem/mesh/cure_slab.py:CureSlab` | `test_cure_slab.py` | — | plaka kesiti |
| Cure-induced distortion. | 0 | 0 | — | — | — | — |
| Dinamik yük altında kompozit hasarı. | 0 | 0 | — | — | — | — |
| Kompozit yorulması. | 0 | 0 | — | — | — | — |
| Hasarlı laminatın modal analizi. | 0 | 0 | — | — | — | — |
| Hasarın doğal frekanslara etkisi. | 0 | 0 | — | — | — | — |
| Delaminasyonun mod şekillerine etkisi. | 0 | 0 | — | — | — | — |
| Vibration-based damage detection. | 0 | 0 | — | — | — | — |
| Modal parametrelerden hasar yeri ve boyutunun belirlenmesi. | 0 | 0 | — | — | — | — |

## WP11

Dinamik metamalzeme.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Bloch–Floquet periodicity. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | — |
| Wave propagation. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | sonlu sıra ile karşılaştırıldı; zaman alanı yok |
| Dispersion relations. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | — |
| Phononic crystals. | 0 | 3 | `fem/bloch.py:PeriodicCell`<br>`optimization/band_gap.py:RelativeBandGap` | `test_periodic_waves.py` | DY20 | — |
| Brillouin zones. | 0 | 3 | `fem/bloch.py:PeriodicCell`<br>`solvers/phase_cover.py:cover_phases` | `test_periodic_waves.py`<br>`test_medium_bands.py` | DY20 | kenar yürüyüşü yalnız resim; kanıt bütün bölgede |
| Frequency band structures. | 0 | 3 | `fem/bloch.py:PeriodicCell`<br>`configuration/components/waves.py:register_waves` | `test_periodic_waves.py` | DY20 | — |
| Group velocity. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | — |
| Phase velocity. | 0 | 2 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | ω/|k|; ayrı işlev yok |
| Elastic wave attenuation. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | — |
| Local resonance. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | kütle içinde kütle zinciri ve ağlı hücre |
| Bragg scattering. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | katmanlı ortam |
| Stop bands. | 0 | 3 | `fem/bloch.py:BandGap`<br>`fem/pixel_medium.py:PixelMedium` | `test_periodic_waves.py`<br>`test_medium_bands.py` | DY20 | bütün dalgalar için kanıtlı; pikseller için ağ hatası dahil (RB1) |
| Dynamic homogenization. | 0 | 1 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | yalnız etkin kütle |
| Frequency-dependent effective mass. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | — |
| Frequency-dependent effective stiffness. | 0 | 0 | — | — | — | — |
| Bandgap maximization. | 0 | 3 | `optimization/band_gap.py:RelativeBandGap`<br>`optimization/band_gap.py:CriticalPhases` | `test_periodic_waves.py`<br>`test_critical_phases.py` | DY20 | iki katı; kritik dalga vektörleri her tasarımda yeniden aranır (RB2); delikli hücre tasarımı denenmedi |
| Target-frequency vibration isolation. | 0 | 0 | — | — | — | — |
| Broadband vibration attenuation. | 0 | 2 | `optimization/band_gap.py:RelativeBandGap` | `test_periodic_waves.py` | DY20 | göreli genişlik; belli bir banda yerleştirme yok |
| Locally resonant lattices. | 0 | 2 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | çözümleme var, tasarım yok |
| Graded phononic structures. | 0 | 0 | — | — | — | — |
| Anisotropic wave control. | 0 | 0 | — | — | — | — |
| Waveguides. | 0 | 2 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | serbest yüzeyli şerit; hat kusuru yok |
| Multi-material dynamic metamaterials. | 0 | 3 | `optimization/band_gap.py:RelativeBandGap` | `test_periodic_waves.py` | DY20 | iki malzeme, ortak Poisson oranı |

## WP12

Dinamik topoloji optimizasyonu.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Kütle. | 3 | 3 | `optimization/responses.py:Volume` | `test_core.py` | — | — |
| Statik rijitlik. | 3 | 3 | `optimization/responses.py:Compliance` | `test_core.py` | — | — |
| Gerilme. | 3 | 3 | `optimization/stress.py:FailureIndex` | `test_stress.py` | — | — |
| Doğal frekans. | 2 | 3 | `optimization/dynamics.py:FrequencyMargin`<br>`optimization/dynamics.py:TrackedFrequency` | `test_modal.py`<br>`test_mode_identity.py` | DY9 | — |
| Frekans bandı. | 0 | 3 | `optimization/band.py:ExcludedBand`<br>`optimization/band.py:BandPeak` | `test_band_design.py` | DY14 | — |
| Modal participation. | 0 | 0 | — | — | — | — |
| Rezonans tepkisi. | 1 | 3 | `optimization/harmonic.py:HarmonicResponse`<br>`optimization/band.py:BandPeak` | `test_vibration.py`<br>`test_band_design.py` | DY14 | verilen frekans noktalarında |
| Transient displacement. | 1 | 1 | `optimization/transient.py:DynamicCompliance` | `test_transient_study.py` | — | yalnız zaman ortalaması |
| Transient stress. | 0 | 0 | — | — | — | — |
| Random vibration response. | 0 | 2 | `optimization/band.py:BandMeanSquare` | `test_band_design.py` | DY14 | bir yöndeki yanıtın RMS değeri; ızgara |
| Shock response. | 0 | 0 | — | — | — | — |
| Fatigue damage. | 0 | 3 | `optimization/fatigue.py:FatigueIndex` | `test_multiaxial_fatigue.py` | DY19 | yük blokları; ölçülmüş ömür yok |
| Crack growth. | 0 | 0 | — | — | — | — |
| Collapse load. | 0 | 0 | — | — | — | — |
| Thermal performance. | 3 | 3 | `optimization/thermal.py:TemperatureRatio` | `test_steady_heat.py` | — | — |
| Hasar toleransı. | 2 | 2 | `optimization/fail_safe.py:FailSafeCompliance` | `test_fail_safe.py` | — | parça kaybı modeli |
| Eigenvalue aggregation. | 3 | 3 | `optimization/dynamics.py:MinEigenvalueKS` | `test_modal.py` | — | — |
| Cluster-invariant eigenvalue sensitivities. | 0 | 3 | `solvers/eigen_derivatives.py:group_rates`<br>`optimization/band.py:ExcludedBand` | `test_eigen_derivatives.py`<br>`test_band_design.py` | DY6 | — |
| Adjoint frequency-domain sensitivities. | 2 | 3 | `fem/harmonic.py:HarmonicElasticity`<br>`optimization/band.py:BandPeak` | `test_vibration.py`<br>`test_band_design.py` | DY14 | — |
| Transient adjoints. | 2 | 2 | `fem/dynamics_newmark.py:Newmark` | `test_newmark.py` | — | — |
| Complex-valued differentiation. | 2 | 2 | `fem/harmonic.py:HarmonicElasticity` | `test_vibration.py` | — | — |
| Topology derivatives. | 0 | 0 | — | — | — | — |
| Shape derivatives. | 0 | 0 | — | — | — | — |
| Multi-objective optimization. | 2 | 2 | `optimization/pareto.py:nondominated` | `test_pareto.py` | — | — |
| Robust optimization. | 2 | 2 | `optimization/robust.py:Robust` | `test_robust.py` | — | — |
| Reliability-based design optimization. | 0 | 0 | — | — | — | — |
| Chance constraints. | 0 | 0 | — | — | — | — |
| Worst-case design. | 0 | 0 | — | — | — | — |
| Risk-aware optimization. | 2 | 2 | `optimization/uq.py:ScenarioCompliance` | `test_uq.py` | — | — |
| Pareto frontier exploration. | 2 | 2 | `optimization/exploration.py:explore` | `test_exploration.py` | — | — |

## WP13

Genel ağda üretilebilirlik.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Density projection. | 3 | 3 | `design/chain.py:HeavisideProjection` | `test_core.py` | — | genel ağda yok |
| Heaviside continuation. | 3 | 3 | `optimizers/schedule.py:BetaContinuation` | `test_core.py` | — | — |
| Robust eroded/intermediate/dilated formulations. | 3 | 3 | `optimization/robust.py:Robust` | `test_robust.py` | — | ızgara |
| PDE filters. | 3 | 3 | `design/pde_filter.py:HelmholtzFilter` | `test_pde_filter.py` | — | — |
| Mesh-independent length-scale control. | 2 | 2 | `optimization/lengthscale.py:LocalVolume` | `test_lengthscale.py` | — | — |
| Minimum feature size. | 2 | 2 | `optimization/robust.py:Robust` | `test_lengthscale.py` | — | — |
| Maximum feature size. | 2 | 2 | `optimization/lengthscale.py:LocalVolume` | `test_lengthscale.py` | — | — |
| Connectivity. | 2 | 2 | `optimization/connectivity.py:one_body` | `test_onebody.py` | — | — |
| Overhang constraints. | 2 | 2 | `design/manufacturing.py:AMFilter` | `test_manufacturing.py` | — | — |
| Machining constraints. | 1 | 1 | `design/manufacturing.py:Casting` | `test_manufacturing.py` | — | tek yön çekme |
| Casting constraints. | 2 | 2 | `design/manufacturing.py:Casting` | `test_manufacturing.py` | — | — |
| Manufacturing tolerances. | 0 | 0 | — | — | — | — |
| Stress singularity treatment. | 2 | 2 | `optimization/stress_singularity.py:assess_peak` | `test_stress_singularity.py` | — | — |
| Adaptive remeshing. | 0 | 2 | `fem/mesh/recovery.py:adapt` | `test_mesh_recovery.py` | GA5 | durağan doğrusal analizde; tasarım döngüsünün içinde değil |
| Level-set methods. | 0 | 0 | — | — | — | — |
| Body-fitted reanalysis. | 2 | 2 | `post/verify.py:reverify` | `test_post_verify.py` | — | durağan |
| Shape optimization after topology optimization. | 0 | 0 | — | — | — | — |

## WP14

Başarım.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Matrix-free FEM. | 2 | 2 | `fem/elastic_gmg.py:ElasticityGMG` | `test_gmg.py` | — | 3-B ızgara, durağan |
| Sparse assembly optimization. | 3 | 3 | `fem/mesh/assembly.py:Pattern` | `test_mesh_assembly.py` | — | — |
| Element batching. | 3 | 3 | `fem/mesh/kernels.py:btcb` | `test_element_products.py` | — | — |
| Vectorized constitutive updates. | 3 | 3 | `core/conformance.py:check_law` | `test_conformance.py` | — | — |
| Algebraic multigrid. | 0 | 3 | `solvers/amg.py:SmoothedAggregation` | `test_multigrid.py` | GA6 | 980 100 bilinmeyene kadar; ince duvarlarda yineleme sayısı artar |
| Geometric multigrid. | 2 | 2 | `solvers/gmg.py:GMGSolver` | `test_gmg.py` | — | — |
| Domain decomposition. | 0 | 0 | — | — | — | — |
| Additive Schwarz. | 0 | 0 | — | — | — | — |
| Block preconditioners. | 2 | 2 | `solvers/saddle.py:SaddleOperator` | `test_saddle.py` | — | — |
| Schur complement methods. | 1 | 1 | `solvers/saddle.py:SaddleOperator` | `test_saddle.py` | — | — |
| Distributed sparse solvers. | 0 | 0 | — | — | — | — |
| GPU acceleration. | 1 | 1 | `solvers/gmg.py:GMGSolver` | `test_gmg.py` | — | bu ortamda CUDA yok |
| Mixed-precision methods. | 0 | 0 | — | — | — | — |
| Iterative refinement. | 3 | 3 | `solvers/diagnostics.py:iterative_refinement` | `test_solver_diagnostics.py` | — | — |
| Deflation. | 2 | 2 | `solvers/gmg_deflation.py:IslandDeflation` | `test_gmg.py` | — | — |
| Krylov subspace recycling. | 0 | 0 | — | — | — | — |
| Corotational kernels. | 0 | 0 | — | — | — | — |
| Sparse eigensolvers. | 2 | 2 | `fem/modal.py:lowest_modes` | `test_modal.py` | — | — |
| Reduced-order modeling. | 1 | 1 | `optimization/rom.py:PODModel` | `test_rom.py` | — | durağan |
| Component mode synthesis. | 0 | 0 | — | — | — | — |
| Craig–Bampton reduction. | 0 | 0 | — | — | — | — |
| Guyan reduction. | 0 | 0 | — | — | — | — |
| POD. | 2 | 2 | `optimization/rom.py:PODModel` | `test_rom.py` | — | — |
| Hyper-reduction. | 0 | 0 | — | — | — | — |
| Adaptive model order selection. | 0 | 0 | — | — | — | — |
| 100.000 DOF. | 0 | 0 | — | — | — | — |
| 250.000 DOF. | 0 | 0 | — | — | — | — |
| 500.000 DOF. | 0 | 0 | — | — | — | — |
| 1.000.000 DOF. | 0 | 0 | — | — | — | — |
| Donanım uygunsa daha büyük problemler. | 0 | 0 | — | — | — | — |
| Eleman türü ve ağ büyüklüğü. | 0 | 0 | — | — | — | — |
| Fizik modeli. | 0 | 0 | — | — | — | — |
| Matrisin sparsity özellikleri. | 0 | 0 | — | — | — | — |
| Çözücü türü. | 0 | 0 | — | — | — | — |
| Tolerans. | 0 | 0 | — | — | — | — |
| Artık. | 0 | 0 | — | — | — | — |
| İterasyon sayısı. | 0 | 0 | — | — | — | — |
| Donanım. | 0 | 0 | — | — | — | — |
| İş parçacığı sayısı. | 0 | 0 | — | — | — | — |
| Peak RAM ve VRAM. | 0 | 0 | — | — | — | — |
| Assembly time. | 0 | 0 | — | — | — | — |
| Factorization time. | 0 | 0 | — | — | — | — |
| Solve time. | 0 | 0 | — | — | — | — |
| Gradient time. | 0 | 0 | — | — | — | — |
| Total optimization time. | 0 | 0 | — | — | — | — |

## WP15

Doğrulama ve validasyon.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Single-degree-of-freedom oscillator. | 0 | 0 | — | — | — | — |
| Multi-degree-of-freedom systems. | 0 | 0 | — | — | — | — |
| Damped oscillators. | 0 | 0 | — | — | — | — |
| Euler–Bernoulli beams. | 2 | 2 | `tests/toporlogy/test_mesh_responses.py:` | `test_mesh_responses.py` | — | frekans, burkulma |
| Timoshenko beams. | 2 | 2 | `tests/toporlogy/test_timoshenko_cantilever.py:` | `test_timoshenko_cantilever.py` | — | durağan |
| Kirchhoff plates. | 0 | 0 | — | — | — | — |
| Mindlin plates. | 3 | 3 | `fem/plate.py:MindlinPlate` | `test_plate.py` | — | durağan |
| Laminated plates. | 3 | 3 | `fem/laminated_shell.py:LaminatedShell` | `test_laminated_shell.py` | — | — |
| Cylindrical shells. | 3 | 3 | `fem/laminated_shell.py:LaminatedShell` | `test_cylinder.py` | — | burkulma |
| Rotating beams. | 0 | 0 | — | — | — | — |
| Coupled oscillators. | 0 | 0 | — | — | — | — |
| Duffing oscillator. | 0 | 0 | — | — | — | — |
| Parametrically excited oscillators. | 0 | 0 | — | — | — | — |
| Fracture mechanics solutions. | 2 | 2 | `fem/mesh/jintegral.py:domain_integrals` | `test_jintegral.py` | — | — |
| Klasik yorulma ve çatlak büyümesi çözümleri. | 0 | 0 | — | — | — | — |
| Abaqus. | 0 | 0 | — | — | — | — |
| CalculiX. | 0 | 3 | `tests/toporlogy/_calculix.py:` | `test_mesh_model.py`<br>`test_mesh_files.py`<br>`test_fe_benchmarks.py` | GA4 | aynı ağda yer değiştirme, tepki, sıcaklık, frekans |
| Code_Aster. | 0 | 0 | — | — | — | — |
| OpenSees. | 0 | 0 | — | — | — | — |
| NEML. | 3 | 3 | `tests/toporlogy/test_neml_crosscheck.py:` | `test_neml_crosscheck.py` | — | bünye yasaları |
| scikit-fem. | 3 | 3 | `tests/toporlogy/test_skfem_crosscheck.py:` | `test_skfem_crosscheck.py` | — | — |
| pyfe3d. | 3 | 3 | `tests/toporlogy/test_shell_crosscheck.py:` | `test_shell_crosscheck.py` | — | kabuk |
| SLEPc. | 0 | 0 | — | — | — | — |
| PETSc. | 0 | 0 | — | — | — | — |
| FEniCSx. | 0 | 0 | — | — | — | — |
| MOOSE. | 0 | 0 | — | — | — | — |
| Diğer uygun bilimsel açık kaynak yazılımlar. | 0 | 3 | `tests/toporlogy/_ngsolve_benchmarks.py:` | `test_fe_benchmarks.py` | GA10 | NGSolve, 5–10. derece elemanlarla yakınsamış değerler |
| Özfrekanslar ve mod şekilleri. | 2 | 2 | `tests/toporlogy/test_shell_crosscheck.py:` | `test_shell_crosscheck.py`<br>`test_modal.py` | — | kabuk frekansı pyfe3d ile %0,02 |
| Sönümlü sistemler. | 0 | 0 | — | — | — | — |
| FRF eğrileri. | 0 | 0 | — | — | — | — |
| Modal katılım faktörleri. | 0 | 0 | — | — | — | — |
| Transient response. | 0 | 0 | — | — | — | — |
| Kompozit hasarı. | 1 | 1 | `tests/toporlogy/test_ply_damage.py:` | `test_ply_damage.py` | — | deneyle, ikinci kodla değil |
| Nonlineer burkulma. | 0 | 0 | — | — | — | — |
| Göçme yükleri. | 0 | 0 | — | — | — | — |
| Çatlak büyümesi. | 0 | 0 | — | — | — | — |
| Yorulma ömrü. | 0 | 0 | — | — | — | — |
| Random vibration. | 0 | 0 | — | — | — | — |
| NAFEMS benchmarkları. | 1 | 3 | `tests/toporlogy/test_laminated_shell.py:`<br>`execution/analyse.py:run_analysis` | `test_laminated_shell.py`<br>`test_fe_benchmarks.py` | GA10 | R0031; LE1, LE10, LE11, T4, FV32 (hedefler başka programların sayfalarından) |
| NASA teknik raporları ve erişilebilir veri setleri. | 0 | 0 | — | — | — | — |
| Sandviç panel deneyleri. | 0 | 0 | — | — | — | — |
| Kompozit kupon deneyleri. | 1 | 1 | `optimization/measured_data.py:` | `test_measured_data.py` | — | — |
| Modal testler. | 0 | 0 | — | — | — | — |
| Deneysel FRF ölçümleri. | 0 | 0 | — | — | — | — |
| Titreşim masası testleri. | 0 | 0 | — | — | — | — |
| Yorulma deneyleri. | 0 | 0 | — | — | — | — |
| Açık delik çekme ve basınç deneyleri. | 2 | 2 | `fem/mesh/open_hole.py:` | `test_open_hole.py`<br>`test_ply_damage.py` | — | yalnız çekme |
| Silindir burkulması deneyleri. | 0 | 0 | — | — | — | — |
| Delaminasyon deneyleri. | 0 | 0 | — | — | — | — |
| Hasarlı yapıların dinamik testleri. | 0 | 0 | — | — | — | — |
| Code verification. | 3 | 3 | `fem/mesh/manufactured.py:` | `test_fem_mms.py` | — | — |
| Solution verification. | 3 | 3 | `optimization/stress_singularity.py:assess_peak` | `test_stress_singularity.py` | — | — |
| Experimental validation. | 1 | 1 | `optimization/measured_data.py:` | `test_measured_data.py` | — | üç yayımlanmış deney |
| Manufactured solutions. | 3 | 3 | `fem/mesh/manufactured.py:` | `test_fem_mms.py`<br>`test_fem_mms_extended.py` | — | — |
| Mesh convergence. | 3 | 3 | `post/verify.py:mesh_convergence`<br>`fem/pixel_structure.py:PixelStructure` | `test_t10_convergence.py`<br>`test_pixel_structure.py` | — | doğal frekansta iki yönlü sınır (RB3) |
| Time-step convergence. | 3 | 3 | `tests/toporlogy/test_history_time_convergence.py:` | `test_history_time_convergence.py`<br>`test_newmark.py` | — | — |
| Frequency-grid convergence. | 0 | 0 | — | — | — | — |
| Modal truncation convergence. | 0 | 0 | — | — | — | — |
| Richardson extrapolation. | 0 | 0 | — | — | — | — |
| Grid Convergence Index. | 0 | 0 | — | — | — | — |
| Error estimators. | 2 | 2 | `fem/mesh/adaptivity.py:zz_indicators` | `test_adaptivity.py` | — | 2-B Poisson |
| Sensitivity verification. | 3 | 3 | `optimization/diagnostics.py:gradcheck` | `test_gradients.py` | — | — |
| Taylor remainder tests. | 3 | 3 | `tests/toporlogy/test_taylor_remainder.py:` | `test_taylor_remainder.py` | — | — |
| Fault injection. | 3 | 3 | `tests/toporlogy/test_fault_injection.py:` | `test_fault_injection.py` | — | — |
| Mutation testing. | 1 | 1 | `tests/toporlogy/test_exploration.py:` | `test_exploration.py` | — | yalnız keşif dilimi, bir kez |
| Reproducibility tests. | 3 | 3 | `tests/toporlogy/test_baseline.py:` | `test_baseline.py` | — | — |

## WP16

Bilimsel güvence, YKN, Uncertis.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Material parameter identification. | 2 | 2 | `optimization/material_identification.py:` | `test_material_identification.py` | — | Uncertis'e bağlı değil |
| Modal model updating. | 0 | 0 | — | — | — | — |
| Structural health monitoring. | 0 | 0 | — | — | — | — |
| Experimental data assimilation. | 0 | 0 | — | — | — | — |
| Bayesian parameter estimation. | 0 | 0 | — | — | — | — |
| Fisher information. | 0 | 0 | — | — | — | — |
| Experimental design. | 0 | 0 | — | — | — | — |
| Optimal sensor placement. | 0 | 0 | — | — | — | — |
| Uncertainty propagation. | 2 | 2 | `optimization/uq.py:propagate` | `test_uq.py` | — | — |
| Reliability analysis. | 0 | 0 | — | — | — | — |
| Sensitivity analysis. | 2 | 2 | `optimization/uq.py:sobol_indices` | `test_uq.py` | — | — |
| Model discrepancy. | 0 | 0 | — | — | — | — |
| Goal-oriented inverse problems. | 0 | 0 | — | — | — | — |

## WP17

Demonstrasyonlar.

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Statik yük. | 0 | 0 | — | — | — | — |
| Minimum doğal frekans. | 0 | 0 | — | — | — | — |
| Rezonans ayırma marjı. | 0 | 0 | — | — | — | — |
| Çok eksenli random vibration. | 0 | 0 | — | — | — | — |
| Shock response. | 0 | 0 | — | — | — | — |
| Kompozit dayanımı. | 0 | 0 | — | — | — | — |
| Delaminasyon. | 0 | 0 | — | — | — | — |
| Yorulma. | 0 | 0 | — | — | — | — |
| Geometrik kusurlar. | 0 | 0 | — | — | — | — |
| Üretilebilirlik. | 0 | 0 | — | — | — | — |
| Statik compliance. | 0 | 0 | — | — | — | — |
| Harmonik response. | 0 | 0 | — | — | — | — |
| Dinamik gerilme. | 0 | 0 | — | — | — | — |
| Fatigue lifetime. | 0 | 0 | — | — | — | — |
| Kütle. | 0 | 0 | — | — | — | — |
| Dispersion relation. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | — |
| Bandgap. | 0 | 3 | `optimization/band_gap.py:RelativeBandGap`<br>`fem/pixel_medium.py:PixelMedium` | `test_periodic_waves.py`<br>`test_medium_bands.py` | DY20 | — |
| Sonlu yapı FRF. | 0 | 2 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | boşluğun ortasında ve üç frekansta; bütün eğri değil |
| Transmissibility. | 0 | 3 | `fem/bloch.py:PeriodicCell` | `test_periodic_waves.py` | DY20 | boşluk içinde, sönümsüz |
| Kütle. | 0 | 3 | `optimization/band_gap.py:RelativeBandGap` | `test_periodic_waves.py` | DY20 | — |
| Statik rijitlik. | 0 | 3 | `optimization/band_gap.py:RelativeBandGap` | `test_periodic_waves.py` | DY20 | homojenleştirilmiş |

## EK

Kütle, atalet, momentum ve dönme (programa ek istek).

| Madde | Önce | Şimdi | Kod | Test | Dilim | Not |
|:---|:---:|:---:|:---|:---|:---|:---|
| Kütle merkezi: nokta kütleler, kapalı yüzey, ağ, ızgara, montaj. | 2 | 3 | `core/mass_properties.py:MassDistribution`<br>`core/mass_properties.py:polyhedron_mass`<br>`fem/mesh/kernels.py:cell_moments` | `test_mass_distribution.py` | DY1 | önce yalnız ızgara tasarımı |
| Atalet tensörü, paralel eksen, birleştirme ve çıkarma. | 2 | 3 | `core/mass_properties.py:MassDistribution` | `test_mass_distribution.py` | DY1 | — |
| Asal eksenler, eşit momentler, eksenin belirsizliği ve türevi. | 0 | 3 | `core/mass_properties.py:principal_axes`<br>`core/mass_properties.py:principal_rates` | `test_mass_distribution.py` | DY1 | — |
| Fiziksel gerçekleştirilebilirlik (üçgen eşitsizliği, sözde atalet). | 0 | 3 | `core/mass_properties.py:MassDistribution` | `test_mass_distribution.py` | DY1 | — |
| Statik ve dinamik balans, iki düzlemde düzeltme, yatak kuvvetleri. | 0 | 3 | `core/mass_properties.py:Unbalance` | `test_mass_distribution.py` | DY1 | — |
| Tasarım kısıtı olarak merkez, atalet, spin kararlılığı ve eksen eğikliği; taşınan donanımla. | 2 | 3 | `optimization/mass_responses.py:SpinStability`<br>`optimization/mass_responses.py:AxisTilt` | `test_mass_distribution.py` | DY1 | YAML yalnız ızgarada; kabuk yok |
| Bitmiş parçanın kütle raporu: tasarım, 0/1 geometri, yüzey. | 0 | 2 | `configuration/components/mechanical.py:mass_report` | `test_mass_distribution.py` | DY1 | — |
| Serbest dönmenin kapalı çözümü: açısal hız ve yönelim. | 0 | 3 | `core/rigid_motion.py:FreeRotation` | `test_rigid_motion.py` | DY2 | — |
| Açısal momentumu koruyan dönme integratörleri (2., 4., 6. mertebe). | 0 | 3 | `core/rigid_motion.py:integrate_rotation` | `test_rigid_motion.py` | DY2 | — |
| Spin kararlılığı: üç eksen, iç sönüm, yutasyon frekansı. | 0 | 3 | `core/rigid_motion.py:spin_verdict` | `test_rigid_motion.py` | DY2 | — |
| Kütleçekim gradyanı torku ve yörüngede küçük dönmeler. | 0 | 3 | `core/rigid_motion.py:gravity_gradient_torque`<br>`core/rigid_motion.py:libration_eigenvalues` | `test_rigid_motion.py` | DY2 | dairesel yörünge |
| Şekil değiştiren cismin momentumu, ortalama eksenleri ve dönen çerçevesi. | 0 | 3 | `fem/body_motion.py:BodyMotion` | `test_body_motion.py` | DY3 | — |
| Tutulmayan cisim fiziği: yükü tasarımın ataleti dengeler; türevleriyle. | 0 | 3 | `fem/free_body.py:FreeBodyElasticity` | `test_body_motion.py` | DY3 | YAML physics free_body; düzenli ızgara |
