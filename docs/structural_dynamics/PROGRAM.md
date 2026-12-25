# TOPORLOGY — Advanced Structural Dynamics, Mechanics, Fatigue and Computational Engineering Development Program

## 1. Ana görev

Toporlogy'nin mevcut kaynak kodunu, bilimsel temelini, testlerini, mimarisini ve doğrulama kayıtlarını kapsamlı biçimde incele:

https://github.com/ayberkdt/toporlogy

Toporlogy'yi yalnızca bir topoloji optimizasyonu kütüphanesi olarak değerlendirme. Hedef, ileri yapısal mekanik, yapısal dinamikler, malzeme fiziği, hasar mekaniği ve çok disiplinli optimizasyon için güvenilir bir hesaplamalı mühendislik platformu oluşturmaktır.

Bu geliştirme programında yapısal dinamiklere özel öncelik ver.

Amaç yeni fonksiyonların sayısını artırmak değildir. Matematiksel temeli sağlam, fiziksel anlamı açık, birbirleriyle uyumlu, yüksek performanslı ve bağımsız referanslarla doğrulanmış yöntemler geliştirmektir.

Aşağıdaki geliştirme paketlerini mevcut altyapıya göre araştır, önceliklendir, uygula ve doğrula.

---

# WP01 — Spectral Mechanics and Advanced Modal Analysis

Yapısal dinamiklerin matematiksel temelini kapsamlı biçimde güçlendir.

## 1.1. Genelleştirilmiş özdeğer problemleri

Aşağıdaki problemlerin mevcut implementasyonlarını incele ve eksikleri gider:

- Simetrik genelleştirilmiş özdeğer problemleri.
- Simetrik olmayan özdeğer problemleri.
- Karmaşık özdeğerler.
- Quadratic eigenvalue problems.
- Polynomial eigenvalue problems.
- Sönümlü sistemlerin özdeğer problemleri.
- Singüler kütle ve rijitlik matrisleri.
- Rijit cisim modları.
- Sıfıra yakın frekanslı modlar.
- Tekrarlı özdeğerler.
- Birbirine yakın özdeğer kümeleri.
- Modların ayrışması ve birleşmesi.
- Özdeğerlerin koşulluluğu.
- Spektral pertürbasyon teorisi.
- Özdeğer ve özvektör duyarlılıkları.
- Özalana ait türevler.
- Spektral projektörler.
- Eigenvalue bounds ve hata tahminleri.

Özdeğer problemini çözmekle fiziksel olarak güvenilir bir mod elde etmek arasındaki farkı göz önünde bulundur.

Her mod için mümkün olduğunda aşağıdakileri raporla:

- Özdeğer artığı.
- Normalize edilmiş backward error.
- Rayleigh quotient tutarlılığı.
- Ortogonallik hatası.
- Kütle normalizasyonu.
- Özdeğer koşulluluğu.
- Spektral ayrım.
- Mod kümesi güvenilirliği.
- Fiziksel yorumlama sınırları.

Tekrarlı modlarda ayrı ayrı özvektörlerin değil, özaltuzayın karşılaştırılması gerektiğini dikkate al.

## 1.2. Gelişmiş özdeğer çözücüleri

Mevcut çözücüleri incele ve uygun olanları geliştir:

- Lanczos.
- Arnoldi.
- Shift-and-invert.
- LOBPCG.
- Block Krylov methods.
- Jacobi–Davidson.
- Subspace iteration.
- Rayleigh quotient iteration.
- Spectrum slicing.
- Preconditioned eigensolvers.
- Matrix-free modal analysis.

Büyük yapılar için yalnızca gereken frekans aralığındaki modları hesaplayan yöntemler araştır.

Her çözücü için doğruluk, bellek tüketimi, çalışma süresi, yakınsama davranışı ve problem büyüklüğüne göre uygunluk karşılaştırması yap.

## 1.3. Gelişmiş modal analiz

Aşağıdaki özellikleri ortak bir modal analiz mimarisi içinde ele al:

- Natural frequencies.
- Mode shapes.
- Modal mass.
- Modal stiffness.
- Modal damping.
- Modal participation factors.
- Effective modal mass.
- Cumulative effective mass.
- Modal orthogonality.
- Modal strain energy.
- Modal kinetic energy.
- Modal energy localization.
- Modal stress recovery.
- Modal displacement recovery.
- Prestressed modal analysis.
- Thermally prestressed modal analysis.
- Geometrik olarak doğrusal olmayan denge durumlarının çevresinde modal analiz.
- Serbest-serbest sistemler.
- Elastik mesnetli yapılar.
- Noktasal kütleler ve dönel ataletler.
- Tutarlı ve lumped mass formulasyonlarının karşılaştırılması.

Modal sonuçların işaret ve ölçek belirsizliklerini doğru biçimde yönet.

## 1.4. Mode tracking ve mode identification

Tasarım değişirken aynı fiziksel modların takip edilmesini sağlayacak yöntemleri geliştir:

- Modal Assurance Criterion — MAC.
- Complex MAC.
- Coordinate MAC.
- Modal strain energy-based tracking.
- Subspace MAC.
- Principal angles.
- Mode clustering.
- Mode crossing.
- Mode veering.
- Eigenvalue switching.
- Mode localization.
- Mode correspondence.

Özellikle optimizasyon sırasında mod sıralamasının değişmesi nedeniyle yanlış fiziksel modun optimize edilmesini engelle.

Basit frekans sırasına göre yapılan takip ile gelişmiş mod takibini sistematik benchmarklarda karşılaştır.

---

# WP02 — Resonance, Harmonic Response and Frequency-Domain Dynamics

Toporlogy'yi kapsamlı bir frekans alanı analiz platformuna dönüştür.

## 2.1. Frequency response functions

Aşağıdaki frekans cevabı modellerini geliştir veya mevcut implementasyonlarını genişlet:

- Receptance.
- Mobility.
- Accelerance.
- Mechanical impedance.
- Frequency response functions — FRF.
- Transfer functions.
- Frequency response matrices.
- MIMO frequency response.
- Dynamic stiffness.
- Direct harmonic response.
- Modal harmonic response.
- Base excitation.
- Force excitation.
- Prescribed displacement excitation.
- Distributed excitation.
- Complex-valued displacement, velocity and acceleration fields.

Dinamik rijitlik problemini genel biçimde ele al:

(K + iωC − ω²M)u = F

Rijitlik, kütle ve sönüm matrislerinin frekansa bağlı olabileceği durumları ayrıca araştır.

## 2.2. Rezonans analizi

Rezonansı yalnızca doğal frekanslara yakınlık üzerinden değerlendirme.

Şunları araştır ve uygula:

- Resonance peak detection.
- Antiresonance detection.
- Repeated resonance.
- Closely spaced resonances.
- Resonant amplification factors.
- Dynamic amplification factors.
- Half-power bandwidth.
- Quality factor.
- Frequency separation margins.
- Frequency-dependent transmissibility.
- Rezonans altında gerilme alanları.
- Rezonans altında yerel enerji yoğunluğu.
- Harmonik yük altında kritik noktaların tespiti.
- Frekans aralığı boyunca maksimum tepki.
- Phase response.
- Pole-zero analysis.
- Rezonans kaynaklarının modal ayrıştırılması.

Doğal frekans, sönümlü doğal frekans ve zorlanmış titreşimdeki maksimum tepki frekansı arasındaki farkı koru.

## 2.3. Adaptive frequency sweep

Keskin rezonans tepelerinin kaba frekans örneklemesi nedeniyle kaçırılmasını engelle.

Araştır:

- Adaptive frequency sampling.
- Error-controlled frequency refinement.
- Pole-guided sampling.
- Rational interpolation.
- Krylov-based frequency response approximation.
- Adaptive rational approximation.
- Reduced-order frequency response.
- Gerektiğinde direkt çözümle otomatik doğrulama.

Frekans alanı boyunca en yüksek cevabı bulan algoritma, örnekleme hatasının kabul edilebilir olduğunu gösterebilmeli veya belirsizliği açıkça raporlamalı.

## 2.4. Rezonansa dayanıklı optimizasyon

Aşağıdaki optimizasyon problemlerini destekle:

- Belirli modların doğal frekansını artırma.
- Bir frekans aralığından doğal frekansları uzaklaştırma.
- Frekans ayırma marjını maksimum yapma.
- Maksimum FRF tepkisini minimize etme.
- Frekans bandı boyunca integre dinamik tepkiyi minimize etme.
- Harmonik gerilme tepkisini minimize etme.
- Harmonik ivmeyi minimize etme.
- Rezonans altında enerji yoğunluğunu minimize etme.
- Titreşim iletimini azaltma.
- Belirsiz uyarım frekanslarına karşı robust design.
- Çok sayıda uyarım içeren min-max dynamic design.

Yalnızca frekans maksimizasyonunun neden her durumda iyi bir dinamik tasarım elde etmeye yetmediğini benchmarklarla göster.

---

# WP03 — Damping and Dissipative Structural Mechanics

Gerçek yapıların titreşim davranışında sönüm kritik önemdedir.

Mevcut malzeme modelleri ve dinamik çözücüler arasında ortak, fiziksel olarak tutarlı bir sönüm altyapısı oluştur.

Araştır:

- Rayleigh damping.
- Caughey damping.
- Modal damping.
- Non-proportional damping.
- Hysteretic damping.
- Structural loss factor.
- Complex stiffness.
- Viscoelastic damping.
- Generalized Maxwell models.
- Kelvin–Voigt models.
- Standard Linear Solid.
- Fractional viscoelastic damping.
- Frequency-dependent damping.
- Temperature-dependent damping.
- Amplitude-dependent damping.

Özellikle mevcut viskoelastik ve termomekanik malzeme altyapısını dinamik çözücülerle ilişkilendir.

Şunlara dikkat et:

- Nedensellik.
- Pasiflik.
- Enerji disipasyonu.
- Fiziksel olmayan negatif sönüm.
- Sönüm matrisi koşulluluğu.
- Sönüm parametrelerinin deneysel tanımlanabilirliği.
- Farklı sönüm modellerinin geçerlilik aralıkları.

Fiziksel temeli uygunsa viskoelastik malzemelerin karmaşık modülünü zaman alanındaki gevşeme modellerinden türet.

Frekansa ve sıcaklığa bağlı performans gösteren titreşim sönümleyici yapıların optimizasyonunu araştır.

---

# WP04 — Transient and Nonlinear Structural Dynamics

Zaman alanındaki yapısal dinamikleri ciddi biçimde geliştir.

## 4.1. Zaman integrasyonu

Mevcut integratörleri incele ve uygun yöntemleri araştır:

- Newmark-beta.
- HHT-alpha.
- Generalized-alpha.
- Central difference.
- Explicit dynamics.
- Implicit dynamics.
- Energy-momentum methods.
- Adaptive time integration.
- Lie-group integration, uygun dönel sistemlerde.

Her yöntemi şu kriterlerle değerlendir:

- Kararlılık.
- Sayısal sönüm.
- Faz hatası.
- Enerji korunumu.
- Momentum korunumu.
- Yüksek frekans davranışı.
- Rijit sistemlerde performans.
- Nonlineer problemlerde yakınsama.
- Zaman adımı hassasiyeti.

## 4.2. Doğrusal olmayan titreşimler

Araştırılması gereken başlıca konular:

- Geometric nonlinearity.
- Material nonlinearity.
- Nonlinear normal modes.
- Amplitude-dependent frequencies.
- Duffing-type responses.
- Hardening and softening behavior.
- Harmonic balance.
- Multi-harmonic balance.
- Shooting methods.
- Periodic orbit continuation.
- Floquet stability analysis.
- Parametric resonance.
- Internal resonance.
- Subharmonic and superharmonic resonance.
- Jump phenomena.
- Snap-through dynamics.
- Dynamic buckling.
- Transient nonlinear structural instability.
- Contact-induced vibration, mevcut temas altyapısı yeterli olduğunda.

Önce düşük serbestlik dereceli analitik modellerle doğrula. Ardından kiriş, plaka, kabuk ve kompozit FEM modellerine geç.

Özellikle lineer ve nonlineer modellerin rezonans tahminleri arasındaki farkları nicel olarak incele.

## 4.3. Nonlineer dinamik optimizasyon

Aşağıdaki amaç ve kısıtları araştır:

- Maksimum transient displacement.
- Maksimum transient acceleration.
- Maksimum dinamik gerilme.
- Kalıcı deformasyon.
- Dinamik burkulma sınırı.
- Plastik enerji disipasyonu.
- Dinamik yük altında hasar.
- Belirli bir yük geçmişinin tamamı boyunca dayanım.
- Şok sonrası yapısal performans.

Mevcut history-adjoint altyapısının dinamik sistemlere genişletilebilirliğini incele.

Özellikle yük geçmişindeki süreksizliklerde, mod geçişlerinde ve hasar olaylarında türevlerin ne zaman tanımlı olduğunu açıkça belirt.

---

# WP05 — Random Vibration, Shock and Aerospace Environmental Loads

Havacılık ve uzay yapıları için uçuş ve fırlatma ortamlarını kapsayan güvenilir bir dinamik yük altyapısı geliştir.

Araştır:

- Power spectral density — PSD.
- Cross spectral density — CSD.
- Çok eksenli rastgele titreşim.
- Korelasyonlu uyarımlar.
- Çoklu mesnet uyarımı.
- Stationary random processes.
- Nonstationary random processes.
- Gaussian ve non-Gaussian yükler.
- RMS displacement.
- RMS velocity.
- RMS acceleration.
- RMS stress.
- Spectral moments.
- Autocorrelation functions.
- Coherence.
- Peak response estimation.
- Shock response spectrum — SRS.
- Pseudo-velocity shock spectrum.
- Modal transient response.
- Random vibration fatigue.
- Modal combination methods.
- SRSS ve CQC.
- Missing-mass correction.
- Residual flexibility correction.
- Modal truncation error estimation.

Çok eksenli yükleri bağımsız eksenler olarak varsaymak zorunda kalmayan bir model oluştur.

PSD matrislerinin fiziksel geçerliliğini kontrol et. Pozitif yarı tanımlılık ve çapraz spektrumların tutarlılığı sessizce ihlal edilmemeli.

Monte Carlo zaman alanı analizleri ile frekans alanı sonuçlarını karşılaştır.

NASA, ECSS ve diğer erişilebilir resmî teknik dokümanlardan ilgili değerlendirme yöntemlerini araştır. Her standardın sürümünü, kapsamını ve kullanım sınırlarını kaydet.

Herhangi bir sertifikasyon veya uçuşa uygunluk iddiasında bulunma.

---

# WP06 — Rotordynamics, Aeroelasticity and Coupled Dynamics

Yapısal dinamiklerin daha ileri uygulamalarına geçiş için fizibilite araştırması yap.

## 6.1. Rotordynamics

- Gyroscopic matrices.
- Coriolis effects.
- Centrifugal stiffening.
- Rotating beam dynamics.
- Rotor unbalance response.
- Critical speeds.
- Forward and backward whirl.
- Campbell diagrams.
- Anisotropic bearings.
- Rotor stability.
- Speed-dependent modal analysis.

## 6.2. Aeroelasticity

- Reduced-order aerodynamic loading.
- Static divergence.
- Flutter.
- Vibration–aerodynamic coupling.
- Unsteady aerodynamic models.
- Added mass.
- Fluid-induced vibration.
- Lock-in behavior.
- Aeroelastic stability boundaries.

## 6.3. Multiphysics dynamics

- Thermoelastic damping.
- Thermally induced modal changes.
- Fluid–structure interaction.
- Piezoelectric structural dynamics.
- Aktif ve pasif titreşim kontrolü.
- Taşıyıcı yapıyla titreşim izolatörünün eş zamanlı tasarımı.

Bu pakette fiziksel bağlaşımın doğruluğu gösterilemeden üretim seviyesinde yeni yetenek iddia etme.

Önce güvenilir düşük mertebeli modeller geliştir ve ardından uygun FEM bağlaşımına geç.

---

# WP07 — Fatigue Mechanics and Lifetime Prediction

Toporlogy'nin mevcut malzeme modellerine kapsamlı bir yorulma mekaniği altyapısı ekle.

## 7.1. Klasik yorulma

- Stress-life methods.
- Strain-life methods.
- S–N curves.
- ε–N curves.
- Basquin.
- Coffin–Manson.
- Morrow.
- Smith–Watson–Topper.
- Goodman.
- Gerber.
- Haigh diagrams.
- Mean stress corrections.
- High-cycle fatigue.
- Low-cycle fatigue.
- Variable-amplitude fatigue.
- Rainflow counting.
- Palmgren–Miner damage accumulation.

## 7.2. Çok eksenli yorulma

Araştır:

- Critical plane methods.
- Findley criterion.
- Brown–Miller.
- Fatemi–Socie.
- Dang Van.
- Crossland.
- Sines.
- Non-proportional loading.
- Phase differences between stress components.
- Multiaxial strain histories.
- Cyclic plasticity coupling.

Mevcut J2, Chaboche ve diğer çevrimsel plastisite modelleriyle tutarlı bağlantılar kur.

## 7.3. Spektral yorulma

WP05 ile doğrudan bağlantılı olarak:

- Spectral fatigue.
- Narrow-band approximation.
- Dirlik method.
- Tovo–Benasciutti.
- Wide-band fatigue.
- Multiaxial spectral fatigue.
- FFT-based fatigue analysis.
- PSD-to-damage methods.

Frekans alanındaki tahminleri yağmur akışı sayımı yapılan zaman alanı realizasyonlarıyla karşılaştır.

## 7.4. Kompozit yorulması

- Ply-level fatigue.
- Progressive stiffness degradation.
- Residual strength.
- Matrix cracking.
- Fiber fatigue.
- Delamination fatigue.
- Çok eksenli kompozit yorulması.
- Sıcaklık ve çevresel etkiler.
- Yük oranına bağlı davranış.

## 7.5. Yorulmaya dayanıklı optimizasyon

Tasarımın yalnızca maksimum statik gerilmesini değil, tahmini kullanım ömrünü de optimize edebilen yöntemler geliştir.

Örneğin:

- Minimize mass subject to fatigue lifetime.
- Maximize predicted lifetime.
- Minimize accumulated fatigue damage.
- Robust fatigue design.
- Fatigue reliability constraints.

Tasarım değişirken yorulma hasarının türevlenebilirliğini ve kullanılan hasar modelinin belirsizliğini incele.

---

# WP08 — Fracture Mechanics and Fatigue Crack Growth

Mevcut fracture, cohesive zone, phase-field ve crack closure altyapısını ayrıntılı biçimde incele.

Aşağıdaki yöntemleri araştır:

- Linear elastic fracture mechanics.
- Stress intensity factors.
- Mode I, Mode II, Mode III.
- Mixed-mode fracture.
- J-integral.
- Interaction integral.
- VCCT.
- R-curves.
- Crack initiation.
- Crack propagation.
- Crack closure.
- Paris law.
- Walker law.
- Forman law.
- NASGRO-type crack growth models.
- Fatigue thresholds.
- Near-instability crack growth.
- Variable-amplitude crack growth.
- Load sequence effects.
- Crack retardation.
- Cohesive fatigue.
- Phase-field fatigue.
- Delamination propagation.

Analizlerin farklı ağ boyutları, zaman adımları, çatlak yolu ve malzeme parametreleri altındaki hassasiyetini ölç.

Sadece bir hasar kriterinin tetiklenmesini modellemekle gerçek çatlak ilerlemesini modellemek arasındaki farkı koru.

Uygun yöntemler için çatlak büyüme ömrü ve hasar toleransı optimizasyonu geliştir.

---

# WP09 — Imperfection-Sensitive Structural Design

Mevcut imperfect panel, nonlineer kabuk ve silindir burkulması altyapısını ileri taşı.

Araştır:

- Nonlinear buckling.
- Post-buckling response.
- Limit point detection.
- Bifurcation tracking.
- Branch switching.
- Arc-length continuation.
- Snap-through.
- Snap-back.
- Koiter perturbation theory.
- Imperfection sensitivity.
- Worst-case imperfections.
- Multiple-mode imperfections.
- Random imperfection fields.
- Measured imperfection fields.
- Manufacturing-induced residual stresses.
- Collapse load sensitivity.

Temel araştırma sorusu:

**Bir yapıyı ideal geometrinin doğrusal burkulma özdeğerine göre optimize etmek yerine, gerçek geometrik kusurlar altında sahip olduğu göçme kapasitesine göre optimize edebilir miyiz?**

Göçme yükünü doğrudan amaç veya kısıt olarak kullanabilen matematiksel yöntemler araştır.

Sadece kusurlu geometriyi optimizasyon bittikten sonra kontrol eden yaklaşımlarla yetinme.

Optimizasyon döngüsünde imperfection sensitivity ve collapse analysis kullanmayı hedefle.

Ancak hesaplanan yerel limit noktalarını otomatik olarak global göçme yükü kabul etme.

---

# WP10 — High-Fidelity Composite and Sandwich Mechanics

Mevcut kompozit sistemin fiziksel kapsamını geliştir.

Araştır:

- Layerwise theories.
- Higher-order shear deformation theories.
- Continuum shell elements.
- Solid-shell elements.
- Interlaminar stress recovery.
- Ply-level progressive damage.
- Hashin.
- Puck.
- LaRC04 ve uygun ileri kırılma kriterleri.
- Fiber kinking.
- Matrix cracking.
- Delamination initiation and growth.
- Compression-after-impact.
- Open-hole compression.
- Bearing failure.
- Face–core debonding.
- Core crushing.
- Honeycomb anisotropy.
- Insert modeling.
- Sandwich joint failures.
- Ply drops.
- Manufacturing residual stress.
- Cure-induced distortion.

Aşağıdakileri özellikle incele:

- Dinamik yük altında kompozit hasarı.
- Kompozit yorulması.
- Hasarlı laminatın modal analizi.
- Hasarın doğal frekanslara etkisi.
- Delaminasyonun mod şekillerine etkisi.
- Vibration-based damage detection.
- Modal parametrelerden hasar yeri ve boyutunun belirlenmesi.

Son madde için Uncertis'in inverse problems, sensitivity analysis, identifiability, uncertainty quantification ve Bayesian inference altyapısıyla entegrasyon araştır.

Toporlogy'nin analiz ürettiği, Uncertis'in ise bu analizlerden malzeme ve hasar parametrelerini belirlediği bir sistem tasarla.

---

# WP11 — Dynamic Metamaterials, Phononics and Lattice Design

Mevcut homogenization, inverse homogenization ve lattice altyapısından yararlanarak dinamik metamaterial tasarımını araştır.

## 11.1. Matematiksel temel

- Bloch–Floquet periodicity.
- Wave propagation.
- Dispersion relations.
- Phononic crystals.
- Brillouin zones.
- Frequency band structures.
- Group velocity.
- Phase velocity.
- Elastic wave attenuation.
- Local resonance.
- Bragg scattering.
- Stop bands.
- Dynamic homogenization.
- Frequency-dependent effective mass.
- Frequency-dependent effective stiffness.

## 11.2. Tasarım

- Bandgap maximization.
- Target-frequency vibration isolation.
- Broadband vibration attenuation.
- Locally resonant lattices.
- Graded phononic structures.
- Anisotropic wave control.
- Waveguides.
- Multi-material dynamic metamaterials.

Sadece statik rijitliği yüksek bir mikro yapı değil, seçilen frekans aralıklarında mekanik dalga iletimini kontrol edebilen mikro yapılar tasarla.

Periyodik sonsuz yapıdaki bandgap ile sonlu bir yapının gerçek titreşim iletimi arasındaki farkı ayrı analiz et.

Dinamik homogenizasyonun geçerlilik sınırlarını açıkça belirt.

---

# WP12 — Advanced Dynamic Topology Optimization

Mevcut optimizasyon mimarisini WP01–WP11 ile birleştir.

Aşağıdaki fiziksel amaçları ve kısıtları ortak tasarım probleminde kullanabilmeyi hedefle:

- Kütle.
- Statik rijitlik.
- Gerilme.
- Doğal frekans.
- Frekans bandı.
- Modal participation.
- Rezonans tepkisi.
- Transient displacement.
- Transient stress.
- Random vibration response.
- Shock response.
- Fatigue damage.
- Crack growth.
- Collapse load.
- Thermal performance.
- Hasar toleransı.

Özellikle şu yöntemleri araştır:

- Eigenvalue aggregation.
- Cluster-invariant eigenvalue sensitivities.
- Adjoint frequency-domain sensitivities.
- Transient adjoints.
- Complex-valued differentiation.
- Topology derivatives.
- Shape derivatives.
- Multi-objective optimization.
- Robust optimization.
- Reliability-based design optimization.
- Chance constraints.
- Worst-case design.
- Risk-aware optimization.
- Pareto frontier exploration.

Önceden belirlenmiş frekanslar arasındaki statik ve dinamik performans trade-off'larını hesapla.

Yalnızca bir ağırlıklı toplamla sınırlı kalma. Gerçek çok amaçlı problemlerde farklı Pareto-optimal çözümleri incele.

---

# WP13 — Manufacturable Topology Optimization on General Meshes

Genel ve distorsiyonlu ağlar üzerinde çalışan araştırma kodunu üretilebilir yapı tasarımına yaklaştır.

Araştır ve uygula:

- Density projection.
- Heaviside continuation.
- Robust eroded/intermediate/dilated formulations.
- PDE filters.
- Mesh-independent length-scale control.
- Minimum feature size.
- Maximum feature size.
- Connectivity.
- Overhang constraints.
- Machining constraints.
- Casting constraints.
- Manufacturing tolerances.
- Stress singularity treatment.
- Adaptive remeshing.
- Level-set methods.
- Body-fitted reanalysis.
- Shape optimization after topology optimization.

Yoğunluk uzayındaki bir tasarımın düzgünleştirilip gerçek geometriye dönüştürülmesi sonrasında tüm kritik kısıtların yeniden hesaplanmasını sağla.

Öncelikle statik, dinamik, burkulma ve yorulma sonuçlarının üretilebilir geometriye aktarılması sırasında ne kadar değiştiğini nicel olarak raporla.

Gri hücrelerin yapay dinamik modlar ve düşük frekanslar üretmesi sorununa özel önem ver.

---

# WP14 — Computational Performance and Million-DOF Solvers

Toporlogy'nin büyük ölçekli analiz yeteneğini ciddi biçimde artır.

Araştır:

- Matrix-free FEM.
- Sparse assembly optimization.
- Element batching.
- Vectorized constitutive updates.
- Algebraic multigrid.
- Geometric multigrid.
- Domain decomposition.
- Additive Schwarz.
- Block preconditioners.
- Schur complement methods.
- Distributed sparse solvers.
- GPU acceleration.
- Mixed-precision methods.
- Iterative refinement.
- Deflation.
- Krylov subspace recycling.
- Corotational kernels.
- Sparse eigensolvers.
- Reduced-order modeling.
- Component mode synthesis.
- Craig–Bampton reduction.
- Guyan reduction.
- POD.
- Hyper-reduction.
- Adaptive model order selection.

Büyük ölçekli problemlerde şu hedefleri ayrı ayrı araştır:

- 100.000 DOF.
- 250.000 DOF.
- 500.000 DOF.
- 1.000.000 DOF.
- Donanım uygunsa daha büyük problemler.

Salt serbestlik derecesi sayısıyla performans iddiası yapma.

Her benchmark için kaydet:

- Eleman türü ve ağ büyüklüğü.
- Fizik modeli.
- Matrisin sparsity özellikleri.
- Çözücü türü.
- Tolerans.
- Artık.
- İterasyon sayısı.
- Donanım.
- İş parçacığı sayısı.
- Peak RAM ve VRAM.
- Assembly time.
- Factorization time.
- Solve time.
- Gradient time.
- Total optimization time.

Lineer, nonlineer, modal, harmonik ve transient problemler için ayrı benchmarklar oluştur.

---

# WP15 — Independent Verification and Experimental Validation

Bu programın en önemli bileşenlerinden biri doğrulama ve validasyondur.

Mevcut Toporlogy doğrulama sistemini koru ve genişlet.

## 15.1. Analitik doğrulama

Aşağıdaki sistemlerden başlayarak güvenilir benchmarklar oluştur:

- Single-degree-of-freedom oscillator.
- Multi-degree-of-freedom systems.
- Damped oscillators.
- Euler–Bernoulli beams.
- Timoshenko beams.
- Kirchhoff plates.
- Mindlin plates.
- Laminated plates.
- Cylindrical shells.
- Rotating beams.
- Coupled oscillators.
- Duffing oscillator.
- Parametrically excited oscillators.
- Fracture mechanics solutions.
- Klasik yorulma ve çatlak büyümesi çözümleri.

## 15.2. Bağımsız yazılımlarla karşılaştırma

Erişilebilirlik ve lisans koşullarına bağlı olarak araştır:

- Abaqus.
- CalculiX.
- Code_Aster.
- OpenSees.
- NEML.
- scikit-fem.
- pyfe3d.
- SLEPc.
- PETSc.
- FEniCSx.
- MOOSE.
- Diğer uygun bilimsel açık kaynak yazılımlar.

Aynı fiziksel problemi bağımsız yazılımlarda yeniden kur.

Özellikle doğrulanması gerekenler:

- Özfrekanslar ve mod şekilleri.
- Sönümlü sistemler.
- FRF eğrileri.
- Modal katılım faktörleri.
- Transient response.
- Kompozit hasarı.
- Nonlineer burkulma.
- Göçme yükleri.
- Çatlak büyümesi.
- Yorulma ömrü.
- Random vibration.

Aynı hatalı varsayımları paylaşan iki implementasyonun uyuşmasını fiziksel validasyon olarak sunma.

Haricî yazılıma erişim yoksa sonucu uydurma. NOT VERIFIED olarak kaydet.

## 15.3. Deneysel validasyon

Güvenilir deneysel veri kaynakları araştır:

- NAFEMS benchmarkları.
- NASA teknik raporları ve erişilebilir veri setleri.
- Sandviç panel deneyleri.
- Kompozit kupon deneyleri.
- Modal testler.
- Deneysel FRF ölçümleri.
- Titreşim masası testleri.
- Yorulma deneyleri.
- Açık delik çekme ve basınç deneyleri.
- Silindir burkulması deneyleri.
- Delaminasyon deneyleri.
- Hasarlı yapıların dinamik testleri.

Kalibrasyon deneyleri ile kör validasyon deneylerini ayır.

Deneysel belirsizlik, numune farklılığı, imalat kusurları ve sınır şartları hakkındaki bilgileri kaydet.

## 15.4. Sayısal güvenilirlik

Mevcut Toporlogy yaklaşımını genişlet:

- Code verification.
- Solution verification.
- Experimental validation.
- Manufactured solutions.
- Mesh convergence.
- Time-step convergence.
- Frequency-grid convergence.
- Modal truncation convergence.
- Richardson extrapolation.
- Grid Convergence Index.
- Error estimators.
- Sensitivity verification.
- Taylor remainder tests.
- Fault injection.
- Mutation testing.
- Reproducibility tests.

Her yöntemin önceden belirlenmiş kabul kriterleri olsun.

Kriter karşılanmazsa sonuç başarısız olarak kaydedilsin. Başarılı görünmesi için toleransları sonradan gevşetme.

Testin matematiksel olarak yanlış tanımlandığı belirlenirse eski sonucu koru, değişikliği gerekçelendir ve düzeltilmiş testi ayrı biçimde kaydet.

---

# WP16 — Scientific Assurance, YKN and Uncertis Integration

Mevcut evidence ve claim sistemini gelişen fizik modellerine genişlet.

Her önemli bilimsel iddia şu bilgileri içermeli:

1. Fiziksel problem.
2. Kullanılan denklem.
3. Matematiksel varsayımlar.
4. Referans kaynak.
5. Kaynağın hangi bölümünün gerçekten incelendiği.
6. İmplementasyonun konumu.
7. Doğrulama testi.
8. Testin önceden belirlenmiş kabul ölçütü.
9. Ölçülen sonuç.
10. Geçerlilik aralığı.
11. Bilinen başarısızlıklar.
12. Belirsizlikler.
13. Henüz gösterilmemiş iddialar.
14. İddianın bağlı olduğu kod ve test sürümü.

YKN'nin mevcut bilgi grafiği ve bilimsel hafıza altyapısından yararlan.

Uncertis entegrasyonunu şu alanlarda araştır:

- Material parameter identification.
- Modal model updating.
- Structural health monitoring.
- Experimental data assimilation.
- Bayesian parameter estimation.
- Fisher information.
- Experimental design.
- Optimal sensor placement.
- Uncertainty propagation.
- Reliability analysis.
- Sensitivity analysis.
- Model discrepancy.
- Goal-oriented inverse problems.

Toporlogy ve Uncertis arasında gereksiz kod tekrarını engelle.

Matematiksel sorumlulukları açık biçimde ayır.

---

# WP17 — Uçtan Uca Mühendislik Demonstrasyonları

Yeni yöntemlerin gerçekten birlikte çalıştığını göstermek için kapsamlı demonstrasyonlar oluştur.

## Demonstrasyon A — Fırlatma yükleri altında uydu yapısı

Bir uydu taşıyıcı panelinin aşağıdaki gereksinimler altında kütle optimizasyonunu gerçekleştir:

- Statik yük.
- Minimum doğal frekans.
- Rezonans ayırma marjı.
- Çok eksenli random vibration.
- Shock response.
- Kompozit dayanımı.
- Delaminasyon.
- Yorulma.
- Geometrik kusurlar.
- Üretilebilirlik.

Sadece statik optimizasyon ile tüm dinamik gereksinimleri içeren optimizasyonu karşılaştır.

## Demonstrasyon B — Titreşime dayanıklı kompozit braket

Bir braketin tasarımını:

- Statik compliance.
- Harmonik response.
- Dinamik gerilme.
- Fatigue lifetime.
- Kütle.

açısından optimize et.

Yapı üzerindeki frekans değişiminin ve sönümün sonuçları nasıl değiştirdiğini göster.

## Demonstrasyon C — Kusurlara dayanıklı ince cidarlı yapı

İdeal geometri üzerinden optimize edilmiş kabukla, kusurlu geometri altında göçme kapasitesine göre optimize edilmiş kabuğu karşılaştır.

Kütle, doğrusal burkulma yükü, nonlineer göçme yükü ve kusur hassasiyeti arasındaki trade-off'u göster.

## Demonstrasyon D — Dinamik metamaterial

Belirli bir frekans bandında titreşimi engelleyen periyodik bir unit cell tasarla.

Sonuçları:

- Dispersion relation.
- Bandgap.
- Sonlu yapı FRF.
- Transmissibility.
- Kütle.
- Statik rijitlik.

üzerinden karşılaştır.

## Demonstrasyon E — Yapısal hasar tespiti

Bir yapıda kontrollü hasar oluştur.

Toporlogy ile modal davranışını hesapla.

Uncertis ile değişen frekanslar, mod şekilleri ve ölçülebilir diğer dinamik parametrelerden hasarın yerini ve büyüklüğünü tahmin et.

Hasarın tanımlanabilirliğini ve sensör yerleşiminin etkisini incele.

---

# 18. Uygulama sırası

Bütün yöntemleri aynı anda yüzeysel olarak uygulama.

Önce repository audit tamamla. Ardından bağımlılık grafiği, bilimsel risk tablosu ve aşamalı geliştirme planı oluştur.

Önerilen sıra:

### Sprint A — Mathematical and Spectral Foundations

- WP01.
- Özdeğer çözücüleri.
- Modal güvenilirlik.
- Mode tracking.
- Kütle ve rijitlik matrislerinin doğrulanması.

### Sprint B — Linear Structural Dynamics

- WP02.
- WP03.
- FRF.
- Rezonans.
- Sönüm.
- Adaptive frequency sweep.

### Sprint C — Aerospace Dynamics

- WP04'ün lineer transient bölümü.
- WP05.
- Çok eksenli random vibration.
- SRS.
- Modal truncation correction.

### Sprint D — Dynamic Structural Optimization

- WP12'nin lineer dinamik bölümü.
- Dinamik duyarlılıklar.
- Rezonansa dayanıklı topoloji optimizasyonu.
- Çok amaçlı tasarım.

### Sprint E — Fatigue and Fracture

- WP07.
- WP08.
- Yorulma ömrüne göre optimizasyon.

### Sprint F — Nonlinear Dynamics and Collapse

- WP04'ün nonlineer bölümü.
- WP09.
- Dynamic buckling.
- Nonlineer rezonans.
- Kusurlara dayanıklı tasarım.

### Sprint G — Composite Dynamics and Metamaterials

- WP10.
- WP11.
- Kompozit hasarı ve modal değişim.
- Phononic structures.
- Bandgap optimization.

### Sprint H — Scalability and Integration

- WP13.
- WP14.
- WP16.
- Uçtan uca demonstrasyonlar.

WP15 bütün sprintlere paralel olarak uygulanmalıdır.

Sprint sırasını mevcut kodun olgunluğu ve teknik bağımlılıkları gerektiriyorsa değiştir. Değişikliği gerekçelendir.

---

# 19. Kesin geliştirme kuralları

- Mevcut Toporlogy özelliklerini yeniden yazmadan önce gerçekten gerekli olup olmadığını göster.
- Mevcut çalışan kodu ve API'leri gereksiz yere bozma.
- Bilimsel olarak yanlış kodu sırf geçmiş sonuçları korumak için sürdürme; davranış değişikliğini açıkça kaydet.
- Yeni yöntemleri bağımsız matematiksel referanslarla doğrula.
- Makalede bulunmayan formülleri makaleye atfetme.
- Okunmamış kaynakları okunmuş gibi gösterme.
- Test geçmeyen özellikleri başarılı kabul etme.
- Geçerlilik aralığının dışındaki sonuçları güvenilir olarak raporlama.
- Prototip, deneysel implementasyon ve üretim kodu arasındaki farkı koru.
- Karmaşık fiziksel problemler için otomatik türevin doğru sonuç vermesini varsayma.
- Sonlu fark, analitik türev, adjoint ve bağımsız yöntemlerle gerektiğinde çapraz doğrulama yap.
- Hassasiyet, koşulluluk, örnekleme hatası ve model belirsizliğini birbirinden ayır.
- Gereksiz bağımlılık, soyutlama ve mimari büyümeden kaçın.
- Benchmarklarda hızlanmayı aynı doğruluk seviyesinde ölç.
- Yapısal güvenlik ve sertifikasyon konusunda doğrulanmamış iddialar oluşturma.
- Her sprint sonunda regresyon testlerini çalıştır.
- Çalıştırılamayan testleri açıkça raporla.

---

# 20. Beklenen çıktılar

İlk aşamada aşağıdaki dokümanları oluştur:

- `REPOSITORY_AUDIT.md`
- `STRUCTURAL_DYNAMICS_STATE_OF_THE_ART.md`
- `MATHEMATICAL_FOUNDATIONS.md`
- `CURRENT_CAPABILITY_MATRIX.md`
- `SCIENTIFIC_GAP_ANALYSIS.md`
- `DEVELOPMENT_ROADMAP.md`
- `DEPENDENCY_GRAPH.md`
- `BENCHMARK_CATALOG.md`
- `EXPERIMENTAL_DATA_CATALOG.md`
- `SCIENTIFIC_RISK_REGISTER.md`
- `SOLVER_PERFORMANCE_PLAN.md`
- `VALIDATION_PROTOCOL.md`

Ardından araştırma ve implementasyonu entegre bir süreç olarak yürüt.

Her sprint sonunda şu soruları yanıtlayan rapor hazırla:

1. Hangi yeni fiziksel problemler çözülebiliyor?
2. Hangi mevcut yöntemlerin doğruluğu veya güvenilirliği artırıldı?
3. Matematiksel katkı nedir?
4. Hangi yeni yöntemler üretim koduna girdi?
5. Bağımsız referanslarla hata ne kadar?
6. Hangi testler başarısız oldu?
7. Hangi sonuçlar deneylerle doğrulandı?
8. Performans ne kadar değişti?
9. Mevcut kodda hangi hatalar bulundu?
10. Hangi yöntemler akademik araştırma veya makale potansiyeline sahip?
11. Hangi sonuçlar henüz gösterilmedi?
12. Bir sonraki en kritik geliştirme nedir?

---

# Nihai hedef

Bu programın sonunda Toporlogy yalnızca minimum kütle veya maksimum rijitlik için geometri üreten bir sistem olmamalıdır.

Bir yapının:

- Neden titreştiğini,
- Hangi modların kritik olduğunu,
- Hangi koşullarda rezonansa girdiğini,
- Yük geçmişinin malzemeyi nasıl değiştirdiğini,
- Hasarın dinamik davranışı nasıl etkilediğini,
- Ne zaman yorulma hasarı biriktireceğini,
- Hangi başlangıç kusurlarına hassas olduğunu,
- Hangi koşullarda taşıma kapasitesini kaybedeceğini

fiziksel modeller ve bilimsel olarak doğrulanmış hesaplamalarla inceleyebilen ve bütün bu gereksinimler doğrultusunda yeni tasarımlar üretebilen bir araştırma platformu haline gelmelidir.

Geliştirmelerin kapsamından ziyade bilimsel güvenilirliğini, mühendislik değerini ve birbirleriyle entegrasyonunu önceliklendir.