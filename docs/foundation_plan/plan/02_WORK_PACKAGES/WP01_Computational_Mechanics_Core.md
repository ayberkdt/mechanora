# WP01 — Computational Mechanics Core

**Öncelik:** P0 · **Görev sayısı:** 8

## Amaç ve kapsam
Tek geometri/mesh/DOF/assembly temeli. Baz regular grid, general mesh, Q4/Q9/T3/T6/H8/T4/T10, Taylor–Hood ve recovery korunur. Yeni eleman seçenekleri ölçüme dayanır.

## Matematiksel temel
Weak form: K=∫ Bᵀ C B dΩ, M=∫ρNᵀN dΩ; element mapping x(ξ), det J>0. Patch test: affine u için constant strain. Mixed u-p: saddle-point operatör ve inf-sup/stabilizasyon. h, p ve hp refinement: hata ve QoI birlikte izlenir.

## Mevcut depo ile entegrasyon
core/, boundary/, fem/mesh/, fem/elastic.py, configuration/analysis.py, execution/analyse.py; mevcut layer kuralları.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### C01 — Ortak model, field ve operatör sözleşmesi
**Gate:** G0 · **Karmaşıklık:** L · **Bağımlılık:** V01

- **Teknik yaklaşım:** Mevcut Domain, mesh, load, material ve Study sınıflarını audit et; stable region ID, units, frame, field association, operator metadata, model/state hashes ve read-only assembly sözleşmesi oluştur.
- **Teslimat:** ADR, public protocol, backward-compatible adaptör ve iki örnek model.
- **Doğrulama deneyi:** Aynı küçük bracket regular/general mesh Python ile setup; dönüşüm, duplicate IDs, unsupported field, BC hataları; API snapshot.
- **Kabul ölçütü:** Mevcut public API sonuçları baseline toleransı içinde; incompatible model fail-closed; duplicate hesap kaynakları kaldırılır veya tek adaptör olarak belgelenir.
- **Sınır / ret:** Yeni büyük rewrite, package rename veya bütün API migration bu görev değil.

### C02 — Element assembly, integration ve invariants
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** C01, V02

- **Teknik yaklaşım:** Shape functions, quadrature, Jacobian, grad mapping, sparse scatter ve consistent/lumped mass için tek test protokolü; orientation ve Voigt conventions.
- **Teslimat:** Q4/Q9/T3/T6/H8/T4/T10 için patch/MMS manifest ve assembly raporu.
- **Doğrulama deneyi:** Constant strain, rigid body nullspace, unit cube volume, force/moment balance; distorted mesh ve inverted element; bağımsız scikit-fem/NGSolve.
- **Kabul ölçütü:** Geçerli elemanlarda affine patch normalized error 1e-10 hedef; yanlış Jacobian reddi; stiffness/mass symmetry scaled 1e-12 hedef; referans ile ayrışma kaydedilir.
- **Sınır / ret:** İyi koşullu float64 küçük benchmark için; locking/curved mapping ayrı.

### C03 — Beam, bar ve axisymmetric elemanlar
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** C02

- **Teknik yaklaşım:** Truss/bar, Euler–Bernoulli ve Timoshenko beam (uygun interpolation/reduced integration), local frame, axisymmetric B ve 2πr ağırlığı.
- **Teslimat:** Ortak DOF, nodal loads, section properties; static/mass/stress recovery API.
- **Doğrulama deneyi:** Axial/torsional rod, cantilever, simply supported transverse point load, thick cylinder Lamé; shear-locking slenderness sweep.
- **Kabul ölçütü:** Analitik yük/reaksiyon ve limit doğruluğu mesh-refined 1% hedef; rijit hareket ve section force balance; r=0 düzgün treatment.
- **Sınır / ret:** Warping ve open-section torsion sonraki kapsam.

### C04 — Plaka/kabuk ve solid-shell eleman kalitesi
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** C02, M01

- **Teknik yaklaşım:** Mevcut flat-facet/laminated shell'i audit et; Kirchhoff limit, Mindlin/Reissner, MITC veya doğrulanmış assumed strain; drilling DOF, shear locking, thickness integration, solid-shell enhanced strain.
- **Teslimat:** Bir tutarlı shell family, solid-shell prototipi ve benchmark tablosu, mevcut shell ile interoperability.
- **Doğrulama deneyi:** Scordelis-Lo, pinched cylinder, cantilever plate, thin/thick sweep; ply/solid karşılaştırması, patch ve hourglass modes.
- **Kabul ölçütü:** İncelik oranı 10–1000 sweep'te locking trendi kontrol; seçili converged QoI ≤3% hedef; hourglass/rigid mode tespiti.
- **Sınır / ret:** Curved shell ayrı doğrulama.

### C05 — Graded ve yüksek kaliteli body-fitted mesh
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** C01, C02

- **Teknik yaklaşım:** Mevcut mesh dosya/CSG yollarını koru; Gmsh adapter, local size map, boundary labels, interfaces, curvature, thin features, quadratic surface mapping; sliver quality ve geometry measure.
- **Teslimat:** Adaptif 3D mesh giriş/çıkışı, tag preservation, mesh diagnostics.
- **Doğrulama deneyi:** Cylinder/holed plate/thin rib: volume/area, normals, coherent tags; meter/mm invariance; deliberately bad elements.
- **Kabul ölçütü:** Mesh volume/area hedefi case'e göre preregister; named faces kaybolmaz; ince duvar sessiz silinmez; invalid mesh reddedilir.
- **Sınır / ret:** Tam CAD kernel kurma; Gmsh optional.

### C06 — Goal-oriented h/p adaptivity ve field transfer
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** C02, C05, S01

- **Teknik yaklaşım:** Recovery mevcut; residual/equilibrated estimator, goal_error adjoint, Dörfler marking, h refinement, smoothness-based p pilot; prolongation/restriction ve history projection.
- **Teslimat:** Estimator raporu, adapt loop ve QoI convergence, generation-aware field transfer.
- **Doğrulama deneyi:** Manufactured solution smooth vs corner singular, plate displacement vs averaged stress; uniform vs adaptive budget; mass/energy/hist transfer.
- **Kabul ölçütü:** Hedef QoI için hata azalır ve aynı DOF'ta en az baseline kadar; estimator effectivity raporlanır; garantili bound değilse estimate olarak kalır.
- **Sınır / ret:** hp yalnız desteklenen elementler; singular point stress QoI olarak reddedilir veya average kullanılır.

### C07 — Assembly ve interface sanal iş korunumu
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** C01, C02

- **Teknik yaklaşım:** Nonmatching interpolation/mortar transfer; displacement/velocity map T, conjugate force Tᵀ; translational/rotational frames ve rigid-body consistency.
- **Teslimat:** InterfaceMap operatörü ve bağlantı registry.
- **Doğrulama deneyi:** Uniform traction across mismatch, patch, rigid translate/rotate; work fᵀTu=(Tᵀf)ᵀu; gap bias test.
- **Kabul ölçütü:** İyi koşullu work mismatch 1e-10; kuvvet/moment balance 1e-8; interface refinement convergence.
- **Sınır / ret:** Temas, FSI, acoustic coupling fizik özel residual ve sign ile eklenir.

### C08 — Mesh ve sonuç export determinism
**Gate:** G2 · **Karmaşıklık:** M · **Bağımlılık:** C01, C05

- **Teknik yaklaşım:** VTU/NPZ field association, local/global tensors, integration point vs extrapolation, time histories; metadata export ve source hashes.
- **Teslimat:** Roundtrip ve report visualization contract.
- **Doğrulama deneyi:** Known vector/tensor fields, units, node permutation, restart/resume, missing physical tags.
- **Kabul ölçütü:** Nodal data kayıpsız float64 toleransı; derived stress source/averaging açık; frame dönüşümü doğru.
- **Sınır / ret:** Viewer veya smooth surface CAD kapsam dışı.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
