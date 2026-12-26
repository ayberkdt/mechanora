# WP06 — Composite & Sandwich Structures

**Öncelik:** P1 · **Görev sayısı:** 6

## Amaç ve kapsam
Baz CLT, laminated shells, open-hole damage ve sandwich fonksiyonlarını mekanik, dinamik, yorulma ve termal iş akışlarıyla birleştir.

## Matematiksel temel
ABD via through-thickness integration of transformed ply Qbar; N,M=[A B; B D][eps0;κ] minus thermal resultants. Failure criterion by material axis. Cohesive Gc and mixed-mode interaction calibrated; sandwich face/core shear and wrinkling model scope.

## Mevcut depo ile entegrasyon
fem/laminated_shell.py, current composites/material catalog, mesh/shell, fatigue, damage, dynamics, optimization angle/phase.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### L01 — Lamina/laminate tensor ve ABD
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** M01, M06, C04

- **Teknik yaklaşım:** Through-thickness integration, orientation transform, engineering shear, thermal/hygroscopic strains, unsymmetric coupling, per-ply recovery; preserve existing CLT verification.
- **Teslimat:** Single laminate card and ABD/strain/stress report.
- **Doğrulama deneyi:** Isotropic layer, symmetric/balanced laminates, 0/90 and ±θ, unsymmetric curvature, hand integration.
- **Kabul ölçütü:** ABD symmetry and reference 1e-10 scaled; ply orientation and top/bottom sign; thermal free expansion benchmark.
- **Sınır / ret:** CLT thin-plate assumptions declared.

### L02 — Shear-deformable, thick laminate ve solid-shell
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** L01, C04

- **Teknik yaklaşım:** FSDT/HSDT or layerwise model chosen after thickness sweep; transverse shear correction, integration, interlaminar traction; compare layer-resolved solids.
- **Teslimat:** Shell/solid interoperability, transverse shear and interface outputs.
- **Doğrulama deneyi:** Simply supported laminates, thick beam/sandwich; mesh/thickness and shear-locking comparisons.
- **Kabul ölçütü:** Converged target displacement/frequency ≤3%, interlaminar stress convergence measured; no extrapolation at free edge singularity.
- **Sınır / ret:** FSDT stress recovery not exact through thickness; edge singularity separate.

### L03 — Ply failure, progressive damage, delamination
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** L01, F05, F07

- **Teknik yaklaşım:** Hashin/Puck/LaRC families only source-verified stress state; fracture-energy regularization, damage degradation, cohesive interface, compression/tension/matrix/fiber separation.
- **Teslimat:** Progressive laminate model and open-hole/DCB/ENF reports.
- **Doğrulama deneyi:** Existing Wisnom/Camanho benchmarks unchanged; blind layups/geometry where data; independent solver with matched parameters.
- **Kabul ölçütü:** Ply criterion closed-form roots; mesh convergence of failure load/energy; report blind errors and strict xfails, no fit/holdout leakage.
- **Sınır / ret:** Notched strength not enough to validate delamination and all failure modes.

### L04 — Sandwich core mechanics ve face wrinkling
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** L02, M05, F01

- **Teknik yaklaşım:** Orthotropic honeycomb/core, shear, compression/crushing; face wrinkling and core shear as analytical screening; geometry-resolved vs homogenized core.
- **Teslimat:** Design cards for face/core and load cases; failure mode map.
- **Doğrulama deneyi:** 3/4-point bending, flatwise compression, core shear, wrinkling sensitivity; independent solid model.
- **Kabul ölçütü:** Converged stiffness comparison ≤5% target; independent failure data if available; no universal crushing curve.
- **Sınır / ret:** Honeycomb strength requires orientation/process data; no invented properties.

### L05 — Composite fatigue and stiffness degradation
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** L03, F03, F04, M06

- **Teknik yaklaşım:** Ply stress ratios, mode-dependent S-N/strain-life or residual strength law, damage accumulation and stiffness reduction; derived modal changes only from accepted state.
- **Teslimat:** Coupon history + fatigue damage report and degraded stiffness benchmark.
- **Doğrulama deneyi:** 0/90/±45 data with stress ratio and environment; calibration/holdout split; synthetic invariants if missing data.
- **Kabul ölçütü:** Measured dataset required to claim predictive life; monotone damage and stiffness/dissipation checks; discrepancy log.
- **Sınır / ret:** Data access gates; isotropic metal fatigue not substituted.

### L06 — Layup, thermal prestress and modal coupling
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** L02, D01, H02

- **Teknik yaklaşım:** Ply angle/thickness variables; laminate mass/stiffness with thermal resultants, import equilibrated state for mode solve and prestress; continuity across regions.
- **Teslimat:** Shared composite thermal/static/modal case and sensitivity hooks.
- **Doğrulama deneyi:** Free thermal curvature, constrained plate modes, ply orientation derivatives; compare layered solid/ref shell.
- **Kabul ölçütü:** Energy equivalent, convergence, smooth gradients 1e-5 scaled; state coherent.
- **Sınır / ret:** Damage-dependent modes tangent selected explicitly; flutter optimization in WP11.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
