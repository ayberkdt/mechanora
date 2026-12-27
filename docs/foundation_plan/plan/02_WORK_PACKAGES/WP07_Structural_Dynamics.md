# WP07 — Structural Dynamics & Vibration

**Öncelik:** P1 · **Görev sayısı:** 7

## Amaç ve kapsam
DY1–DY21/RB1–RB5 base retained. Focus on generalized structures, component mode synthesis, measurement and integration; no reimplementation of current spectral research.

## Matematiksel temel
Mü+Cũ+K u=f; dynamic stiffness D(ω)=K+iωC−ω²M. Modal superposition under supported damping; CSD H S_ff Hᴴ; σ²=∫S_yy df (Hz convention). Craig–Bampton transformation from constraint modes and fixed-interface modes.

## Mevcut depo ile entegrasyon
fem/modal_analysis, frequency_response, resonance, random_response, dynamics time solver, solvers/eigen_count and eigen derivatives.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### D01 — Shared modal/FRF on beam shell solid and prestress
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** T05, S05, C03, C04

- **Teknik yaklaşım:** Unify existing modal report across FE types; static/thermal prestress state; complex damping where supported; modes counted/mass normalization, generalized loads; direct vs modal FRF.
- **Teslimat:** Production modal + MIMO FRF analysis on common model.
- **Doğrulama deneyi:** Free-free beam, plate, FV32, mounted mass, prestress; compare dense/direct and independent solver.
- **Kabul ölçütü:** Frequency ≤1% converged target; direct-modal FRF normalized ≤1% within truncation assumptions; modes count and residual logged.
- **Sınır / ret:** No modal decoupling for general non-proportional damping without derivation.

### D02 — Craig–Bampton, Guyan and component mode synthesis
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** D01, C07

- **Teknik yaklaşım:** Partition interface/internal DOFs, constraint modes −Kii⁻¹Kib and fixed-interface modes; transform M/K/C and loads; assembly boundary DOFs preserve work; mode truncation estimator where possible.
- **Teslimat:** ROM/CMS class for two or more connected parts, interface recovery and frequency response comparison.
- **Doğrulama deneyi:** Two beams/plate-frame assembly; interface exact unit motion, full vs reduced modes/FRF; retained vs discarded modes sweep.
- **Kabul ölçütü:** Static constraint recovery exact to solver error; chosen band QoI ≤2% vs full with cutoff and error metric; report reduction ratio and cost.
- **Sınır / ret:** Guyan valid for low-frequency assumptions; cannot claim true bound without proof.

### D03 — Random vibration, shock and multi-support excitation
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** D01

- **Teknik yaklaşım:** Existing DY16 and shock audit; PSD/CSD matrix, coherence, base motion and independent supports; covariance Hermitian PSD test; SRS, cross-axis response and stress recovery.
- **Teslimat:** One multi-input random and transient shock workflow incl response spectrum.
- **Doğrulama deneyi:** SDOF white-noise analytic/Lyapunov, correlated loads and time simulation seeds, half-sine shock exact.
- **Kabul ölçütü:** CSD positive semidefinite, RMS integral and analytic within 1–2% target; SRS time-step convergence.
- **Sınır / ret:** Stationarity and linearity assumptions; broad-band fatigue handled WP05.

### D04 — Time integration, nonlinear vibration and contact dynamics
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** T03, S04, D01

- **Teknik yaklaşım:** Audit Newmark/generalized-α and harmonic balance; energy-momentum options, contact event handling, consistent init, explicit stability only verified; damping and time/adaptive steps.
- **Teslimat:** Time-domain assembly with force/energy state and optional contact.
- **Doğrulama deneyi:** SDOF/multimode, Duffing, impact with well-defined restitution model, contact energy/time convergence.
- **Kabul ölçütü:** Integrator order under smooth case; stable energy behavior for conservative/no damping; event convergence and no hidden energy injection.
- **Sınır / ret:** No blanket unconditional stability for nonlinear contact; impact law stated.

### D05 — Rotor and rotating structures extension
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** D01, C03

- **Teknik yaklaşım:** Existing DY17 audit; gyroscopic skew matrix, spin softening/centrifugal prestress, bearings and Campbell chart; forward/backward whirl tracking, speed sweep.
- **Teslimat:** Common rotor model for beam + reduced assemblies and critical speed report.
- **Doğrulama deneyi:** Jeffcott rotor, analytical gyroscopic splitting, rotating beam; direct QEP comparison.
- **Kabul ölçütü:** Gyro skew-symmetry; frequencies/critical speeds convergence ≤2% target; complex roots sign convention.
- **Sınır / ret:** Blade aerodynamics/flexible frame separate; rotating shells only after dedicated verification.

### D06 — Experimental modal analysis and model updating
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** D01, M07, V04

- **Teknik yaklaşım:** Read calibrated time/FRF data, window/H1/H2/coherence, peak pick then multi-mode fit, MAC/subspace matching; Bayesian/least-squares parameter update with Uncertis adapter optional.
- **Teslimat:** Modal data reader, identification and heldout sensor/load case report.
- **Doğrulama deneyi:** Synthetic MIMO FRF/noise/modal overlap, public free plate impact dataset when accessible.
- **Kabul ölçütü:** Synthetic frequencies and damping quantified; holdout FRF/MAC preregistered; sensor/sample-rate/units provenance.
- **Sınır / ret:** No modal data validation claim if dataset inaccessible; damping identifiable only if data sufficient.

### D07 — Generalized vibration responses for design
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** D01, D02, D03, S07

- **Teknik yaklaşım:** Existing peak, band and uncertainty methods integrated as Response, with modal clusters, mass/stiffness/PSD derivatives; choose direct/modal/certified route by capability.
- **Teslimat:** Modal, band-peak, RMS, SRS and stress responses with gradient contract where justified.
- **Doğrulama deneyi:** FD Taylor smooth points, repeated modes, switched peak, post-design independent mesh FRF.
- **Kabul ölçütü:** Smooth gradients 1e-5 scaled target; nonsmooth handled by subgradient/aggregation or refusal; full band checked separately.
- **Sınır / ret:** RB certificates limited pixel/voxel and damping assumptions; no extrapolation.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
