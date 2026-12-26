# WP03 — Materials & Constitutive Mechanics

**Öncelik:** P0 · **Görev sayısı:** 8

## Amaç ve kapsam
Mekanik tensor ve NEML karşılaştırmaları korunur. Önce state/tangent ve calibrated data, sonra model aileleri. Malzeme noktası, eleman ve parça sonuçları ayrı.

## Matematiksel temel
Small strain eps=eps_e+eps_p+eps_th; hyperelastic P=dW/dF; yield f(σ,α)≤0, flow & hardening; consistent dσ/dε. Viskoelastic internal variables, dissipation≥0 under stated assumptions. Material parameters unit, temperature/rate validity, covariance.

## Mevcut depo ile entegrasyon
materials/, constitutive protocol, fem/mesh/history, science/claims, material catalog; NumPy/Torch orientation consistency.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### M01 — Constitutive protocol, history ve tangent
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** C01, V02

- **Teknik yaklaşım:** Tensor/Voigt mapping, frame rotation and objective stress rates, trial/commit/rollback, state shape and version, consistent tangent, materials parameter validation.
- **Teslimat:** One point-driver, batch material states, algorithmic tangent interface, capability flags.
- **Doğrulama deneyi:** Uniaxial elastic/J2, cyclic unload, pure shear, rigid rotation, failed-step rollback; FD/AD independent tangent.
- **Kabul ölçütü:** Stress/tangent relative 1e-6 smooth test target; objectivity and dissipation; committed state unchanged on rejection.
- **Sınır / ret:** Nonsmooth yield points one-sided; temperature-dependent law not implicitly supported.

### M02 — Metal hardening ve anisotropic yield
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** M01

- **Teknik yaklaşım:** Existing J2/Voce/Chaboche/Perzyna/NEML mapping audit; Hill48/Barlat as data-supported alternatives; isotropic & kinematic, combined cyclic hardening; plane stress local solve.
- **Teslimat:** Calibratable models; independent NEML comparisons for overlapping laws; rotated stress outputs.
- **Doğrulama deneyi:** Uniaxial/cyclic/reverse, shear, biaxial yield, directional coupons; yield surface convexity check.
- **Kabul ölçütü:** Closed-form cases 1e-5 stress/tangent, comparison 1e-3 or stricter preregistered; fitted vs holdout residual separate.
- **Sınır / ret:** Barlat form and parameter count chosen by data.

### M03 — Finite-strain elastic/hyperelastic families
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** M01, C02

- **Teknik yaklaşım:** Compressible neo-Hookean, Mooney–Rivlin/Ogden/Yeoh with declared split and parameter domain; P/tangent; near incompressible mixed solve; finite plane stress reduction where derivable.
- **Teslimat:** Material point plus element/part examples, AD oracle without shared tangent implementation.
- **Doğrulama deneyi:** Uniaxial/planar/equibiaxial, volumetric, rigid motion, simple shear; stability and inversion reject.
- **Kabul ölçütü:** Energy/tangent checks 1e-6 smooth; expected stress response and J>0; mixed formulation compared to independent code.
- **Sınır / ret:** Finite plasticity is distinct.

### M04 — Time-dependent plastic, viscoelastic ve creep
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** M01, M02

- **Teknik yaklaşım:** Audit existing creep, Chaboche, Perzyna; generalized Maxwell/Prony, Kelvin-Voigt baseline, Norton creep, Anand only after primary derivation; time integration and temperature validity.
- **Teslimat:** Time/rate/hold history solver; state and tangent; catalog of supported rate domains.
- **Doğrulama deneyi:** Relaxation, creep hold, unloading, time-step sweep; NEML where overlapping; passivity/energy in intended class.
- **Kabul ölçütü:** Analytic single branch ≤1%; temporal convergence and nonnegative dissipation; out-of-range rates flagged.
- **Sınır / ret:** No polymer extrapolation; Prony shift only if data valid.

### M05 — Finite-strain inelastic & regularized damage
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** M01, M02, M03, S04

- **Teknik yaklaşım:** Multiplicative F=Fe Fp, objective return mapping in accepted variables; scalar damage with characteristic length/nonlocal option; energy dissipation and tangent.
- **Teslimat:** Prototype finite J2 and one regularized damage model, part-level state transfer.
- **Doğrulama deneyi:** Large shear/rotation, uniaxial large deformation; two mesh sizes for softening; NEML/Abaqus independent comparison if available.
- **Kabul ölçütü:** Frame invariance, mesh-objective energy trend or explicit not-objective; no negative energy/time-step pathology.
- **Sınır / ret:** No generic anisotropic finite plasticity claims; no local softening mesh-objective claim.

### M06 — Material data catalog, temperature ve provenance
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** V01, M01

- **Teknik yaklaşım:** Catalog IDs with units, form, process, orientation, temperature/rate, sample size, test conditions, source table/license, uncertainty, validity; absent values null; allowables vs nominal separate.
- **Teslimat:** Schema, validation, example cards for metal/composite/foam with actual or labeled synthetic data.
- **Doğrulama deneyi:** Invalid dimensions/missing temp extrapolation, independent transcription spot-check, table/unit conversions.
- **Kabul ölçütü:** Every numerical value traceable; no silent fallback or unbounded extrapolation.
- **Sınır / ret:** Source acquisition may block; synthetic explicitly labeled; not production certification.

### M07 — Parameter identification ve blind data validation
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** M01, M06

- **Teknik yaklaşım:** Weighted least squares with scaling, constrained fits, sensitivity/Fisher rank, covariance or profile, holdout by coupon/load path, crossvalidation; uncertainty transfer to WP12.
- **Teslimat:** Reproducible calibration artifact (data hash, params, fit, holdout, identifiability).
- **Doğrulama deneyi:** Synthetic recovery noise, rank-deficient example, real public coupon if available; no leakage.
- **Kabul ölçütü:** Recover identifiable synthetic parameters within statistical tolerance; report nonidentifiable; holdout metric preregistered, not fitted threshold.
- **Sınır / ret:** No real material law certified from synthetic fit alone.

### M08 — RVE ve homogenization genişletme
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** C02, M01, M06, S03

- **Teknik yaklaşım:** Existing periodic homogenization/FFT audit; Hill–Mandel macro work, periodic/Dirichlet/Neumann BC, phase orientation, thermal/effective tensor; strength only after local law and localization validated.
- **Teslimat:** Common RVE contract, effective elastic tensor and energy consistency report.
- **Doğrulama deneyi:** Uniform limit, laminate mixture, dual bounds and RVE size sweep; compare FEM/FFT for same geometry.
- **Kabul ölçütü:** Tensor symmetry, energy consistency scaled 1e-6, homogeneous exact and convergence; compare bounds only under assumptions.
- **Sınır / ret:** Effective strength not inferred from elastic homogenization; RVE size/stochastic variation recorded.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
