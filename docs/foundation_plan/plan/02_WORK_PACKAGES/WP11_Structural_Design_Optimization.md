# WP11 — Structural Design Optimization

**Öncelik:** P1 enabling → P3 integrated · **Görev sayısı:** 7

## Amaç ve kapsam
Existing OC/MMA/GCMMA/SiMPL, responses, design chains retained. Generic design variables, production geometry, nonlinear and multiphysics responses, reliable feasibility on returned design.

## Matematiksel temel
min J(x,y), R(y,x)=0, g_j≤0; KKT residual with scaling, multipliers and primal feas.; implicit derivative via R_yᵀψ=J_yᵀ. Filter/projection and robust erosion/intermediate/dilation not conflated. UQ risk: probability, quantile/CVaR under specified distribution.

## Mevcut depo ile entegrasyon
design/, optimization/, optimizers/, configuration registry, execution/Study, post/ surface, Uncertis optional.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### O01 — Unified response and derivative contract
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** C01, S07, V02

- **Teknik yaklaşım:** Define objective/constraint values, units, signs, scaling, input sources and capabilities; abstract implicit solve and adjoints, response aggregation, max/non-smooth flags; existing components migrate only where needed.
- **Teslimat:** Response metadata and generic gradients harness, multiple load cases.
- **Doğrulama deneyi:** Beam compliance analytic, thermal objective, constrained small optimizer FD/Taylor, switched max, model hash mismatch.
- **Kabul ölçütü:** Smooth derivative 1e-6 scaled for simple cases, 1e-5 for coupled; unsupported derivative explicit; no false PASS.
- **Sınır / ret:** Nonsmooth contact and eigen crossings require specialized handling.

### O02 — Size, shape and multi-material design
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** O01, C05, M06

- **Teknik yaklaşım:** Thickness/section dimensions and material phases; shape parameterization with mesh quality and shape derivative; SIMP/RAMP and tensor phases; separate discrete selection from continuous relaxation.
- **Teslimat:** Structural sizing and shape design pilot plus material selection metadata.
- **Doğrulama deneyi:** Beam section analytic, pressure vessel-style mathematical benchmark, shape FD, phase interpolation bounds.
- **Kabul ölçütü:** Constraint feasibility and KKT for smooth known case; mesh validity; material identities preserved.
- **Sınır / ret:** No real hardware safety design certification; interpolation not real mixture law.

### O03 — General mesh black-white topology and manufacturing
**Gate:** G5 · **Karmaşıklık:** XL · **Bağımlılık:** O01, C06, C08

- **Teknik yaklaşım:** General mesh Helmholtz or consistent density filter/projection/continuation; volume constraint and region masks, connectivity, min feature size, erosion/dilation, surface export and body-fitted remesh.
- **Teslimat:** 2D/3D unstructured topology design and returned surface re-analysis.
- **Doğrulama deneyi:** MBB/cantilever plus holed geometry; two meshes with same physical filter radius; connectivity/volume and stress validation on remesh.
- **Kabul ölçütü:** Grey fraction target preregistered e.g. <5% interior by volume, min size and connectivity verified geometrically; constraints rechecked on actual design.
- **Sınır / ret:** Grey fraction alone does not prove manufacturability; support/removal/process constraints only if modeled.

### O04 — Strength, buckling, fatigue and nonlinear limit responses
**Gate:** G5 · **Karmaşıklık:** XL · **Bağımlılık:** O01, T06, T07, F04

- **Teknik yaklaşım:** Stress aggregation scale and local constraints, signed failure index/reserve, buckling clusters, direct nonlinear collapse load under supported branch and defects; fatigue differentiability and life uncertainty.
- **Teslimat:** Mass/compliance design under explicit mechanical constraints, side-by-side baseline.
- **Doğrulama deneyi:** Stress MBB and nonlinear arch, load path perturbation, fatigue block, post-remesh verification.
- **Kabul ölçütü:** Primal feasibility on returned design with error estimate; KKT/step stop separately; branch switches and gradient failures reported.
- **Sınır / ret:** Nonlinear collapse, fatigue and reliability are separate response scopes; no smooth derivative assumed.

### O05 — Dynamic, acoustic and coupled design orchestration
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** O01, D07, A06, H06

- **Teknik yaklaşım:** Use shared objective graph for frequency/FRF band peak, acceleration/PSD, acoustic power, thermal and mechanical objectives; scenario load cases; reuse matrices where hash allows.
- **Teslimat:** Multi-physics design case and per-response result audit.
- **Doğrulama deneyi:** Vibration bracket, panel thermal + static, one acoustic panel; equal-cost baselines.
- **Kabul ölçütü:** All constraints recomputed for returned geometry, gradient tests on supported responses, errors separate; no cached objective accepted.
- **Sınır / ret:** Specialized flutter E07 independent task, fluid design gated.

### O06 — Robust, reliability and uncertainty-aware optimization
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** O01, M07, V06

- **Teknik yaklaşım:** Distinguish worst-case scenario, probabilistic reliability, sample average and confidence levels; correlated inputs, sensitivity and adaptive sampling; uncertainty quantification through Uncertis optional.
- **Teslimat:** One robust design and one reliability pilot with risk estimates + confidence/validation.
- **Doğrulama deneyi:** Analytic linear Gaussian example, MC seeds/intervals, robust bracket over material/load scatter, independent out-of-sample tests.
- **Kabul ölçütü:** Report feasibility on holdout scenarios and confidence interval; no zero-failure implies zero risk; solver error tracked.
- **Sınır / ret:** Distribution validity and rare-event confidence limit claims, no probability guarantee without model.

### O07 — Optimizer convergence, feasibility and independent evaluation
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** O01, O03

- **Teknik yaklaşım:** Audit OC/MMA/GCMMA/SiMPL restrict capabilities; scaling, filter continuation, KKT, multiplier/complementarity, merit and trust-region option if needed; independent validation on returned geometry.
- **Teslimat:** Optimizer regression and Pareto reporting protocol.
- **Doğrulama deneyi:** Convex analytic constraints, nonconvex multi-start beam, infeasible problem, optimum vs max-iter, multi-objective fronts.
- **Kabul ölçütü:** KKT scaled target 1e-4 for well-scaled smooth convex test; mark infeasible/not converged; no stopping on design-change alone.
- **Sınır / ret:** Nonconvex global optimality not guaranteed; compare effort and starts.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
