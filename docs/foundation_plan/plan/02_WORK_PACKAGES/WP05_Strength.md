# WP05 — Strength, Failure & Durability

**Öncelik:** P1 · **Görev sayısı:** 7

## Amaç ve kapsam
Mukavemet, akma, yorulma, hasar ve kırılma. Uygulanabilir model ve veri limitini ayır; mechanics history ve stress recovery üzerine otur.

## Matematiksel temel
Stress invariants I1,J2,J3; Mises=sqrt(3J2). Fatigue Δσ/2, R=σmin/σmax; Miner D=Σn_i/N_i empirical. Fracture K_I,K_II,K_III, G and J under assumptions; da/dN=C(ΔK)^m within validity; variable amplitude effects explicit.

## Mevcut depo ile entegrasyon
Existing optimization/stress, fatigue, fracture, damage models; fem/mesh state and material catalog; reports reserve factors.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### F01 — Stress measures, failure criteria and reserve factors
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** T01, M01, M06

- **Teknik yaklaşım:** Invariants, principal stresses, Mises/Tresca, pressure-dependent criteria as separate calibrated models; plane stress vs 3D; region-based integration-point/section results.
- **Teslimat:** Strength response registry with tensile/compressive allowables and validity.
- **Doğrulama deneyi:** Uniaxial tension/compression, pure shear, hydrostatic, rotated tensors, Mohr–Coulomb/Drucker–Prager equivalence only under chosen fit.
- **Kabul ölçütü:** Analytic invariants machine precision; reserve factors dimensionally right; invalid/missing allowables NOT_VERIFIED.
- **Sınır / ret:** Failure surface not arbitrary calibrated; safety factor not certification.

### F02 — Stress concentrations, notch and structural assessment
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** F01, C06

- **Teknik yaklaşım:** Separate local singularities from finite notch radii; averaged QoI, hot-spot method where justified; mesh convergence and fatigue notch sensitivity from sourced data.
- **Teslimat:** Notch assessment and stress recovery report.
- **Doğrulama deneyi:** Kirsch hole, fillet with finite radius, sharp reentrant corner singularity, bearing hotspot.
- **Kabul ölçütü:** Kirsch converged stress ≤3% target; sharp corner flagged with no mesh max PASS; area-average documented.
- **Sınır / ret:** Do not assign universal averaging distance or fatigue Kf.

### F03 — Uniaxial fatigue and variable amplitude life
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** F01, M06

- **Teknik yaklaşım:** Existing rainflow, S-N/epsilon-N, Miner audit; mean stress Goodman/Gerber/SWT or strain-life fit with validity; histories, block spectrum, cycle counting and load ratios.
- **Teslimat:** Cycle report and life calculation; data-backed curves and histories.
- **Doğrulama deneyi:** Lawfully available rainflow examples, constant amplitude closed form, reversed/superposed loads, zero range, mean stress.
- **Kabul ölçütü:** Exact counts for reference histories; baseline analytic life and damage; no extrapolation outside data without flag.
- **Sınır / ret:** Miner ignores sequence and overload; report model limitation.

### F04 — Multiaxial and spectral fatigue
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** F03, D03

- **Teknik yaklaşım:** Existing DY19 audit; critical-plane Findley/Fatemi–Socie/Brown–Miller with component mapping and calibrated constants; correlated PSD/CSD, spectral damage and time-domain rainflow comparison.
- **Teslimat:** Critical plane convergence & multi-axis fatigue API separate stress history/spectrum.
- **Doğrulama deneyi:** In-phase/out-of-phase axial-torsion, two narrow separated bands, multi-axis synthetic process, seed replicated rainflow.
- **Kabul ölçütü:** Plane sampling convergence, independent history agreement within preregistered model-specific tolerance; bias reported.
- **Sınır / ret:** Wide-band formula insufficient for some spectra; nonlinear response PSD not automatically valid.

### F05 — Fracture energy, SIF and mixed-mode
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** F01, C05

- **Teknik yaklaşım:** Existing J-integral/cohesive/phase field audit; interaction integral KI/KII/KIII, VCCT, path independence range, fracture mode criteria, cohesive traction-separation and regularization.
- **Teslimat:** Unified crack tip response, energy release rate and contour diagnostics.
- **Doğrulama deneyi:** Mode I edge/center crack analytic correction, mixed-mode inclined crack, contour sweep, DCB with data.
- **Kabul ölçütü:** SIF convergence ≤5% target matched geometry; J contour variation; mixed-mode sign convention.
- **Sınır / ret:** LEFM requires small-scale yielding; path independence not assumed for arbitrary inelasticity.

### F06 — Fatigue crack growth and residual life
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** F03, F05

- **Teknik yaklaşım:** Paris threshold and closure limitations; Forman/NASGRO-type model only primary equation/data; variable amplitude, overload retardation separate law, crack advance remesh/restart and termination.
- **Teslimat:** Crack-growth stepper with a(N), ΔK, Kmax, event records and remaining life.
- **Doğrulama deneyi:** Analytic constant ΔK and simple geometry integral, variable amplitude step refinement, public growth curve holdout.
- **Kabul ölçütü:** Analytic growth ≤1%; event handling and monotone growth under valid law; validation error separate.
- **Sınır / ret:** No universal threshold or crack closure parameter; no unsupported life guarantee.

### F07 — Damage evolution and component failure
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** M05, F02, F05

- **Teknik yaklaşım:** Existing damage/phase field and fail-safe deletion distinct; characteristic length/nonlocal or fracture energy regularization; irreversible state, degraded stiffness, fracture energy accounting.
- **Teslimat:** Progressive failure under load, remaining stiffness and uncertainty.
- **Doğrulama deneyi:** Notched coupons, cohesive delamination, mesh refinement, unloading/reload.
- **Kabul ölçütü:** Dissipation nonnegative; energy and mesh-objectivity quantified; independent/experimental comparison if available.
- **Sınır / ret:** Element deletion alone not fracture validation.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
