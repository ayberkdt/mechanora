# WP10 — Thermomechanics & Coupled Multiphysics

**Öncelik:** P1→P2 · **Görev sayısı:** 6

## Amaç ve kapsam
Build on conduction/heat/one-way thermomechanical. Extend temperature-dependent materials, thermal prestress, transient coupling and flow interfaces in stages.

## Matematiksel temel
ρc_p Tdot−∇·(k∇T)=Q; thermal strain eps_th=∫alpha(T)dT for chosen small-strain law. Radiation exchange from Stefan–Boltzmann and view factor reciprocity in applicable geometry. Coupled residual block [R_u,R_T,R_p]; compare staggered and monolithic. Interface virtual work and heat balance.

## Mevcut depo ile entegrasyon
Current fem/heat, nonlinear_heat, heat_model, thermomechanical, flow; material table M06 and shared state, S04.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### H01 — Thermal operators and temperature-dependent materials
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** T01, M06, S01

- **Teknik yaklaşım:** Audit steady/transient conduction; k(T), cp(T), anisotropy, volumetric/surface heat, convection, units and signed flux; nonlinear tangent and time integration.
- **Teslimat:** Unified thermal solve using common geometry/regions and field output.
- **Doğrulama deneyi:** Slab, cylinder, transient 1D diffusion analytic, discontinuous k interface; independent CCX/NGSolve.
- **Kabul ölçütü:** Energy balance and converged temperature ≤1% matched ref; time-step convergence, invalid temp/property flagged.
- **Sınır / ret:** No phase change until enthalpy model validated.

### H02 — Thermal stress and prestress transfer
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** H01, T02

- **Teknik yaklaşım:** Thermal expansion with reference temperature and integral of α(T); temperature-dependent E/yield; constrained/free expansion, import thermal field to accepted state and geometric stiffness.
- **Teslimat:** Temperature→stress→prestressed modal/buckling handoff with state hash.
- **Doğrulama deneyi:** Free expansion zero stress, constrained bar analytic, thick cylinder temp gradient, thermal buckling.
- **Kabul ölçütü:** Free expansion stress scaling ≤1e-8 ideal; converged reactions/temperature and reference ≤2%; no wrong temperature units.
- **Sınır / ret:** One-way thermoelastic for this task; nonlinear history needs supported law.

### H03 — Surface radiation and thermal network
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** H01, C05

- **Teknik yaklaşım:** Enclosure view factors using verified quadrature/ray geometry with reciprocity row-sum; gray diffuse radiosity assumptions; external environment convection/radiation and thermal contacts.
- **Teslimat:** Enclosure radiation and thermal resistances with flux report.
- **Doğrulama deneyi:** Two equal plates/closed enclosure, limiting emissivity, conservation and view factor geometry refinement.
- **Kabul ölçütü:** Reciprocity and row sum tolerance declared; net power conservation ≤1e-5 normalized; analytic flux ≤2%.
- **Sınır / ret:** Specular/spectral radiation and shadowing only if modeled; no arbitrary view factor approximations.

### H04 — Two-way thermomechanical and dissipation coupling
**Gate:** G4 · **Karmaşıklık:** XL · **Bağımlılık:** H02, M04, S04, C07

- **Teknik yaklaşım:** Couple plastic/viscoelastic heat using declared heat conversion, thermal expansion work, state consistency and solve strategy (partitioned with relaxation vs monolithic blocks).
- **Teslimat:** Coupled stepper and energy ledger for a heated/deforming coupon.
- **Doğrulama deneyi:** Manufactured coupled small case, zero-coupling limit, transient self-heating and timestep convergence.
- **Kabul ölçütü:** Converged residual per field, total energy mismatch tolerance preregistered; both coupling methods agree for stable benchmark.
- **Sınır / ret:** Adiabatic heat fraction not universal; irreversible terms require calibrated law.

### H05 — Fluid-structure coupling pilot
**Gate:** G4 · **Karmaşıklık:** XL · **Bağımlılık:** C07, T03, D04, H01

- **Teknik yaklaşım:** Partitioned low-speed small displacement FSI or acoustic fluid loading first, interpolation/mesh movement, traction-velocity work, added-mass instability mitigation; choose reference model explicitly.
- **Teslimat:** One verified coupled fluid/elastic benchmark; convergence log and reject conditions.
- **Doğrulama deneyi:** Piston/added mass analytical, flow-induced structural load simple case, uncoupled limit; compare external code if available.
- **Kabul ölçütü:** Interface work and fluid/solid residuals pass, time-step/mesh convergence, fail closed if partition iterations fail.
- **Sınır / ret:** Not full turbulent compressible CFD/large ALE; avoid CFD claims unsupported by flow solver.

### H06 — Thermal/FSI design response and thermal fatigue
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** H02, H04, F03, S07

- **Teknik yaklaşım:** Temperature, thermal stress, thermal cycle damage, thermal buckling, coupled load constraint; gradient support per model, adjoint checkpoint and re-evaluation.
- **Teslimat:** Multi-physics response registry with limits and independent verification.
- **Doğrulama deneyi:** Analytic expansion sensitivities, thermoelastic bracket, variable temperature history and returned-design checks.
- **Kabul ölçütü:** Smooth Taylor target 1e-5 scaled; thermal and mechanical constraints on returned design; metadata coherence.
- **Sınır / ret:** No gradients through unsupported changing contact history; FSI design optional after H05.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
