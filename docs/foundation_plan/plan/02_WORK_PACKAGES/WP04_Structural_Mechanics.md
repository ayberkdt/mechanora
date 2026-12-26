# WP04 — Structural Mechanics & Structural Stability

**Öncelik:** P0→P1 · **Görev sayısı:** 7

## Amaç ve kapsam
Python-only nonlinear/contact features become first-class part analyses. State-based prestress and post-buckling with explicit limitations. Beam/shell/solid assemblies.

## Matematiksel temel
R=f_int−f_ext, K_t=dR/du; contact gap g_n≥0, λ_n≥0, λ_n g_n=0; Coulomb |t|≤μλ_n. Buckling on equilibrated state: (K+λK_g)φ=0; nonlinear limit path requires continuation, imperfections.

## Mevcut depo ile entegrasyon
fem/mesh/problem, contact, nonlinear_solvers, fem/buckling.py, configuration/analysis, execution/analyse, optimization responses.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### T01 — Tek modelden doğrusal parça ve yük durumları
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** C01, C02, S01, M01, V02

- **Teknik yaklaşım:** Existing analyse, Study, supports, ties and load case reconcile; distributed pressure/traction/body/thermal imports, reactions and section outputs; matrix reuse when state unchanged.
- **Teslimat:** CLI/Python linear multi-case analysis report with case hashes.
- **Doğrulama deneyi:** Kirsch plate, thick cylinder, cantilever, rigid constraints; independent CalculiX/NGSolve on matched mesh.
- **Kabul ölçütü:** Force/moment equilibrium 1e-8 normalized; converged displacement/reaction goal ≤1%; stress average away singularity; unsupported combos refused.
- **Sınır / ret:** Point stresses at sharp corners not finite; no PASS from raw mesh maximum.

### T02 — Nonlinear static ve yük geçmişi entegrasyonu
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** T01, S04, M02, M03

- **Teknik yaklaşım:** Expose material history, TL/UL chosen formulation, follower load tangent, load/unload, step controls, gravity/pressure, checkpoint; use accepted state.
- **Teslimat:** analyse nonlinear workflow with history output, material/state-aware stress and iteration log.
- **Doğrulama deneyi:** Large deflection cantilever, J2 unloading, pressurized hyperelastic block; path vs ref solver; energy/work and step refinement.
- **Kabul ölçütü:** Residual met at each accepted step; work-energy dissipation within preregistered tolerance; ref QoI ≤2% on converged matched case.
- **Sınır / ret:** Unsupported follower/contact combo explicitly rejected; no automatic statics after unconverged step.

### T03 — Contact mechanics production integration
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** T01, S04, C07

- **Teknik yaklaşım:** Existing contact audit; penalty vs AL/mortar, unilateral constraints, friction return/projection, finite sliding, detection search and tangent; contact history transaction.
- **Teslimat:** Small contact benchmark and CLI constraints, pressure/gap/slip/traction outputs.
- **Doğrulama deneyi:** Hertz contact where assumptions valid, two blocks with friction, patch and rigid motion, nonmatching mesh; independent CCX/Code_Aster.
- **Kabul ölçütü:** Penetration relative to local size and residual criterion preregistered; contact force balance; Hertz converged force/contact radius ≤3% target; slip criterion verified.
- **Sınır / ret:** Self contact and large sliding if unsupported remain partial.

### T04 — Mechanical connections: bolts, pins, ties, springs
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** T01, T03, C07

- **Teknik yaklaşım:** Reference points, MPC, bolted assembly preload torque relation only calibrated; preload/load transfer, bearing, slip, cohesive-like bond where supported; force/moment conservation.
- **Teslimat:** Reusable connection models in analyse; connector reaction and reserve-factor inputs.
- **Doğrulama deneyi:** Bolt + two plates, tie patch, pin joint, spring series; compare closed equilibrium and ref code.
- **Kabul ölçütü:** Force/moment balance 1e-8; preloaded state retained; material allowables and torque assumptions explicit.
- **Sınır / ret:** No automatic certification or thread stripping without geometry/data.

### T05 — Buckling and prestressed equilibrium
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** T01, S05, T02

- **Teknik yaklaşım:** Geometric stiffness from equilibrated stress, linear bifurcation, follower loads where supported, mode counting/grouping; tangent around nonlinear or thermal state; shell support.
- **Teslimat:** Buckling and prestressed modal state transfer, mode/bifurcation report.
- **Doğrulama deneyi:** Euler columns several BC, plate buckling, preloaded beam; compare NL tangent and published/independent ref.
- **Kabul ölçütü:** Converged critical load ≤2% target; sign/factor convention clear; repeated modes treated via subspace.
- **Sınır / ret:** Eigenvalue buckling is not ultimate collapse; loads may not be proportional.

### T06 — Postbuckling, geometric defects and limit load
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** T02, T05, S04, C04

- **Teknik yaklaşım:** Arc-length with step reduction, imperfection shapes incl measured/imported, residual stress equilibrium, branch detection; monitor first limit point and alternative branches when possible.
- **Teslimat:** Shallow arch + shell example, imperfection sensitivity and collapse report.
- **Doğrulama deneyi:** Arch snap-through, elastica, nonlinear shell with amplitude sweep, compare ref code; path reproducibility.
- **Kabul ölçütü:** Trace passing limit point; equilibrium residual and convergence; reference peak load ≤5% if matched; unresolved branches labeled.
- **Sınır / ret:** Local first max not global minimum; no collapse safety assessment from one imperfection.

### T07 — Fatigue/strength/post-processing links to accepted state
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** T02, T04, F01, F03

- **Teknik yaklaşım:** Stress at integration points, local/global coordinates, history and cycle path; strain-energy/membrane-bending sections; explicit load frame and metadata.
- **Teslimat:** Native analyse response pipeline for safety factors and fatigue when supported.
- **Doğrulama deneyi:** Static plus repeated load, notch average, history export and direct library compare.
- **Kabul ölçütü:** Analysis and post use same accepted state hash; invalid material property or out-of-range load yields NOT_VERIFIED.
- **Sınır / ret:** Strength and fatigue methods in WP05; no duplication.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
