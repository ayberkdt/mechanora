# WP09 — Aeroelasticity

**Öncelik:** P2 · **Görev sayısı:** 7

## Amaç ve kapsam
First principles aeroelasticity, progressively from typical section to beam/wing, then unsteady lifting-surface. No claim of full CFD/flightworthiness; scope subsonic linear attached flow first.

## Matematiksel temel
Structural modal equation Mq¨+Cq˙+Kq=qbar Q(k,Mach)q+f_gust; depending on formulation load coordinates and reference area/chord included explicitly. qbar=ρV²/2, k=ωb/V (b=semi-chord). Divergence: static tangent singular. Flutter: sign change of eigenvalue real part on a tracked branch; verify convention.

## Mevcut depo ile entegrasyon
Structural D01/D02/S05, C07 load transfer, optional aero model namespace following architecture ADR. Aeroelastic cases independent of flight dynamics.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### E01 — Typical section: plunge/pitch and steady aerodynamics
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** D01, S05

- **Teknik yaklaşım:** 2-DOF typical section with mass/inertia/static imbalance, elastic and aerodynamic center, signed physical units; steady lift/moment derivatives and static divergence.
- **Teslimat:** Analytic section objects plus static and eigen solution; input reference conventions.
- **Doğrulama deneyi:** Uncoupled roots, static divergence formula, parameter sweep, zero-density and zero-speed limits.
- **Kabul ölçütü:** Closed-form divergence/roots ≤1e-6 relative on conditioned small cases; positive mass and static consistency.
- **Sınır / ret:** Small perturbation, linear attached flow; not stall/transonic predictions.

### E02 — Unsteady typical section and flutter
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** E01

- **Teknik yaklaşım:** Theodorsen complex function (Hankel convention) / Wagner indicial realization; p-k or state-space flutter tracking, frequency-dependent aerodynamic loads and root crossing interpolation.
- **Teslimat:** Flutter speed/frequency curve and critical mode report with convergence.
- **Doğrulama deneyi:** Published 2DOF parameters after reading source; independently coded dense roots, k limits, timestep/frequency and speed refinement.
- **Kabul ölçütü:** Root residual ≤1e-6 scaled; flutter crossing brackets and reference ≤3% if same model; damping sign and branch identity explicit.
- **Sınır / ret:** Do not label first sampled unstable root global lowest across untracked modes.

### E03 — Lifting-line/strip and VLM steady aero
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** E01, C07

- **Teknik yaklaşım:** Strip model then horseshoe/vortex lattice influence with Kutta condition, panel normals, wake discretization, incompressible lift and induced drag; transfer virtual work to structural beam/shell.
- **Teslimat:** Steady lift distribution and integrated loads; aero structural maps.
- **Doğrulama deneyi:** Elliptic wing lifting-line induced drag, symmetric wing, panel refinement, force/moment transfer; independent lifting-surface solver if available.
- **Kabul ölçütü:** Integrated lift/drag trend and reference within 3–5% defined for valid aspect ratio; transfer force/moment tolerance.
- **Sınır / ret:** Inviscid subsonic attached flow; no viscous drag or transonic accuracy claim.

### E04 — Static aeroelastic wing and divergence
**Gate:** G4 · **Karmaşıklık:** XL · **Bağımlılık:** E03, D02, T05

- **Teknik yaklaşım:** Couple aero loads and deformation (small deflection first), tangent aerodynamic stiffness, static fixed point/Newton with work-consistent transfer; dominant torsion/bending mode.
- **Teslimat:** Beam-wing deformation/divergence, stiffness/mass sensitivity.
- **Doğrulama deneyi:** Typical section limit, uniform torsion beam, rigid wing limit, grid refinement, comparison external code when available.
- **Kabul ölçütü:** Converged static equilibrium, transfer balance; divergence bracket convergence, eligible analytic reference ≤3%.
- **Sınır / ret:** Large deflection effects, compressibility, stall not implicitly covered.

### E05 — DLM or rational unsteady lifting-surface coupling
**Gate:** G4 · **Karmaşıklık:** XL · **Bağımlılık:** E02, E03, D02

- **Teknik yaklaşım:** Implement frequency-dependent panel aerodynamic influence only after source derivation; alternatively verified external DLM adapter. Reduced frequency grids, complex generalized aero forces, p-k/root locus; rational fit causal/stability checks for time.
- **Teslimat:** Small 3D flutter benchmark and GAF matrix provenance.
- **Doğrulama deneyi:** Rigid-wing perturbation, section limit, mesh/k refinement, AGARD 445.6 subsonic experiment and published matched model if data.
- **Kabul ölçütü:** GAF sign/units validated; flutter vs matched reference within preregistered tolerances; experimental discrepancy separate. Transonic results excluded unless model supports.
- **Sınır / ret:** AGARD 445.6 experiments include regimes model may not cover; do not force-fit a benchmark.

### E06 — Gust response and aeroelastic time domain
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** E02, E04, D04

- **Teknik yaklaşım:** Wagner/Küssner validated state model, gust input (one-minus-cosine and spectral under assumptions), state augmentation, load factor/time response; rational approximation validation.
- **Teslimat:** Transient wing/section gust response and energy/stability report.
- **Doğrulama deneyi:** Step gust/indicial analytic, harmonic steady match, time-step and realization order, zero aero limit.
- **Kabul ölçütü:** Time and frequency solution convergence; response target ≤3% matched ref; causality and stable filter where appropriate.
- **Sınır / ret:** No flight certification; turbulent gust model and load assumptions explicit.

### E07 — Aeroelastic design and composite tailoring
**Gate:** G5 · **Karmaşıklık:** XL · **Bağımlılık:** E04, E05, L06, O01

- **Teknik yaklaşım:** Mass/stiffness/ply angle safety constraints, divergence and flutter margin response, branch switch sensitivity via validated derivative/finite difference; include independent post-evaluation.
- **Teslimat:** Aeroelastic optimization pilot, Pareto mass/margin cases and baseline comparison.
- **Doğrulama deneyi:** Typical section analytic sensitivity, perturbed wing FDs, mode crossing; off-design speed/density samples.
- **Kabul ölçütü:** Returned design meets chosen benchmark constraint by independent resolution and root tracking; no claim global optimality.
- **Sınır / ret:** LCO/nonlinear aero added only after verified damping/aero law; flutter margin not flight clearance.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
