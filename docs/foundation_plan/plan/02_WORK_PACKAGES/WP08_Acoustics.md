# WP08 — Acoustics & Vibroacoustics

**Öncelik:** P2 · **Görev sayısı:** 6

## Amaç ve kapsam
New independent scalar acoustic physics with structurally coupled interface. Separate cavity modal, exterior radiation, passive boundary and frequency coupling; do not treat structural Bloch analysis as general acoustics.

## Matematiksel temel
For homogeneous quiescent fluid: ∇²p+k²p=0, k=ω/c. With exp(iωt), v=−∇p/(iωρ). Intensity I=0.5 Re(p v*); SPL=20 log10(p_rms/p_ref) with declared ref. Interface normal velocity continuous, traction −p n. Use work/power conservation and radiation sign tests.

## Mevcut depo ile entegrasyon
Add acoustic operators at appropriate existing fem/physics layer, reused mesh, constraints, solver S01/S02, transfer C07, optional BEM. Config via registry.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### A01 — Acoustic scalar FE and cavity modes
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** C02, S05, C05

- **Teknik yaklaşım:** Pressure-field FEM Helmholtz and mass/stiffness, sound-hard Neumann, sound-soft Dirichlet, rigid/free surfaces and source units; zero mode handling.
- **Teslimat:** Acoustic cavity eigen and harmonic pressure solver plus unit-aware SPL outputs.
- **Doğrulama deneyi:** 1D rigid/soft tube, rectangular cavity f=c/2 sqrt((nx/Lx)^2+...), eigen cluster and null mode.
- **Kabul ölçütü:** Converged cavity frequencies ≤1%; pressure residual/normal sign; mode count only when verified.
- **Sınır / ret:** Stationary linear acoustic medium, not turbulent flow or nonlinear sound.

### A02 — Acoustic impedance, absorption and damping
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** A01, S02

- **Teknik yaklaşım:** Complex impedance boundary with declared convention; passive real power, source spectrum, admittance and reflection; verify complex solve.
- **Teslimat:** Impedance/absorbing boundary types, reflected/transmitted power report.
- **Doğrulama deneyi:** 1D tube termination, matched boundary, rigid limit, analytic reflection coefficient, absorption 1−abs(R)^2 under appropriate assumptions.
- **Kabul ölçütü:** Reflection amplitude/phase ≤1% reference after refinement; passive absorption in [0,1] within numerical error.
- **Sınır / ret:** Liner data and frequence-dependent causality not inferred; time-domain model requires realizable state.

### A03 — Exterior radiation and PML
**Gate:** G4 · **Karmaşıklık:** XL · **Bağımlılık:** A01, A02

- **Teknik yaklaşım:** Radiating boundary (Sommerfeld) / PML coordinate stretching, outer boundary and mesh dependence; optional BEM Helmholtz kernels with singular quadrature and combined-field methods if needed.
- **Teslimat:** Radiation solver for finite source; open-space pressure/power near and far fields.
- **Doğrulama deneyi:** Monopole/pulsating sphere analytical field, PML thickness and wavelength sweep, boundary reflection; BEM separate if implemented.
- **Kabul ölçütü:** Pressure amplitude/phase target ≤3% at points away singularities; energy outflow/power convergence and domain truncation measured.
- **Sınır / ret:** PML sign convention crucial; BEM for homogeneous exterior, irregular frequencies handled or flagged.

### A04 — Two-way vibroacoustic coupling
**Gate:** G4 · **Karmaşıklık:** XL · **Bağımlılık:** A01, C07, D01

- **Teknik yaklaşım:** Structural displacement-to-acoustic normal acceleration and pressure-to-traction interface; consistent density/frequency scaling and adjoint mapping; monolithic block or partitioned solver with convergence.
- **Teslimat:** Coupled structural-acoustic cavity/plate assembly and FRF.
- **Doğrulama deneyi:** Piston in cavity, flexible panel with fluid loading; limiting uncoupled case, interface power balance, direct ref solver.
- **Kabul ölçütü:** Normalized interface work/power imbalance ≤1e-5 in converged cases; coupled eigen/FRF target ≤3% ref; stable passive system.
- **Sınır / ret:** Linear acoustics and structure at first; no generally valid CFD FSI.

### A05 — Transmission loss, sound power and vibroacoustic outputs
**Gate:** G4 · **Karmaşıklık:** L · **Bağımlılık:** A03, A04

- **Teknik yaklaşım:** Incident/reflected/transmitted power normalization, STL in dB, radiation efficiency and directivity; broadband integration in physical units before dB; external microphone convention.
- **Teslimat:** Frequency reports with power, SPL and insertion loss; units/geometry provenance.
- **Doğrulama deneyi:** Mass-law panel at normal incidence within assumptions, baffled piston trend and energy balance.
- **Kabul ölçütü:** Energy balance and reference dB target ≤1 dB within analytic valid regime; no negative absorbed power unless active system explicitly.
- **Sınır / ret:** Different definitions of loss/insertion not interchangeable, finite panel effects documented.

### A06 — Acoustic and vibroacoustic design responses
**Gate:** G5 · **Karmaşıklık:** L · **Bağımlılık:** A05, S07

- **Teknik yaklaşım:** Acoustic power, band SPL (pressure amplitude vs power distinction), STL and vibration constraints; adjoint coupled complex residual with real objective; mesh/domain recheck.
- **Teslimat:** Native Response hooks and one optimized panel demo.
- **Doğrulama deneyi:** FD smooth adjoint, pressure/velocity interface derivative, band sampling and refined PML verification.
- **Kabul ölçütü:** Smooth gradient ≤1e-5 scaled; returned geometry independently recalculated, band maxima not assumed certified.
- **Sınır / ret:** No acoustic metamaterial-specific claim until shared module verified.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
