# Görev dizini ve bağımlılık sırası

Bu sıra topolojik sıralamadır, takvim değildir. M/L/XL göreceli karmaşıklıktır. PACKAGE dosyalarındaki detaylar ve repo audit sonuçları belirleyicidir.

- [WP01 — Computational Mechanics Core](../02_WORK_PACKAGES/WP01_Computational_Mechanics_Core.md) — 8 görev
- [WP02 — High-performance Solvers & Numerical Linear Algebra](../02_WORK_PACKAGES/WP02_High_performance_Solvers.md) — 7 görev
- [WP03 — Materials & Constitutive Mechanics](../02_WORK_PACKAGES/WP03_Materials.md) — 8 görev
- [WP04 — Structural Mechanics & Structural Stability](../02_WORK_PACKAGES/WP04_Structural_Mechanics.md) — 7 görev
- [WP05 — Strength, Failure & Durability](../02_WORK_PACKAGES/WP05_Strength.md) — 7 görev
- [WP06 — Composite & Sandwich Structures](../02_WORK_PACKAGES/WP06_Composite.md) — 6 görev
- [WP07 — Structural Dynamics & Vibration](../02_WORK_PACKAGES/WP07_Structural_Dynamics.md) — 7 görev
- [WP08 — Acoustics & Vibroacoustics](../02_WORK_PACKAGES/WP08_Acoustics.md) — 6 görev
- [WP09 — Aeroelasticity](../02_WORK_PACKAGES/WP09_Aeroelasticity.md) — 7 görev
- [WP10 — Thermomechanics & Coupled Multiphysics](../02_WORK_PACKAGES/WP10_Thermomechanics.md) — 6 görev
- [WP11 — Structural Design Optimization](../02_WORK_PACKAGES/WP11_Structural_Design_Optimization.md) — 7 görev
- [WP12 — Verification, Validation, Data and Scientific Assurance](../02_WORK_PACKAGES/WP12_Verification.md) — 8 görev

## Gate dağılımı
- G0: 3
- G1: 8
- G2: 24
- G3: 21
- G4: 15
- G5: 11
- G6: 2

## Uygulanabilir sıra

| Sıra | ID | Gate | İş | Önkoşullar |
|---:|---|---|---|---|
| 1 | V01 | G0 | Baseline audit and capability reconciliation | — |
| 2 | C01 | G0 | Ortak model, field ve operatör sözleşmesi | V01 |
| 3 | V02 | G0 | Preregistration and benchmark manifest | V01 |
| 4 | C02 | G1 | Element assembly, integration ve invariants | C01, V02 |
| 5 | C03 | G1 | Beam, bar ve axisymmetric elemanlar | C02 |
| 6 | M01 | G1 | Constitutive protocol, history ve tangent | C01, V02 |
| 7 | S01 | G1 | Solver contract, matrix class ve residual | C01, V02 |
| 8 | S02 | G1 | Robust Krylov ve preconditioner | S01, C02 |
| 9 | T01 | G1 | Tek modelden doğrusal parça ve yük durumları | C01, C02, S01, M01, V02 |
| 10 | V03 | G1 | Independent solver adapter and reproducible runs | V02, C01 |
| 11 | V04 | G1 | Experimental data acquisition and calibration protocol | V02 |
| 12 | C04 | G2 | Plaka/kabuk ve solid-shell eleman kalitesi | C02, M01 |
| 13 | C05 | G2 | Graded ve yüksek kaliteli body-fitted mesh | C01, C02 |
| 14 | C06 | G2 | Goal-oriented h/p adaptivity ve field transfer | C02, C05, S01 |
| 15 | C08 | G2 | Mesh ve sonuç export determinism | C01, C05 |
| 16 | M02 | G2 | Metal hardening ve anisotropic yield | M01 |
| 17 | M03 | G2 | Finite-strain elastic/hyperelastic families | M01, C02 |
| 18 | M04 | G2 | Time-dependent plastic, viscoelastic ve creep | M01, M02 |
| 19 | M06 | G2 | Material data catalog, temperature ve provenance | V01, M01 |
| 20 | F01 | G2 | Stress measures, failure criteria and reserve factors | T01, M01, M06 |
| 21 | F02 | G2 | Stress concentrations, notch and structural assessment | F01, C06 |
| 22 | F03 | G2 | Uniaxial fatigue and variable amplitude life | F01, M06 |
| 23 | F05 | G2 | Fracture energy, SIF and mixed-mode | F01, C05 |
| 24 | H01 | G2 | Thermal operators and temperature-dependent materials | T01, M06, S01 |
| 25 | L01 | G2 | Lamina/laminate tensor ve ABD | M01, M06, C04 |
| 26 | L02 | G2 | Shear-deformable, thick laminate ve solid-shell | L01, C04 |
| 27 | M07 | G2 | Parameter identification ve blind data validation | M01, M06 |
| 28 | S03 | G2 | General-mesh AMG ve matrix-free MVP | S01, S02, C02 |
| 29 | S04 | G2 | Nonlinear Newton, line search ve continuation | S01, S02, M01 |
| 30 | M05 | G2 | Finite-strain inelastic & regularized damage | M01, M02, M03, S04 |
| 31 | S05 | G2 | Sparse spectral solver ve mod kümeleri | S01, C02 |
| 32 | T02 | G2 | Nonlinear static ve yük geçmişi entegrasyonu | T01, S04, M02, M03 |
| 33 | H02 | G2 | Thermal stress and prestress transfer | H01, T02 |
| 34 | T05 | G2 | Buckling and prestressed equilibrium | T01, S05, T02 |
| 35 | T06 | G2 | Postbuckling, geometric defects and limit load | T02, T05, S04, C04 |
| 36 | C07 | G3 | Assembly ve interface sanal iş korunumu | C01, C02 |
| 37 | D01 | G3 | Shared modal/FRF on beam shell solid and prestress | T05, S05, C03, C04 |
| 38 | D02 | G3 | Craig–Bampton, Guyan and component mode synthesis | D01, C07 |
| 39 | D03 | G3 | Random vibration, shock and multi-support excitation | D01 |
| 40 | D05 | G3 | Rotor and rotating structures extension | D01, C03 |
| 41 | D06 | G3 | Experimental modal analysis and model updating | D01, M07, V04 |
| 42 | F04 | G3 | Multiaxial and spectral fatigue | F03, D03 |
| 43 | F06 | G3 | Fatigue crack growth and residual life | F03, F05 |
| 44 | F07 | G3 | Damage evolution and component failure | M05, F02, F05 |
| 45 | L03 | G3 | Ply failure, progressive damage, delamination | L01, F05, F07 |
| 46 | L04 | G3 | Sandwich core mechanics ve face wrinkling | L02, M05, F01 |
| 47 | L05 | G3 | Composite fatigue and stiffness degradation | L03, F03, F04, M06 |
| 48 | M08 | G3 | RVE ve homogenization genişletme | C02, M01, M06, S03 |
| 49 | S06 | G3 | DOF scaling ve multi-backend performance | S03, S05, V02 |
| 50 | S07 | G3 | Checkpoint ve discrete-adjoint memory | S04, C01 |
| 51 | T03 | G3 | Contact mechanics production integration | T01, S04, C07 |
| 52 | D04 | G3 | Time integration, nonlinear vibration and contact dynamics | T03, S04, D01 |
| 53 | T04 | G3 | Mechanical connections: bolts, pins, ties, springs | T01, T03, C07 |
| 54 | T07 | G3 | Fatigue/strength/post-processing links to accepted state | T02, T04, F01, F03 |
| 55 | V05 | G3 | Error budgets and engineering reporting | V03, C06, S01 |
| 56 | V06 | G3 | UQ, sensitivity and calibration bridge | V04, M07 |
| 57 | A01 | G4 | Acoustic scalar FE and cavity modes | C02, S05, C05 |
| 58 | A02 | G4 | Acoustic impedance, absorption and damping | A01, S02 |
| 59 | A03 | G4 | Exterior radiation and PML | A01, A02 |
| 60 | A04 | G4 | Two-way vibroacoustic coupling | A01, C07, D01 |
| 61 | A05 | G4 | Transmission loss, sound power and vibroacoustic outputs | A03, A04 |
| 62 | E01 | G4 | Typical section: plunge/pitch and steady aerodynamics | D01, S05 |
| 63 | E02 | G4 | Unsteady typical section and flutter | E01 |
| 64 | E03 | G4 | Lifting-line/strip and VLM steady aero | E01, C07 |
| 65 | E04 | G4 | Static aeroelastic wing and divergence | E03, D02, T05 |
| 66 | E05 | G4 | DLM or rational unsteady lifting-surface coupling | E02, E03, D02 |
| 67 | E06 | G4 | Gust response and aeroelastic time domain | E02, E04, D04 |
| 68 | H03 | G4 | Surface radiation and thermal network | H01, C05 |
| 69 | H04 | G4 | Two-way thermomechanical and dissipation coupling | H02, M04, S04, C07 |
| 70 | H05 | G4 | Fluid-structure coupling pilot | C07, T03, D04, H01 |
| 71 | L06 | G4 | Layup, thermal prestress and modal coupling | L02, D01, H02 |
| 72 | A06 | G5 | Acoustic and vibroacoustic design responses | A05, S07 |
| 73 | D07 | G5 | Generalized vibration responses for design | D01, D02, D03, S07 |
| 74 | H06 | G5 | Thermal/FSI design response and thermal fatigue | H02, H04, F03, S07 |
| 75 | O01 | G5 | Unified response and derivative contract | C01, S07, V02 |
| 76 | E07 | G5 | Aeroelastic design and composite tailoring | E04, E05, L06, O01 |
| 77 | O02 | G5 | Size, shape and multi-material design | O01, C05, M06 |
| 78 | O03 | G5 | General mesh black-white topology and manufacturing | O01, C06, C08 |
| 79 | O04 | G5 | Strength, buckling, fatigue and nonlinear limit responses | O01, T06, T07, F04 |
| 80 | O05 | G5 | Dynamic, acoustic and coupled design orchestration | O01, D07, A06, H06 |
| 81 | O06 | G5 | Robust, reliability and uncertainty-aware optimization | O01, M07, V06 |
| 82 | O07 | G5 | Optimizer convergence, feasibility and independent evaluation | O01, O03 |
| 83 | V07 | G6 | Scientific claim and regression release audit | V03, V05, O07 |
| 84 | V08 | G6 | Integrated demonstrators and validation freeze | V07, O04, O05, O06, E07, L05 |
