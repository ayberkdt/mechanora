# Bağımlılıklar ve ilk dilimler (üretilmiş dosya)

Kaynak `audit.json` ve `plan/06_BACKLOG/tasks.json`; yeniden üretim `python tests/toporlogy/test_foundation_plan.py --write`. Ok, önce bitmesi gereken işten çıkar. Koyu: bitti; açık: bir bölümü var; boş: yok.

## Kapı kapı işler

### G0 ve G1

```mermaid
flowchart LR
  V01 --> C01
  V01 --> V02
  C01 --> C02
  V02 --> C02
  C02 --> C03
  C01 --> M01
  V02 --> M01
  C01 --> S01
  V02 --> S01
  S01 --> S02
  C02 --> S02
  C01 --> T01
  C02 --> T01
  S01 --> T01
  M01 --> T01
  V02 --> T01
  V02 --> V03
  C01 --> V03
  V02 --> V04
  V01["V01 Baseline audit and capability reconciliation"]:::partly
  C01["C01 Ortak model, field ve operatör sözleşmesi"]:::partly
  V02["V02 Preregistration and benchmark manifest"]:::partly
  C02["C02 Element assembly, integration ve invariants"]:::done
  C03["C03 Beam, bar ve axisymmetric elemanlar"]:::none
  M01["M01 Constitutive protocol, history ve tangent"]:::done
  S01["S01 Solver contract, matrix class ve residual"]:::partly
  S02["S02 Robust Krylov ve preconditioner"]:::partly
  T01["T01 Tek modelden doğrusal parça ve yük durumları"]:::partly
  V03["V03 Independent solver adapter and reproducible runs"]:::partly
  V04["V04 Experimental data acquisition and calibration protocol"]:::partly
  classDef done fill:#1f6f4a,color:#ffffff,stroke:#1f6f4a
  classDef partly fill:#d9e8df,color:#1a1a1a,stroke:#1f6f4a
  classDef none fill:#ffffff,color:#1a1a1a,stroke:#8a8a8a,stroke-dasharray:4 3
```

### G2

```mermaid
flowchart LR
  C02 --> C04
  M01 --> C04
  C01 --> C05
  C02 --> C05
  C02 --> C06
  C05 --> C06
  S01 --> C06
  C01 --> C08
  C05 --> C08
  M01 --> M02
  M01 --> M03
  C02 --> M03
  M01 --> M04
  M02 --> M04
  V01 --> M06
  M01 --> M06
  T01 --> F01
  M01 --> F01
  M06 --> F01
  F01 --> F02
  C06 --> F02
  F01 --> F03
  M06 --> F03
  F01 --> F05
  C05 --> F05
  T01 --> H01
  M06 --> H01
  S01 --> H01
  M01 --> L01
  M06 --> L01
  C04 --> L01
  L01 --> L02
  C04 --> L02
  M01 --> M07
  M06 --> M07
  S01 --> S03
  S02 --> S03
  C02 --> S03
  S01 --> S04
  S02 --> S04
  M01 --> S04
  M01 --> M05
  M02 --> M05
  M03 --> M05
  S04 --> M05
  S01 --> S05
  C02 --> S05
  T01 --> T02
  S04 --> T02
  M02 --> T02
  M03 --> T02
  H01 --> H02
  T02 --> H02
  T01 --> T05
  S05 --> T05
  T02 --> T05
  T02 --> T06
  T05 --> T06
  S04 --> T06
  C04 --> T06
  V01["V01 Baseline audit and capability reconciliation"]:::partly
  C01["C01 Ortak model, field ve operatör sözleşmesi"]:::partly
  C02["C02 Element assembly, integration ve invariants"]:::done
  M01["M01 Constitutive protocol, history ve tangent"]:::done
  S01["S01 Solver contract, matrix class ve residual"]:::partly
  S02["S02 Robust Krylov ve preconditioner"]:::partly
  T01["T01 Tek modelden doğrusal parça ve yük durumları"]:::partly
  C04["C04 Plaka/kabuk ve solid-shell eleman kalitesi"]:::partly
  C05["C05 Graded ve yüksek kaliteli body-fitted mesh"]:::partly
  C06["C06 Goal-oriented h/p adaptivity ve field transfer"]:::partly
  C08["C08 Mesh ve sonuç export determinism"]:::partly
  M02["M02 Metal hardening ve anisotropic yield"]:::partly
  M03["M03 Finite-strain elastic/hyperelastic families"]:::partly
  M04["M04 Time-dependent plastic, viscoelastic ve creep"]:::done
  M06["M06 Material data catalog, temperature ve provenance"]:::partly
  F01["F01 Stress measures, failure criteria and reserve factors"]:::partly
  F02["F02 Stress concentrations, notch and structural assessment"]:::partly
  F03["F03 Uniaxial fatigue and variable amplitude life"]:::partly
  F05["F05 Fracture energy, SIF and mixed-mode"]:::partly
  H01["H01 Thermal operators and temperature-dependent materials"]:::partly
  L01["L01 Lamina/laminate tensor ve ABD"]:::done
  L02["L02 Shear-deformable, thick laminate ve solid-shell"]:::partly
  M07["M07 Parameter identification ve blind data validation"]:::partly
  S03["S03 General-mesh AMG ve matrix-free MVP"]:::partly
  S04["S04 Nonlinear Newton, line search ve continuation"]:::partly
  M05["M05 Finite-strain inelastic & regularized damage"]:::partly
  S05["S05 Sparse spectral solver ve mod kümeleri"]:::done
  T02["T02 Nonlinear static ve yük geçmişi entegrasyonu"]:::partly
  H02["H02 Thermal stress and prestress transfer"]:::partly
  T05["T05 Buckling and prestressed equilibrium"]:::partly
  T06["T06 Postbuckling, geometric defects and limit load"]:::partly
  classDef done fill:#1f6f4a,color:#ffffff,stroke:#1f6f4a
  classDef partly fill:#d9e8df,color:#1a1a1a,stroke:#1f6f4a
  classDef none fill:#ffffff,color:#1a1a1a,stroke:#8a8a8a,stroke-dasharray:4 3
```

### G3

```mermaid
flowchart LR
  C01 --> C07
  C02 --> C07
  T05 --> D01
  S05 --> D01
  C03 --> D01
  C04 --> D01
  D01 --> D02
  C07 --> D02
  D01 --> D03
  D01 --> D05
  C03 --> D05
  D01 --> D06
  M07 --> D06
  V04 --> D06
  F03 --> F04
  D03 --> F04
  F03 --> F06
  F05 --> F06
  M05 --> F07
  F02 --> F07
  F05 --> F07
  L01 --> L03
  F05 --> L03
  F07 --> L03
  L02 --> L04
  M05 --> L04
  F01 --> L04
  L03 --> L05
  F03 --> L05
  F04 --> L05
  M06 --> L05
  C02 --> M08
  M01 --> M08
  M06 --> M08
  S03 --> M08
  S03 --> S06
  S05 --> S06
  V02 --> S06
  S04 --> S07
  C01 --> S07
  T01 --> T03
  S04 --> T03
  C07 --> T03
  T03 --> D04
  S04 --> D04
  D01 --> D04
  T01 --> T04
  T03 --> T04
  C07 --> T04
  T02 --> T07
  T04 --> T07
  F01 --> T07
  F03 --> T07
  V03 --> V05
  C06 --> V05
  S01 --> V05
  V04 --> V06
  M07 --> V06
  C01["C01 Ortak model, field ve operatör sözleşmesi"]:::partly
  V02["V02 Preregistration and benchmark manifest"]:::partly
  C02["C02 Element assembly, integration ve invariants"]:::done
  C03["C03 Beam, bar ve axisymmetric elemanlar"]:::none
  M01["M01 Constitutive protocol, history ve tangent"]:::done
  S01["S01 Solver contract, matrix class ve residual"]:::partly
  T01["T01 Tek modelden doğrusal parça ve yük durumları"]:::partly
  V03["V03 Independent solver adapter and reproducible runs"]:::partly
  V04["V04 Experimental data acquisition and calibration protocol"]:::partly
  C04["C04 Plaka/kabuk ve solid-shell eleman kalitesi"]:::partly
  C06["C06 Goal-oriented h/p adaptivity ve field transfer"]:::partly
  M06["M06 Material data catalog, temperature ve provenance"]:::partly
  F01["F01 Stress measures, failure criteria and reserve factors"]:::partly
  F02["F02 Stress concentrations, notch and structural assessment"]:::partly
  F03["F03 Uniaxial fatigue and variable amplitude life"]:::partly
  F05["F05 Fracture energy, SIF and mixed-mode"]:::partly
  L01["L01 Lamina/laminate tensor ve ABD"]:::done
  L02["L02 Shear-deformable, thick laminate ve solid-shell"]:::partly
  M07["M07 Parameter identification ve blind data validation"]:::partly
  S03["S03 General-mesh AMG ve matrix-free MVP"]:::partly
  S04["S04 Nonlinear Newton, line search ve continuation"]:::partly
  M05["M05 Finite-strain inelastic & regularized damage"]:::partly
  S05["S05 Sparse spectral solver ve mod kümeleri"]:::done
  T02["T02 Nonlinear static ve yük geçmişi entegrasyonu"]:::partly
  T05["T05 Buckling and prestressed equilibrium"]:::partly
  C07["C07 Assembly ve interface sanal iş korunumu"]:::partly
  D01["D01 Shared modal/FRF on beam shell solid and prestress"]:::partly
  D02["D02 Craig–Bampton, Guyan and component mode synthesis"]:::none
  D03["D03 Random vibration, shock and multi-support excitation"]:::done
  D05["D05 Rotor and rotating structures extension"]:::done
  D06["D06 Experimental modal analysis and model updating"]:::partly
  F04["F04 Multiaxial and spectral fatigue"]:::done
  F06["F06 Fatigue crack growth and residual life"]:::partly
  F07["F07 Damage evolution and component failure"]:::partly
  L03["L03 Ply failure, progressive damage, delamination"]:::partly
  L04["L04 Sandwich core mechanics ve face wrinkling"]:::partly
  L05["L05 Composite fatigue and stiffness degradation"]:::none
  M08["M08 RVE ve homogenization genişletme"]:::partly
  S06["S06 DOF scaling ve multi-backend performance"]:::partly
  S07["S07 Checkpoint ve discrete-adjoint memory"]:::partly
  T03["T03 Contact mechanics production integration"]:::partly
  D04["D04 Time integration, nonlinear vibration and contact dynamics"]:::partly
  T04["T04 Mechanical connections: bolts, pins, ties, springs"]:::partly
  T07["T07 Fatigue/strength/post-processing links to accepted state"]:::partly
  V05["V05 Error budgets and engineering reporting"]:::partly
  V06["V06 UQ, sensitivity and calibration bridge"]:::partly
  classDef done fill:#1f6f4a,color:#ffffff,stroke:#1f6f4a
  classDef partly fill:#d9e8df,color:#1a1a1a,stroke:#1f6f4a
  classDef none fill:#ffffff,color:#1a1a1a,stroke:#8a8a8a,stroke-dasharray:4 3
```

### G4

```mermaid
flowchart LR
  C02 --> A01
  S05 --> A01
  C05 --> A01
  A01 --> A02
  S02 --> A02
  A01 --> A03
  A02 --> A03
  A01 --> A04
  C07 --> A04
  D01 --> A04
  A03 --> A05
  A04 --> A05
  D01 --> E01
  S05 --> E01
  E01 --> E02
  E01 --> E03
  C07 --> E03
  E03 --> E04
  D02 --> E04
  T05 --> E04
  E02 --> E05
  E03 --> E05
  D02 --> E05
  E02 --> E06
  E04 --> E06
  D04 --> E06
  H01 --> H03
  C05 --> H03
  H02 --> H04
  M04 --> H04
  S04 --> H04
  C07 --> H04
  C07 --> H05
  T03 --> H05
  D04 --> H05
  H01 --> H05
  L02 --> L06
  D01 --> L06
  H02 --> L06
  C02["C02 Element assembly, integration ve invariants"]:::done
  S02["S02 Robust Krylov ve preconditioner"]:::partly
  C05["C05 Graded ve yüksek kaliteli body-fitted mesh"]:::partly
  M04["M04 Time-dependent plastic, viscoelastic ve creep"]:::done
  H01["H01 Thermal operators and temperature-dependent materials"]:::partly
  L02["L02 Shear-deformable, thick laminate ve solid-shell"]:::partly
  S04["S04 Nonlinear Newton, line search ve continuation"]:::partly
  S05["S05 Sparse spectral solver ve mod kümeleri"]:::done
  H02["H02 Thermal stress and prestress transfer"]:::partly
  T05["T05 Buckling and prestressed equilibrium"]:::partly
  C07["C07 Assembly ve interface sanal iş korunumu"]:::partly
  D01["D01 Shared modal/FRF on beam shell solid and prestress"]:::partly
  D02["D02 Craig–Bampton, Guyan and component mode synthesis"]:::none
  T03["T03 Contact mechanics production integration"]:::partly
  D04["D04 Time integration, nonlinear vibration and contact dynamics"]:::partly
  A01["A01 Acoustic scalar FE and cavity modes"]:::none
  A02["A02 Acoustic impedance, absorption and damping"]:::none
  A03["A03 Exterior radiation and PML"]:::none
  A04["A04 Two-way vibroacoustic coupling"]:::none
  A05["A05 Transmission loss, sound power and vibroacoustic outputs"]:::none
  E01["E01 Typical section: plunge/pitch and steady aerodynamics"]:::none
  E02["E02 Unsteady typical section and flutter"]:::none
  E03["E03 Lifting-line/strip and VLM steady aero"]:::none
  E04["E04 Static aeroelastic wing and divergence"]:::none
  E05["E05 DLM or rational unsteady lifting-surface coupling"]:::none
  E06["E06 Gust response and aeroelastic time domain"]:::none
  H03["H03 Surface radiation and thermal network"]:::partly
  H04["H04 Two-way thermomechanical and dissipation coupling"]:::partly
  H05["H05 Fluid-structure coupling pilot"]:::none
  L06["L06 Layup, thermal prestress and modal coupling"]:::partly
  classDef done fill:#1f6f4a,color:#ffffff,stroke:#1f6f4a
  classDef partly fill:#d9e8df,color:#1a1a1a,stroke:#1f6f4a
  classDef none fill:#ffffff,color:#1a1a1a,stroke:#8a8a8a,stroke-dasharray:4 3
```

### G5 ve G6

```mermaid
flowchart LR
  A05 --> A06
  S07 --> A06
  D01 --> D07
  D02 --> D07
  D03 --> D07
  S07 --> D07
  H02 --> H06
  H04 --> H06
  F03 --> H06
  S07 --> H06
  C01 --> O01
  S07 --> O01
  V02 --> O01
  E04 --> E07
  E05 --> E07
  L06 --> E07
  O01 --> E07
  O01 --> O02
  C05 --> O02
  M06 --> O02
  O01 --> O03
  C06 --> O03
  C08 --> O03
  O01 --> O04
  T06 --> O04
  T07 --> O04
  F04 --> O04
  O01 --> O05
  D07 --> O05
  A06 --> O05
  H06 --> O05
  O01 --> O06
  M07 --> O06
  V06 --> O06
  O01 --> O07
  O03 --> O07
  V03 --> V07
  V05 --> V07
  O07 --> V07
  V07 --> V08
  O04 --> V08
  O05 --> V08
  O06 --> V08
  E07 --> V08
  L05 --> V08
  C01["C01 Ortak model, field ve operatör sözleşmesi"]:::partly
  V02["V02 Preregistration and benchmark manifest"]:::partly
  V03["V03 Independent solver adapter and reproducible runs"]:::partly
  C05["C05 Graded ve yüksek kaliteli body-fitted mesh"]:::partly
  C06["C06 Goal-oriented h/p adaptivity ve field transfer"]:::partly
  C08["C08 Mesh ve sonuç export determinism"]:::partly
  M06["M06 Material data catalog, temperature ve provenance"]:::partly
  F03["F03 Uniaxial fatigue and variable amplitude life"]:::partly
  M07["M07 Parameter identification ve blind data validation"]:::partly
  H02["H02 Thermal stress and prestress transfer"]:::partly
  T06["T06 Postbuckling, geometric defects and limit load"]:::partly
  D01["D01 Shared modal/FRF on beam shell solid and prestress"]:::partly
  D02["D02 Craig–Bampton, Guyan and component mode synthesis"]:::none
  D03["D03 Random vibration, shock and multi-support excitation"]:::done
  F04["F04 Multiaxial and spectral fatigue"]:::done
  L05["L05 Composite fatigue and stiffness degradation"]:::none
  S07["S07 Checkpoint ve discrete-adjoint memory"]:::partly
  T07["T07 Fatigue/strength/post-processing links to accepted state"]:::partly
  V05["V05 Error budgets and engineering reporting"]:::partly
  V06["V06 UQ, sensitivity and calibration bridge"]:::partly
  A05["A05 Transmission loss, sound power and vibroacoustic outputs"]:::none
  E04["E04 Static aeroelastic wing and divergence"]:::none
  E05["E05 DLM or rational unsteady lifting-surface coupling"]:::none
  H04["H04 Two-way thermomechanical and dissipation coupling"]:::partly
  L06["L06 Layup, thermal prestress and modal coupling"]:::partly
  A06["A06 Acoustic and vibroacoustic design responses"]:::none
  D07["D07 Generalized vibration responses for design"]:::done
  H06["H06 Thermal/FSI design response and thermal fatigue"]:::partly
  O01["O01 Unified response and derivative contract"]:::partly
  E07["E07 Aeroelastic design and composite tailoring"]:::none
  O02["O02 Size, shape and multi-material design"]:::partly
  O03["O03 General mesh black-white topology and manufacturing"]:::partly
  O04["O04 Strength, buckling, fatigue and nonlinear limit responses"]:::partly
  O05["O05 Dynamic, acoustic and coupled design orchestration"]:::partly
  O06["O06 Robust, reliability and uncertainty-aware optimization"]:::partly
  O07["O07 Optimizer convergence, feasibility and independent evaluation"]:::partly
  V07["V07 Scientific claim and regression release audit"]:::done
  V08["V08 Integrated demonstrators and validation freeze"]:::none
  classDef done fill:#1f6f4a,color:#ffffff,stroke:#1f6f4a
  classDef partly fill:#d9e8df,color:#1a1a1a,stroke:#1f6f4a
  classDef none fill:#ffffff,color:#1a1a1a,stroke:#8a8a8a,stroke-dasharray:4 3
```

## İlk üç dilim

1. **C01 — Ortak model, field ve operatör sözleşmesi.** Izgara, genel ağ, kabuk ve dinamik aynı yapıyı dört ayrı biçimde anlatıyor; kiriş ve parça birleştirme eklenince her yeni hesap dört kez yazılacak.
   - İş: `fem/structure.py`: bilinmeyenlerin tanımı, `LinearStructure` protokolü, ızgara ve kabuk uyarlayıcıları, `check_structure`, model özeti ([ADR-002](adr/ADR-002_common_structure.md)).
   - Kabul: aynı braket ızgarada ve genel ağda aynı çağrılarla kurulup çözülür; var olan sonuçlar değişmez; uyumsuz model açık hatayla reddedilir.
2. **V02 — Preregistration and benchmark manifest.** Kıyasların girdisi, referansı ve ölçütü yalnız testlerin içinde yazılı; bir kıyas makineyle okunamıyor ve tek komutla koşulamıyor.
   - İş: `science/benchmarks/*.yaml` şeması ve denetimi, koşucu, sonuç dosyası; ilk beş durum yeni koddan önce ([ADR-003](adr/ADR-003_benchmark_manifests.md)).
   - Kabul: eksik birim, eksik referans, tür ile uyuşmayan kanıt düzeyi ve sonradan değişen bildirim yakalanır; başarısız koşu silinmez.
3. **C03 — Beam, bar ve axisymmetric elemanlar.** Çubuk, kiriş ve eksenel simetrik eleman yok: basınçlı kap ve çerçeve ancak üç boyutlu katıyla hesaplanabiliyor.
   - İş: `fem/frame.py` (çubuk, Euler–Bernoulli, Timoshenko, eğik kesit, dönme mafsalı) ve genel ağda eksenel simetri; ikisi de C01 protokolünü sağlar.
   - Kabul: kapalı biçimler, kalın silindir (Lamé), kayma kilitlenmesi taraması, r = 0; CalculiX ile aynı ağda.

Sonra planın sırasıyla C02, M01, S01, S02, T01, V03, V04 ve G1 değerlendirmesi; doğrusal olmayan işler (S04, T02) G1 değerlendirmesinden önce başlamaz.
