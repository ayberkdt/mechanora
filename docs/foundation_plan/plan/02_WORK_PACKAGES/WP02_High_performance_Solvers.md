# WP02 — High-performance Solvers & Numerical Linear Algebra

**Öncelik:** P0→P1 · **Görev sayısı:** 7

## Amaç ve kapsam
Mevcut PARDISO/SuperLU, GMG/AMG, eigen count ve autograd çözücüleriyle ortak sözleşme; büyük genel ağlar ve farklı operatör sınıfları.

## Matematiksel temel
Scaled residual ||Ax-b||/(||A||||x||+||b||), SPD vs symmetric indefinite vs nonsymmetric/complex. Newton: K_t Δu=-R; globalization; inexact forcing. Eigen residual ||Kφ−λMφ||, M-orthogonality. Scalability aynı QoI toleransında.

## Mevcut depo ile entegrasyon
solvers/, fem/mesh/iterative.py, execution/bench, optional PETSc/SLEPc adaptörleri; backends CI.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### S01 — Solver contract, matrix class ve residual
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** C01, V02

- **Teknik yaklaşım:** LinearOperator/assembled mode; solver metadata SPD/indefinite/complex, tolerance semantics, zero RHS, nullspace, preconditioner options, failure reason; exact direct reference.
- **Teslimat:** Unified SolveReport + adapters existing direct/iterative.
- **Doğrulama deneyi:** Manufactured SPD, saddle point, complex Helmholtz-like, singular matrix; matrix scaling and zero RHS.
- **Kabul ölçütü:** Backward error target 1e-10 direct/1e-8 iterative on conditioned examples; invalid method stops; no false success.
- **Sınır / ret:** Residual tek başına forward/QoI hatası garanti etmez.

### S02 — Robust Krylov ve preconditioner
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** S01, C02

- **Teknik yaklaşım:** PCG for SPD, MINRES symmetric indefinite, flexible GMRES/GMRES nonsymmetric, block Schur for u-p; reuse and memory controls; existing SciPy adapters.
- **Teslimat:** Matrix-type solver routing + documented preconditioning.
- **Doğrulama deneyi:** Poisson/elastic patch, mixed u-p, nonsym tangent, indefinite scalar; direct compare and iteration curves.
- **Kabul ölçütü:** QoI reference target 1e-6 relative for well-conditioned grid; solver rejects wrong class; restart budget logs.
- **Sınır / ret:** MINRES requires appropriate SPD preconditioner.

### S03 — General-mesh AMG ve matrix-free MVP
**Gate:** G2 · **Karmaşıklık:** XL · **Bağımlılık:** S01, S02, C02

- **Teknik yaklaşım:** Element batched gather/scatter, diagonal/near-nullspace basis, AMG coarse hierarchy, matrix-free JVP; CPU reference then optional GPU backend; coefficient contrasts and constraints.
- **Teslimat:** Matrix-free linear elasticity + AMG adapter, sparse/reference equivalence.
- **Doğrulama deneyi:** 3D heterogeneous bar 10k/100k; assembled vs matrix-free random vectors, rotations, constraint elimination.
- **Kabul ölçütü:** Scaled operator error ≤1e-10 float64; QoI within solver tolerance; report peak memory and timings vs assembled.
- **Sınır / ret:** GPU speedup not guaranteed; restricted materials/backend state explicitly.

### S04 — Nonlinear Newton, line search ve continuation
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** S01, S02, M01

- **Teknik yaklaşım:** Unified Newton/modified Newton/inexact Newton; line search, trust region pilot, arc-length predictor/corrector, state rollback and load step cutback.
- **Teslimat:** NonlinearSolver with step diagnostics and selected existing adapters.
- **Doğrulama deneyi:** Nonlinear scalar, hyperelastic bar, snap-through arch and path-dependent reversal; energy/residual; tangent consistency.
- **Kabul ölçütü:** Converged solution meets relative residual and displacement criteria; rollback after forced rejection; stable path tracked; singular cases flagged.
- **Sınır / ret:** Limit point branch selection not global proof of lowest collapse.

### S05 — Sparse spectral solver ve mod kümeleri
**Gate:** G2 · **Karmaşıklık:** L · **Bağımlılık:** S01, C02

- **Teknik yaklaşım:** Existing eigen_count, modes_in_band and QEP retained; block LOBPCG, shift-invert, optional SLEPc/JD, subspace validation; complex and rigid nullspace.
- **Teslimat:** Common SolverReport with complete-count flag and mass normalization.
- **Doğrulama deneyi:** Repeated/near repeated eigenvalues, free-free brick, prestress, QEP; compare dense eigenpairs, orthogonality.
- **Kabul ölçütü:** Residual ≤1e-8 and M-orthogonality ≤1e-8 on conditioned small systems; mode count validated where applicable; compare subspaces not labels.
- **Sınır / ret:** General nonsymmetric count may not be certified; do not claim completeness blindly.

### S06 — DOF scaling ve multi-backend performance
**Gate:** G3 · **Karmaşıklık:** XL · **Bağımlılık:** S03, S05, V02

- **Teknik yaklaşım:** 10³→10⁴→10⁵→10⁶ DOF sweep static and selected modes; optional MPI/distributed; setup/solve separate, CPU/GPU memory, thread and hardware record.
- **Teslimat:** Reproducible benchmark runner, CSV/JSON, cost-to-accuracy curves.
- **Doğrulama deneyi:** Heterogeneous SPD and ill-conditioned comparisons, no baseline cherry-picking; warm/cold starts separated.
- **Kabul ölçütü:** At least 10k and 100k demonstrated if feasible; 1M target with fixed budget and explicit blocked status if hardware limit; identical QoI tolerance.
- **Sınır / ret:** Do not extrapolate 1M without run. Large indefinite nonlinear separate.

### S07 — Checkpoint ve discrete-adjoint memory
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** S04, C01

- **Teknik yaklaşım:** Existing adjoints and checkpoint_every extend generic accepted-step history; VJP through solve, deterministic checkpoints/recomputation; active changes flagged.
- **Teslimat:** Gradient harness, restart artifacts, memory comparison.
- **Doğrulama deneyi:** Linear adjoint analytic, nonlinear smooth path Taylor tests; failed-step rollback, checkpoint vs full tape.
- **Kabul ölçütü:** Second-order Taylor residual smooth case until rounding; checkpoint and full tape gradients agree 1e-6 scaled target; state hashes match.
- **Sınır / ret:** Non-smooth state, changing step sequence and unstable branch not treated as smooth.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
