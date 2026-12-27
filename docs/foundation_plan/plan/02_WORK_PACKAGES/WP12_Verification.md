# WP12 — Verification, Validation, Data and Scientific Assurance

**Öncelik:** P0 continuous · **Görev sayısı:** 8

## Amaç ve kapsam
Always active. Maintain preregistration, strict xfail and evidence ledger, independent model verification, experimental validation and uncertainty communication.

## Matematiksel temel
Verification = equation/algorithm solved correctly; validation = model adequacy vs real data in specified domain. Error split discretization, algebraic, temporal, statistical, parameter and model-form. Independent reference and true experiment labeled. Coverage of claimed domain rather than number of tests.

## Mevcut depo ile entegrasyon
docs/foundations/prereg, docs/olcumler, docs/vv*, science/claims, tests/toporlogy, backend CI, YKN/Uncertis optional.

> Yöntemler hedef tasarımdır. Formülasyon ve kaynaklar uygulama öncesi yeniden doğrulanmalı; mevcut doğrulanmış yöntem bulunursa onu genişlet. Sayısal kabul eşikleri öneridir ve ilk koşudan önce benchmark koşuluna göre kaydedilmelidir.

## Kabul edilebilir iş dilimleri

### V01 — Baseline audit and capability reconciliation
**Gate:** G0 · **Karmaşıklık:** L · **Bağımlılık:** Yok

- **Teknik yaklaşım:** Snapshot HEAD, AGENTS, API, layers, risk map, registered claims, actual test outputs; map capability to existing files, old WP/DY/GA/RB IDs and status. Inventory third-party backends and resources.
- **Teslimat:** Machine-readable baseline capability matrix with code/test links and provenance; initial ADR list.
- **Doğrulama deneyi:** Sample 10 claims against code + test, baseline small suite/known failures; dependencies/tool status.
- **Kabul ölçütü:** Every proposed package has observed evidence and known gaps or UNKNOWN; no false upgrade; base hash recorded.
- **Sınır / ret:** Audit is not independent validation; full test suite may need budget.

### V02 — Preregistration and benchmark manifest
**Gate:** G0 · **Karmaşıklık:** M · **Bağımlılık:** V01

- **Teknik yaklaşım:** Create one benchmark schema including reference provenance, units, BC/material, mesh/time/tolerance, QoI/metric/ref, independence, falsifier, resource budget and expected stop.
- **Teslimat:** Reusable manifest template and first five reference cases before new code.
- **Doğrulama deneyi:** Schema safety, missing reference, inconsistent units, seed reproducibility, baseline hash mismatch.
- **Kabul ölçütü:** Every case has preregistered metric and evidence level; failed outcome retained; synthetic labeled.
- **Sınır / ret:** No retroactive threshold loosening; preregistering after prototype state disclosed.

### V03 — Independent solver adapter and reproducible runs
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** V02, C01

- **Teknik yaklaşım:** CCX existing, NGSolve/scikit-fem/FEniCSx optional; model mapping and versions; deck/export/input hash, independent formulation, result alignment, consistency of mass/BC/stress.
- **Teslimat:** One reference runner + comparison report for elastic case, later nonlinear/thermal/acoustic adapters.
- **Doğrulama deneyi:** Analytic model and matched deck; deliberate unit/BC mismatch detection; unavailable backend.
- **Kabul ölçütü:** Reference code executed or NOT_VERIFIED; compare same geometry/material/load, no shared kernel as independent; manifest includes raw outputs.
- **Sınır / ret:** Abaqus permission/license required; proprietary outputs redistributed only if allowed.

### V04 — Experimental data acquisition and calibration protocol
**Gate:** G1 · **Karmaşıklık:** L · **Bağımlılık:** V02

- **Teknik yaklaşım:** Select lawfully accessible public datasets: plate impact modal, laminate/open-hole, metal cyclic coupon, crack growth, sandwich bending, acoustic tube, aeroelastic benchmark. Record metadata, train/holdout split, uncertainty and access.
- **Teslimat:** Data manifest (not raw redistributed copyrighted datasets), one accessible validation candidate per relevant family or blocker.
- **Doğrulama deneyi:** Spot-check units/digitization, sample condition, repeat measurements, train/holdout leakage, missing data.
- **Kabul ölçütü:** Source/location/license and test conditions explicit; no invented measurement; source access denied recorded.
- **Sınır / ret:** Availability not guaranteed; synthetic test cannot be labeled experimental.

### V05 — Error budgets and engineering reporting
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** V03, C06, S01

- **Teknik yaklaşım:** Separate discretization, algebraic, timestep/truncation, measurement/model-form errors; GCI only where asymptotic behavior observed; goal uncertainty range; PASS/FAIL/UNVERIFIED with evidence level.
- **Teslimat:** Reusable error/report contract, convergence and sensitivity plot templates.
- **Doğrulama deneyi:** Three meshes non-asymptotic/oscillatory, zero true value, error interval crossing limit, source mismatch.
- **Kabul ölçütü:** Unknown contributions explicit; PASS only if applicable criterion and conservative error policy satisfied; estimate not certified bound.
- **Sınır / ret:** Do not add independent errors statistically unless independence justified.

### V06 — UQ, sensitivity and calibration bridge
**Gate:** G3 · **Karmaşıklık:** L · **Bağımlılık:** V04, M07

- **Teknik yaklaşım:** Input distributions/correlation from data, MC/LHS/Sobol where valid, uncertainty separation and confidence, surrogate validation, global/local sensitivity; optional Uncertis connector and common sample/result hash.
- **Teslimat:** One stochastic structure experiment and calibration pipeline with heldout model outputs.
- **Doğrulama deneyi:** Analytic propagation linear Gaussian, independent MC, sample count/seed convergence and correlated input validation.
- **Kabul ölçütü:** Mean/variance/quantile errors within preregistered CI; uncertainty assumptions, not just point estimates.
- **Sınır / ret:** Rare-event tails not certified by small samples; do not misuse Sobol with correlations.

### V07 — Scientific claim and regression release audit
**Gate:** G6 · **Karmaşıklık:** L · **Bağımlılık:** V03, V05, O07

- **Teknik yaklaşım:** YKN claim IDs, evidence scope, math source/read level, independent proof review for new theorem, risk matrix, API snapshot, pinned dependency and package smoke test, xfail inventory.
- **Teslimat:** Release evidence dashboard + repeatable clean environment and known limitations.
- **Doğrulama deneyi:** Run selected and full suites when resources permit, optional backend CI; compare baseline; deliberate failure and stale evidence.
- **Kabul ölçütü:** No unexplained regression; all acceptance tests with logs or explicit blocked state; capabilities updated by domain not blanket.
- **Sınır / ret:** No release/merge approval implied; tests not certification.

### V08 — Integrated demonstrators and validation freeze
**Gate:** G6 · **Karmaşıklık:** XL · **Bağımlılık:** V07, O04, O05, O06, E07, L05

- **Teknik yaklaşım:** Run six defined demos on frozen configs: single geometry model, staged load and design, independent cross-check, documented resource and data limits; report actual experimental comparisons where available.
- **Teslimat:** Six demo reports and reproducibility bundles, coverage matrix.
- **Doğrulama deneyi:** Re-run small reduced case in clean environment, independent comparison at selected QoIs, data holdout; archive failures.
- **Kabul ölçütü:** Each demo core gate satisfied or marked partial with blocked fields; separate simulation from experiment and from real safety.
- **Sınır / ret:** Demonstrator models are research prototypes, not certified design deliverables.

## Paket bitiş tanımı
- Gerekli public API ve desteklenen kombinasyonlarda CLI/Study örnekleri güncellenmiş olmalı.
- Preregistered testler, run log, referans kaynak, mevcut regresyonlar ve capability matrix güncel.
- Bağımsız kod, analitik benchmark ve fiziksel validasyon etiketleri ayrı. Kapsam/başarısızlık/NOT_VERIFIED alanları açık.
- Bir bağımlılık veya kabul ölçütü karşılanmadıysa paket PARTIAL: kapı açılmış sayılmaz.
