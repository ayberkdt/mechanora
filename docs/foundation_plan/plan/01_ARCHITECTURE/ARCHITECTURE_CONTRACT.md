# Ortak çekirdek ve API sözleşmesi

## Katmanlar (mevcut Python paket adını koru)
```text
configuration / execution (schema, analyse, Study, report)
optimization / optimizers (Response, DesignChain, adjoint)
physics (mevcut fem/ altında: structural, thermal, acoustic, aero)
elements / assembly & constraints (mevcut fem/mesh, boundary)
materials (constitutive, data, orientation)
core (geometry, mesh, units, DOF, fields)
solvers (linear, nonlinear, spectral, time, reduction)
science / evidence (ayrık metadata ve kayıt; fizik çekirdeğine bağımlılık eklemez)
```
Yapı kavramsaldır. Mevcut import sınırlarını bozan yeni klasörler kurmadan ADR ile önce karşılaştır.

| Ortak nesne/sözleşme | İçerik | Değişmezler |
|---|---|---|
| Model | Geometry, mesh, regions, material IDs, connections, BC, load cases | stable IDs, birim, frame, hash; fizik modüllerinde kopya yok |
| Field / DofMap | scalar/vector/rotation/pressure, node/element/quadrature konumu | ordering, type ve shape açık; mesh transfer izlenir |
| Operator | residual R, tangent/JVP, VJP, gerektiğinde M, C, K | işaret/ünite, linearization point, symmetric/indefinite flags |
| State | committed, trial, checkpoint; integrasyon noktası geçmişi | başarısız solve sonrası bitwise/ölçülebilir rollback; thread safe |
| Response | value, units, validity, uncertainty, derivative capability | returned design ve model hash; PASS/FAIL/UNVERIFIED |
| SolveReport | convergence, residual, energy, iterations, stop reason, warnings, timing | solver success != physics validity; warm start ayrı |
| InterfaceMap | kaynak/hedef DOF, force/velocity veya traction/displacement transfer | sanal iş korunumu, eşlenik aktarım, mesh mismatch kontrollü |
| Evidence | claim, source, test, model/version, metric, limitation | referans sonucu ayrı; xfail/NOT_VERIFIED korunur |

## Matematiksel konvansiyonlar
- Small strain: eps = sym(grad u); gerilme: Cauchy; tensile positive. Engineering shear vs tensor shear açık; Voigt sırası tek kaynak.
- Finite strain: F = I + Grad u, J = det F. W(F) ve P = dW/dF, K = dR/du; seçilen iş-konjuge çift belgelenir; J <= 0 açık hata/step reject.
- Statik: R(u, z, t) = f_int - f_ext = 0. State z önce trial, yalnız kabul adımında commit. Follower load açıksa yük tanjantı dahil.
- Dinamik: M a + C v + f_int(u,z) = f_ext; harmonik konvansiyon exp(i omega t), D = K + i omega C - omega² M. Histeretik sönüm ayrı kompleks model; zaman alanına nedensel realizasyon olmadan geçirme.
- Özdeğer: K phi = lambda M phi; lambda = omega². Hz = omega/(2 pi); kompleks köklerde stabilite time convention'a göre. Tekrarlı modlar subspace olarak.
- Akustik: nabla²p + k²p = 0; yoğunluk sabit değilse katsayılı form. Acoustics convention ve outward normal test. PML/impedans passive kontrol. 
- Aeroelastik: modal q, generalised aerodynamic force Q; birimler ve dinamik basınç qbar = rho V²/2 ayrı isim. Reduced frequency k = omega b/V, b yarı-kord olarak açık.
- Duyarlılık: R(y,x)=0 → R_y y_x = -R_x; adjoint R_y^T psi = J_y^T (komplekste uygun conjugate/real derivative). dJ/dx = J_x - psi^T R_x. Non-smooth kısıtlarda aktif küme/tek taraf veya türev reddi.
- Enerji: elastic W, damping dissipation, external work, interface work ve dissipative plastic/damage terimleri ayrı.

## Konfigürasyon önerisi (taslak; hazır YAML olduğunu iddia etme)
```yaml
schema_version: "next-compatible"
model: {part: panel_geometry, mesh: panel_mesh, material_catalog: records}
analyses:
  - id: thermal
    type: steady_thermal
  - id: preloaded
    type: nonlinear_static
    imports: {temperature: thermal.temperature}
  - id: modes
    type: prestressed_modal
    imports: {state: preloaded.committed_state}
  - id: random
    type: multi_axis_random
    imports: {modes: modes}
checks:
  - {from: random, response: rms_acceleration, units: m/s^2}
```
Mevcut şema/CLI ile migration planı ve compatibility tests olmadan bu söz dizimini implement etme. Her analiz DAG; cycle, hash mismatch, wrong unit ve unsupported import reddi. İki yönlü solve DAG dışında açık CoupledProblem iterasyonuyla.

## Paralel çalışma ve performans
Deterministik küçük CPU reference her zaman çalışır. GPU/MPI/NEML/NGSolve/CCX opsiyonel. Solver switch fiziksel modeli değiştirmez. Thread oversubscription, float32 karışımı, global RNG, cached factorization ve mutable state testleri. Cache anahtarı topology + material/state tangent + constraint + dtype + backend + version.
