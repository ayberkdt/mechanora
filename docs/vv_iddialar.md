# Ana iddialar ve dayanakları (üretilmiş dosya; kaynak `src/toporlogy/configuration/claims.py`)

Hiçbir iddiada "doğrulandı" alanı yoktur. Durum, zincirden, eldeki kodun özetinden ve son onaylı koşudan her seferinde yeniden türetilir: kod ya da test değiştiyse `stale`, bir halka eksikse ya da test geçmediyse `incomplete`, ikisi de yoksa `grounded`. Yalnız sonuncusu VERIFIED diye yazılır ve yalnız iddianın kapsamı içinde geçerlidir. Yeniden üretim: `python -m toporlogy.configuration.claims --write docs`.

Son onaylı koşu: yok.

| İddia | Durum | Ölçülen | Kanıtın türü |
|:---|:---|:---|:---|
| [`mesh_elements`](#mesh_elements) | NOT VERIFIED | 1.7e-14; 1.902 | external_solver, mms |
| [`linear_buckling`](#linear_buckling) | NOT VERIFIED | 1.007; 0.9975 | analytic |
| [`history_newton`](#history_newton) | NOT VERIFIED | 1.5e-9; 2.4e-10; 9e-13; 2.9e-12 | internal_oracle, gradient, analytic |
| [`mesh_factorisation`](#mesh_factorisation) | NOT VERIFIED | 5.4e-13; 5.0e-14; 1.7e-14 | external_solver, internal_oracle |
| [`chaboche_update`](#chaboche_update) | NOT VERIFIED | 3.2e-13; 5.6e-9 | external_solver, gradient |
| [`finite_j2`](#finite_j2) | NOT VERIFIED | 2.2e-13; 1.1e-12; 3.9e-9; 1.6e-12 | analytic, gradient |
| [`ellipticity_limits`](#ellipticity_limits) | NOT VERIFIED | 4.7e-7; 3.6e-7; 2.109 | analytic, published |
| [`phase_field_energy`](#phase_field_energy) | NOT VERIFIED | 2.60e-3; 1.95e-3; 1.3e-10 | analytic, gradient |
| [`delamination_dcb`](#delamination_dcb) | NOT VERIFIED | 2.22e-3; 2.97e-5 | analytic |
| [`open_hole_strength`](#open_hole_strength) | NOT VERIFIED | +0.3 %; −1.2 %; 2.1e-14 | experimental, internal_oracle |
| [`larc04`](#larc04) | NOT VERIFIED | 4.4e-16; 1.0e-11; 7.097 | analytic, published |
| [`creep_gradient`](#creep_gradient) | NOT VERIFIED | 7.1e-11; 5.9e-16; 1.3e-2 | gradient, internal_oracle |

## mesh_elements

The displacement elements of the general mesh have the stiffness, the loads and the solution of an independent finite element code, and the plane ones converge at the rates of their degree.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.fem.mesh.problem; no confirmed run of toporlogy.fem.mesh.reference; no confirmed run of toporlogy.fem.mesh.assembly; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[T3]; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[T6]; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[T4]; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[T10]; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[Q4]; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[Q9]; no result of tests/toporlogy/test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution[H8]; no result of tests/toporlogy/test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh[Q4]; no result of tests/toporlogy/test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh[T3]; no result of tests/toporlogy/test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh[Q9]; no result of tests/toporlogy/test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh[T6]

- **Denklem:** find u with integral(eps(v) : D : eps(u)) = integral(v . b); error of order k + 1 in the displacement and k in energy (`docs/olcumler/fem_genel_onkayit.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** small strains, linear elasticity; straight edges; corners moved by up to 0.2 of a cell
- **Kod:** `toporlogy.fem.mesh.problem:ElasticProblem`, `toporlogy.fem.mesh.reference:get`, `toporlogy.fem.mesh.assembly`
- **Gösterildiği yer:** Q4, Q9, T3, T6, H8, T4, T10 with a smooth solution
- **Göstermediği:** The rates of the solid elements are in the slow suite; T4 and T10 missed their registered limit on the coarse series and met it one refinement later. Elements of low order lock in bending and near incompressibility.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution` (7 durum) | external_solver | stiffness, load and displacement against scikit-fem on the same distorted mesh, worst relative difference | 1.7e-14 | `docs/olcumler/fem_genel.md` |
| `test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh` (4 durum) | mms | order of the displacement error on distorted meshes; the lowest one, T3 (theory: 2) | 1.902 | `docs/olcumler/fem_genel.md` |

## linear_buckling

The lowest eigenvalue of the linear buckling analysis converges to Euler's load of a slender column.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.fem.buckling; no result of tests/toporlogy/test_buckling.py::test_euler_column_2d_converges; no result of tests/toporlogy/test_buckling.py::test_euler_column_3d_h8im

- **Denklem:** (K - lambda G(sigma)) phi = 0; P = pi^2 E I / (4 L^2) for a clamped-free column (`docs/literatur_2026-11-21.md`)
- **Kaynak:** R. D. Cook, D. S. Malkus, M. E. Plesha, R. J. Witt (2002), no record; F. Ferrari, O. Sigmund (2019), no record
- **Kabuller:** linear elastic prebuckling state; perfect geometry and loads
- **Kod:** `toporlogy.fem.buckling:LinearBuckling`
- **Gösterildiği yer:** slenderness 40 (2-D) and a square section (3-D), regular grids
- **Göstermediği:** The eigenvalue is not the load at which a real part collapses: imperfections, plasticity and the path after buckling are not in it.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_buckling.py::test_euler_column_2d_converges` | analytic | critical load over Euler's load, eight elements across the section | 1.007 | `docs/literatur_2026-11-21.md` |
| `test_buckling.py::test_euler_column_3d_h8im` | analytic | critical load over Euler's load, elements with incompatible modes | 0.9975 | `README.md` |

## history_newton

The step of the nonlinear history solver reaches equilibrium with a consistent tangent, and the state it finds does not depend on the start of the iteration.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.fem.mesh.history; no confirmed run of toporlogy.solvers.newton; no confirmed run of toporlogy.fem.mesh.kernels; no result of tests/toporlogy/test_history_newton.py::test_hn4_the_state_does_not_depend_on_the_start[J2]; no result of tests/toporlogy/test_history_newton.py::test_hn4_the_state_does_not_depend_on_the_start[Chaboche]; no result of tests/toporlogy/test_history_newton.py::test_hn4_the_state_does_not_depend_on_the_start[finite J2]; no result of tests/toporlogy/test_history_newton.py::test_hn10_tangent_check; no result of tests/toporlogy/test_history_newton.py::test_hn13_energy_balance; no result of tests/toporlogy/test_fea_finite_history.py::test_A04_affine_patch

- **Denklem:** r(u) = f_int(u, state) - f = 0, K = dr/du; correction K du = -r with a line search on the residual (`docs/foundations/prereg/SE3_history_newton.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** quasi-static; the material law returns its consistent tangent
- **Kod:** `toporlogy.fem.mesh.history:HistoryProblem`, `toporlogy.solvers.newton`, `toporlogy.fem.mesh.kernels`
- **Gösterildiği yer:** small-strain and finite-strain laws on H8, T10, Q4, T6 and T3 meshes up to the peak of the load
- **Göstermediği:** No path following past a limit load, no contact inside this step, no inertia.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_history_newton.py::test_hn4_the_state_does_not_depend_on_the_start` (3 durum) | internal_oracle | displacement and stress of two starts of the iteration, worst relative difference | 1.5e-9 | `docs/foundations/prereg/SE3_history_newton.md` |
| `test_history_newton.py::test_hn10_tangent_check` | gradient | assembled tangent against differences of the force, best step | 2.4e-10 | `docs/foundations/prereg/SE3_history_newton.md` |
| `test_history_newton.py::test_hn13_energy_balance` | analytic | virtual work of the end state, relative | 9e-13 | `docs/foundations/prereg/SE3_history_newton.md` |
| `test_fea_finite_history.py::test_A04_affine_patch` | analytic | stress in distorted patches under an affine map, finite strain, relative | 2.9e-12 | `docs/foundations/prereg/ASM_FEA_finite_history.md` |

## mesh_factorisation

The own factorisation with nested dissection returns the solution of SuperLU for symmetric and unsymmetric matrices of general meshes.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.solvers.supernodal; no confirmed run of toporlogy.solvers.ordering; no confirmed run of toporlogy.fem.mesh.linear; no result of tests/toporlogy/test_mesh_factorization.py::test_fa3_cholesky[H8]; no result of tests/toporlogy/test_mesh_factorization.py::test_fa3_cholesky[T10]; no result of tests/toporlogy/test_mesh_factorization.py::test_fa3_cholesky[Q9]; no result of tests/toporlogy/test_mesh_factorization.py::test_fa3_cholesky[T4]; no result of tests/toporlogy/test_mesh_factorization.py::test_fa5_tangent_that_is_not_symmetric; no result of tests/toporlogy/test_mesh_factorization.py::test_fa12_history_problem[J2 H8]; no result of tests/toporlogy/test_mesh_factorization.py::test_fa12_history_problem[finite J2 H8]; no result of tests/toporlogy/test_mesh_factorization.py::test_fa12_history_problem[Drucker-Prager H8]

- **Denklem:** P K P^T = L L^T, or L U with row exchanges inside a block; separators from the graph of the nodes (`docs/foundations/prereg/SE2_mesh_factorization.md`)
- **Kaynak:** A. George (1973), not read: idea of the ordering
- **Kabuller:** the pattern of the matrix is that of a mesh; exchanges inside a block are enough, otherwise SuperLU takes over
- **Kod:** `toporlogy.solvers.supernodal`, `toporlogy.solvers.ordering:mesh_dissection`, `toporlogy.fem.mesh.linear:Factorization`
- **Gösterildiği yer:** real float64 matrices of 2 000 to 250 000 unknowns, one process
- **Göstermediği:** PARDISO was not at hand for a comparison. Speed is recorded in SE4_bench.md for bars; a compact body fills more.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_factorization.py::test_fa3_cholesky` (4 durum) | external_solver | solution against SuperLU, worst relative difference | 5.4e-13 | `docs/foundations/prereg/SE2_mesh_factorization.md` |
| `test_mesh_factorization.py::test_fa5_tangent_that_is_not_symmetric` | external_solver | Drucker-Prager tangent, solution against SuperLU | 5.0e-14 | `docs/foundations/prereg/SE2_mesh_factorization.md` |
| `test_mesh_factorization.py::test_fa12_history_problem` (3 durum) | internal_oracle | whole histories with both solvers, worst relative difference | 1.7e-14 | `docs/foundations/prereg/SE2_mesh_factorization.md` |

## chaboche_update

The implicit update of the Chaboche law solves the backward Euler equations of the law and returns their derivative.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.core.cyclic_plasticity; no result of tests/toporlogy/test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress[Chaboche: monotonic]; no result of tests/toporlogy/test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress[Chaboche: cyclic]; no result of tests/toporlogy/test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress[Chaboche: non-proportional]; no result of tests/toporlogy/test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress[Chaboche: tension and torsion out of phase]; no result of tests/toporlogy/test_conformance.py::test_cf1_law_conforms[Chaboche]

- **Denklem:** X_i' = 2/3 C_i e_p' - gamma_i X_i p', R = Q (1 - exp(-b p)), |s - X|_vM = sigma_y + R (`docs/foundations/prereg/ASM_C1C2_cyclic_hill.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** small strains, additive split; the hardening rules are the textbook forms; no primary text was read; constant temperature
- **Kod:** `toporlogy.core.cyclic_plasticity:Chaboche`
- **Gösterildiği yer:** strains to 2 %, proportional and non-proportional paths, up to several backstresses
- **Göstermediği:** No comparison with cyclic tests of a metal: ratcheting and mean-stress relaxation are not validated.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress` (4 durum) | external_solver | stress in every step against NEML 1.5.4, worst relative difference | 3.2e-13 | `docs/foundations/prereg/SB4_neml.md` |
| `test_conformance.py::test_cf1_law_conforms` (1 durum) | gradient | sixteen checks of the law; tangent against differences, worst law of 32 | 5.6e-9 | `docs/foundations/prereg/SB1_conformance.md` |

## finite_j2

The finite-strain J2 update satisfies the multiplicative flow equations with the exponential map, keeps plastic volume and turns with the body.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.core.finite_plasticity; no confirmed run of toporlogy.core.spectral; no result of tests/toporlogy/test_finite_plasticity.py::test_F02_uniaxial_load_unload_closed_form; no result of tests/toporlogy/test_finite_plasticity.py::test_F05_F06_det_fp_and_full_residual_all_histories; no result of tests/toporlogy/test_finite_plasticity.py::test_F07_tangent_vs_central_fd; no result of tests/toporlogy/test_finite_plasticity.py::test_F04_objectivity_superposed_rotation

- **Denklem:** F = F_e F_p, tau = dW/d(ln V_e), F_p(n+1) = exp(dp N) F_p(n), |dev tau|_vM = sigma_y(p) (`docs/foundations/prereg/ASM_F1_finite_j2.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** isotropic Hencky energy, no plastic spin; isotropic hardening; textbooks named in the record were not read
- **Kod:** `toporlogy.core.finite_plasticity:FiniteJ2Hencky`, `toporlogy.core.spectral`
- **Gösterildiği yer:** material point and homogeneous patches, linear and Voce hardening
- **Göstermediği:** No published finite-strain benchmark, no kinematic hardening, no localisation, no comparison with tests.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_finite_plasticity.py::test_F02_uniaxial_load_unload_closed_form` | analytic | axial stress of loading and unloading against the closed form, over the yield stress | 2.2e-13 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_finite_plasticity.py::test_F05_F06_det_fp_and_full_residual_all_histories` | analytic | stress against the full equations written independently, relative | 1.1e-12 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_finite_plasticity.py::test_F07_tangent_vs_central_fd` | gradient | tangent against differences, worst case (repeated eigenvalues) | 3.9e-9 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |
| `test_finite_plasticity.py::test_F04_objectivity_superposed_rotation` | analytic | stress of the turned body, relative | 1.6e-12 | `docs/foundations/prereg/ASM_F1_finite_j2.md` |

## ellipticity_limits

The stretch at which a hyperelastic law loses strong ellipticity is found where the closed forms put it.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.core.validity; no confirmed run of toporlogy.core.hyperelastic; no result of tests/toporlogy/test_validity.py::test_vd1_uniform_expansion_exact[MooneyRivlin]; no result of tests/toporlogy/test_validity.py::test_vd1_uniform_expansion_exact[MooneyRivlin C01]; no result of tests/toporlogy/test_validity.py::test_vd1_uniform_expansion_exact[Gent]; no result of tests/toporlogy/test_validity.py::test_vd1_uniform_expansion_exact[ArrudaBoyce]; no result of tests/toporlogy/test_validity.py::test_vd1_uniform_expansion_exact[Ogden]; no result of tests/toporlogy/test_validity.py::test_vd1_uniform_expansion_exact[FiniteJ2Hencky]; no result of tests/toporlogy/test_validity.py::test_vd2_saint_venant_kirchhoff_exact; no result of tests/toporlogy/test_validity.py::test_vd4_other_exponents_lose_ellipticity[0.5]; no result of tests/toporlogy/test_validity.py::test_vd4_other_exponents_lose_ellipticity[1.0]; no result of tests/toporlogy/test_validity.py::test_vd4_other_exponents_lose_ellipticity[1.4]; no result of tests/toporlogy/test_validity.py::test_vd4_other_exponents_lose_ellipticity[-1.0]; no result of tests/toporlogy/test_validity.py::test_vd4_other_exponents_lose_ellipticity[-2.0]; no result of tests/toporlogy/test_validity.py::test_vd4_other_exponents_lose_ellipticity[-2.9]

- **Denklem:** min over |m| = |n| = 1 of (m x n) : dP/dF : (m x n) = 0; Ogden terms are polyconvex for alpha >= 3/2 or alpha <= -3 (`docs/foundations/prereg/SB2_validity.md`)
- **Kaynak:** S. Hartmann, P. Neff (2003), abstract only: convexity of powers of the invariants; J. M. Ball (1977), not read: polyconvexity
- **Kabuller:** the energy is smooth; seven one-parameter deformations, not every deformation
- **Kod:** `toporlogy.core.validity:ellipticity_range`, `toporlogy.core.hyperelastic`
- **Gösterildiği yer:** stretches of 0.1 to 8, shear to 6
- **Göstermediği:** Ellipticity is a property of the law. A part can buckle or a crack can grow long before it is lost.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_validity.py::test_vd1_uniform_expansion_exact` (6 durum) | analytic | loss under uniform expansion against the closed form, worst law, relative | 4.7e-7 | `docs/foundations/prereg/SB2_validity.md` |
| `test_validity.py::test_vd2_saint_venant_kirchhoff_exact` | analytic | loss of the Saint-Venant-Kirchhoff law under uniform compression and uniaxial strain | 3.6e-7 | `docs/foundations/prereg/SB2_validity.md` |
| `test_validity.py::test_vd4_other_exponents_lose_ellipticity` (6 durum) | published | Ogden exponents outside the polyconvex range; predicted stretch met, for example | 2.109 | `docs/foundations/prereg/SB2_validity.md` |

## phase_field_energy

The phase-field model of a crack dissipates the given fracture energy, and its residuals and tangents are derivatives of one energy.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.fem.mesh.phase_field; no confirmed run of toporlogy.core.phase_field; no result of tests/toporlogy/test_phase_field.py::test_PF02_at2_profile_and_surface_energy; no result of tests/toporlogy/test_phase_field.py::test_PF03_at1_profile_and_initiation_thresholds; no result of tests/toporlogy/test_phase_field.py::test_PF06_residual_and_tangent_consistency

- **Denklem:** integral(g(d) psi+ + psi- + Gc / c_w (w(d) / l + l |grad d|^2)), AT1: w = d, c_w = 8/3; AT2: w = d^2, c_w = 2 (`docs/foundations/prereg/ASM_P1_phase_field.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** small strains, linear elastic bulk; spectral split of the energy; damage never heals; sources named in the record were not read
- **Kod:** `toporlogy.fem.mesh.phase_field:PhaseFieldProblem`, `toporlogy.core.phase_field`
- **Gösterildiği yer:** one-dimensional profiles, homogeneous bodies and a small plane problem on Q4, T3, H8 and T4
- **Göstermediği:** No structural benchmark: neither a crack path nor a peak load of a notched part was compared with anything.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_phase_field.py::test_PF02_at2_profile_and_surface_energy` | analytic | AT2: error of the fracture energy with four elements per length | 2.60e-3 | `docs/foundations/prereg/ASM_P1_phase_field.md` |
| `test_phase_field.py::test_PF03_at1_profile_and_initiation_thresholds` | analytic | AT1: the same | 1.95e-3 | `docs/foundations/prereg/ASM_P1_phase_field.md` |
| `test_phase_field.py::test_PF06_residual_and_tangent_consistency` | gradient | residuals and tangent blocks against differences, worst of sixteen cases | 1.3e-10 | `docs/foundations/prereg/ASM_P1_phase_field.md` |

## delamination_dcb

A cohesive layer reproduces linear elastic fracture mechanics while a delamination grows in a double cantilever beam.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.fem.mesh.delamination; no confirmed run of toporlogy.fem.mesh.interface; no confirmed run of toporlogy.core.cohesive; no result of tests/toporlogy/test_dcb_separation.py::test_DCL03_propagation_against_lefm; no result of tests/toporlogy/test_dcb_separation.py::test_DCL04_energy_with_exact_dissipation

- **Denklem:** traction = (1 - d) K jump, area under the curve = G_Ic; load from G(a) = G_Ic (`docs/foundations/prereg/ASM_Z3c_dcb_separation.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** pure opening, plane strain; the crack stays in its layer; the bilinear law; its sources were not read
- **Kod:** `toporlogy.fem.mesh.delamination`, `toporlogy.fem.mesh.interface`, `toporlogy.core.cohesive:CohesiveLaw`
- **Gösterildiği yer:** one specimen, medium mesh
- **Göstermediği:** No comparison with a tested specimen. The order of the peak loads under refinement is not settled (DCL05).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_dcb_separation.py::test_DCL03_propagation_against_lefm` | analytic | load against LEFM while the crack grows by 11 mm, worst relative difference | 2.22e-3 | `docs/foundations/prereg/ASM_Z3c_dcb_separation.md` |
| `test_dcb_separation.py::test_DCL04_energy_with_exact_dissipation` | analytic | work, stored energy and dissipation, relative imbalance | 2.97e-5 | `docs/foundations/prereg/ASM_Z3c_dcb_separation.md` |

## open_hole_strength

A straight cohesive crack with the fibre-breaking energy of the plies predicts the tensile strength of IM7/8552 laminates with holes of 6 to 25 mm to about 1 % of the mean of the tests, with no number adjusted.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.fem.mesh.open_hole; no result of tests/toporlogy/test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage; no result of tests/toporlogy/test_open_hole.py::test_vo4_smaller_holes_agree_as_well[6.35]; no result of tests/toporlogy/test_open_hole.py::test_vo4_smaller_holes_agree_as_well[12.7]; no result of tests/toporlogy/test_open_hole.py::test_oh2_condensed_solver_against_the_general_one

- **Denklem:** elastic strip, traction on the crack line falls linearly from the strength without a hole to zero; area = sum over plies of t_k cos(angle_k) G_fibre / h (`docs/foundations/prereg/SB5_measured_data.md`)
- **Kaynak:** P. P. Camanho, P. Maimí, C. G. Dávila (2007), parts read: Tables 1, 2, 3, 5, 7, 8 and Section 2.2; M. R. Wisnom, S. R. Hallett and others (2010), parts read: Table 1, one row, and the description of the tests
- **Kabuller:** one flat crack; plies do not separate or split; strength without a hole measured on the same laminate; energy of an inclined ply counted by the cosine (own argument)
- **Kod:** `toporlogy.fem.mesh.open_hole:OpenHole`, `toporlogy.fem.mesh.open_hole:layup_toughness`
- **Gösterildiği yer:** two quasi-isotropic laminates of thin plies, tension, width over diameter 5 to 6
- **Göstermediği:** Below 6 mm the prediction is too strong (9.5 % at 3.2 mm, a failed check). Thick plies, other lay-ups and compression were not tried.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage` | experimental | strength with a hole of 25.4 mm, difference to the mean of the tests in per cent | +0.3 % | `docs/foundations/prereg/SB5_measured_data.md` |
| `test_open_hole.py::test_vo4_smaller_holes_agree_as_well` (2 durum) | experimental | strength with holes of 6.35 and 12.7 mm, largest difference in per cent | −1.2 % | `docs/foundations/prereg/SB5_measured_data.md` |
| `test_open_hole.py::test_oh2_condensed_solver_against_the_general_one` | internal_oracle | condensed solver against the general interface elements, relative | 2.1e-14 | `docs/foundations/prereg/SB5_measured_data.md` |

## larc04

The LaRC04 criteria with linear shear are those of the source: uniaxial strengths, fracture plane and kink band.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.core.larc04; no result of tests/toporlogy/test_larc04.py::test_k01_uniaxial_strengths; no result of tests/toporlogy/test_larc04.py::test_k02b_plane_stress_search_vs_eq64_oracle; no result of tests/toporlogy/test_larc04.py::test_k08_parameters_and_refusals

- **Denklem:** six expressions of Table 6; fracture plane from the maximum of the Mohr-Coulomb index over the angle (`docs/foundations/prereg/ASM_K1c_larc04.md`)
- **Kaynak:** S. T. Pinho, C. G. Dávila, P. P. Camanho, L. Iannucci, P. Robinson (2005), parts read: Sections 3.1 to 4.2, Appendix, Table 6
- **Kabuller:** linear shear response; transversely isotropic ply
- **Kod:** `toporlogy.core.larc04:LaRC04LinearShear`
- **Gösterildiği yer:** a ply under in-plane and three-dimensional stress
- **Göstermediği:** The figures of the source were not compared; no failure envelope of a tested laminate was predicted.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_larc04.py::test_k01_uniaxial_strengths` | analytic | index at each uniaxial strength, distance from one | 4.4e-16 | `docs/foundations/prereg/ASM_K1c_larc04.md` |
| `test_larc04.py::test_k02b_plane_stress_search_vs_eq64_oracle` | analytic | search over the angle against a dense one | 1.0e-11 | `docs/foundations/prereg/ASM_K1c_larc04.md` |
| `test_larc04.py::test_k08_parameters_and_refusals` | published | derived parameters against the formulas of the source by hand; kink angle in degrees | 7.097 | `docs/foundations/prereg/ASM_K1c_larc04.md` |

## creep_gradient

The gradient of a compliance after creep includes the history of the creep strain.

**NOT VERIFIED** (`incomplete`): no confirmed run of toporlogy.optimization.creep_topology; no result of tests/toporlogy/test_creep_topology.py::test_co3_gradient_matches_fd; no result of tests/toporlogy/test_creep_topology.py::test_co2_forward_equals_history_fem[1.0]; no result of tests/toporlogy/test_creep_topology.py::test_co2_forward_equals_history_fem[0.4]; no result of tests/toporlogy/test_creep_topology.py::test_co4b_detached_history_strong_creep_posthoc

- **Denklem:** dJ/dx of J(u(T)) with e_c' = A (q / s0)^n N integrated by backward Euler, by differentiating every step (`docs/foundations/prereg/CO_creep_topology.md`)
- **Kaynak:** birincil metin okunmadı; denklem kayıtta yazılı ve orada türetildi
- **Kabuller:** secondary creep, constant temperature; density scales stiffness and creep rate as documented in the module
- **Kod:** `toporlogy.optimization.creep_topology:CreepStructure`
- **Gösterildiği yer:** plane cantilever, ten steps, exponents 1 to 5
- **Göstermediği:** A converged design is a local one. No creep test of a part was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_creep_topology.py::test_co3_gradient_matches_fd` | gradient | derivative in a random direction against differences, best step | 7.1e-11 | `docs/foundations/prereg/CO_creep_topology.md` |
| `test_creep_topology.py::test_co2_forward_equals_history_fem` (2 durum) | internal_oracle | displacement in every step against the general history solver | 5.9e-16 | `docs/foundations/prereg/CO_creep_topology.md` |
| `test_creep_topology.py::test_co4b_detached_history_strong_creep_posthoc` | gradient | negative control: gradient without the history, relative error | 1.3e-2 | `docs/foundations/prereg/CO_creep_topology.md` |
