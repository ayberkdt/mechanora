# Ana iddialar ve dayanakları (üretilmiş dosya; kaynak `src/toporlogy/configuration/claims.py`)

Hiçbir iddiada "doğrulandı" alanı yoktur. Durum, zincirden, eldeki kodun özetinden ve son onaylı koşudan her seferinde yeniden türetilir: kod ya da test değiştiyse `stale`, bir halka eksikse ya da test geçmediyse `incomplete`, ikisi de yoksa `grounded`. Yalnız sonuncusu VERIFIED diye yazılır ve yalnız iddianın kapsamı içinde geçerlidir. Yeniden üretim: `python -m toporlogy.configuration.claims --write docs`.

Son onaylı koşu: date 2026-12-25, python 3.13.18, system Linux, numpy 2.5.5, scipy 1.18.1, torch 2.16.0+cu132, commit 21b0686; date 2026-12-25, python 3.11.18, system Linux, numpy 1.26.4, scipy 1.12.0, torch 2.2.2+cu121, neml 1.5.4, commit 21b0686.

| İddia | Durum | Ölçülen | Kanıtın türü |
|:---|:---|:---|:---|
| [`mesh_elements`](#mesh_elements) | VERIFIED in its scope | 1.7e-14; 1.902 | external_solver, mms |
| [`linear_buckling`](#linear_buckling) | VERIFIED in its scope | 1.007; 0.9975 | analytic |
| [`history_newton`](#history_newton) | VERIFIED in its scope | 1.5e-9; 2.4e-10; 9e-13; 2.9e-12 | internal_oracle, gradient, analytic |
| [`mesh_factorisation`](#mesh_factorisation) | VERIFIED in its scope | 5.4e-13; 5.0e-14; 1.7e-14 | external_solver, internal_oracle |
| [`chaboche_update`](#chaboche_update) | VERIFIED in its scope | 3.2e-13; 5.6e-9 | external_solver, gradient |
| [`finite_j2`](#finite_j2) | VERIFIED in its scope | 2.2e-13; 1.1e-12; 3.9e-9; 1.6e-12 | analytic, gradient |
| [`ellipticity_limits`](#ellipticity_limits) | VERIFIED in its scope | 4.7e-7; 3.6e-7; 2.109 | analytic, published |
| [`phase_field_energy`](#phase_field_energy) | VERIFIED in its scope | 2.60e-3; 1.95e-3; 1.3e-10 | analytic, gradient |
| [`delamination_dcb`](#delamination_dcb) | VERIFIED in its scope | 2.22e-3; 2.97e-5 | analytic |
| [`open_hole_strength`](#open_hole_strength) | VERIFIED in its scope | +0.3 %; −1.2 %; 2.1e-14 | experimental, internal_oracle |
| [`notched_laminate`](#notched_laminate) | VERIFIED in its scope | +7.9; +3.4 %; +0.4 % | experimental, analytic |
| [`delamination_mixed_mode`](#delamination_mixed_mode) | VERIFIED in its scope | −4.0; 702.63; 5e-4 | analytic |
| [`laminated_shell`](#laminated_shell) | VERIFIED in its scope | 0.08 %; 682 MPa; 0.1222 in; 0.03 %; 1.1e-8 | analytic, published, external_solver, gradient |
| [`stacking_search`](#stacking_search) | VERIFIED in its scope | 242 823.101; 2e-16; 4; 17 | published, internal_oracle |
| [`delamination_growth`](#delamination_growth) | VERIFIED in its scope | 7e-12; 1.3329; 2.5e-9; 0.96 | analytic, internal_oracle |
| [`imperfect_panel`](#imperfect_panel) | VERIFIED in its scope | −0.40 %; 0.989; 4.4e-8; +1.7 % | analytic, internal_oracle |
| [`base_motion`](#base_motion) | VERIFIED in its scope | 0.081 %; 0.35 %; −0.017 % | analytic, internal_oracle |
| [`larc04`](#larc04) | VERIFIED in its scope | 4.4e-16; 1.0e-11; 7.097 | analytic, published |
| [`creep_gradient`](#creep_gradient) | VERIFIED in its scope | 7.1e-11; 5.9e-16; 1.3e-2 | gradient, internal_oracle |
| [`history_gradient`](#history_gradient) | VERIFIED in its scope | 9.9e-13; 1e-10; 3.1e-9; 1.3 | internal_oracle, analytic, gradient |
| [`mesh_responses`](#mesh_responses) | VERIFIED in its scope | 4.3e-13; 5.7e-7; −0.05 % | internal_oracle, gradient, analytic |
| [`derivative_events`](#derivative_events) | VERIFIED in its scope | 1e-3; 0.0203; no point softened | analytic |

## mesh_elements

The displacement elements of the general mesh have the stiffness, the loads and the solution of an independent finite element code, and the plane ones converge at the rates of their degree.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** find u with integral(eps(v) : D : eps(u)) = integral(v . b); error of order k + 1 in the displacement and k in energy (`docs/olcumler/fem_genel_onkayit.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** (K - lambda G(sigma)) phi = 0; P = pi^2 E I / (4 L^2) for a clamped-free column (`src/toporlogy/fem/buckling.py`)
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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** r(u) = f_int(u, state) - f = 0, K = dr/du; correction K du = -r with a line search on the residual (`docs/foundations/prereg/SE3_history_newton.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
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

**VERIFIED in its scope** (`grounded`)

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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** X_i' = 2/3 C_i e_p' - gamma_i X_i p', R = Q (1 - exp(-b p)), |s - X|_vM = sigma_y + R (`docs/foundations/prereg/ASM_C1C2_cyclic_hill.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** F = F_e F_p, tau = dW/d(ln V_e), F_p(n+1) = exp(dp N) F_p(n), |dev tau|_vM = sigma_y(p) (`docs/foundations/prereg/ASM_F1_finite_j2.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** min over |m| = |n| = 1 of (m x n) : dP/dF : (m x n) = 0; Ogden terms are polyconvex for alpha >= 3/2 or alpha <= -3 (`docs/foundations/prereg/SB2_validity.md`)
- **Kaynak:** S. Hartmann, P. Neff (2003), parts read: Lemmas 2.2 and 2.4 as excerpts; J. M. Ball (1977), not read: as cited in arXiv 2612.12827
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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** integral(g(d) psi+ + psi- + Gc / c_w (w(d) / l + l |grad d|^2)), AT1: w = d, c_w = 8/3; AT2: w = d^2, c_w = 2 (`docs/foundations/prereg/ASM_P1_phase_field.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** traction = (1 - d) K jump, area under the curve = G_Ic; load from G(a) = G_Ic (`docs/foundations/prereg/ASM_Z3c_dcb_separation.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** pure opening, plane strain; the crack stays in its layer; the bilinear law; its sources were not read
- **Kod:** `toporlogy.fem.mesh.delamination`, `toporlogy.fem.mesh.interface`, `toporlogy.core.cohesive:CohesiveLaw`
- **Gösterildiği yer:** one specimen, medium mesh
- **Göstermediği:** No comparison with a tested specimen. The order of the peak loads under refinement is not settled (DCL05).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_dcb_separation.py::test_DCL03_propagation_against_lefm` | analytic | load against LEFM while the crack grows by 11 mm, worst relative difference | 2.22e-3 | `docs/foundations/prereg/ASM_Z3c_dcb_separation.md` |
| `test_dcb_separation.py::test_DCL04_energy_with_exact_dissipation` | analytic | work, stored energy and dissipation, relative imbalance | 2.97e-5 | `docs/foundations/prereg/ASM_Z3c_dcb_separation.md` |

## open_hole_strength

A straight cohesive crack with the fibre-breaking energy of the plies predicts the tensile strength of a second IM7/8552 laminate with holes of 6 to 25 mm to about 1 % of the mean of the tests, with no number adjusted.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** elastic strip, traction on the crack line falls linearly from the strength without a hole to zero; area = sum over plies of t_k cos(angle_k) G_fibre / h (`docs/foundations/prereg/SB5_measured_data.md`)
- **Kaynak:** P. P. Camanho, P. Maimí, C. G. Dávila (2007), parts read: Tables 1, 2, 3, 5, 7, 8 and Section 2.2; M. R. Wisnom, S. R. Hallett and others (2010), parts read: Table 1, one row, and the description of the tests
- **Kabuller:** one flat crack; plies do not separate or split; strength without a hole measured on the same laminate; energy of an inclined ply counted by the cosine (own argument)
- **Kod:** `toporlogy.fem.mesh.open_hole:OpenHole`, `toporlogy.fem.mesh.open_hole:layup_toughness`
- **Gösterildiği yer:** the laminate [45/90/-45/0]4s of thin plies in tension, width over diameter 5; on the first laminate, where the energy was chosen after the results were seen, the largest difference is 6.2 %
- **Göstermediği:** Below 6 mm the prediction is too strong (9.5 % at 3.2 mm, a failed check). Thick plies, other lay-ups and compression were not tried.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage` | experimental | strength with a hole of 25.4 mm, difference to the mean of the tests in per cent | +0.3 % | `docs/foundations/prereg/SB5_measured_data.md` |
| `test_open_hole.py::test_vo4_smaller_holes_agree_as_well` (2 durum) | experimental | strength with holes of 6.35 and 12.7 mm, largest difference in per cent | −1.2 % | `docs/foundations/prereg/SB5_measured_data.md` |
| `test_open_hole.py::test_oh2_condensed_solver_against_the_general_one` | internal_oracle | condensed solver against the general interface elements, relative | 2.1e-14 | `docs/foundations/prereg/SB5_measured_data.md` |

## notched_laminate

The tensile strength of a second IM7/8552 laminate with holes of 3 to 25 mm follows from the stiffness, the strengths and the fracture energies of its plies to within 8 % of the mean of the tests, with no number adjusted.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** m(r) = exp(A (1 - r)) / r for four damage modes of every ply, A = 2 l X^2 / (2 E G - l X^2): the energy G per crack area does not depend on the band l; height of the band X_t t / (2 S_L) (`docs/foundations/prereg/SD3_ply_damage.md`)
- **Kaynak:** P. P. Camanho, P. Maimí, C. G. Dávila (2007), parts read: Tables 1, 2, 3, 5, 7, 8 and Section 2.2; M. R. Wisnom, S. R. Hallett and others (2010), parts read: Table 1, one row, and the description of the tests
- **Kabuller:** plies stay together; thin plies; the crack of the laminate runs along a row of elements; the height of the band is a property of the plies (shear lag, own estimate), not of the mesh
- **Kod:** `toporlogy.core.ply_damage:LaminateDamage`, `toporlogy.fem.mesh.laminate_damage:NotchedLaminate`
- **Gösterildiği yer:** laminates of plies of 0.13 mm in tension
- **Göstermediği:** On the first laminate two of five holes miss the registered limit of 10 % (+14.5 % at 2 mm, +10.2 % at 8 mm). Thick blocks of plies, compression and delamination around the hole were not tried.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_ply_damage.py::test_pd10_a_second_laminate_and_laboratory` | experimental | strength with holes of 3.175 to 25.4 mm, blind, largest difference to the mean of the tests in per cent (slow test) | +7.9 | `docs/foundations/prereg/SD3_ply_damage.md` |
| `test_ply_damage.py::test_pd7_a_laminate_without_a_hole` | experimental | strength of the first laminate without a hole, difference to the test in per cent | +3.4 % | `docs/foundations/prereg/SD3_ply_damage.md` |
| `test_ply_damage.py::test_pd1_energy_per_crack_area_does_not_depend_on_the_band` (5 durum) | analytic | energy per crack area for five bands, largest difference in per cent | +0.4 % | `docs/foundations/prereg/SD3_ply_damage.md` |

## delamination_mixed_mode

With the toughness of the present mode ratio, a cohesive layer follows fracture mechanics while a delamination grows in mixed-mode bending.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** damage from the largest value of a threshold function of the present separation and mode ratio; toughness after Benzeggagh and Kenane (`docs/foundations/prereg/SD4_cohesive_mode_history.md`)
- **Kaynak:** A. Turon, P. P. Camanho, J. Costa, C. G. Davila (2006), abstract only: form of the threshold; R. Krueger (2004), abstract only: closure formulas
- **Kabuller:** plane strain; the crack stays in its layer; bilinear law
- **Kod:** `toporlogy.core.cohesive:CohesiveLaw`, `toporlogy.fem.mesh.interface`, `toporlogy.fem.mesh.crack_closure`
- **Gösterildiği yer:** one specimen at mode ratios of 0.35 to 0.80 (finer meshes and the other ratios are slow tests)
- **Göstermediği:** No comparison with a tested specimen. The older rule, which keeps the toughness of the first damage, is still the default and was 54 % off in this test.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_cohesive_mode_history.py::test_cm6_mixed_mode_bending_follows_fracture_mechanics` | analytic | load of propagation on the coarse mesh against fracture mechanics, largest difference in per cent | −4.0 | `docs/foundations/prereg/SD4_cohesive_mode_history.md` |
| `test_cohesive_mode_history.py::test_cm5b_energy_of_a_full_separation_by_quadrature` | analytic | energy of a separation through several mode ratios, in J/m2 (quadrature: 702.65) | 702.63 | `docs/foundations/prereg/SD4_cohesive_mode_history.md` |
| `test_cohesive_mode_history.py::test_cm9a_crack_closure_against_the_compliance` (8 durum) | analytic | energy release rate from the closure of the crack against the compliance | 5e-4 | `docs/foundations/prereg/SD4_cohesive_mode_history.md` |

## laminated_shell

The layered shell converges to the closed forms of laminated plates, gives the stresses of published benchmarks, and has the frequencies and buckling loads of another team's element.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** first-order shear theory; transverse shear strain interpolated from the middles of the edges; stresses between the plies from equilibrium, shear stiffness from their energy (`docs/foundations/prereg/SD1_laminated_shell.md`)
- **Kaynak:** Y. Ko, P.-S. Lee, K.-J. Bathe (2017), abstract only: membrane strains of distorted elements; N. J. Pagano (1970), not read: values quoted by others; P. Krysl (2022), read: limits of the classic shell problems
- **Kabuller:** linear elastic plies, small displacements; straight lines across the thickness stay straight
- **Kod:** `toporlogy.fem.laminated_shell:LaminatedShell`, `toporlogy.core.laminate_section:LaminateSection`
- **Gösterildiği yer:** flat plates and curved shells, length over thickness 5 to 1000 for stresses, linear analysis
- **Göstermediği:** No comparison with a tested panel. Interlaminar stresses are 4 to 7 % off on strongly distorted meshes. Two registered checks were missed and stay in the suite: a printed stress at a/h = 10 read on the wrong side of a ply, and the order of convergence of one buckling mode.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_laminated_shell.py::test_ls4_simply_supported_laminates` (20 durum) | analytic | deflection of simply supported plates, 32 x 32 elements, largest difference in per cent | 0.08 % | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_laminated_shell.py::test_ls10a_nafems_laminated_strip` | published | NAFEMS R0031/1, bending stress (target 683.9 MPa) | 682 MPa | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_laminated_shell.py::test_ls10b_nafems_sandwich` | published | NAFEMS R0031/3, deflection (target 0.123 in) | 0.1222 in | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_shell_crosscheck.py::test_ls12_same_answers_as_an_independent_code` (3 durum) | external_solver | buckling factors against recorded results of pyfe3d with the same shear stiffness, largest difference in per cent | 0.03 % | `docs/foundations/prereg/SD1_laminated_shell.md` |
| `test_laminated_shell.py::test_ls13_derivatives_in_angles_thicknesses_factors_and_loads` | gradient | derivatives by angles, thicknesses and loads against differences | 1.1e-8 | `docs/foundations/prereg/SD1_laminated_shell.md` |

## stacking_search

The search over stacking sequences ends with the best sequence of its set and a bound that shows it.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** the lowest factor of buckling and the lowest squared frequency are concave in the stiffness, and the stiffness is linear in the choice of the plies: every linear cut bounds all sequences (`docs/foundations/prereg/SD6_laminate_optimization.md`)
- **Kaynak:** R. Le Riche, R. T. Haftka (1993), no record: origin of the 64-ply problem
- **Kabuller:** the requirement is a lowest eigenvalue; a finite set of angles, plies of one thickness
- **Kod:** `toporlogy.optimization.stacking`, `toporlogy.core.lamination`, `toporlogy.optimization.whole_plies`
- **Gösterildiği yer:** symmetric laminates of one zone, within the discrete model that is searched
- **Göstermediği:** Strength has no cut: a sequence can only be rejected after it was computed. No plies that end inside the part. The bound says nothing about continuous thicknesses or steered fibres.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_laminate_optimization.py::test_lo3_the_best_of_43_million_sequences` (2 durum) | published | buckling factor of the 64-ply problem (printed: 242 823.1) | 242 823.101 | `docs/foundations/prereg/SD6_laminate_optimization.md` |
| `test_laminate_optimization.py::test_lo4_rules_against_all_65536_sequences` (5 durum) | internal_oracle | best factor under five sets of rules against all 65 536 sequences, relative | 2e-16 | `docs/foundations/prereg/SD6_laminate_optimization.md` |
| `test_laminate_optimization.py::test_lo5_finite_elements_against_all_sequences` | internal_oracle | finite element checks until the best of 186 sequences is proven | 4 | `docs/foundations/prereg/SD6_laminate_optimization.md` |
| `test_whole_plies.py::test_wp2_against_every_sequence` | internal_oracle | lightest sandwich for all limits of a study against 252 laminates on two meshes: sequences computed until it is proven | 17 | `docs/foundations/prereg/SD10_whole_plies.md` |

## delamination_growth

The energy that a thin delamination releases under compression stays below a bound that is the same for every size and shape.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** released energy per area <= R = max over E >= 0 of (-N : E - 1/2 E : A : E); front of a straight blister: G <= 4/3 R (`docs/foundations/prereg/SD7b_composite_panel.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** rigid base, linear elastic plies; one loading
- **Kod:** `toporlogy.core.sublaminate`
- **Gösterildiği yer:** delaminations under the outer plies of a flat laminate or face, in compression
- **Göstermediği:** For shapes other than the straight one, 4/3 R as a limit for the growth at the front is an estimate. No growth in shear under plies that stay flat, no repeated loads, no comparison with tests.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_sublaminate.py::test_dg1_exact_sizes` | analytic | size that opens: circle and mapped ellipse against exact solutions, relative | 7e-12 | `docs/foundations/prereg/SD7b_composite_panel.md` |
| `test_sublaminate.py::test_dg3_straight_blister` | analytic | largest energy release rate of a straight blister over R (theory: 4/3) | 1.3329 | `docs/foundations/prereg/SD7b_composite_panel.md` |
| `test_sublaminate.py::test_dg4_released_energy_against_a_direct_maximum` | internal_oracle | closed form of R against a direct maximisation, relative | 2.5e-9 | `docs/foundations/prereg/SD7b_composite_panel.md` |
| `test_sublaminate.py::test_dg5_round_blister_far_beyond_buckling` | analytic | share of R that a round blister releases at 1000 times its buckling load, von Karman's equations | 0.96 | `docs/foundations/prereg/SD7b_composite_panel.md` |

## imperfect_panel

A shell that is not perfectly flat is followed under a growing load to the first limit of its plies, faces or core, or to the load at which it jumps.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** nodes moved along a buckling mode; strains with the quadratic terms of the slopes; at every step no negative eigenvalue of the tangent at the new state and half way to it (`docs/foundations/prereg/SD11_imperfect_panel.md`)
- **Kaynak:** R. V. Southwell (1932), not read: idea of the growing deflection
- **Kabuller:** rotations below about ten degrees; elastic plies up to the first limit; shape of the imperfection from one mode, amplitude given by the user
- **Kod:** `toporlogy.optimization.imperfect_panel`, `toporlogy.fem.shell_nonlinear`
- **Gösterildiği yer:** strips, an arch, a sandwich panel and a quarter of a cylinder; dead loads
- **Göstermediği:** No comparison with a tested panel, and no measured imperfection. The panel example reaches its first limit at 1.60 times the load, where the bifurcation factor is 3.06.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_imperfect_panel.py::test_ip1_crooked_column` (3 durum) | analytic | load at which a crooked column reaches its strength against the formula of Ayrton, Perry and Robertson, largest difference in per cent | −0.40 % | `docs/foundations/prereg/SD11_imperfect_panel.md` |
| `test_imperfect_panel.py::test_ip5_an_arch_that_jumps` | analytic | load at which an arch tips over sideways, over the closed form | 0.989 | `docs/foundations/prereg/SD11_imperfect_panel.md` |
| `test_imperfect_panel.py::test_ip2_the_panel_by_two_codes` | internal_oracle | indices of plies and wrinkling along the path against a second code, relative | 4.4e-8 | `docs/foundations/prereg/SD11_imperfect_panel.md` |
| `test_cylinder.py::test_cy2_koiters_cylinder` (4 durum) | analytic | load at which a cylinder with an axisymmetric imperfection tips over against Galerkin's formula with one wave, largest difference in per cent | +1.7 % | `docs/foundations/prereg/SD12_cylinder.md` |

## base_motion

A few modes and the static answer of the others give the motion of a structure on moving supports as all modes do, for harmonic, random and transient motion.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** u(w) = sum of Gamma_i phi_i h_i(w) a + (static answer of the modes left out) a (`docs/foundations/prereg/SD9_base_motion.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** linear; all supports move alike; one damping ratio for every mode
- **Kod:** `toporlogy.fem.base_motion:BaseMotion`, `toporlogy.core.shock`
- **Gösterildiği yer:** a panel with a lumped mass, shocks of 2 and 11 ms, frequencies up to half of the last mode taken
- **Göstermediği:** No other program and no vibration test was compared. Damping is an input.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_base_motion.py::test_bm1_spectrum_of_two_pulses` | analytic | shock spectrum of a half sine after the pulse against the closed form, largest difference in per cent | 0.081 % | `docs/foundations/prereg/SD9_base_motion.md` |
| `test_base_motion.py::test_bm5_frequency_response_with_few_modes` | internal_oracle | six modes and the rest against the solution of the whole system up to 1.6 times the first frequency, largest difference in per cent | 0.35 % | `docs/foundations/prereg/SD9_base_motion.md` |
| `test_base_motion.py::test_bm7_shock_of_the_panel` (2 durum) | internal_oracle | largest acceleration in a shock of 2 ms, eight modes and the rest against all, in per cent | −0.017 % | `docs/foundations/prereg/SD9_base_motion.md` |

## larc04

The LaRC04 criteria with linear shear are those of the source: uniaxial strengths, fracture plane and kink band.

**VERIFIED in its scope** (`grounded`)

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

**VERIFIED in its scope** (`grounded`)

- **Denklem:** dJ/dx of J(u(T)) with e_c' = A (q / s0)^n N integrated by backward Euler, by differentiating every step (`docs/foundations/prereg/CO_creep_topology.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** secondary creep, constant temperature; density scales stiffness and creep rate as documented in the module
- **Kod:** `toporlogy.optimization.creep_topology:CreepStructure`
- **Gösterildiği yer:** plane cantilever, ten steps, exponents 1 to 5
- **Göstermediği:** A converged design is a local one. No creep test of a part was compared.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_creep_topology.py::test_co3_gradient_matches_fd` | gradient | derivative in a random direction against differences, best step | 7.1e-11 | `docs/foundations/prereg/CO_creep_topology.md` |
| `test_creep_topology.py::test_co2_forward_equals_history_fem` (2 durum) | internal_oracle | displacement in every step against the general history solver | 5.9e-16 | `docs/foundations/prereg/CO_creep_topology.md` |
| `test_creep_topology.py::test_co4b_detached_history_strong_creep_posthoc` | gradient | negative control: gradient without the history, relative error | 1.3e-2 | `docs/foundations/prereg/CO_creep_topology.md` |

## history_gradient

The gradient of any response of a load history on a general mesh is that of the computed path, by the factor of every cell, the parameters of the law, the loads, the supports and the initial state.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** K_n(T) lambda_n = -(dJ/du_n + terms of the state at n), stepping backwards through the derivative of the update x_n = g(x_(n-1), eps_n, theta) (`docs/foundations/prereg/SC2_history_adjoint.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** small strains, quasi-static; the law has a derivative of its update; no point of the path at a switch; the points next to one are counted
- **Kod:** `toporlogy.optimization.history_adjoint:SolvedHistory`, `toporlogy.core.update_derivative`, `toporlogy.core.regions`, `toporlogy.fem.mesh.history:HistoryProblem`
- **Gösterildiği yer:** J2, Chaboche, Drucker-Prager, viscoelastic and creep laws on Q4, T6 and H8 meshes, up to twelve steps with a load that turns
- **Göstermediği:** No adjoint of another program was compared, and no finite strain. One of eight Taylor series misses its registered order (1.76 instead of 1.8).

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_history_adjoint.py::test_ha1_the_grid_adjoint_of_j2_plasticity` (2 durum) | internal_oracle | J2 against the older path adjoint of the regular grid, 2-D and 3-D, relative | 9.9e-13 | `docs/foundations/prereg/SC2_history_adjoint.md` |
| `test_history_adjoint.py::test_ha6_work_of_an_elastic_body` | analytic | derivatives of the work of an elastic body by factors and support displacements; registered limit | 1e-10 | `docs/foundations/prereg/SC2_history_adjoint.md` |
| `test_history_adjoint.py::test_ha7_parameters_loads_supports_and_initial_state` | gradient | six parameters, loads, supports and initial strain against differences, worst relative | 3.1e-9 | `docs/foundations/prereg/SC2_history_adjoint.md` |
| `test_history_adjoint.py::test_ha8_a_forgotten_history_is_seen` | gradient | negative control: gradient without the history, relative error | 1.3 | `docs/foundations/prereg/SC2_history_adjoint.md` |

## mesh_responses

Stress of any criterion, linear buckling with a held load and natural frequencies on a general mesh have the values of the regular grid code, the loads of beam theory and exact gradients.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** f = sigma^T P sigma + q^T sigma; (K + K_s(preload) - lambda G) phi = 0; (K - omega^2 M) phi = 0; derivatives of the eigenvalues by the Rayleigh quotient (`docs/foundations/prereg/SC3_mesh_responses.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** linear elastic; eigenvalues: a cluster is taken whole by the aggregate
- **Kod:** `toporlogy.optimization.mesh_responses`, `toporlogy.optimization.stress:RelaxedIndex`, `toporlogy.fem.buckling`, `toporlogy.fem.modal`
- **Gösterildiği yer:** distorted plane and solid meshes; column and cantilever twenty times as long as high
- **Göstermediği:** A linear buckling factor is not a collapse load. No other program was compared. The design runs show that the pieces work together, not that a design is the best one.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_mesh_responses.py::test_gm2_buckling_on_a_grid` (4 durum) | internal_oracle | load factors against the grid code, relative | 4.3e-13 | `docs/foundations/prereg/SC3_mesh_responses.md` |
| `test_mesh_responses.py::test_gm4_differences_on_distorted_meshes` (7 durum) | gradient | six responses on each of seven elements against differences, worst relative | 5.7e-7 | `docs/foundations/prereg/SC3_mesh_responses.md` |
| `test_mesh_responses.py::test_gm5_column_and_cantilever` (3 durum) | analytic | critical load of a column against beam theory in per cent, T6 | −0.05 % | `docs/foundations/prereg/SC3_mesh_responses.md` |

## derivative_events

A gradient of a load history is refused when the path jumps inside a step, and one next to a switch of the law is marked as one-sided.

**VERIFIED in its scope** (`grounded`)

- **Denklem:** a jump needs a point with (sigma(eps_n) - sigma(eps_(n-1))) : (eps_n - eps_(n-1)) < 0; such a step is repeated in parts until its strain change shrinks with the part (`docs/foundations/prereg/SC4_events.md`)
- **Kaynak:** gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı
- **Kabuller:** small strains; a jump carries at least a quarter of the strain change of the softening points
- **Kod:** `toporlogy.optimization.events`, `toporlogy.optimization.history_adjoint:SolvedHistory`
- **Gösterildiği yer:** a bar with a softening cell; six continuous paths of five laws
- **Göstermediği:** Smaller jumps are not seen. The derivative through a jump itself is not available.

| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |
|:---|:---|:---|---:|:---|
| `test_events.py::test_ev2_six_events` | analytic | one-sided slopes at contact, yielding and softening against closed forms; registered limit | 1e-3 | `docs/foundations/prereg/SC4_events.md` |
| `test_events.py::test_ev5_no_derivative_through_a_jump` | analytic | sudden drop of the load of a bar: end of the part of the step that holds it (closed form 0.0196) | 0.0203 | `docs/foundations/prereg/SC4_events.md` |
| `test_events.py::test_ev6_continuous_paths_pass` (6 durum) | analytic | no false alarm on six paths that are continuous by theory | no point softened | `docs/foundations/prereg/SC4_events.md` |
