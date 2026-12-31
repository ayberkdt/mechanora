# Bilimsel kataloglar ve uyumluluk matrisi (üretilmiş dosya, elle düzenleme)

Şema sürümü 1.1.0. Kaynak: `src/toporlogy/configuration/catalog.py` (ve `_catalog_benchmarks.py`); yeniden üretim: `python -m toporlogy.configuration.catalog --write docs`. Bileşen adları registry'den, kaynak anahtarları `toporlogy.references`'tan gelir; `tests/toporlogy/test_catalog.py` ikisini ve bu dosyanın güncelliğini denetler.

Durumlar: **SUPPORTED** hızlı pakette bir referansa ya da sonlu farka karşı geçen test var; **EXPERIMENTAL** koşuyor, denetim kısmi; **UNSUPPORTED** reddediliyor (`enforced`: bileşen, katalog ya da ilk değerlendirme); **NOT VERIFIED** kurulum kabul ediyor, bilinen test yok. Registry'de olmak desteklenmek değildir.

## 1. Elemanlar

| Eleman | Boyut | Düğüm × SD | İnterpolasyon | Quadrature | Fizik | Kilitlenme | Bozulma | Kanıt |
|:---|---:|:---|:---|:---|:---|:---|:---|:---|
| Q4 | 2 | 4 × 2 | bilinear | 2 x 2 Gauss | elasticity, modal, nonlinear_elasticity, tensor_elasticity, thermoelastic, transient_heat, dynamics_newmark, heat_conduction, flow, conjugate_heat, thermomechanical | shear-locks in bending (parasitic shear) | regular grid, undistorted unit square/cube elements only (no Jacobian varies) | test_fem_mms.py::test_manufactured_solution_converges_at_second_order<br>test_skfem_crosscheck.py::test_x1_stiffness<br>test_independent_vv.py::test_top88_fixed_design_objective_and_sensitivity |
| Q4IM | 2 | 4 × 2 | bilinear + 2 incompatible modes per component (Q6), statically condensed | 2 x 2 Gauss | elasticity, modal | removes bending shear locking on undistorted squares | regular grid, undistorted unit square/cube elements only (no Jacobian varies) | test_fem_mms_extended.py::test_m1_q4im_converges_at_second_order<br>test_buckling_physics.py::test_gradient_q4im_with_modes_in_kg |
| H8 | 3 | 8 × 3 | trilinear | 2 x 2 x 2 Gauss | elasticity, elasticity_gmg, modal, nonlinear_elasticity, tensor_elasticity, thermoelastic, transient_heat, dynamics_newmark, heat_conduction, flow, conjugate_heat, thermomechanical | shear-locks in bending | regular grid, undistorted unit square/cube elements only (no Jacobian varies) | test_fem_mms.py::test_manufactured_solution_converges_at_second_order<br>test_regression.py::test_topo3d_box_no_projection<br>test_gmg.py::test_gmg_matches_direct_masked_domain |
| H8IM | 3 | 8 × 3 | trilinear + 9 Wilson incompatible modes, statically condensed | 2 x 2 x 2 Gauss | elasticity, elasticity_gmg, modal | removes bending shear locking on undistorted cubes | regular grid, undistorted unit square/cube elements only (no Jacobian varies) | test_regression.py::test_topo3d_h8im<br>test_buckling.py::test_euler_column_3d_h8im<br>test_gmg.py::test_gmg_matches_direct_masked_domain |
| T10 | 3 | 10 × 3 | quadratic | 4-point rule | post:reverify | none expected for quadratic tetrahedra (not measured here) | general gmsh meshes; inverted or degenerate Jacobians are refused | test_post_verify.py::test_t10_patch_uniaxial_tension<br>test_t10_convergence.py::test_mesh_convergence_needs_three_sizes |
| mesh:Q4 | 2 | 4 × 2 | bilinear (isoparametric) | 2 x 2 Gauss |  | shear-locks on elongated elements (R = 0.29 at aspect 5); volumetric locking in plane strain (L2 error 0.94 at nu = 0.4999, n = 16) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:Q9 | 2 | 9 × 2 | biquadratic Lagrange (isoparametric) | 3 x 3 Gauss |  | no shear locking measured (R >= 0.9997, aspect up to 5); partial volumetric locking (L2 error 0.013 at nu = 0.4999 vs 3.5e-4 at 0.3) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:T3 | 2 | 3 × 2 | linear | centroid (exact for B^T D B) |  | locks in bending and volumetrically (L2 error 0.97 at nu = 0.4999) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:T6 | 2 | 6 × 2 | quadratic | 3-point (degree 2) |  | partial volumetric locking (L2 error 0.018 at nu = 0.4999) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:H8 | 3 | 8 × 3 | trilinear (isoparametric) | 2 x 2 x 2 Gauss |  | shear-locks on elongated elements (R = 0.24 at aspect 5); volumetric locking | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:T4 | 3 | 4 × 3 | linear | centroid (exact for B^T D B) |  | locks volumetrically (L2 error 0.996 at nu = 0.4999, n = 6) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:T10 | 3 | 10 × 3 | quadratic (gmsh node order) | 4-point Keast (degree 2) |  | curved T10 fails the patch test with the 4-point rule (1.7e-4); a degree-3 rule passes | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured | test_mesh_elements.py::test_e4_completeness<br>test_mesh_assembly.py::test_g2_affine_patch_test<br>test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution<br>test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh |
| mesh:Q4 axisymmetric | 2 | 4 × 2 | bilinear, strain u/x around the axis | 2 x 2 Gauss |  | as in plane strain (not measured apart) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; x is the distance from the axis, dV = 2 pi x dA | test_element_checks.py::test_c02_2_all_elements<br>test_axisymmetric.py::test_ax2_the_same_matrices_in_scikit_fem<br>test_axisymmetric.py::test_ax3_tube_under_pressure |
| mesh:Q9 axisymmetric | 2 | 9 × 2 | biquadratic, strain u/x around the axis | 3 x 3 Gauss |  | as in plane strain (not measured apart) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; x is the distance from the axis, dV = 2 pi x dA | test_element_checks.py::test_c02_2_all_elements<br>test_axisymmetric.py::test_ax2_the_same_matrices_in_scikit_fem<br>test_axisymmetric.py::test_ax3_tube_under_pressure |
| mesh:T3 axisymmetric | 2 | 3 × 2 | linear, strain u/x around the axis | 3-point (degree 2) |  | as in plane strain (not measured apart) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; x is the distance from the axis, dV = 2 pi x dA | test_element_checks.py::test_c02_2_all_elements<br>test_axisymmetric.py::test_ax2_the_same_matrices_in_scikit_fem<br>test_axisymmetric.py::test_ax3_tube_under_pressure |
| mesh:T6 axisymmetric | 2 | 6 × 2 | quadratic, strain u/x around the axis | 6-point (degree 4) |  | as in plane strain (not measured apart) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; x is the distance from the axis, dV = 2 pi x dA | test_element_checks.py::test_c02_2_all_elements<br>test_axisymmetric.py::test_ax2_the_same_matrices_in_scikit_fem<br>test_axisymmetric.py::test_ax3_tube_under_pressure |
| mesh:T7 | 2 | 7 × 2 | quadratic with a bubble; a linear change of volume in each cell of a material that hardly changes it | 6-point (degree 4) |  | none near nu = 0.5: error in the stiffness of a bonded pad with two layers below 1.5 % for nu = 0.3 to 0.4999 | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; analysis files take them by themselves for nu from 0.45 on | test_element_checks.py::test_c02_2_all_elements<br>test_rubber.py::test_ru5_a_bonded_pad<br>test_rubber.py::test_ru4_the_pairs_are_stable |
| mesh:T11 | 3 | 11 × 3 | quadratic with a bubble; a linear change of volume in each cell of a material that hardly changes it | 14-point (degree 5) |  | none near nu = 0.5: error in the stiffness of a bonded pad with two layers below 1.5 % for nu = 0.3 to 0.4999 | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; analysis files take them by themselves for nu from 0.45 on | test_element_checks.py::test_c02_2_all_elements<br>test_rubber.py::test_ru5_a_bonded_pad<br>test_rubber.py::test_ru4_the_pairs_are_stable |
| beam | 1 | 2 × 6 | that of the section forces, exact for loads at its ends; with or without shear | exact |  | none (slenderness 1 to 1e4 measured) | any section: offsets of centroid and shear centre, coupled bending; warping as a seventh motion of each end, with the shear that it needs (exact) | test_element_checks.py::test_c02_2_all_elements<br>test_frame.py::test_fr2_no_locking<br>test_frame.py::test_fr3_a_frame_in_pyfe3d<br>test_frame.py::test_fr12_a_torque_and_an_end_that_cannot_warp |
| bar | 1 | 2 × 3 | linear | exact |  | none | axial force only | test_element_checks.py::test_c02_2_all_elements<br>test_frame.py::test_fr6_trusses |
| mesh:TH-T6T3 | 2 | 6 × 2 | quadratic displacement + continuous linear pressure (Taylor-Hood u-p, sigma = 2 mu eps - p I, p = -lambda div u) | 3-point (degree 2) |  | locking-free near and at nu = 0.5 (L1c, L1e); inf-sup constant bounded under refinement (L2) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; plane strain and 3-D only (plane stress refused), lambda = 0 refused | test_mesh_locking.py::test_l1c_taylor_hood_does_not_lock<br>test_mesh_locking.py::test_l1e_taylor_hood_converges_near_and_at_incompressibility<br>test_mesh_locking.py::test_l2_taylor_hood_inf_sup_is_bounded |
| mesh:TH-Q9Q4 | 2 | 9 × 2 | biquadratic displacement + continuous linear pressure (Taylor-Hood u-p, sigma = 2 mu eps - p I, p = -lambda div u) | 3 x 3 Gauss |  | locking-free near and at nu = 0.5 (L1c, L1e); inf-sup constant bounded under refinement (L2) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; plane strain and 3-D only (plane stress refused), lambda = 0 refused | test_mesh_locking.py::test_l1c_taylor_hood_does_not_lock<br>test_mesh_locking.py::test_l1e_taylor_hood_converges_near_and_at_incompressibility<br>test_mesh_locking.py::test_l2_taylor_hood_inf_sup_is_bounded |
| mesh:TH-T10T4 | 3 | 10 × 3 | quadratic displacement + continuous linear pressure (Taylor-Hood u-p, sigma = 2 mu eps - p I, p = -lambda div u) | 4-point Keast (degree 2) |  | locking-free near and at nu = 0.5 (L1c, L1e); inf-sup constant bounded under refinement (L2) | general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or degenerate cells refused; distorted-mesh patch test and MMS rates measured; plane strain and 3-D only (plane stress refused), lambda = 0 refused | test_mesh_locking.py::test_l1c_taylor_hood_does_not_lock<br>test_mesh_locking.py::test_l1e_taylor_hood_converges_near_and_at_incompressibility<br>test_mesh_locking.py::test_l2_taylor_hood_inf_sup_is_bounded |

## 2. Fizik ve çözücüler

| Fizik | Rezidü | Matris | Çözüm | Cihaz | Boyut | Eleman | Mesnet | Yakınsama | Tasarım girişi |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| elasticity | K(E) u = f (linear, small strain) | symmetric positive definite on the free DOFs (refuses floating parts) | direct (solver: direct) | cpu | 2, 3 | Q4, Q4IM, H8, H8IM | fixed DOFs; oblique rollers and springs (ConstrainedElasticity); per-case supports (PerCaseSupports) | direct solve; relative residual <= 1e-6 or backward error <= 1e-14 accepted, else SolveResidualError | E_active (n_active,) scales one unit-modulus D per element (D may differ per element) |
| elasticity_gmg | K(E) u = f (linear, small strain) | symmetric positive definite | geometric multigrid preconditioned CG; direct below direct_below DOFs | cpu, cuda | 3 | H8, H8IM | axis-aligned fixed DOFs, one support set | PCG to tol (default 1e-8); fail-closed without fallback, logged fallback to the direct solver | E_active scales ONE unit D (per-element D refused) |
| free_body | K(E) u + M(x) R a = f, R^T M(x) u = 0 (linear, small strain; R the free rigid motions, a the rigid acceleration) | K symmetric positive definite on supports without redundancy (they carry nothing) | direct (solver: direct); the adjoint is the same solution | cpu | 2, 3 | Q4, Q4IM, H8, H8IM | none, or symmetry planes along the axes; one support set | direct solve; relative residual <= 1e-6 or backward error <= 1e-14 accepted, else SolveResidualError | E_active scales K; mass from the density (linear or two-range) |
| modal | K(E) phi = lambda M(x) phi (generalised eigenproblem) | K SPD on the free DOFs, M SPD; repeated eigenvalues detected (KS aggregation) | shift-invert eigensolver (sigma) with the direct solver | cpu | 2, 3 | Q4, Q4IM, H8, H8IM | axis-aligned fixed DOFs, one support set; no static state u | eigensolver tolerance (not recorded per run) | E_active scales K; mass from the density (linear or two-range) |
| nonlinear_elasticity | r(u; E) = f_int(u) - f - f_p(u) = 0 (total Lagrangian, SVK or neo-Hooke; f_p an optional follower pressure, fem.follower; API: small-strain models of core.constitutive incl. J2 plasticity, design sensitivity by the path adjoint over the load increments) | symmetric without a follower pressure (positive definite only on the stable branch); unsymmetric with one (sparse LU) | general Newton (solvers.newton) with load steps; arc length / displacement control through continuation_problem (API); one adjoint solve with K_T per case (path-dependent: at most one per load increment) | cpu | 2, 3 | Q4, H8 | axis-aligned fixed DOFs, one support set | Newton residual and error contraction; NonlinearConvergenceError with the history | E_active through an energy interpolation; general D with material svk only |
| tensor_elasticity | K(C) u = f (linear, small strain) | symmetric positive definite on the free DOFs (every C_e a convex combination of SPD tensors) | direct (solver: direct) | cpu | 2, 3 | Q4, H8 | axis-aligned fixed DOFs, one support set | direct solve; relative residual <= 1e-6 or backward error <= 1e-14 accepted, else SolveResidualError | per-element elasticity tensor C_e (MaterialField of interpolation tensor_phases); the scalar grid the study passes is only checked against the field |
| thermoelastic | K(E) u = f + f_th(E), f_th = sum_e E_e G dT_e (one-way, small strain, prescribed uniform temperature rise) | symmetric positive definite on the free DOFs | direct (GridSPD supernodal / SuperLU factor) | cpu | 2, 3 | Q4, H8 | axis-aligned fixed DOFs, one support set | direct solve (GridSPD) | E_active scales ONE unit D (per-element D refused) and the thermal load; compliance is F_totᵀ U |
| thermomechanical | the steady heat problem of heat_conduction, then K(E) u = f + f_th(E, T - T_ref) | both symmetric positive definite | Newton for the heat problem, one direct solve per mechanical load case (GridSPD) | cpu | 2, 3 | Q4, H8 | axis-aligned fixed DOFs, one support set; heat sinks listed in heat.sinks | as heat_conduction; the elastic solve is direct | E_active scales the stiffness, the thermal load and the conductivity; the density weights the wetted faces; one-way coupling |
| plate | K(E) u = f, Mindlin-Reissner plate bending, DOFs (w, beta_x, beta_y) per node | symmetric positive definite on the free DOFs | direct (GridSPD supernodal / SuperLU factor) | cpu | 2 | Q4 | supported nodes = nodes of support type fixed (every component); edge simply_supported (w = 0) or clamped (w, beta_x, beta_y = 0); one support set | direct solve (GridSPD) | E_active scales one unit-modulus plate element (bending 2 x 2, shear 1 point); own load, no load_cases |
| transient_heat | C(x) dT/dt + K(E) T = q, theta-method (C/dt + theta K) T_n+1 = (C/dt - (1 - theta) K) T_n + q | symmetric positive definite (C SPD: capacity_min_ratio > 0) | direct (GridSPD supernodal / SuperLU factor), one factorisation per evaluation | cpu | 2, 3 | Q4, H8 | heat sinks = nodes of support type fixed (every component), one support set | direct solve per step (GridSPD); time-step order measured (TH1, TH5) | E_active scales the conductivity (k = conductivity E / E0); capacity linear in the physical density x |
| heat_conduction | K(E) T + sum_f w_f(x) int N [h (T - T_inf) + eps sigma (T^4 - T_env^4)] dA = q | symmetric positive definite (every part needs a heat sink or a cooled surface) | Newton with backtracking on the convex potential, direct solver per step (one step without radiation) | cpu | 2, 3 | Q4, H8 | heat sinks = nodes of support type fixed (every component); optional when a surface is cooled | nodal residual <= rtol x the largest nodal heat term (default 1e-11), else HeatConvergenceError | E_active scales the conductivity (k = conductivity E / E0); the physical density x weights the wetted faces (density, interface difference or product) |
| flow | steady incompressible Navier-Stokes with a Brinkman term alpha(E) u; density 0 = Stokes; Q1-Q1 with SUPG / PSPG | unsymmetric, indefinite structure (velocity and pressure) | sparse LU in nested-dissection order with a residual check; Newton with backtracking, then a density continuation | cpu | 2, 3 | Q4, H8 | inlets (velocity), outlets (pressure), symmetry planes; every other boundary face is a no-slip wall; no supports | Newton residual <= rtol x the residual of the driving conditions, else FlowNotConverged | E_active scales the resistance (alpha = alpha_max E / E0): a full element is solid; laminar, steady |
| conjugate_heat | physics flow, then c u . grad T - div(k(x) grad T) = q in fluid and solid (forced convection, SUPG) | unsymmetric | sparse LU of both systems with residual checks; the adjoint solves both transposed | cpu | 2, 3 | Q4, H8 | as flow, with a temperature at every inlet and at the nodes of temperatures; other faces adiabatic | as flow; the energy equation is a direct solve | E_active scales the resistance; the physical density x interpolates the conductivity |
| dynamics_newmark | M(x) u'' + C u' + K(E) u = s(t) F (Newmark average acceleration, from rest, Rayleigh C = a M + b K) | symmetric positive definite (M SPD: rhomin_ratio > 0) | direct (GridSPD supernodal / SuperLU factor): K_eff and M factorised once per evaluation | cpu | 2, 3 | Q4, H8 | axis-aligned fixed DOFs, one support set, one load case | direct solve per step (GridSPD); energy conservation and time-step order measured (ND1, ND2) | E_active scales ONE unit D (per-element D refused); mass linear in the physical density x |

| Çözücü | Registry'de | Yöntem | Arka uçlar | Durum | Not |
|:---|:---|:---|:---|:---|:---|
| direct | evet | sparse Cholesky / LU of the upper triangle | SuperLU (scipy), PARDISO (pypardiso) | SUPPORTED | SuperLU always available; PARDISO optional (fast extra), VERIFIED only where the pardiso tests ran (backends.yml) |
| gmg | hayır | geometric multigrid PCG (inside physics elasticity_gmg) | torch CPU, torch CUDA | EXPERIMENTAL | CPU path tested in the fast suite; CUDA path NOT VERIFIED without a GPU |

## 3. Benchmark kataloğu

| Kimlik | Tür | Test | Nicelik | Referans | Tolerans | Süre | Düzey |
|:---|:---|:---|:---|:---|:---|:---|:---|
| mms_q4_h8 | mms | test_fem_mms.py::test_manufactured_solution_converges_at_second_order | nodal error, observed order (Q4, H8, H8IM) | manufactured solution (docs/gelistirme_plani.md V1) | rates in [1.8, 2.25]; finest e < 1e-3 / 1e-2 / 1.2e-2 | fast | solution verification |
| mms_wrong_constant | mms | test_fem_mms.py::test_manufactured_solution_detects_a_wrong_material_constant | order with a wrong material constant (negative control) | manufactured solution | last rate < 1.0, error > 5x | fast | solution verification |
| mms_q4im | mms | test_fem_mms_extended.py::test_m1_q4im_converges_at_second_order | Q4IM nodal error order | manufactured solution (dogrulama_turu M1) | rates in (1.8, 2.25); finest <= 1e-3 | fast | solution verification |
| mms_orientation_field | mms | test_fem_mms_extended.py::test_m2_orientation_field_converges_at_second_order | orthotropic orientation field order | manufactured solution (M2) | rates in (1.8, 2.25); finest <= 5e-3 / 5e-2 | fast | solution verification |
| mms_heat | mms | test_fem_mms_extended.py::test_m3_heat_conduction_converges_at_second_order | conduction order | manufactured solution (M3) | rates in (1.8, 2.25) | fast | solution verification |
| mms_nonlinear | mms | test_fem_mms_extended.py::test_m4_nonlinear_manufactured_solution_converges_at_second_order | SVK / neo-Hooke order | manufactured solution (M4) | rates in (1.8, 2.25) | fast (3-D cases slow) | solution verification |
| skfem_stiffness | external_solver | test_skfem_crosscheck.py::test_x1_stiffness | stiffness matrix | scikit-fem | relative <= 1e-12 | fast | code verification |
| skfem_mass | external_solver | test_skfem_crosscheck.py::test_x2_mass | consistent mass | scikit-fem | relative <= 1e-12 | fast | code verification |
| skfem_conduction | external_solver | test_skfem_crosscheck.py::test_x3_conduction | conduction matrix | scikit-fem | relative <= 1e-12 | fast | code verification |
| skfem_cantilever | external_solver | test_skfem_crosscheck.py::test_x4_cantilever_solution | cantilever displacement | scikit-fem | relative <= 1e-10 | fast | code verification |
| top88_fixed_design | internal_oracle | test_independent_vv.py::test_top88_fixed_design_objective_and_sensitivity | objective, sensitivity | published_codes.py (Top88 port) | c 1e-9, dc 1e-8 | fast | code verification |
| top88_history | internal_oracle | test_independent_vv.py::test_top88_history_first_50_iterations | compliance history, 50 iterations | published_codes.py (Top88 port) | c 1e-6, x 1e-5 | fast | code verification |
| top3d_fixed_design | internal_oracle | test_independent_vv.py::test_top3d_fixed_design_objective_and_sensitivity | objective, sensitivity | published_codes.py (Top3D port) | c 1e-9, dc 1e-8 | fast | code verification |
| topo3d_regression | internal_oracle | test_regression.py::test_topo3d_box_no_projection | compliance history, density | topo_oracles.topo3d (frozen driver) | c 1e-6, x 1e-6 | fast | code verification |
| cantilever_exact | analytic | test_independent_vv.py::test_cantilever_q4_converges_to_the_exact_solution | compliance bound and tip error order | exact polynomial cantilever solution | order >= 1.8; tip <= 2e-2 | fast | solution verification |
| slip_square_modes | analytic | test_independent_vv.py::test_slip_square_q4_eigenvalues_converge_with_repeated_pairs | eigenvalues with repeated pairs | analytic slip-wall modes | order >= 1.8; gaps <= 1e-8 | fast | solution verification |
| independent_K | independent_same_author | test_independent_matrices.py::test_k1_k2_reduced_stiffness | reduced stiffness (8 element/material variants) | _independent_fe.py | relative <= 1e-12 | fast | code verification |
| independent_buckling | independent_same_author | test_independent_buckling.py::test_load_factors_equal_the_dense_independent_solution | first six load factors | _independent_fe.py (dense eigh) | |dmu| <= 1e-9 |mu1| | fast | code verification |
| independent_stress | independent_same_author | test_independent_stress.py::test_s2_von_mises_index | von Mises index | _independent_fe.py | relative <= 1e-12 | fast | code verification |
| timoshenko_tip | analytic | test_timoshenko_cantilever.py::test_h4_tip_deflection | tip deflection | timoshenko_goodier_1970 | Q4 <= 2e-2, Q4IM <= 2e-3 | fast | solution verification |
| timoshenko_order_q4 | analytic | test_timoshenko_cantilever.py::test_h6_the_largest_error_has_a_logarithm | largest nodal error: h^2 ln(1/h), at the loaded corners | timoshenko_goodier_1970 | n = 32 and 64 foreseen from n = 8 and 16 within 2e-2 | fast | solution verification |
| fs2019_q4_column | published | test_fs2019_column.py::test_published_q4_error_20x2 | buckling error Q4 20x2 | ferrari_sigmund_2019 (Fig. 1 table) | |e - 0.119| <= 5e-4 | fast | code verification |
| fs2019_q6_column | external_solver | test_fs2019_column.py::test_r1d_both_elements_go_to_the_continuum | buckling error of Q4 and Q4IM against triangles of the sixth degree | NGSolve (docs/olcumler/yayimlanmis_degerler.md) | on 160 x 16: Q4 <= 2.5e-3, Q4IM <= 4e-5; error ratio >= 3.3 per halving | fast | solution verification |
| euler_column_orthotropic | analytic | test_buckling_physics.py::test_orthotropic_column_buckles_with_its_axial_modulus | column buckling load, refinement ratios | Euler column | err <= 5e-3; ratios >= 2.5 | fast | solution verification |
| euler_bernoulli_modal_2d | analytic | test_modal.py::test_cantilever_vs_euler_bernoulli_2d | first frequency ratio | Euler-Bernoulli beam | 0.98 < r < 1.0, monotone | fast | solution verification |
| heat_series_bar | analytic | test_heat.py::test_bar_series_resistance_exact | end temperature | series resistance | relative <= 1e-10 | fast | code verification |
| nl_uniaxial | analytic | test_nonlinear.py::test_v2_uniaxial_tension_closed_form | stretches under dead load | closed form | <= 1e-9 | fast | code verification |
| nl_follower_stretch | analytic | test_follower.py::test_fl5_plane_stress_strip_stretch_matches_the_semi_analytical_solution | stretch under a follower end pressure | semi-analytical (scalar root) | <= 1e-10 | fast | code verification |
| nl_elastica | independent_same_author | test_nonlinear.py::test_v5_large_deflection_cantilever_elastica | tip displacement | _elastica.py | v <= 5e-3, u <= 1e-2 at n = 16 | slow | solution verification |
| deng_pnorm_after_mma | published | test_published_values.py::test_deng_cantilever_published_value_is_after_the_first_mma_step | p-norm after one MMA step (post hoc) | Deng, Vulimiri & To 2021 §6.2 | relative <= 5e-3 | fast | code verification |
| topbuck250_wall | published | test_published_values.py::test_topbuck250_wall_toporlogy_equals_the_code | load factor of the solid wall against the published code | ferrari_sigmund_guest_2021 §5.2 | relative <= 1e-8 | slow | code verification |
| t10_mesh_convergence | mms | test_t10_convergence.py::test_the_same_cantilever_converges_on_fine_meshes_and_not_on_coarse_ones | three-grid GCI verdict | celik_2008 | CONVERGED on fine, NOT CONVERGED on coarse | slow | solution verification |
| taylor_t1 | gradient | test_taylor_remainder.py::test_t1_taylor_orders | Taylor remainder order of 11 responses | docs/olcumler/dogrulama_turu.md T | two consecutive p in (1.8, 2.2) | fast | code verification |
| gradients_compliance | gradient | test_gradients.py::test_compliance_single_case | compliance gradient | five-point finite difference | relative <= 1e-6 | fast | code verification |
| constitutive_ad_oracle | internal_oracle | test_constitutive.py::test_p1_energy_stress_tangent_match_the_ad_oracle | SVK / neo-Hooke energy, PK2 stress, tangent (3-D, plane strain, plane stress) | torch autograd of the energy (core.constitutive.energy_oracle) | psi, S <= 1e-11; C <= 1e-10 relative | fast | code verification |
| j2_uniaxial_cyclic | analytic | test_constitutive.py::test_j2_cyclic_uniaxial_closed_form_and_elastic_unloading | J2 uniaxial stress, cyclic, isotropic hardening | closed form (1-D isotropic hardening, leg by leg) | stress <= 1e-10 sigma_y; alpha <= 1e-10 eps_y | fast | code verification |
| j2_consistent_tangent | gradient | test_constitutive.py::test_j4_consistent_tangent_matches_finite_difference | J2 algorithmic tangent (linear and Voce hardening) | central finite difference of the return map | relative <= 1e-6 | fast | code verification |
| j2_fe_homogeneous_bar | internal_oracle | test_nonlinear_solvers.py::test_j7_homogeneous_bar_matches_the_material_point | FE J2 bar (Q4 plane strain, H8): loading and unloading strain | mixed-control material point driver (core.constitutive.drive_material_point) | relative <= 1e-9 | fast | code verification |
| truss_snap_through | analytic | test_nonlinear_solvers.py::test_a1_a3_arc_length_traces_the_truss_snap_through | arc-length path of the shallow two-bar truss through both limit points | closed form P(w) (tests/toporlogy/_truss.py) | |lambda - P(w)/P_ref| <= 1e-9; det K sign 100 % | fast | code verification |
| fe_arc_length_vs_load_control | internal_oracle | test_nonlinear_solvers.py::test_a5_fe_arc_length_matches_load_control | arc-length path of a stocky cantilever (SVK) | load control at the same load factors | relative <= 1e-7 | fast | code verification |
| end_strain_energy_taylor | gradient | test_nonlinear_solvers.py::test_t1_t2_end_strain_energy_taylor_remainder | end strain energy gradient (fixed cutoff) | Taylor remainder order | two consecutive orders in [1.8, 2.2]; x1.01 control <= 1.3 | fast | code verification |
| spring_bar_symmetric_bifurcation | analytic | test_bifurcation.py::test_s1_s2_symmetric_bifurcation_located_and_classified | located critical load and classification of a spring-bar model (symmetric bifurcation) | closed form lambda_c = k_a (L - sqrt(L^2 - 4 k_r / k_a)) / 2 (docs/olcumler/catallanma_onkayit.md) | relative <= 1e-8; |phi^T q| / |q| <= 1e-8 | fast | code verification |
| spring_bar_secondary_branch | analytic | test_bifurcation.py::test_s3_symmetric_branch_switch | secondary branch after switching at the spring-bar bifurcation | closed form lambda_S(theta) (docs/olcumler/catallanma_onkayit.md) | <= 1e-9 lambda_c | fast | code verification |
| truss_limit_point_location | analytic | test_bifurcation.py::test_t1_t2_truss_limit_points | located limit points of the shallow two-bar truss | closed form P_max, w_1,2 = h (1 -/+ 1/sqrt 3) (tests/toporlogy/_truss.py) | |lambda -/+ 1| <= 1e-8; |w - w_1,2| <= 1e-6 h | fast | code verification |
| neml_inelastic_laws | external_solver | test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress | stress, tangent and plastic strain of nine laws along 47 histories | NEML 1.5.4 (docs/foundations/prereg/SB4_neml.md) | relative: stress 1e-9, tangent 1e-7, strain 1e-9; where the tangent has one value (NL2b) | fast (own environment: Python 3.11 and NEML) | code verification |
| open_hole_im7_8552 | experimental | test_open_hole.py::test_vo4_smaller_holes_agree_as_well | tensile strength of a laminate with holes of 3.2, 6.35 and 12.7 mm, no fitted number | wisnom_2010 Table 1, one row (docs/foundations/prereg/SB5_measured_data.md) | band of 2 s from the scatter of tests and model; the hole of 3.2 mm is overestimated by 9.5 % (VO4b) | fast | validation |
| open_hole_im7_8552_large | experimental | test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage | the same with a hole of 25.4 mm | wisnom_2010 Table 1, one row (docs/foundations/prereg/SB5_measured_data.md) | band of 2 s from the scatter of tests and model | fast | validation |
| in625_orientation_blind | experimental | test_in625_orientation.py::test_vi1_the_held_out_angles_lie_in_the_band | yield stress of printed IN625 at 30 and 60 degrees, Hill 1948 from 0, 45 and 90 degrees | Moser et al. 2024, doi 10.1007/s40192-023-00333-3 (docs/foundations/prereg/SB5b_in625_orientation.md) | band of 2 s at 30 degrees; at 60 degrees Hill misses it, and straight lines predict better (VI5) | fast | validation |
| nafems_part_analysis | published | test_fe_benchmarks.py::test_bm1_to_bm4_nafems_stress_and_temperature | stress of LE1, LE10 and LE11, temperature of T4, each from an analysis file | nafems_1990 targets as other programs publish them; the document itself was not available (docs/foundations/prereg/GA10_benchmarks.md) | 0.5, 3, 1.5 and 0.2 % of the target; 0.3, 3, 1 and 0.1 % of NGSolve or of the exact series | fast | solution verification |
| nafems_fv32_part_analysis | published | test_fe_benchmarks.py::test_bm5_nafems_frequencies | six natural frequencies of the tapered membrane with triangles of a drawing | nafems_1990 targets as other programs publish them (docs/foundations/prereg/GA10_benchmarks.md) | 0.15 %, all from above | fast | solution verification |
| ngsolve_nafems | external_solver | test_fe_benchmarks.py::test_bm6_references_by_ngsolve | converged values of LE1, LE10, LE11 and FV32 with cells of order 5 to 10 | NGSolve 6.2 (Python package) | repeats the stored values to 1e-5, LE10 to 1e-3 | fast | solution verification |
| calculix_supports_and_loads | external_solver | test_mesh_model.py::test_bc11_calculix | displacements and reactions of a part with supports, a tie, weight, pressure and temperature on the same mesh | CalculiX 2.21 (ccx) | see docs/foundations/prereg/GA4_boundary_conditions.md | fast | code verification |
| calculix_heat_and_modes | external_solver | test_fe_benchmarks.py::test_bm7_heat_in_calculix | temperatures on the same irregular mesh of T10, with a flux and with convection | CalculiX 2.21 (ccx) | 2e-6; 2e-3 with convection, which CalculiX integrates with three points per face | fast | code verification |
| elliptic_hole | analytic | test_curves.py::test_cu5_elliptic_hole | largest stress at an elliptic hole in a wide plate, axis ratio 2 and 0.5 | inglis_1913 1 + 2 a/b | 1 % | fast | solution verification |
| tied_lap_joint | internal_oracle | test_found_by_use.py::test_fu2_bond_over_part_of_a_face | energy of a tab bonded to the end of a plate, meshes that do not fit, either face as slave | the same joint as one mesh (docs/foundations/prereg/GA13_found_by_use.md) | 2 % | fast | code verification |
| thick_sphere_in_tetrahedra | analytic | test_solid_meshes.py::test_sm6_thick_sphere | displacement of a thick sphere under pressure, filled with T10 from its shape | closed form (Lamé) | 0.5 % | fast | solution verification |
| written_benchmarks | analytic | test_benchmark_manifests.py::test_v02_5_first_five | the benchmarks of science/benchmarks: bar, hole in a plate, slab and warmed bar, plastic metal, oscillator | closed form, in the files | in the files, with the reason of each | fast | solution verification |
| every_element | analytic | test_element_checks.py::test_c02_2_all_elements | twelve checks of every element: patch, motions, mass, loads, assembly, numbering, turning, refusal, order | closed form and manufactured solutions (docs/foundations/prereg/FD_C02_elements.md) | 1e-12, 1e-10 for the patch, 0.2 for the order | fast | code verification |
| mesh_cells_in_scikit_fem | external_solver | test_element_checks.py::test_c02_5_benchmarks | stiffness and displacements of the seven cells of a distorted mesh | scikit-fem 12.0.2, through science/benchmarks/C02-other-code.yaml | 1e-12 of the matrix, 1e-10 of the displacements | fast | code verification |
| linear_systems_of_every_class | analytic | test_linear_system.py::test_s01_1_every_method_that_fits | solutions of systems of every class (spd, Hermitian, indefinite, complex symmetric, general) of the library | known solutions; definiteness against eigenvalues, null spaces against the pseudo-inverse | backward error 1e-10 (elimination), 1e-8 (iterations) | fast | code verification |
| flexible_gmres | analytic | test_linear_system.py::test_s02_1_smallest_residual | residual after each step, real and complex | dense least squares over the Krylov space; SciPy gmres | 1e-9; 1e-6 | fast | code verification |
| tension_then_shear_of_a_tube | analytic | test_material_point.py::test_m01_2_tension_then_shear | axial and shear stress of a metal without hardening in plane stress, up to 200 steps | closed form (Prandtl and Reuss, docs/foundations/prereg/FD_M01_point.md) | 0.5 % of the yield stress, order 0.9 | fast | code verification |
| strip_with_a_hole_beyond_yield | external_solver | test_material_point.py::test_m01_6_calculix | force on a strip with a hole in plane stress, four displacements up to far beyond yield | CalculiX 2.21 (ccx) on the same quadrilaterals, CPS4 | 2 % (measured 0.7 %) | fast | code verification |
| beams_in_closed_form | analytic | test_frame.py::test_fr2_no_locking | deflection of a cantilever with shear, slenderness 1 to 1e4, one and eight members | closed form (Timoshenko's beam) | 1e-9, 1e-6 above slenderness 100 (measured 2e-13) | fast | code verification |
| warping_in_closed_form | analytic | test_frame.py::test_fr12_a_torque_and_an_end_that_cannot_warp | twist of an open thin-walled bar with one or two ends that cannot warp | closed form of Vlasov's equation | 1e-7 at the ends, 1e-6 between them | fast | code verification |
| warping_between_two_plates | internal_oracle | test_cross_sections.py::test_sc7c_bars_between_plates_that_twist | twist of short bars whose ends cannot warp: rectangle, box, I section, channel | T10 cells | 4 % at a length of 2 sections, 2 % at 4 (measured 3.3 and 1.4 %) | slow | solution verification |
| columns_that_turn | analytic | test_frame.py::test_fr12_a_column_that_bends_and_turns | buckling of a column whose shear centre is not its centroid | closed form for pinned ends, one axis of symmetry | 1e-4 with 8 members (measured 4e-5) | fast | code verification |
| torsional_frequency_with_warping | analytic | test_frame.py::test_fr12_frequencies_of_torsion | first frequency of torsion of a cantilever of open section, 1 to 8 members | root of the determinant of the closed solution | order 3.2 to 4.2; 1e-5 with 8 members (measured 2.5e-6) | fast | code verification |
| space_frames_in_pyfe3d | external_solver | test_frame.py::test_fr3_a_frame_in_pyfe3d | stiffness and mass of random frames in space, four sections, offsets of the centroid | pyfe3d 0.12.3, BeamC | 1e-10 of the scaled matrices (measured 3e-14) | fast | code verification |
| sections_on_a_mesh | analytic | test_frame.py::test_fr4_sections_in_closed_form | torsion constant and shear factors of rectangles and tubes | Saint-Venant's problems solved with Q9 cells | 2e-4 and 5e-4 | fast | code verification |
| tube_under_pressure_axisymmetric | analytic | test_axisymmetric.py::test_ax3_tube_under_pressure | displacement, hoop stress and end force of a thick tube, T3, T6, Q4, Q9 | closed form (Lame) | order 1.8 and 2.8, 1 % on the last mesh | fast | code verification |
| nafems_le11_axisymmetric | external_solver | test_axisymmetric.py::test_ax7_nafems_le11_from_a_file | stress along the axis at A of a hot body of revolution, 648 T6 | NGSolve -105.669 MPa; target -105 MPa | 0.5 %; 1.5 % (measured 0.013 %) | fast | code verification |
| sphere_axisymmetric_calculix | external_solver | test_axisymmetric.py::test_ax7_a_sphere_in_calculix | displacements of a sphere under pressure on the same triangles | CalculiX 2.21 (ccx), CAX6 | 2e-3 (measured 1.6e-3) | fast | code verification |
| section_forces_by_statics | analytic | test_sections.py::test_tl1_a_cut_carries_what_acts_behind_it | force and moment in straight and oblique cuts of a block on uneven meshes, T4, T10, H8 | statics | 1e-9 of the load | fast | code verification |
| section_forces_of_a_portal | independent_same_author | test_sections.py::test_tl3_a_portal_as_members_and_as_a_part | N, V, M in five cuts of a closed frame meshed with T6 | the same frame as members | 3 % (measured 1.3 %) | fast | code verification |
| linear_stress_beside_a_corner | analytic | test_sections.py::test_tl6_beside_a_sharp_corner | membrane and bending stress in a wall that begins in a sharp corner, cells of 2 to 0.05 mm | statics | 1e-6 | fast | code verification |
| faces_inside_a_solid_in_calculix | external_solver | test_sections.py::test_tl7_forces_on_inner_faces_in_calculix | force and moment on faces inside a T10 mesh | CalculiX 2.21 (ccx), *SECTION PRINT | 3 % (measured 1.4 %) | fast | code verification |
| a_part_in_calculix | external_solver | test_crosscheck.py::test_op1_same_cells | displacements, forces and stresses of every node and cell, six cells, five kinds of load | CalculiX 2.21 (ccx) | 1e-5 (measured 4e-7) | fast | code verification |
| equations_in_calculix | external_solver | test_crosscheck.py::test_op3_equations | a rigid face, a tie of meshes that do not fit, an oblique support with a given motion | CalculiX 2.21 (ccx), *EQUATION | 1e-5 (measured 3e-7) | fast | code verification |
| frequencies_with_its_mass_points | external_solver | test_crosscheck.py::test_op5_the_mass_is_the_only_difference | four natural frequencies with each of six cells | CalculiX 2.21 (ccx), *FREQUENCY | 1e-5 (measured 4e-7) | fast | code verification |
| limit_loads_of_tubes_and_spheres | analytic | test_limit_loads.py::test_ll2_collapse_pressures | last pressure an ideally plastic tube or sphere carries, seven cells, two meshes | 2/sqrt(3) sy ln(b/a) and 2 sy ln(b/a) | 1 % quadratic, 3 % linear cells (measured 0.2 % and 2 %) | fast | code verification |
| notched_strip_limit_load | analytic | test_limit_loads.py::test_ll4_a_strip_with_two_deep_notches | limit force of a strip with two deep notches in plane strain, Q4, Q9, T6 | slip lines: (2 + pi) k b | 0.99 to 1.05 (measured 1.013 to 1.042) | fast | code verification |
| plain_plastic_cells_in_calculix | external_solver | test_limit_loads.py::test_ll6_plain_cells_in_calculix | J2 loaded and released with the full change of volume, H8 and Q4 | CalculiX 2.21 (ccx), C3D8 and CPE4 | 1e-5 (measured 5e-7) | fast | code verification |
| elastica_on_a_mesh | analytic | test_part_history.py::test_nh6_a_cantilever_that_bends_far | tip of a slender cantilever at P L^2/(E I) = 2, 5, 10, Q9 and T6 | elliptic integrals | 5e-3 of the length (measured 1.1e-4) | fast | code verification |
| rubber_tube_blown_up | analytic | test_part_history.py::test_nh6_a_rubber_tube_blown_up | stretch of a rubber tube under a pressure that follows its wall | closed form for an incompressible tube | 1 % (measured 0.03 %) | fast | code verification |
| plastic_part_in_calculix | external_solver | test_part_history.py::test_nh7_plasticity_in_calculix | J2 loaded and released, T10, T4, T6, T3: displacement, force, stress, plastic strain | CalculiX 2.21 (ccx) | 1e-5 (measured 4e-7) | fast | code verification |
| large_displacements_in_calculix | external_solver | test_part_history.py::test_nh7_large_displacements_in_calculix | a force and a pressure that follows, T10 and T6, 23 and 33 of 100 mm | CalculiX 2.21 (ccx), NLGEOM | 1e-5 (measured 2.3e-7) | fast | code verification |
| autofrettage_in_calculix | external_solver | test_part_history.py::test_nh7_a_tube_in_calculix | tube pressed beyond yield and released: radial displacement, hoop stress inside | CalculiX 2.21 (ccx), CAX6 | 1 % (measured 0.12 %) | fast | code verification |
| columns_in_five_ways | analytic | test_stability.py::test_bk2_columns | first buckling load of a column with five kinds of ends, T6 and Q9 | Euler with shear after Engesser | 0.5 % (measured 0.19 %) | fast | code verification |
| plate_on_four_edges_buckles | analytic | test_stability.py::test_bk4_a_plate | first and second buckling load of a square plate, T10, side over thickness 40 | 4 pi^2 D / a^2 with shear | 2 % (measured 0.5 %) | fast | code verification |
| ring_in_water | analytic | test_stability.py::test_bk5_a_ring_in_water | outer pressure at which a ring buckles, turning and straight | 3 E I / R^3 and 4 E I / R^3 (R/R_o)^2 | 1 % (measured 0.09 %) | fast | code verification |
| force_beside_a_column | analytic | test_stability.py::test_bk7_a_force_on_a_mast | column with a force on a rigid arm above or below its head | k L tan(k L) = L / e | 0.5 % (measured 0.07 %) | fast | code verification |
| narrow_beam_moves_sideways | independent_same_author | test_stability.py::test_bk7_a_narrow_beam_moves_sideways | end force at three heights at which a narrow cantilever moves sideways | one-dimensional problem with torsion and warping | 2 % (measured 1.1 %) | fast | code verification |
| strip_vibrates_while_it_turns | independent_same_author | test_stability.py::test_bk8_a_blade_that_turns | frequency of a strip clamped at the axis of its turn | one-dimensional problem | 0.5 % (measured 0.06 %) | fast | code verification |
| buckling_in_calculix | external_solver | test_stability.py::test_bk10_the_same_cells_in_calculix | three factors, also with a held load, and frequencies under load, five cells | CalculiX 2.21 (ccx), *BUCKLE | 1e-5 (measured 3e-7) | fast | code verification |
| failure_criteria_in_closed_form | analytic | test_failure_limits.py::test_fc1_where_each_criterion_is_one | stress at which six criteria reach 1 in five states | closed forms | 1e-13 | fast | code verification |
| failure_criteria_in_any_axes | independent_same_author | test_failure_limits.py::test_fc2_any_stress_in_any_axes | six criteria for 400 random stresses in random axes | principal stresses by a Jacobi iteration in long numbers | 1e-13 (measured 4e-15) | fast | code verification |
| tresca_stress_at_a_bore | analytic | test_failure_limits.py::test_fc6_a_tube_and_a_strip_that_is_warm | Tresca stress at the bore of a tube under pressure | 2 p b^2 / (b^2 - a^2) | 1 % (measured 0.03 %) | fast | code verification |
| flat_arch_snaps | analytic | test_crooked_parts.py::test_pf2_an_arch_that_snaps | last load of a history of a flat sine arch, Q9 | largest load of the symmetric path of a sine arch | 5 % (measured 1.0 %) | fast | code verification |
| arch_tips_over | analytic | test_crooked_parts.py::test_pf2_an_arch_that_tips_over | load that three crooked arches carry, and the power of their deviation | second Euler load of the thrust; power 2/3 | 5 % and 10 % (measured 2.9 % and 2 %) | fast | code verification |
| crooked_metal_column | analytic | test_crooked_parts.py::test_pf3_first_yield_after_perry | load at which a crooked column of a metal begins to yield | Perry's formula | 5 % (measured 1.5 %) | fast | code verification |
| crooked_column_in_calculix | external_solver | test_crooked_parts.py::test_pf4_the_same_crooked_column_in_calculix | crooked column at 0.9 of its buckling load, T6 and Q4 | CalculiX 2.21 (ccx), NLGEOM | 1e-5 (measured 1.7e-7) | fast | code verification |
| stress_carries_the_force | analytic | test_result_files.py::test_rf2_the_points | stresses at the integration points in the file, T6, Q4, T10 | force on the end times the length (virial of a part at rest) | 1e-9 | fast | code verification |
| results_in_turned_axes | analytic | test_result_files.py::test_rf5_other_axes | stresses of a part and its loads turned by 90 degrees | the same stresses, turned | 1e-10 | fast | code verification |
| whole_path_of_an_arch | analytic | test_beyond.py::test_bl1_the_whole_path_of_an_arch | load over displacement of a flat sine arch, from rest through both extreme loads, Q9 | two terms: bending and thrust, a cubic | 5 % of the limit load (measured 1.1 %) | fast | code verification |
| bar_after_its_largest_load | analytic | test_beyond.py::test_bl2_a_bar_until_it_would_neck | load over elongation of a bar of a metal with hardening, beyond Considère's load | logarithmic elasticity and linear hardening | 1e-6 (measured 2e-12) | fast | code verification |
| balloon | analytic | test_beyond.py::test_bl4_a_balloon | pressure over radius of a rubber sphere to three times its size, T10, pressure that follows | neo-Hooke without change of volume | 2 % of the largest pressure (measured 0.9 %) | fast | code verification |
| ideal_metal_stands_still | analytic | test_beyond.py::test_bl5_an_ideal_metal_stands_still | pressure of a tube of an ideal metal at 20 times the displacement of first yield | (2/sqrt 3) sigma_y ln(b/a) | 1.5 % (measured 1e-5) | fast | code verification |
| arch_beyond_its_limit_load_in_calculix | external_solver | test_beyond.py::test_bl3_the_same_displacement_in_calculix | arch under a force on a node, at and beyond its limit load, T6 and Q4 | CalculiX 2.21 (ccx), NLGEOM, the displacement given | 1e-5 (measured 4e-7) | fast | code verification |
| mean_beside_a_hole | analytic | test_notches.py::test_nt3_a_hole | largest stress at a round hole and means over 0.1, 0.3 and 1 radius at its edge, T6 and Q9 | Kirsch's field, integrated over the whole disc | 3 % and 1 % (measured 0.18 % and 0.17 %) | fast | code verification |
| mean_at_a_sharp_corner | analytic | test_notches.py::test_nt4_a_sharp_corner | means over 0.5, 0.1 and 0.02 at a corner of 270 degrees, Q9 | field of a wedge with free faces (Airy's function) | 1 % (measured 0.54 %) | fast | code verification |
| stress_of_a_corner_grows | analytic | test_notches.py::test_nt4_the_largest_stress_of_the_mesh | largest stress of three meshes at a sharp corner | 2^(1 - 0.5445) for cells of half the size | 10 % (measured 1 %) | fast | code verification |
| mean_in_bending | analytic | test_notches.py::test_nt6_bending | mean over a half disc and a half ball at the surface of a bent bar | depths 4 r / (3 pi) and 3 r / 8 | 0.5 % (measured 0.26 %) | fast | code verification |
| elliptic_hole_in_a_part | analytic | test_notches.py::test_nt5_an_elliptic_hole | largest stress at an elliptic hole 2:1 | 1 + 2 a / b = 5 | 1 % (measured 0.2 %) | fast | code verification |
| printed_numbers_of_a_handbook | published | test_material_records.py::test_mr16_the_printed_numbers | modulus, density and A- and B-basis strengths of 6061-T6 sheet as an analysis uses them | MIL-HDBK-5J, Table 3.6.2.0(b1) | 1e-12 (measured 2e-16) | fast | code verification |
| stiffness_at_77_kelvin | published | test_material_records.py::test_mr17_at_77_kelvin | Young's modulus and expansion of 6061-T6 at 77 K in an analysis | equations of NIST | 1e-9 and 1e-6 (measured 2e-16 and 1.1e-9) | fast | code verification |
| pipe_with_a_table_of_conductivity | analytic | test_heat_in_time.py::test_hl2_pipe_with_a_table | pipe with k(T) in three pairs, held inside, convection outside | Kirchhoff transform and one scalar equation | 1e-4 (measured 8.8e-8) | fast | code verification |
| slab_heated_suddenly | analytic | test_heat_in_time.py::test_hl4_slab_against_the_series | held surface and convection with Biot number 1, Fourier numbers 0.1 and 0.5 | series of the slab | 1 % of the jump (measured 0.27 %) | fast | code verification |
| two_materials_heated_by_gas | independent_same_author | test_heat_in_time.py::test_hl6_two_materials_against_finite_volumes | k(T) and c(T) in time, two materials | finite volumes with SciPy's BDF | 0.5 % of the range (measured 0.13 %) | fast | code verification |
| heating_with_tables_in_calculix | external_solver | test_heat_in_time.py::test_hl8_calculix | k(T), c(T) in time on an irregular mesh of T10 | CalculiX 2.21 | 1 % of the range (measured 0.16 %) | fast | code verification |
| stress_of_a_quenched_strip | analytic | test_heat_in_time.py::test_hl14_stress_of_a_quenched_strip | stress at surface and middle 0.1 diffusion times after a jump | E alpha (mean T - T) with the series | 2 % of E alpha dT (measured 0.1 %) | fast | code verification |
| ring_that_is_hot_inside | analytic | test_thermal_stress.py::test_hq3_ring | hoop stress at both edges with alpha(T), and with E(T) | closed solution for any strain of r; equations of the ring with SciPy's solve_bvp | 0.5 % (measured 0.06 and 0.34 %) | fast | code verification |
| warm_solid_with_tables_in_calculix | external_solver | test_thermal_stress.py::test_hq4_calculix | displacements with E(T) and alpha(T), warm and pulled | CalculiX 2.21 | 1 % (measured 0.30 %) | fast | code verification |
| strip_of_two_materials | analytic | test_thermal_stress.py::test_hq10_two_materials | curvature of a heated strip, alpha(T) and E(T) in both layers | theory of composite beams | 1 % (measured 0.016 %) | fast | code verification |
| warm_column | analytic | test_thermal_stress.py::test_hq5_warm_column | buckling factor of a column between walls that gets warm | pi^2 h^2 / (12 L^2) over the free strain | 1 % (measured 0.13 %) | fast | code verification |
| cycle_counts_of_two_packages | external_solver | test_part_life.py::test_lp2_repeated_histories_in_two_other_codes | cycles of 300 histories that repeat without end | rainflow 3.3.0 and fatpack 1.3.0 | 1e-12 (no difference) | fast | code verification |
| damage_of_a_record | external_solver | test_part_life.py::test_lp5_a_record_against_another_code | damage of a bar under 400 states of one load, Goodman, Miner | fatpack 1.3.0: count, mean, line and sum | 1e-9 (measured 2.3e-13) | fast | code verification |
| life_beside_a_hole | analytic | test_part_life.py::test_lp9_finer_cells_and_the_interval | life at the edge of a hole in a pulled plate | Kirsch: three times the load | 2 % in cells of 0.05 of the radius (measured 1.0 %) | fast | code verification |
| tension_and_shear_out_of_phase | analytic | test_part_life.py::test_lp7_out_of_phase | amplitude of the worst plane, normal and shear | closed form over the angle of the plane | 1e-5 (measured 5.6e-6) | fast | code verification |
| volumes_of_step_files | analytic | test_cad_meshes.py::test_cm1_volumes_and_areas | volumes of nine solids read from STEP files and meshed with curved T10 cells | closed forms | 1e-3 (measured 1.2e-4) | fast | code verification |
| hollow_sphere_from_a_step_file | analytic | test_cad_meshes.py::test_cm8_a_hollow_sphere | displacement and hoop stress at the inside of a sphere under inner pressure | Lame | 0.2 and 2 % in cells of a tenth of the radius (measured 0.10 and 0.98 %) | fast | code verification |
| rubber_on_the_same_cells | external_solver | test_rubber.py::test_ru8_the_same_cells_in_ngsolve | forces of a bonded pad of rubber, pressed by 20 % and sheared by 30 %, H8 and T11 | NGSolve: the same corners, own functions, derivatives and equations (u, volume, mean stress) | 1e-10 (measured 2.2e-14) | fast | code verification |
| cook_membrane_of_rubber | external_solver | test_rubber.py::test_ru7_cook_in_ngsolve | displacement of Cook's membrane at large strains, bulk modulus 2 and 5000 times the shear modulus | NGSolve on its own mesh, order 4 with a continuous mean stress | 0.5 % Q9, 1 % T7, 2 % Q4 (measured at most 0.13, 0.62, 0.69 %) | fast | code verification |
| spinning_tube_that_keeps_its_volume | analytic | test_rubber.py::test_ru6_a_spinning_tube | displacement, mean stress and hoop stress of a turning tube, nu = 0.4999 | closed solution in plane strain | 1 % (Q4 5 %), order 1.4 (Q4 0.8) | fast | code verification |
| tube_of_rubber_in_four_steps | analytic | test_rubber.py::test_ru9_a_tube_blown_up | inner radius of a tube blown up to 1.5 times its size, bulk modulus 10 000 times the shear modulus | closed form of an incompressible Mooney-Rivlin tube | 1 % (measured 0.20 %) | fast | code verification |
| ideal_metal_tube_widened | analytic | test_rubber.py::test_ru11_a_tube_that_flows | pressure of an ideally plastic tube at large strains | (2/sqrt 3) yield stress ln(b/a) with the radii of now | 2 % (measured 0.38 %) | fast | code verification |
| products_without_a_matrix | internal_oracle | test_matrix_free.py::test_mf1_products | stiffness times random vectors on uneven and curved meshes, nine kinds of cells | the assembled matrix | 1e-13 (measured 8.0e-15) | fast | code verification |
| bar_of_four_materials | external_solver | test_matrix_free.py::test_mf4_a_bar_of_blocks | displacements and energy of a bar of 32 blocks, moduli 1 to 1000, 15 000 and 107 000 unknowns | direct solver | 1e-7 and 1e-9 (measured 1.0e-10 and 6.7e-11) | fast | code verification |
| memory_of_a_large_solution | internal_oracle | test_matrix_free.py::test_mf5_half_a_million_unknowns | largest memory and time for 540 675 unknowns | the same solution with the assembled matrix | a third and 1.5 times (measured 0.11 and 0.67) | slow | code verification |
| numbers_of_a_rubber_two_ways | analytic | test_calibration.py::test_cl5_two_other_ways_to_fit | numbers and error bars of four laws of rubber from invented tests | normal equations on closed forms, MINPACK | 1e-2 of an error bar (measured 1.1e-4) | fast | code verification |
| error_bars_against_chance | analytic | test_calibration.py::test_cl4_error_bars_are_as_large_as_they_should_be | distance of the fitted from the true numbers over 60 draws of the scatter | chi-square distribution | four standard deviations of the mean (measured 2.16 for 2 and 3.14 for 3) | fast | code verification |
| force_with_a_calibrated_card | internal_oracle | test_calibration.py::test_cl9_the_card_in_a_part | force on a cell that uses the card of a calibration, seven laws | the law of the fit | 1e-7 | fast | code verification |
| strips_of_a_directional_metal | analytic | test_directional_yield.py::test_dy2_strips_at_an_angle | plastic strain, elongation and r-value of strips cut at five angles from a sheet and from a printed metal | flow rule of Hill (1948) written from the definition | 1e-6 (measured 1.2e-11) | fast | code verification |
| tube_with_normal_anisotropy | analytic | test_directional_yield.py::test_dy5_a_tube_of_a_metal_with_its_own_way_through_the_thickness | largest pressure of a tube of an ideal metal in plane strain, r = 0.4, 1 and 4 | yield stress sqrt(2 (1 + r)/(1 + 2 r)) ln(b/a), derived in the registration | 1 % (measured 0.16 %) | fast | code verification |
| bar_strained_back_and_forth | analytic | test_calibration.py::test_cl13_the_spacing_of_the_points_does_not_matter | stress of a bar of Chaboche's law along a path with five turns | rate equations integrated by SciPy (DOP853); implicit steps of the library, extrapolated | 1e-6 MPa (measured 3.1e-10); 0.3 MPa (measured 0.04) | fast | code verification |
| first_terms_of_large_displacements | analytic | test_assumptions.py::test_as2_closed_forms_of_beams | share of the second and third term for a strut and a strip between walls | 3/2 P int(w'^2) and the energy of the mean stretch, Euler-Bernoulli | 1 % and 2 % (measured 0.03 % and 1.3 %) | fast | code verification |
| ring_in_water_turning_share | analytic | test_assumptions.py::test_as5_a_ring_in_water | what a pressure that turns adds to the ovalising of a ring | 3 E I/R^3 against 4: 2/9 of the second term | 1 % (measured 0.05 %) | fast | code verification |
| neck_of_a_strip | external_solver | test_state_transfer.py::test_lp1_a_neck_in_calculix | width of the neck and force of a strip in plane strain at a plastic strain of 1.15 | CalculiX 2.21, the same cells, steps of both extrapolated | 2 % (measured 0.6 %) | slow | code verification |
| tearing_of_a_bar | analytic | test_state_transfer.py::test_lp4_a_crack_band_keeps_the_work | work of tearing a bar on three meshes | fracture energy times area | 0.5 % (measured 0.22 %) | fast | code verification |
| goal_of_a_part | internal_oracle | test_goals_degrees_histories.py::test_gq3_the_mesh_for_a_number | displacement, force of a support and motion of a point on meshes made for them to 0.1 % | the same goals to 2e-5 | 0.15 % (measured 0.10 %) | fast | code verification |
| history_on_its_own_mesh | internal_oracle | test_goals_degrees_histories.py::test_ha3_refined_on_the_way | stress and strain of notched bars pulled beyond yield and released, meshes made on the way | a mesh about 25 times finer | 4.2 % (measured 4.0 %) | fast | code verification |
| thin_plate_sweep | analytic | test_thin_cells.py::test_tc2_supported_plate_from_10_to_1000 | deflection of a supported square plate of 1/10 to 1/1000, thin H8 cells | double series with shear | 3 % (measured 0.9 %) | fast | code verification |
| thin_shells | published | test_thin_cells.py::test_tc3_published_shells | roof, hemisphere with a hole, twisted beam, pinched cylinder with thin H8 cells | MacNeal and Harder 1985 and later corrections | 1 %; cylinder 3 % (measured 0.5 %; 1.2 %) | fast | code verification |
| thin_panel_calculix | external_solver | test_thin_cells.py::test_tc4_a_panel_with_a_hole_in_calculix | displacements of a bent and twisted panel with a hole | CalculiX, C3D10 | 2 % (measured 0.8 %) | fast | code verification |
| channel_that_twists | analytic | test_thin_cells.py::test_tc10_a_channel_buckles_by_twisting | buckling of a channel by bending and by twisting | Vlasov's equations of thin-walled bars | 3 % (measured 1.5 %) | fast | code verification |
| laminate_exact | analytic | test_layered_solids.py::test_lm2_deflection_of_supported_plates | deflection of supported laminates and a sandwich, a/h 4 to 100 | three-dimensional elasticity (state space in every ply) | 3 % (measured 1.6 % from a/h = 10 on) | fast | code verification |
| joint_exact | analytic | test_layered_solids.py::test_lm9_the_stress_of_a_joint | shear and normal stress between two plies at every node | three-dimensional elasticity | 4 % (measured 0.6 to 3.8 %) | fast | code verification |
| wound_ring | analytic | test_layered_solids.py::test_lm5_a_ring_with_hoop_and_axial_plies_under_pressure | three orthotropic rings under pressure | Lekhnitskii's solution for each ring | 1 % and 2 % (measured 0.14 and 0.05 %) | fast | code verification |
| laminate_calculix | external_solver | test_layered_solids.py::test_lm6_the_same_cells_in_calculix | off-axis plies, bent and heated, same T10 cells | CalculiX | 1e-4 (measured 3e-7) | fast | code verification |
| round_crack | analytic | test_crack_front.py::test_cf3_a_round_crack | K_I, K_II, K_III along a round crack under tension, pressure on its faces and shear | closed solutions for an endless body | 5 % (measured 4.5 %, finer 2.8 %) | fast | code verification |
| edge_crack | published | test_crack_front.py::test_cf5_an_edge_crack_from_a_file | K_I of an edge crack over 0.3 of a strip | polynomial of the handbooks (Tada) | 1 % (measured 0.9 %) | fast | code verification |
| slanted_crack | analytic | test_crack_front.py::test_cf6_a_slanted_crack_from_a_file | K_I and K_II at both tips of a crack at 45 degrees | closed form | 2 % (measured 0.3 %) | fast | code verification |
| crack_energy | internal_oracle | test_crack_front.py::test_cf4_the_energy_of_a_growing_crack | J and K along the front of an edge crack in a block | difference of the energies of three lengths | 2 and 4 % (measured 0.6 and 1.6 %) | fast | code verification |
| goal_force_closed | analytic | test_goals_degrees_histories.py::test_gq6_a_thick_tube | estimated over true error of the force that widens a thick tube | Lamé | 0.6 to 1.4 (T3), 0.7 to 1.3 (T6) | fast | code verification |
| history_error_sphere | analytic | test_goals_degrees_histories.py::test_ha6_a_hollow_sphere | estimated over true error of a perfectly plastic hollow sphere | Hill 1950 | 0.6 to 1.4 (measured 0.91, 0.98) | fast | code verification |
| roof_of_a_shell | published | test_shells_shapes_stresses.py::test_sh7_hinged_roofs | largest load and snap-back of hinged roofs, 12.7 and 6.35 thick | tables of Sze, Liu and Lo 2004 | 5 % (measured 2.3 and 0.1 %) | fast | code verification |
| ring_and_hemisphere | published | test_shells_shapes_stresses.py::test_sh5_a_slit_ring | slit ring plate whose cut edges are lifted by 17, at three loads | table of Sze, Liu and Lo 2004 | 3 % (measured 2.3 %) | fast | code verification |
| roof_in_calculix | external_solver | test_shells_shapes_stresses.py::test_sh8_a_roof_in_calculix | the path of the roof over its limit point | CalculiX, C3D20R | 2 % of the largest load (measured 1.2 %) | fast | code verification |
| elastica_of_thin_cells | analytic | test_shells_shapes_stresses.py::test_sh4_a_cantilever | cantilever bent to two thirds of its length | elastica (Bisshopp and Drucker) | 1 % (measured 0.14 %) | fast | code verification |
| welded_panel | external_solver | test_shells_shapes_stresses.py::test_rs5_a_welded_panel_in_calculix | largest force of a crooked panel that yields, with stresses along its welds | CalculiX, C3D20R | 1 % (measured 0.6 %) | fast | code verification |
| free_strip_with_stresses | analytic | test_shells_shapes_stresses.py::test_rs2_what_a_free_strip_keeps | stresses that a free strip keeps of a given field | beam theory | 1e-3 (measured 1.5e-8) | fast | code verification |
| heated_strut | analytic | test_shells_shapes_stresses.py::test_tl2_a_heated_strut | deflection of a heated strut between walls up to three thicknesses | shallow theory | 2 % (measured 0.1 %) | fast | code verification |
| motions_across_an_interface | analytic | test_interface_map.py::test_im1_im2_work_and_rigid_motions | work, rigid motions, force and moment across meshes that do not fit, flat, curved, with a gap | virtual work, rigid motions | 1e-10, 1e-8 (measured 4e-15, 1e-16) | fast | code verification |
| constant_traction_across_an_interface | analytic | test_interface_map.py::test_im3_a_constant_traction | constant traction handed to another mesh | closed form | 1e-10 (measured 1e-14) | fast | code verification |
| wave_across_an_interface | analytic | test_interface_map.py::test_im4_a_wave | error of a smooth motion on another mesh, order | smooth functions | order 1.8 and 2.7 (measured 1.93 to 2.98) | fast | code verification |
| free_beam_modes | analytic | test_common_dynamics.py::test_vr1_a_free_beam | six rigid motions and the first bending modes of a free beam | cos x cosh x = 1 | 0.2 % (measured 0.1 %) | fast | code verification |
| beam_under_tension | analytic | test_common_dynamics.py::test_vr2_a_beam_under_tension | frequencies of a pinned beam from 0.9 of its buckling load to three times that in tension | sqrt(1 + N/N_cr) | 0.1 % (measured 0.04 %) | fast | code verification |
| mass_at_the_tip | analytic | test_common_dynamics.py::test_vr3_a_mass_at_the_tip | cantilever with a mass at its tip | roots of the closed form | 0.1 % (measured 0.02 %) | fast | code verification |
| steady_state_in_calculix | external_solver | test_common_dynamics.py::test_vr6_calculix | natural frequencies, response with 2 % damping, frequencies under load | CalculiX, C3D10 | 0.1 % (measured 0.007, 0.01, 0.03 %) | fast | code verification |
| shaken_mass | analytic | test_common_dynamics.py::test_vr7_a_mass_that_is_shaken | transmissibility of a mass on a light block and its largest value | oscillator with structural damping | 0.1 % (measured 0.0007 %) | fast | code verification |
| plate_on_simple_supports | analytic | test_common_dynamics.py::test_vr9_a_plate_of_thin_cells | five frequencies of a thin plate, one flat cell across | plate theory | 1 % (measured 0.8 %) | fast | code verification |
| free_beam_of_two_parts | analytic | test_component_modes.py::test_cb5_a_free_beam_of_two_halves | free beam joined from two halves with six modes each | cos x cosh x = 1 | 0.2 % (measured 0.09 %) | fast | code verification |
| bounds_of_joined_parts | internal_oracle | test_component_modes.py::test_cb3_cb10_bounds | frequencies of parts joined after a reduction between two bounds that need small matrices only | the whole, not reduced | inside (all of 144) | fast | code verification |
| plate_on_legs | internal_oracle | test_component_modes.py::test_cb6_a_plate_on_four_legs | plate of flat cells on four beams, ten frequencies | the whole, not reduced | 2 % (measured 0.006 %) | fast | code verification |
| hertz_sphere_and_cylinder | analytic | test_touching.py::test_tf3_hertz | sphere and cylinder pressed on a block: largest pressure, radius of the contact | Hertz | 3 % (measured 0.43 %) | fast | code verification |
| partial_slip_of_a_cylinder | analytic | test_touching.py::test_tf4_partial_slip | cylinder pushed sideways with 0.6 of what friction holds: the part that sticks | Cattaneo and Mindlin | 5 % or half a cell (measured 1.3 %) | fast | code verification |
| press_fit_of_two_rings | analytic | test_touching.py::test_tf7_a_press_fit | pressure of two rings pressed into each other | Lame | 0.01 % (measured 1.8e-7) | fast | code verification |
| contact_in_calculix | external_solver | test_touching.py::test_tf6_calculix | two blocks whose meshes do not fit, one lifted at its end, without and with friction | CalculiX 2.21, mortar contact | 1 % and 3 % (measured 0.42 and 1.29 %) | fast | code verification |
| bolted_joint_that_opens | analytic | test_connections.py::test_bj1_a_joint_that_opens | tension of a bolt before and after its plates part | springs in parallel | 1e-6 (measured 4.2e-7) | fast | code verification |
| bolt_in_calculix | external_solver | test_connections.py::test_bj11_calculix | bolt tightened in one step, frozen and pulled in the next | CalculiX 2.21, pre-tension section | 1e-4 (measured 5.0e-8) | fast | code verification |
| gradient_of_a_part | gradient | test_adjoint_of_parts.py::test_aj2_parts_that_yield | yield stress, hardening and load of four parts with ties, points, springs, oblique supports, heat | central differences | 1e-6 (measured 3.2e-9) | fast | code verification |
| overload_of_a_notch | internal_oracle | test_life_from_states.py::test_lh2_yielded_once | life of a notched bar after an overload that leaves compression in the notch | the count by hand from the states of the solution | 1e-9 (measured 1e-15) | fast | code verification |
| tube_on_three_meshes | analytic | test_error_budget.py::test_eb5_a_tube_with_a_known_answer | thick tube on 144 sets of three meshes: how often the interval of the index holds the true value | Lame | 0.9 (measured 0.991) | fast | code verification |
| order_at_an_inner_corner | analytic | test_error_budget.py::test_eb7_a_sharp_corner | observed order beside an angle of 270 degrees on divided meshes | exponent 0.5445 of the corner | 2 % (measured 0.2 %) | fast | code verification |
| nafems_le1_nested | published | test_error_budget.py::test_eb6_a_published_value | stress at D with its interval on three, four and five divided meshes | NAFEMS LE1, 92.7 MPa; NGSolve 92.658 | inside the interval | fast | code verification |
| bar_with_a_normal_force | analytic | test_part_scatter.py::test_up1_a_normal_force | 400 runs of a bar whose force is normal: mean, deviation, share above a limit | closed form | 99.9 % intervals | fast | code verification |
| next_specimen_of_five | analytic | test_part_scatter.py::test_up5_the_next_specimen | how often the next specimen lies above the 95 % quantile drawn from a table of five | 5 % exactly | 1 % (measured 0.2 %) | fast | code verification |
| part_after_a_calibration | internal_oracle | test_part_scatter.py::test_up7_from_tests_to_a_part | force of a notched bar inside the interval that a calibration from bars leaves, forty invented laboratories | the part with the true law | 0.85 to 1 (measured 0.975) | fast | code verification |
| laminate_of_three_phases | analytic | test_rve.py::test_rv2_layers | stiffness, thermal expansion and conductivity of layers with different Poisson's ratios | closed form of a laminate | 1e-9 (measured 1e-13) | fast | code verification |
| levin_two_phases | analytic | test_rve.py::test_rv6_levin | thermal expansion of two isotropic phases at random from their stiffness | Levin | 1e-9 (measured 6.5e-14) | fast | code verification |
| checkerboard_conductivity | analytic | test_rve.py::test_rv8_a_checkerboard | conductivity of a checkerboard on divided meshes | sqrt(k1 k2), Dykhne | 0.2 % (measured 0.0003 %) | fast | code verification |
| ladder_of_sizes | external_solver | test_ladder.py::test_ld1_ld2_ld6_two_solvers | work of the load of a block with stiff cubes, multigrid against a direct solver | PARDISO or SuperLU | 1e-7 (measured 3.6e-10) | fast | code verification |
| crack_through_a_plate | analytic | test_crack_growth.py::test_cg7_cg8_through_a_plate | programmes until a crack in the middle of a plate has grown from 5 to 30 mm | integral over Feddersen's K with Tada's correction | 1 % (measured 0.5 %) | fast | code verification |
| crack_that_turns | analytic | test_crack_growth.py::test_cg10_it_finds_its_way | first turn of a crack at 30, 45 and 60 degrees to the load | largest hoop stress | 0.5 degrees (measured 0.03) | fast | code verification |
| arc_crack | analytic | test_crack_growth.py::test_cg11_an_arc | K_I and K_II of an arc under pull from all sides | closed form | 1 %, 2 % (measured 0.39, 0.59 %) | fast | code verification |
| long_crack_breaks | analytic | test_breaking.py::test_br4_a_long_crack | largest load of a plate with an edge crack of 300 mm | K = sqrt(E G) | 5 % (measured 0.3 %) | fast | code verification |
| bar_with_a_nick | analytic | test_breaking.py::test_br1_br2_a_bar | largest force and energy of a bar that breaks at its smallest section | strength times section, energy times section | 2 %, 12 % (measured 0.9 %, 4 %) | fast | code verification |
| strip_against_a_crack_band | internal_oracle | test_breaking.py::test_br5_against_a_crack_band | largest force of a notched strip | crack band on even cells | 5 % (measured 2.4 %) | fast | code verification |
| modes_from_noisy_responses | analytic | test_modal_test.py::test_mt4_modes_from_responses | five modes in responses with noise, 40 draws | the modes that made them | error over error bar 0.8 to 1.25 (measured 0.98 to 1.04) | fast | code verification |
| modes_in_another_code | external_solver | test_modal_test.py::test_mt12_against_another_code | frequencies and dampings of four modes | sdypy-EMA | 1e-4, 1 % (measured 2.5e-6, 1.1e-4) | fast | code verification |
| bar_that_hits_a_wall | analytic | test_motion.py::test_mo7_a_bar_that_hits_a_wall | force, impulse and duration of the impact of an elastic bar | St Venant: rho c A v for 2L/c | 1 %, 2 %, 2 % (measured 0.13 %, 0.63 %, 0.5 %) | fast | code verification |
| shaken_cantilever_in_another_code | external_solver | test_motion.py::test_mo15_a_shaken_cantilever_as_in_calculix | displacements of a cantilever under a load that goes up and down, 100 steps | CalculiX 2.21, *DYNAMIC, alpha = 0 | 1e-3 of the largest (measured 1.4e-7) | fast | code verification |
| tip_on_a_wavy_track | analytic | test_far_sliding.py::test_fs4_a_tip_on_a_wave | height of a round tip that is pushed over a wave, seven places | envelope of the track | 0.5 % of the amplitude (measured 0.075 %) | fast | code verification |
| held_edge_growth | analytic | test_held_edges.py::test_he2_the_stress_grows_with_the_mesh | growth of the largest stress at the end of a clamped face when the cells are halved | Williams, wedge with a held and a free side | 3 % (measured 0.18 %) | fast | code verification |
| cross_ply_that_wears | independent_same_author | test_ply_fatigue.py::test_pf4_a_cross_ply_as_one_equation | cycles until the matrix of a cross-ply fails while its stress moves to the fibres | SciPy's integrator on the one equation that is left | 1e-4 (measured 1.2e-5) | fast | code verification |
| sandwich_beam_stiffness | internal_oracle | test_sandwich_beam.py::test_sb1_stiffness | stiffness of six sandwich beams in three- and four-point bending | plane elements of faces and core with pads | 5 % (measured 3.9 % at most) | fast | code verification |
| open_hole_compression_im7_8552 | published | test_ply_damage_compression.py::test_hc6_four_holes | strength of [45/90/-45/0]4s with holes of 3.2 to 25.4 mm in compression, from ply data | Lee and Soutis 2008, quoted by Xu and others 2020 | 10 % each (measured +1.9, -0.5, +9.8; +13.9 missed) | slow | code verification |
| crack_and_loose_face | analytic | test_laminate_layers.py::test_ld4_a_crack_and_the_face_beside_it | a 90 degree layer that cracks and whose face comes loose, thin and thick | energy balance of the shear lag | 1 % (measured 0.22 %) | fast | code verification |
| ten_cracks_in_a_row | independent_same_author | test_laminate_layers.py::test_ld5_cracks_one_after_another | places, order and loads of ten cracks in a layer of random strength | exact solution of the shear lag, crack by crack | 2 % of the loads (measured 0.4 %) | fast | code verification |
| sound_in_a_box | analytic | test_sound.py::test_ac1_natural_frequencies_of_a_box | twelve natural frequencies of a room, four elements | c/2 sqrt(sum (n/L)^2) | 1 % (measured 0.73 %) | fast | code verification |
| breathing_sphere | analytic | test_sound.py::test_ac5_a_sphere_that_breathes | pressure near and at 5 m, power; ka = 0.5, 2, 5 | spherical wave | 1 % (measured 0.48 %) | fast | code verification |
| cabin_by_ngsolve | external_solver | test_sound.py::test_ac9_a_cabin_by_another_code | room with a sloping wall, a lining and a vibrating floor | NGSolve, cells of order 5 | 1 % (measured 0.056 %) | fast | code verification |
| flexible_wall_over_water | analytic | test_wet_structures.py::test_va2_a_flexible_wall_over_a_box_of_water | five natural frequencies of wall and water, pressure for four frequencies | double series with counted frequencies | 1 % (measured 0.22 %) | fast | code verification |
| wall_between_rooms_by_ngsolve | external_solver | test_wet_structures.py::test_va15_a_wall_between_two_rooms_by_another_code | steel wall between two rooms of water, three frequencies | NGSolve, cells of order 4 | 1 % (measured 0.20 %) | fast | code verification |
| one_and_two_walls | analytic | test_wet_structures.py::test_va9_one_wall_and_two_walls | transmission loss at a right angle, 50 to 1000 Hz | mass law; exact layers | 1 dB; 0.1 dB (measured 2.7e-4 dB) | fast | code verification |
| water_hammer | analytic | test_wet_structures.py::test_va14_water_hammer | pressure, front and wall of a steel pipe after a sudden flow | Korteweg with a thick wall | 2 % (measured 0.4 %) | fast | code verification |
| section_flutter | independent_same_author | test_aeroelastic_section.py::test_se6_flutter_against_the_plate | flutter speed and frequency of three airfoils on springs | integral equation of the vorticity on the plate and its wake | 1e-4 (measured 4e-7) | fast | code verification |
| lift_after_a_gust | analytic | test_aeroelastic_section.py::test_se11_lift_after_a_sudden_change | lift after a sudden turn and in a sharp gust | Wagner and Kussner | 1e-3; 3e-3 (measured 5e-6; 1.4e-4) | fast | code verification |
| lattices_by_panelaero | external_solver | test_lifting_surface.py::test_ws5_the_same_lattice_by_another_program | swept tapered wing, steady and at three reduced frequencies, M = 0 and 0.7 | PanelAero 2025.8 (DLR) | 1e-6; 1 % (measured 7e-16; 0.54 %) | fast | code verification |
| wing_that_twists | analytic | test_lifting_surface.py::test_we2_a_wing_that_only_twists | divergence, twist along the span | closed form in strips | 1e-3; 2e-3 (measured 2.6e-4; 5.7e-4) | fast | code verification |
| goland_wing | analytic | test_lifting_surface.py::test_wf1_golands_wing_in_strips | flutter of a uniform cantilever wing | exact differential equations along the span | 0.5 % (measured 0.10 %) | fast | code verification |
| goland_wing_by_panelaero | external_solver | test_lifting_surface.py::test_wf3_golands_wing_with_the_doublets_of_another_program | flutter of the same wing with doublets | matrices of PanelAero 2025.8 | 1 % (measured 0.06 %) | slow | code verification |
| agard_445_6 | published | test_lifting_surface.py::test_wf5_the_wing_agard_445_6 | natural frequencies and flutter speed at M = 0.499 | wind tunnel (extracts; speed from memory) | 5 %; 10 % (measured 4.1 %; 6.1 %) | fast | code verification |
| two_grey_plates | independent_same_author | test_radiation.py::test_rd5_two_grey_plates | heat of two grey strips with open sides | integral equation of the radiosity at Gauss points | 2 % with 8 facets (measured 0.12 %) | fast | code verification |
| concentric_tubes_with_radiation | analytic | test_radiation.py::test_rd6_tubes_and_the_view_past_the_inner_one | conduction, grey exchange, conduction; view of the outer tube of itself | closed form of concentric cylinders | 2 % (measured 3e-6) | fast | code verification |
| nafems_t2 | published | test_radiation.py::test_rd7_slab_and_fin | slab with one radiating face, 927.0 K | NAFEMS T2 (from memory) and the equation of the slab | 0.1 K (measured 0.004 K) | fast | code verification |
| radiating_fin | analytic | test_radiation.py::test_rd7_slab_and_fin | thin fin to space at 0 K | first integral of the fin equation | 1e-3 (measured 3e-5) | fast | code verification |
| cavity_radiation_by_calculix | external_solver | test_radiation.py::test_rd14_calculix | two plates with open sides, same mesh of H8 | CalculiX 2.21, cavity radiation | 2 % of the drop (measured 0.12 %) | fast | code verification |
| radiation_by_scikit_fem | external_solver | test_radiation.py::test_rd12_same_as_the_grid_and_scikit_fem | irregular triangles, two radiating sides | scikit-fem | 1e-8 K (measured 9e-13 K) | fast | code verification |
| kelvin_effect | analytic | test_self_heating.py::test_tm1_pulled_and_colder | cube that is pulled without exchange of heat | closed form | 1e-9 K (measured 6e-14 K) | fast | code verification |
| coupled_layer | analytic | test_self_heating.py::test_tm14_layer_with_shorter_steps | layer under sudden pressure, coupled both ways | series with the capacity of the coupled problem | 1 % (measured 0.47 %) | slow | code verification |
| coupled_made_up_solution | mms | test_self_heating.py::test_tm15_orders_with_and_without_conduction | displacement and temperature in plane strain | manufactured solution | orders 3 less 0.25 | fast | code verification |
| yielding_strip_with_cold_ends | analytic | test_self_heating.py::test_tm10_strip_that_yields_and_cools | plastic work and conduction | sum of sines | 1 % (measured 0.16 %) | fast | code verification |
| free_thermal_curvature | analytic | test_heated_laminates.py::test_lp1_free_curvature | unsymmetric laminates cooled by 100 degrees, crooked facets | classical laminate theory | 1e-6 (measured 6e-11) | fast | code verification |
| strip_of_two_metals | analytic | test_heated_laminates.py::test_lp1_two_metals | curvature of two metals when heated | Timoshenko 1925, as a plate | 1e-6 (measured 3e-12) | fast | code verification |
| vibration_under_heat | analytic | test_heated_laminates.py::test_lp2_heated_plate | four frequencies of a cross-ply plate between fixed edges at four temperatures | closed form of the thin plate | 2 % (measured 0.97 %) | fast | code verification |
| cantilever_of_five_sections | analytic | test_shape_and_sizes.py::test_sz4_the_cantilever_of_svanberg | least weight of five hollow squares for a tip displacement | closed form derived in the test; 1.340 published by Svanberg 1987 (not read) | 1e-4 (measured 4e-12) | fast | code verification |
| hole_of_even_stress | analytic | test_shape_and_sizes.py::test_sh4_the_hole_of_even_stress | outline of a hole in a sheet under 2 : 1, from a circle | ellipse with a/b = 2 (Inglis's formula) | a/b 3 % (measured 0.2 %), stress 1.5 % even (0.9 %) | fast | code verification |
| thinnest_cylinder | analytic | test_shape_and_sizes.py::test_sh5c_the_miss_is_that_of_the_mesh | wall under inner pressure for a von Mises limit, outer and inner radius designed | Lame | 1.5e-4 (measured 9.2e-5), order 1.8 | fast | code verification |
| optimum_of_a_sum_of_reciprocals | analytic | test_optimality.py::test_op1b_what_it_says_is_true | forty variables under a weight, some at their bounds, four optimizers | closed form | 1e-4 where a run says it converged | fast | code verification |
| probability_of_two_normal_numbers | analytic | test_reliability.py::test_rb1_rb3_two_normal_numbers | strength minus load, with and without correlation | closed form | 1e-8 (measured 1e-15) | fast | code verification |
| wall_of_three_conductors | analytic | test_response_contract.py::test_rc2_heat_through_a_wall | thermal compliance and its derivatives by three conductivities | resistances in series | 1e-9 (measured 1e-11) | fast | code verification |
| disc_and_ball_cut_out | analytic | test_black_and_white.py::test_cu1_disc_and_ball | area, volume and surface of a disc and a ball cut out of meshes | closed forms | orders 1.8 and 3 (measured 2 and 4) | fast | code verification |
| random_surfaces_cut_out | analytic | test_black_and_white.py::test_cu2_cu3_random_surfaces | volume and faces of 40 parts cut along random surfaces | part of a simplex where a linear function is positive | 1e-12 (measured 3e-13) | fast | code verification |
| bar_heated_between_walls | analytic | test_heat_as_a_limit.py::test_tr1_a_held_bar | displacements of a heated bar with twelve moduli between walls, and their derivatives | closed form | 1e-9 (measured 6e-14) | fast | code verification |
| heated_column_buckles | analytic | test_heat_as_a_limit.py::test_tr2_a_heated_column | critical temperature of a clamped column, Q4 with 8 cells across | Euler with the shear of the section | 3 % (measured 0.34 %) | fast | code verification |
| slab_while_it_warms_up | analytic | test_heat_as_a_limit.py::test_tr7_a_free_slab_on_the_way | stress across a free slab with heat into one face, at four times | series for the temperature, closed form for the free slab | 1 % of the largest (measured 0.79 %) | fast | code verification |
| mass_law_by_the_thickness | analytic | test_sound_of_a_design.py::test_sp1_a_wall_that_slides | transmission loss of a wall that slides in a tube, and its derivative by the thickness | mass law | 1e-5 (measured 2.6e-6) | fast | code verification |
| neutral_point_by_the_structure | analytic | test_wings_as_a_design.py::test_wd1_the_airfoil_on_two_springs | derivative of a flutter speed by stiffness, mass, static moment and inertia of an airfoil on two springs | determinant with Theodorsen's forces, 30 digits | 1e-7 (measured 2.5e-11) | fast | code verification |
| shallow_arch_with_a_deviation | analytic | test_limit_states_of_a_design.py::test_ls1_a_shallow_arch_by_the_theory_of_shallow_arches | largest load of clamped arches with L/h = 50, 100 and 200, as drawn and with a deviation | theory of shallow arches (equilibrium with the crown deflection as parameter) | 2, 0.5 and 0.2 per cent (measured 1.40, 0.26, 0.12) | fast | code verification |

`validation` düzeyindeki satırlar yayımlanmış deneylerle karşılaştırmadır; bir satır yalnız kendi niceliği ve malzemesi için konuşur, kütüphaneyi valide etmez. Öbür satırlar code/solution verification. Aynı yazarın ikinci uygulaması (`independent_same_author`) dış ekip doğrulaması sayılmaz.

## 4. Malzeme veri kataloğu

Kaynağı, sayfası ve lisansı bu çalışmada okunmamış gerçek malzeme değeri girilmez. Gerçek kayıtlar `toporlogy.core.material_data` içindeki malzemelerin oda sıcaklığı elastik sabitleridir (dayanım ve sıcaklık yasaları: `python -m toporlogy materials`); öbürleri sentetiktir. YAML: `material: {catalog: <kimlik>}` (SI kayıt `units` bölümü ister ve ona çevrilir; `docs/olcumler/malzeme_katalog_onkayit.md`, `docs/foundations/prereg/TMD_T2_material_data.md`).

| Kimlik | Tür | Aile | Değerler | Birim | Kaynak | Lisans | Not |
|:---|:---|:---|:---|:---|:---|:---|:---|
| synthetic_unit_isotropic | synthetic | isotropic | E0 = 1, nu = 0.3, rho = 1 | dimensionless | schema default (configuration/schema.py _MATERIAL) | — | not a real material; the default of every config |
| synthetic_auxetic_isotropic | synthetic | isotropic | E0 = 1, nu = -0.5, rho = 1 | dimensionless | chosen for tests (docs/olcumler/malzeme_katalog_onkayit.md C4) | — | not a real material: a negative Poisson ratio inside (-1, 1/2) |
| synthetic_orthotropic_ply | synthetic | orthotropic | E1 = 40, E2 = 9, E3 = 9, G12 = 4, G13 = 4, G23 = 3.2, nu12 = 0.28, nu13 = 0.28, nu23 = 0.4, rho = 1 | dimensionless | the README physics example (round numbers) | — | not a real material: ratios of the order of a fibre ply |
| synthetic_orthotropic_high_nu23 | synthetic | orthotropic | E1 = 10, E2 = 1, E3 = 1, G12 = 0.5, G13 = 0.5, G23 = 0.3, nu12 = 0.05, nu13 = 0.05, nu23 = 0.65, rho = 1 | dimensionless | chosen for tests (docs/olcumler/malzeme_katalog_onkayit.md C4) | — | not a real material: positive definite with nu23 > 1/2 (anisotropic bounds differ from isotropic) |
| synthetic_si_isotropic | synthetic | isotropic | E0 = 2e+11, nu = 0.3, rho = 8000 | SI | chosen for tests (docs/olcumler/malzeme_katalog_onkayit.md C6) | — | not a real material: round numbers of the order of a steel, in Pa and kg/m^3 |
| al_6061_t6 | typical | isotropic | E0 = 6.82581e+10, nu = 0.33, rho = 2712.63 | SI | MIL-HDBK-5J, Metallic Materials and Elements for Aerospace Vehicle Structures, 31 January 2003 (superseded by MMPDS) (Table 3.6.2.0(b1), p. 3-264) | US government work, approved for public release | strengths, temperature laws and their sources: python -m toporlogy materials al_6061_t6 |
| ti_6al_4v_annealed | typical | isotropic | E0 = 1.10316e+11, nu = 0.31, rho = 4428.78 | SI | MIL-HDBK-5J, Metallic Materials and Elements for Aerospace Vehicle Structures, 31 January 2003 (superseded by MMPDS) (Table 5.4.1.0(b), PDF p. 945) | US government work, approved for public release | strengths, temperature laws and their sources: python -m toporlogy materials ti_6al_4v_annealed |
| ti_6al_4v_annealed_sheet | typical | isotropic | E0 = 1.10316e+11, nu = 0.31, rho = 4428.78 | SI | MIL-HDBK-5J, Metallic Materials and Elements for Aerospace Vehicle Structures, 31 January 2003 (superseded by MMPDS) (Table 5.4.1.0(b), PDF p. 945) | US government work, approved for public release | strengths, temperature laws and their sources: python -m toporlogy materials ti_6al_4v_annealed_sheet |

## 5. Uyumluluk: fizik × yanıt

| Yanıt | elasticity | elasticity_gmg | modal | nonlinear_elasticity | tensor_elasticity | thermoelastic | transient_heat | dynamics_newmark | plate | heat_conduction | flow | conjugate_heat | thermomechanical | free_body |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| axis_tilt | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| band_gap | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| band_peak | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| band_rms | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| band_stress | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| buckling | SUPPORTED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | SUPPORTED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | SUPPORTED | UNSUPPORTED (catalog) |
| centre_of_mass | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| compliance | SUPPORTED | SUPPORTED | UNSUPPORTED (catalog) | EXPERIMENTAL | SUPPORTED | SUPPORTED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | SUPPORTED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | SUPPORTED | SUPPORTED |
| compliance_case | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED |
| conduction_connectivity | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| cost | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| coupling_compliance | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| dilated_volume | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| displacement | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | SUPPORTED | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | SUPPORTED | SUPPORTED |
| dynamic_compliance | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| effective_poisson | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| effective_stiffness | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| eigenvalue | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| end_compliance | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| end_strain_energy | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| excluded_band | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| fail_safe_compliance | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| fatigue | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | SUPPORTED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | SUPPORTED | NOT VERIFIED |
| flow_dissipation | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) |
| fluid_volume | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| frequency | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| grey_level | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| harmonic_compliance | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| harmonic_displacement | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| inertia | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| local_volume | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| mass | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| maximize | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| mean_temperature | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | SUPPORTED | SUPPORTED | UNSUPPORTED (component) |
| min_eigenvalue_ks | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| min_frequency | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| peak_temperature | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | SUPPORTED | SUPPORTED | UNSUPPORTED (component) |
| phase_volume | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| pressure_drop | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) |
| reliability | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (first_evaluation) | NOT VERIFIED | UNSUPPORTED (first_evaluation) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (first_evaluation) | NOT VERIFIED |
| robust_compliance | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED |
| scenario_compliance | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED |
| spin_stability | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| stress | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED | SUPPORTED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | SUPPORTED | SUPPORTED |
| stress_augmented_lagrangian | SUPPORTED | NOT VERIFIED | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | UNSUPPORTED (catalog) | NOT VERIFIED | NOT VERIFIED |
| thermal_compliance | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | SUPPORTED | SUPPORTED | UNSUPPORTED (component) |
| tracked_frequency | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | NOT VERIFIED | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | NOT VERIFIED | UNSUPPORTED (component) |
| transient_thermal_compliance | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | SUPPORTED | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) | UNSUPPORTED (component) |
| volume | SUPPORTED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |
| weighted_sum | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED | NOT VERIFIED |

Gerekçe ve kanıt (yalnız boş olmayanlar):

- `axis_tilt` × `elasticity`: SUPPORTED — tested with physics elasticity [test_mass_distribution.py::test_dm10_responses_and_their_derivatives]
- `axis_tilt` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `axis_tilt` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `elasticity`: SUPPORTED — tested with physics elasticity [test_periodic_waves.py::test_bw10_the_derivative_of_a_gap]
- `band_gap` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_gap` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `band_peak` × `elasticity`: SUPPORTED — own small model of the band for each design [test_band_design.py::test_bd1_peaks_and_their_derivatives]
- `band_peak` × `elasticity_gmg`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `modal`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `nonlinear_elasticity`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `tensor_elasticity`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `thermoelastic`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `transient_heat`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `dynamics_newmark`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `plate`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `heat_conduction`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `flow`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `conjugate_heat`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `thermomechanical`: UNSUPPORTED — needs physics elasticity
- `band_peak` × `free_body`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `elasticity`: SUPPORTED — own small model of the band for each design [test_band_design.py::test_bd3_mean_square]
- `band_rms` × `elasticity_gmg`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `modal`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `nonlinear_elasticity`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `tensor_elasticity`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `thermoelastic`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `transient_heat`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `dynamics_newmark`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `plate`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `heat_conduction`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `flow`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `conjugate_heat`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `thermomechanical`: UNSUPPORTED — needs physics elasticity
- `band_rms` × `free_body`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `elasticity`: SUPPORTED — own small model of the band for each design [test_band_design.py::test_bd5_stress]
- `band_stress` × `elasticity_gmg`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `modal`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `nonlinear_elasticity`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `tensor_elasticity`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `thermoelastic`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `transient_heat`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `dynamics_newmark`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `plate`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `heat_conduction`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `flow`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `conjugate_heat`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `thermomechanical`: UNSUPPORTED — needs physics elasticity
- `band_stress` × `free_body`: UNSUPPORTED — needs physics elasticity
- `buckling` × `elasticity`: SUPPORTED [test_buckling.py::test_gradient_buckling_ks; test_independent_buckling.py::test_load_factors_equal_the_dense_independent_solution]
- `buckling` × `elasticity_gmg`: UNSUPPORTED — buckling needs plain Elasticity (direct solver)
- `buckling` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `buckling` × `nonlinear_elasticity`: UNSUPPORTED — linear buckling about a linear prestress; not defined on the non-linear state
- `buckling` × `thermoelastic`: SUPPORTED — the factor multiplies the loads and the temperature difference together [test_heat_as_a_limit.py::test_tr2_a_heated_column; test_heat_as_a_limit.py::test_tr3_derivatives]
- `buckling` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `buckling` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `buckling` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `buckling` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `buckling` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `buckling` × `thermomechanical`: SUPPORTED — the factor multiplies the loads and the temperature difference together [test_heat_as_a_limit.py::test_tr2_a_heated_column; test_heat_as_a_limit.py::test_tr3_derivatives]
- `buckling` × `free_body`: UNSUPPORTED — a free body buckles with its rigid motions free; the supports of the solution would hold them
- `centre_of_mass` × `elasticity`: SUPPORTED — tested with physics elasticity [test_mass_properties.py::test_mp7_mp8_study_responses_value_and_gradient]
- `centre_of_mass` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `centre_of_mass` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `compliance` × `elasticity`: SUPPORTED [test_gradients.py::test_compliance_single_case; test_independent_vv.py::test_top88_fixed_design_objective_and_sensitivity]
- `compliance` × `elasticity_gmg`: SUPPORTED [test_gmg.py::test_gradients; test_gmg.py::test_study_regression_against_direct]
- `compliance` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `compliance` × `nonlinear_elasticity`: EXPERIMENTAL — same number as end_compliance by construction (EndCompliance subclasses Compliance); only end_compliance is tested [test_nonlinear.py::test_v6_end_compliance_gradient_finite_difference]
- `compliance` × `tensor_elasticity`: SUPPORTED [test_material_design.py::test_k8b_scalar_limit_matches_multiphase_simp; test_material_design.py::test_g1_compliance_gradient_finite_difference]
- `compliance` × `thermoelastic`: SUPPORTED — c = F_totᵀ U with the design-dependent thermal load [test_thermoelastic_study.py::test_ts2_value_equals_direct_thermoelastic; test_thermoelastic_study.py::test_ts3_gradient_finite_difference]
- `compliance` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `compliance` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `compliance` × `plate`: SUPPORTED — c = Fᵀ w with the plate's own load (pressure / transverse force) [test_plate.py::test_pq1_pq2_study_value_and_gradient; test_plate.py::test_py1_yaml_equals_python_plate_study]
- `compliance` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `compliance` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `compliance` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `compliance` × `thermomechanical`: SUPPORTED — c = F_totᵀ U; the thermal load follows the temperature of the design [test_thermomechanical.py::test_tm5_design_gradients]
- `compliance` × `free_body`: SUPPORTED — the inertia forces do no work on a displacement in the mean axes [test_body_motion.py::test_dt7_bar_and_beam_in_closed_form; test_body_motion.py::test_dt11_study_from_a_file]
- `compliance_case` × `elasticity`: SUPPORTED [test_yaml_research_responses.py::test_value_and_gradient]
- `compliance_case` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `compliance_case` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `compliance_case` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `compliance_case` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `compliance_case` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `compliance_case` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `conduction_connectivity` × `elasticity`: SUPPORTED — tested with physics elasticity [test_connectivity.py::test_gradcheck_conduction_connectivity]
- `conduction_connectivity` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `conduction_connectivity` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `elasticity`: SUPPORTED — tested with physics elasticity [test_multi_material.py::test_v4_gradients_finite_difference]
- `cost` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `cost` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `elasticity`: SUPPORTED — tested with physics elasticity [test_connectivity.py::test_gradcheck_coupling_compliance]
- `coupling_compliance` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `coupling_compliance` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `elasticity`: SUPPORTED — tested with physics elasticity [test_robust.py::test_gradcheck_robust_compliance_and_dilated_volume]
- `dilated_volume` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `dilated_volume` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `displacement` × `elasticity`: SUPPORTED [test_gradients.py::test_non_self_adjoint_displacement; test_compose.py::test_displacement_value_and_gradient]
- `displacement` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `displacement` × `nonlinear_elasticity`: SUPPORTED [test_nonlinear.py::test_v5_large_deflection_cantilever_elastica; test_nonlinear.py::test_v6_end_compliance_gradient_finite_difference]
- `displacement` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `displacement` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `displacement` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `displacement` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `displacement` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `displacement` × `thermomechanical`: SUPPORTED [test_thermomechanical.py::test_tm5_design_gradients]
- `displacement` × `free_body`: SUPPORTED — measured in the mean axes of the body [test_body_motion.py::test_dt6_free_body_against_the_bordered_system; test_body_motion.py::test_dt8_design_derivatives]
- `dynamic_compliance` × `elasticity`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `elasticity_gmg`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `modal`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `nonlinear_elasticity`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `tensor_elasticity`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `thermoelastic`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `transient_heat`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `dynamics_newmark`: SUPPORTED — time-averaged (trapezoid); the autograd graph holds every step unless checkpoint_every is set [test_transient_study.py::test_ds1_value_equals_direct_run; test_transient_study.py::test_ds2_value_equals_dense_newmark; test_transient_study.py::test_ds3_gradient_finite_difference]
- `dynamic_compliance` × `plate`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `heat_conduction`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `flow`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `conjugate_heat`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `thermomechanical`: UNSUPPORTED — needs physics dynamics_newmark
- `dynamic_compliance` × `free_body`: UNSUPPORTED — needs physics dynamics_newmark
- `effective_poisson` × `elasticity`: SUPPORTED — tested with physics elasticity [test_homogenization.py::test_h15_h16_study_responses_value_and_gradient]
- `effective_poisson` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_poisson` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `elasticity`: SUPPORTED — tested with physics elasticity [test_homogenization.py::test_h15_h16_study_responses_value_and_gradient]
- `effective_stiffness` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `effective_stiffness` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `eigenvalue` × `elasticity`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `elasticity_gmg`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `modal`: SUPPORTED [test_modal.py::test_response_gradients; test_modal.py::test_eigenpairs_match_dense]
- `eigenvalue` × `nonlinear_elasticity`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `transient_heat`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `dynamics_newmark`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `heat_conduction`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `flow`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `conjugate_heat`: UNSUPPORTED — needs physics modal
- `eigenvalue` × `free_body`: UNSUPPORTED — needs physics modal
- `end_compliance` × `elasticity`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `elasticity_gmg`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `modal`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `nonlinear_elasticity`: SUPPORTED [test_nonlinear.py::test_v6_end_compliance_gradient_finite_difference; test_nonlinear_orientation.py::test_n4_end_compliance_gradient_with_a_field]
- `end_compliance` × `transient_heat`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `dynamics_newmark`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `heat_conduction`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `flow`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `conjugate_heat`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_compliance` × `free_body`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `elasticity`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `elasticity_gmg`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `modal`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `nonlinear_elasticity`: SUPPORTED — hyperelastic materials only (svk, neo_hooke); a stateful law is refused [test_nonlinear_solvers.py::test_t1_t2_end_strain_energy_taylor_remainder]
- `end_strain_energy` × `tensor_elasticity`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `transient_heat`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `dynamics_newmark`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `heat_conduction`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `flow`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `conjugate_heat`: UNSUPPORTED — needs physics nonlinear_elasticity
- `end_strain_energy` × `free_body`: UNSUPPORTED — needs physics nonlinear_elasticity
- `excluded_band` × `elasticity`: UNSUPPORTED — needs physics modal
- `excluded_band` × `elasticity_gmg`: UNSUPPORTED — needs physics modal
- `excluded_band` × `modal`: SUPPORTED — all modes up to beyond the band [test_band_design.py::test_bd4_a_band_without_resonance]
- `excluded_band` × `nonlinear_elasticity`: UNSUPPORTED — needs physics modal
- `excluded_band` × `transient_heat`: UNSUPPORTED — needs physics modal
- `excluded_band` × `dynamics_newmark`: UNSUPPORTED — needs physics modal
- `excluded_band` × `heat_conduction`: UNSUPPORTED — needs physics modal
- `excluded_band` × `flow`: UNSUPPORTED — needs physics modal
- `excluded_band` × `conjugate_heat`: UNSUPPORTED — needs physics modal
- `excluded_band` × `free_body`: UNSUPPORTED — needs physics modal
- `fail_safe_compliance` × `elasticity`: SUPPORTED — one factorisation per damage case [test_fail_safe.py::test_fs1_value_against_a_dense_solve; test_fail_safe.py::test_fs2_gradient]
- `fail_safe_compliance` × `elasticity_gmg`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `modal`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `nonlinear_elasticity`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `tensor_elasticity`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `thermoelastic`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `transient_heat`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `dynamics_newmark`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `plate`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `heat_conduction`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `flow`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `conjugate_heat`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `thermomechanical`: UNSUPPORTED — needs physics elasticity
- `fail_safe_compliance` × `free_body`: UNSUPPORTED — needs physics elasticity
- `fatigue` × `elasticity`: SUPPORTED — blocks of proportional loading, one after the other [test_multiaxial_fatigue.py::test_fa8_the_index_of_a_programme; test_multiaxial_fatigue.py::test_fa9_a_bracket_for_many_cycles]
- `fatigue` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `fatigue` × `nonlinear_elasticity`: UNSUPPORTED — a block scales the stress of a load case with its amplitude; the stress of large displacements is not proportional to it
- `fatigue` × `thermoelastic`: SUPPORTED — blocks between two states only: from the cold part to the state of a load case and back, or between two of them; a thermal stress does not follow the amplitude of a load [test_heat_as_a_limit.py::test_tr3_derivatives; test_heat_as_a_limit.py::test_tr5_heated_and_cooled]
- `fatigue` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `fatigue` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `fatigue` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `fatigue` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `fatigue` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `fatigue` × `thermomechanical`: SUPPORTED — blocks between two states only: from the cold part to the state of a load case and back, or between two of them; a thermal stress does not follow the amplitude of a load [test_heat_as_a_limit.py::test_tr3_derivatives; test_heat_as_a_limit.py::test_tr5_heated_and_cooled]
- `flow_dissipation` × `elasticity`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `elasticity_gmg`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `modal`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `nonlinear_elasticity`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `tensor_elasticity`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `thermoelastic`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `transient_heat`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `dynamics_newmark`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `plate`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `heat_conduction`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `flow`: SUPPORTED [test_flow.py::test_nf7_design_gradients_of_the_flow_responses]
- `flow_dissipation` × `conjugate_heat`: NOT VERIFIED — builds; the same response of the same flow state, no own test
- `flow_dissipation` × `thermomechanical`: UNSUPPORTED — needs physics flow or conjugate_heat
- `flow_dissipation` × `free_body`: UNSUPPORTED — needs physics flow or conjugate_heat
- `fluid_volume` × `elasticity`: SUPPORTED — tested with physics elasticity [test_flow.py::test_nf7_design_gradients_of_the_flow_responses]
- `fluid_volume` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `fluid_volume` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `frequency` × `elasticity`: UNSUPPORTED — needs physics modal
- `frequency` × `elasticity_gmg`: UNSUPPORTED — needs physics modal
- `frequency` × `modal`: SUPPORTED [test_modal.py::test_response_gradients; test_modal.py::test_eigenpairs_match_dense]
- `frequency` × `nonlinear_elasticity`: UNSUPPORTED — needs physics modal
- `frequency` × `transient_heat`: UNSUPPORTED — needs physics modal
- `frequency` × `dynamics_newmark`: UNSUPPORTED — needs physics modal
- `frequency` × `heat_conduction`: UNSUPPORTED — needs physics modal
- `frequency` × `flow`: UNSUPPORTED — needs physics modal
- `frequency` × `conjugate_heat`: UNSUPPORTED — needs physics modal
- `frequency` × `free_body`: UNSUPPORTED — needs physics modal
- `grey_level` × `elasticity`: SUPPORTED — tested with physics elasticity [test_lengthscale.py::test_gradcheck_local_volume_and_grey]
- `grey_level` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `grey_level` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `harmonic_compliance` × `elasticity`: SUPPORTED — own complex solve per frequency [test_vibration.py::test_hr9_design_gradients; test_vibration.py::test_hr1_bar_closed_form]
- `harmonic_compliance` × `elasticity_gmg`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `modal`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `nonlinear_elasticity`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `tensor_elasticity`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `thermoelastic`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `transient_heat`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `dynamics_newmark`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `plate`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `heat_conduction`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `flow`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `conjugate_heat`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `thermomechanical`: UNSUPPORTED — needs physics elasticity
- `harmonic_compliance` × `free_body`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `elasticity`: SUPPORTED — own complex solve per frequency [test_vibration.py::test_hr9_design_gradients; test_vibration.py::test_hr1_bar_closed_form]
- `harmonic_displacement` × `elasticity_gmg`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `modal`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `nonlinear_elasticity`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `tensor_elasticity`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `thermoelastic`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `transient_heat`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `dynamics_newmark`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `plate`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `heat_conduction`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `flow`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `conjugate_heat`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `thermomechanical`: UNSUPPORTED — needs physics elasticity
- `harmonic_displacement` × `free_body`: UNSUPPORTED — needs physics elasticity
- `inertia` × `elasticity`: SUPPORTED — tested with physics elasticity [test_mass_properties.py::test_mp7_mp8_study_responses_value_and_gradient]
- `inertia` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `inertia` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `elasticity`: SUPPORTED — tested with physics elasticity [test_lengthscale.py::test_gradcheck_local_volume_and_grey]
- `local_volume` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `local_volume` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `elasticity`: SUPPORTED — tested with physics elasticity [test_multi_material.py::test_v4_gradients_finite_difference]
- `mass` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `mass` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `maximize` × `elasticity`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `elasticity_gmg`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `modal`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `nonlinear_elasticity`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `tensor_elasticity`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `thermoelastic`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `transient_heat`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `dynamics_newmark`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `plate`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `heat_conduction`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `flow`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `conjugate_heat`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `thermomechanical`: NOT VERIFIED — composite: the weakest status of its parts
- `maximize` × `free_body`: NOT VERIFIED — composite: the weakest status of its parts
- `mean_temperature` × `elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `elasticity_gmg`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `modal`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `nonlinear_elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `tensor_elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `thermoelastic`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `transient_heat`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `dynamics_newmark`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `plate`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `heat_conduction`: SUPPORTED [test_steady_heat.py::test_sh8_design_gradient_against_finite_differences; test_steady_heat.py::test_sh6_equals_scikit_fem_with_convection_and_radiation]
- `mean_temperature` × `flow`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `mean_temperature` × `conjugate_heat`: SUPPORTED [test_flow.py::test_nf14_design_gradients_through_flow_and_heat]
- `mean_temperature` × `thermomechanical`: SUPPORTED [test_thermomechanical.py::test_tm5_design_gradients]
- `mean_temperature` × `free_body`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `min_eigenvalue_ks` × `elasticity`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `elasticity_gmg`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `modal`: SUPPORTED [test_modal.py::test_response_gradients; test_modal.py::test_eigenpairs_match_dense]
- `min_eigenvalue_ks` × `nonlinear_elasticity`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `transient_heat`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `dynamics_newmark`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `heat_conduction`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `flow`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `conjugate_heat`: UNSUPPORTED — needs physics modal
- `min_eigenvalue_ks` × `free_body`: UNSUPPORTED — needs physics modal
- `min_frequency` × `elasticity`: UNSUPPORTED — needs physics modal
- `min_frequency` × `elasticity_gmg`: UNSUPPORTED — needs physics modal
- `min_frequency` × `modal`: SUPPORTED [test_modal.py::test_response_gradients; test_modal.py::test_eigenpairs_match_dense]
- `min_frequency` × `nonlinear_elasticity`: UNSUPPORTED — needs physics modal
- `min_frequency` × `transient_heat`: UNSUPPORTED — needs physics modal
- `min_frequency` × `dynamics_newmark`: UNSUPPORTED — needs physics modal
- `min_frequency` × `heat_conduction`: UNSUPPORTED — needs physics modal
- `min_frequency` × `flow`: UNSUPPORTED — needs physics modal
- `min_frequency` × `conjugate_heat`: UNSUPPORTED — needs physics modal
- `min_frequency` × `free_body`: UNSUPPORTED — needs physics modal
- `peak_temperature` × `elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `elasticity_gmg`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `modal`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `nonlinear_elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `tensor_elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `thermoelastic`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `transient_heat`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `dynamics_newmark`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `plate`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `heat_conduction`: SUPPORTED [test_steady_heat.py::test_sh8_design_gradient_against_finite_differences; test_steady_heat.py::test_sh13_yaml_equals_python_and_runs]
- `peak_temperature` × `flow`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `peak_temperature` × `conjugate_heat`: SUPPORTED [test_flow.py::test_nf14_design_gradients_through_flow_and_heat]
- `peak_temperature` × `thermomechanical`: SUPPORTED [test_thermomechanical.py::test_tm5_design_gradients]
- `peak_temperature` × `free_body`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `phase_volume` × `elasticity`: SUPPORTED — tested with physics elasticity [test_multi_material.py::test_v4_gradients_finite_difference]
- `phase_volume` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `phase_volume` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `pressure_drop` × `elasticity`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `elasticity_gmg`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `modal`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `nonlinear_elasticity`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `tensor_elasticity`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `thermoelastic`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `transient_heat`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `dynamics_newmark`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `plate`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `heat_conduction`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `flow`: SUPPORTED [test_flow.py::test_nf7_design_gradients_of_the_flow_responses]
- `pressure_drop` × `conjugate_heat`: NOT VERIFIED — builds; the same response of the same flow state, no own test
- `pressure_drop` × `thermomechanical`: UNSUPPORTED — needs physics flow or conjugate_heat
- `pressure_drop` × `free_body`: UNSUPPORTED — needs physics flow or conjugate_heat
- `reliability` × `elasticity`: SUPPORTED — displacement, compliance and stress under random loads; stiffness and strength may scatter [test_reliability.py::test_rb6_derivative; test_reliability.py::test_rb11_from_a_file]
- `reliability` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `reliability` × `nonlinear_elasticity`: UNSUPPORTED — random factors on the loads need displacements that go with them; large displacements do not
- `reliability` × `thermoelastic`: UNSUPPORTED — random factors on the loads need displacements that go with them; heat moves the part, too
- `reliability` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `reliability` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `reliability` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `reliability` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `reliability` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `reliability` × `thermomechanical`: UNSUPPORTED — random factors on the loads need displacements that go with them; heat moves the part, too
- `robust_compliance` × `elasticity`: SUPPORTED [test_robust.py::test_gradcheck_robust_compliance_and_dilated_volume]
- `robust_compliance` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `robust_compliance` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `robust_compliance` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `robust_compliance` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `robust_compliance` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `robust_compliance` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `scenario_compliance` × `elasticity`: SUPPORTED [test_yaml_research_responses.py::test_value_and_gradient; test_uq.py::test_u10b_robust_gradients_match_finite_differences]
- `scenario_compliance` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `scenario_compliance` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `scenario_compliance` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `scenario_compliance` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `scenario_compliance` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `scenario_compliance` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `spin_stability` × `elasticity`: SUPPORTED — tested with physics elasticity [test_mass_distribution.py::test_dm10_responses_and_their_derivatives]
- `spin_stability` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `spin_stability` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `stress` × `elasticity`: SUPPORTED [test_stress.py::test_gradient_aggregated_stress; test_independent_stress.py::test_s2_von_mises_index]
- `stress` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `stress` × `nonlinear_elasticity`: NOT VERIFIED — builds; the small-strain stress of the stress response on a large-displacement state is not a verified measure (risk)
- `stress` × `thermoelastic`: SUPPORTED — von Mises without the thermal strain; uniform temperature rise [test_thermomechanical.py::test_tm2_clamped_plate_stress]
- `stress` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `stress` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `stress` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `stress` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `stress` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `stress` × `thermomechanical`: SUPPORTED — the thermal strain is removed [test_thermomechanical.py::test_tm5_design_gradients; test_thermomechanical.py::test_tm4_stress_response_equals_the_element_stress]
- `stress` × `free_body`: SUPPORTED [test_body_motion.py::test_dt11_study_from_a_file]
- `stress_augmented_lagrangian` × `elasticity`: SUPPORTED [test_stress.py::test_gradient_augmented_lagrangian]
- `stress_augmented_lagrangian` × `modal`: UNSUPPORTED — needs the static state u; physics modal solves an eigenproblem only
- `stress_augmented_lagrangian` × `transient_heat`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `stress_augmented_lagrangian` × `dynamics_newmark`: UNSUPPORTED — needs the static state u; the transient physics integrates a time history (no static state)
- `stress_augmented_lagrangian` × `heat_conduction`: UNSUPPORTED — needs the static state u (displacements); the state of heat_conduction is the nodal temperature
- `stress_augmented_lagrangian` × `flow`: UNSUPPORTED — needs the static state u (displacements); the state of flow is velocity and pressure
- `stress_augmented_lagrangian` × `conjugate_heat`: UNSUPPORTED — needs the static state u (displacements); the state of conjugate_heat is velocity, pressure and temperature
- `thermal_compliance` × `elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `elasticity_gmg`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `modal`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `nonlinear_elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `tensor_elasticity`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `thermoelastic`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `transient_heat`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `dynamics_newmark`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `plate`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `heat_conduction`: SUPPORTED [test_steady_heat.py::test_sh8_design_gradient_against_finite_differences; test_steady_heat.py::test_sh7_objective_and_sensitivity_of_the_99_line_heat_code]
- `thermal_compliance` × `flow`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `thermal_compliance` × `conjugate_heat`: SUPPORTED [test_flow.py::test_nf14_design_gradients_through_flow_and_heat]
- `thermal_compliance` × `thermomechanical`: SUPPORTED [test_thermomechanical.py::test_tm5_design_gradients]
- `thermal_compliance` × `free_body`: UNSUPPORTED — needs physics heat_conduction, conjugate_heat or thermomechanical
- `tracked_frequency` × `elasticity`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `elasticity_gmg`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `modal`: SUPPORTED — follows a motion, not a number [test_mode_identity.py::test_di4_a_frequency_through_a_crossing]
- `tracked_frequency` × `nonlinear_elasticity`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `transient_heat`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `dynamics_newmark`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `heat_conduction`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `flow`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `conjugate_heat`: UNSUPPORTED — needs physics modal
- `tracked_frequency` × `free_body`: UNSUPPORTED — needs physics modal
- `transient_thermal_compliance` × `elasticity`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `elasticity_gmg`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `modal`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `nonlinear_elasticity`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `tensor_elasticity`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `thermoelastic`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `transient_heat`: SUPPORTED — time-averaged (trapezoid); the autograd graph holds every step unless checkpoint_every is set [test_transient_study.py::test_hs1_value_equals_direct_run; test_transient_study.py::test_hs2_value_equals_dense_theta_method; test_transient_study.py::test_hs3_gradient_finite_difference]
- `transient_thermal_compliance` × `dynamics_newmark`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `plate`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `heat_conduction`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `flow`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `conjugate_heat`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `thermomechanical`: UNSUPPORTED — needs physics transient_heat
- `transient_thermal_compliance` × `free_body`: UNSUPPORTED — needs physics transient_heat
- `volume` × `elasticity`: SUPPORTED — tested with physics elasticity [test_gradients.py::test_volume_weighted_and_unweighted]
- `volume` × `elasticity_gmg`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `modal`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `nonlinear_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `tensor_elasticity`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `thermoelastic`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `transient_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `dynamics_newmark`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `plate`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `heat_conduction`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `flow`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `conjugate_heat`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `thermomechanical`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `volume` × `free_body`: NOT VERIFIED — does not read the study's physics (read from the code); combination not tested
- `weighted_sum` × `elasticity`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `elasticity_gmg`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `modal`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `nonlinear_elasticity`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `tensor_elasticity`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `thermoelastic`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `transient_heat`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `dynamics_newmark`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `plate`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `heat_conduction`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `flow`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `conjugate_heat`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `thermomechanical`: NOT VERIFIED — composite: the weakest status of its parts
- `weighted_sum` × `free_body`: NOT VERIFIED — composite: the weakest status of its parts

## 6. Diğer kurallar (malzeme, eleman, mesnet, faz, cihaz)

| Kural | Koşul | Durum | Uygulama | Gerekçe | Kanıt |
|:---|:---|:---|:---|:---|:---|
| gmg_2d | physics = elasticity_gmg, dim = 2 | UNSUPPORTED | component | elasticity_gmg is 3-D only | — |
| gmg_material_field | physics = elasticity_gmg, material = orthotropic_field | UNSUPPORTED | component | matrix-free kernels assume one element matrix | — |
| gmg_per_case_supports | physics = elasticity_gmg, supports = per_case | UNSUPPORTED | component | one support set only | — |
| gmg_oblique_supports | physics = elasticity_gmg, supports = oblique_or_spring | UNSUPPORTED | component | axis-aligned fixed DOFs only | — |
| modal_per_case_supports | physics = modal, supports = per_case | UNSUPPORTED | component | one support set only | — |
| nonlinear_per_case_supports | physics = nonlinear_elasticity, supports = per_case | UNSUPPORTED | component | one support set only | — |
| buckling_oblique_supports | response = buckling, supports = oblique_or_spring | UNSUPPORTED | catalog | LinearBuckling assumes axis-aligned fixed DOFs (ConstrainedElasticity gave 'wrong M dimensions' at the first evaluation before this rule) | — |
| buckling_per_case_supports | response = buckling, supports = per_case | UNSUPPORTED | catalog | LinearBuckling needs one support set | — |
| plane_strain_3d | material = plane_strain, dim = 3 | UNSUPPORTED | component | plane applies to 2-D only | — |
| hashin_shtrikman_orthotropic | interpolation = hashin_shtrikman, material = orthotropic | UNSUPPORTED | component | isotropic bound | — |
| phases_responses | material = phases, response = other_than_compliance_phase_volume_mass_cost | UNSUPPORTED | component | only Compliance, PhaseVolume, Mass, Cost verified with several phases | — |
| phases_oc | material = phases, optimizer = oc | UNSUPPORTED | component | OC assumes volume-like constraints on one density field; not verified with phases | — |
| phases_links | material = phases, link = other_than_embed_density_filter_projection_passive | UNSUPPORTED | component | only Embed, DensityFilter, HeavisideProjection, Passive verified | — |
| phases_elasticity | material = phases, physics = elasticity | SUPPORTED | — | — | test_multi_material.py::test_v4_gradients_finite_difference<br>test_multi_material.py::test_v3_two_material_bar_closed_form |
| phases_gmg | material = phases, physics = elasticity_gmg | NOT VERIFIED | — | — | — |
| phases_modal | material = phases, physics = modal | NOT VERIFIED | — | builds; the mass interpolation of several phases is not tested | — |
| phases_nonlinear | material = phases, physics = nonlinear_elasticity | NOT VERIFIED | — | builds with compliance; end_compliance is refused with phases | — |
| orthotropic_elasticity | material = orthotropic_field, physics = elasticity | SUPPORTED | — | — | test_fem_mms_extended.py::test_m2_orientation_field_converges_at_second_order<br>test_independent_matrices.py::test_k1_k2_reduced_stiffness |
| orthotropic_buckling | material = orthotropic_field, response = buckling | SUPPORTED | — | — | test_element_orientation.py::test_p3c_buckling_gradient_q4im<br>test_buckling_physics.py::test_orthotropic_column_buckles_with_its_axial_modulus |
| orthotropic_modal | material = orthotropic, physics = modal | NOT VERIFIED | — | builds; modal tests use isotropic material | — |
| orthotropic_gmg_uniform | material = orthotropic, physics = elasticity_gmg | NOT VERIFIED | — | one rotated D is accepted; not tested | — |
| orthotropic_nonlinear | material = orthotropic_field, physics = nonlinear_elasticity | SUPPORTED | — | material svk only (neo-Hooke with a general D is refused) | test_nonlinear_orientation.py::test_n3_consistent_tangent_with_a_field<br>test_nonlinear_orientation.py::test_n4_end_compliance_gradient_with_a_field |
| nonlinear_incompatible_modes | physics = nonlinear_elasticity, element = Q4IM\|H8IM | UNSUPPORTED | component | incompatible-mode elements not implemented for the non-linear physics | — |
| plane_strain_elasticity | material = plane_strain, physics = elasticity | EXPERIMENTAL | — | D checked against D_plane_strain; no solution benchmark in plane strain | test_material_config.py::test_plane_strain |
| plane_strain_modal | material = plane_strain, physics = modal | NOT VERIFIED | — | — | — |
| finalize_2d | post = finalize, dim = 2 | UNSUPPORTED | component | finalize needs a 3-D domain | — |
| cuda_gmg | physics = elasticity_gmg, device = cuda | NOT VERIFIED | — | no GPU in CI or in this record | — |
| mesh_grid_equivalence | element = mesh:Q4\|mesh:H8, mesh = from_domain | SUPPORTED | — | the general mesh of a Domain reproduces the grid path (K <= 1e-14, u <= 1e-12) | test_mesh_assembly.py::test_g1_from_domain_q4_equals_grid_path<br>test_mesh_assembly.py::test_g1_from_domain_h8_equals_grid_path |
| mesh_material_field | element = mesh:*, material = per_cell_D | SUPPORTED | — | — | test_mesh_assembly.py::test_g9_two_material_bar<br>test_mesh_assembly.py::test_g8_pattern_reuse |
| mesh_nearly_incompressible_displacement_only | element = mesh:Q4\|mesh:T3\|mesh:H8\|mesh:T4, material = nu_near_0.5 | EXPERIMENTAL | — | runs, but locks (L2 error 0.94-0.996 at nu = 0.4999): use the Taylor-Hood elements | test_mesh_locking.py::test_l1b_displacement_elements_lock |
| mesh_nearly_incompressible_mean_volume | element = mesh:Q4\|mesh:Q9\|mesh:H8\|mesh:T7\|mesh:T11, material = nu_near_0.5, physics = ElasticModel\|PartHistory | SUPPORTED | — | nu from 0.45 on: the change of volume of a cell is constant (Q4, H8) or linear (Q9, T7, T11); small and large strains, linear parts and histories | test_rubber.py::test_ru5_a_bonded_pad<br>test_rubber.py::test_ru7_cook_in_ngsolve |
| mesh_incompressible_mixed | element = mesh:TH-*, material = nu_0.5 | SUPPORTED | — | lambda = inf exact; the zero-mean pressure gauge is added when the constant pressure is in the null space | test_mesh_locking.py::test_l1e_taylor_hood_converges_near_and_at_incompressibility |
| mesh_stress | element = mesh:*, physics = MeshElasticity, response = MeshFailureIndex | SUPPORTED | — | any criterion, aggregated or local; at corners and loaded points the stress of the continuum is unbounded | test_mesh_responses.py::test_gm1_failure_index_on_a_grid<br>test_mesh_responses.py::test_gm4_differences_on_distorted_meshes<br>test_mesh_responses.py::test_gm5_the_index_of_a_linear_stress<br>test_mesh_responses.py::test_gm10_stress_constrained_volume |
| mesh_buckling | element = mesh:*, physics = MeshElasticity\|MeshModal, response = buckling | SUPPORTED | — | linear bifurcation, with or without a held load case; not the load at which a part collapses | test_mesh_responses.py::test_gm2_buckling_on_a_grid<br>test_mesh_responses.py::test_gm4_differences_on_distorted_meshes<br>test_mesh_responses.py::test_gm5_column_and_cantilever<br>test_mesh_responses.py::test_gm10_buckling_and_frequency_constraints |
| mesh_frequencies | element = mesh:*, physics = MeshModal, response = MinEigenvalueKS\|FrequencyMargin | SUPPORTED | — | consistent mass; the same physics solves the statics as well | test_mesh_responses.py::test_gm3_frequencies_on_a_grid<br>test_mesh_responses.py::test_gm4_differences_on_distorted_meshes<br>test_mesh_responses.py::test_gm5_column_and_cantilever<br>test_mesh_responses.py::test_gm10_the_lowest_frequency_can_be_raised |
| mesh_history | element = mesh:*, physics = MeshHistory, response = HistoryResponse, material = small-strain law with a derivative of its update | SUPPORTED | — | all responses of a path in one reverse pass; plane strain in 2-D; no contact in the path | test_history_adjoint.py::test_ha1_the_grid_adjoint_of_j2_plasticity<br>test_history_adjoint.py::test_ha2_the_viscoelastic_adjoint<br>test_history_adjoint.py::test_ha3_the_creep_adjoint_and_regions<br>test_history_adjoint.py::test_ha4b_the_order_tends_to_two<br>test_mesh_responses.py::test_gm11_a_history_in_a_study |
| mesh_history_gcmma | physics = MeshHistory, optimizer = gcmma | SUPPORTED | — | a candidate whose path has no solution is refused and counted; MMA asks for none and ends with the error | test_mesh_responses.py::test_ob7_a_study_goes_on_when_a_candidate_cannot_be_solved |
| mesh_history_differences | physics = MeshHistory, material = GTN, differences=True | EXPERIMENTAL | — | the law is differentiated by differences; the gradient is good to about five digits | test_history_adjoint.py::test_ha9_differences_on_request |
| mesh_history_no_derivative | physics = MeshHistory, material = law without a derivative of its update | UNSUPPORTED | component | refused before anything is solved; differences=True is the decision of the user | — |
| mesh_history_finite_strain | physics = MeshHistory, material = finite-strain law | UNSUPPORTED | component | HistoryProblem solves such a path, but its gradient is not written | — |
| mesh_history_plane_stress | physics = MeshHistory, material = plane_stress | UNSUPPORTED | component | needs a condensation in every point that is not implemented | — |
| mesh_history_jump | physics = MeshHistory, response = path that jumps inside a step | UNSUPPORTED | first_evaluation | DerivativeRefused: the derivative of the computed numbers is not the change of the response | test_events.py::test_ev5_no_derivative_through_a_jump |
| mesh_grid_stress | element = mesh:*, response = grid stress fields (VonMises, FailureIndex) | UNSUPPORTED | component | they need a grid Domain; MeshFailureIndex is the field for meshes | — |
| shell_responses | physics = ShellPhysics, response = stress\|buckling\|frequencies | UNSUPPORTED | component | a shell has compliance and volume only | — |
| mesh_yaml | domain = mesh in YAML, response = compliance\|volume\|stress\|fatigue\|buckling\|min_frequency\|maximize min_eigenvalue_ks | SUPPORTED | — | stress and fatigue at the centres of the cells, on the returned part at its nodes; stress against sigma_lim (von Mises, Tresca); optimizer mma or gcmma | test_mesh_yaml_responses.py::test_my1_the_configuration_is_the_python_study<br>test_mesh_yaml_responses.py::test_my2_the_example_from_the_command_line |
| mesh_yaml_responses | domain = mesh in YAML, response = any other | UNSUPPORTED | component | load histories and the other responses are Python API or grid | — |
| shell_yaml_responses | domain = shell in YAML, response = other_than_compliance_volume | UNSUPPORTED | component | compliance as objective, volume as constraint, mma | — |
| laminate_study | physics = LaminatePhysics, response = LaminateMass\|PlyIndex\|InterlaminarIndex\|DelaminationIndex\|SandwichIndex\|FrequencyRatio\|BucklingRatio\|DisplacementRatio | SUPPORTED | — | thicknesses and angles by zone; small strains, linear bifurcation, first ply; gravity on the present design | test_laminate_study.py::test_st2_derivatives_of_all_responses<br>test_laminate_study.py::test_st6b_one_constraint_for_every_ply_and_mode<br>test_sandwich.py::test_sw9_the_lightest_sandwich_plate<br>test_sublaminate.py::test_dg7_index_and_derivatives<br>test_laminate_yaml.py::test_yl4_weight_of_the_present_design |
| laminate_yaml | domain = laminate in YAML, response = mass\|frequency\|buckling\|strength\|interlaminar\|sandwich\|delamination\|displacement | SUPPORTED | — | the study of laminate_study from a file; optimizer mma or gcmma | test_laminate_yaml.py::test_yl1_the_configuration_is_the_python_study<br>test_laminate_yaml.py::test_yl3_the_example_from_the_command_line |
| laminate_whole_plies | domain = laminate in YAML, post = plies | SUPPORTED | — | lightest lay-up of whole plies for the constraints of the study: symmetric, one ply material, one zone, objective mass | test_whole_plies.py::test_wp2_against_every_sequence<br>test_whole_plies.py::test_wp5_from_the_file |
| laminate_imperfect | domain = laminate in YAML, post = imperfect | SUPPORTED | — | limits of the study with large deflections on a surface that deviates along a buckling mode; one load case; ends at the first limit or jump | test_imperfect_panel.py::test_ip1_crooked_column<br>test_imperfect_panel.py::test_ip5_an_arch_that_jumps<br>test_imperfect_panel.py::test_ip6_from_the_file |
| laminate_nonlinear | physics = NonlinearShell, response = path with large deflections | SUPPORTED | — | rotations below about ten degrees, elastic plies; an analysis without derivatives | test_shell_nonlinear.py::test_ns4_southwell_finds_the_bifurcation_of_a_sandwich<br>test_shell_nonlinear.py::test_ns5_a_shallow_arch_snaps_through |
| laminate_yaml_responses | domain = laminate in YAML, response = any other | UNSUPPORTED | component | progressive damage and steered fibres are Python only | — |
| laminate_responses_elsewhere | physics = other_than_LaminatePhysics, response = LaminateMass\|PlyIndex\|FrequencyRatio | UNSUPPORTED | component | they read the plies of a LaminateModel | — |
| tensor_phases_elasticity | interpolation = tensor_phases, physics = tensor_elasticity | SUPPORTED | — | phases with their own tensors, rules simplex and recursive | test_material_design.py::test_k7_independent_assembly<br>test_material_design.py::test_k6_series_parallel_bar |
| angle_elasticity | link = embed.angle, physics = tensor_elasticity | SUPPORTED | — | density + fibre angle (2-D) or fibre direction (3-D, rule angle_3d), one or several phases | test_material_design.py::test_a5_off_axis_tension_and_gradient<br>test_material_design.py::test_a8_yaml_example_runs |
| tensor_responses | physics = tensor_elasticity, response = other_than_compliance_volume_phase_volume_mass_cost | UNSUPPORTED | catalog | only Compliance, Volume, PhaseVolume, Mass, Cost verified with tensor_elasticity | — |
| tensor_interpolation | physics = tensor_elasticity, interpolation = other_than_tensor_phases | UNSUPPORTED | catalog | tensor_elasticity reads the material field of interpolation tensor_phases | — |
| tensor_phases_physics | interpolation = tensor_phases, physics = other_than_tensor_elasticity | UNSUPPORTED | component | the scalar-modulus physics cannot take the element tensors | — |
| tensor_incompatible_modes | physics = tensor_elasticity, element = Q4IM\|H8IM | UNSUPPORTED | component | condensed incompatible modes are not linear in D | — |
| tensor_per_case_supports | physics = tensor_elasticity, supports = per_case | UNSUPPORTED | component | one support set only | — |
| tensor_oblique_supports | physics = tensor_elasticity, supports = oblique_or_spring | UNSUPPORTED | component | axis-aligned fixed DOFs only | — |
| tensor_post | physics = tensor_elasticity, post = other_than_phase_report | UNSUPPORTED | catalog | the other post steps assume a scalar modulus or an isotropic material | — |
| angle_3d | link = embed.angle, dim = 3 | SUPPORTED | — | fibre direction (azimuth, elevation) of phases transversely isotropic about axis 1, through a ⊗ a (docs/olcumler/aci3d_onkayit.md) | test_angle3d.py::test_fa6_homogeneous_off_axis_bar<br>test_angle3d.py::test_fa5_gradient_against_central_differences<br>test_angle3d.py::test_fa9_yaml_example_runs |
| angle_3d_symmetry | link = embed.angle, dim = 3, material = phase not transversely isotropic about axis 1 | UNSUPPORTED | component | the frame about the fibre is not designed; an orthotropic phase would depend on it | — |
| angle_phases | link = embed.angle, interpolation = tensor_phases with several phases | SUPPORTED | — | one angle field turns every phase with rotate true (docs/olcumler/faz_aci_onkayit.md) | test_phase_angle.py::test_ma1_two_phase_angle_study_reduces_to_one_phase<br>test_phase_angle.py::test_ma2_gradients_finite_difference<br>test_phase_angle.py::test_ma4_yaml_example_runs |
| angle_phases_no_density | link = embed.angle density false, interpolation = tensor_phases with several phases | UNSUPPORTED | component | which phase fills the part is undefined | — |
| angle_interpolation | link = embed.angle, interpolation = other_than_tensor_phases | UNSUPPORTED | component | the angle turns the phase tensors of tensor_phases | — |
| angle_isotropic | link = embed.angle, material = isotropic phase | UNSUPPORTED | component | the material does not depend on the angle (zero gradient) | — |
| angle_oc | link = embed.angle, optimizer = oc | UNSUPPORTED | catalog | OC assumes a constraint gradient positive in every variable; the angle has none | — |
