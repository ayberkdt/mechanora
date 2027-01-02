"""Scientific catalogs on top of the component registry: elements, physics/solvers, benchmarks, materials and the
compatibility matrix (08_VV_CATALOG_INFRA §3, first slice).

One source. Component names are the registry's (:mod:`toporlogy.configuration.registry`); literature keys are
:data:`toporlogy.references.REFERENCES`. This module adds only what the registry does not know: element and physics
facts, verification evidence (test node ids) and the support status of combinations. Tests check that every
registered physics, solver and response has an entry here and that every reference key and evidence test exists
(``tests/toporlogy/test_catalog.py``). The human-readable catalog and its JSON are generated from this module::

    python -m toporlogy.configuration.catalog --write docs      # docs/vv_katalog.md and docs/vv_katalog.json

Status of a combination (``STATUSES``):

* ``SUPPORTED``: a fast-suite test checks the combination against a reference (closed form, manufactured solution,
  independent implementation, external solver) or its gradient by finite differences / Taylor remainder, and passes;
* ``EXPERIMENTAL``: it runs and some test exercises it, but the check is partial (value or gradient only, slow suite
  only, or the same number by construction);
* ``UNSUPPORTED``: refused; the build (or the first evaluation, as recorded in ``enforced``) raises with a message
  that names the combination (``tests/toporlogy/test_compatibility.py``);
* ``NOT VERIFIED``: accepted by the build, no test known. Being registered does not make a combination supported.

The build calls :func:`check_build` before it constructs the :class:`~toporlogy.optimization.study.Study`; it
refuses the ``UNSUPPORTED`` rules whose ``enforced`` is ``"catalog"`` (those that would otherwise fail late or with an
unrelated error).
"""
from __future__ import annotations

import argparse
import json
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from toporlogy.configuration.registry import ConfigError

__all__ = ["SCHEMA_VERSION", "STATUSES", "SUPPORTED", "EXPERIMENTAL", "UNSUPPORTED", "NOT_VERIFIED", "Element",
           "Physics", "Solver", "Benchmark", "MaterialRecord", "MATERIAL_KINDS", "validate_material",
           "material_section", "Cell", "Rule", "ELEMENTS", "PHYSICS", "SOLVERS",
           "BENCHMARKS", "MATERIALS", "RESPONSE_MATRIX", "RULES", "PHYSICS_INDEPENDENT", "COMPOSITE_RESPONSES",
           "status", "check_build", "as_dict", "render_markdown", "write"]

SCHEMA_VERSION = "1.1.0"         # semantic version of the catalog layout (fields), not of its content

SUPPORTED, EXPERIMENTAL, UNSUPPORTED, NOT_VERIFIED = "SUPPORTED", "EXPERIMENTAL", "UNSUPPORTED", "NOT VERIFIED"
STATUSES = (SUPPORTED, EXPERIMENTAL, UNSUPPORTED, NOT_VERIFIED)

T = "tests/toporlogy/"


# ---------------------------------------------------------------------------------------------- elements
@dataclass(frozen=True)
class Element:
    """A finite element of the library (``physics.element`` in a config, or a verification-only element)."""

    id: str
    dim: int
    geometry: str
    nodes: int
    dofs_per_node: int
    interpolation: str
    quadrature: str
    physics: tuple[str, ...]              # registry physics names that accept it ("post:reverify" = post step only)
    locking: str
    distortion: str
    references: tuple[str, ...]
    evidence: tuple[str, ...]             # test node ids (file::function)
    source: str                           # where it is implemented


_GRID = "regular grid, undistorted unit square/cube elements only (no Jacobian varies)"
_MESH = ("general meshes (toporlogy.fem.mesh); signed detJ checked at every quadrature point and node, inverted or "
         "degenerate cells refused; distorted-mesh patch test and MMS rates measured")
ELEMENTS: tuple[Element, ...] = (
    Element("Q4", 2, "square", 4, 2, "bilinear", "2 x 2 Gauss", ("elasticity", "modal", "nonlinear_elasticity",
                                                                  "tensor_elasticity", "thermoelastic",
                                                                  "transient_heat", "dynamics_newmark",
                                                                  "heat_conduction", "flow", "conjugate_heat",
                                                                  "thermomechanical"),
            "shear-locks in bending (parasitic shear)", _GRID, ("andreassen_2011", "cook_2002"),
            (T + "test_fem_mms.py::test_manufactured_solution_converges_at_second_order",
             T + "test_skfem_crosscheck.py::test_x1_stiffness",
             T + "test_independent_vv.py::test_top88_fixed_design_objective_and_sensitivity"),
            "fem/elements.py: ke_q4, ke_q4_from_D"),
    Element("Q4IM", 2, "square", 4, 2, "bilinear + 2 incompatible modes per component (Q6), statically condensed",
            "2 x 2 Gauss", ("elasticity", "modal"), "removes bending shear locking on undistorted squares",
            _GRID, ("wilson_1973", "taylor_beresford_wilson_1976"),
            (T + "test_fem_mms_extended.py::test_m1_q4im_converges_at_second_order",
             T + "test_buckling_physics.py::test_gradient_q4im_with_modes_in_kg"),
            "fem/elements.py: ke_q4im_from_D"),
    Element("H8", 3, "cube", 8, 3, "trilinear", "2 x 2 x 2 Gauss",
            ("elasticity", "elasticity_gmg", "modal", "nonlinear_elasticity", "tensor_elasticity", "thermoelastic",
             "transient_heat", "dynamics_newmark", "heat_conduction", "flow", "conjugate_heat", "thermomechanical"),
            "shear-locks in bending", _GRID,
            ("liu_tovar_2014", "cook_2002"),
            (T + "test_fem_mms.py::test_manufactured_solution_converges_at_second_order",
             T + "test_regression.py::test_topo3d_box_no_projection",
             T + "test_gmg.py::test_gmg_matches_direct_masked_domain"),
            "fem/elements.py: ke_h8, ke_h8_from_D"),
    Element("H8IM", 3, "cube", 8, 3, "trilinear + 9 Wilson incompatible modes, statically condensed",
            "2 x 2 x 2 Gauss", ("elasticity", "elasticity_gmg", "modal"),
            "removes bending shear locking on undistorted cubes", _GRID,
            ("taylor_beresford_wilson_1976", "cook_2002"),
            (T + "test_regression.py::test_topo3d_h8im", T + "test_buckling.py::test_euler_column_3d_h8im",
             T + "test_gmg.py::test_gmg_matches_direct_masked_domain"),
            "fem/elements.py: ke_h8(element='H8IM')"),
    Element("T10", 3, "tetrahedron", 10, 3, "quadratic", "4-point rule", ("post:reverify",),
            "none expected for quadratic tetrahedra (not measured here)",
            "general gmsh meshes; inverted or degenerate Jacobians are refused", ("zienkiewicz_taylor_2013",
                                                                                 "keast_1986", "cook_2002"),
            (T + "test_post_verify.py::test_t10_patch_uniaxial_tension",
             T + "test_t10_convergence.py::test_mesh_convergence_needs_three_sizes"),
            "post/verify.py (verification of the finished surface only; needs gmsh)"),
    # general-mesh elements (03_FEM_ELEMENTS, docs/olcumler/fem_genel.md); Q4, T3, H8 and T4 are also reachable from
    # YAML through domain.type: mesh (configuration/mesh_build.py), the others from the Python API only
    *(Element(f"mesh:{name}", dim, geom, nodes, dim, interp, quad, (), lock, _MESH, refs,
              (T + "test_mesh_elements.py::test_e4_completeness",
               T + "test_mesh_assembly.py::test_g2_affine_patch_test",
               T + "test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution",
               T + "test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh"),
              "fem/mesh (ElasticProblem)")
      for name, dim, geom, nodes, interp, quad, lock, refs in (
          ("Q4", 2, "quadrilateral", 4, "bilinear (isoparametric)", "2 x 2 Gauss",
           "shear-locks on elongated elements (R = 0.29 at aspect 5); volumetric locking in plane strain (L2 error "
           "0.94 at nu = 0.4999, n = 16)", ("cook_2002", "zienkiewicz_taylor_2013")),
          ("Q9", 2, "quadrilateral", 9, "biquadratic Lagrange (isoparametric)", "3 x 3 Gauss",
           "no shear locking measured (R >= 0.9997, aspect up to 5); partial volumetric locking (L2 error 0.013 at "
           "nu = 0.4999 vs 3.5e-4 at 0.3)", ("zienkiewicz_taylor_2013",)),
          ("T3", 2, "triangle", 3, "linear", "centroid (exact for B^T D B)",
           "locks in bending and volumetrically (L2 error 0.97 at nu = 0.4999)", ("cook_2002",)),
          ("T6", 2, "triangle", 6, "quadratic", "3-point (degree 2)",
           "partial volumetric locking (L2 error 0.018 at nu = 0.4999)", ("zienkiewicz_taylor_2013",
                                                                          "dunavant_1985")),
          ("H8", 3, "hexahedron", 8, "trilinear (isoparametric)", "2 x 2 x 2 Gauss",
           "shear-locks on elongated elements (R = 0.24 at aspect 5); volumetric locking", ("cook_2002",)),
          ("T4", 3, "tetrahedron", 4, "linear", "centroid (exact for B^T D B)",
           "locks volumetrically (L2 error 0.996 at nu = 0.4999, n = 6)", ("cook_2002",)),
          ("T10", 3, "tetrahedron", 10, "quadratic (gmsh node order)", "4-point Keast (degree 2)",
           "curved T10 fails the patch test with the 4-point rule (1.7e-4); a degree-3 rule passes",
           ("keast_1986", "zienkiewicz_taylor_2013")))),
    *(Element(f"mesh:{name} axisymmetric", 2, geom, nodes, 2, interp + ", strain u/x around the axis", quad, (), lock,
              _MESH + "; x is the distance from the axis, dV = 2 pi x dA", ("zienkiewicz_taylor_2013",),
              (T + "test_element_checks.py::test_c02_2_all_elements",
               T + "test_axisymmetric.py::test_ax2_the_same_matrices_in_scikit_fem",
               T + "test_axisymmetric.py::test_ax3_tube_under_pressure"), "fem/mesh (ElasticProblem, around=True)")
      for name, geom, nodes, interp, quad, lock in (
          ("Q4", "quadrilateral", 4, "bilinear", "2 x 2 Gauss", "as in plane strain (not measured apart)"),
          ("Q9", "quadrilateral", 9, "biquadratic", "3 x 3 Gauss", "as in plane strain (not measured apart)"),
          ("T3", "triangle", 3, "linear", "3-point (degree 2)", "as in plane strain (not measured apart)"),
          ("T6", "triangle", 6, "quadratic", "6-point (degree 4)", "as in plane strain (not measured apart)"))),
    *(Element(f"mesh:{name}", dim, geom, nodes, dim, interp + " with a bubble; a linear change of volume in each cell "
              "of a material that hardly changes it", quad, (),
              "none near nu = 0.5: error in the stiffness of a bonded pad with two layers below 1.5 % for nu = 0.3 to "
              "0.4999", _MESH + "; analysis files take them by themselves for nu from 0.45 on",
              ("crouzeix_raviart_1973", "hughes_1980", "simo_taylor_pister_1985"),
              (T + "test_element_checks.py::test_c02_2_all_elements", T + "test_rubber.py::test_ru5_a_bonded_pad",
               T + "test_rubber.py::test_ru4_the_pairs_are_stable"), "fem/mesh/mesh.py (bubbled)")
      for name, dim, geom, nodes, interp, quad in (
          ("T7", 2, "triangle", 7, "quadratic", "6-point (degree 4)"),
          ("T11", 3, "tetrahedron", 11, "quadratic", "14-point (degree 5)"))),
    Element("beam", 1, "straight member in the plane or in space", 2, 6, "that of the section forces, exact for loads "
            "at its ends; with or without shear", "exact", (), "none (slenderness 1 to 1e4 measured)",
            "any section: offsets of centroid and shear centre, coupled bending; warping as a seventh motion of each "
            "end, with the shear that it needs (exact)",
            ("przemieniecki_1968", "friedman_kosmatka_1993", "vlasov_1961"),
            (T + "test_element_checks.py::test_c02_2_all_elements", T + "test_frame.py::test_fr2_no_locking",
             T + "test_frame.py::test_fr3_a_frame_in_pyfe3d",
             T + "test_frame.py::test_fr12_a_torque_and_an_end_that_cannot_warp"), "fem/frame.py (Frame)"),
    Element("bar", 1, "straight member with hinged ends", 2, 3, "linear", "exact", (), "none", "axial force only",
            ("przemieniecki_1968",), (T + "test_element_checks.py::test_c02_2_all_elements",
                                      T + "test_frame.py::test_fr6_trusses"), "fem/frame.py (Frame, bars=…)"),
    *(Element(f"mesh:{name}", dim, geom, nodes, dim, interp + " displacement + continuous linear pressure "
              "(Taylor-Hood u-p, sigma = 2 mu eps - p I, p = -lambda div u)", quad, (),
              "locking-free near and at nu = 0.5 (L1c, L1e); inf-sup constant bounded under refinement (L2)",
              _MESH + "; plane strain and 3-D only (plane stress refused), lambda = 0 refused",
              ("zienkiewicz_taylor_2013",),
              (T + "test_mesh_locking.py::test_l1c_taylor_hood_does_not_lock",
               T + "test_mesh_locking.py::test_l1e_taylor_hood_converges_near_and_at_incompressibility",
               T + "test_mesh_locking.py::test_l2_taylor_hood_inf_sup_is_bounded"),
              "fem/mesh/mixed.py (MixedElasticity)")
      for name, dim, geom, nodes, interp, quad in (
          ("TH-T6T3", 2, "triangle", 6, "quadratic", "3-point (degree 2)"),
          ("TH-Q9Q4", 2, "quadrilateral", 9, "biquadratic", "3 x 3 Gauss"),
          ("TH-T10T4", 3, "tetrahedron", 10, "quadratic", "4-point Keast (degree 2)"))),
)


# ---------------------------------------------------------------------------------------------- physics, solvers
@dataclass(frozen=True)
class Physics:
    """A registered physics (registry kind ``physics``)."""

    id: str
    residual: str
    tangent: str
    matrix: str                           # symmetry / definiteness of the system matrix
    solve: str
    devices: tuple[str, ...]
    dims: tuple[int, ...]
    elements: tuple[str, ...]
    supports: str                         # support kinds accepted
    convergence: str
    memory: str
    evidence: tuple[str, ...]
    scalar_modulus: str                   # how the design enters (the scalar-E contract)


PHYSICS: tuple[Physics, ...] = (
    Physics("elasticity", "K(E) u = f (linear, small strain)", "K(E), linear in the element moduli",
            "symmetric positive definite on the free DOFs (refuses floating parts)", "direct (solver: direct)",
            ("cpu",), (2, 3), ("Q4", "Q4IM", "H8", "H8IM"),
            "fixed DOFs; oblique rollers and springs (ConstrainedElasticity); per-case supports (PerCaseSupports)",
            "direct solve; relative residual <= 1e-6 or backward error <= 1e-14 accepted, else SolveResidualError",
            "assembled sparse K and its factor", (T + "test_gradients.py::test_compliance_single_case",
                                                    T + "test_skfem_crosscheck.py::test_x4_cantilever_solution",
                                                    T + "test_fem_mms.py::test_manufactured_solution_converges_at_"
                                                        "second_order"),
            "E_active (n_active,) scales one unit-modulus D per element (D may differ per element)"),
    Physics("elasticity_gmg", "K(E) u = f (linear, small strain)", "matrix-free K(E)",
            "symmetric positive definite", "geometric multigrid preconditioned CG; direct below direct_below DOFs",
            ("cpu", "cuda"), (3,), ("H8", "H8IM"), "axis-aligned fixed DOFs, one support set",
            "PCG to tol (default 1e-8); fail-closed without fallback, logged fallback to the direct solver",
            "matrix-free; multigrid hierarchy", (T + "test_gmg.py::test_gmg_matches_direct_masked_domain",
                                                 T + "test_gmg.py::test_gradients",
                                                 T + "test_gmg.py::test_fail_closed_without_fallback"),
            "E_active scales ONE unit D (per-element D refused)"),
    Physics("free_body", "K(E) u + M(x) R a = f, R^T M(x) u = 0 (linear, small strain; R the free rigid motions, a the "
                         "rigid acceleration)", "K(E), linear in the element moduli",
            "K symmetric positive definite on supports without redundancy (they carry nothing)",
            "direct (solver: direct); the adjoint is the same solution", ("cpu",), (2, 3), ("Q4", "Q4IM", "H8", "H8IM"),
            "none, or symmetry planes along the axes; one support set",
            "direct solve; relative residual <= 1e-6 or backward error <= 1e-14 accepted, else SolveResidualError",
            "assembled sparse K and its factor",
            (T + "test_body_motion.py::test_dt6_free_body_against_the_bordered_system",
             T + "test_body_motion.py::test_dt7_bar_and_beam_in_closed_form",
             T + "test_body_motion.py::test_dt8_design_derivatives"),
            "E_active scales K; mass from the density (linear or two-range)"),
    Physics("modal", "K(E) phi = lambda M(x) phi (generalised eigenproblem)", "K(E), M(x)",
            "K SPD on the free DOFs, M SPD; repeated eigenvalues detected (KS aggregation)",
            "shift-invert eigensolver (sigma) with the direct solver", ("cpu",), (2, 3), ("Q4", "Q4IM", "H8", "H8IM"),
            "axis-aligned fixed DOFs, one support set; no static state u",
            "eigensolver tolerance (not recorded per run)", "assembled K and M",
            (T + "test_modal.py::test_eigenpairs_match_dense", T + "test_independent_matrices.py::test_k4_modal_"
                                                                   "eigenvalues",
             T + "test_modal.py::test_response_gradients"),
            "E_active scales K; mass from the density (linear or two-range)"),
    Physics("nonlinear_elasticity", "r(u; E) = f_int(u) - f - f_p(u) = 0 (total Lagrangian, SVK or neo-Hooke; "
                                    "f_p an optional follower pressure, fem.follower; API: small-strain models of "
                                    "core.constitutive incl. J2 plasticity, design sensitivity by the path adjoint "
                                    "over the load increments)",
            "consistent tangent K_T(u) - dF_p/du", "symmetric without a follower pressure (positive definite only on "
                                                   "the stable branch); unsymmetric with one (sparse LU)",
            "general Newton (solvers.newton) with load steps; arc length / displacement control through "
            "continuation_problem (API); one adjoint solve with K_T per case (path-dependent: at most one per "
            "load increment)", ("cpu",), (2, 3), ("Q4", "H8"),
            "axis-aligned fixed DOFs, one support set", "Newton residual and error contraction; "
                                                        "NonlinearConvergenceError with the history",
            "assembled K_T per Newton step", (T + "test_nonlinear.py::test_v3_consistent_tangent_finite_difference",
                                               T + "test_nonlinear.py::test_v5_large_deflection_cantilever_elastica",
                                               T + "test_nonlinear.py::test_v6_end_compliance_gradient_finite_"
                                                   "difference",
                                               T + "test_plastic_sensitivity.py::test_ps2a_ps4_q4_linear_hardening_"
                                                   "two_cases"),
            "E_active through an energy interpolation; general D with material svk only"),
    Physics("tensor_elasticity", "K(C) u = f (linear, small strain)",
            "K(C), linear in the element tensors C_e (Q4, H8: KE(C) = sum_a c_a KE(S_a))",
            "symmetric positive definite on the free DOFs (every C_e a convex combination of SPD tensors)",
            "direct (solver: direct)", ("cpu",), (2, 3), ("Q4", "H8"), "axis-aligned fixed DOFs, one support set",
            "direct solve; relative residual <= 1e-6 or backward error <= 1e-14 accepted, else SolveResidualError",
            "assembled sparse K, element matrices (n_active, nloc, nloc) refilled per evaluation",
            (T + "test_material_design.py::test_k8b_scalar_limit_matches_multiphase_simp",
             T + "test_material_design.py::test_k7_independent_assembly",
             T + "test_material_design.py::test_g1_compliance_gradient_finite_difference"),
            "per-element elasticity tensor C_e (MaterialField of interpolation tensor_phases); the scalar grid the "
            "study passes is only checked against the field"),
    Physics("thermoelastic", "K(E) u = f + f_th(E), f_th = sum_e E_e G dT_e (one-way, small strain, prescribed "
                             "uniform temperature rise)", "K(E) and f_th(E), both linear in the element moduli",
            "symmetric positive definite on the free DOFs", "direct (GridSPD supernodal / SuperLU factor)",
            ("cpu",), (2, 3), ("Q4", "H8"), "axis-aligned fixed DOFs, one support set",
            "direct solve (GridSPD)", "assembled sparse K and its factor",
            (T + "test_thermoelastic_study.py::test_ts2_value_equals_direct_thermoelastic",
             T + "test_thermoelastic_study.py::test_ts3_gradient_finite_difference",
             T + "test_thermoelastic.py::test_te1_free_expansion"),
            "E_active scales ONE unit D (per-element D refused) and the thermal load; compliance is F_totᵀ U"),
    Physics("thermomechanical", "the steady heat problem of heat_conduction, then K(E) u = f + f_th(E, T - T_ref)",
            "the heat tangent, then K(E)", "both symmetric positive definite",
            "Newton for the heat problem, one direct solve per mechanical load case (GridSPD)", ("cpu",), (2, 3),
            ("Q4", "H8"), "axis-aligned fixed DOFs, one support set; heat sinks listed in heat.sinks",
            "as heat_conduction; the elastic solve is direct", "both assembled systems and their factors",
            (T + "test_thermomechanical.py::test_tm3_coupled_solution_against_scikit_fem",
             T + "test_thermomechanical.py::test_tm1_clamped_bar_with_a_heat_source",
             T + "test_thermomechanical.py::test_tm5_design_gradients"),
            "E_active scales the stiffness, the thermal load and the conductivity; the density weights the wetted "
            "faces; one-way coupling"),
    Physics("plate", "K(E) u = f, Mindlin-Reissner plate bending, DOFs (w, beta_x, beta_y) per node",
            "K(E), linear in the element moduli", "symmetric positive definite on the free DOFs",
            "direct (GridSPD supernodal / SuperLU factor)", ("cpu",), (2,), ("Q4",),
            "supported nodes = nodes of support type fixed (every component); edge simply_supported (w = 0) or "
            "clamped (w, beta_x, beta_y = 0); one support set",
            "direct solve (GridSPD)", "assembled sparse K and its factor",
            (T + "test_plate.py::test_pl3_navier_convergence", T + "test_plate.py::test_pl6_design_gradient",
             T + "test_plate.py::test_pq1_pq2_study_value_and_gradient",
             T + "test_plate.py::test_py1_yaml_equals_python_plate_study"),
            "E_active scales one unit-modulus plate element (bending 2 x 2, shear 1 point); own load, no load_cases"),
    Physics("transient_heat", "C(x) dT/dt + K(E) T = q, theta-method (C/dt + theta K) T_n+1 = (C/dt - (1 - theta) K) "
                              "T_n + q", "C/dt + theta K, linear in the element conductivities and capacities",
            "symmetric positive definite (C SPD: capacity_min_ratio > 0)",
            "direct (GridSPD supernodal / SuperLU factor), one factorisation per evaluation", ("cpu",), (2, 3),
            ("Q4", "H8"), "heat sinks = nodes of support type fixed (every component), one support set",
            "direct solve per step (GridSPD); time-step order measured (TH1, TH5)",
            "assembled sparse system and its factor; the autograd graph holds every step, or with checkpoint_every m "
            "only every m-th state (segments recomputed backwards)",
            (T + "test_transient_study.py::test_hs1_value_equals_direct_run",
             T + "test_transient_study.py::test_hs3_gradient_finite_difference",
             T + "test_transient_heat.py::test_th1_time_order"),
            "E_active scales the conductivity (k = conductivity E / E0); capacity linear in the physical density x"),
    Physics("heat_conduction", "K(E) T + sum_f w_f(x) int N [h (T - T_inf) + eps sigma (T^4 - T_env^4)] dA = q",
            "K(E) + sum_f w_f(x) int N N^T (h + 4 eps sigma T^3) dA (exact)",
            "symmetric positive definite (every part needs a heat sink or a cooled surface)",
            "Newton with backtracking on the convex potential, direct solver per step (one step without radiation)",
            ("cpu",), (2, 3), ("Q4", "H8"),
            "heat sinks = nodes of support type fixed (every component); optional when a surface is cooled",
            "nodal residual <= rtol x the largest nodal heat term (default 1e-11), else HeatConvergenceError",
            "assembled sparse tangent and its factor",
            (T + "test_steady_heat.py::test_sh6_equals_scikit_fem_with_convection_and_radiation",
             T + "test_steady_heat.py::test_sh4_convecting_fin_converges_to_the_closed_form",
             T + "test_steady_heat.py::test_sh8_design_gradient_against_finite_differences"),
            "E_active scales the conductivity (k = conductivity E / E0); the physical density x weights the wetted "
            "faces (density, interface difference or product)"),
    Physics("flow", "steady incompressible Navier-Stokes with a Brinkman term alpha(E) u; density 0 = Stokes; Q1-Q1 "
                    "with SUPG / PSPG",
            "exact derivative of the stabilised residual, including the stabilisation parameter",
            "unsymmetric, indefinite structure (velocity and pressure)",
            "sparse LU in nested-dissection order with a residual check; Newton with backtracking, then a density "
            "continuation", ("cpu",), (2, 3), ("Q4", "H8"),
            "inlets (velocity), outlets (pressure), symmetry planes; every other boundary face is a no-slip wall; no "
            "supports", "Newton residual <= rtol x the residual of the driving conditions, else FlowNotConverged",
            "assembled unsymmetric tangent and its factors",
            (T + "test_flow.py::test_nf3_kovasznay", T + "test_flow.py::test_nf5_residual_against_scikit_fem",
             T + "test_flow.py::test_nf6_published_objectives",
             T + "test_flow.py::test_nf7_design_gradients_of_the_flow_responses"),
            "E_active scales the resistance (alpha = alpha_max E / E0): a full element is solid; laminar, steady"),
    Physics("conjugate_heat", "physics flow, then c u . grad T - div(k(x) grad T) = q in fluid and solid (forced "
                              "convection, SUPG)", "the flow tangent; the energy equation is linear in T",
            "unsymmetric", "sparse LU of both systems with residual checks; the adjoint solves both transposed",
            ("cpu",), (2, 3), ("Q4", "H8"),
            "as flow, with a temperature at every inlet and at the nodes of temperatures; other faces adiabatic",
            "as flow; the energy equation is a direct solve", "assembled tangents and their factors",
            (T + "test_flow.py::test_nf12_nusselt_numbers_of_the_channel",
             T + "test_flow.py::test_nf13_heat_balance",
             T + "test_flow.py::test_nf14_design_gradients_through_flow_and_heat"),
            "E_active scales the resistance; the physical density x interpolates the conductivity"),
    Physics("dynamics_newmark", "M(x) u'' + C u' + K(E) u = s(t) F (Newmark average acceleration, from rest, Rayleigh "
                                "C = a M + b K)", "K_eff = K + c0 M + c1 C, linear in E and rho",
            "symmetric positive definite (M SPD: rhomin_ratio > 0)",
            "direct (GridSPD supernodal / SuperLU factor): K_eff and M factorised once per evaluation", ("cpu",),
            (2, 3), ("Q4", "H8"), "axis-aligned fixed DOFs, one support set, one load case",
            "direct solve per step (GridSPD); energy conservation and time-step order measured (ND1, ND2)",
            "assembled sparse K_eff and M with their factors; the autograd graph holds every step, or with "
            "checkpoint_every m only every m-th state",
            (T + "test_transient_study.py::test_ds1_value_equals_direct_run",
             T + "test_transient_study.py::test_ds3_gradient_finite_difference",
             T + "test_newmark.py::test_nd2_energy_is_conserved_without_damping_and_load"),
            "E_active scales ONE unit D (per-element D refused); mass linear in the physical density x"),
)


@dataclass(frozen=True)
class Solver:
    """A registered linear solver (registry kind ``solver``) or a solver backend behind one."""

    id: str
    registry: bool                        # registered under kind "solver"
    method: str
    backends: tuple[str, ...]
    status: str
    note: str


SOLVERS: tuple[Solver, ...] = (
    Solver("direct", True, "sparse Cholesky / LU of the upper triangle", ("SuperLU (scipy)", "PARDISO (pypardiso)"),
           SUPPORTED, "SuperLU always available; PARDISO optional (fast extra), VERIFIED only where the pardiso tests "
                      "ran (backends.yml)"),
    Solver("gmg", False, "geometric multigrid PCG (inside physics elasticity_gmg)", ("torch CPU", "torch CUDA"),
           EXPERIMENTAL, "CPU path tested in the fast suite; CUDA path NOT VERIFIED without a GPU"),
)


# ---------------------------------------------------------------------------------------------- benchmarks
BENCHMARK_KINDS = ("analytic", "mms", "published", "internal_oracle", "independent_same_author", "external_solver",
                   "gradient", "experimental")


@dataclass(frozen=True)
class Benchmark:
    """A benchmark: a test that compares the library against a reference."""

    id: str
    kind: str                             # one of BENCHMARK_KINDS
    test: str                             # test node id (file::function)
    quantity: str
    reference: str                        # REFERENCES key, oracle module or "closed form"
    tolerance: str
    runtime: str                          # fast | slow
    validation: str = "code verification" # code verification | solution verification | validation
    note: str = ""


_BENCHMARK_ROWS: tuple[tuple[str, ...], ...] = (
    (
        'mms_q4_h8',
        'mms',
        'test_fem_mms.py::test_manufactured_solution_converges_at_second_order',
        'nodal error, observed order (Q4, H8, H8IM)',
        'manufactured solution (docs/gelistirme_plani.md V1)',
        'rates in [1.8, 2.25]; finest e < 1e-3 / 1e-2 / 1.2e-2',
        'fast',
        'solution verification',
    ),
    (
        'mms_wrong_constant',
        'mms',
        'test_fem_mms.py::test_manufactured_solution_detects_a_wrong_material_constant',
        'order with a wrong material constant (negative control)',
        'manufactured solution',
        'last rate < 1.0, error > 5x',
        'fast',
        'solution verification',
    ),
    (
        'mms_q4im',
        'mms',
        'test_fem_mms_extended.py::test_m1_q4im_converges_at_second_order',
        'Q4IM nodal error order',
        'manufactured solution (dogrulama_turu M1)',
        'rates in (1.8, 2.25); finest <= 1e-3',
        'fast',
        'solution verification',
    ),
    (
        'mms_orientation_field',
        'mms',
        'test_fem_mms_extended.py::test_m2_orientation_field_converges_at_second_order',
        'orthotropic orientation field order',
        'manufactured solution (M2)',
        'rates in (1.8, 2.25); finest <= 5e-3 / 5e-2',
        'fast',
        'solution verification',
    ),
    (
        'mms_heat',
        'mms',
        'test_fem_mms_extended.py::test_m3_heat_conduction_converges_at_second_order',
        'conduction order',
        'manufactured solution (M3)',
        'rates in (1.8, 2.25)',
        'fast',
        'solution verification',
    ),
    (
        'mms_nonlinear',
        'mms',
        'test_fem_mms_extended.py::test_m4_nonlinear_manufactured_solution_converges_at_second_order',
        'SVK / neo-Hooke order',
        'manufactured solution (M4)',
        'rates in (1.8, 2.25)',
        'fast (3-D cases slow)',
        'solution verification',
    ),
    (
        'skfem_stiffness',
        'external_solver',
        'test_skfem_crosscheck.py::test_x1_stiffness',
        'stiffness matrix',
        'scikit-fem',
        'relative <= 1e-12',
        'fast',
        'code verification',
    ),
    (
        'skfem_mass',
        'external_solver',
        'test_skfem_crosscheck.py::test_x2_mass',
        'consistent mass',
        'scikit-fem',
        'relative <= 1e-12',
        'fast',
        'code verification',
    ),
    (
        'skfem_conduction',
        'external_solver',
        'test_skfem_crosscheck.py::test_x3_conduction',
        'conduction matrix',
        'scikit-fem',
        'relative <= 1e-12',
        'fast',
        'code verification',
    ),
    (
        'skfem_cantilever',
        'external_solver',
        'test_skfem_crosscheck.py::test_x4_cantilever_solution',
        'cantilever displacement',
        'scikit-fem',
        'relative <= 1e-10',
        'fast',
        'code verification',
    ),
    (
        'top88_fixed_design',
        'internal_oracle',
        'test_independent_vv.py::test_top88_fixed_design_objective_and_sensitivity',
        'objective, sensitivity',
        'published_codes.py (Top88 port)',
        'c 1e-9, dc 1e-8',
        'fast',
        'code verification',
    ),
    (
        'top88_history',
        'internal_oracle',
        'test_independent_vv.py::test_top88_history_first_50_iterations',
        'compliance history, 50 iterations',
        'published_codes.py (Top88 port)',
        'c 1e-6, x 1e-5',
        'fast',
        'code verification',
    ),
    (
        'top3d_fixed_design',
        'internal_oracle',
        'test_independent_vv.py::test_top3d_fixed_design_objective_and_sensitivity',
        'objective, sensitivity',
        'published_codes.py (Top3D port)',
        'c 1e-9, dc 1e-8',
        'fast',
        'code verification',
    ),
    (
        'topo3d_regression',
        'internal_oracle',
        'test_regression.py::test_topo3d_box_no_projection',
        'compliance history, density',
        'topo_oracles.topo3d (frozen driver)',
        'c 1e-6, x 1e-6',
        'fast',
        'code verification',
    ),
    (
        'cantilever_exact',
        'analytic',
        'test_independent_vv.py::test_cantilever_q4_converges_to_the_exact_solution',
        'compliance bound and tip error order',
        'exact polynomial cantilever solution',
        'order >= 1.8; tip <= 2e-2',
        'fast',
        'solution verification',
    ),
    (
        'slip_square_modes',
        'analytic',
        'test_independent_vv.py::test_slip_square_q4_eigenvalues_converge_with_repeated_pairs',
        'eigenvalues with repeated pairs',
        'analytic slip-wall modes',
        'order >= 1.8; gaps <= 1e-8',
        'fast',
        'solution verification',
    ),
    (
        'independent_K',
        'independent_same_author',
        'test_independent_matrices.py::test_k1_k2_reduced_stiffness',
        'reduced stiffness (8 element/material variants)',
        '_independent_fe.py',
        'relative <= 1e-12',
        'fast',
        'code verification',
    ),
    (
        'independent_buckling',
        'independent_same_author',
        'test_independent_buckling.py::test_load_factors_equal_the_dense_independent_solution',
        'first six load factors',
        '_independent_fe.py (dense eigh)',
        '|dmu| <= 1e-9 |mu1|',
        'fast',
        'code verification',
    ),
    (
        'independent_stress',
        'independent_same_author',
        'test_independent_stress.py::test_s2_von_mises_index',
        'von Mises index',
        '_independent_fe.py',
        'relative <= 1e-12',
        'fast',
        'code verification',
    ),
    (
        'timoshenko_tip',
        'analytic',
        'test_timoshenko_cantilever.py::test_h4_tip_deflection',
        'tip deflection',
        'timoshenko_goodier_1970',
        'Q4 <= 2e-2, Q4IM <= 2e-3',
        'fast',
        'solution verification',
    ),
    (
        'timoshenko_order_q4',
        'analytic',
        'test_timoshenko_cantilever.py::test_h6_the_largest_error_has_a_logarithm',
        'largest nodal error: h^2 ln(1/h), at the loaded corners',
        'timoshenko_goodier_1970',
        'n = 32 and 64 foreseen from n = 8 and 16 within 2e-2',
        'fast',
        'solution verification',
        'second order was registered and missed; it holds away from the corners (H5)',
    ),
    (
        'fs2019_q4_column',
        'published',
        'test_fs2019_column.py::test_published_q4_error_20x2',
        'buckling error Q4 20x2',
        'ferrari_sigmund_2019 (Fig. 1 table)',
        '|e - 0.119| <= 5e-4',
        'fast',
        'code verification',
    ),
    (
        'fs2019_q6_column',
        'external_solver',
        'test_fs2019_column.py::test_r1d_both_elements_go_to_the_continuum',
        'buckling error of Q4 and Q4IM against triangles of the sixth degree',
        'NGSolve (docs/olcumler/yayimlanmis_degerler.md)',
        'on 160 x 16: Q4 <= 2.5e-3, Q4IM <= 4e-5; error ratio >= 3.3 per halving',
        'fast',
        'solution verification',
        'the published Q6 column does not say how its K_G was made and goes to another limit than its Q4 column',
    ),
    (
        'euler_column_orthotropic',
        'analytic',
        'test_buckling_physics.py::test_orthotropic_column_buckles_with_its_axial_modulus',
        'column buckling load, refinement ratios',
        'Euler column',
        'err <= 5e-3; ratios >= 2.5',
        'fast',
        'solution verification',
    ),
    (
        'euler_bernoulli_modal_2d',
        'analytic',
        'test_modal.py::test_cantilever_vs_euler_bernoulli_2d',
        'first frequency ratio',
        'Euler-Bernoulli beam',
        '0.98 < r < 1.0, monotone',
        'fast',
        'solution verification',
    ),
    (
        'heat_series_bar',
        'analytic',
        'test_heat.py::test_bar_series_resistance_exact',
        'end temperature',
        'series resistance',
        'relative <= 1e-10',
        'fast',
        'code verification',
    ),
    (
        'nl_uniaxial',
        'analytic',
        'test_nonlinear.py::test_v2_uniaxial_tension_closed_form',
        'stretches under dead load',
        'closed form',
        '<= 1e-9',
        'fast',
        'code verification',
    ),
    (
        'nl_follower_stretch',
        'analytic',
        'test_follower.py::test_fl5_plane_stress_strip_stretch_matches_the_semi_analytical_solution',
        'stretch under a follower end pressure',
        'semi-analytical (scalar root)',
        '<= 1e-10',
        'fast',
        'code verification',
    ),
    (
        'nl_elastica',
        'independent_same_author',
        'test_nonlinear.py::test_v5_large_deflection_cantilever_elastica',
        'tip displacement',
        '_elastica.py',
        'v <= 5e-3, u <= 1e-2 at n = 16',
        'slow',
        'solution verification',
    ),
    (
        'deng_pnorm_after_mma',
        'published',
        'test_published_values.py::test_deng_cantilever_published_value_is_after_the_first_mma_step',
        'p-norm after one MMA step (post hoc)',
        'Deng, Vulimiri & To 2021 §6.2',
        'relative <= 5e-3',
        'fast',
        'code verification',
        'post-hoc reading of the paper',
    ),
    (
        'topbuck250_wall',
        'published',
        'test_published_values.py::test_topbuck250_wall_toporlogy_equals_the_code',
        'load factor of the solid wall against the published code',
        'ferrari_sigmund_guest_2021 §5.2',
        'relative <= 1e-8',
        'slow',
        'code verification',
        'the published 3.15 is a property of one mesh: the mode sits in a corner with singular stress',
    ),
    (
        't10_mesh_convergence',
        'mms',
        'test_t10_convergence.py::test_the_same_cantilever_converges_on_fine_meshes_and_not_on_coarse_ones',
        'three-grid GCI verdict',
        'celik_2008',
        'CONVERGED on fine, NOT CONVERGED on coarse',
        'slow',
        'solution verification',
        'needs gmsh',
    ),
    (
        'taylor_t1',
        'gradient',
        'test_taylor_remainder.py::test_t1_taylor_orders',
        'Taylor remainder order of 11 responses',
        'docs/olcumler/dogrulama_turu.md T',
        'two consecutive p in (1.8, 2.2)',
        'fast',
        'code verification',
    ),
    (
        'gradients_compliance',
        'gradient',
        'test_gradients.py::test_compliance_single_case',
        'compliance gradient',
        'five-point finite difference',
        'relative <= 1e-6',
        'fast',
        'code verification',
    ),
    (
        'constitutive_ad_oracle',
        'internal_oracle',
        'test_constitutive.py::test_p1_energy_stress_tangent_match_the_ad_oracle',
        'SVK / neo-Hooke energy, PK2 stress, tangent (3-D, plane strain, plane stress)',
        'torch autograd of the energy (core.constitutive.energy_oracle)',
        'psi, S <= 1e-11; C <= 1e-10 relative',
        'fast',
        'code verification',
    ),
    (
        'j2_uniaxial_cyclic',
        'analytic',
        'test_constitutive.py::test_j2_cyclic_uniaxial_closed_form_and_elastic_unloading',
        'J2 uniaxial stress, cyclic, isotropic hardening',
        'closed form (1-D isotropic hardening, leg by leg)',
        'stress <= 1e-10 sigma_y; alpha <= 1e-10 eps_y',
        'fast',
        'code verification',
    ),
    (
        'j2_consistent_tangent',
        'gradient',
        'test_constitutive.py::test_j4_consistent_tangent_matches_finite_difference',
        'J2 algorithmic tangent (linear and Voce hardening)',
        'central finite difference of the return map',
        'relative <= 1e-6',
        'fast',
        'code verification',
    ),
    (
        'j2_fe_homogeneous_bar',
        'internal_oracle',
        'test_nonlinear_solvers.py::test_j7_homogeneous_bar_matches_the_material_point',
        'FE J2 bar (Q4 plane strain, H8): loading and unloading strain',
        'mixed-control material point driver (core.constitutive.drive_material_point)',
        'relative <= 1e-9',
        'fast',
        'code verification',
    ),
    (
        'truss_snap_through',
        'analytic',
        'test_nonlinear_solvers.py::test_a1_a3_arc_length_traces_the_truss_snap_through',
        'arc-length path of the shallow two-bar truss through both limit points',
        'closed form P(w) (tests/toporlogy/_truss.py)',
        '|lambda - P(w)/P_ref| <= 1e-9; det K sign 100 %',
        'fast',
        'code verification',
    ),
    (
        'fe_arc_length_vs_load_control',
        'internal_oracle',
        'test_nonlinear_solvers.py::test_a5_fe_arc_length_matches_load_control',
        'arc-length path of a stocky cantilever (SVK)',
        'load control at the same load factors',
        'relative <= 1e-7',
        'fast',
        'code verification',
    ),
    (
        'end_strain_energy_taylor',
        'gradient',
        'test_nonlinear_solvers.py::test_t1_t2_end_strain_energy_taylor_remainder',
        'end strain energy gradient (fixed cutoff)',
        'Taylor remainder order',
        'two consecutive orders in [1.8, 2.2]; x1.01 control <= 1.3',
        'fast',
        'code verification',
    ),
    (
        'spring_bar_symmetric_bifurcation',
        'analytic',
        'test_bifurcation.py::test_s1_s2_symmetric_bifurcation_located_and_classified',
        'located critical load and classification of a spring-bar model (symmetric bifurcation)',
        'closed form lambda_c = k_a (L - sqrt(L^2 - 4 k_r / k_a)) / 2 (docs/olcumler/catallanma_onkayit.md)',
        'relative <= 1e-8; |phi^T q| / |q| <= 1e-8',
        'fast',
        'code verification',
    ),
    (
        'spring_bar_secondary_branch',
        'analytic',
        'test_bifurcation.py::test_s3_symmetric_branch_switch',
        'secondary branch after switching at the spring-bar bifurcation',
        'closed form lambda_S(theta) (docs/olcumler/catallanma_onkayit.md)',
        '<= 1e-9 lambda_c',
        'fast',
        'code verification',
    ),
    (
        'truss_limit_point_location',
        'analytic',
        'test_bifurcation.py::test_t1_t2_truss_limit_points',
        'located limit points of the shallow two-bar truss',
        'closed form P_max, w_1,2 = h (1 -/+ 1/sqrt 3) (tests/toporlogy/_truss.py)',
        '|lambda -/+ 1| <= 1e-8; |w - w_1,2| <= 1e-6 h',
        'fast',
        'code verification',
    ),
    (
        'neml_inelastic_laws',
        'external_solver',
        'test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress',
        'stress, tangent and plastic strain of nine laws along 47 histories',
        'NEML 1.5.4 (docs/foundations/prereg/SB4_neml.md)',
        'relative: stress 1e-9, tangent 1e-7, strain 1e-9; where the tangent has one value (NL2b)',
        'fast (own environment: Python 3.11 and NEML)',
        'code verification',
    ),
    (
        'open_hole_im7_8552',
        'experimental',
        'test_open_hole.py::test_vo4_smaller_holes_agree_as_well',
        'tensile strength of a laminate with holes of 3.2, 6.35 and 12.7 mm, no fitted number',
        'wisnom_2010 Table 1, one row (docs/foundations/prereg/SB5_measured_data.md)',
        'band of 2 s from the scatter of tests and model; the hole of 3.2 mm is overestimated by 9.5 % (VO4b)',
        'fast',
        'validation',
    ),
    (
        'open_hole_im7_8552_large',
        'experimental',
        'test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage',
        'the same with a hole of 25.4 mm',
        'wisnom_2010 Table 1, one row (docs/foundations/prereg/SB5_measured_data.md)',
        'band of 2 s from the scatter of tests and model',
        'fast',
        'validation',
    ),
    (
        'in625_orientation_blind',
        'experimental',
        'test_in625_orientation.py::test_vi1_the_held_out_angles_lie_in_the_band',
        'yield stress of printed IN625 at 30 and 60 degrees, Hill 1948 from 0, 45 and 90 degrees',
        'Moser et al. 2024, doi 10.1007/s40192-023-00333-3 (docs/foundations/prereg/SB5b_in625_orientation.md)',
        'band of 2 s at 30 degrees; at 60 degrees Hill misses it, and straight lines predict better (VI5)',
        'fast',
        'validation',
    ),
    (
        'nafems_part_analysis',
        'published',
        'test_fe_benchmarks.py::test_bm1_to_bm4_nafems_stress_and_temperature',
        'stress of LE1, LE10 and LE11, temperature of T4, each from an analysis file',
        'nafems_1990 targets as other programs publish them; the document itself was not available '
        '(docs/foundations/prereg/GA10_benchmarks.md)',
        '0.5, 3, 1.5 and 0.2 % of the target; 0.3, 3, 1 and 0.1 % of NGSolve or of the exact series',
        'fast',
        'solution verification',
    ),
    (
        'nafems_fv32_part_analysis',
        'published',
        'test_fe_benchmarks.py::test_bm5_nafems_frequencies',
        'six natural frequencies of the tapered membrane with triangles of a drawing',
        'nafems_1990 targets as other programs publish them (docs/foundations/prereg/GA10_benchmarks.md)',
        '0.15 %, all from above',
        'fast',
        'solution verification',
    ),
    (
        'ngsolve_nafems',
        'external_solver',
        'test_fe_benchmarks.py::test_bm6_references_by_ngsolve',
        'converged values of LE1, LE10, LE11 and FV32 with cells of order 5 to 10',
        'NGSolve 6.2 (Python package)',
        'repeats the stored values to 1e-5, LE10 to 1e-3',
        'fast',
        'solution verification',
    ),
    (
        'calculix_supports_and_loads',
        'external_solver',
        'test_mesh_model.py::test_bc11_calculix',
        'displacements and reactions of a part with supports, a tie, weight, pressure and temperature on the '
        'same mesh',
        'CalculiX 2.21 (ccx)',
        'see docs/foundations/prereg/GA4_boundary_conditions.md',
        'fast',
    ),
    (
        'calculix_heat_and_modes',
        'external_solver',
        'test_fe_benchmarks.py::test_bm7_heat_in_calculix',
        'temperatures on the same irregular mesh of T10, with a flux and with convection',
        'CalculiX 2.21 (ccx)',
        '2e-6; 2e-3 with convection, which CalculiX integrates with three points per face',
        'fast',
    ),
    (
        'elliptic_hole',
        'analytic',
        'test_curves.py::test_cu5_elliptic_hole',
        'largest stress at an elliptic hole in a wide plate, axis ratio 2 and 0.5',
        'inglis_1913 1 + 2 a/b',
        '1 %',
        'fast',
        'solution verification',
    ),
    (
        'tied_lap_joint',
        'internal_oracle',
        'test_found_by_use.py::test_fu2_bond_over_part_of_a_face',
        'energy of a tab bonded to the end of a plate, meshes that do not fit, either face as slave',
        'the same joint as one mesh (docs/foundations/prereg/GA13_found_by_use.md)',
        '2 %',
        'fast',
    ),
    (
        'thick_sphere_in_tetrahedra',
        'analytic',
        'test_solid_meshes.py::test_sm6_thick_sphere',
        'displacement of a thick sphere under pressure, filled with T10 from its shape',
        'closed form (Lamé)',
        '0.5 %',
        'fast',
        'solution verification',
    ),
    (
        'written_benchmarks',
        'analytic',
        'test_benchmark_manifests.py::test_v02_5_first_five',
        'the benchmarks of science/benchmarks: bar, hole in a plate, slab and warmed bar, plastic metal, oscillator',
        'closed form, in the files',
        'in the files, with the reason of each',
        'fast',
        'solution verification',
    ),
    (
        'every_element',
        'analytic',
        'test_element_checks.py::test_c02_2_all_elements',
        'twelve checks of every element: patch, motions, mass, loads, assembly, numbering, turning, refusal, order',
        'closed form and manufactured solutions (docs/foundations/prereg/FD_C02_elements.md)',
        '1e-12, 1e-10 for the patch, 0.2 for the order',
        'fast',
    ),
    (
        'mesh_cells_in_scikit_fem',
        'external_solver',
        'test_element_checks.py::test_c02_5_benchmarks',
        'stiffness and displacements of the seven cells of a distorted mesh',
        'scikit-fem 12.0.2, through science/benchmarks/C02-other-code.yaml',
        '1e-12 of the matrix, 1e-10 of the displacements',
        'fast',
    ),
    (
        'linear_systems_of_every_class',
        'analytic',
        'test_linear_system.py::test_s01_1_every_method_that_fits',
        'solutions of systems of every class (spd, Hermitian, indefinite, complex symmetric, general) of the library',
        'known solutions; definiteness against eigenvalues, null spaces against the pseudo-inverse',
        'backward error 1e-10 (elimination), 1e-8 (iterations)',
        'fast',
    ),
    (
        'flexible_gmres',
        'analytic',
        'test_linear_system.py::test_s02_1_smallest_residual',
        'residual after each step, real and complex',
        'dense least squares over the Krylov space; SciPy gmres',
        '1e-9; 1e-6',
        'fast',
    ),
    (
        'tension_then_shear_of_a_tube',
        'analytic',
        'test_material_point.py::test_m01_2_tension_then_shear',
        'axial and shear stress of a metal without hardening in plane stress, up to 200 steps',
        'closed form (Prandtl and Reuss, docs/foundations/prereg/FD_M01_point.md)',
        '0.5 % of the yield stress, order 0.9',
        'fast',
    ),
    (
        'strip_with_a_hole_beyond_yield',
        'external_solver',
        'test_material_point.py::test_m01_6_calculix',
        'force on a strip with a hole in plane stress, four displacements up to far beyond yield',
        'CalculiX 2.21 (ccx) on the same quadrilaterals, CPS4',
        '2 % (measured 0.7 %)',
        'fast',
    ),
    (
        'beams_in_closed_form',
        'analytic',
        'test_frame.py::test_fr2_no_locking',
        'deflection of a cantilever with shear, slenderness 1 to 1e4, one and eight members',
        "closed form (Timoshenko's beam)",
        '1e-9, 1e-6 above slenderness 100 (measured 2e-13)',
        'fast',
    ),
    (
        'warping_in_closed_form',
        'analytic',
        'test_frame.py::test_fr12_a_torque_and_an_end_that_cannot_warp',
        'twist of an open thin-walled bar with one or two ends that cannot warp',
        "closed form of Vlasov's equation",
        '1e-7 at the ends, 1e-6 between them',
        'fast',
    ),
    (
        'warping_between_two_plates',
        'internal_oracle',
        'test_cross_sections.py::test_sc7c_bars_between_plates_that_twist',
        'twist of short bars whose ends cannot warp: rectangle, box, I section, channel',
        'T10 cells',
        '4 % at a length of 2 sections, 2 % at 4 (measured 3.3 and 1.4 %)',
        'slow',
        'solution verification',
    ),
    (
        'columns_that_turn',
        'analytic',
        'test_frame.py::test_fr12_a_column_that_bends_and_turns',
        'buckling of a column whose shear centre is not its centroid',
        'closed form for pinned ends, one axis of symmetry',
        '1e-4 with 8 members (measured 4e-5)',
        'fast',
    ),
    (
        'torsional_frequency_with_warping',
        'analytic',
        'test_frame.py::test_fr12_frequencies_of_torsion',
        'first frequency of torsion of a cantilever of open section, 1 to 8 members',
        'root of the determinant of the closed solution',
        'order 3.2 to 4.2; 1e-5 with 8 members (measured 2.5e-6)',
        'fast',
    ),
    (
        'space_frames_in_pyfe3d',
        'external_solver',
        'test_frame.py::test_fr3_a_frame_in_pyfe3d',
        'stiffness and mass of random frames in space, four sections, offsets of the centroid',
        'pyfe3d 0.12.3, BeamC',
        '1e-10 of the scaled matrices (measured 3e-14)',
        'fast',
    ),
    (
        'sections_on_a_mesh',
        'analytic',
        'test_frame.py::test_fr4_sections_in_closed_form',
        'torsion constant and shear factors of rectangles and tubes',
        "Saint-Venant's problems solved with Q9 cells",
        '2e-4 and 5e-4',
        'fast',
    ),
    (
        'tube_under_pressure_axisymmetric',
        'analytic',
        'test_axisymmetric.py::test_ax3_tube_under_pressure',
        'displacement, hoop stress and end force of a thick tube, T3, T6, Q4, Q9',
        'closed form (Lame)',
        'order 1.8 and 2.8, 1 % on the last mesh',
        'fast',
    ),
    (
        'nafems_le11_axisymmetric',
        'external_solver',
        'test_axisymmetric.py::test_ax7_nafems_le11_from_a_file',
        'stress along the axis at A of a hot body of revolution, 648 T6',
        'NGSolve -105.669 MPa; target -105 MPa',
        '0.5 %; 1.5 % (measured 0.013 %)',
        'fast',
    ),
    (
        'sphere_axisymmetric_calculix',
        'external_solver',
        'test_axisymmetric.py::test_ax7_a_sphere_in_calculix',
        'displacements of a sphere under pressure on the same triangles',
        'CalculiX 2.21 (ccx), CAX6',
        '2e-3 (measured 1.6e-3)',
        'fast',
    ),
    (
        'section_forces_by_statics',
        'analytic',
        'test_sections.py::test_tl1_a_cut_carries_what_acts_behind_it',
        'force and moment in straight and oblique cuts of a block on uneven meshes, T4, T10, H8',
        'statics',
        '1e-9 of the load',
        'fast',
    ),
    (
        'section_forces_of_a_portal',
        'independent_same_author',
        'test_sections.py::test_tl3_a_portal_as_members_and_as_a_part',
        'N, V, M in five cuts of a closed frame meshed with T6',
        'the same frame as members',
        '3 % (measured 1.3 %)',
        'fast',
    ),
    (
        'linear_stress_beside_a_corner',
        'analytic',
        'test_sections.py::test_tl6_beside_a_sharp_corner',
        'membrane and bending stress in a wall that begins in a sharp corner, cells of 2 to 0.05 mm',
        'statics',
        '1e-6',
        'fast',
    ),
    (
        'faces_inside_a_solid_in_calculix',
        'external_solver',
        'test_sections.py::test_tl7_forces_on_inner_faces_in_calculix',
        'force and moment on faces inside a T10 mesh',
        'CalculiX 2.21 (ccx), *SECTION PRINT',
        '3 % (measured 1.4 %)',
        'fast',
    ),
    (
        'a_part_in_calculix',
        'external_solver',
        'test_crosscheck.py::test_op1_same_cells',
        'displacements, forces and stresses of every node and cell, six cells, five kinds of load',
        'CalculiX 2.21 (ccx)',
        '1e-5 (measured 4e-7)',
        'fast',
    ),
    (
        'equations_in_calculix',
        'external_solver',
        'test_crosscheck.py::test_op3_equations',
        'a rigid face, a tie of meshes that do not fit, an oblique support with a given motion',
        'CalculiX 2.21 (ccx), *EQUATION',
        '1e-5 (measured 3e-7)',
        'fast',
    ),
    (
        'frequencies_with_its_mass_points',
        'external_solver',
        'test_crosscheck.py::test_op5_the_mass_is_the_only_difference',
        'four natural frequencies with each of six cells',
        'CalculiX 2.21 (ccx), *FREQUENCY',
        '1e-5 (measured 4e-7)',
        'fast',
    ),
    (
        'limit_loads_of_tubes_and_spheres',
        'analytic',
        'test_limit_loads.py::test_ll2_collapse_pressures',
        'last pressure an ideally plastic tube or sphere carries, seven cells, two meshes',
        '2/sqrt(3) sy ln(b/a) and 2 sy ln(b/a)',
        '1 % quadratic, 3 % linear cells (measured 0.2 % and 2 %)',
        'fast',
    ),
    (
        'notched_strip_limit_load',
        'analytic',
        'test_limit_loads.py::test_ll4_a_strip_with_two_deep_notches',
        'limit force of a strip with two deep notches in plane strain, Q4, Q9, T6',
        'slip lines: (2 + pi) k b',
        '0.99 to 1.05 (measured 1.013 to 1.042)',
        'fast',
    ),
    (
        'plain_plastic_cells_in_calculix',
        'external_solver',
        'test_limit_loads.py::test_ll6_plain_cells_in_calculix',
        'J2 loaded and released with the full change of volume, H8 and Q4',
        'CalculiX 2.21 (ccx), C3D8 and CPE4',
        '1e-5 (measured 5e-7)',
        'fast',
    ),
    (
        'elastica_on_a_mesh',
        'analytic',
        'test_part_history.py::test_nh6_a_cantilever_that_bends_far',
        'tip of a slender cantilever at P L^2/(E I) = 2, 5, 10, Q9 and T6',
        'elliptic integrals',
        '5e-3 of the length (measured 1.1e-4)',
        'fast',
    ),
    (
        'rubber_tube_blown_up',
        'analytic',
        'test_part_history.py::test_nh6_a_rubber_tube_blown_up',
        'stretch of a rubber tube under a pressure that follows its wall',
        'closed form for an incompressible tube',
        '1 % (measured 0.03 %)',
        'fast',
    ),
    (
        'plastic_part_in_calculix',
        'external_solver',
        'test_part_history.py::test_nh7_plasticity_in_calculix',
        'J2 loaded and released, T10, T4, T6, T3: displacement, force, stress, plastic strain',
        'CalculiX 2.21 (ccx)',
        '1e-5 (measured 4e-7)',
        'fast',
    ),
    (
        'large_displacements_in_calculix',
        'external_solver',
        'test_part_history.py::test_nh7_large_displacements_in_calculix',
        'a force and a pressure that follows, T10 and T6, 23 and 33 of 100 mm',
        'CalculiX 2.21 (ccx), NLGEOM',
        '1e-5 (measured 2.3e-7)',
        'fast',
    ),
    (
        'autofrettage_in_calculix',
        'external_solver',
        'test_part_history.py::test_nh7_a_tube_in_calculix',
        'tube pressed beyond yield and released: radial displacement, hoop stress inside',
        'CalculiX 2.21 (ccx), CAX6',
        '1 % (measured 0.12 %)',
        'fast',
    ),
    (
        'columns_in_five_ways',
        'analytic',
        'test_stability.py::test_bk2_columns',
        'first buckling load of a column with five kinds of ends, T6 and Q9',
        'Euler with shear after Engesser',
        '0.5 % (measured 0.19 %)',
        'fast',
    ),
    (
        'plate_on_four_edges_buckles',
        'analytic',
        'test_stability.py::test_bk4_a_plate',
        'first and second buckling load of a square plate, T10, side over thickness 40',
        '4 pi^2 D / a^2 with shear',
        '2 % (measured 0.5 %)',
        'fast',
    ),
    (
        'ring_in_water',
        'analytic',
        'test_stability.py::test_bk5_a_ring_in_water',
        'outer pressure at which a ring buckles, turning and straight',
        '3 E I / R^3 and 4 E I / R^3 (R/R_o)^2',
        '1 % (measured 0.09 %)',
        'fast',
    ),
    (
        'force_beside_a_column',
        'analytic',
        'test_stability.py::test_bk7_a_force_on_a_mast',
        'column with a force on a rigid arm above or below its head',
        'k L tan(k L) = L / e',
        '0.5 % (measured 0.07 %)',
        'fast',
    ),
    (
        'narrow_beam_moves_sideways',
        'independent_same_author',
        'test_stability.py::test_bk7_a_narrow_beam_moves_sideways',
        'end force at three heights at which a narrow cantilever moves sideways',
        'one-dimensional problem with torsion and warping',
        '2 % (measured 1.1 %)',
        'fast',
    ),
    (
        'strip_vibrates_while_it_turns',
        'independent_same_author',
        'test_stability.py::test_bk8_a_blade_that_turns',
        'frequency of a strip clamped at the axis of its turn',
        'one-dimensional problem',
        '0.5 % (measured 0.06 %)',
        'fast',
    ),
    (
        'buckling_in_calculix',
        'external_solver',
        'test_stability.py::test_bk10_the_same_cells_in_calculix',
        'three factors, also with a held load, and frequencies under load, five cells',
        'CalculiX 2.21 (ccx), *BUCKLE',
        '1e-5 (measured 3e-7)',
        'fast',
    ),
    (
        'failure_criteria_in_closed_form',
        'analytic',
        'test_failure_limits.py::test_fc1_where_each_criterion_is_one',
        'stress at which six criteria reach 1 in five states',
        'closed forms',
        '1e-13',
        'fast',
    ),
    (
        'failure_criteria_in_any_axes',
        'independent_same_author',
        'test_failure_limits.py::test_fc2_any_stress_in_any_axes',
        'six criteria for 400 random stresses in random axes',
        'principal stresses by a Jacobi iteration in long numbers',
        '1e-13 (measured 4e-15)',
        'fast',
    ),
    (
        'tresca_stress_at_a_bore',
        'analytic',
        'test_failure_limits.py::test_fc6_a_tube_and_a_strip_that_is_warm',
        'Tresca stress at the bore of a tube under pressure',
        '2 p b^2 / (b^2 - a^2)',
        '1 % (measured 0.03 %)',
        'fast',
    ),
    (
        'flat_arch_snaps',
        'analytic',
        'test_crooked_parts.py::test_pf2_an_arch_that_snaps',
        'last load of a history of a flat sine arch, Q9',
        'largest load of the symmetric path of a sine arch',
        '5 % (measured 1.0 %)',
        'fast',
    ),
    (
        'arch_tips_over',
        'analytic',
        'test_crooked_parts.py::test_pf2_an_arch_that_tips_over',
        'load that three crooked arches carry, and the power of their deviation',
        'second Euler load of the thrust; power 2/3',
        '5 % and 10 % (measured 2.9 % and 2 %)',
        'fast',
    ),
    (
        'crooked_metal_column',
        'analytic',
        'test_crooked_parts.py::test_pf3_first_yield_after_perry',
        'load at which a crooked column of a metal begins to yield',
        "Perry's formula",
        '5 % (measured 1.5 %)',
        'fast',
    ),
    (
        'crooked_column_in_calculix',
        'external_solver',
        'test_crooked_parts.py::test_pf4_the_same_crooked_column_in_calculix',
        'crooked column at 0.9 of its buckling load, T6 and Q4',
        'CalculiX 2.21 (ccx), NLGEOM',
        '1e-5 (measured 1.7e-7)',
        'fast',
    ),
    (
        'stress_carries_the_force',
        'analytic',
        'test_result_files.py::test_rf2_the_points',
        'stresses at the integration points in the file, T6, Q4, T10',
        'force on the end times the length (virial of a part at rest)',
        '1e-9',
        'fast',
    ),
    (
        'results_in_turned_axes',
        'analytic',
        'test_result_files.py::test_rf5_other_axes',
        'stresses of a part and its loads turned by 90 degrees',
        'the same stresses, turned',
        '1e-10',
        'fast',
    ),
    (
        'whole_path_of_an_arch',
        'analytic',
        'test_beyond.py::test_bl1_the_whole_path_of_an_arch',
        'load over displacement of a flat sine arch, from rest through both extreme loads, Q9',
        'two terms: bending and thrust, a cubic',
        '5 % of the limit load (measured 1.1 %)',
        'fast',
    ),
    (
        'bar_after_its_largest_load',
        'analytic',
        'test_beyond.py::test_bl2_a_bar_until_it_would_neck',
        "load over elongation of a bar of a metal with hardening, beyond Considère's load",
        'logarithmic elasticity and linear hardening',
        '1e-6 (measured 2e-12)',
        'fast',
    ),
    (
        'balloon',
        'analytic',
        'test_beyond.py::test_bl4_a_balloon',
        'pressure over radius of a rubber sphere to three times its size, T10, pressure that follows',
        'neo-Hooke without change of volume',
        '2 % of the largest pressure (measured 0.9 %)',
        'fast',
    ),
    (
        'ideal_metal_stands_still',
        'analytic',
        'test_beyond.py::test_bl5_an_ideal_metal_stands_still',
        'pressure of a tube of an ideal metal at 20 times the displacement of first yield',
        '(2/sqrt 3) sigma_y ln(b/a)',
        '1.5 % (measured 1e-5)',
        'fast',
    ),
    (
        'arch_beyond_its_limit_load_in_calculix',
        'external_solver',
        'test_beyond.py::test_bl3_the_same_displacement_in_calculix',
        'arch under a force on a node, at and beyond its limit load, T6 and Q4',
        'CalculiX 2.21 (ccx), NLGEOM, the displacement given',
        '1e-5 (measured 4e-7)',
        'fast',
    ),
    (
        'mean_beside_a_hole',
        'analytic',
        'test_notches.py::test_nt3_a_hole',
        'largest stress at a round hole and means over 0.1, 0.3 and 1 radius at its edge, T6 and Q9',
        "Kirsch's field, integrated over the whole disc",
        '3 % and 1 % (measured 0.18 % and 0.17 %)',
        'fast',
    ),
    (
        'mean_at_a_sharp_corner',
        'analytic',
        'test_notches.py::test_nt4_a_sharp_corner',
        'means over 0.5, 0.1 and 0.02 at a corner of 270 degrees, Q9',
        "field of a wedge with free faces (Airy's function)",
        '1 % (measured 0.54 %)',
        'fast',
    ),
    (
        'stress_of_a_corner_grows',
        'analytic',
        'test_notches.py::test_nt4_the_largest_stress_of_the_mesh',
        'largest stress of three meshes at a sharp corner',
        '2^(1 - 0.5445) for cells of half the size',
        '10 % (measured 1 %)',
        'fast',
    ),
    (
        'mean_in_bending',
        'analytic',
        'test_notches.py::test_nt6_bending',
        'mean over a half disc and a half ball at the surface of a bent bar',
        'depths 4 r / (3 pi) and 3 r / 8',
        '0.5 % (measured 0.26 %)',
        'fast',
    ),
    (
        'elliptic_hole_in_a_part',
        'analytic',
        'test_notches.py::test_nt5_an_elliptic_hole',
        'largest stress at an elliptic hole 2:1',
        '1 + 2 a / b = 5',
        '1 % (measured 0.2 %)',
        'fast',
    ),
    (
        'printed_numbers_of_a_handbook',
        'published',
        'test_material_records.py::test_mr16_the_printed_numbers',
        'modulus, density and A- and B-basis strengths of 6061-T6 sheet as an analysis uses them',
        'MIL-HDBK-5J, Table 3.6.2.0(b1)',
        '1e-12 (measured 2e-16)',
        'fast',
    ),
    (
        'stiffness_at_77_kelvin',
        'published',
        'test_material_records.py::test_mr17_at_77_kelvin',
        "Young's modulus and expansion of 6061-T6 at 77 K in an analysis",
        'equations of NIST',
        '1e-9 and 1e-6 (measured 2e-16 and 1.1e-9)',
        'fast',
    ),
    (
        'pipe_with_a_table_of_conductivity',
        'analytic',
        'test_heat_in_time.py::test_hl2_pipe_with_a_table',
        'pipe with k(T) in three pairs, held inside, convection outside',
        'Kirchhoff transform and one scalar equation',
        '1e-4 (measured 8.8e-8)',
        'fast',
    ),
    (
        'slab_heated_suddenly',
        'analytic',
        'test_heat_in_time.py::test_hl4_slab_against_the_series',
        'held surface and convection with Biot number 1, Fourier numbers 0.1 and 0.5',
        'series of the slab',
        '1 % of the jump (measured 0.27 %)',
        'fast',
    ),
    (
        'two_materials_heated_by_gas',
        'independent_same_author',
        'test_heat_in_time.py::test_hl6_two_materials_against_finite_volumes',
        'k(T) and c(T) in time, two materials',
        "finite volumes with SciPy's BDF",
        '0.5 % of the range (measured 0.13 %)',
        'fast',
    ),
    (
        'heating_with_tables_in_calculix',
        'external_solver',
        'test_heat_in_time.py::test_hl8_calculix',
        'k(T), c(T) in time on an irregular mesh of T10',
        'CalculiX 2.21',
        '1 % of the range (measured 0.16 %)',
        'fast',
    ),
    (
        'stress_of_a_quenched_strip',
        'analytic',
        'test_heat_in_time.py::test_hl14_stress_of_a_quenched_strip',
        'stress at surface and middle 0.1 diffusion times after a jump',
        'E alpha (mean T - T) with the series',
        '2 % of E alpha dT (measured 0.1 %)',
        'fast',
    ),
    (
        'ring_that_is_hot_inside',
        'analytic',
        'test_thermal_stress.py::test_hq3_ring',
        'hoop stress at both edges with alpha(T), and with E(T)',
        "closed solution for any strain of r; equations of the ring with SciPy's solve_bvp",
        '0.5 % (measured 0.06 and 0.34 %)',
        'fast',
    ),
    (
        'warm_solid_with_tables_in_calculix',
        'external_solver',
        'test_thermal_stress.py::test_hq4_calculix',
        'displacements with E(T) and alpha(T), warm and pulled',
        'CalculiX 2.21',
        '1 % (measured 0.30 %)',
        'fast',
    ),
    (
        'strip_of_two_materials',
        'analytic',
        'test_thermal_stress.py::test_hq10_two_materials',
        'curvature of a heated strip, alpha(T) and E(T) in both layers',
        'theory of composite beams',
        '1 % (measured 0.016 %)',
        'fast',
    ),
    (
        'warm_column',
        'analytic',
        'test_thermal_stress.py::test_hq5_warm_column',
        'buckling factor of a column between walls that gets warm',
        'pi^2 h^2 / (12 L^2) over the free strain',
        '1 % (measured 0.13 %)',
        'fast',
    ),
    (
        'cycle_counts_of_two_packages',
        'external_solver',
        'test_part_life.py::test_lp2_repeated_histories_in_two_other_codes',
        'cycles of 300 histories that repeat without end',
        'rainflow 3.3.0 and fatpack 1.3.0',
        '1e-12 (no difference)',
        'fast',
    ),
    (
        'damage_of_a_record',
        'external_solver',
        'test_part_life.py::test_lp5_a_record_against_another_code',
        'damage of a bar under 400 states of one load, Goodman, Miner',
        'fatpack 1.3.0: count, mean, line and sum',
        '1e-9 (measured 2.3e-13)',
        'fast',
    ),
    (
        'life_beside_a_hole',
        'analytic',
        'test_part_life.py::test_lp9_finer_cells_and_the_interval',
        'life at the edge of a hole in a pulled plate',
        'Kirsch: three times the load',
        '2 % in cells of 0.05 of the radius (measured 1.0 %)',
        'fast',
    ),
    (
        'tension_and_shear_out_of_phase',
        'analytic',
        'test_part_life.py::test_lp7_out_of_phase',
        'amplitude of the worst plane, normal and shear',
        'closed form over the angle of the plane',
        '1e-5 (measured 5.6e-6)',
        'fast',
    ),
    (
        'volumes_of_step_files',
        'analytic',
        'test_cad_meshes.py::test_cm1_volumes_and_areas',
        'volumes of nine solids read from STEP files and meshed with curved T10 cells',
        'closed forms',
        '1e-3 (measured 1.2e-4)',
        'fast',
    ),
    (
        'hollow_sphere_from_a_step_file',
        'analytic',
        'test_cad_meshes.py::test_cm8_a_hollow_sphere',
        'displacement and hoop stress at the inside of a sphere under inner pressure',
        'Lame',
        '0.2 and 2 % in cells of a tenth of the radius (measured 0.10 and 0.98 %)',
        'fast',
    ),
    (
        'rubber_on_the_same_cells',
        'external_solver',
        'test_rubber.py::test_ru8_the_same_cells_in_ngsolve',
        'forces of a bonded pad of rubber, pressed by 20 % and sheared by 30 %, H8 and T11',
        'NGSolve: the same corners, own functions, derivatives and equations (u, volume, mean stress)',
        '1e-10 (measured 2.2e-14)',
        'fast',
    ),
    (
        'cook_membrane_of_rubber',
        'external_solver',
        'test_rubber.py::test_ru7_cook_in_ngsolve',
        "displacement of Cook's membrane at large strains, bulk modulus 2 and 5000 times the shear modulus",
        'NGSolve on its own mesh, order 4 with a continuous mean stress',
        '0.5 % Q9, 1 % T7, 2 % Q4 (measured at most 0.13, 0.62, 0.69 %)',
        'fast',
    ),
    (
        'spinning_tube_that_keeps_its_volume',
        'analytic',
        'test_rubber.py::test_ru6_a_spinning_tube',
        'displacement, mean stress and hoop stress of a turning tube, nu = 0.4999',
        'closed solution in plane strain',
        '1 % (Q4 5 %), order 1.4 (Q4 0.8)',
        'fast',
    ),
    (
        'tube_of_rubber_in_four_steps',
        'analytic',
        'test_rubber.py::test_ru9_a_tube_blown_up',
        'inner radius of a tube blown up to 1.5 times its size, bulk modulus 10 000 times the shear modulus',
        'closed form of an incompressible Mooney-Rivlin tube',
        '1 % (measured 0.20 %)',
        'fast',
    ),
    (
        'ideal_metal_tube_widened',
        'analytic',
        'test_rubber.py::test_ru11_a_tube_that_flows',
        'pressure of an ideally plastic tube at large strains',
        '(2/sqrt 3) yield stress ln(b/a) with the radii of now',
        '2 % (measured 0.38 %)',
        'fast',
    ),
    (
        'products_without_a_matrix',
        'internal_oracle',
        'test_matrix_free.py::test_mf1_products',
        'stiffness times random vectors on uneven and curved meshes, nine kinds of cells',
        'the assembled matrix',
        '1e-13 (measured 8.0e-15)',
        'fast',
    ),
    (
        'bar_of_four_materials',
        'external_solver',
        'test_matrix_free.py::test_mf4_a_bar_of_blocks',
        'displacements and energy of a bar of 32 blocks, moduli 1 to 1000, 15 000 and 107 000 unknowns',
        'direct solver',
        '1e-7 and 1e-9 (measured 1.0e-10 and 6.7e-11)',
        'fast',
    ),
    (
        'memory_of_a_large_solution',
        'internal_oracle',
        'test_matrix_free.py::test_mf5_half_a_million_unknowns',
        'largest memory and time for 540 675 unknowns',
        'the same solution with the assembled matrix',
        'a third and 1.5 times (measured 0.11 and 0.67)',
        'slow',
    ),
    (
        'numbers_of_a_rubber_two_ways',
        'analytic',
        'test_calibration.py::test_cl5_two_other_ways_to_fit',
        'numbers and error bars of four laws of rubber from invented tests',
        'normal equations on closed forms, MINPACK',
        '1e-2 of an error bar (measured 1.1e-4)',
        'fast',
    ),
    (
        'error_bars_against_chance',
        'analytic',
        'test_calibration.py::test_cl4_error_bars_are_as_large_as_they_should_be',
        'distance of the fitted from the true numbers over 60 draws of the scatter',
        'chi-square distribution',
        'four standard deviations of the mean (measured 2.16 for 2 and 3.14 for 3)',
        'fast',
    ),
    (
        'force_with_a_calibrated_card',
        'internal_oracle',
        'test_calibration.py::test_cl9_the_card_in_a_part',
        'force on a cell that uses the card of a calibration, seven laws',
        'the law of the fit',
        '1e-7',
        'fast',
    ),
    (
        'strips_of_a_directional_metal',
        'analytic',
        'test_directional_yield.py::test_dy2_strips_at_an_angle',
        'plastic strain, elongation and r-value of strips cut at five angles from a sheet and from a printed metal',
        'flow rule of Hill (1948) written from the definition',
        '1e-6 (measured 1.2e-11)',
        'fast',
    ),
    (
        'tube_with_normal_anisotropy',
        'analytic',
        'test_directional_yield.py::test_dy5_a_tube_of_a_metal_with_its_own_way_through_the_thickness',
        'largest pressure of a tube of an ideal metal in plane strain, r = 0.4, 1 and 4',
        'yield stress sqrt(2 (1 + r)/(1 + 2 r)) ln(b/a), derived in the registration',
        '1 % (measured 0.16 %)',
        'fast',
    ),
    (
        'bar_strained_back_and_forth',
        'analytic',
        'test_calibration.py::test_cl13_the_spacing_of_the_points_does_not_matter',
        "stress of a bar of Chaboche's law along a path with five turns",
        'rate equations integrated by SciPy (DOP853); implicit steps of the library, extrapolated',
        '1e-6 MPa (measured 3.1e-10); 0.3 MPa (measured 0.04)',
        'fast',
    ),
    (
        'first_terms_of_large_displacements',
        'analytic',
        'test_assumptions.py::test_as2_closed_forms_of_beams',
        'share of the second and third term for a strut and a strip between walls',
        "3/2 P int(w'^2) and the energy of the mean stretch, Euler-Bernoulli",
        '1 % and 2 % (measured 0.03 % and 1.3 %)',
        'fast',
    ),
    (
        'ring_in_water_turning_share',
        'analytic',
        'test_assumptions.py::test_as5_a_ring_in_water',
        'what a pressure that turns adds to the ovalising of a ring',
        '3 E I/R^3 against 4: 2/9 of the second term',
        '1 % (measured 0.05 %)',
        'fast',
    ),
    (
        'neck_of_a_strip',
        'external_solver',
        'test_state_transfer.py::test_lp1_a_neck_in_calculix',
        'width of the neck and force of a strip in plane strain at a plastic strain of 1.15',
        'CalculiX 2.21, the same cells, steps of both extrapolated',
        '2 % (measured 0.6 %)',
        'slow',
    ),
    (
        'tearing_of_a_bar',
        'analytic',
        'test_state_transfer.py::test_lp4_a_crack_band_keeps_the_work',
        'work of tearing a bar on three meshes',
        'fracture energy times area',
        '0.5 % (measured 0.22 %)',
        'fast',
    ),
    (
        'goal_of_a_part',
        'internal_oracle',
        'test_goals_degrees_histories.py::test_gq3_the_mesh_for_a_number',
        'displacement, force of a support and motion of a point on meshes made for them to 0.1 %',
        'the same goals to 2e-5',
        '0.15 % (measured 0.10 %)',
        'fast',
    ),
    (
        'history_on_its_own_mesh',
        'internal_oracle',
        'test_goals_degrees_histories.py::test_ha3_refined_on_the_way',
        'stress and strain of notched bars pulled beyond yield and released, meshes made on the way',
        'a mesh about 25 times finer',
        '4.2 % (measured 4.0 %)',
        'fast',
    ),
    (
        'thin_plate_sweep',
        'analytic',
        'test_thin_cells.py::test_tc2_supported_plate_from_10_to_1000',
        'deflection of a supported square plate of 1/10 to 1/1000, thin H8 cells',
        'double series with shear',
        '3 % (measured 0.9 %)',
        'fast',
    ),
    (
        'thin_shells',
        'published',
        'test_thin_cells.py::test_tc3_published_shells',
        'roof, hemisphere with a hole, twisted beam, pinched cylinder with thin H8 cells',
        'MacNeal and Harder 1985 and later corrections',
        '1 %; cylinder 3 % (measured 0.5 %; 1.2 %)',
        'fast',
    ),
    (
        'thin_panel_calculix',
        'external_solver',
        'test_thin_cells.py::test_tc4_a_panel_with_a_hole_in_calculix',
        'displacements of a bent and twisted panel with a hole',
        'CalculiX, C3D10',
        '2 % (measured 0.8 %)',
        'fast',
    ),
    (
        'channel_that_twists',
        'analytic',
        'test_thin_cells.py::test_tc10_a_channel_buckles_by_twisting',
        'buckling of a channel by bending and by twisting',
        "Vlasov's equations of thin-walled bars",
        '3 % (measured 1.5 %)',
        'fast',
    ),
    (
        'laminate_exact',
        'analytic',
        'test_layered_solids.py::test_lm2_deflection_of_supported_plates',
        'deflection of supported laminates and a sandwich, a/h 4 to 100',
        'three-dimensional elasticity (state space in every ply)',
        '3 % (measured 1.6 % from a/h = 10 on)',
        'fast',
    ),
    (
        'joint_exact',
        'analytic',
        'test_layered_solids.py::test_lm9_the_stress_of_a_joint',
        'shear and normal stress between two plies at every node',
        'three-dimensional elasticity',
        '4 % (measured 0.6 to 3.8 %)',
        'fast',
    ),
    (
        'wound_ring',
        'analytic',
        'test_layered_solids.py::test_lm5_a_ring_with_hoop_and_axial_plies_under_pressure',
        'three orthotropic rings under pressure',
        "Lekhnitskii's solution for each ring",
        '1 % and 2 % (measured 0.14 and 0.05 %)',
        'fast',
    ),
    (
        'laminate_calculix',
        'external_solver',
        'test_layered_solids.py::test_lm6_the_same_cells_in_calculix',
        'off-axis plies, bent and heated, same T10 cells',
        'CalculiX',
        '1e-4 (measured 3e-7)',
        'fast',
    ),
    (
        'round_crack',
        'analytic',
        'test_crack_front.py::test_cf3_a_round_crack',
        'K_I, K_II, K_III along a round crack under tension, pressure on its faces and shear',
        'closed solutions for an endless body',
        '5 % (measured 4.5 %, finer 2.8 %)',
        'fast',
    ),
    (
        'edge_crack',
        'published',
        'test_crack_front.py::test_cf5_an_edge_crack_from_a_file',
        'K_I of an edge crack over 0.3 of a strip',
        'polynomial of the handbooks (Tada)',
        '1 % (measured 0.9 %)',
        'fast',
    ),
    (
        'slanted_crack',
        'analytic',
        'test_crack_front.py::test_cf6_a_slanted_crack_from_a_file',
        'K_I and K_II at both tips of a crack at 45 degrees',
        'closed form',
        '2 % (measured 0.3 %)',
        'fast',
    ),
    (
        'crack_energy',
        'internal_oracle',
        'test_crack_front.py::test_cf4_the_energy_of_a_growing_crack',
        'J and K along the front of an edge crack in a block',
        'difference of the energies of three lengths',
        '2 and 4 % (measured 0.6 and 1.6 %)',
        'fast',
    ),
    (
        'goal_force_closed',
        'analytic',
        'test_goals_degrees_histories.py::test_gq6_a_thick_tube',
        'estimated over true error of the force that widens a thick tube',
        'Lamé',
        '0.6 to 1.4 (T3), 0.7 to 1.3 (T6)',
        'fast',
    ),
    (
        'history_error_sphere',
        'analytic',
        'test_goals_degrees_histories.py::test_ha6_a_hollow_sphere',
        'estimated over true error of a perfectly plastic hollow sphere',
        'Hill 1950',
        '0.6 to 1.4 (measured 0.91, 0.98)',
        'fast',
    ),
    (
        'roof_of_a_shell',
        'published',
        'test_shells_shapes_stresses.py::test_sh7_hinged_roofs',
        'largest load and snap-back of hinged roofs, 12.7 and 6.35 thick',
        'tables of Sze, Liu and Lo 2004',
        '5 % (measured 2.3 and 0.1 %)',
        'fast',
    ),
    (
        'ring_and_hemisphere',
        'published',
        'test_shells_shapes_stresses.py::test_sh5_a_slit_ring',
        'slit ring plate whose cut edges are lifted by 17, at three loads',
        'table of Sze, Liu and Lo 2004',
        '3 % (measured 2.3 %)',
        'fast',
    ),
    (
        'roof_in_calculix',
        'external_solver',
        'test_shells_shapes_stresses.py::test_sh8_a_roof_in_calculix',
        'the path of the roof over its limit point',
        'CalculiX, C3D20R',
        '2 % of the largest load (measured 1.2 %)',
        'fast',
    ),
    (
        'elastica_of_thin_cells',
        'analytic',
        'test_shells_shapes_stresses.py::test_sh4_a_cantilever',
        'cantilever bent to two thirds of its length',
        'elastica (Bisshopp and Drucker)',
        '1 % (measured 0.14 %)',
        'fast',
    ),
    (
        'welded_panel',
        'external_solver',
        'test_shells_shapes_stresses.py::test_rs5_a_welded_panel_in_calculix',
        'largest force of a crooked panel that yields, with stresses along its welds',
        'CalculiX, C3D20R',
        '1 % (measured 0.6 %)',
        'fast',
    ),
    (
        'free_strip_with_stresses',
        'analytic',
        'test_shells_shapes_stresses.py::test_rs2_what_a_free_strip_keeps',
        'stresses that a free strip keeps of a given field',
        'beam theory',
        '1e-3 (measured 1.5e-8)',
        'fast',
    ),
    (
        'heated_strut',
        'analytic',
        'test_shells_shapes_stresses.py::test_tl2_a_heated_strut',
        'deflection of a heated strut between walls up to three thicknesses',
        'shallow theory',
        '2 % (measured 0.1 %)',
        'fast',
    ),
    (
        'motions_across_an_interface',
        'analytic',
        'test_interface_map.py::test_im1_im2_work_and_rigid_motions',
        'work, rigid motions, force and moment across meshes that do not fit, flat, curved, with a gap',
        'virtual work, rigid motions',
        '1e-10, 1e-8 (measured 4e-15, 1e-16)',
        'fast',
    ),
    (
        'constant_traction_across_an_interface',
        'analytic',
        'test_interface_map.py::test_im3_a_constant_traction',
        'constant traction handed to another mesh',
        'closed form',
        '1e-10 (measured 1e-14)',
        'fast',
    ),
    (
        'wave_across_an_interface',
        'analytic',
        'test_interface_map.py::test_im4_a_wave',
        'error of a smooth motion on another mesh, order',
        'smooth functions',
        'order 1.8 and 2.7 (measured 1.93 to 2.98)',
        'fast',
    ),
    (
        'free_beam_modes',
        'analytic',
        'test_common_dynamics.py::test_vr1_a_free_beam',
        'six rigid motions and the first bending modes of a free beam',
        'cos x cosh x = 1',
        '0.2 % (measured 0.1 %)',
        'fast',
    ),
    (
        'beam_under_tension',
        'analytic',
        'test_common_dynamics.py::test_vr2_a_beam_under_tension',
        'frequencies of a pinned beam from 0.9 of its buckling load to three times that in tension',
        'sqrt(1 + N/N_cr)',
        '0.1 % (measured 0.04 %)',
        'fast',
    ),
    (
        'mass_at_the_tip',
        'analytic',
        'test_common_dynamics.py::test_vr3_a_mass_at_the_tip',
        'cantilever with a mass at its tip',
        'roots of the closed form',
        '0.1 % (measured 0.02 %)',
        'fast',
    ),
    (
        'steady_state_in_calculix',
        'external_solver',
        'test_common_dynamics.py::test_vr6_calculix',
        'natural frequencies, response with 2 % damping, frequencies under load',
        'CalculiX, C3D10',
        '0.1 % (measured 0.007, 0.01, 0.03 %)',
        'fast',
    ),
    (
        'shaken_mass',
        'analytic',
        'test_common_dynamics.py::test_vr7_a_mass_that_is_shaken',
        'transmissibility of a mass on a light block and its largest value',
        'oscillator with structural damping',
        '0.1 % (measured 0.0007 %)',
        'fast',
    ),
    (
        'plate_on_simple_supports',
        'analytic',
        'test_common_dynamics.py::test_vr9_a_plate_of_thin_cells',
        'five frequencies of a thin plate, one flat cell across',
        'plate theory',
        '1 % (measured 0.8 %)',
        'fast',
    ),
    (
        'free_beam_of_two_parts',
        'analytic',
        'test_component_modes.py::test_cb5_a_free_beam_of_two_halves',
        'free beam joined from two halves with six modes each',
        'cos x cosh x = 1',
        '0.2 % (measured 0.09 %)',
        'fast',
    ),
    (
        'bounds_of_joined_parts',
        'internal_oracle',
        'test_component_modes.py::test_cb3_cb10_bounds',
        'frequencies of parts joined after a reduction between two bounds that need small matrices only',
        'the whole, not reduced',
        'inside (all of 144)',
        'fast',
    ),
    (
        'plate_on_legs',
        'internal_oracle',
        'test_component_modes.py::test_cb6_a_plate_on_four_legs',
        'plate of flat cells on four beams, ten frequencies',
        'the whole, not reduced',
        '2 % (measured 0.006 %)',
        'fast',
    ),
    (
        'hertz_sphere_and_cylinder',
        'analytic',
        'test_touching.py::test_tf3_hertz',
        'sphere and cylinder pressed on a block: largest pressure, radius of the contact',
        'Hertz',
        '3 % (measured 0.43 %)',
        'fast',
    ),
    (
        'partial_slip_of_a_cylinder',
        'analytic',
        'test_touching.py::test_tf4_partial_slip',
        'cylinder pushed sideways with 0.6 of what friction holds: the part that sticks',
        'Cattaneo and Mindlin',
        '5 % or half a cell (measured 1.3 %)',
        'fast',
    ),
    (
        'press_fit_of_two_rings',
        'analytic',
        'test_touching.py::test_tf7_a_press_fit',
        'pressure of two rings pressed into each other',
        'Lame',
        '0.01 % (measured 1.8e-7)',
        'fast',
    ),
    (
        'contact_in_calculix',
        'external_solver',
        'test_touching.py::test_tf6_calculix',
        'two blocks whose meshes do not fit, one lifted at its end, without and with friction',
        'CalculiX 2.21, mortar contact',
        '1 % and 3 % (measured 0.42 and 1.29 %)',
        'fast',
    ),
    (
        'bolted_joint_that_opens',
        'analytic',
        'test_connections.py::test_bj1_a_joint_that_opens',
        'tension of a bolt before and after its plates part',
        'springs in parallel',
        '1e-6 (measured 4.2e-7)',
        'fast',
    ),
    (
        'bolt_in_calculix',
        'external_solver',
        'test_connections.py::test_bj11_calculix',
        'bolt tightened in one step, frozen and pulled in the next',
        'CalculiX 2.21, pre-tension section',
        '1e-4 (measured 5.0e-8)',
        'fast',
    ),
    (
        'gradient_of_a_part',
        'gradient',
        'test_adjoint_of_parts.py::test_aj2_parts_that_yield',
        'yield stress, hardening and load of four parts with ties, points, springs, oblique supports, heat',
        'central differences',
        '1e-6 (measured 3.2e-9)',
        'fast',
    ),
    (
        'overload_of_a_notch',
        'internal_oracle',
        'test_life_from_states.py::test_lh2_yielded_once',
        'life of a notched bar after an overload that leaves compression in the notch',
        'the count by hand from the states of the solution',
        '1e-9 (measured 1e-15)',
        'fast',
    ),
    (
        'tube_on_three_meshes',
        'analytic',
        'test_error_budget.py::test_eb5_a_tube_with_a_known_answer',
        'thick tube on 144 sets of three meshes: how often the interval of the index holds the true value',
        'Lame',
        '0.9 (measured 0.991)',
        'fast',
    ),
    (
        'order_at_an_inner_corner',
        'analytic',
        'test_error_budget.py::test_eb7_a_sharp_corner',
        'observed order beside an angle of 270 degrees on divided meshes',
        'exponent 0.5445 of the corner',
        '2 % (measured 0.2 %)',
        'fast',
    ),
    (
        'nafems_le1_nested',
        'published',
        'test_error_budget.py::test_eb6_a_published_value',
        'stress at D with its interval on three, four and five divided meshes',
        'NAFEMS LE1, 92.7 MPa; NGSolve 92.658',
        'inside the interval',
        'fast',
    ),
    (
        'bar_with_a_normal_force',
        'analytic',
        'test_part_scatter.py::test_up1_a_normal_force',
        '400 runs of a bar whose force is normal: mean, deviation, share above a limit',
        'closed form',
        '99.9 % intervals',
        'fast',
    ),
    (
        'next_specimen_of_five',
        'analytic',
        'test_part_scatter.py::test_up5_the_next_specimen',
        'how often the next specimen lies above the 95 % quantile drawn from a table of five',
        '5 % exactly',
        '1 % (measured 0.2 %)',
        'fast',
    ),
    (
        'part_after_a_calibration',
        'internal_oracle',
        'test_part_scatter.py::test_up7_from_tests_to_a_part',
        'force of a notched bar inside the interval that a calibration from bars leaves, forty invented laboratories',
        'the part with the true law',
        '0.85 to 1 (measured 0.975)',
        'fast',
    ),
    (
        'laminate_of_three_phases',
        'analytic',
        'test_rve.py::test_rv2_layers',
        "stiffness, thermal expansion and conductivity of layers with different Poisson's ratios",
        'closed form of a laminate',
        '1e-9 (measured 1e-13)',
        'fast',
    ),
    (
        'levin_two_phases',
        'analytic',
        'test_rve.py::test_rv6_levin',
        'thermal expansion of two isotropic phases at random from their stiffness',
        'Levin',
        '1e-9 (measured 6.5e-14)',
        'fast',
    ),
    (
        'checkerboard_conductivity',
        'analytic',
        'test_rve.py::test_rv8_a_checkerboard',
        'conductivity of a checkerboard on divided meshes',
        'sqrt(k1 k2), Dykhne',
        '0.2 % (measured 0.0003 %)',
        'fast',
    ),
    (
        'ladder_of_sizes',
        'external_solver',
        'test_ladder.py::test_ld1_ld2_ld6_two_solvers',
        'work of the load of a block with stiff cubes, multigrid against a direct solver',
        'PARDISO or SuperLU',
        '1e-7 (measured 3.6e-10)',
        'fast',
    ),
    (
        'crack_through_a_plate',
        'analytic',
        'test_crack_growth.py::test_cg7_cg8_through_a_plate',
        'programmes until a crack in the middle of a plate has grown from 5 to 30 mm',
        "integral over Feddersen's K with Tada's correction",
        '1 % (measured 0.5 %)',
        'fast',
    ),
    (
        'crack_that_turns',
        'analytic',
        'test_crack_growth.py::test_cg10_it_finds_its_way',
        'first turn of a crack at 30, 45 and 60 degrees to the load',
        'largest hoop stress',
        '0.5 degrees (measured 0.03)',
        'fast',
    ),
    (
        'arc_crack',
        'analytic',
        'test_crack_growth.py::test_cg11_an_arc',
        'K_I and K_II of an arc under pull from all sides',
        'closed form',
        '1 %, 2 % (measured 0.39, 0.59 %)',
        'fast',
    ),
    (
        'long_crack_breaks',
        'analytic',
        'test_breaking.py::test_br4_a_long_crack',
        'largest load of a plate with an edge crack of 300 mm',
        'K = sqrt(E G)',
        '5 % (measured 0.3 %)',
        'fast',
    ),
    (
        'bar_with_a_nick',
        'analytic',
        'test_breaking.py::test_br1_br2_a_bar',
        'largest force and energy of a bar that breaks at its smallest section',
        'strength times section, energy times section',
        '2 %, 12 % (measured 0.9 %, 4 %)',
        'fast',
    ),
    (
        'strip_against_a_crack_band',
        'internal_oracle',
        'test_breaking.py::test_br5_against_a_crack_band',
        'largest force of a notched strip',
        'crack band on even cells',
        '5 % (measured 2.4 %)',
        'fast',
    ),
    (
        'modes_from_noisy_responses',
        'analytic',
        'test_modal_test.py::test_mt4_modes_from_responses',
        'five modes in responses with noise, 40 draws',
        'the modes that made them',
        'error over error bar 0.8 to 1.25 (measured 0.98 to 1.04)',
        'fast',
    ),
    (
        'modes_in_another_code',
        'external_solver',
        'test_modal_test.py::test_mt12_against_another_code',
        'frequencies and dampings of four modes',
        'sdypy-EMA',
        '1e-4, 1 % (measured 2.5e-6, 1.1e-4)',
        'fast',
    ),
    (
        'bar_that_hits_a_wall',
        'analytic',
        'test_motion.py::test_mo7_a_bar_that_hits_a_wall',
        'force, impulse and duration of the impact of an elastic bar',
        'St Venant: rho c A v for 2L/c',
        '1 %, 2 %, 2 % (measured 0.13 %, 0.63 %, 0.5 %)',
        'fast',
    ),
    (
        'shaken_cantilever_in_another_code',
        'external_solver',
        'test_motion.py::test_mo15_a_shaken_cantilever_as_in_calculix',
        'displacements of a cantilever under a load that goes up and down, 100 steps',
        'CalculiX 2.21, *DYNAMIC, alpha = 0',
        '1e-3 of the largest (measured 1.4e-7)',
        'fast',
    ),
    (
        'tip_on_a_wavy_track',
        'analytic',
        'test_far_sliding.py::test_fs4_a_tip_on_a_wave',
        'height of a round tip that is pushed over a wave, seven places',
        'envelope of the track',
        '0.5 % of the amplitude (measured 0.075 %)',
        'fast',
    ),
    (
        'held_edge_growth',
        'analytic',
        'test_held_edges.py::test_he2_the_stress_grows_with_the_mesh',
        'growth of the largest stress at the end of a clamped face when the cells are halved',
        'Williams, wedge with a held and a free side',
        '3 % (measured 0.18 %)',
        'fast',
    ),
    (
        'cross_ply_that_wears',
        'independent_same_author',
        'test_ply_fatigue.py::test_pf4_a_cross_ply_as_one_equation',
        'cycles until the matrix of a cross-ply fails while its stress moves to the fibres',
        "SciPy's integrator on the one equation that is left",
        '1e-4 (measured 1.2e-5)',
        'fast',
    ),
    (
        'sandwich_beam_stiffness',
        'internal_oracle',
        'test_sandwich_beam.py::test_sb1_stiffness',
        'stiffness of six sandwich beams in three- and four-point bending',
        'plane elements of faces and core with pads',
        '5 % (measured 3.9 % at most)',
        'fast',
    ),
    (
        'open_hole_compression_im7_8552',
        'published',
        'test_ply_damage_compression.py::test_hc6_four_holes',
        'strength of [45/90/-45/0]4s with holes of 3.2 to 25.4 mm in compression, from ply data',
        'Lee and Soutis 2008, quoted by Xu and others 2020',
        '10 % each (measured +1.9, -0.5, +9.8; +13.9 missed)',
        'slow',
    ),
    (
        'crack_and_loose_face',
        'analytic',
        'test_laminate_layers.py::test_ld4_a_crack_and_the_face_beside_it',
        'a 90 degree layer that cracks and whose face comes loose, thin and thick',
        'energy balance of the shear lag',
        '1 % (measured 0.22 %)',
        'fast',
    ),
    (
        'ten_cracks_in_a_row',
        'independent_same_author',
        'test_laminate_layers.py::test_ld5_cracks_one_after_another',
        'places, order and loads of ten cracks in a layer of random strength',
        'exact solution of the shear lag, crack by crack',
        '2 % of the loads (measured 0.4 %)',
        'fast',
    ),
    (
        'sound_in_a_box',
        'analytic',
        'test_sound.py::test_ac1_natural_frequencies_of_a_box',
        'twelve natural frequencies of a room, four elements',
        'c/2 sqrt(sum (n/L)^2)',
        '1 % (measured 0.73 %)',
        'fast',
    ),
    (
        'breathing_sphere',
        'analytic',
        'test_sound.py::test_ac5_a_sphere_that_breathes',
        'pressure near and at 5 m, power; ka = 0.5, 2, 5',
        'spherical wave',
        '1 % (measured 0.48 %)',
        'fast',
    ),
    (
        'cabin_by_ngsolve',
        'external_solver',
        'test_sound.py::test_ac9_a_cabin_by_another_code',
        'room with a sloping wall, a lining and a vibrating floor',
        'NGSolve, cells of order 5',
        '1 % (measured 0.056 %)',
        'fast',
    ),
    (
        'flexible_wall_over_water',
        'analytic',
        'test_wet_structures.py::test_va2_a_flexible_wall_over_a_box_of_water',
        'five natural frequencies of wall and water, pressure for four frequencies',
        'double series with counted frequencies',
        '1 % (measured 0.22 %)',
        'fast',
    ),
    (
        'wall_between_rooms_by_ngsolve',
        'external_solver',
        'test_wet_structures.py::test_va15_a_wall_between_two_rooms_by_another_code',
        'steel wall between two rooms of water, three frequencies',
        'NGSolve, cells of order 4',
        '1 % (measured 0.20 %)',
        'fast',
    ),
    (
        'one_and_two_walls',
        'analytic',
        'test_wet_structures.py::test_va9_one_wall_and_two_walls',
        'transmission loss at a right angle, 50 to 1000 Hz',
        'mass law; exact layers',
        '1 dB; 0.1 dB (measured 2.7e-4 dB)',
        'fast',
    ),
    (
        'water_hammer',
        'analytic',
        'test_wet_structures.py::test_va14_water_hammer',
        'pressure, front and wall of a steel pipe after a sudden flow',
        'Korteweg with a thick wall',
        '2 % (measured 0.4 %)',
        'fast',
    ),
    (
        'section_flutter',
        'independent_same_author',
        'test_aeroelastic_section.py::test_se6_flutter_against_the_plate',
        'flutter speed and frequency of three airfoils on springs',
        'integral equation of the vorticity on the plate and its wake',
        '1e-4 (measured 4e-7)',
        'fast',
    ),
    (
        'lift_after_a_gust',
        'analytic',
        'test_aeroelastic_section.py::test_se11_lift_after_a_sudden_change',
        'lift after a sudden turn and in a sharp gust',
        'Wagner and Kussner',
        '1e-3; 3e-3 (measured 5e-6; 1.4e-4)',
        'fast',
    ),
    (
        'lattices_by_panelaero',
        'external_solver',
        'test_lifting_surface.py::test_ws5_the_same_lattice_by_another_program',
        'swept tapered wing, steady and at three reduced frequencies, M = 0 and 0.7',
        'PanelAero 2025.8 (DLR)',
        '1e-6; 1 % (measured 7e-16; 0.54 %)',
        'fast',
    ),
    (
        'wing_that_twists',
        'analytic',
        'test_lifting_surface.py::test_we2_a_wing_that_only_twists',
        'divergence, twist along the span',
        'closed form in strips',
        '1e-3; 2e-3 (measured 2.6e-4; 5.7e-4)',
        'fast',
    ),
    (
        'goland_wing',
        'analytic',
        'test_lifting_surface.py::test_wf1_golands_wing_in_strips',
        'flutter of a uniform cantilever wing',
        'exact differential equations along the span',
        '0.5 % (measured 0.10 %)',
        'fast',
    ),
    (
        'goland_wing_by_panelaero',
        'external_solver',
        'test_lifting_surface.py::test_wf3_golands_wing_with_the_doublets_of_another_program',
        'flutter of the same wing with doublets',
        'matrices of PanelAero 2025.8',
        '1 % (measured 0.06 %)',
        'slow',
    ),
    (
        'agard_445_6',
        'published',
        'test_lifting_surface.py::test_wf5_the_wing_agard_445_6',
        'natural frequencies and flutter speed at M = 0.499',
        'wind tunnel (extracts; speed from memory)',
        '5 %; 10 % (measured 4.1 %; 6.1 %)',
        'fast',
    ),
    (
        'two_grey_plates',
        'independent_same_author',
        'test_radiation.py::test_rd5_two_grey_plates',
        'heat of two grey strips with open sides',
        'integral equation of the radiosity at Gauss points',
        '2 % with 8 facets (measured 0.12 %)',
        'fast',
    ),
    (
        'concentric_tubes_with_radiation',
        'analytic',
        'test_radiation.py::test_rd6_tubes_and_the_view_past_the_inner_one',
        'conduction, grey exchange, conduction; view of the outer tube of itself',
        'closed form of concentric cylinders',
        '2 % (measured 3e-6)',
        'fast',
    ),
    (
        'nafems_t2',
        'published',
        'test_radiation.py::test_rd7_slab_and_fin',
        'slab with one radiating face, 927.0 K',
        'NAFEMS T2 (from memory) and the equation of the slab',
        '0.1 K (measured 0.004 K)',
        'fast',
    ),
    (
        'radiating_fin',
        'analytic',
        'test_radiation.py::test_rd7_slab_and_fin',
        'thin fin to space at 0 K',
        'first integral of the fin equation',
        '1e-3 (measured 3e-5)',
        'fast',
    ),
    (
        'cavity_radiation_by_calculix',
        'external_solver',
        'test_radiation.py::test_rd14_calculix',
        'two plates with open sides, same mesh of H8',
        'CalculiX 2.21, cavity radiation',
        '2 % of the drop (measured 0.12 %)',
        'fast',
    ),
    (
        'radiation_by_scikit_fem',
        'external_solver',
        'test_radiation.py::test_rd12_same_as_the_grid_and_scikit_fem',
        'irregular triangles, two radiating sides',
        'scikit-fem',
        '1e-8 K (measured 9e-13 K)',
        'fast',
    ),
    (
        'kelvin_effect',
        'analytic',
        'test_self_heating.py::test_tm1_pulled_and_colder',
        'cube that is pulled without exchange of heat',
        'closed form',
        '1e-9 K (measured 6e-14 K)',
        'fast',
    ),
    (
        'coupled_layer',
        'analytic',
        'test_self_heating.py::test_tm14_layer_with_shorter_steps',
        'layer under sudden pressure, coupled both ways',
        'series with the capacity of the coupled problem',
        '1 % (measured 0.47 %)',
        'slow',
    ),
    (
        'coupled_made_up_solution',
        'mms',
        'test_self_heating.py::test_tm15_orders_with_and_without_conduction',
        'displacement and temperature in plane strain',
        'manufactured solution',
        'orders 3 less 0.25',
        'fast',
    ),
    (
        'yielding_strip_with_cold_ends',
        'analytic',
        'test_self_heating.py::test_tm10_strip_that_yields_and_cools',
        'plastic work and conduction',
        'sum of sines',
        '1 % (measured 0.16 %)',
        'fast',
    ),
    (
        'free_thermal_curvature',
        'analytic',
        'test_heated_laminates.py::test_lp1_free_curvature',
        'unsymmetric laminates cooled by 100 degrees, crooked facets',
        'classical laminate theory',
        '1e-6 (measured 6e-11)',
        'fast',
    ),
    (
        'strip_of_two_metals',
        'analytic',
        'test_heated_laminates.py::test_lp1_two_metals',
        'curvature of two metals when heated',
        'Timoshenko 1925, as a plate',
        '1e-6 (measured 3e-12)',
        'fast',
    ),
    (
        'vibration_under_heat',
        'analytic',
        'test_heated_laminates.py::test_lp2_heated_plate',
        'four frequencies of a cross-ply plate between fixed edges at four temperatures',
        'closed form of the thin plate',
        '2 % (measured 0.97 %)',
        'fast',
    ),
    (
        'cantilever_of_five_sections',
        'analytic',
        'test_shape_and_sizes.py::test_sz4_the_cantilever_of_svanberg',
        'least weight of five hollow squares for a tip displacement',
        'closed form derived in the test; 1.340 published by Svanberg 1987 (not read)',
        '1e-4 (measured 4e-12)',
        'fast',
    ),
    (
        'hole_of_even_stress',
        'analytic',
        'test_shape_and_sizes.py::test_sh4_the_hole_of_even_stress',
        'outline of a hole in a sheet under 2 : 1, from a circle',
        "ellipse with a/b = 2 (Inglis's formula)",
        'a/b 3 % (measured 0.2 %), stress 1.5 % even (0.9 %)',
        'fast',
    ),
    (
        'thinnest_cylinder',
        'analytic',
        'test_shape_and_sizes.py::test_sh5c_the_miss_is_that_of_the_mesh',
        'wall under inner pressure for a von Mises limit, outer and inner radius designed',
        'Lame',
        '1.5e-4 (measured 9.2e-5), order 1.8',
        'fast',
    ),
    (
        'optimum_of_a_sum_of_reciprocals',
        'analytic',
        'test_optimality.py::test_op1b_what_it_says_is_true',
        'forty variables under a weight, some at their bounds, four optimizers',
        'closed form',
        '1e-4 where a run says it converged',
        'fast',
    ),
    (
        'probability_of_two_normal_numbers',
        'analytic',
        'test_reliability.py::test_rb1_rb3_two_normal_numbers',
        'strength minus load, with and without correlation',
        'closed form',
        '1e-8 (measured 1e-15)',
        'fast',
    ),
    (
        'wall_of_three_conductors',
        'analytic',
        'test_response_contract.py::test_rc2_heat_through_a_wall',
        'thermal compliance and its derivatives by three conductivities',
        'resistances in series',
        '1e-9 (measured 1e-11)',
        'fast',
    ),
    (
        'disc_and_ball_cut_out',
        'analytic',
        'test_black_and_white.py::test_cu1_disc_and_ball',
        'area, volume and surface of a disc and a ball cut out of meshes',
        'closed forms',
        'orders 1.8 and 3 (measured 2 and 4)',
        'fast',
    ),
    (
        'random_surfaces_cut_out',
        'analytic',
        'test_black_and_white.py::test_cu2_cu3_random_surfaces',
        'volume and faces of 40 parts cut along random surfaces',
        'part of a simplex where a linear function is positive',
        '1e-12 (measured 3e-13)',
        'fast',
    ),
    (
        'bar_heated_between_walls',
        'analytic',
        'test_heat_as_a_limit.py::test_tr1_a_held_bar',
        'displacements of a heated bar with twelve moduli between walls, and their derivatives',
        'closed form',
        '1e-9 (measured 6e-14)',
        'fast',
    ),
    (
        'heated_column_buckles',
        'analytic',
        'test_heat_as_a_limit.py::test_tr2_a_heated_column',
        'critical temperature of a clamped column, Q4 with 8 cells across',
        'Euler with the shear of the section',
        '3 % (measured 0.34 %)',
        'fast',
    ),
    (
        'slab_while_it_warms_up',
        'analytic',
        'test_heat_as_a_limit.py::test_tr7_a_free_slab_on_the_way',
        'stress across a free slab with heat into one face, at four times',
        'series for the temperature, closed form for the free slab',
        '1 % of the largest (measured 0.79 %)',
        'fast',
    ),
    (
        'mass_law_by_the_thickness',
        'analytic',
        'test_sound_of_a_design.py::test_sp1_a_wall_that_slides',
        'transmission loss of a wall that slides in a tube, and its derivative by the thickness',
        'mass law',
        '1e-5 (measured 2.6e-6)',
        'fast',
    ),
    (
        'neutral_point_by_the_structure',
        'analytic',
        'test_wings_as_a_design.py::test_wd1_the_airfoil_on_two_springs',
        'derivative of a flutter speed by stiffness, mass, static moment and inertia of an airfoil on two springs',
        "determinant with Theodorsen's forces, 30 digits",
        '1e-7 (measured 2.5e-11)',
        'fast',
    ),
    (
        'shallow_arch_with_a_deviation',
        'analytic',
        'test_limit_states_of_a_design.py::test_ls1_a_shallow_arch_by_the_theory_of_shallow_arches',
        'largest load of clamped arches with L/h = 50, 100 and 200, as drawn and with a deviation',
        'theory of shallow arches (equilibrium with the crown deflection as parameter)',
        '2, 0.5 and 0.2 per cent (measured 1.40, 0.26, 0.12)',
        'fast',
    ),
)
BENCHMARKS: tuple[Benchmark, ...] = tuple(Benchmark(r[0], r[1], T + r[2], *r[3:])
                                          for r in _BENCHMARK_ROWS)


# ---------------------------------------------------------------------------------------------- materials
@dataclass(frozen=True)
class MaterialRecord:
    """A material data record (08 §3). ``kind``: synthetic | nominal | typical | test_measured | design_allowable;
    ``family``: isotropic (values E0, nu, rho) | orthotropic (E1 … nu23, rho); ``units``: "dimensionless" (consistent
    user units, copied as they are) or "SI" (Pa, kg/m^3; converted into the config's ``units`` section).

    A record that is not synthetic needs a source, a page or table and a licence (:func:`validate_material`). No
    real material value is entered without having read its source and licence. The real records are the elastic
    constants of :data:`~toporlogy.core.material_data.ENGINEERING_MATERIALS` (one copy of the numbers); the ones
    written out below are synthetic.
    """

    id: str
    kind: str
    family: str
    values: Mapping[str, float]
    units: str
    source: str
    used_by: tuple[str, ...] = ()
    note: str = ""
    grade: str = ""
    condition: str = ""
    temperature: str = ""
    uncertainty: Mapping[str, str] = field(default_factory=dict)
    page_or_table: str = ""
    licence: str = ""
    applicability: str = ""


MATERIAL_KINDS = ("synthetic", "nominal", "typical", "test_measured", "design_allowable")
MATERIAL_UNITS = ("dimensionless", "SI")
_ISO_KEYS, _ORTHO_KEYS = ("E0", "nu"), ("E1", "E2", "E3", "G12", "G13", "G23", "nu12", "nu13", "nu23")
_MODULI = {"E0", "E1", "E2", "E3", "G12", "G13", "G23"}
_PRESSURE_DIM, _DENSITY_DIM = (-1, 1, -2, 0), (-3, 1, 0, 0)


def _engineering_records() -> tuple[MaterialRecord, ...]:
    """The records with E, nu and rho at room temperature among the engineering materials."""
    from toporlogy.core.material_data import DATA_SOURCES, ENGINEERING_MATERIALS
    out = []
    for m in ENGINEERING_MATERIALS.values():
        if all(k in m.values for k in ("E", "nu", "rho")):
            e = m.values["E"]
            out.append(MaterialRecord(
                m.id, e.basis, "isotropic", {"E0": e.value, "nu": m.values["nu"].value, "rho": m.values["rho"].value},
                "SI", DATA_SOURCES[e.source].title, (T + "test_material_data.py",),
                "strengths, temperature laws and their sources: python -m toporlogy materials " + m.id, grade=m.name,
                condition=m.condition, temperature="room temperature", page_or_table=e.where,
                licence=DATA_SOURCES[e.source].licence, applicability="linear elasticity at room temperature"))
    return tuple(out)


MATERIALS: tuple[MaterialRecord, ...] = (
    MaterialRecord("synthetic_unit_isotropic", "synthetic", "isotropic", {"E0": 1.0, "nu": 0.3, "rho": 1.0},
                   "dimensionless", "schema default (configuration/schema.py _MATERIAL)",
                   ("examples/*.yaml without a material block",),
                   "not a real material; the default of every config"),
    MaterialRecord("synthetic_auxetic_isotropic", "synthetic", "isotropic", {"E0": 1.0, "nu": -0.5, "rho": 1.0},
                   "dimensionless", "chosen for tests (docs/olcumler/malzeme_katalog_onkayit.md C4)",
                   (T + "test_material_catalog.py",), "not a real material: a negative Poisson ratio inside (-1, 1/2)"),
    MaterialRecord("synthetic_orthotropic_ply", "synthetic", "orthotropic",
                   {"E1": 40.0, "E2": 9.0, "E3": 9.0, "G12": 4.0, "G13": 4.0, "G23": 3.2, "nu12": 0.28, "nu13": 0.28,
                    "nu23": 0.4, "rho": 1.0}, "dimensionless", "the README physics example (round numbers)",
                   ("README.md",), "not a real material: ratios of the order of a fibre ply"),
    MaterialRecord("synthetic_orthotropic_high_nu23", "synthetic", "orthotropic",
                   {"E1": 10.0, "E2": 1.0, "E3": 1.0, "G12": 0.5, "G13": 0.5, "G23": 0.3, "nu12": 0.05, "nu13": 0.05,
                    "nu23": 0.65, "rho": 1.0}, "dimensionless",
                   "chosen for tests (docs/olcumler/malzeme_katalog_onkayit.md C4)", (T + "test_material_catalog.py",),
                   "not a real material: positive definite with nu23 > 1/2 (anisotropic bounds differ from isotropic)"),
    MaterialRecord("synthetic_si_isotropic", "synthetic", "isotropic", {"E0": 2.0e11, "nu": 0.3, "rho": 8000.0},
                   "SI", "chosen for tests (docs/olcumler/malzeme_katalog_onkayit.md C6)",
                   (T + "test_material_catalog.py",),
                   "not a real material: round numbers of the order of a steel, in Pa and kg/m^3"),
    *_engineering_records(),
)


def validate_material(m: MaterialRecord) -> None:
    """Refuse a record that is incomplete or physically inadmissible; the message names the field."""
    from toporlogy.core.linear_elastic import isotropic_moduli
    from toporlogy.core.material import Orthotropic
    if m.kind not in MATERIAL_KINDS:
        raise ValueError(f"{m.id}: kind {m.kind!r} (one of {', '.join(MATERIAL_KINDS)})")
    if m.units not in MATERIAL_UNITS:
        raise ValueError(f"{m.id}: units {m.units!r} (one of {', '.join(MATERIAL_UNITS)})")
    if not m.source:
        raise ValueError(f"{m.id}: source is required")
    if m.kind != "synthetic":
        for f in ("page_or_table", "licence"):
            if not getattr(m, f):
                raise ValueError(f"{m.id}: a {m.kind} record needs {f} (08 §3: traceable source, page and licence)")
    v = dict(m.values)
    if "rho" in v and not v["rho"] > 0:
        raise ValueError(f"{m.id}: rho > 0 is required")
    if m.family == "isotropic":
        if [k for k in _ISO_KEYS if k not in v] or set(v) - {*_ISO_KEYS, "rho"}:
            raise ValueError(f"{m.id}: isotropic values are E0, nu (and rho), got {sorted(v)}")
        try:
            isotropic_moduli(E=float(v["E0"]), nu=float(v["nu"]))
        except ValueError as e:
            raise ValueError(f"{m.id}: E0 / nu not admissible: {e}") from None
    elif m.family == "orthotropic":
        if [k for k in _ORTHO_KEYS if k not in v] or set(v) - {*_ORTHO_KEYS, "rho"}:
            raise ValueError(f"{m.id}: orthotropic values are {', '.join(_ORTHO_KEYS)} (and rho), got {sorted(v)}")
        try:
            Orthotropic(*(float(v[k]) for k in _ORTHO_KEYS))
        except ValueError as e:
            raise ValueError(f"{m.id}: orthotropic constants not admissible: {e}") from None
    else:
        raise ValueError(f"{m.id}: family {m.family!r} (isotropic or orthotropic)")


def material_section(raw: Mapping[str, Any], system: Any) -> dict[str, Any]:
    """The ``material`` section with ``catalog: <id>`` replaced by the record's values: E0 / nu / rho (isotropic) or
    E0 = E1 and an ``orthotropic`` block. An SI record needs the config's ``units`` section (``system``, a
    :class:`~toporlogy.configuration.units.UnitSystem`) and is converted into it. A key given beside ``catalog`` that
    the record also sets is refused (one source per value)."""
    ids = {m.id: m for m in MATERIALS}
    rid = str(raw["catalog"])
    if rid not in ids:
        from toporlogy.configuration.registry import suggest
        raise ValueError(f'no material "{rid}" in the catalog{suggest(rid, list(ids)) or ""} '
                         f"(ids: {', '.join(ids)})")
    m = ids[rid]
    v = dict(m.values)
    if m.units == "SI":
        if system is None:
            raise ValueError(f"{rid} is in SI units: add a top-level units section, e.g. units: {{length: mm, "
                             f"force: N}}")
        v = {k: (system.from_si(x, _PRESSURE_DIM) if k in _MODULI else
                 system.from_si(x, _DENSITY_DIM) if k == "rho" else x) for k, x in v.items()}
    out: dict[str, Any] = {k: x for k, x in raw.items() if k != "catalog"}
    if m.family == "isotropic":
        sets: dict[str, Any] = {k: v[k] for k in ("E0", "nu", "rho") if k in v}
    else:
        sets = {"E0": v["E1"], "orthotropic": {k: v[k] for k in _ORTHO_KEYS}}
        if "rho" in v:
            sets["rho"] = v["rho"]
    clash = sorted(set(sets) & set(out))
    if clash:
        raise ValueError(f"{', '.join(clash)} given both by catalog {rid} and in the config")
    return {**out, **sets}


# ---------------------------------------------------------------------------------------------- compatibility
@dataclass(frozen=True)
class Cell:
    status: str
    evidence: tuple[str, ...] = ()
    reason: str = ""
    enforced: str = ""                    # UNSUPPORTED: component | catalog | first_evaluation


PHYS = ("elasticity", "elasticity_gmg", "modal", "nonlinear_elasticity", "tensor_elasticity", "thermoelastic",
        "transient_heat", "dynamics_newmark", "plate", "heat_conduction", "flow", "conjugate_heat",
        "thermomechanical", "free_body")

# responses that do not read the study's physics (no state solve, or an own auxiliary solve); evidence with elasticity
PHYSICS_INDEPENDENT: dict[str, tuple[str, ...]] = {
    "volume": (T + "test_gradients.py::test_volume_weighted_and_unweighted",),
    "centre_of_mass": (T + "test_mass_properties.py::test_mp7_mp8_study_responses_value_and_gradient",),
    "inertia": (T + "test_mass_properties.py::test_mp7_mp8_study_responses_value_and_gradient",),
    "spin_stability": (T + "test_mass_distribution.py::test_dm10_responses_and_their_derivatives",),
    "axis_tilt": (T + "test_mass_distribution.py::test_dm10_responses_and_their_derivatives",),
    "effective_stiffness": (T + "test_homogenization.py::test_h15_h16_study_responses_value_and_gradient",),
    "effective_poisson": (T + "test_homogenization.py::test_h15_h16_study_responses_value_and_gradient",),
    "band_gap": (T + "test_periodic_waves.py::test_bw10_the_derivative_of_a_gap",),
    "dilated_volume": (T + "test_robust.py::test_gradcheck_robust_compliance_and_dilated_volume",),
    "local_volume": (T + "test_lengthscale.py::test_gradcheck_local_volume_and_grey",),
    "grey_level": (T + "test_lengthscale.py::test_gradcheck_local_volume_and_grey",),
    "conduction_connectivity": (T + "test_connectivity.py::test_gradcheck_conduction_connectivity",),
    "coupling_compliance": (T + "test_connectivity.py::test_gradcheck_coupling_compliance",),
    "phase_volume": (T + "test_multi_material.py::test_v4_gradients_finite_difference",),
    "mass": (T + "test_multi_material.py::test_v4_gradients_finite_difference",),
    "cost": (T + "test_multi_material.py::test_v4_gradients_finite_difference",),
    "fluid_volume": (T + "test_flow.py::test_nf7_design_gradients_of_the_flow_responses",),
}
# composites: their status is the weakest status of their parts
COMPOSITE_RESPONSES = ("maximize", "weighted_sum")

_MODAL_ONLY = Cell(UNSUPPORTED, reason="needs physics modal", enforced="component")
_NO_STATE = Cell(UNSUPPORTED, reason="needs the static state u; physics modal solves an eigenproblem only",
                 enforced="catalog")
_NV = Cell(NOT_VERIFIED)
TRANSIENT_PHYSICS = ("transient_heat", "dynamics_newmark")
_NO_STATE_TRANSIENT = Cell(UNSUPPORTED, reason="needs the static state u; the transient physics integrates a time "
                                               "history (no static state)", enforced="catalog")
# physics whose static state is not a displacement field
_OTHER_STATE = {p: Cell(UNSUPPORTED, reason=f"needs the static state u (displacements); the state of {p} is {state}",
                        enforced="catalog")
                for p, state in (("heat_conduction", "the nodal temperature"), ("flow", "velocity and pressure"),
                                 ("conjugate_heat", "velocity, pressure and temperature"))}
_NO_DISPLACEMENT = (*TRANSIENT_PHYSICS, *_OTHER_STATE)
_STATE_T = {**{p: _NO_STATE_TRANSIENT for p in TRANSIENT_PHYSICS}, **_OTHER_STATE}
_MODAL_ONLY_T = {p: _MODAL_ONLY for p in (*_NO_DISPLACEMENT, "free_body")}
_NONLINEAR_ONLY_T = {p: Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component")
                     for p in (*_NO_DISPLACEMENT, "free_body")}


def _row(**cells: Cell) -> dict[str, Cell]:
    return {p: cells.get(p, _NV) for p in PHYS}


RESPONSE_MATRIX: dict[str, dict[str, Cell]] = {
    "compliance": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_gradients.py::test_compliance_single_case",
                                    T + "test_independent_vv.py::test_top88_fixed_design_objective_and_sensitivity")),
        elasticity_gmg=Cell(SUPPORTED, (T + "test_gmg.py::test_gradients",
                                        T + "test_gmg.py::test_study_regression_against_direct")),
        modal=_NO_STATE,
        nonlinear_elasticity=Cell(EXPERIMENTAL, (T + "test_nonlinear.py::test_v6_end_compliance_gradient_finite_"
                                                     "difference",),
                                  "same number as end_compliance by construction (EndCompliance subclasses "
                                  "Compliance); only end_compliance is tested"),
        tensor_elasticity=Cell(SUPPORTED, (
            T + "test_material_design.py::test_k8b_scalar_limit_matches_multiphase_simp",
            T + "test_material_design.py::test_g1_compliance_gradient_finite_difference")),
        thermoelastic=Cell(SUPPORTED, (T + "test_thermoelastic_study.py::test_ts2_value_equals_direct_thermoelastic",
                                       T + "test_thermoelastic_study.py::test_ts3_gradient_finite_difference"),
                           "c = F_totᵀ U with the design-dependent thermal load"),
        thermomechanical=Cell(SUPPORTED, (T + "test_thermomechanical.py::test_tm5_design_gradients",),
                              "c = F_totᵀ U; the thermal load follows the temperature of the design"),
        plate=Cell(SUPPORTED, (T + "test_plate.py::test_pq1_pq2_study_value_and_gradient",
                               T + "test_plate.py::test_py1_yaml_equals_python_plate_study"),
                   "c = Fᵀ w with the plate's own load (pressure / transverse force)"),
        free_body=Cell(SUPPORTED, (T + "test_body_motion.py::test_dt7_bar_and_beam_in_closed_form",
                                   T + "test_body_motion.py::test_dt11_study_from_a_file"),
                       "the inertia forces do no work on a displacement in the mean axes")),
    "robust_compliance": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_robust.py::test_gradcheck_robust_compliance_and_dilated_volume",)),
        modal=_NO_STATE),
    "scenario_compliance": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_yaml_research_responses.py::test_value_and_gradient",
                                    T + "test_uq.py::test_u10b_robust_gradients_match_finite_differences")),
        modal=_NO_STATE),
    **{r: {p: (Cell(SUPPORTED, (T + "test_vibration.py::test_hr9_design_gradients",
                                T + "test_vibration.py::test_hr1_bar_closed_form"),
                    "own complex solve per frequency") if p == "elasticity" else
               Cell(UNSUPPORTED, reason="needs physics elasticity", enforced="component")) for p in PHYS}
       for r in ("harmonic_compliance", "harmonic_displacement")},
    **{r: {p: (Cell(SUPPORTED, (T + "test_band_design.py::" + t,), "own small model of the band for each design")
               if p == "elasticity" else
               Cell(UNSUPPORTED, reason="needs physics elasticity", enforced="component")) for p in PHYS}
       for r, t in (("band_peak", "test_bd1_peaks_and_their_derivatives"),
                    ("band_rms", "test_bd3_mean_square"), ("band_stress", "test_bd5_stress"))},
    "excluded_band": _row(
        elasticity=_MODAL_ONLY, elasticity_gmg=_MODAL_ONLY, nonlinear_elasticity=_MODAL_ONLY, **_MODAL_ONLY_T,
        modal=Cell(SUPPORTED, (T + "test_band_design.py::test_bd4_a_band_without_resonance",),
                   "all modes up to beyond the band")),
    "fail_safe_compliance": {p: (Cell(SUPPORTED, (T + "test_fail_safe.py::test_fs1_value_against_a_dense_solve",
                                                  T + "test_fail_safe.py::test_fs2_gradient"),
                                      "one factorisation per damage case") if p == "elasticity" else
                                 Cell(UNSUPPORTED, reason="needs physics elasticity", enforced="component"))
                             for p in PHYS},
    "compliance_case": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_yaml_research_responses.py::test_value_and_gradient",)),
        modal=_NO_STATE),
    "displacement": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_gradients.py::test_non_self_adjoint_displacement",
                                    T + "test_compose.py::test_displacement_value_and_gradient")),
        modal=_NO_STATE,
        nonlinear_elasticity=Cell(SUPPORTED, (T + "test_nonlinear.py::test_v5_large_deflection_cantilever_elastica",
                                              T + "test_nonlinear.py::test_v6_end_compliance_gradient_finite_"
                                                  "difference")),
        thermomechanical=Cell(SUPPORTED, (T + "test_thermomechanical.py::test_tm5_design_gradients",)),
        free_body=Cell(SUPPORTED, (T + "test_body_motion.py::test_dt6_free_body_against_the_bordered_system",
                                   T + "test_body_motion.py::test_dt8_design_derivatives"),
                       "measured in the mean axes of the body")),
    "stress": _row(
        **_STATE_T,
        free_body=Cell(SUPPORTED, (T + "test_body_motion.py::test_dt11_study_from_a_file",)),
        thermoelastic=Cell(SUPPORTED, (T + "test_thermomechanical.py::test_tm2_clamped_plate_stress",),
                           "von Mises without the thermal strain; uniform temperature rise"),
        thermomechanical=Cell(SUPPORTED, (T + "test_thermomechanical.py::test_tm5_design_gradients",
                                          T + "test_thermomechanical.py::test_tm4_stress_response_equals_the_"
                                              "element_stress"), "the thermal strain is removed"),
        elasticity=Cell(SUPPORTED, (T + "test_stress.py::test_gradient_aggregated_stress",
                                    T + "test_independent_stress.py::test_s2_von_mises_index")),
        modal=_NO_STATE,
        nonlinear_elasticity=Cell(NOT_VERIFIED, reason="builds; the small-strain stress of the stress response on a "
                                                       "large-displacement state is not a verified measure (risk)")),
    "fatigue": _row(
        **_STATE_T,
        **{p: Cell(SUPPORTED, (T + "test_heat_as_a_limit.py::test_tr3_derivatives",
                               T + "test_heat_as_a_limit.py::test_tr5_heated_and_cooled"),
                   "blocks between two states only: from the cold part to the state of a load case and back, or "
                   "between two of them; a thermal stress does not follow the amplitude of a load")
           for p in ("thermoelastic", "thermomechanical")},
        nonlinear_elasticity=Cell(UNSUPPORTED, reason="a block scales the stress of a load case with its amplitude; "
                                                      "the stress of large displacements is not proportional to it",
                                  enforced="catalog"),
        elasticity=Cell(SUPPORTED, (T + "test_multiaxial_fatigue.py::test_fa8_the_index_of_a_programme",
                                    T + "test_multiaxial_fatigue.py::test_fa9_a_bracket_for_many_cycles"),
                        "blocks of proportional loading, one after the other"),
        modal=_NO_STATE),
    "reliability": _row(
        **_STATE_T,
        **{p: Cell(UNSUPPORTED, reason=f"random factors on the loads need displacements that go with them; {why}",
                   enforced="first_evaluation")
           for p, why in (("thermoelastic", "heat moves the part, too"),
                          ("thermomechanical", "heat moves the part, too"),
                          ("nonlinear_elasticity", "large displacements do not"))},
        elasticity=Cell(SUPPORTED, (T + "test_reliability.py::test_rb6_derivative",
                                    T + "test_reliability.py::test_rb11_from_a_file"),
                        "displacement, compliance and stress under random loads; stiffness and strength may scatter"),
        modal=_NO_STATE),
    "stress_augmented_lagrangian": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_stress.py::test_gradient_augmented_lagrangian",)),
        modal=_NO_STATE),
    "buckling": _row(
        **_STATE_T,
        elasticity=Cell(SUPPORTED, (T + "test_buckling.py::test_gradient_buckling_ks",
                                    T + "test_independent_buckling.py::test_load_factors_equal_the_dense_"
                                        "independent_solution")),
        elasticity_gmg=Cell(UNSUPPORTED, reason="buckling needs plain Elasticity (direct solver)", enforced="catalog"),
        **{p: Cell(SUPPORTED, (T + "test_heat_as_a_limit.py::test_tr2_a_heated_column",
                               T + "test_heat_as_a_limit.py::test_tr3_derivatives"),
                   "the factor multiplies the loads and the temperature difference together")
           for p in ("thermoelastic", "thermomechanical")},
        free_body=Cell(UNSUPPORTED, reason="a free body buckles with its rigid motions free; the supports of the "
                                           "solution would hold them", enforced="catalog"),
        modal=_NO_STATE,
        nonlinear_elasticity=Cell(UNSUPPORTED, reason="linear buckling about a linear prestress; not defined on the "
                                                      "non-linear state", enforced="catalog")),
    "end_strain_energy": _row(
        **_NONLINEAR_ONLY_T,
        elasticity=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component"),
        elasticity_gmg=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component"),
        modal=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component"),
        nonlinear_elasticity=Cell(SUPPORTED, (T + "test_nonlinear_solvers.py::"
                                                  "test_t1_t2_end_strain_energy_taylor_remainder",),
                                  "hyperelastic materials only (svk, neo_hooke); a stateful law is refused"),
        tensor_elasticity=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component")),
    "end_compliance": _row(
        **_NONLINEAR_ONLY_T,
        elasticity=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component"),
        elasticity_gmg=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component"),
        modal=Cell(UNSUPPORTED, reason="needs physics nonlinear_elasticity", enforced="component"),
        nonlinear_elasticity=Cell(SUPPORTED, (T + "test_nonlinear.py::test_v6_end_compliance_gradient_finite_"
                                                  "difference",
                                              T + "test_nonlinear_orientation.py::test_n4_end_compliance_gradient_"
                                                  "with_a_field"))),
    "tracked_frequency": _row(
        elasticity=_MODAL_ONLY, elasticity_gmg=_MODAL_ONLY, nonlinear_elasticity=_MODAL_ONLY, **_MODAL_ONLY_T,
        modal=Cell(SUPPORTED, (T + "test_mode_identity.py::test_di4_a_frequency_through_a_crossing",),
                   "follows a motion, not a number")),
    **{r: _row(elasticity=_MODAL_ONLY, elasticity_gmg=_MODAL_ONLY, nonlinear_elasticity=_MODAL_ONLY, **_MODAL_ONLY_T,
               modal=Cell(SUPPORTED, (T + "test_modal.py::test_response_gradients",
                                      T + "test_modal.py::test_eigenpairs_match_dense")))
       for r in ("frequency", "eigenvalue", "min_eigenvalue_ks", "min_frequency")},
    **{r: {p: (Cell(SUPPORTED, ev, "time-averaged (trapezoid); the autograd graph holds every step unless "
                                       "checkpoint_every is set") if p == own else
               Cell(UNSUPPORTED, reason=f"needs physics {own}", enforced="component")) for p in PHYS}
       for r, own, ev in (
           ("transient_thermal_compliance", "transient_heat",
            (T + "test_transient_study.py::test_hs1_value_equals_direct_run",
             T + "test_transient_study.py::test_hs2_value_equals_dense_theta_method",
             T + "test_transient_study.py::test_hs3_gradient_finite_difference")),
           ("dynamic_compliance", "dynamics_newmark",
            (T + "test_transient_study.py::test_ds1_value_equals_direct_run",
             T + "test_transient_study.py::test_ds2_value_equals_dense_newmark",
             T + "test_transient_study.py::test_ds3_gradient_finite_difference")))},
    **{r: {p: (Cell(SUPPORTED, (T + "test_steady_heat.py::test_sh8_design_gradient_against_finite_differences", ev))
               if p == "heat_conduction" else
               Cell(SUPPORTED, (T + "test_flow.py::test_nf14_design_gradients_through_flow_and_heat",))
               if p == "conjugate_heat" else
               Cell(SUPPORTED, (T + "test_thermomechanical.py::test_tm5_design_gradients",))
               if p == "thermomechanical" else
               Cell(UNSUPPORTED, reason="needs physics heat_conduction, conjugate_heat or thermomechanical",
                    enforced="component"))
           for p in PHYS}
       for r, ev in (
           ("thermal_compliance", T + "test_steady_heat.py::test_sh7_objective_and_sensitivity_of_the_99_line_heat_"
                                      "code"),
           ("mean_temperature", T + "test_steady_heat.py::test_sh6_equals_scikit_fem_with_convection_and_radiation"),
           ("peak_temperature", T + "test_steady_heat.py::test_sh13_yaml_equals_python_and_runs"))},
    **{r: {p: (Cell(SUPPORTED, (T + "test_flow.py::test_nf7_design_gradients_of_the_flow_responses",))
               if p == "flow" else
               Cell(NOT_VERIFIED, reason="builds; the same response of the same flow state, no own test")
               if p == "conjugate_heat" else
               Cell(UNSUPPORTED, reason="needs physics flow or conjugate_heat", enforced="component")) for p in PHYS}
       for r in ("flow_dissipation", "pressure_drop")},
}


@dataclass(frozen=True)
class Rule:
    """A compatibility rule outside the physics x response matrix (material, element, supports, phases ...)."""

    id: str
    when: Mapping[str, str]               # axis -> value, all must hold
    status: str
    reason: str = ""
    evidence: tuple[str, ...] = ()
    enforced: str = ""


RULES: tuple[Rule, ...] = (
    Rule("gmg_2d", {"physics": "elasticity_gmg", "dim": "2"}, UNSUPPORTED, "elasticity_gmg is 3-D only",
         enforced="component"),
    Rule("gmg_material_field", {"physics": "elasticity_gmg", "material": "orthotropic_field"}, UNSUPPORTED,
         "matrix-free kernels assume one element matrix", enforced="component"),
    Rule("gmg_per_case_supports", {"physics": "elasticity_gmg", "supports": "per_case"}, UNSUPPORTED,
         "one support set only", enforced="component"),
    Rule("gmg_oblique_supports", {"physics": "elasticity_gmg", "supports": "oblique_or_spring"}, UNSUPPORTED,
         "axis-aligned fixed DOFs only", enforced="component"),
    Rule("modal_per_case_supports", {"physics": "modal", "supports": "per_case"}, UNSUPPORTED,
         "one support set only", enforced="component"),
    Rule("nonlinear_per_case_supports", {"physics": "nonlinear_elasticity", "supports": "per_case"}, UNSUPPORTED,
         "one support set only", enforced="component"),
    Rule("buckling_oblique_supports", {"response": "buckling", "supports": "oblique_or_spring"}, UNSUPPORTED,
         "LinearBuckling assumes axis-aligned fixed DOFs (ConstrainedElasticity gave 'wrong M dimensions' at the "
         "first evaluation before this rule)", enforced="catalog"),
    Rule("buckling_per_case_supports", {"response": "buckling", "supports": "per_case"}, UNSUPPORTED,
         "LinearBuckling needs one support set", enforced="catalog"),
    Rule("plane_strain_3d", {"material": "plane_strain", "dim": "3"}, UNSUPPORTED, "plane applies to 2-D only",
         enforced="component"),
    Rule("hashin_shtrikman_orthotropic", {"interpolation": "hashin_shtrikman", "material": "orthotropic"},
         UNSUPPORTED, "isotropic bound", enforced="component"),
    Rule("phases_responses", {"material": "phases", "response": "other_than_compliance_phase_volume_mass_cost"},
         UNSUPPORTED, "only Compliance, PhaseVolume, Mass, Cost verified with several phases", enforced="component"),
    Rule("phases_oc", {"material": "phases", "optimizer": "oc"}, UNSUPPORTED,
         "OC assumes volume-like constraints on one density field; not verified with phases", enforced="component"),
    Rule("phases_links", {"material": "phases", "link": "other_than_embed_density_filter_projection_passive"},
         UNSUPPORTED, "only Embed, DensityFilter, HeavisideProjection, Passive verified", enforced="component"),
    Rule("phases_elasticity", {"material": "phases", "physics": "elasticity"}, SUPPORTED,
         evidence=(T + "test_multi_material.py::test_v4_gradients_finite_difference",
                   T + "test_multi_material.py::test_v3_two_material_bar_closed_form")),
    Rule("phases_gmg", {"material": "phases", "physics": "elasticity_gmg"}, NOT_VERIFIED),
    Rule("phases_modal", {"material": "phases", "physics": "modal"}, NOT_VERIFIED,
         "builds; the mass interpolation of several phases is not tested"),
    Rule("phases_nonlinear", {"material": "phases", "physics": "nonlinear_elasticity"}, NOT_VERIFIED,
         "builds with compliance; end_compliance is refused with phases"),
    Rule("orthotropic_elasticity", {"material": "orthotropic_field", "physics": "elasticity"}, SUPPORTED,
         evidence=(T + "test_fem_mms_extended.py::test_m2_orientation_field_converges_at_second_order",
                   T + "test_independent_matrices.py::test_k1_k2_reduced_stiffness")),
    Rule("orthotropic_buckling", {"material": "orthotropic_field", "response": "buckling"}, SUPPORTED,
         evidence=(T + "test_element_orientation.py::test_p3c_buckling_gradient_q4im",
                   T + "test_buckling_physics.py::test_orthotropic_column_buckles_with_its_axial_modulus")),
    Rule("orthotropic_modal", {"material": "orthotropic", "physics": "modal"}, NOT_VERIFIED,
         "builds; modal tests use isotropic material"),
    Rule("orthotropic_gmg_uniform", {"material": "orthotropic", "physics": "elasticity_gmg"}, NOT_VERIFIED,
         "one rotated D is accepted; not tested"),
    Rule("orthotropic_nonlinear", {"material": "orthotropic_field", "physics": "nonlinear_elasticity"}, SUPPORTED,
         "material svk only (neo-Hooke with a general D is refused)",
         (T + "test_nonlinear_orientation.py::test_n3_consistent_tangent_with_a_field",
          T + "test_nonlinear_orientation.py::test_n4_end_compliance_gradient_with_a_field")),
    Rule("nonlinear_incompatible_modes", {"physics": "nonlinear_elasticity", "element": "Q4IM|H8IM"}, UNSUPPORTED,
         "incompatible-mode elements not implemented for the non-linear physics", enforced="component"),
    Rule("plane_strain_elasticity", {"material": "plane_strain", "physics": "elasticity"}, EXPERIMENTAL,
         "D checked against D_plane_strain; no solution benchmark in plane strain",
         (T + "test_material_config.py::test_plane_strain",)),
    Rule("plane_strain_modal", {"material": "plane_strain", "physics": "modal"}, NOT_VERIFIED),
    Rule("finalize_2d", {"post": "finalize", "dim": "2"}, UNSUPPORTED, "finalize needs a 3-D domain",
         enforced="component"),
    Rule("cuda_gmg", {"physics": "elasticity_gmg", "device": "cuda"}, NOT_VERIFIED,
         "no GPU in CI or in this record"),
    Rule("mesh_grid_equivalence", {"element": "mesh:Q4|mesh:H8", "mesh": "from_domain"}, SUPPORTED,
         "the general mesh of a Domain reproduces the grid path (K <= 1e-14, u <= 1e-12)",
         (T + "test_mesh_assembly.py::test_g1_from_domain_q4_equals_grid_path",
          T + "test_mesh_assembly.py::test_g1_from_domain_h8_equals_grid_path")),
    Rule("mesh_material_field", {"element": "mesh:*", "material": "per_cell_D"}, SUPPORTED,
         evidence=(T + "test_mesh_assembly.py::test_g9_two_material_bar",
                   T + "test_mesh_assembly.py::test_g8_pattern_reuse")),
    Rule("mesh_nearly_incompressible_displacement_only", {"element": "mesh:Q4|mesh:T3|mesh:H8|mesh:T4",
                                                           "material": "nu_near_0.5"}, EXPERIMENTAL,
         "runs, but locks (L2 error 0.94-0.996 at nu = 0.4999): use the Taylor-Hood elements",
         (T + "test_mesh_locking.py::test_l1b_displacement_elements_lock",)),
    Rule("mesh_nearly_incompressible_mean_volume", {"element": "mesh:Q4|mesh:Q9|mesh:H8|mesh:T7|mesh:T11",
                                                    "material": "nu_near_0.5", "physics": "ElasticModel|PartHistory"},
         SUPPORTED, "nu from 0.45 on: the change of volume of a cell is constant (Q4, H8) or linear (Q9, T7, T11); "
         "small and large strains, linear parts and histories",
         (T + "test_rubber.py::test_ru5_a_bonded_pad", T + "test_rubber.py::test_ru7_cook_in_ngsolve")),
    Rule("mesh_incompressible_mixed", {"element": "mesh:TH-*", "material": "nu_0.5"}, SUPPORTED,
         "lambda = inf exact; the zero-mean pressure gauge is added when the constant pressure is in the null space",
         (T + "test_mesh_locking.py::test_l1e_taylor_hood_converges_near_and_at_incompressibility",)),
    # responses on general meshes and of load histories (docs/foundations/prereg/SC1 … SC4, SC6, SC7)
    Rule("mesh_stress", {"element": "mesh:*", "physics": "MeshElasticity", "response": "MeshFailureIndex"}, SUPPORTED,
         "any criterion, aggregated or local; at corners and loaded points the stress of the continuum is unbounded",
         (T + "test_mesh_responses.py::test_gm1_failure_index_on_a_grid",
          T + "test_mesh_responses.py::test_gm4_differences_on_distorted_meshes",
          T + "test_mesh_responses.py::test_gm5_the_index_of_a_linear_stress",
          T + "test_mesh_responses.py::test_gm10_stress_constrained_volume")),
    Rule("mesh_buckling", {"element": "mesh:*", "physics": "MeshElasticity|MeshModal", "response": "buckling"},
         SUPPORTED, "linear bifurcation, with or without a held load case; not the load at which a part collapses",
         (T + "test_mesh_responses.py::test_gm2_buckling_on_a_grid",
          T + "test_mesh_responses.py::test_gm4_differences_on_distorted_meshes",
          T + "test_mesh_responses.py::test_gm5_column_and_cantilever",
          T + "test_mesh_responses.py::test_gm10_buckling_and_frequency_constraints")),
    Rule("mesh_frequencies", {"element": "mesh:*", "physics": "MeshModal", "response": "MinEigenvalueKS|"
                                                                                       "FrequencyMargin"}, SUPPORTED,
         "consistent mass; the same physics solves the statics as well",
         (T + "test_mesh_responses.py::test_gm3_frequencies_on_a_grid",
          T + "test_mesh_responses.py::test_gm4_differences_on_distorted_meshes",
          T + "test_mesh_responses.py::test_gm5_column_and_cantilever",
          T + "test_mesh_responses.py::test_gm10_the_lowest_frequency_can_be_raised")),
    Rule("mesh_history", {"element": "mesh:*", "physics": "MeshHistory", "response": "HistoryResponse",
                          "material": "small-strain law with a derivative of its update"}, SUPPORTED,
         "all responses of a path in one reverse pass; plane strain in 2-D; no contact in the path",
         (T + "test_history_adjoint.py::test_ha1_the_grid_adjoint_of_j2_plasticity",
          T + "test_history_adjoint.py::test_ha2_the_viscoelastic_adjoint",
          T + "test_history_adjoint.py::test_ha3_the_creep_adjoint_and_regions",
          T + "test_history_adjoint.py::test_ha4b_the_order_tends_to_two",
          T + "test_mesh_responses.py::test_gm11_a_history_in_a_study")),
    Rule("mesh_history_gcmma", {"physics": "MeshHistory", "optimizer": "gcmma"}, SUPPORTED,
         "a candidate whose path has no solution is refused and counted; MMA asks for none and ends with the error",
         (T + "test_mesh_responses.py::test_ob7_a_study_goes_on_when_a_candidate_cannot_be_solved",)),
    Rule("mesh_history_differences", {"physics": "MeshHistory", "material": "GTN, differences=True"}, EXPERIMENTAL,
         "the law is differentiated by differences; the gradient is good to about five digits",
         (T + "test_history_adjoint.py::test_ha9_differences_on_request",)),
    Rule("mesh_history_no_derivative", {"physics": "MeshHistory", "material": "law without a derivative of its "
                                                                              "update"}, UNSUPPORTED,
         "refused before anything is solved; differences=True is the decision of the user", enforced="component"),
    Rule("mesh_history_finite_strain", {"physics": "MeshHistory", "material": "finite-strain law"}, UNSUPPORTED,
         "HistoryProblem solves such a path, but its gradient is not written", enforced="component"),
    Rule("mesh_history_plane_stress", {"physics": "MeshHistory", "material": "plane_stress"}, UNSUPPORTED,
         "needs a condensation in every point that is not implemented", enforced="component"),
    Rule("mesh_history_jump", {"physics": "MeshHistory", "response": "path that jumps inside a step"}, UNSUPPORTED,
         "DerivativeRefused: the derivative of the computed numbers is not the change of the response",
         (T + "test_events.py::test_ev5_no_derivative_through_a_jump",), enforced="first_evaluation"),
    Rule("mesh_grid_stress", {"element": "mesh:*", "response": "grid stress fields (VonMises, FailureIndex)"},
         UNSUPPORTED, "they need a grid Domain; MeshFailureIndex is the field for meshes", enforced="component"),
    Rule("shell_responses", {"physics": "ShellPhysics", "response": "stress|buckling|frequencies"}, UNSUPPORTED,
         "a shell has compliance and volume only", enforced="component"),
    Rule("mesh_yaml", {"domain": "mesh in YAML", "response": "compliance|volume|stress|fatigue|buckling|"
                                                             "min_frequency|maximize min_eigenvalue_ks"}, SUPPORTED,
         "stress and fatigue at the centres of the cells, on the returned part at its nodes; stress against sigma_lim "
         "(von Mises, Tresca); optimizer mma or gcmma",
         (T + "test_mesh_yaml_responses.py::test_my1_the_configuration_is_the_python_study",
          T + "test_mesh_yaml_responses.py::test_my2_the_example_from_the_command_line")),
    Rule("mesh_yaml_responses", {"domain": "mesh in YAML", "response": "any other"}, UNSUPPORTED,
         "load histories and the other responses are Python API or grid", enforced="component"),
    Rule("shell_yaml_responses", {"domain": "shell in YAML", "response": "other_than_compliance_volume"}, UNSUPPORTED,
         "compliance as objective, volume as constraint, mma", enforced="component"),
    # laminated shells (docs/foundations/prereg/SD1_laminated_shell.md to SD11_imperfect_panel.md)
    Rule("laminate_study", {"physics": "LaminatePhysics", "response": "LaminateMass|PlyIndex|InterlaminarIndex|"
                                                                      "DelaminationIndex|SandwichIndex|FrequencyRatio|"
                                                                      "BucklingRatio|DisplacementRatio"}, SUPPORTED,
         "thicknesses and angles by zone; small strains, linear bifurcation, first ply; gravity on the present design",
         (T + "test_laminate_study.py::test_st2_derivatives_of_all_responses",
          T + "test_laminate_study.py::test_st6b_one_constraint_for_every_ply_and_mode",
          T + "test_sandwich.py::test_sw9_the_lightest_sandwich_plate",
          T + "test_sublaminate.py::test_dg7_index_and_derivatives",
          T + "test_laminate_yaml.py::test_yl4_weight_of_the_present_design")),
    Rule("laminate_yaml", {"domain": "laminate in YAML", "response": "mass|frequency|buckling|strength|interlaminar|"
                                                                     "sandwich|delamination|displacement"}, SUPPORTED,
         "the study of laminate_study from a file; optimizer mma or gcmma",
         (T + "test_laminate_yaml.py::test_yl1_the_configuration_is_the_python_study",
          T + "test_laminate_yaml.py::test_yl3_the_example_from_the_command_line")),
    Rule("laminate_whole_plies", {"domain": "laminate in YAML", "post": "plies"}, SUPPORTED,
         "lightest lay-up of whole plies for the constraints of the study: symmetric, one ply material, one zone, "
         "objective mass", (T + "test_whole_plies.py::test_wp2_against_every_sequence",
                            T + "test_whole_plies.py::test_wp5_from_the_file")),
    Rule("laminate_imperfect", {"domain": "laminate in YAML", "post": "imperfect"}, SUPPORTED,
         "limits of the study with large deflections on a surface that deviates along a buckling mode; one load case; "
         "ends at the first limit or jump", (T + "test_imperfect_panel.py::test_ip1_crooked_column",
                                             T + "test_imperfect_panel.py::test_ip5_an_arch_that_jumps",
                                             T + "test_imperfect_panel.py::test_ip6_from_the_file")),
    Rule("laminate_nonlinear", {"physics": "NonlinearShell", "response": "path with large deflections"}, SUPPORTED,
         "rotations below about ten degrees, elastic plies; an analysis without derivatives",
         (T + "test_shell_nonlinear.py::test_ns4_southwell_finds_the_bifurcation_of_a_sandwich",
          T + "test_shell_nonlinear.py::test_ns5_a_shallow_arch_snaps_through")),
    Rule("laminate_yaml_responses", {"domain": "laminate in YAML", "response": "any other"}, UNSUPPORTED,
         "progressive damage and steered fibres are Python only",
         enforced="component"),
    Rule("laminate_responses_elsewhere", {"physics": "other_than_LaminatePhysics", "response": "LaminateMass|PlyIndex|"
                                                                                               "FrequencyRatio"},
         UNSUPPORTED, "they read the plies of a LaminateModel", enforced="component"),
    # material design (docs/olcumler/malzeme_tasarimi.md)
    Rule("tensor_phases_elasticity", {"interpolation": "tensor_phases", "physics": "tensor_elasticity"}, SUPPORTED,
         "phases with their own tensors, rules simplex and recursive",
         (T + "test_material_design.py::test_k7_independent_assembly",
          T + "test_material_design.py::test_k6_series_parallel_bar")),
    Rule("angle_elasticity", {"link": "embed.angle", "physics": "tensor_elasticity"}, SUPPORTED,
         "density + fibre angle (2-D) or fibre direction (3-D, rule angle_3d), one or several phases", (
             T + "test_material_design.py::test_a5_off_axis_tension_and_gradient",
             T + "test_material_design.py::test_a8_yaml_example_runs")),
    Rule("tensor_responses", {"physics": "tensor_elasticity",
                              "response": "other_than_compliance_volume_phase_volume_mass_cost"}, UNSUPPORTED,
         "only Compliance, Volume, PhaseVolume, Mass, Cost verified with tensor_elasticity", enforced="catalog"),
    Rule("tensor_interpolation", {"physics": "tensor_elasticity", "interpolation": "other_than_tensor_phases"},
         UNSUPPORTED, "tensor_elasticity reads the material field of interpolation tensor_phases",
         enforced="catalog"),
    Rule("tensor_phases_physics", {"interpolation": "tensor_phases", "physics": "other_than_tensor_elasticity"},
         UNSUPPORTED, "the scalar-modulus physics cannot take the element tensors", enforced="component"),
    Rule("tensor_incompatible_modes", {"physics": "tensor_elasticity", "element": "Q4IM|H8IM"}, UNSUPPORTED,
         "condensed incompatible modes are not linear in D", enforced="component"),
    Rule("tensor_per_case_supports", {"physics": "tensor_elasticity", "supports": "per_case"}, UNSUPPORTED,
         "one support set only", enforced="component"),
    Rule("tensor_oblique_supports", {"physics": "tensor_elasticity", "supports": "oblique_or_spring"}, UNSUPPORTED,
         "axis-aligned fixed DOFs only", enforced="component"),
    Rule("tensor_post", {"physics": "tensor_elasticity", "post": "other_than_phase_report"}, UNSUPPORTED,
         "the other post steps assume a scalar modulus or an isotropic material", enforced="catalog"),
    Rule("angle_3d", {"link": "embed.angle", "dim": "3"}, SUPPORTED,
         "fibre direction (azimuth, elevation) of phases transversely isotropic about axis 1, through a ⊗ a "
         "(docs/olcumler/aci3d_onkayit.md)",
         (T + "test_angle3d.py::test_fa6_homogeneous_off_axis_bar",
          T + "test_angle3d.py::test_fa5_gradient_against_central_differences",
          T + "test_angle3d.py::test_fa9_yaml_example_runs")),
    Rule("angle_3d_symmetry", {"link": "embed.angle", "dim": "3", "material": "phase not transversely isotropic "
                                                                              "about axis 1"}, UNSUPPORTED,
         "the frame about the fibre is not designed; an orthotropic phase would depend on it", enforced="component"),
    Rule("angle_phases", {"link": "embed.angle", "interpolation": "tensor_phases with several phases"}, SUPPORTED,
         "one angle field turns every phase with rotate true (docs/olcumler/faz_aci_onkayit.md)",
         (T + "test_phase_angle.py::test_ma1_two_phase_angle_study_reduces_to_one_phase",
          T + "test_phase_angle.py::test_ma2_gradients_finite_difference",
          T + "test_phase_angle.py::test_ma4_yaml_example_runs")),
    Rule("angle_phases_no_density", {"link": "embed.angle density false", "interpolation":
                                     "tensor_phases with several phases"}, UNSUPPORTED,
         "which phase fills the part is undefined", enforced="component"),
    Rule("angle_interpolation", {"link": "embed.angle", "interpolation": "other_than_tensor_phases"}, UNSUPPORTED,
         "the angle turns the phase tensors of tensor_phases", enforced="component"),
    Rule("angle_isotropic", {"link": "embed.angle", "material": "isotropic phase"}, UNSUPPORTED,
         "the material does not depend on the angle (zero gradient)", enforced="component"),
    Rule("angle_oc", {"link": "embed.angle", "optimizer": "oc"}, UNSUPPORTED,
         "OC assumes a constraint gradient positive in every variable; the angle has none", enforced="catalog"),
)


def status(physics: str, response: str) -> Cell:
    """Status of ``response`` with ``physics`` (registry names). Composite responses: not decidable alone."""
    if response in PHYSICS_INDEPENDENT:          # tested with elasticity only; elsewhere read from the code, not tested
        if physics == "elasticity":
            return Cell(SUPPORTED, PHYSICS_INDEPENDENT[response], "tested with physics elasticity")
        return Cell(NOT_VERIFIED, reason="does not read the study's physics (read from the code); combination not "
                                         "tested")
    if response in COMPOSITE_RESPONSES:
        return Cell(NOT_VERIFIED, reason="composite: the weakest status of its parts")
    row = RESPONSE_MATRIX.get(response)
    if row is None:
        return Cell(NOT_VERIFIED, reason="not in the catalog")
    return row.get(physics, _NV)


# ---------------------------------------------------------------------------------------------- build-time check
def _response_types(spec: Any) -> list[str]:
    """Every component type in a resolved response spec (nested responses of maximize / weighted_sum included)."""
    out: list[str] = []
    if isinstance(spec, dict):
        if "type" in spec:
            out.append(str(spec["type"]))
        for v in spec.values():
            if isinstance(v, dict | list):
                out += _response_types(v)
    elif isinstance(spec, list):
        for v in spec:
            out += _response_types(v)
    return out


def check_build(resolved: Mapping[str, Any], physics: Any, responses: Sequence[Any]) -> None:
    """Refuse the ``UNSUPPORTED`` combinations this catalog enforces (``enforced == "catalog"``).

    ``resolved``: the resolved config; ``physics``: the built physics object; ``responses``: the built objective and
    constraint responses. Raises :class:`ConfigError` naming the rule.
    """
    from toporlogy.boundary.constrained import ConstrainedElasticity, PerCaseSupports

    ptype = resolved["physics"]["type"]
    kinds = _response_types(resolved.get("objective")) + _response_types(
        [c.get("response") for c in resolved.get("constraints") or []])
    # the matrix cells this catalog enforces; nested specs (maximize, weighted_sum, robust wrappers) included
    for kind in dict.fromkeys(kinds):
        cell = RESPONSE_MATRIX.get(kind, {}).get(ptype)
        if cell is not None and cell.status == UNSUPPORTED and cell.enforced == "catalog":
            raise ConfigError(f"unsupported combination (catalog): response {kind} with physics {ptype}: "
                              f"{cell.reason}", "physics")
    if ptype == "modal":          # responses outside the matrix (user components) that need the static state
        state = [getattr(r, "name", type(r).__name__) for r in responses if "u" in getattr(r, "needs", ())]
        if state:
            raise ConfigError(f"unsupported combination (catalog): response(s) {state} with physics modal: needs the "
                              "static state u; physics modal solves an eigenproblem only", "physics")
    if ptype in TRANSIENT_PHYSICS:  # responses outside the matrix (user components) that need the static state
        state = [getattr(r, "name", type(r).__name__) for r in responses if "u" in getattr(r, "needs", ())]
        if state:
            raise ConfigError(f"unsupported combination (catalog): response(s) {state} with physics {ptype}: needs "
                              "the static state u; the transient physics integrates a time history", "physics")
    _check_material_design(resolved, physics, responses)
    if "buckling" in kinds and isinstance(physics, ConstrainedElasticity | PerCaseSupports):
        what = "oblique supports or springs" if isinstance(physics, ConstrainedElasticity) else "per-case supports"
        raise ConfigError(f"unsupported combination (catalog): response buckling with {what}: linear buckling "
                          "needs axis-aligned fixed DOFs and one support set", "supports")


_TENSOR_RESPONSES = ("Compliance", "Volume", "PhaseVolume", "Mass", "Cost")


def _check_material_design(resolved: Mapping[str, Any], physics: Any, responses: Sequence[Any]) -> None:
    """Rules tensor_interpolation, tensor_responses, tensor_post and angle_oc."""
    from toporlogy.fem.tensor_elastic import TensorElasticity
    angle = any(isinstance(lk, Mapping) and lk.get("type") == "embed" and lk.get("angle") is not None
                for lk in resolved.get("chain") or [])
    if angle and (resolved.get("optimizer") or {}).get("type") == "oc":
        raise ConfigError("unsupported combination (catalog): an angle block with optimizer oc: OC assumes a "
                          "constraint gradient positive in every variable; use mma or gcmma", "optimizer")
    if not isinstance(physics, TensorElasticity):
        return
    itype = resolved["interpolation"]["type"]
    if itype != "tensor_phases":
        raise ConfigError(f"unsupported combination (catalog): physics tensor_elasticity with interpolation {itype}: "
                          "it reads the material field of interpolation tensor_phases", "interpolation")
    bad = [getattr(r, "name", type(r).__name__) for r in responses if type(r).__name__ not in _TENSOR_RESPONSES]
    if bad:
        raise ConfigError(f"unsupported combination (catalog): response(s) {bad} with physics tensor_elasticity: "
                          f"only {', '.join(_TENSOR_RESPONSES)} are verified", "physics")
    posts = [p["type"] for p in resolved.get("post") or [] if p["type"] != "phase_report"]
    if posts:
        raise ConfigError(f"unsupported combination (catalog): post step(s) {posts} with physics tensor_elasticity: "
                          "only phase_report is available", "post")


# ---------------------------------------------------------------------------------------------- output
def as_dict() -> dict[str, Any]:
    """The whole catalog as JSON-able data (the content of ``docs/vv_katalog.json``)."""
    from toporlogy.configuration.registry import REGISTRY
    import toporlogy.configuration.build  # noqa: F401  (registers the built-in components)

    def plain(x: Any) -> Any:
        return json.loads(json.dumps(asdict(x), default=list))

    responses = REGISTRY.names("response")
    return {
        "schema_version": SCHEMA_VERSION, "statuses": list(STATUSES), "benchmark_kinds": list(BENCHMARK_KINDS),
        "elements": [plain(e) for e in ELEMENTS], "physics": [plain(p) for p in PHYSICS],
        "solvers": [plain(s) for s in SOLVERS], "benchmarks": [plain(b) for b in BENCHMARKS],
        "materials": [plain(m) for m in MATERIALS],
        "compatibility": {"physics": list(PHYS),
                          "physics_x_response": {r: {p: plain(status(p, r)) for p in PHYS} for r in responses},
                          "rules": [plain(r) for r in RULES]},
    }


def _short(test_id: str) -> str:
    return test_id.removeprefix(T)


def render_markdown(data: Mapping[str, Any]) -> str:
    """Human-readable catalog generated from :func:`as_dict` (``docs/vv_katalog.md``)."""
    L: list[str] = [
        "# Bilimsel kataloglar ve uyumluluk matrisi (üretilmiş dosya, elle düzenleme)", "",
        f"Şema sürümü {data['schema_version']}. Kaynak: `src/toporlogy/configuration/catalog.py` (ve "
        "`_catalog_benchmarks.py`); yeniden üretim: `python -m toporlogy.configuration.catalog --write docs`. "
        "Bileşen adları registry'den, kaynak anahtarları `toporlogy.references`'tan gelir; "
        "`tests/toporlogy/test_catalog.py` ikisini ve bu dosyanın güncelliğini denetler.", "",
        "Durumlar: **SUPPORTED** hızlı pakette bir referansa ya da sonlu farka karşı geçen test var; "
        "**EXPERIMENTAL** koşuyor, denetim kısmi; **UNSUPPORTED** reddediliyor (`enforced`: bileşen, katalog ya da "
        "ilk değerlendirme); **NOT VERIFIED** kurulum kabul ediyor, bilinen test yok. Registry'de olmak "
        "desteklenmek değildir.", "", "## 1. Elemanlar", "",
        "| Eleman | Boyut | Düğüm × SD | İnterpolasyon | Quadrature | Fizik | Kilitlenme | Bozulma | Kanıt |",
        "|:---|---:|:---|:---|:---|:---|:---|:---|:---|"]
    for e in data["elements"]:
        L.append(f"| {e['id']} | {e['dim']} | {e['nodes']} × {e['dofs_per_node']} | {e['interpolation']} | "
                 f"{e['quadrature']} | {', '.join(e['physics'])} | {e['locking']} | {e['distortion']} | "
                 f"{'<br>'.join(_short(t) for t in e['evidence'])} |")
    L += ["", "## 2. Fizik ve çözücüler", "",
          "| Fizik | Rezidü | Matris | Çözüm | Cihaz | Boyut | Eleman | Mesnet | Yakınsama | Tasarım girişi |",
          "|:---|:---|:---|:---|:---|:---|:---|:---|:---|:---|"]
    for p in data["physics"]:
        L.append(f"| {p['id']} | {p['residual']} | {p['matrix']} | {p['solve']} | {', '.join(p['devices'])} | "
                 f"{', '.join(map(str, p['dims']))} | {', '.join(p['elements'])} | {p['supports']} | "
                 f"{p['convergence']} | {p['scalar_modulus']} |")
    L += ["", "| Çözücü | Registry'de | Yöntem | Arka uçlar | Durum | Not |", "|:---|:---|:---|:---|:---|:---|"]
    for s in data["solvers"]:
        L.append(f"| {s['id']} | {'evet' if s['registry'] else 'hayır'} | {s['method']} | "
                 f"{', '.join(s['backends'])} | {s['status']} | {s['note']} |")
    L += ["", "## 3. Benchmark kataloğu", "",
          "| Kimlik | Tür | Test | Nicelik | Referans | Tolerans | Süre | Düzey |",
          "|:---|:---|:---|:---|:---|:---|:---|:---|"]
    for b in data["benchmarks"]:
        L.append(f"| {b['id']} | {b['kind']} | {_short(b['test'])} | {b['quantity']} | {b['reference']} | "
                 f"{b['tolerance']} | {b['runtime']} | {b['validation']} |")
    L += ["", "`validation` düzeyindeki satırlar yayımlanmış deneylerle karşılaştırmadır; bir satır yalnız kendi "
              "niceliği ve malzemesi için konuşur, kütüphaneyi valide etmez. Öbür satırlar code/solution verification. "
              "Aynı yazarın ikinci uygulaması (`independent_same_author`) dış ekip doğrulaması sayılmaz.",
          "", "## 4. Malzeme veri kataloğu", "",
          "Kaynağı, sayfası ve lisansı bu çalışmada okunmamış gerçek malzeme değeri girilmez. Gerçek kayıtlar "
          "`toporlogy.core.material_data` içindeki malzemelerin oda sıcaklığı elastik sabitleridir (dayanım ve "
          "sıcaklık yasaları: `python -m toporlogy materials`); öbürleri sentetiktir. YAML: `material: {catalog: "
          "<kimlik>}` (SI kayıt `units` bölümü ister ve ona çevrilir; `docs/olcumler/malzeme_katalog_onkayit.md`, "
          "`docs/foundations/prereg/TMD_T2_material_data.md`).", "",
          "| Kimlik | Tür | Aile | Değerler | Birim | Kaynak | Lisans | Not |",
          "|:---|:---|:---|:---|:---|:---|:---|:---|"]
    for m in data["materials"]:
        vals = ", ".join(f"{k} = {v:g}" for k, v in m["values"].items())
        L.append(f"| {m['id']} | {m['kind']} | {m['family']} | {vals} | {m['units']} | {m['source']}"
                 f"{' (' + m['page_or_table'] + ')' if m['page_or_table'] else ''} | {m['licence'] or '—'} | "
                 f"{m['note']} |")
    comp = data["compatibility"]
    phys = comp["physics"]
    L += ["", "## 5. Uyumluluk: fizik × yanıt", "", "| Yanıt | " + " | ".join(phys) + " |",
          "|:---|" + ":---|" * len(phys)]
    for r, row in comp["physics_x_response"].items():
        cells = []
        for p in phys:
            c = row[p]
            tag = c["status"] + (f" ({c['enforced']})" if c["enforced"] else "")
            cells.append(tag)
        L.append(f"| {r} | " + " | ".join(cells) + " |")
    L += ["", "Gerekçe ve kanıt (yalnız boş olmayanlar):", ""]
    for r, row in comp["physics_x_response"].items():
        for p in phys:
            c = row[p]
            if c["reason"] or c["evidence"]:
                ev = "; ".join(_short(t) for t in c["evidence"])
                L.append(f"- `{r}` × `{p}`: {c['status']}" + (f" — {c['reason']}" if c["reason"] else "") +
                         (f" [{ev}]" if ev else ""))
    L += ["", "## 6. Diğer kurallar (malzeme, eleman, mesnet, faz, cihaz)", "",
          "| Kural | Koşul | Durum | Uygulama | Gerekçe | Kanıt |", "|:---|:---|:---|:---|:---|:---|"]
    for ru in comp["rules"]:
        cond = ", ".join(f"{k} = {v}" for k, v in ru["when"].items()).replace("|", "\\|")      # not a new column
        L.append(f"| {ru['id']} | {cond} | {ru['status']} | {ru['enforced'] or '—'} | {ru['reason'] or '—'} | "
                 f"{'<br>'.join(_short(t) for t in ru['evidence']) or '—'} |")
    return "\n".join(L) + "\n"


def write(folder: str | Path) -> list[Path]:
    """Write ``vv_katalog.json`` and ``vv_katalog.md`` into ``folder``."""
    folder = Path(folder)
    data = as_dict()
    j, m = folder / "vv_katalog.json", folder / "vv_katalog.md"
    j.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    m.write_text(render_markdown(data), encoding="utf-8", newline="\n")
    return [j, m]


def _iter_evidence(data: Mapping[str, Any]) -> Iterable[str]:
    for e in data["elements"]:
        yield from e["evidence"]
    for p in data["physics"]:
        yield from p["evidence"]
    for b in data["benchmarks"]:
        yield b["test"]
    for row in data["compatibility"]["physics_x_response"].values():
        for c in row.values():
            yield from c["evidence"]
    for r in data["compatibility"]["rules"]:
        yield from r["evidence"]


def _main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Write the generated catalog (vv_katalog.json, vv_katalog.md).")
    ap.add_argument("--write", metavar="FOLDER", required=True)
    a = ap.parse_args(argv)
    for p in write(a.write):
        print(f"wrote {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())

