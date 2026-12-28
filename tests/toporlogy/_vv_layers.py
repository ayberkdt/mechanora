"""Risk coverage matrix (08 §1): test layers x library areas, generated from the test sources.

Each test file is classified by hand into the layers of 08 §1 (``FILE_LAYERS``); the library areas it exercises are
read from its imports (``toporlogy.<area>``). A cell counts the test files (and test functions) of that layer that
import that area. It is a map of where tests exist, not a measure of success: a parametrised test counts once, an
empty cell is an untested pair, and a full cell says nothing about the strength of its checks
(``tests/toporlogy/test_catalog_ledger.py::test_every_test_file_is_classified`` keeps the map complete).

    python tests/toporlogy/_vv_layers.py --write          # docs/vv_risk_kapsam.md
"""
from __future__ import annotations

import ast
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = REPO / "docs" / "vv_risk_kapsam.md"

LAYERS = {
    "U": "unit / property",
    "MP": "material point",
    "EL": "element patch / quadrature",
    "AS": "assembly / BC / reactions",
    "AN": "analytical / MMS",
    "IS": "independent solver / implementation",
    "OG": "optimization / KKT / gradient",
    "E2E": "end-to-end geometry",
    "IC": "integration / compatibility",
    "PF": "performance",
}
AREAS = ("core", "geometry", "boundary", "design", "fem", "solvers", "optimization", "optimizers", "configuration",
         "execution", "post", "references")

FILE_LAYERS: dict[str, tuple[str, ...]] = {
    "test_frame.py": ("EL", "AS", "AN", "IS"),
    "test_axisymmetric.py": ("EL", "AS", "AN", "IS", "E2E"),
    "test_sections.py": ("AS", "AN", "IS", "E2E"),
    "test_crosscheck.py": ("IS", "AS", "E2E", "IC"),
    "test_part_history.py": ("AS", "AN", "IS", "E2E", "IC"),
    "test_motion.py": ("U", "AS", "AN", "IS", "E2E", "IC"),
    "test_held_edges.py": ("U", "AN", "E2E", "IC"),
    "test_ply_damage_compression.py": ("AS", "AN", "IS"),
    "test_laminate_layers.py": ("AS", "AN", "IS", "IC"),
    "test_sound.py": ("AS", "AN", "IS"),
    "test_aeroelastic_section.py": ("U", "AS", "AN", "IS"),
    "test_lifting_surface.py": ("AS", "AN", "IS", "IC"),
    "test_wet_structures.py": ("AS", "AN", "IS", "IC"),
    "test_sandwich_beam.py": ("U", "AN", "IS", "E2E"),
    "test_ply_fatigue.py": ("U", "AN", "IS"),
    "test_far_sliding.py": ("AS", "AN", "E2E", "IC"),
    "test_limit_loads.py": ("AS", "AN", "IS"),
    "test_stability.py": ("AS", "AN", "IS", "E2E", "IC"),
    "test_failure_limits.py": ("U", "AN", "IS", "E2E", "IC"),
    "test_crooked_parts.py": ("AS", "AN", "IS", "E2E", "IC"),
    "test_beyond.py": ("AS", "AN", "IS", "E2E", "IC"),
    "test_path_direction.py": ("U", "AN", "E2E"),
    "test_part_life.py": ("U", "AN", "IS", "E2E", "IC"),
    "test_cad_meshes.py": ("U", "AS", "AN", "E2E", "IC"),
    "test_cad_geometry.py": ("U", "AN", "IC"), "test_cad_files.py": ("U", "AN", "IS", "IC"),
    "test_cad_freecad.py": ("U", "AN", "IS", "E2E", "IC"), "test_cad_identity.py": ("U", "AN", "IS", "IC"),
    "test_geometry_program.py": ("IC",),
    "test_rubber.py": ("MP", "EL", "AN", "IS", "E2E", "IC"),
    "test_notches.py": ("U", "AN", "E2E", "IC"),
    "test_material_records.py": ("U", "AN", "E2E", "IC"),
    "test_heat_in_time.py": ("U", "AS", "AN", "IS", "E2E", "IC"),
    "test_thermal_stress.py": ("AS", "AN", "IS", "E2E", "IC"),
    "test_result_files.py": ("U", "E2E", "IC"),
    "test_datasets.py": ("U", "IC"),
    "test_material_point.py": ("MP", "AN", "IS", "AS"),
    "test_linear_system.py": ("U", "AN", "IS", "AS"),
    "test_element_checks.py": ("EL", "AS", "AN", "IS"),
    "test_benchmark_manifests.py": ("U", "AN", "IC", "MP", "E2E"),
    "test_element_products.py": ("EL", "IS", "PF"),
    "test_mesh_factorization.py": ("U", "AS", "IS", "PF"),
    "test_history_newton.py": ("AS", "IS", "AN"),
    "test_release_start.py": ("AS", "IS"),
    "test_local_iterations.py": ("MP", "AN", "AS"),
    "test_bench.py": ("U", "PF"),
    "test_factor_memory.py": ("U", "PF"),
    "test_pardiso.py": ("U", "AS", "PF"),
    "test_finite_kernel.py": ("MP", "U", "PF"),
    "test_conformance.py": ("MP", "AN"),
    "test_update_derivative.py": ("MP", "IS", "OG"),
    "test_history_adjoint.py": ("AS", "IS", "OG"),
    "test_mesh_responses.py": ("AN", "AS", "IS", "OG", "E2E"),
    "test_events.py": ("U", "AN", "OG"),
    "test_mesh_yaml_responses.py": ("IC", "OG", "E2E"),
    "test_objective_weight.py": ("U", "AN", "OG"),
    "test_overload_bracket.py": ("OG", "E2E"),
    "test_validity.py": ("AN", "MP", "U"),
    "test_material_card2.py": ("U", "IC", "IS"),
    "test_neml_crosscheck.py": ("IS", "MP"),
    "test_measured_data.py": ("U", "IC", "AN"),
    "test_open_hole.py": ("AN", "IS", "E2E"),
    "test_in625_orientation.py": ("AN",),
    "test_claims.py": ("U", "IC"),
    "test_backlog.py": ("IC",),
    "test_limits_have_reasons.py": ("U", "IC"),
    "test_foundation_plan.py": ("IC",),
    "test_structure.py": ("U", "AS", "IC", "IS"),
    "test_speedups.py": ("IS", "OG", "PF"),
    "test_aggregates.py": ("U", "OG"), "test_api_surface.py": ("IC",), "test_architecture.py": ("IC",),
    "test_baseline.py": ("IC",), "test_baseline_policy.py": ("IC",), "test_bc.py": ("AS",),
    "test_benchmark.py": ("OG",), "test_buckling.py": ("EL", "AN", "OG"), "test_buckling_physics.py": ("AN", "OG"),
    "test_catalog.py": ("IC",), "test_catalog_ledger.py": ("IC",), "test_cli.py": ("IC",),
    "test_closed_forms.py": ("U", "AN"), "test_compatibility.py": ("IC",), "test_compose.py": ("U", "OG"),
    "test_config.py": ("IC",), "test_connectivity.py": ("U", "OG", "E2E"), "test_core.py": ("U", "EL", "AS"),
    "test_deriving_methods.py": ("OG", "IC"), "test_element_orientation.py": ("MP", "EL", "OG", "E2E"),
    "test_fault_injection.py": ("IC",), "test_fem_mms.py": ("AN",), "test_fem_mms_extended.py": ("AN",),
    "test_frame_invariance.py": ("U", "MP"), "test_fs2019_column.py": ("AN", "IS"), "test_gcmma.py": ("OG",),
    "test_geometry.py": ("U", "E2E"), "test_gmg.py": ("IS", "OG", "PF"), "test_gradients.py": ("OG",),
    "test_heat.py": ("EL", "AN", "OG"), "test_independent_buckling.py": ("IS",),
    "test_independent_matrices.py": ("IS", "EL"), "test_independent_stress.py": ("IS", "MP"),
    "test_independent_vv.py": ("IS", "AN"), "test_invariants.py": ("U",), "test_kinematic_contract.py": ("AS",),
    "test_kkt_estimate.py": ("OG",), "test_lengthscale.py": ("U", "OG"), "test_manufacturing.py": ("U", "OG"),
    "test_material.py": ("MP", "EL"), "test_material_config.py": ("MP", "IC"), "test_mechanisms.py": ("AS",),
    "test_merged_physics.py": ("IC",), "test_method_components.py": ("IC",), "test_mma.py": ("OG",),
    "test_modal.py": ("EL", "AN", "OG"), "test_multi_material.py": ("MP", "AN", "OG"),
    "test_material_design.py": ("U", "MP", "AS", "AN", "IS", "OG", "IC"),
    "test_phase_angle.py": ("OG", "IC"),
    "test_nonlinear.py": ("MP", "AN", "OG"), "test_nonlinear_orientation.py": ("MP", "OG"),
    "test_constitutive.py": ("U", "MP", "AN"), "test_nonlinear_solvers.py": ("MP", "AN", "IS", "OG", "AS"),
    "test_onebody.py": ("OG", "E2E"), "test_ordering.py": ("AS", "PF"), "test_pde_filter.py": ("U", "OG"),
    "test_post_cantilever.py": ("E2E",), "test_post_checks.py": ("E2E",), "test_post_pipeline.py": ("E2E",),
    "test_post_sdf.py": ("U", "E2E"), "test_post_verify.py": ("EL", "E2E"), "test_published_values.py": ("IS", "AN"),
    "test_registry_features.py": ("IC",), "test_regression.py": ("IS", "OG"), "test_research_examples.py": ("IC",),
    "test_residual.py": ("AS",), "test_result_contract.py": ("IC", "OG"), "test_robust.py": ("OG",),
    "test_sdf_contract.py": ("E2E",), "test_simpl.py": ("OG",), "test_skfem_crosscheck.py": ("IS", "EL"),
    "test_mesh_elements.py": ("U", "EL"), "test_mesh_assembly.py": ("EL", "AS"),
    "test_mesh_verification.py": ("IS", "AN"), "test_mesh_locking.py": ("AN", "IS"),
    "test_strength.py": ("MP",), "test_stress.py": ("AN", "OG"), "test_study_options.py": ("IC",),
    "test_sweep_connectivity.py": ("E2E",), "test_sweep_post.py": ("E2E",), "test_symmetric_ties.py": ("E2E",),
    "test_symmetry.py": ("U", "E2E"), "test_t10_convergence.py": ("AN", "E2E"), "test_taylor_remainder.py": ("OG",),
    "test_response_contract.py": ("AN", "OG", "E2E"), "test_optimality.py": ("AN", "OG", "E2E"),
    "test_reliability.py": ("AN", "OG", "E2E"), "test_shape_and_sizes.py": ("AN", "MP", "OG"),
    "test_black_and_white.py": ("AN", "MP", "OG", "E2E"), "test_heat_as_a_limit.py": ("AN", "OG", "E2E"), "test_sound_of_a_design.py": ("AN", "OG", "E2E"), "test_wings_as_a_design.py": ("AN", "OG", "E2E"),
    "test_limit_states_of_a_design.py": ("AN", "OG", "E2E"), "test_audit_of_a_design.py": ("AN", "OG", "E2E"),
    "test_demonstrators.py": ("E2E", "IS", "AN"),
    "test_timoshenko_cantilever.py": ("AN",), "test_anisotropy.py": ("U", "MP"), "test_linear_elastic.py": ("U", "MP"),
    "test_tensor.py": ("U",), "test_stress_recovery.py": ("EL", "AN"), "test_stress_singularity.py": ("AN",),
    "test_stress_lbracket.py": ("OG", "E2E"),
    "test_stress_zero_density.py": ("U", "OG"),
    "test_stress_regions.py": ("U", "OG", "IC"), "test_readme_limitations.py": ("IC",),
    "test_imperfection.py": ("AN", "OG"),
    "test_transient_checkpoint.py": ("OG", "PF", "IC"),
    "test_usability.py": ("U", "OG", "IC"),
    "test_follower.py": ("U", "AN", "OG", "IC"),
    "test_angle3d.py": ("U", "MP", "AN", "OG", "IC"),
    "test_step_export.py": ("U", "IS", "E2E", "IC"),
    "test_hyperelastic.py": ("U", "MP", "AN", "IS"),
    "test_cyclic_plasticity.py": ("U", "MP", "AS", "AN", "IS"),
    "test_damage.py": ("U", "MP", "AS", "AN"),
    "test_cohesive_mode_history.py": ("MP", "AS", "AN", "IS"),
    "test_cohesive.py": ("U", "MP", "AS", "AN"),
    "test_fatigue.py": ("U", "AN", "IS"),
    "test_larc04.py": ("U", "MP", "AN", "IS"),
    "test_finite_perzyna.py": ("U", "MP", "AN", "IS", "AS"),
    "test_finite_plasticity.py": ("U", "MP", "AN", "IS"),
    "test_finite_viscoelastic.py": ("U", "MP", "AN", "IS", "EL"),
    "test_phase_field.py": ("U", "MP", "EL", "AS", "AN"),
    "test_interface.py": ("U", "EL", "AS", "AN"),
    "test_dcb.py": ("EL", "AS", "AN"),
    "test_dcb_separation.py": ("EL", "AS", "AN"),
    "test_jintegral.py": ("EL", "AS", "AN"),
    "test_contact.py": ("EL", "AS", "AN"),
    "test_enf_tie.py": ("MP", "EL", "AS", "AN"),
    "test_mmb.py": ("EL", "AS", "AN"),
    "test_friction.py": ("EL", "AS", "AN"),
    "test_gtn.py": ("MP", "AN", "IS"),
    "test_finite_gtn.py": ("MP", "AN", "IS", "AS"),
    "test_gtn_nucleation_coalescence.py": ("MP", "AN", "IS"),
    "test_finite_gtn_nucleation_coalescence.py": ("MP", "AN", "IS"),
    "test_fea_gtn.py": ("MP", "EL", "AS", "AN"),
    "test_gtn_search.py": ("MP", "IS"),
    "test_fea_finite_history.py": ("MP", "EL", "AS", "AN"),
    "test_vtu.py": ("U", "IC"),
    "test_units.py": ("U", "IC"),
    "test_material_catalog.py": ("MP", "IC"),
    "test_homogenization.py": ("AN", "OG"),
    "test_periodic_filter.py": ("U", "OG"),
    "test_real_density.py": ("U", "OG"), "test_plastic_sensitivity.py": ("MP", "OG", "IC"),
    "test_start_design.py": ("U", "IC"),
    "test_thermoelastic_study.py": ("AN", "OG", "IC"),
    "test_plate.py": ("U", "AN", "OG"),
    "test_shell.py": ("U", "AN", "OG"),
    "test_laminated_shell.py": ("U", "EL", "AS", "AN", "IS", "OG"),
    "test_shell_crosscheck.py": ("IS",),
    "test_laminate_study.py": ("U", "AN", "IS", "OG"),
    "test_sandwich.py": ("U", "MP", "EL", "AN", "IS", "OG"),
    "test_shell_nonlinear.py": ("U", "AS", "AN", "IS"),
    "test_ply_damage.py": ("U", "MP", "AS", "AN", "IS"),
    "test_laminate_optimization.py": ("U", "AN", "IS", "OG"),
    "test_sublaminate.py": ("U", "AS", "AN", "IS", "OG"),
    "test_composite_panel.py": ("AS", "AN", "IS", "OG", "E2E"),
    "test_laminate_yaml.py": ("U", "AN", "IS", "IC", "OG", "E2E"),
    "test_base_motion.py": ("U", "AS", "AN", "IS", "E2E"),
    "test_whole_plies.py": ("U", "AN", "IS", "IC", "OG", "E2E"),
    "test_imperfect_panel.py": ("U", "AN", "IS", "IC", "E2E"),
    "test_cylinder.py": ("U", "AN", "IC", "E2E"),
    "test_shell_study.py": ("OG", "IC"),
    "test_mesh_topology.py": ("EL", "OG"),
    "test_grid_refusals.py": ("U", "IC"),
    "test_mesh_yaml.py": ("IC", "OG"),
    "test_mesh_yaml_ext.py": ("EL", "AN", "IS", "IC", "OG"),
    "test_mesh_yaml_comb.py": ("AS", "IC", "OG"),
    "test_shell_drilling.py": ("AN", "OG"),
    "test_shell_reference.py": ("IS", "AN"),
    "test_shell_yaml.py": ("IC", "OG"),
    "test_shell_yaml_ext.py": ("EL", "AN", "IS", "IC", "OG"),
    "test_shell_yaml_comb.py": ("AS", "IC", "OG"),
    "test_thermoelastic.py": ("AN", "AS", "OG"),
    "test_bifurcation.py": ("U", "AN", "IS"),
    "test_mass_properties.py": ("U", "AN", "OG"),
    "test_mass_distribution.py": ("U", "AN", "EL", "OG", "IC", "E2E"),
    "test_dynamics_program.py": ("U", "IC"),
    "test_rigid_motion.py": ("U", "AN", "IS"),
    "test_body_motion.py": ("U", "AN", "IS", "OG", "E2E"),
    "test_eigen_count.py": ("U", "IS", "AN"),
    "test_polynomial_eigen.py": ("U", "IS", "AN"),
    "test_eigen_derivatives.py": ("U", "IS", "AN", "OG"),
    "test_modal_analysis.py": ("U", "IS", "AN", "E2E"),
    "test_mode_identity.py": ("U", "AN", "OG", "E2E"),
    "test_damping.py": ("U", "MP", "AN", "IS"),
    "test_frequency_response.py": ("U", "AN", "IS", "IC"),
    "test_resonance.py": ("U", "AN", "IS"),
    "test_reduced_response.py": ("U", "AN", "IS", "PF"),
    "test_band_design.py": ("U", "IS", "OG", "E2E"),
    "test_transient_response.py": ("U", "AN", "IS"),
    "test_multi_axis_random.py": ("U", "AN", "IS", "IC"),
    "test_rotating.py": ("U", "AN", "IS"),
    "test_nonlinear_vibration.py": ("U", "AN", "IS"),
    "test_multiaxial_fatigue.py": ("U", "AN", "IS", "OG", "IC"),
    "test_periodic_waves.py": ("U", "AN", "IS", "OG", "E2E", "IC"),
    "test_medium_bands.py": ("U", "EL", "AN", "IS", "IC"),
    "test_critical_phases.py": ("U", "OG", "E2E", "IC"),
    "test_pixel_structure.py": ("U", "AN", "IC"),
    "test_part_response.py": ("U", "AN", "IC"),
    "test_mesh_files.py": ("U", "IS", "IC"),
    "test_planar_mesher.py": ("U", "AN", "E2E"),
    "test_curves.py": ("U", "AN", "E2E"),
    "test_heat_analysis.py": ("AN", "E2E"),
    "test_radiation.py": ("AN", "AS", "IS", "E2E", "IC"),
    "test_self_heating.py": ("AN", "MP", "AS", "IC"),
    "test_heated_laminates.py": ("AN", "AS", "OG", "IC"),
    "test_fe_benchmarks.py": ("AN", "E2E"),
    "test_ykn_contracts.py": ("U", "AN", "E2E"),
    "test_shapes_in_files.py": ("U", "IC", "E2E"),
    "test_found_by_use.py": ("U", "AS", "AN", "E2E"),
    "test_wrong_files.py": ("U", "IC"),
    "test_solid_meshes.py": ("U", "EL", "AN", "E2E"),
    "test_solids.py": ("U", "AN", "IS"),
    "test_mesh_model.py": ("AS", "AN", "IS", "E2E"),
    "test_mesh_recovery.py": ("EL", "AN", "E2E"),
    "test_multigrid.py": ("AS", "IS", "PF"),
    "test_matrix_free.py": ("AS", "IS", "PF", "E2E"),
    "test_assumptions.py": ("AN", "IS", "OG", "E2E", "IC"),
    "test_state_transfer.py": ("MP", "AS", "AN", "IS", "IC"),
    "test_goals_degrees_histories.py": ("EL", "AN", "IS", "E2E", "IC"),
    "test_thin_cells.py": ("EL", "AN", "IS", "E2E", "IC"),
    "test_interface_map.py": ("EL", "AN", "IS"),
    "test_common_dynamics.py": ("EL", "AN", "IS"),
    "test_component_modes.py": ("EL", "AN", "IS"),
    "test_touching.py": ("EL", "AN", "IS"),
    "test_adjoint_of_parts.py": ("AN", "IS"),
    "test_rve.py": ("AN", "IS"),
    "test_breaking.py": ("AN", "IS", "E2E"),
    "test_crack_growth.py": ("AN", "IS", "E2E"),
    "test_part_scatter.py": ("U", "AN", "E2E"),
    "test_ladder.py": ("IS", "E2E"),
    "test_modal_test.py": ("AN", "IS", "E2E"),
    "test_error_budget.py": ("U", "AN", "E2E"),
    "test_life_from_states.py": ("IS", "E2E"),
    "test_connections.py": ("EL", "AN", "IS"),
    "test_layered_solids.py": ("EL", "AN", "IS", "E2E", "IC"),
    "test_shells_shapes_stresses.py": ("EL", "AN", "IS", "E2E", "IC"),
    "test_crack_front.py": ("EL", "AN", "IS", "E2E", "IC"),
    "test_calibration.py": ("AN", "IS", "OG", "E2E", "IC"),
    "test_directional_yield.py": ("AN", "MP", "E2E", "IC"),
    "test_analysis_file.py": ("E2E", "IC", "AN"),
    "test_imperfections.py": ("U", "AN", "IS", "OG", "IC"),
    "test_implicit.py": ("U", "OG"),
    "test_mode_tracking.py": ("U", "AN"),
    "test_sweep_resume.py": ("IC",),
    "test_tsai_wu_admissibility.py": ("MP",),
    "test_auxetic_cell.py": ("OG", "E2E"),
    "test_laminate.py": ("U", "MP", "AN"),
    "test_uq.py": ("U", "AN", "OG"),
    "test_pareto.py": ("AN", "OG"),
    "test_identification.py": ("MP", "OG"),
    "test_rom.py": ("IS", "AN"),
    "test_surrogate.py": ("U", "AN"),
    "test_acquisition.py": ("U", "AN", "OG"),
    "test_exploration.py": ("AN", "OG"),
    "test_exploration_runs.py": ("OG", "IC"),
    "test_design_space.py": ("U",),
    "test_history_matching.py": ("U", "AN"),
    "test_kesif_kaynakca.py": ("IC",),
    "test_transient_heat.py": ("AN", "OG"),
    "test_newmark.py": ("AN", "OG"),
    "test_transient_study.py": ("AN", "IS", "OG", "IC"),
    "test_buckling_geometry.py": ("U", "AN", "IS", "OG", "E2E"),
    "test_model_epoch.py": ("OG", "IC"),
    "test_checkpoint.py": ("OG", "IC"),
    "test_yaml_research_responses.py": ("OG", "IC"),
    "test_cli_threads.py": ("IC", "PF"),
    # Foundations II (docs/foundations)
    "test_material_contract.py": ("U", "MP", "IC"),
    "test_poisson_convention.py": ("U", "AN", "OG", "IC"),
    "test_solver_diagnostics.py": ("U", "AN", "IS"),
    "test_history_fem.py": ("MP", "AS", "AN", "IS"),
    "test_properties.py": ("U", "MP", "AN"),
    "test_viscoplastic.py": ("U", "MP", "AN"),
    "test_spectral.py": ("U", "AN", "IS"),
    "test_moduli_foundations.py": ("U", "AN"),
    "test_creep.py": ("U", "MP", "AN"),
    "test_viscoelastic.py": ("U", "MP", "AN"),
    "test_cure.py": ("U", "MP", "AN"),
    "test_viscoelastic_topology.py": ("MP", "AN", "IS", "OG"),
    "test_viscoelastic_robust.py": ("OG", "E2E"),
    "test_material_identification.py": ("U", "MP", "OG"),
    "test_tensor_cofactor.py": ("U", "AN", "IS"),
    "test_history_physical.py": ("MP", "AS", "IS"),
    "test_viscoelastic_uncertain.py": ("OG", "AN", "E2E"),
    "test_kkt_stop.py": ("OG", "IC"),
    "test_viscoelastic_minmax_switch.py": ("OG", "E2E"),
    "test_nonlinear_foundations.py": ("MP", "EL", "AN", "IS"),
    "test_foundations_examples.py": ("IC",),
    "test_mixed_kg.py": ("EL", "AS", "AN", "IS"),
    "test_adaptivity.py": ("EL", "AN", "IS"),
    "test_creep_topology.py": ("MP", "AN", "IS", "OG"),
    "test_material_cards.py": ("U", "MP", "IC"),
    "test_checkpoint_adjoint.py": ("OG", "PF"),
    "test_mesh_foundations.py": ("U", "EL", "AS", "IS"),
    "test_history_yaml.py": ("IC", "E2E", "OG"),
    "test_cure_slab.py": ("MP", "AS", "AN", "IS"),
    "test_fem_rates_investigation.py": ("EL", "AN"),
    "test_curved_t10_degree.py": ("EL", "AN"),
    "test_viscoelastic_temperature.py": ("MP", "AN", "IS", "OG"),
    "test_creep_temperature.py": ("MP", "AN", "IS", "OG"),
    "test_thermoplastic.py": ("U", "MP", "AN"),
    "test_fractional.py": ("U", "MP", "AN", "IS"),
    "test_history_time_convergence.py": ("AS", "AN"),
    "test_multistart.py": ("OG", "IC"),
    "test_creep_plasticity.py": ("U", "MP", "AN"),
    "test_adiabatic.py": ("U", "MP", "AN"),
    "test_history_more_models.py": ("MP", "AS", "IS"),
    "test_history_yaml_temperature.py": ("IC", "OG"),
    "test_saddle.py": ("U", "AN", "IS"),
    "test_spectral_second.py": ("U", "AN", "IS"),
    "test_creep_constraint.py": ("OG", "MP", "IS"),
    "test_elastic_conditioning.py": ("U", "AN", "IS"),
    "test_nonlinear_heat.py": ("EL", "AS", "AN"),
    # Thermal, materials and mechanical design programme (docs/foundations/THERMAL_MATERIALS_DESIGN_STATUS.md)
    "test_steady_heat.py": ("AS", "AN", "IS", "OG", "IC"),
    "test_cli_physics.py": ("IC", "E2E"),
    "test_material_data.py": ("AS", "OG", "IS", "IC"),
    "test_portability.py": ("OG", "IC"),
    "test_flow.py": ("AS", "AN", "IS", "OG", "IC"),
    "test_continuation.py": ("U", "IS", "IC", "E2E"),
    "test_readme_workflow.py": ("IC", "E2E"),
    "test_thermomechanical.py": ("AS", "AN", "IS", "OG", "IC"),
    "test_fail_safe.py": ("AN", "IS", "OG", "IC", "E2E"),
    "test_vibration.py": ("U", "AN", "AS", "IS", "OG", "IC"),
    "test_bolted_joint.py": ("U", "AN", "IS", "IC"),
    "test_heat_transfer.py": ("U", "AN", "AS", "IS"),
    "test_johnson_cook.py": ("U", "MP", "AN", "IS"),
    "test_crystal.py": ("U", "MP", "AN", "IS"),
    "test_lattice.py": ("U", "AN", "IS", "OG", "IC", "E2E"),
    "test_truss_layout.py": ("AN", "IS", "IC", "E2E"),
    "test_report.py": ("IC", "E2E"),
    "test_newton_shared.py": ("AS", "IC"),
    "test_eigen.py": ("AN", "IS"),
    "test_fem_assembly_constraints.py": ("EL", "AS", "AN", "IS"),
    "test_mesh_homogenization.py": ("AS", "AN", "IS", "OG"),
    "test_mesh_bounds.py": ("AS", "AN", "IS"),
    "test_cell_topology.py": ("OG", "AN"),
    "test_cell_projection.py": ("OG", "AN"),
    "test_cell_auxetic.py": ("OG", "AN"),
    "test_cell_auxetic_stress.py": ("OG", "AN"),
    "test_cell_auxetic_bounded.py": ("OG", "AN"),
    "test_cell_move_limit.py": ("U", "OG"),
    "test_anchors.py": ("IC",),
    "test_viscoelastic_aniso.py": ("U", "MP", "AN", "IS"),
    "test_continuation_singular.py": ("AN", "IS"),
    "test_locate_zero.py": ("AN",),
    "test_micromechanics.py": ("U", "AN", "IS"),
}


def areas_of(path: Path) -> set[str]:
    """Library areas a test file imports (``toporlogy.<area>``; ``import toporlogy`` alone counts for none)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out: set[str] = set()
    for node in ast.walk(tree):
        names: list[str] = []
        if isinstance(node, ast.ImportFrom) and node.module:
            names = [node.module] + [f"{node.module}.{a.name}" for a in node.names]
        elif isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        for n in names:
            parts = n.split(".")
            if parts[0] == "toporlogy" and len(parts) > 1 and parts[1] in AREAS:
                out.add(parts[1])
    return out


def n_tests(path: Path) -> int:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    return sum(1 for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name.startswith("test_"))


def matrix() -> dict[str, dict[str, tuple[int, int]]]:
    """layer -> area -> (test files, test functions)."""
    m = {lay: {a: (0, 0) for a in AREAS} for lay in LAYERS}
    for p in sorted(HERE.glob("test_*.py")):
        layers = FILE_LAYERS[p.name]
        k = n_tests(p)
        for a in areas_of(p):
            for lay in layers:
                f, t = m[lay][a]
                m[lay][a] = (f + 1, t + k)
    return m


def render() -> str:
    m = matrix()
    L = ["# Risk kapsam matrisi: test katmanı × kütüphane alanı (üretilmiş dosya)", "",
         "Kaynak: `tests/toporlogy/_vv_layers.py` (dosya → katman sınıflaması elle, dosya → alan içe aktarmalardan). "
         "Yeniden üretim: `python tests/toporlogy/_vv_layers.py --write`. Hücre: o katmandaki ve o alanı içe aktaran "
         "test dosyası sayısı / test fonksiyonu sayısı. Bu bir harita, başarı ölçütü değil: parametreli test bir "
         "sayılır, dolu hücre denetimin gücünü söylemez, boş hücre (—) o çiftte test olmadığını söyler.", "",
         "| Katman | " + " | ".join(AREAS) + " |", "|:---|" + "---:|" * len(AREAS)]
    for lay, name in LAYERS.items():
        cells = [f"{f}/{t}" if f else "—" for f, t in (m[lay][a] for a in AREAS)]
        L.append(f"| {lay} {name} | " + " | ".join(cells) + " |")
    L += ["", "Boş hücreler (açık risk adayı; her biri bir risk değildir, örn. `references` için çoğu katman anlamsız):",
          ""]
    for lay, name in LAYERS.items():
        empty = [a for a in AREAS if not m[lay][a][0]]
        if empty:
            L.append(f"- **{lay}** ({name}): {', '.join(empty)}")
    L += ["", "Katman sınıflaması (dosya → katmanlar):", ""]
    for f, lays in sorted(FILE_LAYERS.items()):
        L.append(f"- `{f}`: {', '.join(lays)}")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    if "--write" not in sys.argv:
        sys.exit(f"usage: python {Path(__file__).name} --write")
    OUT.write_text(render(), encoding="utf-8", newline="\n")
    print(f"wrote {OUT}")
