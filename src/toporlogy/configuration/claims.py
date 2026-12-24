"""The main claims of the library and what each one rests on: source, equation, assumptions, code, tests, number, scope.

No field of a claim says "verified". The state is worked out every time it is asked for:

* ``stale``: a module or a test of the claim is not the one of the last confirmed run;
* ``incomplete``: a link of the chain is missing, a gap is written down, or a test did not pass in that run;
* ``grounded``: neither. Only then :func:`label` says VERIFIED, and only inside the scope of the claim.

The confirmed run is the file ``claims_confirmed.json`` next to this module. It is written from reports of pytest, never
by hand, and it ships with the package: an installed copy whose code was changed answers NOT VERIFIED::

    pytest <the tests of the claims> --junitxml run.xml          # --tests prints them
    python -m toporlogy.configuration.claims --confirm run.xml [other.xml ...]
    python -m toporlogy.configuration.claims --write docs        # docs/vv_iddialar.md, docs/vv_iddialar.json
    toporlogy evidence [NAME] [--ykn FOLDER]

The digests see the listed modules and tests. A change elsewhere is seen only by running the tests again.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import importlib
import importlib.util
import io
import json
import re
import sys
import tokenize
import xml.etree.ElementTree as ElementTree
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
from functools import cache
from pathlib import Path
from typing import Any

from toporlogy.references import REFERENCES

__all__ = ["CLAIMS", "CONFIRMED", "EVIDENCE_KINDS", "INDEPENDENT", "READING", "Claim", "ClaimState", "Evidence",
           "Source", "chain_defects", "claim_state", "claims_dict", "confirm", "confirmed_run", "label",
           "module_digest", "render_claims", "source_digest", "test_digest", "write_claims"]

CONFIRMED = Path(__file__).with_name("claims_confirmed.json")
READING = ("read", "parts read", "abstract only", "not read", "no record")     # by whoever wrote the code
INDEPENDENT = ("analytic", "mms", "published", "external_solver", "gradient", "experimental")
EVIDENCE_KINDS = (*INDEPENDENT, "internal_oracle")
T = "tests/toporlogy/"
P = "docs/foundations/prereg/"


@dataclass(frozen=True)
class Source:
    """A reference of the library and how much of it was read."""

    key: str
    read: str
    used: str = ""


@dataclass(frozen=True)
class Evidence:
    """A test (with its cases), what it compares, and the number that the record holds."""

    test: str
    kind: str
    shows: str
    number: str
    record: str
    cases: tuple[str, ...] = ()

    def nodes(self) -> tuple[str, ...]:
        return tuple(f"{self.test}[{c}]" for c in self.cases) or (self.test,)


@dataclass(frozen=True)
class Claim:
    """One statement with its chain. ``written_in``: the file of the repository that states or derives the equation."""

    id: str
    statement: str
    equation: str
    written_in: str
    assumptions: tuple[str, ...]
    code: tuple[str, ...]
    evidence: tuple[Evidence, ...]
    scope: str
    not_shown: str
    sources: tuple[Source, ...] = ()
    gaps: tuple[str, ...] = ()

    def modules(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(c.split(":")[0] for c in self.code))

    def nodes(self) -> tuple[str, ...]:
        return tuple(n for e in self.evidence for n in e.nodes())


@dataclass(frozen=True)
class ClaimState:
    """``name`` is one of grounded, incomplete, stale (the words of YKN); ``reasons`` is empty for grounded."""

    name: str
    reasons: tuple[str, ...] = ()


CLAIMS: tuple[Claim, ...] = (
    Claim(
        "mesh_elements",
        "The displacement elements of the general mesh have the stiffness, the loads and the solution of an "
        "independent finite element code, and the plane ones converge at the rates of their degree.",
        "find u with integral(eps(v) : D : eps(u)) = integral(v . b); error of order k + 1 in the displacement and k "
        "in energy",
        "docs/olcumler/fem_genel_onkayit.md",
        ("small strains, linear elasticity", "straight edges; corners moved by up to 0.2 of a cell"),
        ("toporlogy.fem.mesh.problem:ElasticProblem", "toporlogy.fem.mesh.reference:get",
         "toporlogy.fem.mesh.assembly"),
        (Evidence(T + "test_mesh_verification.py::test_v2_scikit_fem_stiffness_load_and_solution", "external_solver",
                  "stiffness, load and displacement against scikit-fem on the same distorted mesh, worst relative "
                  "difference",
                  "1.7e-14", "docs/olcumler/fem_genel.md", ("T3", "T6", "T4", "T10", "Q4", "Q9", "H8")),
         Evidence(T + "test_mesh_verification.py::test_v3_mms_convergence_on_distorted_mesh", "mms",
                  "order of the displacement error on distorted meshes; the lowest one, T3 (theory: 2)", "1.902",
                  "docs/olcumler/fem_genel.md", ("Q4", "T3", "Q9", "T6"))),
        "Q4, Q9, T3, T6, H8, T4, T10 with a smooth solution",
        "The rates of the solid elements are in the slow suite; T4 and T10 missed their registered limit on the "
        "coarse series and met it one refinement later. Elements of low order lock in bending and near "
        "incompressibility."),
    Claim(
        "linear_buckling",
        "The lowest eigenvalue of the linear buckling analysis converges to Euler's load of a slender column.",
        "(K - lambda G(sigma)) phi = 0; P = pi^2 E I / (4 L^2) for a clamped-free column",
        "src/toporlogy/fem/buckling.py",
        ("linear elastic prebuckling state", "perfect geometry and loads"),
        ("toporlogy.fem.buckling:LinearBuckling",),
        (Evidence(T + "test_buckling.py::test_euler_column_2d_converges", "analytic",
                  "critical load over Euler's load, eight elements across the section",
                  "1.007", "docs/literatur_2026-11-21.md"),
         Evidence(T + "test_buckling.py::test_euler_column_3d_h8im", "analytic",
                  "critical load over Euler's load, elements with incompatible modes", "0.9975", "README.md")),
        "slenderness 40 (2-D) and a square section (3-D), regular grids",
        "The eigenvalue is not the load at which a real part collapses: imperfections, plasticity and the path after "
        "buckling are not in it.",
        (Source("cook_2002", "no record"), Source("ferrari_sigmund_2019", "no record"))),
    Claim(
        "history_newton",
        "The step of the nonlinear history solver reaches equilibrium with a consistent tangent, and the state it "
        "finds does not depend on the start of the iteration.",
        "r(u) = f_int(u, state) - f = 0, K = dr/du; correction K du = -r with a line search on the residual",
        P + "SE3_history_newton.md",
        ("quasi-static", "the material law returns its consistent tangent"),
        ("toporlogy.fem.mesh.history:HistoryProblem", "toporlogy.solvers.newton", "toporlogy.fem.mesh.kernels"),
        (Evidence(T + "test_history_newton.py::test_hn4_the_state_does_not_depend_on_the_start", "internal_oracle",
                  "displacement and stress of two starts of the iteration, worst relative difference", "1.5e-9",
                  P + "SE3_history_newton.md", ("J2", "Chaboche", "finite J2")),
         Evidence(T + "test_history_newton.py::test_hn10_tangent_check", "gradient",
                  "assembled tangent against differences of the force, best step",
                  "2.4e-10", P + "SE3_history_newton.md"),
         Evidence(T + "test_history_newton.py::test_hn13_energy_balance", "analytic",
                  "virtual work of the end state, relative", "9e-13", P + "SE3_history_newton.md"),
         Evidence(T + "test_fea_finite_history.py::test_A04_affine_patch", "analytic",
                  "stress in distorted patches under an affine map, finite strain, relative", "2.9e-12",
                  P + "ASM_FEA_finite_history.md")),
        "small-strain and finite-strain laws on H8, T10, Q4, T6 and T3 meshes up to the peak of the load",
        "No path following past a limit load, no contact inside this step, no inertia."),
    Claim(
        "mesh_factorisation",
        "The own factorisation with nested dissection returns the solution of SuperLU for symmetric and unsymmetric "
        "matrices of general meshes.",
        "P K P^T = L L^T, or L U with row exchanges inside a block; separators from the graph of the nodes",
        P + "SE2_mesh_factorization.md",
        ("the pattern of the matrix is that of a mesh", "exchanges inside a block are enough, otherwise SuperLU "
                                                        "takes over"),
        ("toporlogy.solvers.supernodal", "toporlogy.solvers.ordering:mesh_dissection",
         "toporlogy.fem.mesh.linear:Factorization"),
        (Evidence(T + "test_mesh_factorization.py::test_fa3_cholesky", "external_solver",
                  "solution against SuperLU, worst relative difference", "5.4e-13", P + "SE2_mesh_factorization.md",
                  ("H8", "T10", "Q9", "T4")),
         Evidence(T + "test_mesh_factorization.py::test_fa5_tangent_that_is_not_symmetric", "external_solver",
                  "Drucker-Prager tangent, solution against SuperLU", "5.0e-14", P + "SE2_mesh_factorization.md"),
         Evidence(T + "test_mesh_factorization.py::test_fa12_history_problem", "internal_oracle",
                  "whole histories with both solvers, worst relative difference",
                  "1.7e-14", P + "SE2_mesh_factorization.md",
                  ("J2 H8", "finite J2 H8", "Drucker-Prager H8"))),
        "real float64 matrices of 2 000 to 250 000 unknowns, one process",
        "PARDISO was not at hand for a comparison. Speed is recorded in SE4_bench.md for bars; a compact body fills "
        "more.",
        (Source("george_1973", "not read", "idea of the ordering"),)),
    Claim(
        "chaboche_update",
        "The implicit update of the Chaboche law solves the backward Euler equations of the law and returns their "
        "derivative.",
        "X_i' = 2/3 C_i e_p' - gamma_i X_i p', R = Q (1 - exp(-b p)), |s - X|_vM = sigma_y + R",
        P + "ASM_C1C2_cyclic_hill.md",
        ("small strains, additive split", "the hardening rules are the textbook forms; no primary text was read",
         "constant temperature"),
        ("toporlogy.core.cyclic_plasticity:Chaboche",),
        (Evidence(T + "test_neml_crosscheck.py::test_nl1_to_nl3_same_steps_same_stress", "external_solver",
                  "stress in every step against NEML 1.5.4, worst relative difference", "3.2e-13", P + "SB4_neml.md",
                  ("Chaboche: monotonic", "Chaboche: cyclic", "Chaboche: non-proportional",
                   "Chaboche: tension and torsion out of phase")),
         Evidence(T + "test_conformance.py::test_cf1_law_conforms", "gradient",
                  "sixteen checks of the law; tangent against differences, worst law of 32",
                  "5.6e-9", P + "SB1_conformance.md",
                  ("Chaboche",))),
        "strains to 2 %, proportional and non-proportional paths, up to several backstresses",
        "No comparison with cyclic tests of a metal: ratcheting and mean-stress relaxation are not validated."),
    Claim(
        "finite_j2",
        "The finite-strain J2 update satisfies the multiplicative flow equations with the exponential map, keeps "
        "plastic volume and turns with the body.",
        "F = F_e F_p, tau = dW/d(ln V_e), F_p(n+1) = exp(dp N) F_p(n), |dev tau|_vM = sigma_y(p)",
        P + "ASM_F1_finite_j2.md",
        ("isotropic Hencky energy, no plastic spin", "isotropic hardening", "textbooks named in the record were not "
                                                                            "read"),
        ("toporlogy.core.finite_plasticity:FiniteJ2Hencky", "toporlogy.core.spectral"),
        (Evidence(T + "test_finite_plasticity.py::test_F02_uniaxial_load_unload_closed_form", "analytic",
                  "axial stress of loading and unloading against the closed form, over the yield stress", "2.2e-13",
                  P + "ASM_F1_finite_j2.md"),
         Evidence(T + "test_finite_plasticity.py::test_F05_F06_det_fp_and_full_residual_all_histories", "analytic",
                  "stress against the full equations written independently, relative",
                  "1.1e-12", P + "ASM_F1_finite_j2.md"),
         Evidence(T + "test_finite_plasticity.py::test_F07_tangent_vs_central_fd", "gradient",
                  "tangent against differences, worst case (repeated eigenvalues)",
                  "3.9e-9", P + "ASM_F1_finite_j2.md"),
         Evidence(T + "test_finite_plasticity.py::test_F04_objectivity_superposed_rotation", "analytic",
                  "stress of the turned body, relative", "1.6e-12", P + "ASM_F1_finite_j2.md")),
        "material point and homogeneous patches, linear and Voce hardening",
        "No published finite-strain benchmark, no kinematic hardening, no localisation, no comparison with tests."),
    Claim(
        "ellipticity_limits",
        "The stretch at which a hyperelastic law loses strong ellipticity is found where the closed forms put it.",
        "min over |m| = |n| = 1 of (m x n) : dP/dF : (m x n) = 0; Ogden terms are polyconvex for alpha >= 3/2 or "
        "alpha <= -3",
        P + "SB2_validity.md",
        ("the energy is smooth", "seven one-parameter deformations, not every deformation"),
        ("toporlogy.core.validity:ellipticity_range", "toporlogy.core.hyperelastic"),
        (Evidence(T + "test_validity.py::test_vd1_uniform_expansion_exact", "analytic",
                  "loss under uniform expansion against the closed form, worst law, relative",
                  "4.7e-7", P + "SB2_validity.md",
                  ("MooneyRivlin", "MooneyRivlin C01", "Gent", "ArrudaBoyce", "Ogden", "FiniteJ2Hencky")),
         Evidence(T + "test_validity.py::test_vd2_saint_venant_kirchhoff_exact", "analytic",
                  "loss of the Saint-Venant-Kirchhoff law under uniform compression and uniaxial strain", "3.6e-7",
                  P + "SB2_validity.md"),
         Evidence(T + "test_validity.py::test_vd4_other_exponents_lose_ellipticity", "published",
                  "Ogden exponents outside the polyconvex range; predicted stretch met, for example", "2.109",
                  P + "SB2_validity.md", ("0.5", "1.0", "1.4", "-1.0", "-2.0", "-2.9"))),
        "stretches of 0.1 to 8, shear to 6",
        "Ellipticity is a property of the law. A part can buckle or a crack can grow long before it is lost.",
        (Source("hartmann_neff_2003", "parts read", "Lemmas 2.2 and 2.4 as excerpts"),
         Source("ball_1977", "not read", "as cited in arXiv 2612.12827"))),
    Claim(
        "phase_field_energy",
        "The phase-field model of a crack dissipates the given fracture energy, and its residuals and tangents are "
        "derivatives of one energy.",
        "integral(g(d) psi+ + psi- + Gc / c_w (w(d) / l + l |grad d|^2)), AT1: w = d, c_w = 8/3; AT2: w = d^2, c_w = 2",
        P + "ASM_P1_phase_field.md",
        ("small strains, linear elastic bulk", "spectral split of the energy", "damage never heals",
         "sources named in the record were not read"),
        ("toporlogy.fem.mesh.phase_field:PhaseFieldProblem", "toporlogy.core.phase_field"),
        (Evidence(T + "test_phase_field.py::test_PF02_at2_profile_and_surface_energy", "analytic",
                  "AT2: error of the fracture energy with four elements per length",
                  "2.60e-3", P + "ASM_P1_phase_field.md"),
         Evidence(T + "test_phase_field.py::test_PF03_at1_profile_and_initiation_thresholds", "analytic",
                  "AT1: the same", "1.95e-3", P + "ASM_P1_phase_field.md"),
         Evidence(T + "test_phase_field.py::test_PF06_residual_and_tangent_consistency", "gradient",
                  "residuals and tangent blocks against differences, worst of sixteen cases", "1.3e-10",
                  P + "ASM_P1_phase_field.md")),
        "one-dimensional profiles, homogeneous bodies and a small plane problem on Q4, T3, H8 and T4",
        "No structural benchmark: neither a crack path nor a peak load of a notched part was compared with anything."),
    Claim(
        "delamination_dcb",
        "A cohesive layer reproduces linear elastic fracture mechanics while a delamination grows in a double "
        "cantilever beam.",
        "traction = (1 - d) K jump, area under the curve = G_Ic; load from G(a) = G_Ic",
        P + "ASM_Z3c_dcb_separation.md",
        ("pure opening, plane strain", "the crack stays in its layer", "the bilinear law; its sources were not read"),
        ("toporlogy.fem.mesh.delamination", "toporlogy.fem.mesh.interface", "toporlogy.core.cohesive:CohesiveLaw"),
        (Evidence(T + "test_dcb_separation.py::test_DCL03_propagation_against_lefm", "analytic",
                  "load against LEFM while the crack grows by 11 mm, worst relative difference", "2.22e-3",
                  P + "ASM_Z3c_dcb_separation.md"),
         Evidence(T + "test_dcb_separation.py::test_DCL04_energy_with_exact_dissipation", "analytic",
                  "work, stored energy and dissipation, relative imbalance",
                  "2.97e-5", P + "ASM_Z3c_dcb_separation.md")),
        "one specimen, medium mesh",
        "No comparison with a tested specimen. The order of the peak loads under refinement is not settled (DCL05)."),
    Claim(
        "open_hole_strength",
        "A straight cohesive crack with the fibre-breaking energy of the plies predicts the tensile strength of a "
        "second IM7/8552 laminate with holes of 6 to 25 mm to about 1 % of the mean of the tests, with no number "
        "adjusted.",
        "elastic strip, traction on the crack line falls linearly from the strength without a hole to zero; area = "
        "sum over plies of t_k cos(angle_k) G_fibre / h",
        P + "SB5_measured_data.md",
        ("one flat crack; plies do not separate or split", "strength without a hole measured on the same laminate",
         "energy of an inclined ply counted by the cosine (own argument)"),
        ("toporlogy.fem.mesh.open_hole:OpenHole", "toporlogy.fem.mesh.open_hole:layup_toughness"),
        (Evidence(T + "test_open_hole.py::test_vo3_the_largest_hole_agrees_with_clean_fibre_breakage", "experimental",
                  "strength with a hole of 25.4 mm, difference to the mean of the tests in per cent", "+0.3 %",
                  P + "SB5_measured_data.md"),
         Evidence(T + "test_open_hole.py::test_vo4_smaller_holes_agree_as_well", "experimental",
                  "strength with holes of 6.35 and 12.7 mm, largest difference in per cent",
                  "−1.2 %", P + "SB5_measured_data.md",
                  ("6.35", "12.7")),
         Evidence(T + "test_open_hole.py::test_oh2_condensed_solver_against_the_general_one", "internal_oracle",
                  "condensed solver against the general interface elements, relative",
                  "2.1e-14", P + "SB5_measured_data.md")),
        "the laminate [45/90/-45/0]4s of thin plies in tension, width over diameter 5; on the first laminate, where "
        "the energy was chosen after the results were seen, the largest difference is 6.2 %",
        "Below 6 mm the prediction is too strong (9.5 % at 3.2 mm, a failed check). Thick plies, other lay-ups and "
        "compression were not tried.",
        (Source("camanho_2007", "parts read", "Tables 1, 2, 3, 5, 7, 8 and Section 2.2"),
         Source("wisnom_2010", "parts read", "Table 1, one row, and the description of the tests"))),
    Claim(
        "larc04",
        "The LaRC04 criteria with linear shear are those of the source: uniaxial strengths, fracture plane and kink "
        "band.",
        "six expressions of Table 6; fracture plane from the maximum of the Mohr-Coulomb index over the angle",
        P + "ASM_K1c_larc04.md",
        ("linear shear response", "transversely isotropic ply"),
        ("toporlogy.core.larc04:LaRC04LinearShear",),
        (Evidence(T + "test_larc04.py::test_k01_uniaxial_strengths", "analytic",
                  "index at each uniaxial strength, distance from one", "4.4e-16", P + "ASM_K1c_larc04.md"),
         Evidence(T + "test_larc04.py::test_k02b_plane_stress_search_vs_eq64_oracle", "analytic",
                  "search over the angle against a dense one", "1.0e-11", P + "ASM_K1c_larc04.md"),
         Evidence(T + "test_larc04.py::test_k08_parameters_and_refusals", "published",
                  "derived parameters against the formulas of the source by hand; kink angle in degrees", "7.097",
                  P + "ASM_K1c_larc04.md")),
        "a ply under in-plane and three-dimensional stress",
        "The figures of the source were not compared; no failure envelope of a tested laminate was predicted.",
        (Source("pinho_davila_2005", "parts read", "Sections 3.1 to 4.2, Appendix, Table 6"),)),
    Claim(
        "creep_gradient",
        "The gradient of a compliance after creep includes the history of the creep strain.",
        "dJ/dx of J(u(T)) with e_c' = A (q / s0)^n N integrated by backward Euler, by differentiating every step",
        P + "CO_creep_topology.md",
        ("secondary creep, constant temperature", "density scales stiffness and creep rate as documented in the "
                                                  "module"),
        ("toporlogy.optimization.creep_topology:CreepStructure",),
        (Evidence(T + "test_creep_topology.py::test_co3_gradient_matches_fd", "gradient",
                  "derivative in a random direction against differences, best step",
                  "7.1e-11", P + "CO_creep_topology.md"),
         Evidence(T + "test_creep_topology.py::test_co2_forward_equals_history_fem", "internal_oracle",
                  "displacement in every step against the general history solver",
                  "5.9e-16", P + "CO_creep_topology.md",
                  ("1.0", "0.4")),
         Evidence(T + "test_creep_topology.py::test_co4b_detached_history_strong_creep_posthoc", "gradient",
                  "negative control: gradient without the history, relative error",
                  "1.3e-2", P + "CO_creep_topology.md")),
        "plane cantilever, ten steps, exponents 1 to 5",
        "A converged design is a local one. No creep test of a part was compared."),
    Claim(
        "history_gradient",
        "The gradient of any response of a load history on a general mesh is that of the computed path, by the "
        "factor of every cell, the parameters of the law, the loads, the supports and the initial state.",
        "K_n(T) lambda_n = -(dJ/du_n + terms of the state at n), stepping backwards through the derivative of the "
        "update x_n = g(x_(n-1), eps_n, theta)",
        P + "SC2_history_adjoint.md",
        ("small strains, quasi-static", "the law has a derivative of its update",
         "no point of the path at a switch; the points next to one are counted"),
        ("toporlogy.optimization.history_adjoint:SolvedHistory", "toporlogy.core.update_derivative",
         "toporlogy.core.regions", "toporlogy.fem.mesh.history:HistoryProblem"),
        (Evidence(T + "test_history_adjoint.py::test_ha1_the_grid_adjoint_of_j2_plasticity", "internal_oracle",
                  "J2 against the older path adjoint of the regular grid, 2-D and 3-D, relative", "9.9e-13",
                  P + "SC2_history_adjoint.md", ("2", "3")),
         Evidence(T + "test_history_adjoint.py::test_ha6_work_of_an_elastic_body", "analytic",
                  "derivatives of the work of an elastic body by factors and support displacements; registered limit",
                  "1e-10", P + "SC2_history_adjoint.md"),
         Evidence(T + "test_history_adjoint.py::test_ha7_parameters_loads_supports_and_initial_state", "gradient",
                  "six parameters, loads, supports and initial strain against differences, worst relative", "3.1e-9",
                  P + "SC2_history_adjoint.md"),
         Evidence(T + "test_history_adjoint.py::test_ha8_a_forgotten_history_is_seen", "gradient",
                  "negative control: gradient without the history, relative error", "1.3",
                  P + "SC2_history_adjoint.md")),
        "J2, Chaboche, Drucker-Prager, viscoelastic and creep laws on Q4, T6 and H8 meshes, up to twelve steps with a "
        "load that turns",
        "No adjoint of another program was compared, and no finite strain. One of eight Taylor series misses its "
        "registered order (1.76 instead of 1.8)."),
    Claim(
        "mesh_responses",
        "Stress of any criterion, linear buckling with a held load and natural frequencies on a general mesh have the "
        "values of the regular grid code, the loads of beam theory and exact gradients.",
        "f = sigma^T P sigma + q^T sigma; (K + K_s(preload) - lambda G) phi = 0; (K - omega^2 M) phi = 0; derivatives "
        "of the eigenvalues by the Rayleigh quotient",
        P + "SC3_mesh_responses.md",
        ("linear elastic", "eigenvalues: a cluster is taken whole by the aggregate"),
        ("toporlogy.optimization.mesh_responses", "toporlogy.optimization.stress:RelaxedIndex",
         "toporlogy.fem.buckling", "toporlogy.fem.modal"),
        (Evidence(T + "test_mesh_responses.py::test_gm2_buckling_on_a_grid", "internal_oracle",
                  "load factors against the grid code, relative", "4.3e-13", P + "SC3_mesh_responses.md",
                  ("None-2", "None-3", "1-2", "1-3")),
         Evidence(T + "test_mesh_responses.py::test_gm4_differences_on_distorted_meshes", "gradient",
                  "six responses on each of seven elements against differences, worst relative", "5.7e-7",
                  P + "SC3_mesh_responses.md", ("T3", "T6", "Q4", "Q9", "T4", "T10", "H8")),
         Evidence(T + "test_mesh_responses.py::test_gm5_column_and_cantilever", "analytic",
                  "critical load of a column against beam theory in per cent, T6", "−0.05 %",
                  P + "SC3_mesh_responses.md", ("T6-n0", "Q9-n1", "Q4-n2"))),
        "distorted plane and solid meshes; column and cantilever twenty times as long as high",
        "A linear buckling factor is not a collapse load. No other program was compared. The design runs show that the "
        "pieces work together, not that a design is the best one."),
    Claim(
        "derivative_events",
        "A gradient of a load history is refused when the path jumps inside a step, and one next to a switch of the "
        "law is marked as one-sided.",
        "a jump needs a point with (sigma(eps_n) - sigma(eps_(n-1))) : (eps_n - eps_(n-1)) < 0; such a step is "
        "repeated in parts until its strain change shrinks with the part",
        P + "SC4_events.md",
        ("small strains", "a jump carries at least a quarter of the strain change of the softening points"),
        ("toporlogy.optimization.events", "toporlogy.optimization.history_adjoint:SolvedHistory"),
        (Evidence(T + "test_events.py::test_ev2_six_events", "analytic",
                  "one-sided slopes at contact, yielding and softening against closed forms; registered limit", "1e-3",
                  P + "SC4_events.md"),
         Evidence(T + "test_events.py::test_ev5_no_derivative_through_a_jump", "analytic",
                  "sudden drop of the load of a bar: end of the part of the step that holds it (closed form 0.0196)",
                  "0.0203", P + "SC4_events.md"),
         Evidence(T + "test_events.py::test_ev6_continuous_paths_pass", "analytic",
                  "no false alarm on six paths that are continuous by theory", "no point softened", P + "SC4_events.md",
                  ("one step far into the plastic range", "to the collapse load and back", "full reversals in one step",
                   "Drucker-Prager, 3-D", "creep at constant load", "viscoelastic, loaded and released"))),
        "a bar with a softening cell; six continuous paths of five laws",
        "Smaller jumps are not seen. The derivative through a jump itself is not available."),
)


# ---------------------------------------------------------------------------------------------- digests
def source_digest(text: str) -> str:
    """SHA-256 (16 digits) of Python source without comments, docstrings, blank lines and trailing blanks."""
    text = text.replace("\r\n", "\n")
    lines = text.split("\n")
    for tok in tokenize.generate_tokens(io.StringIO(text).readline):
        if tok.type == tokenize.COMMENT:
            r, c = tok.start
            lines[r - 1] = lines[r - 1][:c]
    drop: set[int] = set()
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.Module | ast.ClassDef | ast.FunctionDef | ast.AsyncFunctionDef) and node.body:
            first = node.body[0]
            value = first.value if isinstance(first, ast.Expr) else None
            if isinstance(value, ast.Constant) and isinstance(value.value, str):
                drop.update(range(first.lineno, (first.end_lineno or first.lineno) + 1))
    kept = [s.rstrip() for i, s in enumerate(lines, 1) if i not in drop and s.strip()]
    return hashlib.sha256("\n".join(kept).encode()).hexdigest()[:16]


@cache
def module_digest(name: str) -> str:
    """Digest of an importable module; it is read, not imported."""
    spec = importlib.util.find_spec(name)
    if spec is None or not spec.origin:
        raise ModuleNotFoundError(name)
    return source_digest(Path(spec.origin).read_text(encoding="utf-8"))


@cache
def test_digest(node: str, root: Path) -> str:
    """Digest of the function behind a node id, decorators included; "" if there is no such function."""
    file, name = node.split("[")[0].split("::")
    path = root / file
    if not path.is_file():
        return ""
    text = path.read_text(encoding="utf-8").replace("\r\n", "\n")
    for item in ast.parse(text).body:
        if isinstance(item, ast.FunctionDef) and item.name == name:
            start = min([item.lineno, *(d.lineno for d in item.decorator_list)])
            return source_digest("\n".join(text.split("\n")[start - 1:item.end_lineno]))
    return ""


test_digest.__test__ = False             # type: ignore[attr-defined]  # not a test, whatever pytest makes of the name


def repository() -> Path | None:
    """The checkout this module lies in, or None for an installed copy."""
    root = Path(__file__).resolve().parents[3]
    return root if (root / "tests" / "toporlogy").is_dir() and (root / "docs").is_dir() else None


# ---------------------------------------------------------------------------------------------- state
def confirmed_run(path: Path = CONFIRMED) -> dict[str, Any]:
    if not path.is_file():
        return {"schema": 1, "runs": [], "modules": {}, "tests": {}}
    data: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    return data


def _printed(number: str, text: str) -> bool:
    def flat(s: str) -> str:
        return re.sub(r"(?<=\d),(?=\d)", ".", s).replace("−", "-")
    return re.search(rf"(?<![\d.]){re.escape(flat(number))}(?!\d)", flat(text)) is not None


def chain_defects(c: Claim, root: Path | None = None) -> list[str]:
    """Links that are missing, found without running anything. ``root``: a checkout, to look at records and tests."""
    links = ("statement", "equation", "written_in", "assumptions", "code", "evidence", "scope", "not_shown")
    out = [f"no {n}" for n in links if not getattr(c, n)]
    out += [f"gap: {g}" for g in c.gaps]
    for s in c.sources:
        if s.key not in REFERENCES:
            out.append(f"source {s.key} is not in the bibliography")
        if s.read not in READING:
            out.append(f"source {s.key}: reading {s.read!r}")
    for x in c.code:
        module, _, name = x.partition(":")
        if importlib.util.find_spec(module) is None:
            out.append(f"code {module} does not exist")
        elif name and not hasattr(importlib.import_module(module), name):
            out.append(f"code {x} does not exist")
    if c.evidence and not any(e.kind in INDEPENDENT for e in c.evidence):
        out.append("no evidence from outside the library's own code")
    for e in c.evidence:
        if e.kind not in EVIDENCE_KINDS:
            out.append(f"{e.test}: kind {e.kind!r}")
        if not e.number:
            out.append(f"{e.test}: no number")
        if root is not None:
            if not (root / e.record).is_file():
                out.append(f"{e.test}: record {e.record} does not exist")
            elif e.number and not _printed(e.number, (root / e.record).read_text(encoding="utf-8")):
                out.append(f"{e.test}: {e.record} does not print {e.number}")
            if not test_digest(e.test, root):
                out.append(f"{e.test} does not exist")
    if root is not None and c.written_in and not (root / c.written_in).is_file():
        out.append(f"{c.written_in} does not exist")
    return out


def claim_state(c: Claim, run: Mapping[str, Any] | None = None, root: Path | None = None) -> ClaimState:
    """State of a claim from its chain, the code at hand and the confirmed run (module notes)."""
    run = confirmed_run() if run is None else run
    missing, changed = chain_defects(c, root), []
    for m in c.modules():
        if importlib.util.find_spec(m) is None:
            continue
        known = run["modules"].get(m)
        if known is None:
            missing.append(f"no confirmed run of {m}")
        elif known["digest"] != module_digest(m):
            changed.append(f"{m} is not the code of the confirmed run")
    for n in c.nodes():
        r = run["tests"].get(n)
        if r is None:
            missing.append(f"no result of {n}")
            continue
        if r["outcome"] != "passed":
            missing.append(f"{n}: {r['outcome']}")
        if root is not None and r["digest"] != test_digest(n, root):
            changed.append(f"{n} is not the test of the confirmed run")
    name = "stale" if changed else "incomplete" if missing else "grounded"
    return ClaimState(name, tuple(changed + missing))


def label(s: ClaimState) -> str:
    return "VERIFIED in its scope" if s.name == "grounded" else "NOT VERIFIED"


# ---------------------------------------------------------------------------------------------- confirmation
def _outcomes(report: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Node id → outcome, and the facts about the environment, of one JUnit file written by this repository's pytest."""
    tree = ElementTree.parse(report)                                                     # noqa: S314 - own report
    facts = {str(p.get("name")): str(p.get("value")) for p in tree.iter("property")}
    suite = next(tree.iter("testsuite"), None)
    if suite is not None:
        facts.setdefault("date", str(suite.get("timestamp", ""))[:10])
    out = {}
    for case in tree.iter("testcase"):
        node = str(case.get("classname", "")).replace(".", "/") + ".py::" + str(case.get("name"))
        kind = "passed"
        for child in case:
            if child.tag in ("failure", "error"):
                kind = "failed"
            elif child.tag == "skipped" and kind != "failed":
                kind = "expected failure" if child.get("type") == "pytest.xfail" else "skipped"
        out[node] = kind
    return out, facts


def confirm(reports: Sequence[Path], root: Path, claims: Iterable[Claim] = CLAIMS,
            before: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """The record of a confirmed run: outcome of every test of the claims, digests, and revisions that count changes.

    A test passes when it passed in at least one report and failed in none.
    """
    before = confirmed_run() if before is None else before
    seen = [_outcomes(r) for r in reports]
    known = ("date", "python", "system", "numpy", "scipy", "torch", "neml", "commit")
    record: dict[str, Any] = {"schema": 1, "runs": [{k: f[k] for k in known if k in f} for _, f in seen], "modules": {},
                              "tests": {}}

    def revised(kind: str, key: str, digest: str) -> dict[str, Any]:
        old = before.get(kind, {}).get(key)
        return {"digest": digest, "rev": 1 if old is None else old["rev"] + (old["digest"] != digest)}
    claims = tuple(claims)
    for m in sorted({m for c in claims for m in c.modules()}):
        record["modules"][m] = revised("modules", m, module_digest(m))
    for n in sorted({n for c in claims for n in c.nodes()}):
        found = [(i, o[n]) for i, (o, _) in enumerate(seen) if n in o]
        kinds = [k for _, k in found]
        outcome = next((k for k in ("failed", "passed") if k in kinds), kinds[0] if kinds else "not run")
        row = revised("tests", n, test_digest(n, root)) | {"outcome": outcome}
        if outcome == "passed":
            row["run"] = next(i for i, k in found if k == "passed")
        record["tests"][n] = row
    return record


# ---------------------------------------------------------------------------------------------- text
def _reference(s: Source) -> str:
    r = REFERENCES[s.key]
    return f"{r.authors} ({r.year}), {s.read}" + (f": {s.used}" if s.used else "")


def claims_dict(run: Mapping[str, Any] | None = None, root: Path | None = None) -> dict[str, Any]:
    run = confirmed_run() if run is None else run
    rows = []
    for c in CLAIMS:
        s = claim_state(c, run, root)
        rows.append(asdict(c) | {"state": s.name, "label": label(s), "reasons": list(s.reasons)})
    return {"schema": 1, "runs": run["runs"], "claims": rows}


def render_claims(run: Mapping[str, Any] | None = None, root: Path | None = None) -> str:
    """``docs/vv_iddialar.md``: a table of the claims, then the chain of each."""
    run = confirmed_run() if run is None else run
    states = {c.id: claim_state(c, run, root) for c in CLAIMS}
    runs = "; ".join(", ".join(f"{k} {v}" for k, v in r.items()) for r in run["runs"]) or "yok"
    L = ["# Ana iddialar ve dayanakları (üretilmiş dosya; kaynak `src/toporlogy/configuration/claims.py`)", "",
         "Hiçbir iddiada \"doğrulandı\" alanı yoktur. Durum, zincirden, eldeki kodun özetinden ve son onaylı koşudan "
         "her seferinde "
         "yeniden türetilir: kod ya da test değiştiyse `stale`, bir halka eksikse ya da test geçmediyse "
         "`incomplete`, ikisi de yoksa "
         "`grounded`. Yalnız sonuncusu VERIFIED diye yazılır ve yalnız iddianın kapsamı içinde geçerlidir. Yeniden "
         "üretim: "
         "`python -m toporlogy.configuration.claims --write docs`.", "", f"Son onaylı koşu: {runs}.", "",
         "| İddia | Durum | Ölçülen | Kanıtın türü |", "|:---|:---|:---|:---|"]
    for c in CLAIMS:
        kinds = ", ".join(dict.fromkeys(e.kind for e in c.evidence))
        numbers = "; ".join(e.number for e in c.evidence)
        L.append(f"| [`{c.id}`](#{c.id}) | {label(states[c.id])} | {numbers} | {kinds} |")
    for c in CLAIMS:
        s = states[c.id]
        L += ["", f"## {c.id}", "", c.statement, "", f"**{label(s)}** (`{s.name}`)" + ("" if not s.reasons else ": "
              + "; ".join(s.reasons)), "", f"- **Denklem:** {c.equation} (`{c.written_in}`)",
              "- **Kaynak:** " + ("; ".join(_reference(x) for x in c.sources) or
                                  "gösterilmedi; denklem kayıtta yazılı, birincil metin okunmadı"),
              "- **Kabuller:** " + "; ".join(c.assumptions), "- **Kod:** " + ", ".join(f"`{x}`" for x in c.code),
              f"- **Gösterildiği yer:** {c.scope}", f"- **Göstermediği:** {c.not_shown}", "",
              "| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |", "|:---|:---|:---|---:|:---|"]
        for e in c.evidence:
            cases = f" ({len(e.cases)} durum)" if e.cases else ""
            L.append(f"| `{e.test.removeprefix(T)}`{cases} | {e.kind} | {e.shows} | {e.number} | `{e.record}` |")
    return "\n".join(L) + "\n"


def write_claims(folder: Path, run: Mapping[str, Any] | None = None, root: Path | None = None) -> list[Path]:
    md, js = folder / "vv_iddialar.md", folder / "vv_iddialar.json"
    md.write_text(render_claims(run, root), encoding="utf-8", newline="\n")
    text = json.dumps(claims_dict(run, root), indent=1, ensure_ascii=False) + "\n"
    js.write_text(text, encoding="utf-8", newline="\n")
    return [md, js]


def _main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tests", action="store_true", help="print the test functions of the claims, one per line")
    ap.add_argument("--confirm", nargs="+", metavar="JUNIT", help="reports of pytest --junitxml")
    ap.add_argument("--write", metavar="DIR", help="write vv_iddialar.md and .json")
    a = ap.parse_args(argv)
    root = repository()
    if a.tests:
        print("\n".join(dict.fromkeys(e.test for c in CLAIMS for e in c.evidence)))
    if a.confirm:
        if root is None:
            raise SystemExit("--confirm needs a checkout of the repository")
        record = confirm([Path(p) for p in a.confirm], root)
        CONFIRMED.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
        print(f"wrote {CONFIRMED}")
    if a.write:
        for p in write_claims(Path(a.write), root=root):
            print(f"wrote {p}")
    for c in CLAIMS:
        s = claim_state(c, root=root)
        print(f"{c.id:20s} {s.name:11s} " + "; ".join(s.reasons)[:200])
    return 0


if __name__ == "__main__":
    sys.exit(_main())
