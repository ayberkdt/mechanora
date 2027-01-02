"""The main claims of the library and what each one rests on: source, equation, assumptions, code, tests, number, scope.

No field of a claim says "verified". The state is worked out every time it is asked for:

* ``stale``: a module or a test of the claim is not the one of the last confirmed run;
* ``incomplete``: a link of the chain is missing, a gap is written down, or a test did not pass in that run;
* ``grounded``: neither. Only then :func:`label` says VERIFIED, and only inside the scope of the claim.

The confirmed run is the file ``claims_confirmed.json`` next to this module. It is written from reports of pytest, never
by hand, and it ships with the package: an installed copy whose code was changed answers NOT VERIFIED::

    pytest <the tests of the claims> --junitxml run.xml          # --tests prints them
    python -m toporlogy.configuration.claims --confirm run.xml [other.xml ...]
    python -m toporlogy.configuration.claims --write docs   # docs/vv_iddialar.md and .json, docs/varsayimlar.md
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
import tomllib
import xml.etree.ElementTree as ElementTree
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
from functools import cache
from pathlib import Path
from typing import Any

from toporlogy.configuration.assumptions import ASSUMPTIONS, OF_AN_ANALYSIS, assumption_text
from toporlogy.references import READING, REFERENCES

__all__ = ["CLAIMS", "CONFIRMED", "EVIDENCE_KINDS", "INDEPENDENT", "READING", "Claim", "ClaimState", "Evidence",
           "Source", "chain_defects", "claim_state", "claims_dict", "confirm", "confirmed_run", "label",
           "module_digest", "render_assumptions", "render_claims", "resting_on", "source_digest", "test_digest",
           "theories_resting_on",
           "write_claims"]

CONFIRMED = Path(__file__).with_name("claims_confirmed.json")
INDEPENDENT = ("analytic", "mms", "published", "external_solver", "gradient", "experimental")
EVIDENCE_KINDS = (*INDEPENDENT, "internal_oracle")
T = "tests/toporlogy/"
P = "docs/foundations/prereg/"


@dataclass(frozen=True)
class Source:
    """A reference of the library and what the claim takes from it. How much of it was read stands in the bibliography
    (:mod:`toporlogy.references`)."""

    key: str
    used: str = ""

    @property
    def read(self) -> str:
        return REFERENCES[self.key].read if self.key in REFERENCES else "no record"


@dataclass(frozen=True)
class Evidence:
    """A test (with its cases), what it compares, and the number that the record holds. ``study``: the test hands its
    raw numbers to YKN, which judges them again (``"order"``: the errors of a series of meshes; ``"effectivity"``:
    estimated and true errors). ``shares``: what a comparison with other code has in common with it, None if that is
    not written down."""

    test: str
    kind: str
    shows: str
    number: str
    record: str
    cases: tuple[str, ...] = ()
    study: str = ""
    shares: tuple[str, ...] | None = None

    def nodes(self) -> tuple[str, ...]:
        return tuple(f"{self.test}[{c}]" for c in self.cases) or (self.test,)


@dataclass(frozen=True)
class Claim:
    """One statement with its chain. ``written_in``: the file of the repository that states or derives the equation,
    ``assumptions``: names of :data:`~toporlogy.configuration.assumptions.ASSUMPTIONS`."""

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
        ("small_displacements", "linear_elastic", "nearly_regular_cells"),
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
        ("straight_before_it_buckles", "perfect_shape"),
        ("toporlogy.fem.buckling:LinearBuckling",),
        (Evidence(T + "test_buckling.py::test_euler_column_2d_converges", "analytic",
                  "critical load over Euler's load, eight elements across the section",
                  "1.007", "docs/literatur_2026-11-21.md"),
         Evidence(T + "test_buckling.py::test_euler_column_3d_h8im", "analytic",
                  "critical load over Euler's load, elements with incompatible modes", "0.9975", "README.md")),
        "slenderness 40 (2-D) and a square section (3-D), regular grids",
        "The eigenvalue is not the load at which a real part collapses: imperfections, plasticity and the path after "
        "buckling are not in it.",
        (Source("cook_2002"), Source("ferrari_sigmund_2019"))),
    Claim(
        "part_stability",
        "A part on a general mesh buckles at the factors of closed forms and of another finite element code with the "
        "same cells; pressures that turn with their faces and arms of loads beside the part are taken in.",
        "(K + G(held) + lambda G(case)) phi = 0, G = integral(grad phi sigma grad phi) - (change of the loads); "
        "(K + G) phi = omega^2 M phi",
        P + "FD_T05_stability.md",
        ("straight_before_it_buckles", "pressure_of_its_place"),
        ("toporlogy.fem.mesh.stability", "toporlogy.fem.buckling:largest_inverse_factors",
         "toporlogy.fem.mesh.history:follower_loads"),
        (Evidence(T + "test_stability.py::test_bk2_columns", "analytic",
                  "first factor of five kinds of columns over Euler's load with shear, worst difference", "0.19 %",
                  P + "FD_T05_stability.md", tuple(f"{ends}-{cell}" for cell in ("T6", "Q9") for ends in (
                      "free", "pinned", "both pinned", "guided", "sways"))),
         Evidence(T + "test_stability.py::test_bk5_a_ring_in_water", "analytic",
                  "ring under outer pressure: 3 E I/R^3 with turning and 4 E I/R^3 (R/R_o)^2 with straight pressure, "
                  "worst difference", "0.09 %", P + "FD_T05_stability.md", ("T6", "Q9")),
         Evidence(T + "test_stability.py::test_bk1_an_arm", "analytic",
                  "energy of a turn of a part with a force beside it, relative", "1e-13", P + "FD_T05_stability.md",
                  ("2-False", "2-True", "3-False", "3-True")),
         Evidence(T + "test_stability.py::test_bk10_the_same_cells_in_calculix", "external_solver",
                  "three factors under traction, weight and pressure against CalculiX, worst relative difference",
                  "3.3e-7", P + "FD_T05_stability.md", ("T3", "T6", "T4", "T10", "H8"),
                  shares=("the mesh file is written by this library",)),
         Evidence(T + "test_stability.py::test_bk9_the_tangent_of_a_history_says_the_same", "internal_oracle",
                  "negative eigenvalues of the tangent of a history with large displacements at 0.98 and 1.02 of the "
                  "factor", "0 and 1", P + "FD_T05_stability.md")),
        "columns, a plate, rings, a narrow beam that moves sideways, a turning strip; plane and space",
        "Not the load at which a real part collapses: it is crooked and yields. No flutter, no waves around a body of "
        "revolution, no other phase from sector to sector. CalculiX gives twice our factors for its plane cell of four "
        "nodes; a slab of the same cells agrees.",
        (Source("cook_2002"),)),
    Claim(
        "part_beyond_limit",
        "A part on a general mesh is followed over its limit load and down behind it: the points of the path are those "
        "of closed forms, and of another finite element code when the same displacement is given.",
        "f_int(u) - f_held - lambda f(u) = 0 with |du| = ds; limit load: d lambda / ds = 0",
        P + "FD_S04_beyond.md",
        ("one_load_factor", "at_rest_on_the_path"),
        ("toporlogy.fem.mesh.history:HistoryProblem", "toporlogy.fem.mesh.part_history:PartHistory",
         "toporlogy.solvers.continuation:arc_length"),
        (Evidence(T + "test_beyond.py::test_bl1_the_whole_path_of_an_arch", "analytic",
                  "load of a flat sine arch at 50 points of its path, worst difference over the limit load", "1.1 %",
                  P + "FD_S04_beyond.md"),
         Evidence(T + "test_beyond.py::test_bl2_a_bar_until_it_would_neck", "analytic",
                  "load of a bar of a metal with hardening, also beyond its largest load, worst relative difference",
                  "2.2e-12", P + "FD_S04_beyond.md"),
         Evidence(T + "test_beyond.py::test_bl4_a_balloon", "analytic",
                  "pressure of a rubber sphere to three times its size, worst difference over the largest pressure",
                  "0.9 %", P + "FD_S04_beyond.md"),
         Evidence(T + "test_beyond.py::test_bl5_an_ideal_metal_stands_still", "analytic",
                  "pressure of a tube of an ideal metal over (2/sqrt 3) sigma_y ln(b/a)", "0.99999",
                  P + "FD_S04_beyond.md", ("T6", "Q9")),
         Evidence(T + "test_beyond.py::test_bl3_the_same_displacement_in_calculix", "external_solver",
                  "arch under a force on a node, at and beyond its limit load, against CalculiX, worst relative "
                  "difference", "3.7e-7", P + "FD_S04_beyond.md", ("3-T6", "3-Q4", "6-T6", "6-Q4"),
                  shares=("the mesh file is written by this library",))),
        "arches, a bar, a tube, a rubber sphere; plane and space; dead loads and one pressure that follows",
        "Not which path a real part takes where two of them part: that is named and not followed. Nothing about the "
        "motion after a snap, and nothing about a shell beside a measured collapse load.",
        (Source("cook_2002"),)),
    Claim(
        "mean_stress",
        "Sharp corners of a part, where no stress is finite, are found from its cells, and the mean of the stress over "
        "a distance is that of the exact field there and at the edge of a hole.",
        "mean = integral(sigma dV) / V over |x - x0| < d; at a corner sigma ~ r^(q - 1) with sin(q w) = -q sin(w)",
        P + "FD_F02_notches.md",
        ("free_faces_at_the_corner", "one_material_within_the_distance"),
        ("toporlogy.fem.mesh.notches",),
        (Evidence(T + "test_notches.py::test_nt3_a_hole", "analytic",
                  "means over 0.1, 0.3 and 1 radius at the edge of a hole, three measures, worst difference",
                  "0.17 %", P + "FD_F02_notches.md", ("T6-24", "Q9-16")),
         Evidence(T + "test_notches.py::test_nt4_a_sharp_corner", "analytic",
                  "means over 0.5, 0.1 and 0.02 at a corner of 270 degrees, worst difference", "0.54 %",
                  P + "FD_F02_notches.md"),
         Evidence(T + "test_notches.py::test_nt4_the_largest_stress_of_the_mesh", "analytic",
                  "growth of the largest stress when the cells are half as large; 1.371 predicted", "1.378",
                  P + "FD_F02_notches.md"),
         Evidence(T + "test_notches.py::test_nt6_bending", "analytic",
                  "mean over a half disc and a half ball at the surface of a bent bar, worst difference", "0.26 %",
                  P + "FD_F02_notches.md", ("T6-0.25", "T6-0.4", "T10-0.3", "T10-0.5")),
         Evidence(T + "test_held_edges.py::test_he2_the_stress_grows_with_the_mesh", "analytic",
                  "growth of the largest stress at the end of a clamped face, cells halved; 1.2216 predicted", "1.2238",
                  P + "FD_T01_held_edges.md", ("strain",))),
        "a round hole, corners of 270 degrees, ends of clamped faces, bending; plane, and one linear field in space",
        "Not which distance belongs to a material or a kind of failure: the user gives it. Corners between two "
        "materials, edges of a contact and single forces are not found.",
        (Source("cook_2002"),)),
    Claim(
        "history_newton",
        "The step of the nonlinear history solver reaches equilibrium with a consistent tangent, and the state it "
        "finds does not depend on the start of the iteration.",
        "r(u) = f_int(u, state) - f = 0, K = dr/du; correction K du = -r with a line search on the residual",
        P + "SE3_history_newton.md",
        ("quasi_static", "consistent_tangent"),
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
        ("pattern_of_a_mesh", "pivots_inside_a_block"),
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
        (Source("george_1973", "idea of the ordering"),)),
    Claim(
        "chaboche_update",
        "The implicit update of the Chaboche law solves the backward Euler equations of the law and returns their "
        "derivative.",
        "X_i' = 2/3 C_i e_p' - gamma_i X_i p', R = Q (1 - exp(-b p)), |s - X|_vM = sigma_y + R",
        P + "ASM_C1C2_cyclic_hill.md",
        ("small_strains", "textbook_hardening", "constant_temperature"),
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
        "No comparison with cyclic tests of a metal: ratcheting and mean-stress relaxation are not validated.",
        (Source("chaboche_1989", "form of the law"), Source("armstrong_frederick_1966", "recovery term"))),
    Claim(
        "finite_j2",
        "The finite-strain J2 update satisfies the multiplicative flow equations with the exponential map, keeps "
        "plastic volume and turns with the body.",
        "F = F_e F_p, tau = dW/d(ln V_e), F_p(n+1) = exp(dp N) F_p(n), |dev tau|_vM = sigma_y(p)",
        P + "ASM_F1_finite_j2.md",
        ("hencky_energy", "no_plastic_spin", "isotropic_hardening"),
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
                  "stress of the turned body, relative", "1.6e-12", P + "ASM_F1_finite_j2.md"),
         Evidence(T + "test_state_transfer.py::test_lp1_a_neck_in_calculix", "external_solver",
                  "width of the neck of a strip over its first width at a plastic strain of 1.15; 0.4933 in CalculiX",
                  "0.4905", P + "FD_M05_large_plasticity_and_transfer.md"),
         Evidence(T + "test_state_transfer.py::test_lp2_a_rotation_on_top", "internal_oracle",
                  "stress of a stretched and sheared block with a rotation of 143 degrees on top, relative", "7.0e-12",
                  P + "FD_M05_large_plasticity_and_transfer.md", ("1.5707963267948966", "2.5"))),
        "material point, homogeneous patches and a neck in plane strain, linear and Voce hardening",
        "No published finite-strain benchmark, no kinematic hardening, no comparison with tests.",
        (Source("simo_1992", "form of the update"), Source("simo_hughes_1998", "form of the update"))),
    Claim(
        "ellipticity_limits",
        "The stretch at which a hyperelastic law loses strong ellipticity is found where the closed forms put it.",
        "min over |m| = |n| = 1 of (m x n) : dP/dF : (m x n) = 0; Ogden terms are polyconvex for alpha >= 3/2 or "
        "alpha <= -3",
        P + "SB2_validity.md",
        ("smooth_energy", "seven_deformations"),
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
        (Source("hartmann_neff_2003", "Lemmas 2.2 and 2.4 as excerpts"),
         Source("ball_1977", "as cited in arXiv 2612.12827"))),
    Claim(
        "phase_field_energy",
        "The phase-field model of a crack dissipates the given fracture energy, and its residuals and tangents are "
        "derivatives of one energy.",
        "integral(g(d) psi+ + psi- + Gc / c_w (w(d) / l + l |grad d|^2)), AT1: w = d, c_w = 8/3; AT2: w = d^2, c_w = 2",
        P + "ASM_P1_phase_field.md",
        ("small_strains", "linear_elastic", "spectral_split", "no_healing"),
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
        "No structural benchmark: neither a crack path nor a peak load of a notched part was compared with anything.",
        (Source("miehe_2010", "split of the energy"),)),
    Claim(
        "delamination_dcb",
        "A cohesive layer reproduces linear elastic fracture mechanics while a delamination grows in a double "
        "cantilever beam.",
        "traction = (1 - d) K jump, area under the curve = G_Ic; load from G(a) = G_Ic",
        P + "ASM_Z3c_dcb_separation.md",
        ("pure_opening", "plane_strain", "crack_in_its_layer", "bilinear_law"),
        ("toporlogy.fem.mesh.delamination", "toporlogy.fem.mesh.interface", "toporlogy.core.cohesive:CohesiveLaw"),
        (Evidence(T + "test_dcb_separation.py::test_DCL03_propagation_against_lefm", "analytic",
                  "load against LEFM while the crack grows by 11 mm, worst relative difference", "2.22e-3",
                  P + "ASM_Z3c_dcb_separation.md"),
         Evidence(T + "test_dcb_separation.py::test_DCL04_energy_with_exact_dissipation", "analytic",
                  "work, stored energy and dissipation, relative imbalance",
                  "2.97e-5", P + "ASM_Z3c_dcb_separation.md")),
        "one specimen, medium mesh",
        "No comparison with a tested specimen. The order of the peak loads under refinement is not settled (DCL05).",
        (Source("alfano_crisfield_2001", "form of the law"),)),
    Claim(
        "open_hole_strength",
        "A straight cohesive crack with the fibre-breaking energy of the plies predicts the tensile strength of a "
        "second IM7/8552 laminate with holes of 6 to 25 mm to about 1 % of the mean of the tests, with no number "
        "adjusted.",
        "elastic strip, traction on the crack line falls linearly from the strength without a hole to zero; area = "
        "sum over plies of t_k cos(angle_k) G_fibre / h",
        P + "SB5_measured_data.md",
        ("one_flat_crack", "strength_of_the_same_laminate", "energy_by_the_cosine"),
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
        (Source("camanho_2007", "Tables 1, 2, 3, 5, 7, 8 and Section 2.2"),
         Source("wisnom_2010", "Table 1, one row, and the description of the tests"))),
    Claim(
        "notched_laminate",
        "The tensile strength of a second IM7/8552 laminate with holes of 3 to 25 mm follows from the stiffness, the "
        "strengths and the fracture energies of its plies to within 8 % of the mean of the tests, with no number "
        "adjusted.",
        "m(r) = exp(A (1 - r)) / r for four damage modes of every ply, A = 2 l X^2 / (2 E G - l X^2): the energy G per "
        "crack area does not depend on the band l; height of the band X_t t / (2 S_L)",
        P + "SD3_ply_damage.md",
        ("plies_stay_together", "crack_along_the_cells", "height_of_the_band"),
        ("toporlogy.core.ply_damage:LaminateDamage", "toporlogy.fem.mesh.laminate_damage:NotchedLaminate"),
        (Evidence(T + "test_ply_damage.py::test_pd10_a_second_laminate_and_laboratory", "experimental",
                  "strength with holes of 3.175 to 25.4 mm, blind, largest difference to the mean of the tests in per "
                  "cent (slow test)", "+7.9", P + "SD3_ply_damage.md"),
         Evidence(T + "test_ply_damage.py::test_pd7_a_laminate_without_a_hole", "experimental",
                  "strength of the first laminate without a hole, difference to the test in per cent", "+3.4 %",
                  P + "SD3_ply_damage.md"),
         Evidence(T + "test_ply_damage.py::test_pd1_energy_per_crack_area_does_not_depend_on_the_band", "analytic",
                  "energy per crack area for five bands, largest difference in per cent", "+0.4 %",
                  P + "SD3_ply_damage.md", ("fibre_tension", "fibre_compression", "matrix_tension",
                                            "matrix_compression", "shear"))),
        "laminates of plies of 0.13 mm in tension",
        "On the first laminate two of five holes miss the registered limit of 10 % (+14.5 % at 2 mm, +10.2 % at 8 mm). "
        "Thick blocks of plies and delamination around the hole were not compared with tests.",
        (Source("camanho_2007", "Tables 1, 2, 3, 5, 7, 8 and Section 2.2"),
         Source("wisnom_2010", "Table 1, one row, and the description of the tests"))),
    Claim(
        "delamination_mixed_mode",
        "With the toughness of the present mode ratio, a cohesive layer follows fracture mechanics while a "
        "delamination grows in mixed-mode bending.",
        "damage from the largest value of a threshold function of the present separation and mode ratio; toughness "
        "after Benzeggagh and Kenane",
        P + "SD4_cohesive_mode_history.md",
        ("plane_strain", "crack_in_its_layer", "bilinear_law"),
        ("toporlogy.core.cohesive:CohesiveLaw", "toporlogy.fem.mesh.interface",
         "toporlogy.fem.mesh.crack_closure"),
        (Evidence(T + "test_cohesive_mode_history.py::test_cm6_mixed_mode_bending_follows_fracture_mechanics",
                  "analytic", "load of propagation on the coarse mesh against fracture mechanics, largest difference "
                  "in per cent", "−4.0", P + "SD4_cohesive_mode_history.md"),
         Evidence(T + "test_cohesive_mode_history.py::test_cm5b_energy_of_a_full_separation_by_quadrature", "analytic",
                  "energy of a separation through several mode ratios, in J/m2 (quadrature: 702.65)", "702.63",
                  P + "SD4_cohesive_mode_history.md"),
         Evidence(T + "test_cohesive_mode_history.py::test_cm9a_crack_closure_against_the_compliance", "analytic",
                  "energy release rate from the closure of the crack against the compliance", "5e-4",
                  P + "SD4_cohesive_mode_history.md",
                  ("Q9-dcb-None", "Q9-enf-None", "Q9-mmb-0.45", "Q9-mmb-0.8", "Q4-dcb-None", "Q4-enf-None",
                   "Q4-mmb-0.45", "Q4-mmb-0.8"))),
        "one specimen at mode ratios of 0.35 to 0.80 (finer meshes and the other ratios are slow tests)",
        "No comparison with a tested specimen. The older rule, which keeps the toughness of the first damage, is still "
        "the default and was 54 % off in this test.",
        (Source("turon_2006", "form of the threshold"),
         Source("krueger_2004", "closure formulas"))),
    Claim(
        "laminated_shell",
        "The layered shell converges to the closed forms of laminated plates, gives the stresses of published "
        "benchmarks, and has the frequencies and buckling loads of another team's element.",
        "first-order shear theory; transverse shear strain interpolated from the middles of the edges; stresses "
        "between the plies from equilibrium, shear stiffness from their energy",
        P + "SD1_laminated_shell.md",
        ("linear_elastic", "small_displacements", "straight_normals"),
        ("toporlogy.fem.laminated_shell:LaminatedShell", "toporlogy.core.laminate_section:LaminateSection"),
        (Evidence(T + "test_laminated_shell.py::test_ls4_simply_supported_laminates", "analytic",
                  "deflection of simply supported plates, 32 x 32 elements, largest difference in per cent", "0.08 %",
                  P + "SD1_laminated_shell.md",
                  tuple(f"{a}-{s}" for a in ("[0, 90, 90, 0]", "[0, 90]", "[45, -45]", "[30, -30, 30, -30]")
                        for s in ("5", "10", "100", "1000.0", "100000.0"))),
         Evidence(T + "test_laminated_shell.py::test_ls10a_nafems_laminated_strip", "published",
                  "NAFEMS R0031/1, bending stress (target 683.9 MPa)", "682 MPa", P + "SD1_laminated_shell.md"),
         Evidence(T + "test_laminated_shell.py::test_ls10b_nafems_sandwich", "published",
                  "NAFEMS R0031/3, deflection (target 0.123 in)", "0.1222 in", P + "SD1_laminated_shell.md"),
         Evidence(T + "test_shell_crosscheck.py::test_ls12_same_answers_as_an_independent_code", "external_solver",
                  "buckling factors against recorded results of pyfe3d with the same shear stiffness, largest "
                  "difference in per cent", "0.03 %", P + "SD1_laminated_shell.md", ("panel", "skew", "shear")),
         Evidence(T + "test_laminated_shell.py::test_ls13_derivatives_in_angles_thicknesses_factors_and_loads",
                  "gradient", "derivatives by angles, thicknesses and loads against differences", "1.1e-8",
                  P + "SD1_laminated_shell.md")),
        "flat plates and curved shells, length over thickness 5 to 1000 for stresses, linear analysis",
        "No comparison with a tested panel. Interlaminar stresses are 4 to 7 % off on strongly distorted meshes. "
        "Buckling modes whose loads are 2 % apart change places on coarse meshes, so their number does not name them.",
        (Source("ko_lee_bathe_2017", "membrane strains of distorted elements"),
         Source("pagano_1970", "values quoted by others"),
         Source("krysl_2022", "limits of the classic shell problems"))),
    Claim(
        "stacking_search",
        "The search over stacking sequences ends with the best sequence of its set and a bound that shows it.",
        "the lowest factor of buckling and the lowest squared frequency are concave in the stiffness, and the "
        "stiffness is linear in the choice of the plies: every linear cut bounds all sequences",
        P + "SD6_laminate_optimization.md",
        ("lowest_eigenvalue_decides", "equal_plies"),
        ("toporlogy.optimization.stacking", "toporlogy.core.lamination", "toporlogy.optimization.whole_plies"),
        (Evidence(T + "test_laminate_optimization.py::test_lo3_the_best_of_43_million_sequences", "published",
                  "buckling factor of the 64-ply problem (printed: 242 823.1)", "242 823.101",
                  P + "SD6_laminate_optimization.md", ("1.0-242823.1", "2.0-695781.3")),
         Evidence(T + "test_laminate_optimization.py::test_lo4_rules_against_all_65536_sequences", "internal_oracle",
                  "best factor under five sets of rules against all 65 536 sequences, relative", "2e-16",
                  P + "SD6_laminate_optimization.md", ("free", "balanced", "workshop", "runs", "shares")),
         Evidence(T + "test_laminate_optimization.py::test_lo5_finite_elements_against_all_sequences",
                  "internal_oracle", "finite element checks until the best of 186 sequences is proven", "4",
                  P + "SD6_laminate_optimization.md"),
         Evidence(T + "test_whole_plies.py::test_wp2_against_every_sequence", "internal_oracle",
                  "lightest sandwich for all limits of a study against 252 laminates on two meshes: sequences computed "
                  "until it is proven", "17", P + "SD10_whole_plies.md")),
        "symmetric laminates of one zone, within the discrete model that is searched",
        "Strength has no cut: a sequence can only be rejected after it was computed. No plies that end inside the "
        "part. The bound says nothing about continuous thicknesses or steered fibres.",
        (Source("leriche_haftka_1993", "origin of the 64-ply problem"),)),
    Claim(
        "delamination_growth",
        "The energy that a thin delamination releases under compression stays below a bound that is the same for every "
        "size and shape.",
        "released energy per area <= R = max over E >= 0 of (-N : E - 1/2 E : A : E); front of a straight blister: "
        "G <= 4/3 R",
        P + "SD7b_composite_panel.md",
        ("rigid_base", "linear_elastic", "loaded_once"),
        ("toporlogy.core.sublaminate",),
        (Evidence(T + "test_sublaminate.py::test_dg1_exact_sizes", "analytic",
                  "size that opens: circle and mapped ellipse against exact solutions, relative", "7e-12",
                  P + "SD7b_composite_panel.md"),
         Evidence(T + "test_sublaminate.py::test_dg3_straight_blister", "analytic",
                  "largest energy release rate of a straight blister over R (theory: 4/3)", "1.3329",
                  P + "SD7b_composite_panel.md"),
         Evidence(T + "test_sublaminate.py::test_dg4_released_energy_against_a_direct_maximum", "internal_oracle",
                  "closed form of R against a direct maximisation, relative", "2.5e-9", P + "SD7b_composite_panel.md"),
         Evidence(T + "test_sublaminate.py::test_dg5_round_blister_far_beyond_buckling", "analytic",
                  "share of R that a round blister releases at 1000 times its buckling load, von Karman's equations",
                  "0.96", P + "SD7b_composite_panel.md")),
        "delaminations under the outer plies of a flat laminate or face, in compression",
        "For shapes other than the straight one, 4/3 R as a limit for the growth at the front is an estimate. No "
        "growth in shear under plies that stay flat, no repeated loads, no comparison with tests."),
    Claim(
        "imperfect_panel",
        "A shell that is not perfectly flat is followed under a growing load to the first limit of its plies, faces or "
        "core, or to the load at which it jumps.",
        "nodes moved along a buckling mode; strains with the quadratic terms of the slopes; at every step no negative "
        "eigenvalue of the tangent at the new state and half way to it",
        P + "SD11_imperfect_panel.md",
        ("moderate_rotations", "linear_elastic", "one_shape_of_imperfection"),
        ("toporlogy.optimization.imperfect_panel", "toporlogy.fem.shell_nonlinear"),
        (Evidence(T + "test_imperfect_panel.py::test_ip1_crooked_column", "analytic",
                  "load at which a crooked column reaches its strength against the formula of Ayrton, Perry and "
                  "Robertson, largest difference in per cent", "−0.40 %", P + "SD11_imperfect_panel.md",
                  ("200.0-60.0-0.2", "60.0-100.0-0.1", "60.0-300.0-0.5")),
         Evidence(T + "test_imperfect_panel.py::test_ip5_an_arch_that_jumps", "analytic",
                  "load at which an arch tips over sideways, over the closed form", "0.989",
                  P + "SD11_imperfect_panel.md"),
         Evidence(T + "test_imperfect_panel.py::test_ip2_the_panel_by_two_codes", "internal_oracle",
                  "indices of plies and wrinkling along the path against a second code, relative", "4.4e-8",
                  P + "SD11_imperfect_panel.md"),
         Evidence(T + "test_cylinder.py::test_cy2_koiters_cylinder", "analytic",
                  "load at which a cylinder with an axisymmetric imperfection tips over against Galerkin's formula "
                  "with one wave, largest difference in per cent", "+1.7 %", P + "SD12_cylinder.md",
                  ("8-0.3-0.01", "8-0.3-0.1", "10-0.25-0.03", "6-0.3-0.15"))),
        "strips, an arch, a sandwich panel and a quarter of a cylinder; dead loads",
        "No comparison with a tested panel, and no measured imperfection. The panel example reaches its first limit at "
        "1.60 times the load, where the bifurcation factor is 3.06.",
        (Source("southwell_1932", "idea of the growing deflection"),)),
    Claim(
        "base_motion",
        "A few modes and the static answer of the others give the motion of a structure on moving supports as all "
        "modes do, for harmonic, random and transient motion.",
        "u(w) = sum of Gamma_i phi_i h_i(w) a + (static answer of the modes left out) a",
        P + "SD9_base_motion.md",
        ("linear_vibration", "supports_move_alike", "one_damping_for_all_modes"),
        ("toporlogy.fem.base_motion:BaseMotion", "toporlogy.core.shock"),
        (Evidence(T + "test_base_motion.py::test_bm1_spectrum_of_two_pulses", "analytic",
                  "shock spectrum of a half sine after the pulse against the closed form, largest difference in per "
                  "cent", "0.081 %", P + "SD9_base_motion.md"),
         Evidence(T + "test_base_motion.py::test_bm5_frequency_response_with_few_modes", "internal_oracle",
                  "six modes and the rest against the solution of the whole system up to 1.6 times the first "
                  "frequency, largest difference in per cent", "0.35 %", P + "SD9_base_motion.md"),
         Evidence(T + "test_base_motion.py::test_bm7_shock_of_the_panel", "internal_oracle",
                  "largest acceleration in a shock of 2 ms, eight modes and the rest against all, in per cent",
                  "−0.017 %", P + "SD9_base_motion.md", ("0.011", "0.002"))),
        "a panel with a lumped mass, shocks of 2 and 11 ms, frequencies up to half of the last mode taken",
        "No other program and no vibration test was compared. Damping is an input."),
    Claim(
        "larc04",
        "The LaRC04 criteria with linear shear are those of the source: uniaxial strengths, fracture plane and kink "
        "band.",
        "six expressions of Table 6; fracture plane from the maximum of the Mohr-Coulomb index over the angle",
        P + "ASM_K1c_larc04.md",
        ("linear_shear", "transversely_isotropic_ply"),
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
        (Source("pinho_davila_2005", "Sections 3.1 to 4.2, Appendix, Table 6"),)),
    Claim(
        "creep_gradient",
        "The gradient of a compliance after creep includes the history of the creep strain.",
        "dJ/dx of J(u(T)) with e_c' = A (q / s0)^n N integrated by backward Euler, by differentiating every step",
        P + "CO_creep_topology.md",
        ("secondary_creep", "constant_temperature", "density_scales_creep"),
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
        ("small_strains", "quasi_static", "consistent_tangent", "away_from_switches"),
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
         Evidence(T + "test_adjoint_of_parts.py::test_aj2_parts_that_yield", "gradient",
                  "yield stress, hardening and load of four parts with ties, points, springs, oblique supports and "
                  "heat against differences, worst relative", "3.2e-9", P + "FD_S07_adjoint_of_parts.md",
                  ("oblique", "ring", "tied", "warm")),
         Evidence(T + "test_history_adjoint.py::test_ha8_a_forgotten_history_is_seen", "gradient",
                  "negative control: gradient without the history, relative error", "1.3",
                  P + "SC2_history_adjoint.md")),
        "J2, Chaboche, Drucker-Prager, viscoelastic and creep laws on Q4, T6 and H8 meshes, up to twelve steps with a "
        "load that turns",
        "No adjoint of another program was compared, and no finite strain. Where a point yields in one design and not "
        "in its neighbour the order of two shows only for small steps (one of eight series)."),
    Claim(
        "mesh_responses",
        "Stress of any criterion, linear buckling with a held load and natural frequencies on a general mesh have the "
        "values of the regular grid code, the loads of beam theory and exact gradients.",
        "f = sigma^T P sigma + q^T sigma; (K + K_s(preload) - lambda G) phi = 0; (K - omega^2 M) phi = 0; derivatives "
        "of the eigenvalues by the Rayleigh quotient",
        P + "SC3_mesh_responses.md",
        ("linear_elastic", "whole_clusters"),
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
        ("small_strains", "jump_large_enough"),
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
    Claim(
        "mass_and_axes",
        "Mass, centre, inertia and principal axes of closed surfaces, meshes and designs are those of closed forms, "
        "also for a body far from the origin.",
        "m = integral(rho); c = integral(rho x)/m; J = integral(rho (|r|^2 1 - r r^T)), r = x - c; J = R diag(I) R^T",
        P + "DY1_mass_distribution.md",
        ("constant_density", "closed_flat_surface"),
        ("toporlogy.core.mass_properties", "toporlogy.optimization.mass_responses"),
        (Evidence(T + "test_mass_distribution.py::test_dm1_polyhedra_in_closed_form", "analytic",
                  "volume, centre and inertia of polyhedra, worst relative difference", "1.1e-15",
                  P + "DY1_mass_distribution.md"),
         Evidence(T + "test_mass_distribution.py::test_dm2_a_body_far_from_the_origin", "analytic",
                  "inertia of a closed surface a million sizes from the origin, relative", "1.3e-11",
                  P + "DY1_mass_distribution.md"),
         Evidence(T + "test_mass_distribution.py::test_dm7_cells_against_their_boundary", "internal_oracle",
                  "moments of cells against integrals over their boundary, worst relative", "3.9e-15",
                  P + "DY1_mass_distribution.md", ("T3", "T6", "Q4", "Q9", "T4", "T10", "H8")),
         Evidence(T + "test_mass_distribution.py::test_dm6_derivatives_of_moments_and_axes", "gradient",
                  "derivatives of the principal axes against differences", "6.1e-9", P + "DY1_mass_distribution.md")),
        "polyhedra, point masses, seven element types, designs on grids and meshes",
        "The mass of a made part: weighing is not replaced. Products of inertia of thin coatings, liquids that move."),
    Claim(
        "free_rotation",
        "The free rotation of a rigid body is given in closed form, and the splitting integrators keep its momentum "
        "in space for any number of steps.",
        "J dw/dt + w x J w = 0, dR/dt = R skew(w); elliptic functions; Montgomery's angle after one period",
        P + "DY2_rigid_motion.md",
        ("rigid_body", "torque_known"),
        ("toporlogy.core.rigid_motion",),
        (Evidence(T + "test_rigid_motion.py::test_dr1_free_motion_in_closed_form", "external_solver",
                  "attitude and rates against DOP853 of SciPy, eight motions, worst difference", "4.3e-10",
                  P + "DY2_rigid_motion.md", ("about the largest", "about the smallest", "backwards",
                                              "close to the separatrix", "oblate", "prolate", "almost steady",
                                              "slender")),
         Evidence(T + "test_rigid_motion.py::test_dr3_montgomery_angle", "analytic",
                  "turning after one period of the motion against the solid angle and the energy, rad", "5e-15",
                  P + "DY2_rigid_motion.md", ("about the largest", "about the smallest", "backwards")),
         Evidence(T + "test_rigid_motion.py::test_dr4_integrators_order_and_constants", "analytic",
                  "change of the momentum in space after 20 000 steps, relative", "4.9e-14",
                  P + "DY2_rigid_motion.md")),
        "bodies with three different and with two equal moments, both senses of the spin",
        "Next to the separatrix the registered limit was missed: the time there cannot be resolved better than the "
        "data. No measured motion was compared."),
    Claim(
        "momentum_of_flexible_bodies",
        "A meshed body has the mass, momentum and angular momentum of the continuum, its elastic motions carry none, "
        "and a free body under loads is solved without supports.",
        "u = R a + v with R^T M v = 0; (K, M R; R^T M, 0)(v, a) = (f, ...); inertia relief f - M R (R^T M R)^-1 R^T f",
        P + "DY3_body_motion.md",
        ("elastic_in_the_axes_of_the_body", "consistent_mass"),
        ("toporlogy.fem.body_motion", "toporlogy.fem.free_body", "toporlogy.fem.base_motion"),
        (Evidence(T + "test_body_motion.py::test_dt2_momentum_in_large_motion", "analytic",
                  "momentum and angular momentum of a body in large motion, worst relative", "1.6e-14",
                  P + "DY3_body_motion.md", ("2", "3")),
         Evidence(T + "test_body_motion.py::test_dt7_bar_and_beam_in_closed_form", "analytic",
                  "compliance of a free beam that is pushed across at one end against beam theory", "−0.095 %",
                  P + "DY3_body_motion.md"),
         Evidence(T + "test_body_motion.py::test_dt6_free_body_against_the_bordered_system", "internal_oracle",
                  "displacements against the bordered system, worst relative", "8.6e-14", P + "DY3_body_motion.md",
                  ("2", "3")),
         Evidence(T + "test_body_motion.py::test_dt10_the_mass_next_to_the_supports", "analytic",
                  "effective mass of the first bending mode of a cantilever against beam theory", "−0.018 %",
                  P + "DY3_body_motion.md")),
        "grids, seven elements of meshes, flat shells; small deformations on a large motion",
        "Large deformations together with a large rotation. The effective mass of grid models was wrong before this "
        "work (+1.68 % on the coarsest mesh)."),
    Claim(
        "counted_modes",
        "No natural mode below a frequency is missed, repeated ones included, and every computed eigenvalue comes "
        "with a bound that holds.",
        "number of negative pivots of K - s M = number of eigenvalues below s; |lambda - theta| <= rho^2/(g - rho)",
        P + "DY4_eigen_count.md",
        ("symmetric_positive", "shift_beside_the_spectrum"),
        ("toporlogy.solvers.eigen_count", "toporlogy.fem.modal_analysis"),
        (Evidence(T + "test_eigen_count.py::test_de1_counts", "external_solver",
                  "counts at 730 shifts against all eigenvalues from LAPACK", "no wrong count",
                  P + "DY4_eigen_count.md"),
         Evidence(T + "test_eigen_count.py::test_de6_bounds_hold", "external_solver",
                  "largest error of 1080 eigenvalues over its bound (0.948 in one problem of order two)", "0.21",
                  P + "DY4_eigen_count.md"),
         Evidence(T + "test_modal_analysis.py::test_da3_nafems_fv32", "published",
                  "six frequencies of the tapered membrane NAFEMS FV32, Q9, worst relative difference", "0.007 %",
                  P + "DY8_modal_analysis.md", ("Q9",))),
        "grids, meshes and shells of up to some ten thousand unknowns",
        "The frequencies of the continuum: the count is one of the discrete model. The target values of FV32 were read "
        "in the manual of another program, not in the NAFEMS report."),
    Claim(
        "largest_response_of_a_band",
        "The largest vibration in a band of frequencies is enclosed between two bounds, at resonances that no list of "
        "frequencies finds.",
        "H(w) = c^T (K(iw) - w^2 M)^-1 b; a bound of |H| over an interval from its poles; intervals are cut until the "
        "bounds meet",
        P + "DY12_resonance.md",
        ("linear_vibration", "modes_counted"),
        ("toporlogy.fem.resonance", "toporlogy.fem.frequency_response", "toporlogy.solvers.enclosure",
         "toporlogy.solvers.dynamic_stiffness"),
        (Evidence(T + "test_resonance.py::test_rs2_oscillators", "analytic",
                  "width of the enclosure of the peak of 40 oscillators, the closed form always inside", "9.8e-7",
                  P + "DY12_resonance.md"),
         Evidence(T + "test_resonance.py::test_rs4_a_sweep_misses_it", "internal_oracle",
                  "share of the largest value that a sweep of 1000 frequencies sees", "96 %",
                  P + "DY12_resonance.md"),
         Evidence(T + "test_frequency_response.py::test_fr1_two_masses", "analytic",
                  "frequency response functions of two masses, worst relative difference", "3.7e-15",
                  P + "DY11_frequency_response.md")),
        "viscous, structural and viscoelastic damping; displacement, velocity, acceleration, moving base",
        "Damping itself is an input. No measured frequency response was compared: a prediction for a published impact "
        "test is registered and not yet evaluated."),
    Claim(
        "design_for_a_band",
        "The design responses for a band of frequencies have exact derivatives, also where modes cross, and the design "
        "with the highest first frequency is not the one that vibrates least.",
        "value = (sum over the peaks of |H|^p)^(1/p); the peaks from a reduced model whose error is bounded",
        P + "DY14_band_design.md",
        ("linear_vibration", "peak_exists"),
        ("toporlogy.optimization.band", "toporlogy.solvers.reduced_response"),
        (Evidence(T + "test_band_design.py::test_bd1_peaks_and_their_derivatives", "gradient",
                  "six kinds of response against differences, worst relative", "1.5e-9", P + "DY14_band_design.md"),
         Evidence(T + "test_band_design.py::test_bd6_the_highest_frequency_is_not_the_best_design", "internal_oracle",
                  "largest tip acceleration of the design for the smallest peak; 46.5 for the highest frequency",
                  "0.232", P + "DY14_band_design.md"),
         Evidence(T + "test_reduced_response.py::test_ad1_the_bound_holds", "internal_oracle",
                  "error of the reduced model over its bound, at most", "0.22", P + "DY13_reduced_response.md")),
        "plane cantilevers on grids",
        "One example for the second half of the statement; it depends on the band. Local optima are not excluded."),
    Claim(
        "linear_transients",
        "The time integrators have the order, the damping and the stability limit of their theory, and keep the "
        "balance of energy.",
        "M a + C v + K u = f; generalised alpha, Newmark, central differences; G(rho) of one step in closed form",
        P + "DY15_transient.md",
        ("linear_vibration", "constant_step"),
        ("toporlogy.solvers.time_schemes", "toporlogy.fem.transient"),
        (Evidence(T + "test_transient_response.py::test_ti1_what_the_schemes_do", "analytic",
                  "one step against closed forms, worst difference", "3.3e-15", P + "DY15_transient.md"),
         Evidence(T + "test_transient_response.py::test_ti4_explicit", "analytic",
                  "wave in a bar at the stability limit after five reflections", "1.9e-15", P + "DY15_transient.md"),
         Evidence(T + "test_transient_response.py::test_ti3_energy_and_momentum", "analytic",
                  "work of the loads against the energy, relative", "7.7e-15", P + "DY15_transient.md")),
        "grids, meshes, shells; viscoelastic materials with internal variables",
        "Nonlinear motions, contact, plasticity. With its own choice of steps the integrator missed the registered "
        "limit (1.1 % where 0.5 % was asked for)."),
    Claim(
        "random_vibration_on_several_axes",
        "The stresses of a structure that is shaken along several axes at once, with spectra that belong together, "
        "have the covariance and the crossing rates of the exact process.",
        "S_u = H S_ff H^H; covariance = integral(Re S); rate of the largest von Mises stress as an integral over a "
        "sphere",
        P + "DY16_multi_axis_random.md",
        ("gaussian_and_stationary", "linear_vibration"),
        ("toporlogy.core.cross_spectra", "toporlogy.core.stress_peaks", "toporlogy.fem.multi_axis_random"),
        (Evidence(T + "test_multi_axis_random.py::test_rv3_white_noise_against_lyapunov", "analytic",
                  "covariance under white noise against the Lyapunov equation, worst relative", "1.1e-7",
                  P + "DY16_multi_axis_random.md"),
         Evidence(T + "test_multi_axis_random.py::test_rv6_von_mises_peaks_in_closed_form", "analytic",
                  "shares and crossing rates in closed form, worst difference", "2.6e-14",
                  P + "DY16_multi_axis_random.md"),
         Evidence(T + "test_multi_axis_random.py::test_rv7_against_histories_in_time", "internal_oracle",
                  "crossings counted in a history of 400 000 steps against the rate", "1.1 standard errors",
                  P + "DY16_multi_axis_random.md")),
        "forces, a base with three motions, supports that move apart",
        "Crossings that come in clusters at a narrow resonance; loads that are not Gaussian apart from the two "
        "corrections; a measured flight or test."),
    Claim(
        "rotating_structures",
        "Whirl frequencies, critical speeds and the onset of instability of turning meshes agree with rotor and beam "
        "theory, and no whirl frequency is missed.",
        "M x'' + (C + 2 W G) x' + (K + K_s(W^2) - W^2 M_c) x = f, W the rate; det = 0 at a critical speed",
        P + "DY17_rotating.md",
        ("constant_rate", "small_motion"),
        ("toporlogy.fem.rotating", "toporlogy.solvers.gyroscopic"),
        (Evidence(T + "test_rotating.py::test_ro5_a_disc_at_the_end_of_a_shaft", "analytic",
                  "whirl of an overhung disc against a rotor with two degrees of freedom, relative", "4.5e-7",
                  P + "DY17_rotating.md"),
         Evidence(T + "test_rotating.py::test_ro3_a_blade", "analytic",
                  "frequency of a turning beam over the one at rest against the theory with tension", "5.5e-5",
                  P + "DY17_rotating.md"),
         Evidence(T + "test_rotating.py::test_ro4_none_is_missing", "external_solver",
                  "counts against all eigenvalues from LAPACK", "0 wrong counts of 39", P + "DY17_rotating.md"),
         Evidence(T + "test_rotating.py::test_ro8_a_satellite_that_loses_energy", "analytic",
                  "rate at which a flexible body leaves the axis of its smallest moment against its losses", "3.9e-6",
                  P + "DY17_rotating.md")),
        "solids on grids and meshes; round and unround rotors; isotropic and orthotropic bearings; a free body",
        "Shells, fluid films, parts that turn at different rates, a measured rotor."),
    Claim(
        "vibration_with_large_amplitude",
        "Periodic motions of nonlinear structures are followed through folds with their stability, on small models "
        "whose cubic forces are those of the mesh without an approximation.",
        "M q'' + C q' + K q + f(q) = F(t), q a Fourier series; Floquet multipliers; f from 1/2 E(q):D:E(q) on the "
        "modes and their static derivatives",
        P + "DY18_nonlinear_vibration.md",
        ("large_rotations_small_strains", "periodic_loads"),
        ("toporlogy.solvers.periodic", "toporlogy.solvers.sudden_load", "toporlogy.fem.cubic_model"),
        (Evidence(T + "test_nonlinear_vibration.py::test_nv1_free_motions_against_the_elliptic_integral", "analytic",
                  "frequency of a hardening oscillator against the elliptic integral, 15 harmonics", "3.9e-12",
                  P + "DY18_nonlinear_vibration.md"),
         Evidence(T + "test_nonlinear_vibration.py::test_nv2_resonance_with_folds", "external_solver",
                  "states on a folded resonance curve against shooting with SciPy, worst difference", "7.9e-12",
                  P + "DY18_nonlinear_vibration.md"),
         Evidence(T + "test_nonlinear_vibration.py::test_nv6_a_beam_between_walls", "analytic",
                  "frequency over amplitude of a hinged beam against the elliptic integral", "9e-9",
                  P + "DY18_nonlinear_vibration.md")),
        "oscillators, plane solids as thin beams and arches",
        "Contact, plasticity, shells and plates; a measured backbone curve. With a softening spring 15 harmonics "
        "missed the registered 1e-9 and 21 met it."),
    Claim(
        "multiaxial_fatigue",
        "The critical plane and the equivalent amplitudes of stresses whose components are out of phase are found "
        "exactly, and a design can be made for a number of cycles.",
        "amplitude = radius of the smallest circle around the path of the shear stress; damage D = sum n/N = "
        "index^k",
        P + "DY19_fatigue.md",
        ("elastic_cycles", "proportional_blocks"),
        ("toporlogy.core.critical_plane", "toporlogy.core.spectral_fatigue", "toporlogy.optimization.fatigue"),
        (Evidence(T + "test_multiaxial_fatigue.py::test_fa2_criteria_in_closed_form", "analytic",
                  "four criteria in tension, torsion and out of phase, worst relative difference", "4e-16",
                  P + "DY19_fatigue.md"),
         Evidence(T + "test_multiaxial_fatigue.py::test_fa8_the_index_of_a_programme", "gradient",
                  "derivative of the index against differences", "2.0e-11", P + "DY19_fatigue.md"),
         Evidence(T + "test_multiaxial_fatigue.py::test_fa5_spectra_against_rainflow_counts", "internal_oracle",
                  "damage from the spectrum over the counted one, three spectra, exponents 3, 5 and 10", "0.96 to 1.16",
                  P + "DY19_fatigue.md")),
        "Findley, Crossland, Sines, Dang Van; Gaussian stresses with one or two peaks and a flat band",
        "Any measured life. The formulas for the damage of a wide band are fits to simulations: over nine spectra the "
        "default gave 0.86 to 1.25 times the counted damage for exponents up to 10, the two others down to 0.67.",
        (Source("findley_1959"), Source("crossland_1956"),
         Source("benasciutti_tovo_2006"))),
    Claim(
        "waves_in_periodic_structures",
        "The bands of a periodic cell are complete, and a gap between two of them is proven for all wave vectors, not "
        "only for those on the edges of the irreducible zone.",
        "T(phi)^H (K - w^2 M) T(phi) p = 0; w_n^2 < s and w_(n+1)^2 > s in a box of phases by first-order parts taken "
        "exactly and bounded second-order ones",
        P + "DY20_periodic_waves.md",
        ("linear_vibration", "no_losses", "discrete_cell"),
        ("toporlogy.fem.bloch", "toporlogy.solvers.hermitian_modes", "toporlogy.optimization.band_gap"),
        (Evidence(T + "test_periodic_waves.py::test_bw2_a_uniform_medium", "analytic",
                  "squares of the frequencies of a uniform cell against folded plane waves, plane and space", "2.7e-15",
                  P + "DY20_periodic_waves.md"),
         Evidence(T + "test_periodic_waves.py::test_bw7_waves_that_decay", "analytic",
                  "decay in layers against transfer matrices", "4.4e-13", P + "DY20_periodic_waves.md"),
         Evidence(T + "test_periodic_waves.py::test_bw6_a_gap_for_all_waves", "internal_oracle",
                  "proven width of a gap for which the edges of the zone promise 15.0 %", "0.04 to 1.24 %",
                  P + "DY20_periodic_waves.md"),
         Evidence(T + "test_periodic_waves.py::test_bw10_the_derivative_of_a_gap", "gradient",
                  "derivative of the design response against differences", "3.6e-9", P + "DY20_periodic_waves.md")),
        "square cells of 64 to 1024 elements in the plane, two materials or holes",
        "A measured gap. A proof in space takes thousands of solutions; one was made. The two cells for which the "
        "edges mislead were searched for.",
        (Source("bloch_1929"), Source("sigmund_jensen_2003"))),
    Claim(
        "gap_of_a_medium_of_pixels",
        "The gap between two bands of a periodic medium made of pixels is enclosed for the medium itself, not for a "
        "mesh of it, and for all wave vectors.",
        "Z(moments of u) <= a(u, u) - s b(u, u) on every pixel: no more waves below sqrt(s) than negative eigenvalues "
        "of the sum of the Z; conforming elements count from the other side",
        "research/01_certified_band_gaps/THEORY.md",
        ("linear_vibration", "no_losses", "constant_in_every_pixel"),
        ("toporlogy.fem.pixel_medium", "toporlogy.solvers.phase_cover"),
        (Evidence(T + "test_medium_bands.py::test_mb1_the_inequality_holds_for_every_function_on_a_pixel",
                  "internal_oracle", "least eigenvalue of right side minus left side over a fine space on six pixels",
                  "-2e-13", P + "RB1_medium_bands.md"),
         Evidence(T + "test_medium_bands.py::test_mb3_uniform_media", "analytic",
                  "plane waves in the plane and in space: largest distance of the lower bound with 8 pixels a side",
                  "2.7e-3", P + "RB1_medium_bands.md"),
         Evidence(T + "test_medium_bands.py::test_mb4_layered_media", "analytic",
                  "waves in layers: largest distance of the lower bound with 8 pixels", "3.5e-3",
                  P + "RB1_medium_bands.md"),
         Evidence(T + "test_medium_bands.py::test_pc1_random_pencils_against_a_search", "internal_oracle",
                  "proofs for random pencils against a search over all phases, all on the right side", "36",
                  P + "RB1_medium_bands.md"),
         Evidence(T + "test_medium_bands.py::test_pc6_the_example_of_hoang_plum_and_wieners", "published",
                  "third eigenvalue of the example proven in 2009, where 17.26 was computed", "17.2676",
                  P + "RB1_medium_bands.md")),
        "two materials or holes, square and skew cells, cells of up to 1024 pixels and 216 voxels",
        "Rounding errors beyond the margins: no interval arithmetic. Nothing about priority: a certified gap in three "
        "dimensions was published before (research/01_certified_band_gaps/PRIOR_ART.md). With corners the bounds "
        "close slowly.",
        (Source("hoang_plum_wieners_2009"), Source("carstensen_ern_puttkammer_2021"))),
    Claim(
        "cells_designed_where_the_gap_is_narrowest",
        "The design response for a band gap can be taken at the wave vectors where the bands of the present design "
        "come closest, and from bounds of the medium instead of its mesh; its derivatives agree with differences.",
        "gap(x) = min over phi, psi of 2(w_(n+1)(psi) - w_n(phi))/(w_(n+1)(psi) + w_n(phi)); its derivative is that at "
        "the minimisers (Danskin)",
        P + "RB2_critical_phases.md",
        ("linear_vibration", "no_losses", "extrema_seen_by_the_grid"),
        ("toporlogy.optimization.band_gap", "toporlogy.fem.pixel_medium", "toporlogy.solvers.phase_cover"),
        (Evidence(T + "test_critical_phases.py::test_cr2_derivatives", "gradient",
                  "derivative with phases looked for again and bounds of the medium against differences, worst",
                  "1.6e-5", P + "RB2_critical_phases.md", ("False", "True")),
         Evidence(T + "test_critical_phases.py::test_cr1_critical_phases_against_a_search", "internal_oracle",
                  "what the edges of the irreducible zone miss of an extremum, where critical phases miss 1e-6",
                  "3.9 %", P + "RB2_critical_phases.md"),
         Evidence(T + "test_critical_phases.py::test_cr3_the_value_with_bounds_is_a_bound", "internal_oracle",
                  "value with bounds for a cell whose medium has 0.041 to 0.054 and whose mesh has 0.0885", "0.0295",
                  P + "RB2_critical_phases.md")),
        "square cells of 8 x 8 to 16 x 16 pixels, two materials",
        "The search is a heuristic; the proof comes at the end (gap_of_a_medium_of_pixels). That such designs are "
        "better, and not only more honest, is a matter of statistics: research/01_certified_band_gaps/RESULTS.md, E4."),
    Claim(
        "response_of_a_part",
        "The natural frequencies of a part made of pixels and its largest response in a band of frequencies are "
        "enclosed for the part itself, not for a mesh of it.",
        "f_c'(K_c - s M_c)^-1 f_c <= sum f_j^2 / (l_j - s) <= f_b'(K_b - s M_b)^-1 f_b where both count the same "
        "frequencies below s; a whole band by a linear programme over the f_j^2",
        "research/02_certified_peaks/THEORY.md",
        ("linear_vibration", "one_damping_for_all_modes", "whole_sides_of_pixels"),
        ("toporlogy.fem.pixel_structure", "toporlogy.fem.pixel_response", "toporlogy.solvers.moment_bounds"),
        (Evidence(T + "test_pixel_structure.py::test_ps1_membranes_and_boxes_against_closed_forms", "analytic",
                  "order of the lower bound of six frequencies of a membrane held all round", "3.99",
                  P + "RB3_finite_parts.md"),
         Evidence(T + "test_pixel_structure.py::test_ps3_bands_without_a_resonance", "internal_oracle",
                  "bands without a natural frequency that were recognised, none wrong", "52 of 52",
                  P + "RB3_finite_parts.md"),
         Evidence(T + "test_part_response.py::test_pr4_peaks_of_the_rod", "analytic",
                  "exact peaks of a damped rod: the upper bound lies above them by at most", "1.9 %",
                  P + "RB4_part_response.md", ("damping0", "damping1", "damping2")),
         Evidence(T + "test_part_response.py::test_pr9_absolute_acceleration", "analytic",
                  "a rod on a moving base, with and without a scatter of the modulus: at most above", "1.8 %",
                  P + "RB5_parts_in_studies.md"),
         Evidence(T + "test_part_response.py::test_pr6_from_the_base_to_the_tip", "internal_oracle",
                  "first peak of a cantilever by 8 x 2 elements with 4 nodes, too low by", "11 %",
                  P + "RB4_part_response.md")),
        "rods, cantilevers, plates with holes, a sandwich, a bar in space; up to three resonances in a band",
        "Damping that differs between materials, carried masses, the motion of a single point. No measured response "
        "was compared. The literature was not searched for the two theorems."),
    Claim(
        "imperfection_sensitivity",
        "What an elastic structure carries beyond its critical load and with an imperfect shape follows from the exact "
        "third and fourth derivatives of its energy. The largest load of the whole solid comes with its derivatives "
        "by the design and by the shape.",
        "energy to degree four in the critical modes and the load; [K -f; c' 0](du/ds; dl/ds) = (0; 1); at dl/ds = 0: "
        "dl = phi' dr / phi' f",
        P + "DY21_imperfections.md",
        ("large_rotations_small_strains", "dead_loads", "stress_free_deviation"),
        ("toporlogy.fem.koiter", "toporlogy.fem.imperfect", "toporlogy.fem.cubic_model"),
        (Evidence(T + "test_imperfections.py::test_ko1_column_against_the_elastica", "analytic",
                  "critical load of a column over Euler's, extrapolated to thin columns, difference from one", "9.4e-7",
                  P + "DY21_imperfections.md"),
         Evidence(T + "test_imperfections.py::test_ko3_two_modes_together", "analytic",
                  "critical load of a triangular frame with a double mode over slope-deflection equations", "1.00003",
                  P + "DY21_imperfections.md"),
         Evidence(T + "test_imperfections.py::test_ko7_what_changes_the_largest_load", "gradient",
                  "largest load by width and by shape against differences, worst relative", "9.2e-9",
                  P + "DY21_imperfections.md"),
         Evidence(T + "test_imperfections.py::test_ko8_random_and_measured_shapes", "internal_oracle",
                  "20 random shapes: small energy against the whole solid, root mean square over the critical load",
                  "6.6e-4", P + "DY21_imperfections.md")),
        "plane columns, arches and frames of slenderness 16 to 100, a square column in space",
        "Shells, plasticity, residual stresses, a measured structure or shape. The first maximum of a path is not "
        "proven to be the lowest load, nor the worst deviation the worst of all."),
    Claim(
        "part_analysis",
        "A part on a general mesh, with supports, ties between meshes that do not fit, weight, pressure and "
        "temperature, has the displacements and reactions of another finite element code on the same mesh.",
        "K u = f with C u = d; tie: integral(m (u_a - u_b)) = 0 for dual multipliers m; f from faces, volume and "
        "D alpha dT",
        P + "GA4_boundary_conditions.md",
        ("linear_elastic", "small_displacements", "dead_loads"),
        ("toporlogy.fem.mesh.model:ElasticModel", "toporlogy.fem.mesh.mortar", "toporlogy.fem.mesh.files"),
        (Evidence(T + "test_mesh_model.py::test_bc11_calculix", "external_solver",
                  "displacements and reactions against CalculiX, irregular mesh of T10, worst relative difference",
                  "1e-5", P + "GA4_boundary_conditions.md",
                  shares=("the mesh file is written by this library",)),
         Evidence(T + "test_mesh_files.py::test_mf8_calculix_solves_our_file", "external_solver",
                  "displacements of T4, T10 and H8 against CalculiX, T10", "5.6e-8", P + "GA1_mesh_files.md",
                  ("T4", "T10", "H8"), shares=("the mesh file is written by this library",)),
         Evidence(T + "test_mesh_model.py::test_bc5_tie", "analytic",
                  "error of a constant stress through a tie of two meshes that do not fit, at most", "6e-14",
                  P + "GA4_boundary_conditions.md", ("T4", "T10", "H8")),
         Evidence(T + "test_mesh_model.py::test_bc1_tension_and_bending", "analytic",
                  "tension and bending by loads on the faces against the exact fields", "1e-9",
                  P + "GA4_boundary_conditions.md", ("T6", "Q9", "T10", "H8")),
         Evidence(T + "test_found_by_use.py::test_fu2_bond_over_part_of_a_face", "internal_oracle",
                  "energy of a tab bonded to the end of a plate against the same joint as one mesh, per cent, at most",
                  "0.96", P + "GA13_found_by_use.md")),
        "T3, T6, Q4, Q9, T4, T10, H8",
        "Contact, plasticity, buckling. The edge of a tie that ends inside cells is known to one facet. The "
        "centrifugal load differs by 7e-4 because CalculiX integrates it with four points. A measured part.",
        (Source("wohlmuth_2000"),)),
    Claim(
        "estimated_error",
        "The error that is estimated from the smooth stress follows the true error in energy, and refining where it is "
        "large gives the best order also for a solution with a singular corner.",
        "estimate^2 = integral((s* - s_h) : D^-1 : (s* - s_h)), s* from polynomials fitted to patches of cells",
        P + "GA5_error_and_adaptivity.md",
        ("linear_elastic", "exact_boundary"),
        ("toporlogy.fem.mesh.recovery:estimate_error", "toporlogy.fem.mesh.recovery:adapt",
         "toporlogy.fem.mesh.recovery:recover_stress"),
        (Evidence(T + "test_mesh_recovery.py::test_re2_re3_thick_cylinder", "analytic",
                  "estimated over true energy error in a thick cylinder, the lowest of twelve meshes", "0.97",
                  P + "GA5_error_and_adaptivity.md", ("T3", "T6", "Q4", "Q9"), study="effectivity"),
         Evidence(T + "test_mesh_recovery.py::test_re4_re5_l_shape", "analytic",
                  "exponent of the error against the unknowns on an L-shaped domain, T6 (alike everywhere: 0.27)",
                  "1.0",
                  P + "GA5_error_and_adaptivity.md", ("T3-0.5", "T6-1.0")),
         Evidence(T + "test_mesh_recovery.py::test_re6_hole_in_a_plate", "analytic",
                  "stress at the hole in a wide plate, exact 3", "2.997", P + "GA5_error_and_adaptivity.md")),
        "plane T3, T6, Q4, Q9; solid T4 and T10 on two sizes; one layer of cells through a thin part: 0.64 to 1.02",
        "It is no bound. The error at a single point can be larger than the one in energy. For T3 and T6 the smooth "
        "stress missed the registered gain of half an order.",
        (Source("zienkiewicz_zhu_1992"), Source("zienkiewicz_zhu_1987"))),
    Claim(
        "error_of_a_goal",
        "The error of one wanted number (the mean displacement of a face, the force of a support, the motion of a "
        "reference point, a mean stress) is estimated with its sign, and a mesh refined for it reaches the wanted "
        "accuracy.",
        "J(u) - J(u_h) = a(e, e*) with a second solution whose load is J; force of a support: R - R_h = -a(e, e*) with "
        "the shape of the part when the support moves by one",
        P + "FD_C06_goals_degrees_histories.md",
        ("linear_elastic", "exact_boundary"),
        ("toporlogy.fem.mesh.goals:Goal", "toporlogy.fem.mesh.goals:force_of_support",
         "toporlogy.fem.mesh.goals:mean_displacement", "toporlogy.fem.mesh.goals:mean_stress",
         "toporlogy.fem.mesh.goals:motion_of_point", "toporlogy.fem.mesh.recovery:goal_error"),
        (Evidence(T + "test_goals_degrees_histories.py::test_gq6_a_thick_tube", "analytic",
                  "estimated over true error of the force that widens a thick tube (Lame), the lowest", "0.80",
                  P + "FD_C06_goals_degrees_histories.md", ("force-T3", "force-T6")),
         Evidence(T + "test_goals_degrees_histories.py::test_gq2_estimate_over_true_error", "internal_oracle",
                  "estimated over true error of six goals of a part with four sharp corners, T6 cells of 3 mm, the "
                  "largest", "1.14", P + "FD_C06_goals_degrees_histories.md", ("T3-6.0", "T3-3.0", "T6-3.0")),
         Evidence(T + "test_goals_degrees_histories.py::test_gq3_the_mesh_for_a_number", "internal_oracle",
                  "true error of a goal on a mesh refined for it to 0.1 per cent, the largest of three, per cent",
                  "0.098", P + "FD_C06_goals_degrees_histories.md",
                  ("mean motion", "force of a support", "motion of a point"))),
        "plane parts with T3 and T6 cells",
        "It is no bound: on coarse quadratic cells at sharp corners it was up to 1.42 times the true error, for the "
        "mean motion of a loaded curved face down to 0.56 of it, and for a goal made of two motions whose errors take "
        "each other away it says little.",
        (Source("becker_rannacher_2001"),)),
    Claim(
        "error_beyond_yield",
        "The error of a state of a history is estimated from its smooth stresses and strains, and a mesh refined for "
        "the history does better than an even one with as many cells.",
        "eta^2 = (|s* - s_h|^2/|s|^2 + |e* - e_h|^2/|e|^2)/2 in the norms of the elastic energy, against the largest "
        "state so far",
        P + "FD_C06_goals_degrees_histories.md",
        ("exact_boundary",),
        ("toporlogy.fem.mesh.adapt_history:history_error", "toporlogy.fem.mesh.adapt_history:refine_history",
         "toporlogy.fem.mesh.adapt_history:adapt_history"),
        (Evidence(T + "test_goals_degrees_histories.py::test_ha6_a_hollow_sphere", "analytic",
                  "estimated over true error of a perfectly plastic hollow sphere, yielded to half its wall, the "
                  "lowest",
                  "0.91", P + "FD_C06_goals_degrees_histories.md"),
         Evidence(T + "test_goals_degrees_histories.py::test_ha1_the_error_beyond_yield", "internal_oracle",
                  "estimated over true error at half and full load, two meshes, three parts, the lowest", "0.75",
                  P + "FD_C06_goals_degrees_histories.md",
                  ("plane strain-half", "plane strain-full", "round bar-half", "round bar-full", "round bar-back",
                   "large strains-half", "large strains-full", "large strains-back")),
         Evidence(T + "test_goals_degrees_histories.py::test_ha3_refined_on_the_way", "internal_oracle",
                  "true error of notched bars whose mesh was refined on the way to a wanted 3 per cent, the largest, "
                  "per cent", "3.96", P + "FD_C06_goals_degrees_histories.md",
                  ("plane strain", "round bar", "large strains"))),
        "notched bars with J2 hardening in plane strain, around an axis and at large strains, pulled and released",
        "It is no bound. After the load was taken away in plane strain it was half of the true error on a coarse mesh; "
        "the error of the time steps is not in it.",
        (Source("zienkiewicz_zhu_1992"),)),
    Claim(
        "thin_cells",
        "H8 cells with assumed and added strains bend like plates and shells at any thickness, with the faces and "
        "unknowns of a solid.",
        "K = integral(B^T D B), B = B~ - M H^-1 L: transverse shear from the middles of the edges, thickness strain "
        "from the corners of the middle plane, eight added strains eliminated in every cell",
        P + "FD_C04_thin_cells.md",
        ("small_displacements", "linear_elastic", "nearly_regular_cells"),
        ("toporlogy.fem.mesh.solid_shell:ThinCells", "toporlogy.fem.mesh.solid_shell:wall_axis",
         "toporlogy.fem.mesh.wall:wall_along"),
        (Evidence(T + "test_thin_cells.py::test_tc2_supported_plate_from_10_to_1000", "analytic",
                  "deflection of a supported plate over the series, lengths of 10 to 1000 thicknesses, the lowest",
                  "0.9906", P + "FD_C04_thin_cells.md", ("0.0", "0.6")),
         Evidence(T + "test_thin_cells.py::test_tc3_published_shells", "published",
                  "deflection of a pinched cylinder over the published value, the worst of four shells", "0.9884",
                  P + "FD_C04_thin_cells.md",
                  ("Scordelis-Lo roof, R/t = 100", "hemisphere with a hole, R/t = 250", "pinched cylinder, R/t = 100",
                   "twisted beam, L/t = 37, along", "twisted beam, L/t = 37, across", "twisted beam, L/t = 3750, along",
                   "twisted beam, L/t = 3750, across")),
         Evidence(T + "test_thin_cells.py::test_tc4_a_panel_with_a_hole_in_calculix", "external_solver",
                  "displacements of a panel with a hole against C3D10 cells of CalculiX, the largest difference, per "
                  "cent", "0.76", P + "FD_C04_thin_cells.md"),
         Evidence(T + "test_thin_cells.py::test_tc10_a_channel_buckles_by_twisting", "analytic",
                  "load at which a channel buckles by twisting over that of the theory of thin-walled bars: 22.60 "
                  "against 22.46", "22.60", P + "FD_C04_thin_cells.md")),
        "elastic walls with one to three rows of cells, nearly rectangular in their plane",
        "Long cells with one side four times the other were 26 per cent too stiff in their plane. Yielding and "
        "histories of large displacements are refused. No measurement.",
        (Source("dvorkin_bathe_1984"), Source("simo_rifai_1990"), Source("betsch_stein_1995"),
         Source("macneal_harder_1985"), Source("vlasov_1961"))),
    Claim(
        "layered_walls",
        "Walls of layers with directions of their own have the deflections and frequencies of three-dimensional "
        "elasticity, and the stress between two layers follows from the forces that they put on each other.",
        "D = T^T D' T in every cell; integral(N_a t) = sum over the cells of one side of integral(B^T s) at the nodes "
        "of the joint",
        P + "FD_L02_layered_walls.md",
        ("small_displacements", "linear_elastic"),
        ("toporlogy.fem.mesh.directions:wall_frames", "toporlogy.fem.mesh.directions:turned_stiffness",
         "toporlogy.fem.mesh.joints:joint_stress"),
        (Evidence(T + "test_layered_solids.py::test_lm2_deflection_of_supported_plates", "analytic",
                  "deflection of supported laminates over the exact solution, spans of ten and a hundred thicknesses, "
                  "one row of cells per ply, the lowest", "0.9842", P + "FD_L02_layered_walls.md",
                  ("0/90-10-1", "0/90-100-1", "0/90/90/0-10-1", "0/90/90/0-100-1", "sandwich-4-1", "sandwich-10-1",
                   "sandwich-100-1")),
         Evidence(T + "test_layered_solids.py::test_lm9_the_stress_of_a_joint", "analytic",
                  "stress between two plies at every node of the joint against the exact solution, the largest error, "
                  "per cent of the largest stress", "3.8", P + "FD_L02_layered_walls.md",
                  ("0/90/90/0-4-12-1", "0/90/90/0-4-16-4", "0/90/90/0-100-12-1", "0/90-4-12-2", "sandwich-10-12-1")),
         Evidence(T + "test_layered_solids.py::test_lm6_the_same_cells_in_calculix", "external_solver",
                  "displacements of off-axis plies, bent and heated, against CalculiX with the same cells",
                  "2.9e-7", P + "FD_L02_layered_walls.md")),
        "elastic plies; one row of thin cells per ply where the span is ten thicknesses or more",
        "A ply as thick as an eighth of its span needs several rows, and the estimated error does not show it. At a "
        "free edge the stress between plies has no finite value. No ply fails here, and nothing was measured.",
        (Source("pagano_1970", "values quoted by others"),)),
    Claim(
        "stress_intensities",
        "K_I, K_II and K_III at the tip or along the front of a crack in an elastic part follow from an integral over "
        "a tube around it, for a front of any shape.",
        "K = E' I / (2 L), I = integral((s_ij ua_i,k + sa_ij u_i,k - s:ea delta_kj) q_k,j + sa_ij,j u_i,k q_k) - the "
        "same over the faces of the crack and the ends of the front",
        P + "FD_F05_cracks.md",
        ("small_displacements", "linear_elastic", "isotropic_stiffness", "closed_faces_are_free"),
        ("toporlogy.fem.mesh.crack_front:stress_intensities", "toporlogy.fem.mesh.crack_front:open_crack",
         "toporlogy.fem.mesh.crack_front:crack_fronts"),
        (Evidence(T + "test_crack_front.py::test_cf3_a_round_crack", "analytic",
                  "largest error of K_I, K_II, K_III along a round crack under tension, pressure and shear, per cent "
                  "of the largest K", "4.5", P + "FD_F05_cracks.md", ("tension", "pressure", "shear")),
         Evidence(T + "test_crack_front.py::test_cf5_an_edge_crack_from_a_file", "published",
                  "K_I of an edge crack over the polynomial of the handbooks", "0.9915", P + "FD_F05_cracks.md"),
         Evidence(T + "test_crack_front.py::test_cf4_the_energy_of_a_growing_crack", "internal_oracle",
                  "J along the front over the energy that a longer crack sets free", "0.994",
                  P + "FD_F05_cracks.md"),
         Evidence(T + "test_crack_growth.py::test_cg11_an_arc", "analytic",
                  "largest error of K_II of an arc in the plane under pull from all sides, per cent", "0.59",
                  P + "FD_F06_crack_growth.md", ("30", "60"))),
        "plane cracks in solids and any lines in the plane, in one isotropic material, T6 and T10 cells of a fifth of "
        "the crack or less",
        "The numbers go up and down by a few per cent from node to node of a front. Cracks between two materials, "
        "contact of the faces, temperature and weight inside the tube are refused. No measured K was compared.",
        (Source("rice_1968"), Source("shih_1986"), Source("tada_paris_irwin_2000"), Source("he_hutchinson_2000"))),
    Claim(
        "crack_growth",
        "A crack in the plane that is lengthened mesh by mesh goes the way of the largest hoop stress, and takes as "
        "many rounds of a programme of loads as the law of its material says.",
        "da/dN = rate (K_max (1 - R)^g / at)^m; N = integral da / sum over the cycles; tan(turn/2) = -2 K_II / (K_I + "
        "sqrt(K_I^2 + 8 K_II^2)); after an overload times (r/(z - a))^p",
        P + "FD_F06_crack_growth.md",
        ("small_scale_yielding", "closed_faces_are_free", "crack_is_long", "law_of_this_sheet", "cycles_grow_alone"),
        ("toporlogy.core.crack_growth", "toporlogy.execution.part_growth", "toporlogy.fem.mesh.crack_front"),
        (Evidence(T + "test_crack_growth.py::test_cg7_cg8_through_a_plate", "analytic",
                  "programmes from 5 to 30 mm in a plate of 100 mm against the closed integral, per cent", "+0.57",
                  P + "FD_F06_crack_growth.md"),
         Evidence(T + "test_crack_growth.py::test_cg10_it_finds_its_way", "analytic",
                  "first turn of a crack at 45 degrees to the load, 53.13 degrees in theory", "53.11",
                  P + "FD_F06_crack_growth.md", ("30", "45", "60")),
         Evidence(T + "test_crack_growth.py::test_cg6_overloads_against_every_cycle", "internal_oracle",
                  "programmes with overloads against a loop over every cycle, relative", "-3.4e-4",
                  P + "FD_F06_crack_growth.md", ("50", "500"))),
        "cracks in the plane, laws of Paris, Walker and Forman, programmes with one or several load cases, Wheeler's "
        "overloads",
        "How a real metal grows its cracks: no measured curve was compared, and the scatter of the law is not in the "
        "number. Fronts in solids do not grow. Closure before K = 0 and short cracks are not in the law.",
        (Source("paris_erdogan_1963"), Source("walker_1970"), Source("wheeler_1972"), Source("erdogan_sih_1963"))),
    Claim(
        "sound_in_a_fluid",
        "Sound in closed rooms, at linings and from vibrating bodies into the open is solved with one formulation: "
        "natural frequencies are counted, the ledger of the power closes, and what leaves the mesh does not come back.",
        "(K - w^2 M + i w B/Z) p = i w (v_n N dS + Q N); layer with s = 1 - i c/(w (L - x))",
        P + "FD_A01_sound.md",
        ("sound_is_small", "fluid_at_rest", "lining_answers_on_the_spot"),
        ("toporlogy.fem.mesh.acoustics",),
        (Evidence(T + "test_sound.py::test_ac1_natural_frequencies_of_a_box", "analytic",
                  "twelve natural frequencies of a room, four elements, worst, per cent", "0.73",
                  P + "FD_A01_sound.md"),
         Evidence(T + "test_sound.py::test_ac3_what_a_wall_sends_back", "analytic",
                  "reflection at five impedances and two frequencies, worst", "3e-4", P + "FD_A01_sound.md"),
         Evidence(T + "test_sound.py::test_ac5_a_sphere_that_breathes", "analytic",
                  "pressure of a breathing sphere at ka = 0.5 to 5, worst", "4.8e-3", P + "FD_A01_sound.md"),
         Evidence(T + "test_sound.py::test_ac9_a_cabin_by_another_code", "external_solver",
                  "pressure in a room with a sloping wall, a lining and a vibrating floor against NGSolve", "5.6e-4",
                  P + "FD_A01_sound.md")),
        "a fluid at rest, about 6 quadratic or 12 linear cells to a wave length",
        "No measured sound field was compared. The impedance of a lining is input. No flow, no porous material with "
        "waves of its own."),
    Claim(
        "structure_and_fluid_together",
        "A structure and the fluid beside it are solved together, in a cycle and in time, on meshes that need not "
        "match: common natural frequencies are counted, and what the structure gives the fluid gets.",
        "(K_s - w^2 M_s) u + A p = F; A^T u + (K_f - w^2 M_f) p / w^2 = i b / w",
        P + "FD_A04_wet_structures.md",
        ("sound_is_small", "fluid_at_rest", "small_displacements"),
        ("toporlogy.fem.mesh.vibroacoustics",),
        (Evidence(T + "test_wet_structures.py::test_va2_a_flexible_wall_over_a_box_of_water", "analytic",
                  "five natural frequencies of a steel wall and the water under it, worst, per cent", "0.22",
                  P + "FD_A04_wet_structures.md"),
         Evidence(T + "test_wet_structures.py::test_va6_the_mass_that_water_adds", "analytic",
                  "added mass over own mass of a ring in water, for 3", "2.99998", P + "FD_A04_wet_structures.md"),
         Evidence(T + "test_wet_structures.py::test_va14_water_hammer", "analytic",
                  "pressure behind the front in a steel pipe over Korteweg's", "0.9999",
                  P + "FD_A04_wet_structures.md"),
         Evidence(T + "test_wet_structures.py::test_va15_a_wall_between_two_rooms_by_another_code", "external_solver",
                  "a wall between two rooms of water against NGSolve, three frequencies, worst, per cent", "0.20",
                  P + "FD_A04_wet_structures.md")),
        "linear structure, linear sound; in time walls with a constant real impedance",
        "No measurement of a structure in water was compared. No flow, no waves on a free surface. A push that comes "
        "at once blurs at its front: 3.2 % after 50 cells.",
        (Source("causin_2005", "from memory"),)),
    Claim(
        "sound_through_a_wall",
        "The sound that gets through one or two walls at a right angle, and what a vibrating face sends out, agree "
        "with the closed forms to a small part of a decibel; bands are summed as powers.",
        "TL = 10 log10(W_in / W_out); mass law 10 log10(1 + (w m / (2 rho c))^2)",
        P + "FD_A04_wet_structures.md",
        ("sound_is_small", "fluid_at_rest", "small_displacements"),
        ("toporlogy.fem.mesh.vibroacoustics:passage", "toporlogy.fem.mesh.vibroacoustics:transmission_loss"),
        (Evidence(T + "test_wet_structures.py::test_va9_one_wall_and_two_walls", "analytic",
                  "loss of one and of two walls against exact layers, 50 to 1000 Hz, worst, dB", "2.7e-4",
                  P + "FD_A04_wet_structures.md"),
         Evidence(T + "test_wet_structures.py::test_va11_a_piston_in_a_wall", "analytic",
                  "radiation efficiency of a piston in a wall, ka = 1 and 3, worst", "1.3e-4",
                  P + "FD_A04_wet_structures.md")),
        "plane waves at a right angle in a tube",
        "Real walls are tested with sound from all sides and in an opening with an edge: neither is here, and no "
        "measured transmission loss was compared."),
    Claim(
        "declared_derivatives",
        "Every response of a design study says what it is, where its derivative is missing and what it takes for "
        "granted; the derivatives agree with extrapolated differences, and a result belongs to the model that made it.",
        "|D_h f - df/dx d| -> 0 with h^2",
        P + "FD_O01_responses.md",
        ("linear_elastic", "small_displacements", "steady_heat", "steady_flow", "grey_is_made_up"),
        ("toporlogy.optimization.contract", "toporlogy.optimization.responses", "toporlogy.optimization.study"),
        (Evidence(T + "test_response_contract.py::test_rc2_heat_through_a_wall", "analytic",
                  "thermal compliance of three layers and its derivatives by their conductivities, relative", "1e-11",
                  P + "FD_O01_responses.md"),
         Evidence(T + "test_response_contract.py::test_rc3_coupled_physics", "gradient",
                  "heat and load, a cooled plate, a finned radiator: largest error of a directional derivative",
                  "8e-10", P + "FD_O01_responses.md"),
         Evidence(T + "test_response_contract.py::test_rc10_against_another_optimizer", "external_solver",
                  "a convex sheet of eight thicknesses against SciPy's SLSQP with differences", "2.3e-10",
                  P + "FD_O01_responses.md"),
         Evidence(T + "test_response_contract.py::test_rc7_dimensions_as_declared", "internal_oracle",
                  "values in three systems of units against the declared dimension", "1e-13",
                  P + "FD_O01_responses.md")),
        "responses of design studies on grids, meshes, laminates and frames",
        "Kinks are announced, not differentiated. That a gradient is right does not make the response the right one "
        "for a part."),
    Claim(
        "optimum_and_its_bound",
        "With a first-order residual as the criterion a run stops at a stationary point; for a convex problem a lower "
        "bound of the objective and of the violation is proved from the gradients of the last design.",
        "f(x) >= f(x0) + df(x0) (x - x0)",
        P + "FD_O07_optimality.md",
        ("linear_elastic", "small_displacements", "convex_problem"),
        ("toporlogy.optimization.diagnostics", "toporlogy.optimization.study"),
        (Evidence(T + "test_optimality.py::test_op1_an_exact_optimum", "analytic",
                  "least weighted sum of reciprocals, forty variables, relative to the closed form", "1.8e-11",
                  P + "FD_O07_optimality.md", ("mma",)),
         Evidence(T + "test_optimality.py::test_op1b_what_it_says_is_true", "analytic",
                  "four optimizers: where one says that it converged, relative to the closed form", "1e-4",
                  P + "FD_O07_optimality.md"),
         Evidence(T + "test_optimality.py::test_op2_a_convex_sheet", "internal_oracle",
                  "a sheet of variable thickness, four optimizers: largest distance to the proved bound", "4.1e-5",
                  P + "FD_O07_optimality.md"),
         Evidence(T + "test_optimality.py::test_op5_constraints_that_exclude_each_other", "internal_oracle",
                  "two constraints that exclude each other: proved bound of the violation, for 0.218 by bisection",
                  "0.210", P + "FD_O07_optimality.md", ("0.7",))),
        "smooth problems; the bounds hold for convex ones only",
        "For a problem that is not convex (penalised densities) a stationary point is one of many."),
    Claim(
        "design_for_a_failure_probability",
        "A design can be asked to miss a limit with a given probability at most; the returned design is tested with "
        "draws it has not seen, and too few draws give no verdict.",
        "P(g(xi) > 0) ~ Phi(-beta), beta = min |z| for g = 0",
        P + "FD_O06_reliability.md",
        ("linear_elastic", "small_displacements", "known_distributions", "grey_is_made_up"),
        ("toporlogy.optimization.reliability",),
        (Evidence(T + "test_reliability.py::test_rb1_rb3_two_normal_numbers", "analytic",
                  "strength minus load, normal, correlated: distance and place of the most likely failure", "1e-15",
                  P + "FD_O06_reliability.md"),
         Evidence(T + "test_reliability.py::test_rb1_a_rare_failure", "analytic",
                  "a probability of 1e-6 from 20 000 weighted draws, per cent", "1.7", P + "FD_O06_reliability.md"),
         Evidence(T + "test_reliability.py::test_rb6_derivative", "gradient",
                  "derivative by the design under random loads, stiffness and strength", "1e-6",
                  P + "FD_O06_reliability.md"),
         Evidence(T + "test_reliability.py::test_rb8_the_intervals_cover", "analytic",
                  "of 100 repetitions, intervals of 95 % that contain the value", "95", P + "FD_O06_reliability.md")),
        "linear parts under load cases with random factors",
        "The probability is that of the given distributions. Their tails are an assumption; tests of parts rarely "
        "reach them."),
    Claim(
        "outline_and_sections_as_a_design",
        "The outline of a part and the sizes of the sections of a frame can be designed; the derivatives are those of "
        "the discrete problem, and a design with folded cells is refused.",
        "X(p) = X0 + sum p_i V_i",
        P + "FD_O02_shape_and_sizes.md",
        ("linear_elastic", "small_displacements"),
        ("toporlogy.optimization.shape", "toporlogy.optimization.sizing", "toporlogy.fem.frame"),
        (Evidence(T + "test_shape_and_sizes.py::test_sz4_the_cantilever_of_svanberg", "analytic",
                  "least weight of five hollow squares for a tip displacement, relative to the closed form", "4e-12",
                  P + "FD_O02_shape_and_sizes.md"),
         Evidence(T + "test_shape_and_sizes.py::test_sh4_the_hole_of_even_stress", "analytic",
                  "a hole in a sheet pulled 2 : 1, from a circle: ratio of the axes for 2", "1.997",
                  P + "FD_O02_shape_and_sizes.md", ("SH4c",)),
         Evidence(T + "test_shape_and_sizes.py::test_sh5c_the_miss_is_that_of_the_mesh", "analytic",
                  "thinnest wall of a cylinder under pressure against Lame's formula, 24 cells", "9.2e-5",
                  P + "FD_O02_shape_and_sizes.md"),
         Evidence(T + "test_shape_and_sizes.py::test_sh2_derivatives", "gradient",
                  "compliance, displacement, volume and stress of moving meshes, five elements", "1e-10",
                  P + "FD_O02_shape_and_sizes.md"),
         Evidence(T + "test_shape_and_sizes.py::test_sz6_a_frequency", "external_solver",
                  "lightest frame for a frequency against SciPy's SLSQP with differences", "1e-10",
                  P + "FD_O02_shape_and_sizes.md")),
        "linear parts and frames; pressure on moving faces, weight and loads along members",
        "A stress limit on a moving outline is as good as the mesh beside it; the returned part has to be meshed anew "
        "and calculated again."),
    Claim(
        "part_of_a_design",
        "The part that a design by densities on a general mesh stands for is cut out of the mesh along its outline. "
        "Its volume, stiffness and limits are calculated again on a mesh of its own, and two meshes of one problem "
        "give nearly the same part.",
        "{x: H(x) = eta}",
        P + "FD_O03_black_and_white.md",
        ("linear_elastic", "small_displacements"),
        ("toporlogy.fem.mesh.cutting", "toporlogy.optimization.returned_part", "toporlogy.optimization.robust"),
        (Evidence(T + "test_black_and_white.py::test_cu1_disc_and_ball", "analytic",
                  "a ball cut out of 16 x 16 x 16 cubes, curved cells, volume, relative", "1.9e-5",
                  P + "FD_O03_black_and_white.md"),
         Evidence(T + "test_black_and_white.py::test_cu2_cu3_random_surfaces", "analytic",
                  "40 random surfaces through distorted meshes: volume against the closed form for a simplex",
                  "2.8e-13", P + "FD_O03_black_and_white.md"),
         Evidence(T + "test_black_and_white.py::test_bw4_the_part_in_another_program", "external_solver",
                  "displacements of the returned part in CalculiX, relative", "3.0e-7",
                  P + "FD_O03_black_and_white.md"),
         Evidence(T + "test_black_and_white.py::test_bw3_two_meshes_one_problem", "internal_oracle",
                  "compliances of the parts from squares and from graded triangles, per cent apart", "0.26",
                  P + "FD_O03_black_and_white.md")),
        "designs on meshes of triangles, quadrilaterals, tetrahedra and hexahedra",
        "Smallest walls are controlled in the plane; in space they were only measured. A part that fits its limits can "
        "still be impossible to make."),
    Claim(
        "heated_laminates",
        "A laminated shell between supports that do not give way vibrates under the membrane forces of its heat and "
        "its loads; the frequencies fall to zero where it buckles, and they have derivatives by the angles and "
        "thicknesses of the plies.",
        "(K + K_g(N)) phi = w^2 M phi, N = [A B] e(u) - N_T dT",
        P + "FD_L06_heated_laminates.md",
        ("linear_elastic", "small_displacements", "straight_normals"),
        ("toporlogy.fem.laminated_shell", "toporlogy.optimization.laminate_responses"),
        (Evidence(T + "test_heated_laminates.py::test_lp1_free_curvature", "analytic",
                  "strains and curvatures of a free 0/90 laminate cooled by 100 degrees, relative", "6e-11",
                  P + "FD_L06_heated_laminates.md", ("angles0-t0",)),
         Evidence(T + "test_heated_laminates.py::test_lp2_heated_plate", "analytic",
                  "four frequencies of a cross-ply plate at 9/10 of its critical change of temperature, per cent",
                  "0.97", P + "FD_L06_heated_laminates.md"),
         Evidence(T + "test_heated_laminates.py::test_lp4_derivatives", "gradient",
                  "derivatives by an angle and two thicknesses, two zones, behind buckling, against differences",
                  "3e-11", P + "FD_L06_heated_laminates.md", ("-400.0",)),
         Evidence(T + "test_heated_laminates.py::test_lp9_layered_solid_in_the_limit", "internal_oracle",
                  "a clamped plate pressed by cold against thin solid cells through every ply, both in the limit of "
                  "two meshes, per cent", "0.65", P + "FD_L06_heated_laminates.md")),
        "flat and slightly curved panels before they buckle",
        "A real panel deviates from its drawing: its frequency does not reach zero at the critical temperature but "
        "turns up again. No measured frequency was compared."),
    Claim(
        "limit_states_of_a_design",
        "The load at which an imperfect structure gives way, strength, life and buckling are limits of a design, and "
        "they hold on the part that is drawn from it, on meshes whose cells are halved until the values settle.",
        "K(u) du/ds = f dl/ds; dl/ds = 0; dl = phi' dr / phi' f; v = v(h/2) + |v(h/2) - v(h)|",
        P + "FD_O04_limit_states.md",
        ("large_rotations_small_strains", "dead_loads", "stress_free_deviation", "linear_elastic", "miner",
         "proportional_blocks"),
        ("toporlogy.optimization.collapse", "toporlogy.optimization.returned_part",
         "toporlogy.optimization.mesh_responses", "toporlogy.configuration.mesh_post"),
        (Evidence(T + "test_limit_states_of_a_design.py::test_ls1_a_shallow_arch_by_the_theory_of_shallow_arches",
                  "analytic", "largest load of a clamped arch of L/h = 200 against the theory of shallow arches, "
                  "per cent", "0.12", P + "FD_O04_limit_states.md"),
         Evidence(T + "test_limit_states_of_a_design.py::test_ls9b_it_is_the_width", "external_solver",
                  "three designed arches as bricks in CalculiX without Poisson's ratio, per cent", "0.10",
                  P + "FD_O04_limit_states.md"),
         Evidence(T + "test_limit_states_of_a_design.py::test_ls2_derivatives", "gradient",
                  "derivatives of the collapse load by the widths of 40 columns, for a given and for the worst "
                  "deviation, against differences", "1.4e-6", P + "FD_O04_limit_states.md"),
         Evidence(T + "test_limit_states_of_a_design.py::test_ls4_fatigue_on_a_general_mesh", "internal_oracle",
                  "damage index on a general mesh against the one of the grid", "5.6e-16",
                  P + "FD_O04_limit_states.md")),
        "plane arches that stay elastic until they give way; plane parts with loads in blocks",
        "Yielding during the collapse, collapse out of the plane, and any measured strength, life or collapse of a "
        "designed part. A real width bore up to 3.4 per cent more than the plane model."),
    Claim(
        "wings_as_a_design",
        "The speeds of divergence and flutter of a flexible wing are limits of a design of its members or plies; "
        "their derivatives are those of the whole structure under the exact forces, also where two motions become "
        "critical at one speed.",
        "y^H Z(i w, U) x = 0, dU = Re k y^H (dK - w^2 dM) x",
        P + "FD_E07_wings_as_a_design.md",
        ("air_follows_the_surface", "no_shock_waves", "small_displacements"),
        ("toporlogy.optimization.flutter", "toporlogy.fem.aeroelastic", "toporlogy.fem.flexible_wing"),
        (Evidence(T + "test_wings_as_a_design.py::test_wd1_the_airfoil_on_two_springs", "analytic",
                  "derivatives of the flutter speed of an airfoil on two springs against its determinant solved with "
                  "30 digits, relative", "2.5e-11", P + "FD_E07_wings_as_a_design.md"),
         Evidence(T + "test_wings_as_a_design.py::test_wd7_with_the_doublets_of_another_program", "external_solver",
                  "flutter speed of the designed wing with the doublets of PanelAero, percent", "0.26",
                  P + "FD_E07_wings_as_a_design.md"),
         Evidence(T + "test_wings_as_a_design.py::test_wd3_a_spar", "gradient",
                  "derivatives of the aggregated speed ratio by the sizes of a box spar in a lattice of doublets "
                  "against differences", "3.2e-11", P + "FD_E07_wings_as_a_design.md"),
         Evidence(T + "test_wings_as_a_design.py::test_wd2_the_whole_of_golands_wing", "internal_oracle",
                  "one flutter speed of the whole structure from 2, 4 and 8 modes, relative", "2.7e-13",
                  P + "FD_E07_wings_as_a_design.md")),
        "wings of members or of laminates without thickness effects, below the speed of sound's effects",
        "No measured flutter speed was compared. The plies have continuous thicknesses. A design is a local optimum, "
        "and none of this is a clearance for flight."),
    Claim(
        "sound_as_a_limit",
        "The sound that gets through a panel or leaves it is a limit or the aim of a design of its thicknesses, with "
        "derivatives from one adjoint solution of the coupled equations; the panel that was found keeps its loss when "
        "it is calculated again with its real faces.",
        "[(1 + i eta) K - w^2 M - w^2 A Q^-1 A^T] u = f, W = a^H H a, dW = -2 Re l^T dS u",
        P + "FD_A06_sound_of_a_design.md",
        ("linear_vibration", "sound_is_small", "fluid_at_rest"),
        ("toporlogy.optimization.sound", "toporlogy.optimization.sizing", "toporlogy.fem.mesh.vibroacoustics"),
        (Evidence(T + "test_sound_of_a_design.py::test_sp1_a_wall_that_slides", "analytic",
                  "transmission loss of a wall that slides in a tube, five frequencies, against the mass law, relative",
                  "2.6e-6", P + "FD_A06_sound_of_a_design.md"),
         Evidence(T + "test_sound_of_a_design.py::test_sp7_in_another_program", "external_solver",
                  "transmission loss of the designed panel with its real faces in NGSolve, decibels", "0.13",
                  P + "FD_A06_sound_of_a_design.md", ("0.001-3.0-5",)),
         Evidence(T + "test_sound_of_a_design.py::test_sp3_derivatives", "gradient",
                  "derivatives of band loss, power, level at a place and motion of the face against differences",
                  "4.3e-9", P + "FD_A06_sound_of_a_design.md"),
         Evidence(T + "test_sound_of_a_design.py::test_sp2_the_condensed_fluid", "internal_oracle",
                  "powers, pressures and velocities of the condensed fluid against the whole system", "2.0e-11",
                  P + "FD_A06_sound_of_a_design.md")),
        "strips between two pieces of a plane fluid, sound at a right angle",
        "The value of a band belongs to its list of frequencies and is no proof of a maximum between them. The loss "
        "factor is an input. No measured transmission loss was compared."),
    Claim(
        "heat_as_a_limit",
        "Buckling because of heat, starts and stops, and the stress while a part warms up are limits of a design, "
        "with derivatives that follow the values.",
        "(K + b K_g(s)) v = 0, s = D (e(u) - a dT); s_a = |s_j - s_i|/2; K u(t) = F + F_th(T(t))",
        P + "FD_H06_heat_as_a_limit.md",
        ("linear_elastic", "small_displacements", "quasi_static", "constant_heat_properties", "one_load_factor",
         "miner"),
        ("toporlogy.fem.thermoelastic", "toporlogy.fem.thermomechanical", "toporlogy.optimization.fatigue",
         "toporlogy.optimization.buckling"),
        (Evidence(T + "test_heat_as_a_limit.py::test_tr1_a_held_bar", "analytic",
                  "a heated bar of twelve moduli between walls: displacements and their derivatives", "5.9e-14",
                  P + "FD_H06_heat_as_a_limit.md"),
         Evidence(T + "test_heat_as_a_limit.py::test_tr2_a_heated_column", "analytic",
                  "critical temperature of a clamped column against Euler with shear, per cent", "0.34",
                  P + "FD_H06_heat_as_a_limit.md"),
         Evidence(T + "test_heat_as_a_limit.py::test_tr3_derivatives", "gradient",
                  "derivatives of buckling, fatigue, stress, displacement and temperature, steady, in time and with "
                  "even heat, against differences", "1.7e-10", P + "FD_H06_heat_as_a_limit.md"),
         Evidence(T + "test_heat_as_a_limit.py::test_tr2_a_heated_frame_with_a_load", "internal_oracle",
                  "two buckling factors of a heated and loaded frame against T6 cells, both in the limit, per cent",
                  "0.14", P + "FD_H06_heat_as_a_limit.md")),
        "designs on regular grids with temperatures that follow the design",
        "Properties do not change with the temperature. The S-N line of a hot part is an input, and no measured life "
        "of a part that is heated and cooled was compared."),
    Claim(
        "heat_radiation",
        "Grey diffuse radiation between the faces of a mesh, past what stands between them, and to surroundings goes "
        "into the heat equation without loss; the view factors obey reciprocity and the rows of a closed room add up "
        "to one.",
        "J = e s T^4 + (1 - e)(F J + F_out s T_out^4), q = J - H; A F = (A F)^T, F 1 = 1",
        P + "FD_H03_radiation.md",
        ("grey_diffuse_faces", "clear_between_faces", "joint_conducts_evenly"),
        ("toporlogy.fem.mesh.radiation", "toporlogy.fem.mesh.heat_model"),
        (Evidence(T + "test_radiation.py::test_rd1_view_factors_in_the_plane", "analytic",
                  "view factor of two strips past a third one against the directions that arrive", "1.6e-5",
                  P + "FD_H03_radiation.md"),
         Evidence(T + "test_radiation.py::test_rd6_tubes_and_the_view_past_the_inner_one", "analytic",
                  "heat between two tubes with conduction in both walls, 48 facets around", "3e-6",
                  P + "FD_H03_radiation.md"),
         Evidence(T + "test_radiation.py::test_rd10_nothing_is_lost", "analytic",
                  "heat lost by a closed box in 4000 steps, over the heat of the block in it", "4.6e-15",
                  P + "FD_H03_radiation.md"),
         Evidence(T + "test_radiation.py::test_rd14_calculix", "external_solver",
                  "temperatures of two plates with open sides against the cavity radiation of CalculiX, per cent of "
                  "the drop", "0.12", P + "FD_H03_radiation.md"),
         Evidence(T + "test_radiation.py::test_rd12_same_as_the_grid_and_scikit_fem", "external_solver",
                  "irregular triangles that radiate to two surroundings against scikit-fem, kelvin", "8.5e-13",
                  P + "FD_H03_radiation.md")),
        "plane parts and solids, faces that see each other as flat facets",
        "No experiment. An emissivity from a table is often 10 to 50 % off for a real surface; no mirrors, no colours, "
        "no gas that takes part, no bodies of revolution whose faces see each other.",
        (Source("howell_2010", "from memory"),)),
    Claim(
        "work_and_heat",
        "A part and its heat are solved in one step: plastic and viscous work heats, heat strains, and what is pulled "
        "gets colder. The energy closes to rounding for steps of any size, and in turns and together give one answer.",
        "rho c T' = div(k grad T) + w - T alpha : sigma'; work + heat = change of (psi + rest + T alpha : sigma + "
        "int rho c dT)",
        P + "FD_H04_self_heating.md",
        ("fixed_share_of_the_work", "small_strains", "constant_poisson"),
        ("toporlogy.fem.mesh.self_heating", "toporlogy.solvers.fixed_point", "toporlogy.fem.mesh.history"),
        (Evidence(T + "test_self_heating.py::test_tm1_pulled_and_colder", "analytic",
                  "temperature of a cube that is pulled without exchange of heat, kelvin", "6e-14",
                  P + "FD_H04_self_heating.md"),
         Evidence(T + "test_self_heating.py::test_tm10_strip_that_yields_and_cools", "analytic",
                  "rise of the temperature of a yielding strip between cold ends, 100 steps, per cent", "0.16",
                  P + "FD_H04_self_heating.md"),
         Evidence(T + "test_self_heating.py::test_tm14_layer_with_shorter_steps", "analytic",
                  "layer under sudden pressure against the series of the coupled problem, 320 steps, per cent",
                  "0.47", P + "FD_H04_self_heating.md"),
         Evidence(T + "test_self_heating.py::test_tm15_orders_with_and_without_conduction", "mms",
                  "order of the displacement of Q9 cells in a made-up solution", "2.97",
                  P + "FD_H04_self_heating.md", ("Q9",)),
         Evidence(T + "test_self_heating.py::test_tm7_both_ways_agree", "internal_oracle",
                  "a plate with a hole that yields and is cooled: temperatures in turns and together", "9e-13",
                  P + "FD_H04_self_heating.md")),
        "small strains, stiffness and yield stress that do not depend on the temperature",
        "The share of the plastic work that becomes heat is an input, 0.4 to 1 by the literature; no measured rise of "
        "temperature was compared.",
        (Source("taylor_quinney_1934", "not read"),)),
    Claim(
        "airfoil_on_two_springs",
        "Divergence, flutter and the answer to a gust of an airfoil on two springs follow from the linear theory of a "
        "moving plate; how many motions grow is counted, and the edge of flutter does not depend on the sum of decays "
        "that stands for the lag of the lift.",
        "Z(p) = p^2 M + p C + K - rho U^2 A(p b/U) / 2; |det(Z Z_N^-1) - 1| < 1 on the imaginary axis",
        P + "FD_E01_section.md",
        ("air_follows_the_surface", "no_shock_waves", "small_displacements"),
        ("toporlogy.fem.aeroelastic", "toporlogy.core.unsteady_airfoil"),
        (Evidence(T + "test_aeroelastic_section.py::test_se2_steady_flow_no_air_and_no_speed", "analytic",
                  "all eigenvalues in steady flow against the written determinant", "7e-16", P + "FD_E01_section.md"),
         Evidence(T + "test_aeroelastic_section.py::test_se11_lift_after_a_sudden_change", "analytic",
                  "lift of an airfoil that is held, in a gust with a sharp edge, against Kussner", "1.4e-4",
                  P + "FD_E01_section.md"),
         Evidence(T + "test_aeroelastic_section.py::test_se6_flutter_against_the_plate", "internal_oracle",
                  "flutter speed of three sections against the integral equation of the vorticity on the plate, worst",
                  "4.3e-7", P + "FD_E01_section.md"),
         Evidence(T + "test_aeroelastic_section.py::test_se8_the_number_that_grows", "internal_oracle",
                  "growing motions of 40 sections at three speeds against the turn of the exact determinant, wrong "
                  "counts", "none wrong", P + "FD_E01_section.md")),
        "a thin airfoil in a stream that cannot be compressed, small motions",
        "No wind-tunnel test was compared. A hump that rises and falls between two of the speeds looked at is not "
        "seen; the report names them."),
    Claim(
        "lift_of_wings",
        "The lift of thin wings with sweep and taper, steady and swinging, below the speed of sound comes out as with "
        "the lattices of another team, and as in the closed forms where there are any.",
        "w/U = sum D_ij dcp_j; K = exp(-i w x0/U) / r^2 (int (1 + u^2)^-3/2 exp(-i k1 u) du + ...)",
        P + "FD_E03_wings.md",
        ("air_follows_the_surface", "no_shock_waves"),
        ("toporlogy.fem.lifting_surface",),
        (Evidence(T + "test_lifting_surface.py::test_ws5_the_same_lattice_by_another_program", "external_solver",
                  "forces of a swept tapered wing on three motions, k to 1.5, M = 0 and 0.7, against PanelAero, worst, "
                  "per cent", "0.54", P + "FD_E03_wings.md"),
         Evidence(T + "test_lifting_surface.py::test_ws1_an_ellipse", "analytic",
                  "induced drag of ellipses over the least one", "1.0005", P + "FD_E03_wings.md"),
         Evidence(T + "test_lifting_surface.py::test_ws7_an_endless_wing_that_swings", "analytic",
                  "an endless wing against Theodorsen, k = 0.1, 0.4 and 1, worst, per cent", "1.7",
                  P + "FD_E03_wings.md")),
        "surfaces in one plane, 0 <= M < 1, about 12 panels to a wave of the wake",
        "No measured lift was compared. Nothing out of the plane, no body, no thickness, no drag of friction. "
        "Rectangles have 3 to 4 % less induced drag than Prandtl's line says.",
        (Source("albano_rodden_1969", "from memory"),)),
    Claim(
        "wings_that_give_way",
        "Divergence and flutter of wings that bend and twist are solved with structure and air on their own meshes, "
        "without loss of work between them, and agree with exact solutions along the span and with another team's air.",
        "K u = q L^T G R u; A(ik) = Phi^T L^T S D(k)^-1 (R + ik H) Phi",
        P + "FD_E03_wings.md",
        ("air_follows_the_surface", "no_shock_waves", "small_displacements", "modes_without_load"),
        ("toporlogy.fem.flexible_wing", "toporlogy.fem.aeroelastic", "toporlogy.fem.interface_map"),
        (Evidence(T + "test_lifting_surface.py::test_we2_a_wing_that_only_twists", "analytic",
                  "dynamic pressure of divergence of a straight wing in strips", "2.6e-4", P + "FD_E03_wings.md"),
         Evidence(T + "test_lifting_surface.py::test_wf1_golands_wing_in_strips", "analytic",
                  "flutter speed of Goland's wing against the exact equations along the span, per cent", "0.10",
                  P + "FD_E03_wings.md"),
         Evidence(T + "test_lifting_surface.py::test_wf3_golands_wing_with_the_doublets_of_another_program",
                  "external_solver", "flutter speed of the same wing with the matrices of PanelAero, per cent", "0.06",
                  P + "FD_E03_wings.md")),
        "slender or plate-like wings in one plane, some lowest modes",
        "The one experiment looked at, AGARD 445.6 at M = 0.499, flutters 6.1 % earlier and with a 16 % lower "
        "frequency; its speed and profile were taken from memory. No transonic flow."),
    Claim(
        "pressed_laminate",
        "The compressive strength of an IM7/8552 laminate with holes of 3 to 13 mm follows from the stiffness, the "
        "strengths and the fracture energies of its plies to within 10 % of the mean of the tests, with no number "
        "adjusted.",
        "the law of notched_laminate with kink bands of the fibres; height of the band X_c t / (2 S_L)",
        P + "FD_L03_compression.md",
        ("strip_stays_flat", "plies_stay_together", "crack_along_the_cells", "height_of_the_band"),
        ("toporlogy.core.ply_damage:LaminateDamage", "toporlogy.fem.mesh.laminate_damage:NotchedLaminate"),
        (Evidence(T + "test_ply_damage_compression.py::test_hc6_four_holes", "experimental",
                  "strength with holes of 3.2, 6.4 and 12.7 mm, blind, largest difference to the mean of the tests in "
                  "per cent (slow test)", "+9.8", P + "FD_L03_compression.md", ("3.2", "6.4", "12.7")),
         Evidence(T + "test_ply_damage_compression.py::test_hc2_a_bar_that_kinks", "analytic",
                  "energy of a kink band over its fracture energy, three meshes, worst", "1.0021",
                  P + "FD_L03_compression.md"),
         Evidence(T + "test_ply_damage_compression.py::test_hc9_strips_between_grips", "mms",
                  "strength with cells of 0.4 and 0.2 mm at the hole, per cent apart", "0.04",
                  P + "FD_L03_compression.md")),
        "one laminate of plies of 0.125 mm, holes of 3.2 to 12.7 mm in strips of 5 diameters",
        "The errors grow with the hole: 25.4 mm misses the registered limit of 10 % with +13.9 %, for the plies spend "
        "twice the energy that slit tests give for the laminate; with that energy large holes agree and the one of "
        "6.4 mm is 11.2 % too weak. Without a hole the strength is 12.5 % too low. Buckling and delamination are not "
        "there.",
        (Source("xu_2020", "Tables 1 and 2"), Source("camanho_2007", "Tables 1, 2, 3 and 5"))),
    Claim(
        "layers_that_come_loose",
        "Plies that crack and layers that come loose from them are solved in one calculation: the cracks come where "
        "and when the shear lag says, and a face comes loose at the force of the energy balance.",
        "div N_k + tau(u_{k+1} - u_k) - tau(u_k - u_{k-1}) = 0; P = sqrt(2 G A1 (A1 + A2) / A2)",
        P + "FD_L03_layers.md",
        ("layers_that_only_slide", "bilinear_law", "crack_along_the_cells"),
        ("toporlogy.fem.mesh.laminate_layers", "toporlogy.core.ply_damage:LaminateDamage",
         "toporlogy.core.cohesive:CohesiveLaw"),
        (Evidence(T + "test_laminate_layers.py::test_ld4_a_crack_and_the_face_beside_it", "analytic",
                  "force at which the face of a cracked layer comes loose, thin and thick layer, worst, per cent",
                  "0.22", P + "FD_L03_layers.md", ("0.25-98.7", "2.0-98.7")),
         Evidence(T + "test_laminate_layers.py::test_ld5_cracks_one_after_another", "internal_oracle",
                  "ten cracks in the same cells and order; their loads, worst, per cent", "0.4",
                  P + "FD_L03_layers.md"),
         Evidence(T + "test_laminate_layers.py::test_ld3_stiffness_between_cracks", "internal_oracle",
                  "loss of stiffness between cracks against plane elements of the section, two laminates, worst, per "
                  "cent", "5.1", P + "FD_L03_layers.md", ("0.25-0.75", "0.125-0.5"))),
        "layers of 0.125 to 2 mm of IM7/8552 that are pulled in their plane",
        "No laminate that delaminates was compared with a measurement. Faces do not open or peel, layers do not bend. "
        "With two equally thick layers the loss of stiffness is up to 14 % off. The strength of a strip with a hole "
        "whose layers come loose changes by 3.4 % with the size of the cells, without a trend.",
        (Source("turon_2006", "idea of a law for mixed modes"),)),
    Claim(
        "sandwich_in_bending",
        "Sandwich beams in three- and four-point bending have the stiffness of solid elements, also with a core that "
        "yields as its measured curve says, and each way of failing begins at the load of its formula.",
        "w = P int(M m)dx/(D b) + int(g v)dx, B g'' - S g = -V/b; shear strain of the core from its curve at V/(b d)",
        P + "FD_L04_sandwich_beam.md",
        ("ways_of_failing_alone",),
        ("toporlogy.core.sandwich_beam", "toporlogy.core.sandwich"),
        (Evidence(T + "test_sandwich_beam.py::test_sb1_stiffness", "internal_oracle",
                  "stiffness against plane elements of faces and core, six beams, worst, per cent", "3.9",
                  P + "FD_L04_sandwich_beam.md", ("200.0-0.0-100.0",)),
         Evidence(T + "test_sandwich_beam.py::test_sb4_a_core_that_yields", "internal_oracle",
                  "deflection with a core that yields, against plane elements, worst of ten loads, per cent", "4.8",
                  P + "FD_L04_sandwich_beam.md"),
         Evidence(T + "test_sandwich_beam.py::test_sb6_ways_of_failing", "analytic",
                  "load of wrinkling against a face on a half space, per cent", "0.29",
                  P + "FD_L04_sandwich_beam.md")),
        "equal faces, foam-like cores, spans of 9 to 18 heights",
        "Any strength of a real sandwich: no measured beam was compared. A core of a few cells over its height is "
        "stiffer than its effective material, 8.5 % for a short beam. Local collapse under a roller and debonding are "
        "not there.",
        (Source("ley_lin_1999"), Source("sullins_1969"))),
    Claim(
        "plies_that_wear",
        "The equations of a laminate whose plies lose strength and stiffness under repeated loads and shed stress to "
        "each other are solved to the second order, and no step gives energy back.",
        "1 = sum((amplitude/A(N, mean))^2); rho = 1 - (1 - e)(n/N)^k; m = 1 - (1 - m_f) x^q; r^T dS r/2 = "
        "sum(t sigma^T dS_ply sigma)/2 >= 0",
        P + "FD_L05_ply_fatigue.md",
        ("fibres_and_matrix_wear_alone", "strength_left_law"),
        ("toporlogy.core.ply_fatigue",),
        (Evidence(T + "test_ply_fatigue.py::test_pf3_two_levels", "analytic",
                  "sum of the used lives under a high load and then a low one, k = 1; more than one", "1.10",
                  P + "FD_L05_ply_fatigue.md", ("1.0",)),
         Evidence(T + "test_ply_fatigue.py::test_pf4_a_cross_ply_as_one_equation", "internal_oracle",
                  "cycles until the matrix of a cross-ply fails, against SciPy on one equation", "1.2e-5",
                  P + "FD_L05_ply_fatigue.md"),
         Evidence(T + "test_ply_fatigue.py::test_pf7_a_plate_that_has_softened", "analytic",
                  "first frequency of a plate after half of the life of its matrix, over the new one", "0.943",
                  P + "FD_L05_ply_fatigue.md")),
        "invented plies in plane stress, membrane loads and bending",
        "Any life of a real laminate: no measured coupon stands behind it, and every result says so. Delamination, "
        "temperature, moisture and stresses from curing are not there.",
        (Source("hashin_rotem_1973"), Source("broutman_sahu_1972"))),
    Claim(
        "parts_in_motion",
        "Elastic parts that fall, bounce and hit each other or a floor: no impact adds energy, whatever the step, and "
        "the force, the duration and the momentum of an impact come out of the waves in the part.",
        "M dv + (C v + K u) dt = f dt + N^T dP, g = g0 + N u >= 0, dP >= 0, dP = 0 where g > 0, "
        "N v+ = -e N v- where a gap closes",
        P + "FD_D04_motion.md",
        ("small_displacements_in_motion", "impact_law_of_the_nodes", "no_new_contact"),
        ("toporlogy.fem.mesh.motion", "toporlogy.execution.part_motion"),
        (Evidence(T + "test_motion.py::test_mo8_a_short_bar_hits_a_long_one", "analytic",
                  "momentum that a bar keeps when it hits one of twice its length; St Venant: none", "1.4e-3",
                  P + "FD_D04_motion.md"),
         Evidence(T + "test_motion.py::test_mo15_a_shaken_cantilever_as_in_calculix", "external_solver",
                  "displacements of every node in 100 steps without contact, against CalculiX", "1.4e-7",
                  P + "FD_D04_motion.md"),
         Evidence(T + "test_motion.py::test_mo9_against_the_same_matrices_from_event_to_event",
                  "internal_oracle", "bar that lands under its weight, against its modes from event to event",
                  "2.5e-4", P + "FD_D04_motion.md"),
         Evidence(T + "test_motion.py::test_mo4_impacts_that_take_nothing_take_nothing", "analytic",
                  "change of the energy after 500 impacts with restitution 1", "5.9e-13", P + "FD_D04_motion.md")),
        "plane parts and bars; faces that meet where they were drawn, without friction",
        "Newton's law of impact with a number that was measured: no drop of a real part was compared. Friction in a "
        "motion, yielding, large turns.",
        (Source("moreau_1988"), Source("jean_1999"))),
    Claim(
        "modes_of_a_test",
        "Frequencies, dampings and shapes of a vibration test, each with the error bar that its scatter gives, and the "
        "number of a calculation that would agree with them.",
        "H(s) = sum(A/(s - p) + A*/(s - p*)) + L/s^2 + U, seen through the autocorrelation of the window; min over p "
        "of sum |H - H_measured|^2/variance",
        P + "FD_D06_modal_test.md",
        ("linear_vibration", "uncoupled_damping"),
        ("toporlogy.solvers.modal_test", "toporlogy.execution.part_modal_test"),
        (Evidence(T + "test_modal_test.py::test_mt4_modes_from_responses", "analytic",
                  "root mean square of error over error bar of the damping of five modes, noise 1 %", "1.02",
                  P + "FD_D06_modal_test.md", ("0.01",)),
         Evidence(T + "test_modal_test.py::test_mt12_against_another_code", "external_solver",
                  "damping ratios against sdypy-EMA, relative", "1.1e-4", P + "FD_D06_modal_test.md"),
         Evidence(T + "test_modal_test.py::test_mt5_a_window_is_part_of_the_sum", "analytic",
                  "damping of modes with two to five lines in their width under a Hann window, per cent", "0.88",
                  P + "FD_D06_modal_test.md"),
         Evidence(T + "test_modal_test.py::test_mt9_from_a_file", "internal_oracle",
                  "stiffness of a plate that was sought from its synthetic test, 66 GPa", "66.006",
                  P + "FD_D06_modal_test.md")),
        "records of blows or of steady noise, or responses, with up to seven sensors and seven places of the force",
        "Data of a real part: everything was made by a program. Noise that is the same in every segment, sensors that "
        "load the part and motion that is not linear are not in the error bars.",
        (Source("bendat_piersol_2010"), Source("welch_1967"), Source("golub_pereyra_1973"), Source("schwarz_1978"))),
    Claim(
        "breaking_parts",
        "The largest load of a brittle part and the way it breaks follow from its strength and the energy that a crack "
        "takes, whatever the width of the crack in the mesh.",
        "min over d of integral(g(d) lam^2 <s1>^2/(2E)) + (G/pi) integral((2d - d^2)/l + l |grad d|^2), with lam such "
        "that the crack has the energy of the step",
        P + "FD_F07_breaking.md",
        ("straight_softening", "one_strength", "cracked_stays_soft", "small_displacements"),
        ("toporlogy.fem.mesh.breaking", "toporlogy.execution.part_breaking", "toporlogy.core.phase_field"),
        (Evidence(T + "test_breaking.py::test_br4_a_long_crack", "analytic",
                  "largest load of a plate with an edge crack of 300 mm over that of K = sqrt(E G)", "0.997",
                  P + "FD_F07_breaking.md"),
         Evidence(T + "test_breaking.py::test_br1_br2_a_bar", "analytic",
                  "largest force of a bar over strength times its smallest section", "1.0086",
                  P + "FD_F07_breaking.md", ("False", "True")),
         Evidence(T + "test_breaking.py::test_br5_against_a_crack_band", "internal_oracle",
                  "largest force of a notched strip against a crack band on even cells, per cent", "+2.4",
                  P + "FD_F07_breaking.md")),
        "one brittle material in the plane or in space, cells of half the width of the crack or less, loads that grow "
        "together or supports that are moved",
        "How a real part breaks: no test was compared. Strength and energy scatter, and large parts are weaker. Metals "
        "that tear, cracks that close and several materials are not in it.",
        (Source("wu_2017"),)),
    Claim(
        "vibration_of_parts",
        "Modes and frequency responses of parts and frames with ties, points, masses and loads that act all the time, "
        "the largest amplitude of a band between two bounds.",
        "u = T z; det(T^T (K + K_s - w^2 M) T) = 0; H = C^T T [T^T ((1 + i eta) K + K_s - w^2 M) T]^-1 T^T B",
        P + "FD_D01_common_dynamics.md",
        ("linear_vibration", "modes_counted", "one_damping_for_all_modes"),
        ("toporlogy.fem.modal_analysis:structural_model", "toporlogy.fem.frequency_response:FrequencyResponse",
         "toporlogy.fem.mesh.stability:vibrating", "toporlogy.fem.mesh.swing:worst_instant",
         "toporlogy.execution.vibration:shake"),
        (Evidence(T + "test_common_dynamics.py::test_vr6_calculix", "external_solver",
                  "largest relative difference of six natural frequencies from C3D10 cells of CalculiX", "7e-5",
                  P + "FD_D01_common_dynamics.md"),
         Evidence(T + "test_common_dynamics.py::test_vr9_a_plate_of_thin_cells", "analytic",
                  "largest difference of five frequencies of a thin plate from the theory, per cent", "0.77",
                  P + "FD_D01_common_dynamics.md"),
         Evidence(T + "test_common_dynamics.py::test_vr2_a_beam_under_tension", "analytic",
                  "buckling load of a beam from the load at which its lowest frequency vanishes, relative", "2e-6",
                  P + "FD_D01_common_dynamics.md"),
         Evidence(T + "test_common_dynamics.py::test_vr5_two_forces_two_places", "internal_oracle",
                  "six modes and a static answer against direct solutions, per cent of the largest response", "0.98",
                  P + "FD_D01_common_dynamics.md")),
        "linear vibrations about a state at rest; small and large parts, modes counted up to 60 000 unknowns",
        "Damping is an input. No measured response was compared. The stresses are those at the natural frequencies, at "
        "the ends of the band and where a watched place moves most, not at every frequency.",
        (Source("craig_kurdila_2006"),)),
    Claim(
        "effective_cells",
        "Stiffness, thermal expansion and conductivity of a periodic cell of several materials are those of the "
        "discrete cell, by finite elements on a mesh and by iteration in Fourier space.",
        "C* = <eps(u_i) : C : eps(u_j)>, C* alpha* = <sigma_i : alpha>, k* = <grad T_i . k grad T_j>",
        P + "FD_M08_effective_cells.md",
        ("linear_elastic", "discrete_cell"),
        ("toporlogy.fem.rve", "toporlogy.fem.homogenization_fft", "toporlogy.fem.mesh.homogenization"),
        (Evidence(T + "test_rve.py::test_rv2_layers", "analytic",
                  "expansion of a laminate of three phases against the closed form, relative", "1.0e-13",
                  P + "FD_M08_effective_cells.md", ("fft", "mesh")),
         Evidence(T + "test_rve.py::test_rv6_levin", "analytic",
                  "expansion of two phases at random against Levin's relation, relative", "6.5e-14",
                  P + "FD_M08_effective_cells.md", ("shape0", "shape1")),
         Evidence(T + "test_rve.py::test_rv8_a_checkerboard", "analytic",
                  "conductivity of a checkerboard, 2 in theory", "2.000006", P + "FD_M08_effective_cells.md"),
         Evidence(T + "test_rve.py::test_rv3_rv4_two_solvers", "internal_oracle",
                  "stiffness in Fourier space against the mesh, relative", "5e-14", P + "FD_M08_effective_cells.md",
                  ("shape0", "shape1"))),
        "phases with contrasts up to 200, in the plane (plane stress) and in space",
        "Strength and yielding of a cell. How large a cell of a real material must be; small cells scatter less than "
        "they should. No measured composite was compared.", (Source("hashin_shtrikman_1963"),)),
    Claim(
        "numbers_that_scatter",
        "Scatter that is stated for the numbers of a file, or read from a table of specimens, is carried through the "
        "part correctly, and the share of draws that miss a limit comes with its interval.",
        "x = mean + L z sqrt(nu/chi2), S (1 + 1/n), nu = n - d for a table; P(miss) by Clopper-Pearson",
        P + "FD_V06_scatter.md",
        ("independent_scatter", "even_specimens"),
        ("toporlogy.execution.part_scatter:study_scatter", "toporlogy.configuration.scatter_section:Specimens",
         "toporlogy.optimization.uq:ParameterSpace"),
        (Evidence(T + "test_part_scatter.py::test_up2_up3_correlated_logarithms", "analytic",
                  "deviation of the logarithm of a stress from two correlated numbers, 0.1198 in theory", "0.1238",
                  P + "FD_V06_scatter.md"),
         Evidence(T + "test_part_scatter.py::test_up5_the_next_specimen", "analytic",
                  "next specimen above the 95 % quantile from a table of five, per cent", "5.2",
                  P + "FD_V06_scatter.md", ("5", "12")),
         Evidence(T + "test_part_scatter.py::test_up7_from_tests_to_a_part", "internal_oracle",
                  "laboratories of 40 whose interval holds the force of a part that was not tested", "39",
                  P + "FD_V06_scatter.md")),
        "independent draws; normal, lognormal and uniform numbers and tables of specimens",
        "The distributions are statements of the file, and none was measured. Rare events need many draws; one in a "
        "thousand needs 3688 without a miss."),
    Claim(
        "order_and_budget",
        "Three meshes or more whose cells are divided show the order of convergence of a number, and the interval of "
        "the grid convergence index holds the true value; where they show no order the error stays unknown.",
        "(f3 - f2)/(f2 - f1) = r21^p (r32^p - 1)/(r21^p - 1); u = 1.25 |f2 - f1|/(r21^p - 1)",
        P + "FD_V05_error_budget.md",
        ("linear_elastic",),
        ("toporlogy.core.error_budget:mesh_study", "toporlogy.fem.mesh.nested:halved",
         "toporlogy.execution.mesh_study:study_meshes"),
        (Evidence(T + "test_error_budget.py::test_eb5_a_tube_with_a_known_answer", "analytic",
                  "share of 112 studies of a thick tube whose interval holds the true value", "0.991",
                  P + "FD_V05_error_budget.md"),
         Evidence(T + "test_error_budget.py::test_eb7_a_sharp_corner", "analytic",
                  "observed order beside an inner corner, 1.089 in theory", "1.091", P + "FD_V05_error_budget.md"),
         Evidence(T + "test_error_budget.py::test_eb6_a_published_value", "published",
                  "NAFEMS LE1 on three meshes, half width of the interval, MPa", "0.041",
                  P + "FD_V05_error_budget.md")),
        "elastic parts in the plane; meshes divided from one coarse mesh",
        "An estimate is no bound. Meshes of a generator for three sizes follow no order. Time steps of a history with "
        "plastic flow seldom do."),
    Claim(
        "parts_that_touch",
        "Parts whose meshes do not fit press on each other, part, stick and slide by the law of Coulomb, within the "
        "error of the mesh.",
        "g_i >= 0, p_i >= 0, g_i p_i = 0; |t_i| <= mu p_i, t_i against the slip of the step (weighted by the mortar)",
        P + "FD_T03_contact.md",
        ("small_displacements", "linear_elastic", "coulomb_friction"),
        ("toporlogy.fem.mesh.touching:solve_touching", "toporlogy.fem.mesh.model:ElasticModel"),
        (Evidence(T + "test_touching.py::test_tf3_hertz", "analytic",
                  "largest pressure under a sphere and a cylinder, difference from Hertz, per cent", "0.43",
                  P + "FD_T03_contact.md", tuple(f"{p}-{e}" for p in ("axisymmetric", "strain")
                                                 for e in ("Q4", "Q9", "T6"))),
         Evidence(T + "test_touching.py::test_tf6_calculix", "external_solver",
                  "displacements of two blocks with friction against CalculiX, per cent", "1.29",
                  P + "FD_T03_contact.md", ("0.0-0.01", "0.3-0.03")),
         Evidence(T + "test_touching.py::test_tf7_a_press_fit", "analytic",
                  "pressure of a press fit against Lame", "1.8e-7", P + "FD_T03_contact.md", ("Q9-0.0001",)),
         Evidence(T + "test_touching.py::test_tf4_partial_slip", "analytic",
                  "half width of the part that sticks, 0.632 of the contact in theory", "0.641",
                  P + "FD_T03_contact.md"),
         Evidence(T + "test_far_sliding.py::test_fs4_a_tip_on_a_wave", "analytic",
                  "height of a round tip after riding up to 9 over a wave, off the envelope, share of the amplitude",
                  "7.5e-4", P + "FD_T03_far_sliding.md"),
         Evidence(T + "test_far_sliding.py::test_fs1_as_if_drawn_there", "internal_oracle",
                  "a block pushed over seven cells against one that is drawn there, tetrahedra", "2.1e-8",
                  P + "FD_T03_far_sliding.md", ("T10",))),
        "elastic parts, small strains and turns; the partners of the drawing, or found again where the faces slide far",
        "Contact with yielding, in histories or vibrations is not there, nor are parts that turn far while they touch. "
        "A tip that is pressed lightly rests on one node and takes its normal: the force along a wave was 6 % off with "
        "24 cells and 1.1 % with 96. No measured contact was compared.",
        (Source("alart_curnier_1991"), Source("hertz_1882"), Source("johnson_1985"))),
    Claim(
        "bolts_keep_their_length",
        "A bolt tightened by a force keeps its length, not its force, under all other loads, also when its plates "
        "part and when it yields.",
        "N = F0 + P k_b/(k_b + k_c) while the plates touch, N = P after that",
        P + "FD_T04_connections.md",
        ("small_displacements", "torque_makes_the_force"),
        ("toporlogy.fem.mesh.model:ElasticModel", "toporlogy.fem.mesh.part_history:PartHistory"),
        (Evidence(T + "test_connections.py::test_bj1_a_joint_that_opens", "analytic",
                  "tension of the bolt before and after its plates part, largest relative difference", "4.2e-7",
                  P + "FD_T04_connections.md"),
         Evidence(T + "test_connections.py::test_bj11_calculix", "external_solver",
                  "displacements of a rod tightened and then pulled, against CalculiX", "5.0e-8",
                  P + "FD_T04_connections.md"),
         Evidence(T + "test_connections.py::test_bj9_a_bolt_that_yields_loses_its_preload", "analytic",
                  "stress of a shank that was pulled beyond its yield stress and let back, MPa", "104.9",
                  P + "FD_T04_connections.md")),
        "ideal shanks that are cut where they are tightened; the force is known",
        "Threads, embedding and creep are not there, and the scatter of a torque is not in the result. No measured "
        "joint was compared.", (Source("nasa_std5020b_2021"),)),
    Claim(
        "parts_reduced_one_by_one",
        "Parts are reduced one by one and joined; every natural frequency of the whole lies between two bounds that "
        "need the small matrices only.",
        "nu_k <= lambda_k <= theta_k; nu_k of (K_V, M_V + theta_k l_c/(l_c - theta_k) R), R = C K_W^-1 C^T",
        P + "FD_D02_component_modes.md",
        ("linear_vibration", "modes_counted"),
        ("toporlogy.fem.component_modes:reduce_part", "toporlogy.fem.component_modes:join_parts",
         "toporlogy.fem.component_modes:synthesis"),
        (Evidence(T + "test_component_modes.py::test_cb5_a_free_beam_of_two_halves", "analytic",
                  "largest difference of four frequencies of a free beam from the closed form, per cent", "0.093",
                  P + "FD_D02_component_modes.md"),
         Evidence(T + "test_component_modes.py::test_cb3_cb10_bounds", "internal_oracle",
                  "frequencies of the whole that lie between their bounds, of 144, all; largest excess of the values "
                  "with eight modes for each part, per cent", "1.4", P + "FD_D02_component_modes.md",
                  tuple(f"{m}-{c}" for m in (0, 3, 8, 20) for c in ("H8", "T10", "three"))),
         Evidence(T + "test_component_modes.py::test_cb4b_a_band_with_a_proof", "internal_oracle",
                  "response of the joined parts against the whole, share of the largest", "3.8e-4",
                  P + "FD_D02_component_modes.md")),
        "linear vibrations of parts that hold still when their boundary is held; frequencies below the cutoff",
        "The bounds are about the discrete whole; the error of the meshes is another matter. For a response there is "
        "an estimate to first order and no bound. No measured assembly was compared.",
        (Source("craig_bampton_1968"), Source("guyan_1965"), Source("elssel_voss_2006"))),
    Claim(
        "interface_transfer",
        "Motions pass between two models by T and forces by its transpose, so that no work is lost, rigid motions "
        "arrive as they are and force and moment as they left, also across a gap.",
        "u_to = T u_from, f_from = T^T f_to; u(x) = u(y) + (d.t^a) du/ds^a - (d.n) (du/ds^a . n) t^a",
        P + "FD_C07_interface_map.md",
        ("isotropic_stiffness",),
        ("toporlogy.fem.interface_map:InterfaceMap", "toporlogy.fem.interface_map:interface_map",
         "toporlogy.fem.mesh.mortar:arms_over"),
        (Evidence(T + "test_interface_map.py::test_im4_a_wave", "analytic",
                  "order of the error of a smooth motion on another mesh, quadratic facets (linear 1.95 to 2.00)",
                  "2.97", P + "FD_C07_interface_map.md",
                  ("mortar-T4-1.8", "mortar-H8-1.8", "mortar-T10-2.7", "nearest-T4-1.8", "nearest-H8-1.8",
                   "nearest-T10-2.7")),
         Evidence(T + "test_interface_map.py::test_im1_im2_work_and_rigid_motions", "analytic",
                  "largest error of a rigid motion of size 1, with and without a gap, flat and curved faces", "4e-15",
                  P + "FD_C07_interface_map.md", ("T3", "T6", "Q4", "Q9", "T4", "T10", "H8")),
         Evidence(T + "test_interface_map.py::test_im5_two_systems_make_one", "internal_oracle",
                  "two halves of a bar coupled by the map against one model with a tie, displacements", "3e-13",
                  P + "FD_C07_interface_map.md")),
        "faces of cells with matching kinds of facets for the mean, any points for the nearest place; small turns",
        "No physics of an interface is in it: contact, a fluid and sound bring their own equations. Across a gap the "
        "face carries the other side as by rigid arms.",
        (Source("popp_2012"), Source("wohlmuth_2000"))),
    Claim(
        "walls_that_turn_far",
        "Thin cells follow plates and shells through large turns, over their largest load and, with a law that yields, "
        "to the load that a crooked panel carries.",
        "E_ij = (g_i g_j - G_i G_j)/2 at chosen places + M alpha, integral(M^T S) dV = 0 in every cell; the law sees "
        "sqrt(I + 2 E)",
        P + "FD_T06b_shells_shapes_stresses.md",
        ("isotropic_stiffness", "rigid_supports", "stress_free_start"),
        ("toporlogy.fem.mesh.thin_history:ThinHistory", "toporlogy.fem.mesh.solid_shell:ThinCells",
         "toporlogy.fem.mesh.part_history:PartHistory"),
        (Evidence(T + "test_shells_shapes_stresses.py::test_sh7_hinged_roofs", "published",
                  "largest load of a hinged roof 6.35 thick over the tabulated one", "0.9987",
                  P + "FD_T06b_shells_shapes_stresses.md", ("12.7-cells0-table0", "6.35-cells1-table1")),
         Evidence(T + "test_shells_shapes_stresses.py::test_sh8_a_roof_in_calculix", "external_solver",
                  "largest difference of the load along the path of the roof 12.7 thick from C3D20R cells of "
                  "CalculiX, per cent of the largest load", "1.17", P + "FD_T06b_shells_shapes_stresses.md"),
         Evidence(T + "test_shells_shapes_stresses.py::test_sh4_a_cantilever", "analytic",
                  "largest difference from the elastica, deflections up to two thirds of the length, per cent", "0.14",
                  P + "FD_T06b_shells_shapes_stresses.md"),
         Evidence(T + "test_shells_shapes_stresses.py::test_sh10_the_plastic_moment", "analytic",
                  "moment of a strip that has yielded all through, one cell across, over the theory", "1.1547",
                  P + "FD_T06b_shells_shapes_stresses.md", ("1-1.155-0.03", "2-1.0-0.02", "4-1.0-0.02"))),
        "eight-node cells, one or more across a wall 10 to 300 times as wide as thick",
        "No experiment was compared. The tables come from another shell element, and two solids agree with each other "
        "better than with them (2.5 %). A quarter of a part knows symmetric shapes only. One cell across a wall that "
        "yields in bending carries 15 % too much.",
        (Source("sze_2004"), Source("dvorkin_bathe_1984"), Source("betsch_stein_1995"), Source("simo_rifai_1990"),
         Source("magisano_2017"))),
    Claim(
        "stresses_before_the_loads",
        "A part starts from the balanced stress field that is nearest to the given one, and the part of the given "
        "field that was taken away is told.",
        "free strain -D^-1 s0, equilibrium without loads: the projection of s0 on the fields in balance in the norm of "
        "the energy",
        P + "FD_T06b_shells_shapes_stresses.md",
        ("isotropic_stiffness",),
        ("toporlogy.fem.mesh.part_history:PartHistory", "toporlogy.fem.mesh.part_history:Settled",
         "toporlogy.fem.mesh.measured:Measured"),
        (Evidence(T + "test_shells_shapes_stresses.py::test_rs2_what_a_free_strip_keeps", "analytic",
                  "stress left in the middle of a free strip against the field less its mean and linear part, over the "
                  "size of the field", "1.5e-8", P + "FD_T06b_shells_shapes_stresses.md"),
         Evidence(T + "test_shells_shapes_stresses.py::test_rs5_a_welded_panel_in_calculix", "external_solver",
                  "largest force of a panel with stresses along its welds, MPa of its section (CalculiX 222.9)",
                  "224.3", P + "FD_T06b_shells_shapes_stresses.md")),
        "stresses with elastic strains below a tenth; histories with small and large displacements",
        "A measurement of one component, or of a part of a section, says nothing of the others; they are taken as "
        "zero, and the balance takes away what does not fit. Linear calculations and buckling do not know these "
        "stresses. No measured field was compared.",
        (Source("duchon_1977"),)),
    Claim(
        "large_models",
        "The multigrid solver for general meshes gives the displacements and frequencies of the direct solvers, with a "
        "number of iterations that hardly grows with the size.",
        "conjugate gradients with smoothed aggregation on the rigid motions, quadratic cells over their linear ones",
        P + "GA6_multigrid.md",
        ("symmetric_positive",),
        ("toporlogy.solvers.amg", "toporlogy.fem.mesh.iterative", "toporlogy.fem.mesh.assembly",
         "toporlogy.fem.mesh.matrix_free"),
        (Evidence(T + "test_multigrid.py::test_mg2_same_as_direct", "external_solver",
                  "displacements against a direct solution (SuperLU), relative", "1e-11", P + "GA6_multigrid.md",
                  ("T3", "T6", "Q4", "Q9", "T4", "T10", "H8")),
         Evidence(T + "test_multigrid.py::test_mg7_natural_frequencies", "external_solver",
                  "frequencies against Lanczos with a factorization (ARPACK), relative", "7.4e-10",
                  P + "FD_S06_ladder.md", ("True", "False")),
         Evidence(T + "test_ladder.py::test_ld1_ld2_ld6_two_solvers", "external_solver",
                  "work of the load of a block with cubes 1000 times as stiff against a direct solution, relative",
                  "3.6e-10", P + "FD_S06_ladder.md", ("4-T10", "12-H8")),
         Evidence(T + "test_multigrid.py::test_mg3_iterations_do_not_grow", "internal_oracle",
                  "iterations for a block of 980 100 unknowns; 17 for 209 088", "18", P + "GA6_multigrid.md",
                  ("T10", "H8")),
         Evidence(T + "test_matrix_free.py::test_mf1_products", "internal_oracle",
                  "products worked out cell by cell against the assembled matrix, relative", "8.0e-15",
                  P + "FD_S03_matrix_free.md",
                  tuple(f"{e}-{k}" for e in ("T3", "T6", "T7", "Q4", "Q9", "T4", "T10", "T11", "H8")
                        for k in ("straight", "curved"))),
         Evidence(T + "test_matrix_free.py::test_mf3_the_level_is_the_condensed_matrix", "internal_oracle",
                  "condensed products of eight models with ties, points, bolts and oblique supports, relative",
                  "3.0e-14", P + "FD_S03_matrix_free.md",
                  ("tie", "rigid point", "elastic point", "sector", "bolt", "oblique", "flat", "plate"))),
        "blocks, slender beams, plates, ties, bolts, cyclic sectors; up to 3 149 280 unknowns",
        "Thin walls with one layer of cells and nearly incompressible material need several times as many iterations. "
        "Times were measured on one shared machine only.",
        (Source("vanek_1996"), Source("knyazev_2001"))),
    Claim(
        "directional_yield",
        "A part whose yield stress depends on the direction flows as Hill's law of 1948 says: strips cut at an angle, "
        "the thinning of a sheet, the limit load of a tube.",
        "q^2 = F (s22 - s33)^2 + G (s33 - s11)^2 + H (s11 - s22)^2 + 2 L s23^2 + 2 M s13^2 + 2 N s12^2 in the axes of "
        "the material, flow along the normal of q = yield stress",
        P + "FD_M02_directional_yield.md",
        ("small_strains", "isotropic_stiffness", "isotropic_hardening"),
        ("toporlogy.core.cyclic_plasticity:Hill48", "toporlogy.core.cyclic_plasticity:hill48_from_ratios",
         "toporlogy.core.cyclic_plasticity:hill48_from_yields", "toporlogy.core.plane_stress:PlaneStress"),
        (Evidence(T + "test_directional_yield.py::test_dy2_strips_at_an_angle", "analytic",
                  "elongation of strips at five angles against the flow rule, relative, at most", "1.2e-11",
                  P + "FD_M02_directional_yield.md",
                  tuple(f"{a}-{w}-{k}" for a in ("0.0", "25.0", "45.0", "70.0", "90.0") for w in ("plane", "space")
                        for k in ("sheet", "printed"))),
         Evidence(T + "test_directional_yield.py::"
                  "test_dy5_a_tube_of_a_metal_with_its_own_way_through_the_thickness", "analytic",
                  "largest pressure of a tube of an ideal metal with r = 0.4 over the formula", "0.9984",
                  P + "FD_M02_directional_yield.md", ("0.4", "1.0", "4.0")),
         Evidence(T + "test_directional_yield.py::test_dy4_a_part_that_is_turned_with_its_material", "internal_oracle",
                  "displacements of a part turned with its material, relative difference", "5.3e-16",
                  P + "FD_M02_directional_yield.md")),
        "strips, a plate with a hole, a tube; r-values from 0.4 to 4",
        "Whether Hill's law describes a given metal: for printed IN625 it missed the yield stress between the measured "
        "directions by 23 MPa on average (SB5b). No other program was used for comparison."),
    Claim(
        "state_on_another_mesh",
        "A history that changes its mesh on the way goes on as if it had used the new mesh from the start, up to an "
        "error that falls with the cells and that the change itself reports.",
        "elastic strain moved, eps_p = eps_p(x) + dev(eps(u) - eps(x)) where the material has yielded, Fp = exp(-e) F; "
        "then one step at constant loads",
        P + "FD_M05_large_plasticity_and_transfer.md",
        ("meshes_of_the_unloaded_shape", "isotropic_stiffness"),
        ("toporlogy.fem.mesh.transfer:transfer_state", "toporlogy.fem.mesh.part_history:PartHistory"),
        (Evidence(T + "test_state_transfer.py::test_ts2_an_even_state_is_moved_exactly", "analytic",
                  "an even state under twelve laws from crooked T10 to crooked H8 cells, largest difference", "1.2e-10",
                  P + "FD_M05_large_plasticity_and_transfer.md",
                  ("J2", "Chaboche", "Drucker-Prager", "Perzyna", "creep", "J2, plane stress", "J2, large",
                   "J2, large, plane strain", "J2, large, plane stress", "Perzyna, large", "pores, large",
                   "viscoelastic, large")),
         Evidence(T + "test_state_transfer.py::test_ts4_a_finer_mesh_goes_on", "internal_oracle",
                  "force, plastic volume and stored energy at the end against the fine mesh from the start, per "
                  "cent, at most", "0.18", P + "FD_M05_large_plasticity_and_transfer.md",
                  ("small", "large", "plane stress"))),
        "an L with a sharp corner, a block of two materials with a temperature, a ring; T6, T10, H8, Q9 cells",
        "Right after the change the state differs by 2 to 6 per cent on these meshes. Nothing is moved for a law whose "
        "crack band differs from cell to cell."),
    Claim(
        "first_terms_of_large_displacements",
        "What large displacements would change first is calculated from a linear solution and its factors: how much "
        "further the loads move, how much the largest stress changes, and what pressures add that turn.",
        "u = L u1 + L^2 u2 + L^3 u3: K u2 = -(int B' D (H1'H1)/2 + grad N' H1 S1), then the same with u2; "
        "softer = (f u2 + f u3)/(f u1)",
        P + "FD_V01b_assumptions_and_sources.md",
        ("linear_elastic", "first_three_terms"),
        ("toporlogy.fem.mesh.second_order:second_order",),
        (Evidence(T + "test_assumptions.py::test_as1_the_terms_against_whole_solutions", "gradient",
                  "second and third term against solutions of a separately written energy with four sizes of the load, "
                  "largest difference", "2.9e-08", P + "FD_V01b_assumptions_and_sources.md",
                  ("stress", "strain", "solid", "ring", "cells")),
         Evidence(T + "test_assumptions.py::test_as2_closed_forms_of_beams", "analytic",
                  "second term of a strut; 0.05922 from beam theory", "0.05924",
                  P + "FD_V01b_assumptions_and_sources.md"),
         Evidence(T + "test_assumptions.py::test_as5_a_ring_in_water", "analytic",
                  "share of the turning of a pressure on a thin ring; 2/9 from its two buckling pressures", "0.2221",
                  P + "FD_V01b_assumptions_and_sources.md")),
        "beams, struts, rings, a solid, a warm ring; changes up to a tenth",
        "Shells with many buckling shapes at nearly the same load. The third term is missing for models with reference "
        "points, and nothing is calculated after an iterative solution."),
    Claim(
        "material_calibration",
        "toporlogy calibrate finds the numbers of a law from the tests of a material by weighted least squares with "
        "error bars of the right size, and names the numbers that the tests do not determine instead of writing a "
        "card.",
        "min over theta of the sum of ((law(theta) - stress) / scatter)^2; covariance (J^T J)^-1 with J the derivative "
        "of the answers of the law; bars from the rate equations, exactly between their points",
        P + "FD_M07_calibration.md",
        ("the_law_is_right", "independent_scatter", "even_specimens"),
        ("toporlogy.optimization.calibration", "toporlogy.optimization.identification:identify",
         "toporlogy.configuration.calibration_file", "toporlogy.execution.calibrate"),
        (Evidence(T + "test_calibration.py::test_cl5_two_other_ways_to_fit", "analytic",
                  "numbers against the normal equations or MINPACK on closed forms, in error bars", "1.1e-04",
                  P + "FD_M07_calibration.md", ("mooney_rivlin", "yeoh", "gent", "ogden")),
         Evidence(T + "test_calibration.py::test_cl4_error_bars_are_as_large_as_they_should_be", "analytic",
                  "mean square distance from the truth over 60 draws, Yeoh with three numbers, expected 3", "3.14",
                  P + "FD_M07_calibration.md", ("mooney_rivlin", "yeoh")),
         Evidence(T + "test_calibration.py::test_cl13_the_spacing_of_the_points_does_not_matter", "analytic",
                  "stress of a bar strained back and forth against the rate equations integrated by SciPy, MPa",
                  "3.1e-10", P + "FD_M07_calibration.md"),
         Evidence(T + "test_calibration.py::test_cl6_what_the_tests_cannot_tell", "internal_oracle",
                  "sets of tests that do not determine all numbers; none got a card", "4",
                  P + "FD_M07_calibration.md",
                  ("Poisson's ratio of a bar", "a bar that does not yield", "a wide strip alone",
                   "the bulk modulus of a rubber")),
         Evidence(T + "test_calibration.py::test_cl9_the_card_in_a_part", "internal_oracle",
                  "force on a cell that uses the card against the law of the fit, relative, at most", "1e-7",
                  P + "FD_M07_calibration.md",
                  ("mooney_rivlin", "yeoh", "gent", "arruda_boyce", "ogden", "j2", "chaboche"))),
        "invented data of five laws of rubber and two of metals, up to eight numbers and 90 points",
        "Any measured material. Errors that run along a whole curve, rates, temperatures, damage by the first stretch, "
        "specimens that neck or bulge."),
    Claim(
        "drawn_meshes",
        "Drawings of lines, arcs, ellipses and splines are meshed with a smallest angle that is kept, named sides that "
        "are exactly the drawn ones, and the convergence orders of the cells.",
        "Delaunay refinement until no angle is below 28 degrees; nodes of curved cells on the arcs",
        P + "GA2_planar_mesher.md",
        ("corners_of_60_degrees",),
        ("toporlogy.fem.mesh.planar:mesh_outline", "toporlogy.core.drawing", "toporlogy.core.curves"),
        (Evidence(T + "test_planar_mesher.py::test_pm2_random_drawings", "analytic",
                  "150 random drawings: areas, sides, Euler's number; smallest angle without sharper corners, degrees",
                  "28", P + "GA2_planar_mesher.md", tuple("0123456789")),
         Evidence(T + "test_planar_mesher.py::test_pm5_thick_cylinder", "analytic",
                  "order of the energy error in a thick cylinder, T6 (theory: 2)", "2.02", P + "GA2_planar_mesher.md",
                  ("T3", "T6", "Q4", "Q9")),
         Evidence(T + "test_curves.py::test_cu5_elliptic_hole", "analytic",
                  "stress at an elliptic hole in a wide plate, exact 5", "5.007", P + "GA8_curves.md", ("2.0", "0.5")),
         Evidence(T + "test_curves.py::test_cu2_order_of_the_distance", "analytic",
                  "order in which arcs approach an ellipse (theory: 3), finest pair", "3.03", P + "GA8_curves.md",
                  study="order")),
        "plane T3, T6, Q4, Q9; the solids that are swept or turned from them",
        "Ruppert's proof ends at 20.7 degrees; that the refinement comes to an end at 28 is an experience.",
        (Source("ruppert_1995"), Source("shewchuk_2002"),
         Source("meek_walton_1995"))),
    Claim(
        "filled_solids",
        "A solid that is joined and cut from shapes is filled with tetrahedra that fit together and follow its faces "
        "and edges, and a thick sphere made this way has the displacement of Lamé's solution.",
        "isosurface stuffing on the body-centred lattice: dihedral angles from 9.32 to 161.64 degrees before the edges "
        "are drawn in; u_r = p a^3/(b^3 - a^3) ((1 - 2 nu) r + (1 + nu) b^3/(2 r^2))/E",
        P + "GA3_solid_meshes.md",
        ("walls_of_one_cell",),
        ("toporlogy.fem.mesh.stuffing:tetrahedra", "toporlogy.fem.mesh.creases", "toporlogy.solids"),
        (Evidence(T + "test_solid_meshes.py::test_sm4_random_bodies", "analytic",
                  "60 random bodies without drawn edges: cells fit together, boundary nodes on the surface, smallest "
                  "dihedral angle allowed by the theorem, degrees", "9.32", P + "GA3_solid_meshes.md",
                  ("0", "1", "2", "3", "4", "5")),
         Evidence(T + "test_solid_meshes.py::test_sm6_thick_sphere", "analytic",
                  "displacement of a thick sphere under pressure with five T10 through the wall, per cent", "0.2",
                  P + "GA3_solid_meshes.md"),
         Evidence(T + "test_solid_meshes.py::test_sm11_sharp_edges", "analytic",
                  "facets that lie on a plane face of the body, per cent, at least", "98.5",
                  P + "GA3_solid_meshes.md", ("box", "angle"))),
        "T4 and T10 on a uniform lattice; faces, round edges and corners of 40 degrees or more",
        "The bounds of the angles next to drawn edges (smallest measured: 6.5 degrees). In one of twelve bodies two of "
        "about 270 crossing element edges were left. Walls thinner than a cell get holes; a mesh that lost a tenth of "
        "the volume is refused.",
        (Source("labelle_shewchuk_2007", "lattice, thresholds, parity rule"),)),
    Claim(
        "public_benchmarks",
        "Analysis files reach the published values of four NAFEMS benchmarks for stresses and natural frequencies, and "
        "the converged values that another code gives for them.",
        "LE1, LE10, LE11: a stress at a point; FV32: six frequencies",
        P + "GA10_benchmarks.md",
        ("statements_at_second_hand",),
        ("toporlogy.execution.analyse:run_analysis", "toporlogy.configuration.analysis:read_analysis",
         "toporlogy.fem.mesh.model:ElasticModel"),
        (Evidence(T + "test_fe_benchmarks.py::test_bm1_to_bm4_nafems_stress_and_temperature", "published",
                  "stress of LE1 in MPa (target 92.7)", "92.61", P + "GA10_benchmarks.md",
                  ("nafems_le1", "nafems_le10", "nafems_le11")),
         Evidence(T + "test_fe_benchmarks.py::test_bm5_nafems_frequencies", "published",
                  "first frequency of FV32 in Hz (target 44.623)", "44.618", P + "GA10_benchmarks.md"),
         Evidence(T + "test_fe_benchmarks.py::test_bm6_references_by_ngsolve", "external_solver",
                  "NGSolve with cells of high order: stress of LE1 in MPa", "92.658", P + "GA10_benchmarks.md",
                  ("le1", "le10", "le11", "fv32"), shares=("NumPy, SciPy's eigsh for the frequencies",))),
        "one mesh for each file, LE1 refined by the estimated error",
        "LE10 is 1.8 % away on the mesh of the file. The target of LE11 is itself 0.6 % away from the converged value. "
        "Benchmarks for plasticity, contact and shells."),
    Claim(
        "heat_in_parts",
        "Steady conduction with held temperatures, convection, heat flows and sources on a general mesh gives exact "
        "and independent solutions, a balance of the heat, and the stresses of a hot part.",
        "-div(k grad T) = s, k dT/dn = q + h (T_air - T); strain alpha (T - T_ref)",
        P + "GA9_heat_and_fields.md",
        ("steady_heat", "constant_heat_properties"),
        ("toporlogy.fem.mesh.heat_model:HeatModel", "toporlogy.fem.mesh.problem:HeatProblem"),
        (Evidence(T + "test_heat_analysis.py::test_he1_convection_from_a_plate", "analytic",
                  "temperature of NAFEMS T4 with T6; the exact series gives 18.2538", "18.2536",
                  P + "GA9_heat_and_fields.md", ("T3", "T6", "Q4", "Q9")),
         Evidence(T + "test_heat_analysis.py::test_he2_error_estimate_and_order", "analytic",
                  "order of the error of the heat flux in a pipe with T6 (theory: 2)", "2.09",
                  P + "GA9_heat_and_fields.md", study="order"),
         Evidence(T + "test_heat_analysis.py::test_he4_thermal_stress_of_a_pipe", "analytic",
                  "hoop stress of a hot pipe against the closed formula, per cent of the largest", "0.2",
                  P + "GA9_heat_and_fields.md"),
         Evidence(T + "test_fe_benchmarks.py::test_bm7_heat_in_calculix", "external_solver",
                  "temperatures against CalculiX on the same irregular mesh, relative", "2.5e-7",
                  P + "GA10_benchmarks.md", ("False", "True"), shares=("the mesh file is written by this library",))),
        "T3, T6, Q4, Q9, T10; plane and solid parts",
        "Radiation, melting. Convection differs by 9e-4 from CalculiX, which integrates it with three points per "
        "face."),
    Claim(
        "heat_in_time",
        "The temperatures of a part in time, with a conductivity and a heat capacity that may depend on the "
        "temperature, agree with exact series, with another method and with CalculiX, and the heat that enters is the "
        "heat that is stored.",
        "d/dt int C dT = div(k(T) grad T) + s, backward Euler in the enthalpy",
        P + "FD_H01_heat.md",
        ("boundaries_from_the_start", "constant_heat_capacity_of_mass", "no_latent_heat"),
        ("toporlogy.fem.mesh.heat_model:HeatModel", "toporlogy.fem.mesh.nonlinear_heat:NonlinearHeat"),
        (Evidence(T + "test_heat_in_time.py::test_hl2_pipe_with_a_table", "analytic",
                  "steady temperatures of a pipe with k(T) and convection, relative", "8.8e-8", P + "FD_H01_heat.md"),
         Evidence(T + "test_heat_in_time.py::test_hl4_slab_against_the_series", "analytic",
                  "slab that is suddenly heated, per cent of the jump", "0.27", P + "FD_H01_heat.md", ("None", "1.0")),
         Evidence(T + "test_heat_in_time.py::test_hl5_order_of_the_steps", "analytic",
                  "ratio of the errors for steps half as long (theory: 2)", "1.99", P + "FD_H01_heat.md"),
         Evidence(T + "test_heat_in_time.py::test_hl6_two_materials_against_finite_volumes", "internal_oracle",
                  "two materials with k(T) and c(T) against finite volumes with SciPy's BDF, per cent of the range",
                  "0.13", P + "FD_H01_heat.md"),
         Evidence(T + "test_heat_in_time.py::test_hl7_heat_in_every_step", "analytic",
                  "stored heat of the whole run against an integral over the part, relative", "4.4e-16",
                  P + "FD_H01_heat.md"),
         Evidence(T + "test_heat_in_time.py::test_hl8_calculix", "external_solver",
                  "k(T) and c(T) in time against CalculiX on the same irregular mesh, per cent of the range", "0.16",
                  P + "FD_H01_heat.md", shares=("the mesh file is written by this library",))),
        "Q4, Q9, T6 and T10; plane parts, a body of revolution in the steady state, one solid mesh in time",
        "Whether a table describes a real alloy; no measured temperature was compared. Just after a sudden change the "
        "calculated temperature can overshoot where the cells are too large for the steps; that is recorded, not "
        "avoided."),
    Claim(
        "thermal_stress",
        "A warm part whose expansion, modulus and yield stress depend on the temperature has no stress when it is "
        "free, and the stresses and displacements of closed solutions and of CalculiX when it is not.",
        "strain = int_{T_ref}^{T} alpha dT, sigma = D(T) (eps - strain)",
        P + "FD_H02_thermal_stress.md",
        ("small_displacements", "constant_poisson", "one_stiffness_per_cell", "stiffness_of_one_state"),
        ("toporlogy.fem.mesh.model:ElasticModel", "toporlogy.configuration.analysis:Analysis"),
        (Evidence(T + "test_thermal_stress.py::test_hq1_free_parts", "analytic",
                  "largest stress in free parts over E alpha dT", "8.3e-13", P + "FD_H02_thermal_stress.md"),
         Evidence(T + "test_thermal_stress.py::test_hq3_ring", "analytic",
                  "hoop stress of a hot ring with alpha(T), and with E(T) too, per cent of the largest", "0.34",
                  P + "FD_H02_thermal_stress.md", ("False", "True")),
         Evidence(T + "test_thermal_stress.py::test_hq4_calculix", "external_solver",
                  "displacements against CalculiX on the same irregular mesh, per cent of the largest", "0.30",
                  P + "FD_H02_thermal_stress.md", shares=("the mesh file is written by this library",
                                                          "the temperatures of the nodes are ours")),
         Evidence(T + "test_thermal_stress.py::test_hq10_two_materials", "analytic",
                  "curvature of a strip of two materials against beam theory, per cent", "0.016",
                  P + "FD_H02_thermal_stress.md"),
         Evidence(T + "test_thermal_stress.py::test_hq11_cells_of_different_stiffness", "analytic",
                  "order of the error from one stiffness per cell (theory: 2)", "2.00",
                  P + "FD_H02_thermal_stress.md")),
        "Q9, T6, T10; plane parts, a body of revolution, one solid; histories with alpha(T) only",
        "Creep and other laws that act over time in a hot part; a Poisson's ratio that changes; a measured part."),
    Claim(
        "part_life",
        "The damage of a programme of loads in an elastic part is that of its load cases added with their factors, in "
        "a part that has yielded that of its finished states: the cycles are counted as two published codes count "
        "them, and the place and the plane are the worst ones.",
        "sigma(t) = sum_c f_c(t) sigma_c; D = sum n_i / N(s_i); count(B1 n1 times, ...) = sum (n_b - 1) count(B_b) + "
        "count(B1 B2 ...)",
        P + "FD_F03_life.md",
        ("elastic_cycles", "miner", "plane_of_the_material", "programme_repeats"),
        ("toporlogy.core.fatigue:closed_cycles", "toporlogy.fem.mesh.life:part_life",
         "toporlogy.execution.part_fatigue:worst_life"),
        (Evidence(T + "test_part_life.py::test_lp2_repeated_histories_in_two_other_codes", "external_solver",
                  "difference of the counted ranges and means of 300 repeated histories to rainflow and fatpack", "0",
                  P + "FD_F03_life.md"),
         Evidence(T + "test_part_life.py::test_lp3_blocks_and_a_written_out_programme", "internal_oracle",
                  "difference to 300 programmes written out block by block", "0", P + "FD_F03_life.md"),
         Evidence(T + "test_part_life.py::test_lp5_a_record_against_another_code", "external_solver",
                  "damage of a bar under a record of 400 states against fatpack, relative", "2.3e-13",
                  P + "FD_F03_life.md", shares=("the stress of the bar is ours",)),
         Evidence(T + "test_life_from_states.py::test_lh2_yielded_once", "internal_oracle",
                  "programmes that a notched bar bears after an overload, as counted by hand from its states", "5747",
                  P + "FD_T07_life_from_states.md"),
         Evidence(T + "test_part_life.py::test_lp7_out_of_phase", "analytic",
                  "amplitude of the worst plane under tension and shear out of phase, relative", "5.6e-6",
                  P + "FD_F03_life.md", ("100.0-80.0", "100.0-40.0", "60.0-90.0")),
         Evidence(T + "test_part_life.py::test_lp9_finer_cells_and_the_interval", "analytic",
                  "life at the edge of a hole over the exact one, finest mesh", "0.9895", P + "FD_F03_life.md",
                  ("1.0-45-2.0-1.0", "0.4-20-1.0-0.3", "0.2-10-1.0-0.12", "0.1-5-1.0-0.05", "0.05-2.5-1.0-0.02"))),
        "plane parts in T6 and Q9; stresses without a mesh for shear and for loads out of phase",
        "The life of a real part: the curves are invented and no measured life was compared. Effects of the order of "
        "the loads, local yielding, cracks that grow, surfaces, welds and heat."),
    Claim(
        "cad_meshes",
        "The solid of a STEP file is meshed with its volume, its faces, its bodies and its unit, or not at all; cells "
        "whose size changes from place to place reach the same estimated error with a sixth of the unknowns.",
        "V_mesh = V, A_mesh(face) = A(face) within 2 %",
        P + "FD_C05_cad_meshes.md",
        ("kernel_of_gmsh", "sound_geometry"),
        ("toporlogy.fem.mesh.cad:cad_mesh", "toporlogy.fem.mesh.cad_worker"),
        (Evidence(T + "test_cad_meshes.py::test_cm1_volumes_and_areas", "analytic",
                  "volumes of nine solids in curved T10 cells against closed forms, worst relative difference",
                  "1.2e-4", P + "FD_C05_cad_meshes.md",
                  ("cylinder", "plate", "holed", "octant", "frustum", "torus", "rib", "sheet", "pinned"),
                  shares=("gmsh wrote the files that gmsh reads",)),
         Evidence(T + "test_cad_meshes.py::test_cm8_a_hollow_sphere", "analytic",
                  "hoop stress at the inside of a hollow sphere against Lame, worst node, per cent", "0.98",
                  P + "FD_C05_cad_meshes.md"),
         Evidence(T + "test_cad_meshes.py::test_cm7_refinement_with_graded_cells", "internal_oracle",
                  "unknowns with graded cells over those with cells of one size, estimated error 3 %", "0.166",
                  P + "FD_C05_cad_meshes.md")),
        "solids of planes, cylinders, cones, spheres and tori; T4 and T10; gmsh 5.0.0",
        "Files of other CAD programs, geometry with gaps, free-form surfaces, thin walls with more than one layer."),
    Claim(
        "nearly_incompressible",
        "Cells whose change of volume is replaced by its projection on a constant (Q4, H8) or a linear function (Q9, "
        "T7, T11) stay as accurate when the material hardly changes its volume, at small and at large strains.",
        "Theta = projection of det F in each cell; W(F_bar) with F_bar = (Theta / det F)^(1/3) F; forces and tangent "
        "derived from that energy",
        P + "FD_M03_rubber.md",
        ("isotropic_or_volume_keeping", "slightly_curved_cells", "not_the_plain_triangles"),
        ("toporlogy.fem.mesh.kernels:mean_volume", "toporlogy.fem.mesh.kernels:volume_degrees",
         "toporlogy.fem.mesh.history:HistoryProblem", "toporlogy.fem.mesh.model:ElasticModel"),
        (Evidence(T + "test_rubber.py::test_ru8_the_same_cells_in_ngsolve", "external_solver",
                  "forces of a pad pressed by 20 % and sheared by 30 % against NGSolve on the same cells, relative",
                  "2.2e-14", P + "FD_M03_rubber.md", ("H8", "T11"), shares=("the corners of the cells",)),
         Evidence(T + "test_rubber.py::test_ru7_cook_in_ngsolve", "external_solver",
                  "Cook's membrane at large strains against NGSolve on its own mesh, T7, percent", "0.62",
                  P + "FD_M03_rubber.md", ("2.0", "5000.0")),
         Evidence(T + "test_rubber.py::test_ru6_a_spinning_tube", "analytic",
                  "mean stress of a turning tube with a Poisson's ratio of 0.4999, T7, percent", "0.301",
                  P + "FD_M03_rubber.md", ("Q4", "Q9", "T7")),
         Evidence(T + "test_rubber.py::test_ru2_forces_and_tangents_by_other_derivatives", "gradient",
                  "forces against derivatives of the energy written again in torch, relative", "2.1e-15",
                  P + "FD_M03_rubber.md", tuple(f"{e}-{w}" for e in ("Q4", "Q9", "T7", "H8", "T11")
                                                for w in ("all", "some"))),
         Evidence(T + "test_rubber.py::test_ru5_the_error_stops_growing", "internal_oracle",
                  "stiffness of a bonded pad with a Poisson's ratio of 0.499999 against a fine mesh, Q9, percent",
                  "0.76", P + "FD_M03_rubber.md")),
        "plane parts and small bodies; bulk modulus up to 1e5 times the shear modulus",
        "A measured piece of rubber. Bodies of revolution at large strains, shells, softening after the first stretch, "
        "tearing."),
    Claim(
        "measures_of_a_cad_part",
        "Volume, area, centre and second moments of a CAD part are those of its exact surfaces, and come with a bound "
        "that covers their error, also where the kernel's own integration is wrong without saying so.",
        "V = 1/3 integral(x . n dA) over the trimmed faces, integrated twice with rules of different degree",
        P + "GP_G1_geometry.md",
        ("sound_geometry", "kernel_of_opencascade", "perfect_shape"),
        ("toporlogy.cad.model", "toporlogy.cad.measures", "toporlogy.cad.splines"),
        (Evidence(T + "test_cad_geometry.py::test_gm1_volume_area_centre_and_second_moments", "analytic",
                  "volume, area, centre and second moments of 14 parts against closed forms, worst", "1e-11",
                  P + "GP_G1_geometry.md",
                  ("box", "plate with a hole", "ball", "ring", "frustum", "cone with a tip", "hollow ball", "tube",
                  "two crossed rods",
                   "rounded box", "elliptic prism", "ball of splines", "plate with five holes", "two boxes")),
         Evidence(T + "test_cad_geometry.py::test_gm7_the_error_that_is_said_covers_the_true_one", "analytic",
                  "parts whose true error is larger than the bound that is given", "0", P + "GP_G1_geometry.md"),
         Evidence(T + "test_cad_files.py::test_fr4_and_rt3_measures_from_the_text_alone", "internal_oracle",
                  "the same measures from the text of the STEP file, without a kernel, worst", "1e-10",
                  P + "GP_G2_files.md",
                  ("box", "plate with a hole", "ball", "ring", "frustum", "cone with a tip", "hollow ball", "tube",
                  "two crossed rods",
                   "rounded box", "plate with five holes", "two boxes"))),
        "sound solids of planes, cylinders, cones, balls, rings and splines",
        "Whether the file is the part that is built."),
    Claim(
        "faces_found_again",
        "A face that was named once is found again after the drawing has changed, or it is refused; it is never "
        "taken for another one. So a load does not move to an unrelated face.",
        "the face whose form, place, size and neighbours fit within what the change allows, if it is the only one",
        P + "GP_G3_identity.md",
        ("sound_geometry", "kernel_of_opencascade", "faces_known_by_form_and_place"),
        ("toporlogy.cad.identity", "toporlogy.cad.adjacency"),
        (Evidence(T + "test_cad_identity.py::test_id1_no_wrong_face_in_random_changes", "analytic",
                  "wrong faces in 800 random changes of eight drawings whose roles are known by construction", "0",
                  P + "GP_G3_identity.md",
                  ("plate with four holes", "angle bracket", "stepped shaft", "channel with a rib", "housing",
                   "five sides", "flange", "slotted tee")),
         Evidence(T + "test_cad_identity.py::test_id5_the_names_of_freecad", "external_solver",
                  "faces with FreeCAD's own names in 30 random brackets that were given to another face", "0",
                  P + "GP_G3_identity.md")),
        "dimensions that change, holes that come and go, faces that are divided or joined",
        "95.6 % of the faces were found; the others were refused, and somebody has to name them again. Free-form faces "
        "that all look alike."),
    Claim(
        "features_of_a_drawing",
        "Holes, pockets, ribs, bosses, fillets and chamfers of a CAD part are found from its faces with their sizes, "
        "and "
        "nothing is called a feature that was not drawn.",
        "patterns in the graph of the faces, whose edges know the angle of the material",
        P + "GP_G4_features.md",
        ("sound_geometry", "kernel_of_opencascade"),
        ("toporlogy.cad.features", "toporlogy.cad.adjacency", "toporlogy.cad.fitting", "toporlogy.cad.sheets"),
        (Evidence(T + "test_cad_features.py::test_fe1_random_plates", "analytic",
                  "features of 200 random plates that were missed or invented, of 2503", "0", P + "GP_G4_features.md",
                  ("0", "1", "2", "3", "4", "5", "6", "7", "8", "9")),
         Evidence(T + "test_cad_features.py::test_fe2_random_turned_parts", "analytic",
                  "features of 100 random turned parts that were missed or invented", "0", P + "GP_G4_features.md")),
        "17 kinds of features on plates, blocks and turned parts, also written as splines and in quarters",
        "Features that cross each other in ways that no sample had. On 100 parts of others 40 features were judged by "
        "eye, not against a drawing."),
    Claim(
        "a_simpler_model_and_its_range",
        "A beam or a shell in the place of a solid comes with a range for its deflections and frequencies, and the "
        "answer of the solid lies in it for at least nine of ten parts that the rule has never seen.",
        "doubt = sum of w_i times the share of the strain energy where such a model fails; w fitted to 40 parts",
        P + "GP_G6d_idealization.md",
        ("small_displacements", "linear_elastic", "thin_walls_and_long_bars", "kernel_of_opencascade"),
        ("toporlogy.workflow.idealize", "toporlogy.workflow.thin", "toporlogy.workflow.slender"),
        (Evidence(T + "test_workflow_idealize.py::test_im2_im3_held_back", "internal_oracle",
                  "answers of 28 parts that no weight has seen, inside of their range, the lowest share, per cent",
                  "91",
                  P + "GP_G6d_idealization.md", ("GP_G6d_held_back.json", "GP_G6d_unseen.json")),
         Evidence(T + "test_cross_sections.py::test_sc3_six_sections_by_another_program", "external_solver",
                  "constants of six sections, which the beams stand on, against sectionproperties, worst (warping "
                  "constant 0.81 %)", "0.26 %", P + "GP_G6_sections.md")),
        "prismatic and conical parts of 14 families, one end held, deflections and frequencies",
        "The weights are a fit and no theory. No stresses, no holes, no curved axes; both ends held was tried "
        "afterwards "
        "(research direction R1)."),
    Claim(
        "input_files_of_other_programs",
        "Input files of Abaqus and CalculiX and bulk data of Nastran become the same model here, and every word that "
        "is "
        "not understood stands in a report.",
        "K u = f with the numbering, the sections, the equations and the steps of the file",
        P + "GP_G9b_input_files.md",
        ("small_displacements", "linear_elastic"),
        ("toporlogy.exchange.abaqus", "toporlogy.exchange.nastran", "toporlogy.exchange.solving",
         "toporlogy.exchange.model"),
        (Evidence(T + "test_exchange_inp.py::test_in1_in2_solids", "external_solver",
                  "displacements of solids of seven kinds against CalculiX on the same file, at most", "2e-6",
                  P + "GP_G9b_input_files.md", ("C3D4", "C3D10", "C3D8", "C3D20", "C3D20R", "C3D6", "C3D15")),
         Evidence(T + "test_exchange_bdf.py::test_nb4_nb5_results_of_msc_and_nx", "published",
                  "80 sums of supports in result files of MSC and NX Nastran, worst difference", "1.3e-7",
                  P + "GP_G9c_nastran.md")),
        "statics, natural frequencies and buckling of solids, shells, beams, springs and masses",
        "Contact, plasticity and large displacements of a file are read into the model and named, not solved from it. "
        "Abaqus and Nastran themselves were not at hand."),
    Claim(
        "dimensions_as_variables",
        "The dimensions of a CAD part are variables of an optimization: the responses are differentiated along the "
        "motion "
        "that a dimension gives the faces, and the final part keeps its limits in another program on another mesh.",
        "dR/dp = dR/dX . V(p), V from the difference of the surfaces of two drawings",
        P + "GP_G11b_derivatives_by_dimensions.md",
        ("small_displacements", "linear_elastic", "faces_stay_the_same", "kernel_of_opencascade", "elastic_cycles"),
        ("toporlogy.workflow.cad_motion", "toporlogy.workflow.part_study", "toporlogy.optimization.shape_modes",
         "toporlogy.cad.parameters"),
        (Evidence(T + "test_cad_motion.py::test_cm3_taylor_remainders", "gradient",
                  "lowest order of the Taylor remainder of five responses on four parts", "1.99",
                  P + "GP_G11b_derivatives_by_dimensions.md",
                  ("column-20.0", "bracket-14.0", "journal-14.0", "hanger-12.0")),
         Evidence(T + "test_part_study.py::test_ps1_ps2_limits_by_two_programs", "external_solver",
                  "largest use of a limit by five final parts in Netgen and NGSolve", "1.0056",
                  P + "GP_G11c_parts_by_dimensions.md", ("A", "B", "C", "D", "E")),
         Evidence(T + "test_part_study.py::test_ps4_the_column_against_statics", "analytic",
                  "mass of the lightest column over the least that equilibrium allows", "1.017",
                  P + "GP_G11c_parts_by_dimensions.md")),
        "parts from templates and FreeCAD documents; stress, compliance, frequency, buckling, high cycle fatigue",
        "Local minima. A comparison with new meshes scatters as much as a rib changes the answer; there the derivative "
        "was judged by cells of the third degree of another program (1.3 %). Holes that open or close (research "
        "direction R5)."),
    Claim(
        "a_density_as_a_cad_solid",
        "A finished density becomes one valid CAD solid with the exact planes and bores of the drawing, whose "
        "compliance "
        "and first frequency two other programs calculate alike.",
        "dual contouring, one bicubic patch for each quadrilateral, exact faces by Boolean operations; v_n = c (e / "
        "mean e - 1)",
        P + "GP_G10d_judged_by_mechanics.md",
        ("small_displacements", "linear_elastic", "grey_is_made_up", "kernel_of_opencascade"),
        ("toporlogy.workflow.rebuild", "toporlogy.workflow.reshape", "toporlogy.cad.reconstruct",
         "toporlogy.cad.patches", "toporlogy.post.dual_surface"),
        (Evidence(T + "test_reshape.py::test_mj3_the_correction_by_two_programs", "external_solver",
                  "compliances of ten solids in Netgen and NGSolve against ours, worst", "0.53 %",
                  P + "GP_G10d_judged_by_mechanics.md",
                  ("cantilever", "bridge", "bracket", "stool", "crank")),
         Evidence(T + "test_rebuild.py::test_rb6_other_programs_take_it", "external_solver",
                  "volume of three solids that FreeCAD measures after STEP, worst difference", "3.4e-7",
                  P + "GP_G10c_solid_of_patches.md",
                  ("cantilever", "bridge", "crank"))),
        "five small designs with patches of one and a half voxels",
        "Patches are no features: nobody can change a radius of the free surface in a CAD program. Strength at "
        "corners. "
        "Where three, five or six patches meet, their distance to the shape falls with h^2 only (GP_G10b), and walls "
        "thinner than a cell need cells of a quarter voxel (GP_G10a). FreeCAD's own volumes are up to 2.1e-6 off, for "
        "it uses a plain rule. Whether the supports that all programs are given are the right ones.",
        gaps=()),
    Claim(
        "what_is_still_true",
        "After a change of a drawing, a load, a setting or a line of code exactly the results that depend on it are "
        "called untrue, and exactly these are calculated again.",
        "key(step) = SHA-256(digests of its inputs, digest of its code and of every module that it imports)",
        P + "GP_G14a_thread.md",
        ("code_seen_by_its_text",),
        ("toporlogy.workflow.thread", "toporlogy.core.code_digest", "toporlogy.workflow.part_thread"),
        (Evidence(T + "test_thread.py::test_dt1_random_graphs", "analytic",
                  "changes in 40 random graphs after which a wrong step was called true or untrue, of 400", "0",
                  P + "GP_G14a_thread.md", ("0", "1", "2", "3")),
         Evidence(T + "test_part_thread.py::test_pt1_pt3_ten_changes", "internal_oracle",
                  "ten changes of a CAD part, its file, its loads and the code: reports that differ from a fresh run",
                  "0",
                  P + "GP_G14b_part_thread.md"),
         Evidence(T + "test_thread.py::test_dt7_damage", "analytic",
                  "damaged entries of the store that were not noticed, of 30", "0", P + "GP_G14a_thread.md")),
        "steps that are functions of Python with inputs that can be written down",
        "Environment variables, the clock, programs outside of Python and files that a step opens by itself are not "
        "seen. The digests are no protection against deceit."),
    Claim(
        "parts_within_their_tolerances",
        "The share of parts that miss a limit because of their tolerances is given with an exact interval, and a "
        "design "
        "with a margin from the first-order spread keeps its limit on fresh parts.",
        "p = P(g(d) > 0), d within its zones; interval of Clopper and Pearson; sigma^2 = sum((dg/dd_i sigma_i)^2)",
        P + "GP_G12c_makeable.md",
        ("known_distributions", "linear_elastic", "small_displacements", "kernel_of_opencascade"),
        ("toporlogy.workflow.tolerances", "toporlogy.core.limits_and_fits", "toporlogy.workflow.part_study"),
        (Evidence(T + "test_tolerances.py::test_tl2_a_stack_in_a_gap", "analytic",
                  "samples of a stack of four parts whose interval holds the exact probability, of 40, at least", "35",
                  P + "GP_G12a_tolerances.md", ("uniform", "normal")),
         Evidence(T + "test_tolerances.py::test_tl3_a_bolt_that_does_not_go_in", "analytic",
                  "bolt in a hole beside its place: exact probability in the interval of 400 parts drawn by the kernel",
                  "inside", P + "GP_G12a_tolerances.md"),
         Evidence(T + "test_makeable.py::test_mk5_the_robust_one_stays_good", "internal_oracle",
                  "parts of the design with a margin that break the limit, of 48 (without a margin: 6)", "0",
                  P + "GP_G12c_makeable.md")),
        "dimensions with zones and distributions that somebody gives",
        "No shop was asked for its distributions. The nominal optimum was expected to fail in a fifth of the parts and "
        "failed in an eighth (GP_G12c)."),
    Claim(
        "final_parts_by_another_program",
        "Five optimizations that begin and end with a CAD document (bracket, stiffened panel, sandwich, printed arm, "
        "spring clip) have a final part whose displacements, frequencies, buckling load, force and sound another "
        "program finds again on its own mesh of the CAD file.",
        "u, f, F_crit, F(delta), TL of the STEP file alone",
        P + "GP_G17_demonstrators.md",
        ("kernel_of_opencascade", "linear_elastic", "perfect_shape"),
        ("toporlogy.execution.second_opinion", "toporlogy.workflow.part_study", "toporlogy.workflow.mixed",
         "toporlogy.workflow.reshape", "toporlogy.cad.freecad"),
        (Evidence(T + "test_geometry_demonstrators.py::test_gd3_target", "external_solver",
                  "largest difference of these answers of the final parts (the sound: 0.014 dB)", "0.7 %",
                  P + "GP_G17_demonstrators.md",
                  ("d1_satellite_bracket-A10", "d1_satellite_bracket-A11", "d4_stiffened_panel-P10",
                   "d4_stiffened_panel-P11", "d5_quiet_sandwich-Q9", "d7_topology-T8",
                   "d7_topology-T9", "d8_robust_clip-R9")),),
        "the five demonstrators D1, D4, D5, D7 and D8 at their full size",
        "None of the parts was built or measured. The other programs share the idealizations: rigid screws, held "
        "edges, "
        "a load that keeps its direction, plane strain for the sound."),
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


def resting_on(assumption: str) -> tuple[Claim, ...]:
    """The claims that name an assumption."""
    return tuple(c for c in CLAIMS if assumption in c.assumptions)


def theories_resting_on(assumption: str, root: Path | None = None) -> list[str]:
    """Assumptions of the theories in ``science/theories`` that are this one (their ``condition``), in a checkout."""
    root = repository() if root is None else root
    if root is None:
        return []
    out = []
    for f in sorted((root / "science" / "theories").glob("*.theory.toml")):
        t = tomllib.loads(f.read_text(encoding="utf-8"))
        out += [f"{f.name}, {name}: {v['says']}" for name, v in t.get("assumptions", {}).items()
                if v.get("condition") == f"A.{assumption}"]
    return out


def _printed(number: str, text: str) -> bool:
    def flat(s: str) -> str:
        return re.sub(r"(?<=\d),(?=\d)", ".", s).replace("−", "-")
    return re.search(rf"(?<![\d.]){re.escape(flat(number))}(?!\d)", flat(text)) is not None


def chain_defects(c: Claim, root: Path | None = None) -> list[str]:
    """Links that are missing, found without running anything. ``root``: a checkout, to look at records and tests."""
    links = ("statement", "equation", "written_in", "assumptions", "code", "evidence", "scope", "not_shown")
    out = [f"no {n}" for n in links if not getattr(c, n)]
    if len(c.equation) > 200:
        out.append(f"the equation has {len(c.equation)} characters: YKN takes 200")
    out += [f"gap: {g}" for g in c.gaps]
    out += [f"assumption {a!r} is not in the register" for a in c.assumptions if a not in ASSUMPTIONS]
    for s in c.sources:
        if s.key not in REFERENCES:
            out.append(f"source {s.key} is not in the bibliography")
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

    A test passes when it passed in at least one report and failed in none. A test with parameters that a claim names
    without any stands for all its cases: it passes in a report where every one of them did.
    """
    before = confirmed_run() if before is None else before
    seen = [_outcomes(r) for r in reports]
    known = ("date", "python", "system", "numpy", "scipy", "torch", "neml", "commit")
    record: dict[str, Any] = {"schema": 1, "runs": [{k: f[k] for k in known if k in f} for _, f in seen], "modules": {},
                              "tests": {}}

    def revised(kind: str, key: str, digest: str) -> dict[str, Any]:
        old = before.get(kind, {}).get(key)
        return {"digest": digest, "rev": 1 if old is None else old["rev"] + (old["digest"] != digest)}

    def of(outcomes: Mapping[str, str], node: str) -> str | None:
        if node in outcomes or node.endswith("]"):
            return outcomes.get(node)
        kinds = {k for n, k in outcomes.items() if n.startswith(node + "[")}
        return next((k for k in ("failed", "skipped", "expected failure", "passed") if k in kinds), None)
    claims = tuple(claims)
    for m in sorted({m for c in claims for m in c.modules()}):
        record["modules"][m] = revised("modules", m, module_digest(m))
    for n in sorted({n for c in claims for n in c.nodes()}):
        found = [(i, k) for i, (o, _) in enumerate(seen) if (k := of(o, n)) is not None]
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
              "- **Kabuller:** " + " ".join(f"{assumption_text(a)} (`{a}`)" for a in c.assumptions),
              "- **Kod:** " + ", ".join(f"`{x}`" for x in c.code),
              f"- **Gösterildiği yer:** {c.scope}", f"- **Göstermediği:** {c.not_shown}", "",
              "| Test | Tür | Ne karşılaştırılıyor | Sayı | Kayıt |", "|:---|:---|:---|---:|:---|"]
        for e in c.evidence:
            cases = f" ({len(e.cases)} durum)" if e.cases else ""
            L.append(f"| `{e.test.removeprefix(T)}`{cases} | {e.kind} | {e.shows} | {e.number} | `{e.record}` |")
    return "\n".join(L) + "\n"


def render_assumptions(root: Path | None = None) -> str:
    """docs/varsayimlar.md: the register of assumptions with all that rests on each of them."""
    basis = {"idealization": "idealleştirme", "condition": "koşul", "truncation": "atılan terim",
             "hypothesis": "bilinmeyen", "law": "yasa"}
    alone = [a for a in ASSUMPTIONS if not resting_on(a)]
    L = ["# Varsayımlar: neyi doğru sayıyoruz, tutmazsa ne olur", "",
         "Bu sayfa `python -m toporlogy.configuration.claims --write docs` ile yazılır, elle değiştirilmez. Kayıt "
         "`src/toporlogy/configuration/assumptions.py` dosyasındadır.", "",
         f"{len(ASSUMPTIONS)} varsayımın her birinin tek adı var. Aynı ad kütüphanenin iddialarında, analiz "
         "raporlarında, `science/theories` altındaki kuramlarda ve YKN'de geçer (`A.<ad>`). Böylece bir varsayım "
         "tutmadığında neyin düştüğü sorulabilir:", "", "```bash", "toporlogy assumptions small_displacements",
         "ykn impact A.small_displacements", "```", "",
         f"Bir analiz dosyası bunların {len(OF_AN_ANALYSIS)} tanesiyle ilgilenir. Program bazılarını hesaplayarak "
         "denetler, ötekiler için kararı sana bırakır; raporun \"What this calculation takes for granted\" bölümünde "
         "ikisi ayrı yazar.", "",
         "| Varsayım | Türü | Tutmazsa | Dayanan iddialar ve kuramlar | Analizde |", "|:---|:---|:---|:---|:---|"]
    for a in ASSUMPTIONS.values():
        rests = [f"[`{c.id}`](vv_iddialar.md#{c.id})" for c in resting_on(a.id)] + sorted(
            {f"`{t.split(',')[0]}`" for t in theories_resting_on(a.id, root)})
        shown = "".join(f"<br>ölçen test: `{t.rsplit('/', 1)[-1]}`" for t in a.shown)
        L.append(f"| **{a.id}**<br>{a.says} | {basis[a.basis]} | {a.otherwise}{shown} | {', '.join(rests)} | "
                 f"{'evet' if a.id in OF_AN_ANALYSIS else ''} |")
    if alone:
        L += ["", "Yalnız analizlerde geçenler, bir iddianın dayanmadıkları: " + ", ".join(f"`{a}`" for a in alone)
              + "."]
    return "\n".join(L) + "\n"


def write_claims(folder: Path, run: Mapping[str, Any] | None = None, root: Path | None = None) -> list[Path]:
    md, js = folder / "vv_iddialar.md", folder / "vv_iddialar.json"
    md.write_text(render_claims(run, root), encoding="utf-8", newline="\n")
    text = json.dumps(claims_dict(run, root), indent=1, ensure_ascii=False) + "\n"
    js.write_text(text, encoding="utf-8", newline="\n")
    given = folder / "varsayimlar.md"
    given.write_text(render_assumptions(root), encoding="utf-8", newline="\n")
    return [md, js, given]


def _main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tests", action="store_true", help="print the test functions of the claims, one per line")
    ap.add_argument("--confirm", nargs="+", metavar="JUNIT", help="reports of pytest --junitxml")
    ap.add_argument("--write", metavar="DIR", help="write vv_iddialar.md, vv_iddialar.json and varsayimlar.md")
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
    states = {c.id: claim_state(c, root=root) for c in CLAIMS}
    for name, s in states.items():
        print(f"{name:20s} {s.name:11s} " + "; ".join(s.reasons)[:200])
    left = [name for name, s in states.items() if s.name != "grounded"]
    print(f"{len(states) - len(left)} of {len(states)} claims are grounded"
          + (f"; not: {', '.join(left)}" if left else ""))
    return 0


if __name__ == "__main__":
    sys.exit(_main())
