# Source register and research reading queue

Date: 26 Dec 2026. These are entry points for implementation and verification, NOT a systematic prior-art review. Repo docs were read for baseline assessment. External sources below were identified from search results/documentation excerpts, not fully audited. Before implementing a formula, record exact primary source, edition, page/equation, assumptions, supported variables and license. Do not say read full text when only abstract/summary was available.

## Verified source locations (repo / external entry point)
| ID | Location | Scope / use | Read level at planning |
|---|---|---|---|
| R-REPO1 | https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/README.md | Baseline features and known limitations | Repo text retrieved |
| R-REPO2 | https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/foundations/PART_ANALYSIS.md | Real part pipeline and verification | Repo text retrieved |
| R-REPO3 | https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/structural_dynamics/DEVELOPMENT_ROADMAP.md | Existing DY/RB plan and remaining items | Repo text retrieved |
| R-REPO4 | https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/structural_dynamics/CURRENT_CAPABILITY_MATRIX.md | Per-feature capability and existing tests | Repo text retrieved, table portions inspected |
| R-REPO5 | https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/docs/mimari_plan.md | Layer rules and architecture | Repo text retrieved |
| R-REPO6 | https://github.com/ayberkdt/mechanora/blob/4a26224ee376cbd015247e2c32cbe06b39e7c207/research/README.md | Scientific lines; intentionally deferred | Repo text retrieved |
| R-FE1 | https://docs.fenicsproject.org/dolfinx/v0.5.2/python/demos/demo_elasticity.html | Elasticity, AMG near-nullspace | Search excerpt |
| R-FE2 | https://docs.fenicsproject.org/dolfinx/v0.10.0.post3/cpp/demo.html | Independent examples, hyperelasticity, mixed assembly | Search excerpt |
| R-FE3 | https://docs.fenicsproject.org/dolfinx/v0.7.1/python/demos/demo_static-condensation.html | Cook's plane-stress example, mixed/static condensation | Search excerpt |
| R-SOL1 | https://petsc.org/main/manual/ksp/ | KSP linear and preconditioner contracts | Search excerpt |
| R-SOL2 | https://petsc.org/release/manualpages/SNES/ | Newton/nonlinear solver interface | Search excerpt |
| R-MAT1 | https://github.com/Argonne-National-Laboratory/neml/blob/main/doc/sphinx/hardening/non/chaboche.rst | Constitutive Chaboche law and independent comparisons | Search excerpt |
| R-AERO1 | https://ntrs.nasa.gov/search.jsp?R=19880001820 | Yates, NASA TM-100492, AGARD Wing 445.6 experimental flutter benchmark | NASA metadata and abstract |
| R-AERO2 | https://openfast.readthedocs.io/en/main/source/user/aerodyn/theory_ua.html | Unsteady aerodynamic concepts, wind turbine sectional aero; not a direct wing DLM benchmark | Search excerpt |

## Primary-reference reading checklist (to obtain and verify)
The names below are retrieval targets, not assertions that a particular edition or free copy was read. Use a library, DOI lookup or authorized manual. In each WP, freeze the selected reference before implementation:
- WP01: variational FEM, isoparametric elements, Timoshenko and Reissner–Mindlin, MITC/assumed strain, mixed inf-sup formulations, equilibrated error estimates and goal-oriented adaptivity. Candidate standard texts by Bathe, Hughes, Zienkiewicz/Taylor/Zhu.
- WP02: Krylov/GMRES/MINRES, AMG elasticity near-nullspace, inexact Newton, arc length and spectral slicing; PETSc/SLEPc official docs with installed version. Benchmark independent direct and iterative solvers.
- WP03: Simo & Hughes (Computational Inelasticity); primary J2/Chaboche/Hill/Barlat/Perzyna/Ogden law papers/manuals. Audit NEML reference coverage. ASTM/ISO coupon standards only via authorized edition; data source and tested process/temperature documented.
- WP04: contact formulations (Wriggers or equivalent), mortar, Hertz, nonlinear shell buckling and arc length; NAFEMS benchmark definitions and existing repo records; CalculiX/Code_Aster versioned manuals and tests.
- WP05: LEFM (Anderson or equivalent), original fatigue critical-plane and crack-growth law references, rainflow counts, S–N/strain-life data. ASTM E1049/E647 are possible standard entry points; obtain valid edition/license; no claim of compliance.
- WP06: laminate plate theory, Hashin/Puck/LaRC primary sources, cohesive and mixed-mode delamination references, face wrinkling/core shear studies. Repository Wisnom and Camanho benchmark provenance.
- WP07: Craig–Bampton original component mode synthesis, Guyan reduction, Newmark/generalized-α, harmonic response and experimental modal analysis, NAFEMS FV32, existing DY/RB papers; one publicly accessible impact test before model updating.
- WP08: linear acoustics text, Helmholtz FEM/BEM, impedance and PML derivations, acoustic-structure coupling and power normalization. Retrieve an authorized acoustic verification set.
- WP09: Theodorsen NACA Report 496 (confirm source), Wagner/Küssner indicial functions, lifting line/VLM, doublet lattice and p-k primary methods; R-AERO1. Check each source against chosen frequency/time convention. OpenFAST example is not a substitute for fixed-wing DLM verification.
- WP10: heat conduction, diffuse-gray radiosity/view factors, coupled thermoplastic thermodynamics and partitioned FSI stability. Verify exact coupling energy terms.
- WP11: SIMP, density projection and robust filters, MMA/GCMMA, adjoint sensitivity and reliability-based design. Original repo implementation and references first; do not duplicate.
- WP12: code/solution verification, published uncertainty and validation methodologies (ASME V&V and NASA computational model credibility guidance if applicable, authorized/current edition); primary experiment documentation. Standards references are optional research context, not certification.

## Evidence receipt
For each source add: title, creator, DOI or URL, edition/version, accessed, license, pages/equation numbers, reading level (title/abstract/full), extracted assumptions, data access status, linked implementation, benchmark ID and claim ID. Do not attach restricted source PDFs/data to this ZIP.
