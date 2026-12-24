# SD2 — ply strength, interlaminar stress, frequency and buckling of laminated shells as design responses (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work package WP03-T2. Production code: `optimization/laminate_design.py`, `optimization/laminate_responses.py`, `mode_indices` in `optimization/laminate_failure.py`, energy forms and point masses in `fem/laminated_shell.py`, `thermal_matrix`, `section_inertia` and `in_plane_expansion` in `core/laminate_section.py`. Tests: `tests/toporlogy/test_laminate_study.py`.

## Method

The angles and thicknesses of the layers of every zone of a shell are functions of a few named variables. A `Study` treats these variables as its elements, so its optimisers, aggregates, checkpoints and reports stay as they are. The physics turns the variables into sections with Torch; the linear solve has its adjoint in the sections (SD1), so every response is written forward only.

**Eigenvalues.** With the modes φ_i of the eigensolver held fixed, the Rayleigh quotients φᵀKφ/φᵀMφ and −φᵀK_g(N)φ/φᵀKφ have the values and the derivatives of the eigenvalues; N depends on the design directly and through u. For an eigenvalue of higher multiplicity single derivatives do not exist, but those of a symmetric function of the whole group do. The p-norm is one.

**Failure index.** The reciprocal strength ratio of every mode, evaluated at both faces of every ply at the centres of the elements. Hashin's fibre tension with the shear term is discontinuous at σ₁₁ = 0; there the shear stress is already in the matrix mode, and by default the field takes the larger of the modes at every point.

**Considered and not used:** a separate optimisation loop for laminates (it would repeat what `Study` does); an adjoint written by hand for every response; the modes of the previous iteration as start vectors (saves time, but makes the value of a design depend on its history).

## Known before this commit

Pilots, not kept: all derivatives of a two-zone curved shell with five variables, two load cases and temperature agree with fourth order differences to 1e-8, for Hashin to 8e-5 at a step of 1e-4 and 1e-3 at 1e-3 (kinks between the modes); frequency of [±θ]₄: GCMMA from 20° ends at 44.9993°, MMA with a move limit of 0.1 from 70° swings around 45.7° and does not settle; [0/90]s plate against buckling: 0.16 % below the closed form at 32 × 16 elements with other thicknesses, since the optimum is flat.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| ST1 | ply index of a shell with constant strains and temperature against `first_ply_failure` for the same resultants, five random laminates, both criteria | 2e-6 | the smoothing of the root adds up to 5e-7; displacements of order 1 times rounding |
| ST2 | derivatives of eight responses, two zones, five variables, two load cases with temperature, against fourth order differences | 1e-6, Hashin 1e-3 | difference quotient near 1e-8; Hashin has kinks |
| ST3 | double frequency of a square [0/90] plate: derivative with the pair complete; control: pair cut in two | 1e-6; above 1e-2 | the theory above, and proof that the test sees it |
| ST4 | highest lowest frequency of a simply supported square plate [±θ]₄ from 20° | 45° ± 0.1° | closed form 45.000° |
| ST5 | lightest [0/90]s plate that does not buckle under uniaxial compression, against the closed form of the theory | mass within 0.5 %, factor of the closed form at the design at least 0.99 | discretisation error of the factor 0.4 % at this mesh, a third of it in the mass, and the p-norm |
| ST6 | lightest quasi-isotropic family [0/45/−45/90]s under a membrane load with Hashin, against laminate theory and SLSQP | mass within 0.5 % | same equations, other optimiser; the aggregate is tied to the maximum |
| ST7 | two zones, thermal loads: model against `LaminatedShell` built from the same laminates | 1e-11 relative | the same numbers by another path |
| ST8 | interlaminar index of the NAFEMS strip with its target stress as strength | 1 ± 0.03 | target with two digits |
| ST9 | refusals | — | — |

Not checked here: more than a few dozen variables; discrete stacking (SD6).
