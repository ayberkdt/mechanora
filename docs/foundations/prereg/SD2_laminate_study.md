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

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd2_ilk_kosu.txt`, `docs/olcumler/sd2_son_kosu.txt`.

| ID | Run 1 | Last run |
|---|---|---|
| ST1, ST2 | passed | derivatives 3e-13 to 9e-9, Hashin 8e-5 |
| ST3 | **failed** | the same, kept as a strict expected failure |
| ST3b, added after run 1 | not there | pair complete 1e-11, pair cut 1.3e-2 |
| ST4 | passed | 44.9993°, four iterations |
| ST5 | passed | mass −0.16 %, closed form factor 0.995 |
| ST6 | **failed**: 7.6 % too heavy | the same, kept as a strict expected failure |
| ST6b, added after run 1 | not there | MMA and GCMMA from two starts: 1e-8 from the optimum of SLSQP after 5 to 12 iterations |
| ST7 | **failed**: 2.7e-11 | the same, kept as an expected failure at rounding level; with 1e-9 passed, sections equal to 1e-13 |
| ST8 | passed | 0.995 |
| ST9 | **failed** | passed after a repair |

**ST6 changed the method.** The lightest laminate lies in a corner of the feasible set: fibre compression in the −45° layers and matrix tension in the +45° layers reach their limit together, and the thicknesses are not even unique. One aggregate over all plies and modes shows the optimiser only one of the two at a time, so MMA swings around the corner. `ply_constraints` makes one constraint for every zone, layer and mode. Each needs one more adjoint solution, and the design is found in about ten iterations instead of never.
A single p-norm is also conservative in a uniform field, by N^(1/p) for N equal entries: 7 to 9 % here with p = 60. The constraints per layer use the p-mean and the adaptive factor, which make them exact in that case.

**ST3.** Two faults of the test. It read the frequencies after the difference quotient had moved the design, and it used p = 4, with which the pair contributes 2e-4 of the response.

**ST7.** The two paths add the same numbers in another order. A shell of this slenderness has a condition number near 1e6, so 1e-10 is what can be expected.

**ST9 found a fault:** a mesh with a single element has no neighbours, and the gradient of the strains stopped with an error of NumPy. It is now zero there.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_laminate_study.py::test_st3_a_double_frequency_has_a_derivative_when_both_modes_are_taken` | check corrected | `test_laminate_study.py::test_st3b_the_same_with_a_response_that_sees_the_pair` |
| `test_laminate_study.py::test_st6_the_lightest_laminate_that_holds` | finding | `test_laminate_study.py::test_st6b_one_constraint_for_every_ply_and_mode[MMA-0.1]`, `[MMA-0.6]`, `[GCMMA-0.1]`, `[GCMMA-0.6]` |
| `test_laminate_study.py::test_st7_the_model_is_the_shell_of_its_laminates[as registered]` | check corrected | `test_laminate_study.py::test_st7b_the_model_is_the_shell_of_its_laminates` |
<!-- /vv_kapanan -->
