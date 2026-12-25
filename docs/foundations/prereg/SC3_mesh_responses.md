# SC3 — stress, buckling, frequency and history responses on a general mesh (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP11-T2 of `docs/advanced_mechanics_materials_research/`, steps 3 and 4 of
Sprint C and section 4.1 of the implementation program. Production code: `optimization/mesh_responses.py`; the parts that need no mesh were separated in
`optimization/stress.py` (`RelaxedIndex`), `fem/modal.py` (`lowest_modes`), `fem/buckling.py` (`largest_inverse_factors`). Tests: `tests/toporlogy/test_mesh_responses.py`.

## Why

A study on a general mesh could ask for compliance and volume only. The library computes stresses, buckling loads and frequencies of a density, with gradients, on the regular grid; and since
SC2 the gradient of any load history on any mesh, but outside the study.

## Method

- **`MeshFailureIndex`**: any strength criterion at the points of a chosen rule in every cell. Relaxation, aggregation and the augmented Lagrangian are the code of the grid.
- **`MeshBuckling`**: stress stiffness Σ ∇Nᵀ σ ∇N on the mesh. The eigenvalue solver, the Rayleigh quotient whose derivative is the gradient, KS, mode tracking and reliability flags are the code
  of the grid. The rule has degree 3(p − 1) on simplices and 3p per direction on quadrilaterals and hexahedra, exact for straight cells.
- **`MeshModal`**: consistent mass, same eigenvalue solver and responses as the grid. It also solves statics, so compliance, buckling and frequency can be in one study, with one factorisation.
- **`MeshHistory`**: a `HistoryProblem` along a path as the physics of a study. All its responses share one forward run and one reverse pass.

**Known before this commit:** nothing of the new code was run but ruff and mypy.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| GM1 | failure index on a grid read as a mesh, against `FailureIndex`: three criteria, two relaxations, 2-D and 3-D; plane strain; own material per cell; excluded cells. Value and gradient | 1e-10 | acceptance of WP11-T2; both sides solve a system with a condition of about 1e5 |
| GM2 | inverse load factors against `LinearBuckling`, with and without a preload: value; gradient | 1e-10; 1e-7 | the value has the square of the error of the vector. The gradient has the first power: the eigenvalue solver stops at 1e-10, divided by the relative gap of the modes |
| GM3 | eigenvalues with a point mass against `Modal`: value; gradient | 1e-10; 1e-7 | as for GM2; both eigenvalue problems use the same routine with other matrices |
| GM4 | six responses on distorted T3, T6, Q4, Q9, T4, T10 and H8 meshes: best central difference of three steps; order of the remainder between h = 2e-3 and 1e-3 | 1e-6; 1.8 | acceptance: Taylor test for every response. Differences of a value known to 1e-10 over a step of 1e-4 leave six digits; the order may be disturbed by the third term |
| GM5 | cantilever column, L/h = 20, against Engesser's load with shear; first frequency against the thin beam; index of pure bending in quadratic cells | 2e-3; −1e-2 to 1e-3; 1e-6 | the clamped end is stiffer than in beam theory, by about h/L times a few per cent; shear and rotary inertia lower the frequency by less than one per cent at L/h = 20; the index is smoothed with 1e-6 at zero stress |
| GM6 | body without supports: 3 or 6 zero eigenvalues, modes orthonormal in the mass | 1e-10 | rounding relative to the first elastic eigenvalue, times the condition of the small projected problem |
| GM7 | the structure turned by 0.7 rad | 1e-9; gradient 1e-7 | rounding times the condition; eigenvectors as in GM2 |
| GM8 | φᵀ K_G φ from the matrices and from the pieces of the gradient; a shear term counted once instead of twice | 1e-12; at least 1e-3 | same integrals in another order; negative control |
| GM9 | gradient of the load factor with the displacements held fixed; a square column with one of its two equal modes aggregated | at least 1e-2; flag | negative control for the term that is often left out; the flag has to say that the gradient is that of one arbitrary mode |
| GM10 | studies with MMA: volume of an L-shaped bracket (T3) under a stress limit; volume of a column under limits on buckling and frequency; largest lowest frequency at given volume | constraint at most 1.01, largest index in solid cells 1.15, volume 0.7 and 0.6; frequency² up by 1.2 | the aggregate has an error of a few per cent against the maximum; the demands are set so that a uniform design of the same volume fails them. These are checks that the pieces work together, not optimality claims |
| GM11 | a plastic history in a study: two responses, one forward run; both gradients through filter and interpolation; a short optimisation halves the permanent sag | 1e-6; 0.5 | as SC2; the start yields, and stiffening the root is enough to halve it |
| GM12 | fourteen refusals, among them the grid field on a mesh | exact | a wrong combination must fail at once |
| GM13 | the grid code is the same: stress, buckling and modal responses and gradients before and after the separation; time | same bits; 2 % | acceptance; the operations were moved, not changed. The time limit is judged with the medians of repeated runs, whose scatter is given beside it |

**Expected difficulties:** GM2 with the preload (two factorisations of slightly different matrices); clusters of modes in 3-D, where single gradients are not defined; GM5 for Q4, which needs a fine
mesh in bending.

## Not in this slice

Shells; incompatible modes; thermoelastic loads on a mesh; stress of a history as a local constraint inside the study (possible by hand through `HistoryView.stress`); YAML keys for these responses.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sc3_ilk_kosu.txt`, at `a6e0a5d`): 31 passed, 12 failed. All twelve were faults of the checks, none of the code:

- GM2 (one case) and GM4 (all seven meshes): the sideways force chosen as the preload buckles these meshes by itself, and the code refused it with that message. The force is now five and twenty times smaller.
- GM3: the test asked the grid domain for an attribute it does not have.
- GM5 (T6 in bending): the test built its densities in single precision.
- GM11: with densities of 0.75 to 0.95 the beam stayed elastic, so its permanent sag was zero. The gradient is now taken between 0.6 and 0.8, where it yields.

No limit was changed.

**Last run** (`docs/olcumler/sc3_son_kosu.txt`): 43 passed.

| Check | Result |
|---|---|
| GM1 failure index on the grid | value and gradient at most 1.6e-13 |
| GM2 buckling; GM3 frequencies | value 4.3e-13 and 3.2e-15; gradient 7.9e-14 and 1.7e-14 |
| GM4 | central differences at most 5.7e-7 over 42 pairs; orders 1.99 to 2.05 |
| GM5 column and cantilever | load −0.05 % (T6), −0.03 % (Q9), +0.14 % (Q4); frequency −0.16, −0.14 and −0.07 % |
| GM9 | 7.9e-8 with the displacements, an error of 1.3 without them |
| GM10 bracket | volume 0.80 → 0.495 at the stress limit; largest index in solid cells 1.08 |
| GM10 column | volume 0.70 → 0.407; buckling at 1.000 and frequency at 1.026 of the demand; first mode has 34 % of its energy in cells below density 0.5 |
| GM11 | the squared permanent sag falls from 0.080 to 0.0013 mm² at the same volume, in 15 iterations |
| GM13 bits | equal in all eight digests |
| GM13 time | **not decidable on this machine**: medians of the *same* code differ between two runs by up to 1.6, so 2 % cannot be seen. The separation adds one function call to a solve of milliseconds |

**What this does not show:** the load factors and frequencies were compared with beam theory and with the grid code of this library, not with another program. A design that meets a linear buckling
limit can collapse below it, because the analysis knows neither imperfections nor yielding. The three designs show that the pieces work together; nothing says that they are the best ones.

**Added after the complete suite (24 December 2026):** the compatibility matrix names these combinations: six rules for what works, seven for what is refused, and each refusal at build time has a probe in `test_compatibility.py`. Writing the probes
showed that `MeshFailureIndex`, `MeshBuckling` and `MeshModal` failed on a shell with an `AttributeError`; they now refuse it by name. No number changed.
