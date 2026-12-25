# DY8 — modal analysis of a finished structure: proof, masses in six directions, preload, carried objects (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP01 of the structural dynamics program (participation, effective and cumulative mass, localisation, prestressed modes, elastic supports, point masses with rotary inertia, consistent and lumped mass). Production code: `fem/modal_analysis.py`, `solvers/eigen_count.py:certified_modes`, post step `modal_report`. Tests: `tests/toporlogy/test_modal_analysis.py`.

## Need

`Modal` serves an optimiser. A result is asked other questions: is a frequency missing below the limit of the launcher, how much of the mass do these modes carry and in which direction, what does the preload do, what if the object on the bracket has an inertia. None of them has an answer in the repository, except the effective mass in one direction.

## Method

The K lowest modes with a count and bounds (DY4); participation in the rigid motions about the centre of mass, with the mass that the supports carry directly told apart, because no number of modes can reach it; the stress stiffness of a steady load added to K; a rigid object that follows the mean rigid motion of its nodes, which gives the exact energy for every rigid motion; the diagonal mass of Hinton, Rock and Zienkiewicz beside the consistent one, whose frequencies bracket the exact ones in the simplest case.

**Considered and not used:** kinematic coupling of the object to its nodes (stiffens the patch); an estimate of the exact frequency from the mean of both masses for every element (holds for the rod; not known for the others, so it is not offered); component mode synthesis (large models, another slice if one needs it).

**Limits:** linear vibrations about an equilibrium; the preload follows no motion; the bounds are those of the discrete problem.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the module and every test below. NAFEMS FV32: the values were read on 2026-12-25 in the Abaqus benchmark manual, which also gives those of its own elements (CPS8 within 0.6 %).

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DA1 | clamped rod of linear elements: eigenvalues of both masses in closed form among those of the plane model; above and below the exact ones; mean of the frequencies | 1e-11; signs; 1 % of the single error | rounding; terms of second order cancel |
| DA2 | block with random densities: all modes and the supports carry the whole mass and inertia in six directions; slender cantilever against the beam: shares 0.6131, 0.1883, 0.0647 across, 8/π² along, 12/β⁴ of the inertia about the root, first frequency | 1e-11; 1.5e-3, 1e-3, 2e-3, 0.5 % | rounding; (h/L)² = 1.6e-3 with shear |
| DA3 | NAFEMS FV32, six frequencies, elements Q4 (32 × 16), Q9 and T6 (16 × 8); width of the bounds | 1.2 % for Q4, 0.1 % for the others; 1e-9 | the published error of the linear element on this mesh is of that size; the reference has five digits |
| DA4 | beam on hinges under an axial force: λ₁/λ₀ = 1 − P/P_c with P_c from the buckling solver, at seven forces from tension to 1.5 P_c; Euler's force; negative eigenvalues equal the number of buckled modes at eight forces | 3e-3; 2 %; exact | first mode and first buckling shape differ by the shear; Euler's beam has none |
| DA5 | object with offset and inertia on a massless beam against the flexibility of the beam; energy of all rigid motions in the plane and in space; **control:** the object as a point; a stiff body on springs | 0.5 %; 1e-12; at least 5 % off; 1e-3 | the patch at the end is not a rigid section; rounding |
| DA6 | free body: three zero modes; a thin strip on a block: its mode is local | 1e-9; share at most 1.5 times the mass of the strip | rounding; the root of the strip moves a little |
| DA7 | square plate on simple supports against Navier with its double modes; cylinder with double modes | 2 %; at least three pairs | mesh of 20 × 20 facets |
| DA8 | post step on a finished design, with and without the preload of its load case | runs; compression lowers the first frequency; the value lies in its bounds | — |
| DA9 | refusals | — | — |

**Blind prediction.** The measured frequencies of a free aluminium plate (data set ED1 of the catalog) cannot be reached from here. This slice writes down what the module predicts for it before anyone has compared. The numbers go into `docs/structural_dynamics/EXPERIMENTAL_DATA_CATALOG.md`; the status of the comparison is **NOT VERIFIED**.

## Result

*(after the first run)*
