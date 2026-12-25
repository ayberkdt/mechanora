# DY3 — the rigid part of the motion of a deformable body, bodies that nothing holds, and the repair of finding F4 (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. Package EK and the rigid body items of WP01 and WP05 of the structural dynamics program. Production code: `fem/body_motion.py`, `fem/free_body.py` (physics `free_body`), `Modal.whole_mass`, `fem/base_motion.py`, `fem/random_response.py`. Tests: `tests/toporlogy/test_body_motion.py`.

## Method

**Rigid motions and the mass matrix.** RᵀMR holds the mass, the centre and the inertia tensor. For isoparametric elements with a consistent mass this is exact, and it is a second way to the numbers of `core/mass_properties.py`.

**Momentum, mean axes, frame.** P and L from R(x)ᵀMv at the present positions; the velocity splits into a rigid part and a rest without momentum, and the energies add; for large motions the axes come from the polar decomposition of ∫ρ (x − c)(X − C)ᵀ dV.

**Free body as a physics of the design.** K U + M R α = F, RᵀMU = 0. The system is symmetric, so the adjoint of any response is the same solution with another load, and the derivative with respect to the density is −λᵀ dM (Rα) − (Rβ)ᵀ dM U: no derivative of the centre, of the inertia tensor or of the acceleration appears. Solved with the ordinary stiffness on supports without redundancy, chosen by a pivoted QR of R.

**Repair of F4** (audit, 2026-12-25). `random_response` gave `base_motion` the mass matrix of the free nodes only. The elements next to the supports then had no load from the part of their mass that moves with the supports, and the share of the effective mass was taken of a smaller total. `Modal.whole_mass` is the mass over all degrees of freedom; `base_motion` now accepts nothing else. `HarmonicElasticity.base_load` had the right load already and now uses the same function.

**Considered and not used:** a bordered (indefinite) factorisation, which would need another ordering and pivoting for the same answer; a pseudo-inverse of K; soft springs (an error that depends on their stiffness); the derivative of α by the product rule (correct, longer, and not needed).

**Limits:** steady acceleration of a body at rest: no centrifugal load, no dynamic overshoot; regular grid; large motions for nodes with displacements only.

## Known before this commit

Finding F4 with its numbers (share 0.657 instead of 0.614 on 10 × 2 elements, 0.6185 instead of 0.6133 on 80 × 16, beam 0.6131). `ruff` and `mypy` were run on the new files. **Not run before this commit:** the new modules and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DT1 | mass, centre, inertia of the matrix against `mass_properties` and `cell_moments` on grids 40 lengths away, on distorted meshes of seven elements and for a shell in closed form; a lumped matrix is wrong by exactly m h²/3 in J | 1e-11 | rounding of 1e3 products; the centre is known to 1e-15 × 40 |
| DT1b | the same on curved T6, Q9, T10, where the rule of the mass matrix is not exact | 1e-4 | order of the square of a curvature of 0.03 in the terms of the highest degree; measured to decide whether the rule must change |
| DT2 | P, L about two points and mean motion of a body turned and shifted by a large motion; **control:** with the old positions | 1e-12; at least 10 % off | rounding |
| DT3 | plane, solid and shell with a random velocity: energies add, the rest has no momentum, 20 other splits leave more energy | 1e-12 | rounding |
| DT4 | the frame of a turned and deformed body: rotation, centre and deformation found again, 50 other rotations are worse, Eckart's condition, a further motion is followed | 1e-11 | rounding times the spread of the second moments |
| DT4b | a closed cycle of shapes with L = 0 turns the body by the integral of the connection, while the mean angular velocity is zero | 1e-12 | the same quadrature on both sides |
| DT5 | modes of a free block: 3 and 6 zero eigenvalues, their vectors in the span of R, no momentum in the others | 1e-9 | Lanczos to rounding, divided by the gap |
| DT6 | displacement against the dense bordered system with matrices assembled in the test, other supports, reactions, acceleration against the mass properties with a payload | 1e-9 | condition of K with moduli from 0.04 to 1 |
| DT6b | a half with its symmetry plane against the whole | 1e-11 | as DT6 for a smaller problem |
| DT7 | bar pulled at one end, closed form of linear elements; free beam pushed across at one end, F²L³/(105EI) with shear | 1e-12; 0.3 % on the finer mesh | rounding; beam theory at L/h = 25 leaves out terms of order (h/L)² = 0.16 % |
| DT8 | derivative of the compliance and of a functional that is not self-adjoint, with and without a symmetry plane, against fourth order differences; number of further solutions 0 and 1 | 1e-7 | step 1e-3: h⁴ = 1e-12 times fifth derivatives of a cubic law, rounding 1e-13 |
| DT9 | 200 steps of `Newmark` on a free plate: momentum changes by the impulse of the trapezoidal rule | 1e-10 | rounding of 200 solves |
| DT10 | F4: share of the first mode of a cantilever on three meshes against the beam, 0.613076; all modes and the condensed mass of the supports add up to the whole, for a shift and for a rocking base; answer with 7 modes and the rest against a dense solution; **control:** the old load | 0.4 %; 1e-11; 2e-3; at least five times worse | shear and length/height 20: (h/L)² = 0.25 %; rounding; damping of the modes left out |
| DT11 | a study from a dictionary: derivatives of compliance and stress constraint, twelve steps lower the compliance by at least a fifth, one free motion left with a symmetry plane | 1e-6; 1e-5 | central differences with 1e-4 |
| DT12 | refusals, among them a buckling constraint on a free body | — | — |

Existing checks that must still pass with their old limits: `test_vibration.py`, `test_base_motion.py`, `test_composite_panel.py`, `test_modal.py`. HR7 compares `random_response` with a reference that uses the same reduced mass matrix; its reference is corrected in this slice together with the code, because it would otherwise test the defect.

## Result (2026-12-25)

First run: 15 passed, 6 failed; log `docs/olcumler/dy3_ilk_kosu.txt`. Last run: 21 of 21, `dy3_son_kosu.txt`.

| ID | Measured | |
|---|---|---|
| DT1 | grids 1.5e-15, straight T3, Q4, T6, Q9, T4, T10 8e-16, shell 3e-16; lumping adds m h²/3 to J to 2e-15 | **missed as registered** for distorted H8: 9.0e-6, see below |
| DT1b | curved T6 3.4e-9, Q9 1.3e-10, T10 7.5e-10, distorted H8 9.0e-6 | passed; the rule stays |
| DT2 | 1.6e-14; with the old positions L is off by 66 % and more | passed |
| DT3 | energies 2e-16, momentum of the rest 2e-16; other splits leave more | passed |
| DT4 | rotation 7e-16, deformation 1.4e-13, Eckart's condition 8e-15 | passed |
| DT4b | turned by −0.2706 rad without angular momentum, as the integral says to 1e-16 | first version was **empty**, see below |
| DT5 | λ/λ₇ of the rigid modes 2e-15, outside R 8e-16, momentum of the elastic ones 1.4e-15 | passed |
| DT6 | bordered system 8.6e-14, other supports 8.5e-14, reactions 1.5e-13, accelerations 3e-14; half against whole 3.5e-15 | passed |
| DT7 | bar 1.8e-15; beam −0.095 % and −0.054 % | passed |
| DT8 | 5.8e-10 at most; 0 and 1 further solutions | **missed as registered** (1.8e-7 with the step 1e-3), see below |
| DT9 | 2.0e-13 over 200 steps | passed |
| DT10 | share of the first mode 0.61299, 0.61297, 0.61297 against 0.613076 (−0.014 to −0.018 %); before the repair +1.68, +0.82 and +0.40 %; masses 4e-16, answers 5e-7 | passed |
| DT11 | derivatives 1.6e-9 and 1.7e-9; compliance 23.3 → 3.87 in twelve steps; one free motion with a symmetry plane | passed |
| DT12 | all refused | passed |

**DT1, distorted H8.** I had counted the hexahedron among the elements whose mass is integrated exactly on straight edges. A trilinear map is not affine: N_a N_b det J has degree 4 in each direction and the rule of `MeshModal` is exact to 3. With a rule of degree 4 the same mesh gives 1.5e-16, which is now a check of its own; the element is measured with the curved ones. A change of the rule is not worth it: 9e-6 in J for corners moved by 15 % is far below the discretisation error of a frequency.

**DT4b.** The cycle that I had registered moved every mass along its own radius. Such a motion has no angular momentum for any amplitude, so the body did not turn and the check compared zero with zero. The cycle now moves the masses outwards and sideways in turn, and the check asks for at least 0.05 rad.

**DT8.** The difference quotient, not the derivative, was wrong: the error falls by 16 for each halving of the step (1.8e-7, 1.1e-8, 7e-10), as fourth order differences do. The step is now 2.5e-4; the limit is as registered.

**Existing checks.** HR7 passes with its corrected reference and its old limits. HR12 (cantilever, 200 × 8 elements): the share of the first mode is now 0.61301 against 0.61308 of the beam; it was 0.61506. `determinate_supports` had two messages for the same refusal; it has one.

**What follows for users.** Shares of the effective mass from `random_vibration` were too high, by 1.7 % on two elements through the depth and by 0.4 % on eight; accelerations and stresses change by the missing load of one row of elements. A structure that flies is designed with physics `free_body`: a support that does not exist in flight changes the load path, and the design with it.
