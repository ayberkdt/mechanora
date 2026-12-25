# DY1 — mass distributions, principal axes, balance (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. Package EK of the structural dynamics program ([roadmap](../../structural_dynamics/DEVELOPMENT_ROADMAP.md)): centre of mass and axes of rotation as quantities that a design can be held to. Production code: `core/mass_properties.py`, `fem/mesh/kernels.py:cell_moments`, `optimization/mass_responses.py`, YAML `centre_of_mass`, `inertia`, `spin_stability`, `axis_tilt`. Tests: `tests/toporlogy/test_mass_distribution.py`.

## Method

**The central second moment is stored, not the inertia tensor.** Σ = ∫ρ (x − c)(x − c)ᵀ dV adds over bodies without cancellation, its positive semidefiniteness is the whole condition for a density ≥ 0, and J = tr(Σ) 1 − Σ is linear in it. The moments about the origin that most programs carry lose |c|²/L² of their digits.

**Exact integrals.** A closed surface of triangles through signed tetrahedra with one common point near the body; the cells of a mesh, also curved ones, through a quadrature that integrates x xᵀ det J exactly.

**Axes with their uncertainty.** Moments closer than 1e-9 of the largest count as equal and are reported as a group. For the others the angle by which an error δJ can turn the axis is bounded by arcsin(2‖δJ‖/gap).

**Design.** Equipment that the structure carries enters every response as a fixed body. The spin response is the ratio of the larger moment across the axis to the moment about it; the tilt response is the first-order angle to the principal axis.

**The grid function now goes through the same moments of the elements** (`mass_properties`); its formula, element by element, is the oracle of DM8. The refusal of a general mesh by `CentreOfMass` and `InertiaComponent` ends, because it is supported now; the two entries leave `test_grid_refusals.py`, shells stay refused (DM12).

**Considered and not used:** Mirtich's projection integrals (the same numbers, longer code); a Jacobi iteration for the 3 × 3 eigenproblem (relative accuracy of the smallest moment beyond 1e-16 · J₃ has no use here); normal-form Euler angles for the axes (singular).

**Limits:** rigid bodies; density linear in x̄; the tilt is a first-order angle; YAML on the regular grid only; no shells.

## Known before this commit

The module was imported, a set of three point masses and one tetrahedron were evaluated, and the older tests of the mass properties passed with the new grid function. **Not run before this commit:** every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DM1 | box, tetrahedron, octahedron and a seven-sided prism, turned and moved, against their formulas; sphere, cylinder, cone, torus from surfaces refined twice | 1e-13; order 1.9 to 2.1, last error 0.5 % | rounding of some 30 products; chords of a circle are second order |
| DM2 | body and point cloud a million sizes away from the origin; **control:** moments about the origin with the parallel axis theorem | 1e-9; at least 1e-3 off | coordinates themselves are rounded at 1e-10 of the size; the control loses twelve digits |
| DM3 | sums in any order, a part removed, rigid motion, momentum and energy of a turning cloud, moment about a line | 1e-12 | rounding of 300 terms |
| DM4 | second moment ≥ 0, triangle inequalities, pseudo-inertia ≥ 0: the same verdict for 2000 random tensors, at least 200 of each kind; all clouds possible | equal | the three statements are equivalent |
| DM5 | moments and axes of 300 random tensors; the angle under random errors against the bound; axisymmetric and spherical bodies | 2e-14; never above, once at least 0.3 of it | backward stable eigenproblem; the worst error of two axes reaches half the bound |
| DM6 | derivatives of moments and axes; one-sided rates of equal moments | 1e-8 and 1e-7; 1e-5 | fourth and second order differences; one-sided difference with step 1e-7 |
| DM7 | cells of seven elements, distorted and curved, against integrals over the boundary (divergence theorem) | 1e-12 | both rules are exact for the polynomials |
| DM8 | grid design with partial, void and carried masses against the old formula; the mesh of a grid | 1e-12 | the same sums |
| DM9 | correction masses in two planes for 50 bodies and axes; bearing forces against the turning masses; **control:** static correction only | 1e-12, axis 1e-10, forces 1e-11; median couple left ≥ 10 % | small dense solves; the axis divides by a gap |
| DM10 | derivatives of the four responses with equipment on grid and mesh; spin and tilt against the exact axes | 1e-7; 1e-4 and 3 θ² | fourth order differences; the rounding of the kink; first-order angle |
| DM11 | the same from a file with units | 1e-9 | the same formula |
| DM12 | refusals | — | — |

## Result (2026-12-25)

First run: 23 passed, 4 failed; log `docs/olcumler/dy1_ilk_kosu.txt`. Last run: 21 of 21, `dy1_son_kosu.txt`.

| ID | Measured | |
|---|---|---|
| DM1 | polyhedra 1.1e-15; orders 1.986 to 1.999, last errors 0.02 to 0.14 % | passed |
| DM2 | surface 1.3e-11, points 5.1e-12, centre exact; control 3e13: with vertices a million sizes away even the triple product of a tetrahedron has no digit left | passed |
| DM3 | 9.5e-16 | passed |
| DM4 | the same verdict 2000 times, 1106 not possible and 894 possible; 200 clouds possible | passed |
| DM5 | moments and axes 1.0e-15; largest angle 0.446 of its bound | passed |
| DM6 | moments 3.7e-9, axes 6.1e-9, repeated 5.6e-7 | passed |
| DM7 | seven elements 1.5e-15 to 3.9e-15 | passed; two meshes changed, see below |
| DM8 | 6.8e-16 | passed |
| DM9 | sums 2.0e-15, left over 5.1e-13, axis 2.3e-12, bearings 4.3e-15; with the static correction alone the whole couple stays | passed |
| DM10 | derivatives 2.6e-13 to 7.6e-12; tilt 4.75 rad where the axis is 0.795 rad away | **missed as registered**, see below |
| DM11 | first run: wrong import in the test; then value for value the same | passed |

**DM10, a formula that was not good enough.** The registered response was the first-order angle |q|, q = (J_aa 1 − J_⊥)⁻¹ p. On the grid of the check equipment turns the axis by 45°, and there it says 272°. As a limit it would still push the right way, as a number in a report it is wrong. The response is now ½ arctan 2|q|, exact when the axis tilts in a principal plane: 0.733 rad for that body. DM10b, written after the first run, compares it with the exact axis for 400 bodies: error below 0.06 θ³ up to 0.1 rad, at most 0.0097 rad (0.56°) up to 40°.

**DM7, two meshes that were folded.** With the curvature I had asked for, cells of the Q9 and T10 meshes were inverted, and `geometry` refused them, as it should. The curvature of the inner edges went from 0.05 to 0.02; the limit is unchanged.

**DM13, written after the first run,** belongs to the post step `mass_properties`: the design, the design cut at one half and the finished surface in one table. On a bracket stopped after 12 iterations the centre of the finished part lies 0.43 elements from that of the design and the principal axis 2.6° away; cut at one half it would be 0.79 elements and 3.9°. A limit on the centre of mass therefore has to be looked at again on the finished surface.

**What follows for users.** `mass_properties` of a grid gives the numbers of before (the old formula is the oracle of DM8), not the same bits. No example of the repository uses these responses.
