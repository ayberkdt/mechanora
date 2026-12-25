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

## Result

*(after the first run)*
