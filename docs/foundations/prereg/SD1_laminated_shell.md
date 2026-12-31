# SD1 — layered shell (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work package WP03-T1. Production code: `core/laminate_section.py`, `core/laminate_elasticity.py`, `fem/laminated_shell.py`, and extensions of `core/laminate.py` (batches, ply density) and `fem/shell.py` (nodal normals, parametric surfaces, edge loads). Tests: `tests/toporlogy/test_laminated_shell.py`, `tests/toporlogy/test_shell_crosscheck.py`.

## Why

The library computes A, B, D of a laminate and its first-ply failure at one point, and it has a shell of flat rectangular isotropic facets. No structure can be made of a laminate. The prototype P05 of the research package is a plate and says nothing about curved shells.

## Theory

**Kinematics.** X(ξ, η, z) = X + z d and u(ξ, η, z) = u + z φ with φ = θ × d. The linear strain ½(X,α·u,β + X,β·u,α) is a quadratic in z. Its constant and its linear part are the membrane strain and the curvature of the module notes; the quadratic part, of order (h/R)², is left out. A rigid motion gives d(X)·θ-terms that cancel in every part.

**Transverse shear stiffness.** Equilibrium of a ply: τ_xz,z = −(σ_x,x + τ_xy,y), τ_yz,z = −(τ_xy,x + σ_y,y). With N = 0 and the gradients M_x,x = Q_x, M_y,y = Q_y (all other gradients zero, which satisfies M_x,x + M_xy,y = Q_x and M_xy,x + M_y,y = Q_y) the stresses follow as τ = F(z) Q, and A_s⁻¹ = ∫ Fᵀ G⁻¹ F dz makes the energy equal.
Rohwer's version, as implemented in pyfe3d, sets M_xy,x = Q_y in the first of the two bendings and takes only τ_xz from it. Both agree for cross-ply laminates and differ when plies lie at an angle.

**Shear stress in the plies.** τ = F(z) Q is an estimate. The stress from the real gradients of the strains, ∫(Q̄ (e,x, e,y)), satisfies equilibrium of the theory. In the element the gradients come from a plane fitted to the strains at the centres of the elements around, and the difference between the shear resultant of the element and that of the gradients is added with F(z), which matters at borders.

**Membrane field.** With x_r, x_s, x_d the three geometry vectors of a bilinear element, the coefficient e_d = x_d·u_d of the covariant membrane strains answers in a warped element to bending. In a flat one it is a combination of the five others. The element uses that combination always.

**Considered and not used:** quadrilaterals with nine nodes (exact for curvature, but four times the band width, and the rest of the library has four-node facets); a layerwise theory (degrees of freedom grow with the plies; local three-dimensional models exist in `fem/mesh`); one-point shear as in `FlatShell` (kept as a control: on a regular mesh it has two hour-glass modes that only the borders hold).

## Known before this commit

Pilots, scripts not kept in the repository, all with the code of this commit:

- rigid motions 9e-15, six zero modes; `FlatShell` reproduced to 2e-15; ply stresses equal to `Laminate` to 2e-15;
- square plates [0/90/90/0], [0/90], [45/−45], [30/−30]₂, a/h 5 to 1e5: error at 32 × 32 at most 0.08 %, orders 1.98 to 2.03, on the distorted mesh at most 0.12 %; with full shear integration 0.06 instead of 1 at a/h = 1000;
- quarter cylinders, R/h 10, 100, 1000: 0.13 % at 32 × 32, order 2; flat facets stay 0.6 % away at R/h = 10;
- Scordelis–Lo 0.29905, 0.30070, 0.30141, 0.30180 for n = 16 to 128, with one-point shear 0.30199; hemisphere 0.09276, 0.09330, 0.09350, 0.09359; twisted beam 0.9981 to 0.9986 of the limits; pinched cylinder 1.007 of the value usually quoted, still rising (a point load on a shear-flexible shell has no limit, so this problem is not used);
- hemisphere with inner nodes moved by a quarter of a cell, 8 × 8: 0.713 of the limit with the plain membrane field, 0.888 with the assumed one;
- frequencies 0.09 to 1.0 %, buckling 0.09 to 0.56 % at n = 32, order 2;
- NAFEMS strip: 1.0553 mm, 676.5 MPa at the outer Gauss points (682 when extrapolated), 4.071 MPa; sandwich: 0.12217 in, 34 340 psi and 13 410 psi in the middle of the face;
- theory against elasticity at a/h = 10: deflection 0.2 to 3.2 %, shear stress from gradients 0.6 to 2.3 %, in-plane stresses 1.4 to 6.3 %, all falling with (h/a)²; shear stress from the resultants 10 to 28 % at every slenderness; the closure of pyfe3d is worse for eight of the ten laminates with random or mixed angles and better for [30/−30]s;
- pyfe3d: panel 0.1 to 1.0 %, frequencies 0.1 to 0.3 %, buckling 0.5 to 1.2 % apart; with its shear stiffness in our element 0.01 to 0.1 % (frequencies, buckling);
- derivatives 1e-5 with a second order difference.

**A number that does not agree.** arXiv 1312.4032 quotes for the simply supported [0/90/90/0] plate of Pagano deflections of 0.7430 (a/h = 10) and 1.954 (a/h = 4) and stresses. The exact solution here gives the same stresses in all printed digits and deflections of 0.7370 and 1.9367, 0.8 % lower. It was checked in another way (LS6a): the displacements alone, put into the full law and equilibrium, leave residuals at rounding level, the surfaces are loaded as they should be and the work equals twice the strain energy. The solution of these equations is unique, so the difference must lie in the data or the definition behind the printed deflections, which could not be read. LS6b compares the stresses only.

**NAFEMS R0031.** The report was not available. The targets are those printed in the OptiStruct verification manual, which gives the materials too. The geometry of both tests was entered from memory (strip 50 × 10 × 1 mm with supports at 10 and 40 mm and plies 0.1/0.1/0.1/0.4/0.1/0.1/0.1; plate 10 × 10 in, faces 0.028 in, core 0.75 in, pressure 100 psi). With these data beam theory gives 683.9 MPa and 4.10 MPa for the strip, and the Navier series 0.1222 in for the plate, so the geometry is the right one. Two manuals print 13.93 ksi for the second stress of the sandwich, one prints 13 390 psi; the series gives 13 414, so the former is a slip of digits. The shear stress target of the sandwich is not compared: the point where it is taken was not stated.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| LS1 | random rigid motions on a curved, warped, distorted mesh, all 24 combinations of directors, shear and membrane field: strain; number of zero modes | 1e-12; six | rounding of numbers near 1; a seventh would be a mechanism |
| LS2 | one isotropic layer, flat facets, one-point shear against `FlatShell`; control: the default element differs | 1e-12 relative | the same integrals in another order |
| LS3 | patch test: each of eight constant strains on a distorted mesh with the slenderness of MacNeal and Harder, unsymmetric laminate | strain 1e-9; solved inner nodes 1e-7, resultants 1e-6 | exact in theory; the condition number at t/L = 1/240 costs digits |
| LS4 | Navier plates: four laminates, a/h 5, 10, 100, 1e3, 1e5: error at 32 × 32, order, distorted mesh; control: full shear integration at a/h = 1000 | 0.1 %, 1.9, 0.2 %; below 0.1 | acceptance criterion of WP03-T1; the distorted mesh has cells up to half as large again |
| LS5 | quarter cylinders of three laminates, R/h 10, 100, 1000; control: flat facets | 0.2 %, 1.9, distorted 1 %; facets above 0.5 % and not converging | closed form of the same theory; 1 % is what a design needs |
| LS6a | exact solution: law, equilibrium, continuity, loads, work balance | 1e-7 to 1e-4 of the largest stress; work 1e-10 | numerical differentiation of polynomials of degree 16 |
| LS6b | printed stresses of the Pagano problem, a/h 10 and 100 | 6e-4 | three printed digits |
| LS6c | theory against elasticity, ten laminates, two materials, twelve directions: deflection, shear and in-plane stress at a/h = 10; order | 5 %, 3 %, 10 %; 1.7 | the theory leaves out terms of (h/a)²; at a/h = 10 a few percent are its known accuracy |
| LS6d | controls: shear stress from the resultants, factor 5/6 for a sandwich | errors above 10 % and 20 % | the wrong models must be seen as wrong |
| LS7 | shear stress between the plies and in-plane stresses of the shell against the theory, all elements, borders included, a/h 5 and 50 | 2 % and 0.5 % at 32 × 32; order 1.8 in plane | second order inside, first order at the border |
| LS8 | free unsymmetric plate under temperature and gradient, distorted mesh, against laminate theory | 1e-8 strains, 1e-7 stresses | constant strain, exact in theory |
| LS9a–c | Scordelis–Lo roof, hemisphere with hole at 64 × 64, twisted beam thick and thin at 96 × 16, limits of Krysl (2022) | 0.5 % | the limits have three to four digits, the meshes are the usual finest ones |
| LS9d | distorted hemisphere at 8 × 8: assumed membrane field against the plain one | half the error | otherwise the field is not worth its lines |
| LS10 | NAFEMS R0031/1 and /3: deflections, stresses, interlaminar shear | 1 %; interlaminar 1.5 % | targets printed with two to four digits |
| LS11 | frequencies and buckling of cross-ply plates against closed forms | 1.2 % and 1 % at n = 32, order 1.8 | the fourth mode has two to three half waves, hence nine times the error of the first |
| LS12 | pyfe3d: curved unsymmetric panel, skew cantilever, clamped plate in shear | 1.5 % with the own shear stiffness, 0.5 % with that of the other code | two different elements on the same mesh |
| LS13 | derivatives of displacements and interlaminar stresses in angles, thicknesses, factors, loads | 1e-7 | fourth order difference |
| LS14 | refusals; a fold keeps its edge | — | — |

Not checked here: large rotations; stresses at free edges, where no plate theory holds; temperature gradients within an element.

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd1_ilk_kosu.txt`, `docs/olcumler/sd1_son_kosu.txt`. Last run in three environments (Python 3.13, NumPy 2.5.5; Python 3.12, NumPy 2.2.6, with pyfe3d; Python 3.11, NumPy 1.26.4): no failure.

| ID | Run 1 | Last run |
|---|---|---|
| LS1–LS5 | passed | plates: 0.08 % at 32 × 32, orders 1.98 to 2.03; cylinders 0.13 %, order 2 |
| LS6a, c, d | passed | — |
| LS6b | a/h = 100 passed, **a/h = 10 failed** | the same, kept as a strict expected failure |
| LS6e, added after run 1 | not there | 0.4026 for the printed 0.403 |
| LS7 | cross-ply passed, **angle-ply failed**: 2.5 and 2.9 % at the border | passed after the element was improved: 0.8 and 0.4 % |
| LS8, LS9, LS10 | passed | roof −0.19 %, hemisphere −0.10 %, twisted beam −0.14 to −0.19 %; strip 1.055 mm, 682 MPa, 4.08 MPa; sandwich 0.1222 in, 34 306 psi, 13 401 psi |
| LS11a | passed | — |
| LS11b | three of four passed, **[0/90] at a/h = 100 failed** | the same, kept as a strict expected failure |
| LS11c, added after run 1 | not there | first four modes, each against its own closed form: at most 0.56 %, order 2 |
| LS12 | passed | frequencies 0.02 %, buckling 0.03 % with the same shear stiffness; panel 0.48 % on this mesh |
| LS13 | **failed**: 6e-7 | passed with larger steps: 1.1e-8 at most |
| LS14 | **failed** | passed after a wrong expectation was corrected |
| LS15, added after run 1 | not there | limit of DR1 (1 %): at most 0.009 % between drilling scales of 1e-4 and 1e-2 |

**LS6b.** The load acts on the upper face, so σ_y differs between the two sides of the 90° plies: 0.4010 above, 0.4026 below. The test read the upper side; the printed 0.403 is the lower one.

**LS7.** The pilots had looked at cross-ply laminates only, where the correction with the shear resultant repairs the one-sided gradient completely. With plies at an angle it does not. The gradient of a one-sided plane is off by half a cell times the second derivative. Taking that out (four corrections, each halves the rest) brings the border to the order of the inside. The limit was not touched.

**LS11b.** The closed forms of the modes (4,1) and (1,1) lie 2 % apart; on coarse meshes they change places and the order of "the third factor" means nothing.

**LS13.** The difference quotient used steps of 1e-4 degrees and 1e-7 in thickness, where rounding of the solution is 1e-6 of the quotient. With steps between 3e-2 and 1e-2 degrees derivative and quotient agree to 5e-9. The limit was not touched.

**LS14.** A drilling scale of zero is allowed on purpose, as in `FlatShell`; the test now uses a negative one.

**LS15, risk R08.** The compliance of `FlatShell` on a curved segment changes by 0.6 to 21 % when the artificial drilling stiffness goes from 1e-4 to 1e-2 (failed check DR1). The moments of one facet have a component along the normal of the next one, and only the artificial stiffness carries it. With one director per node there is no such component: the change is 0.002 to 0.009 %. `FlatShell` is 9 % too soft in the worst case of that study (radial load, t = 0.05).

**What the element does not do.** With inner nodes moved at random by a quarter of a cell, the interlaminar stress is 4 to 7 % off at 32 × 32 (displacements 0.1 %): the strains at the centres are then only first order accurate. The transverse shear stiffness belongs to the axes of the laminate, not to every direction (derivation above).

**Time and memory** (one core, SuperLU): 256 × 256 elements, 396 294 unknowns: set-up 3.5 s, assembly, factorisation and solution 14.4 s, interlaminar stresses 2.2 s, ply stresses of four plies 0.6 s; peak 4.6 GB of the process, of which the strain matrices are 0.4 GB.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_laminated_shell.py::test_ls6b_stresses_printed_for_the_problem_of_pagano[10]` | check corrected | `test_laminated_shell.py::test_ls6e_the_larger_of_the_two_sides_is_printed[10]` |
| `test_laminated_shell.py::test_ls11b_buckling_under_uniform_compression[[0, 90]-100]` | check corrected | `test_laminated_shell.py::test_ls11c_every_buckling_mode_against_its_own_closed_form[[0, 90, 90, 0]-10]`, `[[0, 90, 90, 0]-100]`, `[[0, 90]-10]`, `[[0, 90]-100]` |
<!-- /vv_kapanan -->
