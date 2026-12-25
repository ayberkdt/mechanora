# DY21 — what a structure carries after buckling and with an imperfect shape: Koiter's expansion, the largest load, its derivatives, the worst deviation, design (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP09 of the programme. Production code: `fem/koiter.py`, `fem/imperfect.py`, `StVKSolid.whole` in `fem/cubic_model.py`. Tests: `tests/toporlogy/test_imperfections.py`.

## Need

The library finds limit points and follows a structure with an imperfection of a given shape (`solvers/imperfection.py`, `optimization/imperfect_panel.py`, both after a design is finished). It cannot say whether a structure is sensitive at all, which shape is the worst, what several modes do together, what a random or a measured shape means for the load, or how the load that is carried changes with the design. The programme asks for the last point in particular: *can a structure be designed for the load it carries with an imperfect shape instead of the critical load of the linear analysis?*

## Method

The energy of the elastic solid with Green's strain is a polynomial of degree four in the displacements. Its third and fourth derivatives are integrals of products, computed exactly. At the critical state of the nonlinear path before buckling the structure is reduced to its critical modes and the load as one more direction, so that the energy is complete to degree four in both. A stress-free deviation of the shape enters by a few numbers: some push the structure into its modes, the others move the critical load. The path of the small energy gives the largest load for thousands of deviations.

The whole solid with the same deviation is followed along its path to the limit point itself. There the null vector of the tangent gives the derivative of the load by the modulus or width of every element and by the shape, without another solution. The worst deviation in a given norm solves ψ = −εW⁻¹g/√(gᵀW⁻¹g) with g the derivative by the shape; a design for the worst case uses the derivative with the worst deviation held.

**Prior work, seen in search results and not read:** arXiv 2505.09373 (abstract and introduction only) designs trusses and frames with the first two coefficients of the expansion as constraints; ASCE J. Struct. Eng. 115(11), 1989 (abstract) treats the L-frame. The formulas here are derived in the module notes. No claim of novelty is made.

**Considered and not used:** differences of the tangent for the higher derivatives (written first; the integrals are exact and faster); a prescribed amplitude of the mode to follow the path (written first; it fails where the mode is not known or is also part of the unbuckled path); arc length with a count of sign changes only (it passes a bifurcation without a sign for it); the coefficients of the expansion as the aim of a design (they say how sensitive a structure is, not what it carries).

**Limits:** elastic material, small strains, dead loads, plane and solid elements of a mesh with elements that can bend. A shell needs many solid elements. The limit point found is the first on its path, not a proven smallest collapse load. The worst deviation is a stationary one next to the start, not a proven worst of all. Residual stresses are not treated.

## Known before this commit

Much was tried while the modules were written: the column at slenderness 10 to 40 (errors of the load −0.81 (t/L)², of the coefficient −6.6 (t/L)²); the oblique frame of KO2 (coefficients against the branch to 2e-5 and 5e-5); the triangle at slenderness 40 (whole solid and small energy to 3e-7 of the load at ε = 0.001 and 7e-3 at 0.1); seven arches; the L-frame at three slendernesses (1.4102, 1.4212, 1.4184 π²EI/L²); derivatives by differences on one arch; the worst deviation of one arch (0.8956 of the critical load, the first mode of the same size 0.952); and the design loop of KO9 with rise 10: the linear optimum promises 13 % more, carries 3 % less when nearly perfect and 1 % more with the worst deviation; the design for the load that is carried gains 8 %. **Not run before this commit:** the test file as it stands, the limit of the triangle against beam theory, the random energies of KO5, the 60 random shapes of KO6, the snap of KO7, the measurement of KO8, the refusals.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| KO1 | clamped column, slenderness 20 and 40: critical load against Euler, second coefficient against π²/8 (δ/L)² of the elastica, extrapolated; no first coefficient | 2e-5 and 2e-4; 1e-3 and 1e-2 at 40; 1e-7 | the solid differs by shear and shortening of the order (t/L)²; the next power is left |
| KO2 | oblique closed frame under equal dead pressure on all surfaces: uniform shrinking, load in closed form, both coefficients against the branch of the whole solid by differences | 1e-9; 1e-9; 1e-4 and 1e-3 | exact state of an isotropic solid; the coordinate along the mode differs by the path before buckling |
| KO3 | triangular frame with a double mode: critical load against slope-deflection equations for t/L → 0; cubic form without a trace; largest load of the whole solid with the worst deviation of four sizes | 0.5 %; 1 %; difference over loss 1e-3, 5e-3, –, 0.1 | extrapolation from three meshes; the supports are not symmetric; next powers of the deflection |
| KO4 | arch with the load at the top: loss of load ∝ ε^(2/3), small energy against the whole solid, and against the path follower of `solvers/continuation.py` | exponent ± 0.03; 1, 1 and 3 %; 1 % | next powers; the maximum of a parabola through three points of a path |
| KO5 | largest loads by the paths of the small energy: closed form for one mode; two modes with random coefficients against the equations of a critical point | 1e-5; 1e-5 | step 0.02 with a cubic through both ends |
| KO6 | worst shape: not better than 60 random ones of the same size, half of them next to it; against the first mode of the same size; the mode itself in the norm of the strain energy | never; loses at least 1.5 times as much; 1 − cos 1e-5 | the claim; what is usual in practice; identity up to the path before buckling |
| KO7 | derivatives by width and by shape against differences of fourth order, for a load lost sideways and one lost by a snap; sum over the widths | 1e-6; 1e-10 | differences; the load is of degree one in the widths |
| KO8 | random shapes: sampled loads against the closed distribution; 20 shapes in the whole solid; a measurement at nine points | 4 standard errors; error at most half of the one without the change of the critical load; the whole solid inside the 99 % band, which is 40 % narrower | sampling; the claim for κ; the claim for the measurement |
| KO9 | **demonstration**: widths of an arch for the linear critical load and for the largest load with the worst deviation, equal volume | linear design: promises at least 10 %, carries not more when nearly perfect, at most 3 % more with the worst deviation; the other at least 6 % more | the question of the programme; the numbers were seen before |
| KO10 | L-frame without a critical point: largest load against beam theory for t/L → 0; a deviation of either sign | 1 %; one sign lowers it, the other does not | extrapolation; asymmetric |
| KO11 | refusals: load that pulls, no load, one mode of a double one, leaving a path sideways, no maximum | messages | a wrong answer looks like a right one |

## Result

To be written after the first run.
