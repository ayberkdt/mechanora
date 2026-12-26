# FD_C03: bodies of revolution

Task C03 of [the foundation plan](../../foundation_plan/README.md), second half (the first: [bars and beams](FD_C03_frames.md)). Written on 26 December 2026, before `tests/toporlogy/test_axisymmetric.py` and the new cases of `test_element_checks.py` were run.

## Need

Vessels, nozzles, domes, bearings and discs are bodies of revolution. A part could be revolved and meshed as a solid; NAFEMS LE11 took 2 376 tetrahedra for a stress within 0.4 %. On half of its section it is a small plane problem. The demonstrators of the plan with a nozzle and a liner need it.

## Method

`plane="axisymmetric"` of `ElasticModel` and of an analysis file, `around=True` of the problems below it. The mesh is half of the section, x the distance from the axis, y along it. No new class of elements: the cells T3, T6, Q4, Q9 with a fourth strain u/x and with 2πx dA instead of t dA. All integrals go once around, so forces, reactions, masses and energies are those of the whole body.

* **On the axis** the radial displacement is zero; this condition is added for the nodes there. No point of a rule lies on it. Where a stress is asked for at a node of the axis, u/x is its limit ∂u/∂x.
* **Rules.** One more degree than in the plane; quadrilaterals hold it already. Triangles get two more: with one point a linear triangle has a second motion without energy. The rule of degree 4 of the library is not symmetric, and the integrand is no polynomial, so the matrix would depend on the corner that a cell begins with. `symmetric_rule` has the six points of Dunavant (1985).
* **As a structure** the body has one motion of the whole, along y. The unknown across the axis is called `r`; forces across the axis have no resultant.
* Pressure, traction, forces along the axis, weight, spin, temperature, liquids, springs, glued faces and bolts across the axis work; the mortar integrals go over the ring faces. What is not the same all the way around is refused: moments, forces across, reference points, pins, cyclic faces, other axes.
* Heat conduction, error estimate, refinement, results and report follow. In formulas of a file `r` is x (it was the distance from the origin of the plane).

**Known before this commit.** LE11 on this section was solved before with NGSolve (−105.669 MPa, GA10). Of the code here, only that it is accepted by the type checker is known; nothing was run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| C02-2 | eight new cases (four cells, elasticity and heat) of the twelve checks of every element. The patch begins at the axis. Exact states: wider, longer, and for quadratic cells the bending of a plate into a sphere. Order on a smooth problem with the axis inside | those of FD_C02 | the same questions as for all others |
| AX1 | six points of degree 4: all monomials; turned into themselves | 1e-14 | closed form of the points |
| AX2 | stiffness and displacements of four distorted meshes, with and without the axis, against scikit-fem with its own form | 1e-12, 1e-10 | as in FD_C02: the same points, other code |
| AX3 | tube under pressure (Lamé), four cells, three uneven meshes: displacement, force of the ends, hoop stress | order 1.8 and 2.8; 1 % on the last mesh | the plan asks 1 %; claimed orders 2 and 3 less 0.2 |
| | a tube that is stiffer around, with all entries of D different | 1e-4 displacement, 2 % stress | closed form; a mesh of ten cells |
| AX4 | sphere under pressure, 4 mm cells: displacement, all four stresses at all nodes, on the axis apart | 1e-3, 2 % | error of recovered stresses at a surface; the plan asks 1 % of refined goals, here it is every node |
| AX5 | solid spinning cylinder with its axis, T6 and Q9 | 1 % of the largest stress, also on the axis | as above, a smooth field |
| AX6 | conduction through a tube (logarithm), its stresses with held ends, a wall and a film | 1e-4, 1e-5 of the heat, 1 % of the stress | eight quadratic cells through the wall |
| AX7 | NAFEMS LE11 from a file | 0.5 % of NGSolve's value, 1.5 % of the target | the target is itself 0.6 % off (GA10) |
| | the sphere with the same triangles in CalculiX | 2e-3 of the displacement | it makes wedges of 2° of the cells and uses other points |
| AX8 | weight, force, liquid, springs of a body with a slanting side; mass and volume after Pappus | 1e-10; 2 % for a liquid whose surface cuts a facet | sums; the kink lies inside a facet |
| AX9 | constant stress across a joint of two meshes that do not fit, around and along the axis | 1e-9 with the mortar method, more than 1e-3 node by node | the patch test; the second shows that the first sees something |
| | a bolt | 1e-8 | constant stress |
| AX10 | frequencies of a slender free cylinder against the rod with Love's correction | 2e-4 | the correction is of the order (R/L)² = 3e-4 and good to its square |
| | multigrid against elimination; `check_structure` | 1e-6, fewer than 80 iterations; those of FD_C01 | the tolerance of the iteration |
| AX11 | estimated over true error of a tube, four cells | 0.7 to 1.4 | wider than in the plane (GA5: 0.8 to 1.2 on fine meshes), these are coarse |
| | a vessel refined from a file to 2 %, with a limit and a report | reached; hoop stress within 5 % of Lamé's far from the dome | the bending from the dome has died away three lengths below |
| AX12 | 17 wrong models and three wrong files | refused, with the reason | failing closed |

Falsified if a cell fails the patch at the axis, if the stress at the axis is worse than elsewhere, or if a force is that of a radian or of half the body.

## Not here

Loads and modes that change around the axis (Fourier), torsion about the axis, contact, large displacements and material history on these cells.
