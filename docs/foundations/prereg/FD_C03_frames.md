# FD_C03: bars and beams

Task C03 of [the foundation plan](../../foundation_plan/README.md), first half (the second: [bodies of revolution](FD_C03_revolution.md)). Written on 26 December 2026, before `tests/toporlogy/test_frame.py`, the new cases of `test_element_checks.py` and the benchmark `B02` were run.

## Need

The library has cells for plates, solids and shells. A strut, a truss, a stringer or a shaft had to be meshed as a solid or drawn as a shell, which takes a hundred cells across for what a member of the beam theory holds exactly. The plan needs frames for buckling (T05, benchmark B03), structural dynamics (D01) and rotors (D05); the audit found no bar and no beam.

## Method

`fem/frame.py`. A `Frame` is a structure of C01 (`LinearStructure`), so static solution, forces of the conditions, digest, checks and dynamics are those of all others; no solver is written again.

**One member for all theories.** Section forces and strains of the reference line belong together by a compliance S (6 × 6): tension, shear, torsion, bending about any axes, and the offsets of centroid and shear centre. The displacement of a member is the rigid motion of its first end plus the integral of its strains, so its stiffness follows from F = ∫ R S Rᵀ alone. Timoshenko's beam is a shear flexibility in S; without it the same line of code is Euler and Bernoulli's beam. Nothing has to be integrated with fewer points, so nothing can lock. The plan names reduced integration as the way out of locking; it is not needed here.

Mass and loads along a member use the displacements that belong to this stiffness (Friedman and Kosmatka 1993; only the abstract was read, the matrices are derived here). Loads: forces and moments at points, forces along members that change linearly, weight, temperature with a slope across the section. Bars, hinges about all axes or one, rigid links, springs, bodies at points. Results: displacements between the points, section forces, normal stress at the corners of a section, shear stress of torsion.

Sections: rectangle, tube, thin box, any outline (torsion constant to be given). Shear factors are those for a Poisson ratio of zero.

`static_solution` also gets something that all structures share: if a system cannot be solved because the structure can move inside (a hinge too many), it names the place where it moves most.

**Known before this commit.** The formulas were checked by reading and on paper; no line of `fem/frame.py` was run. pyfe3d 0.12.3 derives its beam with couplings in the same way (flexibility of the clamped member); this was found while reading its conventions, after `fem/frame.py` had been written. So FR3 is an independent implementation, but not an independent idea. The torsion constants of the tables are from memory (Timoshenko and Goodier).

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| C02-2 | six new cases (tube, rectangle, without shear, in the plane, bars in the plane and in space) of the twelve checks of every element; bending with shear is an exact state | those of FD_C02 | the same questions as for all others |
| FR1 | rods, cantilevers in both directions and oblique, a load between supports, clamped beams under loads along them, one support too many, temperature, a settlement: displacements, section forces, reactions, between the points as well | 1e-9 to 1e-10 | the closed forms are exact and so is the member; the rest is rounding |
| FR2 | cantilever, L/h = 1, 10, 100, 1 000, 10 000, one and eight members, against the exact value with shear | 1e-9 up to L/h = 100, 1e-6 above | the plan asks 1 %; the stiffnesses of tension and bending differ by (L/h)², which costs digits |
| FR3 | three random frames in space with 18 members of four sections (an angle with its reference line at a corner among them) and two materials: stiffness and mass against pyfe3d | 1e-10 of the scaled matrices | both are exact integrals; three times sixteen digits less the products of the transformation |
| FR4 | area, moments, torsion constant and both shear factors of five full and hollow sections against a solution on a mesh of the section | 2e-4 (straight), 5e-4 (round) | error of the mesh; the edges of circles are parabolas |
| | the same for a box with walls of 1/40 and 1/20 of its side | 2 % and 4 % | the formulas are for thin walls, the error is of the order of t/b |
| | torsion of rectangles 1:1 to 1:10 against the tables | 6e-4 | three digits in the tables |
| FR5 | balance at every point and between two cuts of every member in random frames; stresses of an angle integrate to the section forces; bending of an angle against its main axes | 1e-7 to 1e-9 | sums of numbers that are ten to a thousand times larger |
| FR6 | a truss by hand, three bars with one too many, a warmed bar, a tripod, a beam with a hinge, a hinge about one axis | 1e-9 | closed forms |
| FR7 | reference line beside the centroid against rigid arms: motions, reactions, stresses, frequencies | 1e-9; stresses 1e-6 | the same structure twice |
| FR8 | three frequencies of a simply supported beam with L/h = 10 with shear and rotary inertia, 24 members | 0 to 2e-4 above | the order is four and Ritz's values lie above |
| | a free frame, a mass at the end of a beam, a spring; the certified modal analysis of the library | six zeros; 1e-3; 1e-10; 1e-7 | rigid motions; the shape of the beam under its own mass; closed form; two ways to the same numbers |
| | benchmark B02 | in its file | with the reason of each |
| FR9 | a cantilever with L/h = 4 as a solid of 4 608 hexahedra, held on the average at its root, extrapolated from two meshes | 1 %, while shear is more than 3 % of the deflection | the two theories agree up to what happens at the ends |
| FR10 | `check_structure` on a frame in space and on one with bars and a hinge | those of FD_C01 | the same questions as for all others |
| FR11 | 35 wrong inputs and three structures that can move | refused, with the place | failing closed |

Falsified if a closed form is missed by more than rounding, if the deflection of a slender beam falls behind the exact one, or if a wrong frame gives a number.

## Not here

Warping, open sections that are thin in torsion, curved members, large rotations, buckling (T05), frames in analysis files.
