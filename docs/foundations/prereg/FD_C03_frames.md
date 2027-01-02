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

## Result

First run (`docs/olcumler/fd_c03_ilk_kosu.txt`): of the 38 tests here 5 failed. No formula of `fem/frame.py` had to be changed. Final run: all passed but for the four that are kept as missed; the same with the oldest supported versions, where pyfe3d is not installed.

| Failed at first | Why | What was done |
|---|---|---|
| FR8, second and third frequency with shear | 2.6e-4 and 1.1e-3 too high instead of at most 2e-4. The claimed order four holds without shear only. A member has one shear strain for its whole length; the loads of its own inertia need one that changes along it, which costs (kh)²/12 of the share of shear in the strain energy | **missed as registered**, kept as expected failures (also the order of three cases of C02-2). A new test compares the errors with this expression for three frequencies and 12, 24, 48 members: within 2 %. The claim in the module notes was corrected. More members help, 48 of them are 3e-4 of the third ω² |
| B02 | the reference value had five digits, the formula more; the manifest refused itself | value written out |
| FR1, FR7 | a comparison of zeros with a relative limit | tests repaired |

| ID | Measured | Verdict |
|---|---|---|
| C02-2 | six cases: exact states 3.6e-14, energy 5.2e-14, mass and loads 4.5e-16, turning 1.1e-15; order without shear 3.95, with shear 2.58 between 4 and 16 members (claimed now: 2) | met; the registered order **missed** with shear |
| FR1 | all closed forms | met |
| FR2 | at most 1.6e-13 for L/h = 1 to 10⁴, with one and with eight members | met |
| FR3 | stiffness 2.7e-15, mass 2.8e-14 against pyfe3d 0.12.3 | met |
| FR4 | full sections at most 1.5e-4, round ones 4.7e-5; box 1.3 % (wall 1/40) and 2.8 % (1/20); tables met | met |
| FR5, FR6, FR7 | balance, hinges, trusses, offsets | met |
| FR8 | first frequency 1.8e-5 above; free frame, mass, spring, certified modes, B02 (static values 1.7e-13, frequency 1.7e-5) | met; second and third **missed** |
| FR9 | solid 0.18976, beam 0.18971 (0.02 %); shear is 3.6 % of it | met |
| FR10, FR11 | | met |

Not independent of each other: FR3 and `fem/frame.py` use the same idea in two codes. What stands apart from it are the closed forms, the solid and the sections on a mesh.

## 31 December 2026: warping (FR12)

Two misses of the geometry programme had one cause (SC7 in [GP_G6_sections](GP_G6_sections.md), JS5 in [GP_G6c_joined](GP_G6c_joined.md)): a section leaves its plane when it is twisted, an open thin one most of all, and the frame had no unknown for that. A section with a warping constant `Cw` now gives its member one more unknown at each end, the size f of the warping u_x = f ω.

**Equations.** The bimoment is B = E C_w f′. Where it changes the warping stress needs a shear stress, which carries a part of the torque: T = G J θ′ + G J_s (θ′ − f), B′ = −G J_s (θ′ − f). So f = T/(G J) + A e^(−κx) + B e^(−κ(L − x)) and θ′ = (1 − μ) T/(G J) + μ f with μ = J_s/(J + J_s), κ² = μ G J/(E C_w), and the member is the exact solution of this. Without J_s (infinite) f = θ′ and this is Vlasov's equation, quoted from memory (Vlasov 1961) and not read in this session. J_s = C_w²/∫|∇χ|² with −∇²χ = ω comes from the energy of that shear stress on the mesh of the section, as the shear areas do; own derivation. The consistent mass has the same motion and ρ C_w f². What axial forces do to a member (`stiffness_of_tension`) has the same twist.

**Choices.** Members that go on in each other share the unknown (less than 20° apart, C_w and J within a factor of two); a hinge ends that. `fix` holds the warping where it holds all six motions. `FrameSolution.warping` gives f and the bimoment.

**Vlasov's equation alone was not enough.** The first version of this day had f = θ′. Between two plates that keep them from warping, bars twice as long as their section is large came out too stiff against T10 cells: I section 23 %, channel 30 %, rectangle 7 %, box 9 % (SC7c); a box is then worse than without any warping (4 % too soft). With J_s they are 2.3, 3.2, 0.7 and −0.2 % off, and at twice that length 0.9, 1.4, 0.4 and −0.5 %.

| Check | Result |
|---|---|
| a torque at the end, one end or both held, free to warp; κ L from 0.01 to 60, J_s from 0.1 J to infinite, one member and five | closed forms to 2e-7 |
| loads along a member that leave the shear centre aside, one member against twelve; an even torque | 1e-9; closed form to 1e-6 |
| first frequency of torsion against the root of the determinant, 1, 2, 4, 8 members | +5.8e-3, +5.9e-4, +4.0e-5, +2.5e-6: fourth order |
| columns that turn about themselves, or bend and turn because their shear centre is not their centroid, 16 and 8 members | 1e-7 to 4e-5 above the closed forms, fourth order; with J_s 3e-4, second order, as all beams with shear (FR8) |
| energy, balance, rigid motions, the places that a member carries, a hinge between two members | as for any other structure; closed form to 1e-7 |

Not here: derivatives by the sizes of such sections (refused); what the shear of the warping does together with a shear force in a section without two axes of symmetry; and the warping stresses in `stress` (bimoment · ω/C_w comes to them).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_frame.py::test_fr8_frequencies_as_registered[2-2]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]` |
| `test_frame.py::test_fr8_frequencies_as_registered[2-3]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]` |
| `test_frame.py::test_fr8_frequencies_as_registered[3-2]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]` |
| `test_frame.py::test_fr8_frequencies_as_registered[3-3]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]` |
| `test_element_checks.py::test_c02_2_beams_with_shear_of_the_registered_order[beam tube]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]`<br>`test_element_checks.py::test_c02_2_all_elements[beam tube]` |
| `test_element_checks.py::test_c02_2_beams_with_shear_of_the_registered_order[beam rectangle]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]`<br>`test_element_checks.py::test_c02_2_all_elements[beam rectangle]` |
| `test_element_checks.py::test_c02_2_beams_with_shear_of_the_registered_order[beam in the plane]` | finding | `test_frame.py::test_fr8_how_frequencies_depend_on_the_members[12]`, `[24]`, `[48]`<br>`test_element_checks.py::test_c02_2_all_elements[beam in the plane]` |
<!-- /vv_kapanan -->
