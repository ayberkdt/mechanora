# GP_G6a: axes and sections of slender parts

Geometry programme, task G6.2. Branch `geometry/program`. Code: `toporlogy.cad.cross_sections`, `toporlogy.fem.mesh.cross_section`, `toporlogy.workflow.slender`; the coupling `kyz` of `toporlogy.fem.frame.Section`.

## Need

A rod, a spar or a stiffener of a CAD part is a beam to an engineer, but a beam needs seven constants of its section, and only area and second moments can be read off a drawing. The torsion constant of an open section is a hundredth of its polar moment, and a shear centre may lie outside of the section. The frame of the library had formulas for rectangles, tubes and boxes; for any other outline the torsion constant had to be given and the shear factor was guessed.

## Method

* `cut_through`: the kernel cuts the solid with a plane; lines and circles stay lines and circles in the drawing of the section.
* `part_axis`: from one end cap to the other in steps; a step ends where the chord between two centroids makes the same angle with both sections, which is exact on a circle.
* `cross_section`: Saint-Venant's torsion by the warping function (from above) and by the stress function (from below) on the same mesh; shear by the stress function of flexure for a Poisson ratio of zero; the energy gives a (2, 2) compliance; the shear centre from the torque of the shear stress; the warping constant.
* `beam_of`: a frame whose members have the sections at their middles. `struts_of`: round bars of a truss by their cylinders.

## Sources

Saint-Venant's torsion and flexure and the closed forms of the half circle, the triangles and the slit tube are textbook matter (Timoshenko and Goodier; from memory, checked against each other here). Cowper 1966 for the circular tube (used before). `sectionproperties` (R. van Leeuwen, MIT licence) as another program; it was run in an environment of its own and no line of it was copied.

## Known before this commit

Seven sections against closed forms: J to 1e-4, ky to 2e-4. Four parts as beams and as solids (a T bar, a quarter of a ring, a tapered bar, a tube with a D section, slenderness 8 to 16): bending and tension within 0.0 to 0.8 % (the ring 0.5 % after its solid mesh was refined), first frequencies within 0.4 %. Torsion of the T bar +5.6 %, because its warping is held at the root, and of the D tube −4.9 %, because its end is not stiffened and loses its shape where the torque comes in; hence torsion is compared between the quarter points below. The sections of the other program were computed; its J of the D tube, 28163, lies 0.13 % above ours.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SC1 | eleven sections (circle, tube, ellipse, square, two rectangles, equilateral and right triangle, half circle, hexagon, slit tube): torsion constant, shear factor, shear centre, warping constant where a closed form or a table exists | 0.1 % | the acceptance criterion |
| SC2 | the two bounds of J enclose the truth for the six outlines with straight sides; J is not the polar moment | no violation; ratio as the formulas say | energy principles |
| SC3 | six other sections against sectionproperties: A, second moments, J, shear centre, shear factors, warping constant | 0.1 % + what a finer mesh changes in the other program | it reports no error of its own |
| SC4 | stresses: the parabola of shear and the largest torsion stress of a rectangle; the resultants of the stress are the section forces | 1 % at the nodes; 0.2 % of the forces | mean of linear gradients over the cells |
| SC5 | sections of seven solids by 12 planes, moved at random: area and centroid of the drawing | 1e-9; 1e-6 for curves that are no circles | formulas; biarcs |
| SC6 | axes of a quarter ring, an S of two arcs and a helix, by their points and lengths; a part with three ends, a cube | 1e-8 of the length for arcs, 1e-3 for the helix; refused, or said to be no beam | exact on arcs, third order otherwise |
| SC7 | four new parts (hexagonal bar with a bore, S bar, conical tube, Z bar) as beams and as solids: two bendings, tension, two frequencies, twist between the quarter points (not for the open Z) | 1 % | the acceptance criterion |
| SC8 | a planar truss and a cubic cell of round rods and tubes: points, members, radii | as drawn, 1e-6 mm | the axes are in the shape |
| SC9 | an unsymmetric section in drawings turned by any angle: the same deflections, rotations and frequencies of a frame | 1e-3 | a drawing has no direction of its own; the meshes of the turned drawings differ |

## Falsifiers

A torsion constant outside of its bounds on an outline with straight sides. A part whose beam is more than 1 % off and that has no note about it.

## What the tests can show

That the constants are right for one material and small strains, and that beams of such sections follow slender solids. Not the stresses at ends and corners, not sections of several materials, not the torsion of open sections whose warping is held.

## Result

**First run (`docs/olcumler/GP_G6a_ilk_kosu.txt`): 15 passed, 7 failed.** Three failures were wrong expectations of the tests, three were faults of the code, one is a limit that stays missed.

* *Hexagon, −0.30 %.* The number 0.1154 d⁴ was given from memory. The two bounds, 4e-4 apart, exclude it. The test now computes the value from a series that is zero on the sides: 18408.1 against 18408.1 (1.0e-6).
* *Slit tube, warping constant −0.12 %.* The formula was that of a closed slit; the slit as drawn, a thousandth of a radian, takes 0.12 % away. With the formula of an open arc: −1.5e-5.
* *Parabola of shear.* The force stood in the corner of the drawing and twisted the section; it stands in the middle now.
* *Ellipse, warping constant −0.23 %.* The meshes were refined for the torsion constant alone. Now the shear and the warping constant have to be settled too.
* *S bar, length 2.3e-5 instead of 1e-8.* The step across the joint of two arcs is on no circle, and its wrong tangent was carried on. Now the tangent is the direction between two sections beside the station, and steps become smaller where the curvature jumps: 3e-12.
* *Turned drawings.* The meshes were refined everywhere for the sake of the inner corners until there were too many cells. Now they become finer at the corners: an I section to 1e-4 with 2500 cells in 0.4 s.
* *Z bar, second frequency −14 %.* **Stays missed** (strict expected failure): this mode turns the section, its warping is held at the root, and the frame has no unknown for warping. `beam_of` says so in its notes. The other four parts and all other quantities: within 0.7 %.

**Found on the way**: the kernel cuts nothing at all with a plane that is parallel to the axis of a cylinder but for 1e-9. `cut_through` gave an empty section without a word; now it tilts the plane by 1e-5 or raises an error when corners of the part lie on both sides. An arm beside another one (a U bar, a helix) had made two pieces and was refused; the nearest piece counts now, and `beam_of` compares the sum of the sections with the volume.

**Second run, with cases that were added after these changes** (a flat ellipse turned by 25 degrees, a ring open by 0.9 rad, a bar with two bends in two planes, a U bar): 23 passed, 1 expected failure (`GP_G6a_ikinci_kosu.txt`). Largest error of a constant with a closed form 1.6e-4; six sections against the other program within what its own finer mesh still changed.

## Added later

SC3 in numbers: area, second moments, torsion constant and shear factors of the six sections are within 0.26 % of sectionproperties, the warping constant within 0.81 % (D tube, where the other program's finer mesh had changed it by 1.1 %).

## 31 December 2026: the Z bar of SC7

Beams now warp ([FD_C03_frames](FD_C03_frames.md), FR12). The two frequencies of the Z bar are −0.14 % and −0.07 % beside the solid (the second was −14 %), and SC7 holds as registered. New is SC7b: the same bar under a torque, against T10 cells two of which go through the walls. The rotations at a quarter, half and three quarters of the length are +1.2, +0.7 and +0.3 % beside the solid; without the warping constant they would be 153, 69 and 42 % too large. With one cell through the walls, as SC7 has them, the solid itself is 2 % too stiff in torsion.

A section has one more constant for this, J_s, for the shear that a changing warping needs. Closed forms: ellipses to 1e-3; thin flanges of an I section 5/12 h² b t to 0.7 and 0.4 % at 1/40 and 1/80 of their width in thickness (SC9). Short bars between two plates that keep them from warping, against T10 cells: rectangle, box, I section and channel twice as long as they are large within 3.3 %, four times as long within 1.4 % (SC7c).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cross_sections.py::test_sc7_beams_and_solids[Z bar]` | method fixed | itself |
<!-- /vv_kapanan -->
