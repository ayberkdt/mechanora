# GP_G6a: axes and sections of slender parts

Geometry programme, task G6.2. Branch `geometry/program`. Code: `toporlogy.cad.cross_sections`, `toporlogy.fem.mesh.cross_section`, `toporlogy.workflow.slender`; the coupling `kyz` of `toporlogy.fem.frame.Section`.

## Need

A rod, a spar or a stiffener of a CAD part is a beam to an engineer, but a beam needs seven constants of its section, and only area and second moments can be read off a drawing. The torsion constant of an open section is a hundredth of its polar moment, and a shear centre may lie outside of the section. The frame of the library had formulas for rectangles, tubes and boxes; for any other outline the torsion constant had to be given and the shear factor was guessed.

## Method

* `cut_through`: the kernel cuts the solid with a plane; lines and circles stay lines and circles in the drawing of the section.
* `axis_of`: from one end cap to the other in steps; a step ends where the chord between two centroids makes the same angle with both sections, which is exact on a circle.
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
