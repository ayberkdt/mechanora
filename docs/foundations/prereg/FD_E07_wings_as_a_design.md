# FD_E07: wings that are designed against divergence and flutter

Plan item E07 (aeroelastic design and composite tailoring). Branch `foundation/g5`.

## Need

The library finds the speeds at which a flexible wing diverges or flutters (E01 to E05) and it designs frames and laminates (O02, L-slices). No design knew these speeds, and there was no derivative of a flutter speed.

## What was there

`Aeroelastic.flutter` (count of growing motions, edges on the exact forces), `FlexibleWing` with strips and a doublet lattice, `Divergence.change` (derivative of the dynamic pressure of divergence), `SizedFrame` and `LaminateModel` with derivatives of K and M by sizes, angles and thicknesses.

## Method

**Derivative of an edge.** At the edge Z(iω, U) x = 0 and yᴴ Z = 0. yᴴ dZ x = 0 for the changed structure is one complex equation for dU and dω, so dU = Re κ yᴴ (dK − ω² dM) x with one κ (`Aeroelastic.change`, `EdgeChange`).

**The whole structure.** A search with a few modes says which motions begin to grow. Each edge is then moved to where the structure with all its unknowns has it (`FlexibleWing.whole`): Newton's method on the singular matrix I − ½ρU² Q(ω/U) (K − ω²M)⁻¹ P of the size of the panels. So the derivative does not feel that modes change with the design.

**The response.** `optimization/flutter.py`, `SpeedRatio`: p-norm of (required / critical speed)² over all edges of flutter and divergence up to a highest speed. `switches()` lists the evaluations in which another motion comes first.

Demonstration `examples/foundations/tailored_wing.py`: plate wing of 300 × 75 mm, swept forward by 30 degrees, plies of IM7/8552; least mass with no critical speed below 30 m/s and a bounded tip deflection; three angles and six thicknesses, against a balanced lay-up of 0 and ±45 degrees and a quasi-isotropic one.

## Sources

The perturbation of a neutral point is the implicit function theorem; Theodorsen's forces as in FD_E01. Nothing new was read. The advantage of plies that couple bending and torsion for wings swept forward is textbook knowledge, from memory.

## Known before this commit

`FlexibleWing.whole` was run on Goland's wing: from 2, 4, 8 and 16 modes the same speed to ten digits (strips 137.12738 m/s, lattice 153.93498), and the modes alone come to 6e-6 of it with 16. The example was run with fewer starts and other numbers to find ones that make sense: at 15 degrees with ±45 layers of different thickness as the second design 28.7, 23.1 and 21.8 g, at 30 degrees 37.5, 25.9 and 24.4 g. A lay-up of 0 and ±45 whose two thicknesses are free is a tailored one itself; so the balanced one is the baseline now, which was not run. Reduced frequencies up to 3 instead of 1 made the sum of decays ten times worse and showed a slow motion below the speed of divergence that does not exist; the count had been marked as not sure. The default (up to 1) with 4 modes is used. No derivative was compared with differences.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| WD1 | airfoil on two springs with Theodorsen's forces: derivatives of the flutter speed and frequency by both stiffnesses, mass, static moment and inertia against the determinant written out again and solved with 30 digits; divergence speed against its closed form | 1e-7 | implicit function theorem on both sides; differences inside with 1e-5 |
| WD2 | Goland's wing: the edge of the whole structure from 2, 4 and 8 modes; against the equations of bending and torsion integrated along the span | the same to 1e-8; 0.5 % | one structure; 20 elements and 40 strips as in FD_E03 |
| WD3 | derivatives of `SpeedRatio` by the sizes of a box spar with masses beside it, in strips and in the lattice, and by angles and thicknesses of the plate wing at three designs | 1e-5 | as everywhere in the plan |
| WD4 | the plate wing with one angle from 0 to 40 degrees: divergence comes first, then flutter. At the angle where the two are equal the value has one derivative, the lowest speed has two, and `switches` names the change | 1e-5; slopes of opposite sign | the crossing of two motions |
| WD5 | pilot: the three wings, every requirement on finer meshes (20 × 6 shell elements, 6 × 16 panels, 8 modes) | critical speeds at least 0.97 of the required one, tip within 3 %; tailored lighter than both others | two resolutions of a lattice differ by 2 % in FD_E03 |
| WD6 | least mass for 24, 27, 33 and 36 m/s, tailored and balanced | mass grows with the speed; tailored lighter at each; finer meshes as in WD5 | front of mass and speed |
| WD7 | the tailored wing with the doublets of PanelAero on the same panels: lowest flutter speed | 2 % | another program; 1 % for a plain wing in FD_E03 |
| WD8 | the tailored wing below 30 m/s at four densities from the sea to 10 km: no motion grows, the count is sure, every motion followed from the lowest speed falls | none grows | off-design |
| WD9 | the tailored wing after a push at 0.95 and 1.05 of its lowest flutter speed, in time | falls; grows | another way to the same edge |
| WD10 | wrong use | named errors | says what is wrong |

## Falsifiers

A design that holds its speed with its own modes and loses it with more of them. A derivative that is right for one of two motions only.

## Not here

Outlines as a design. Nonlinear air, limit cycles, transonic speeds. Lay-ups of whole plies. Any clearance for flight; any claim that a design is the best one of all.

## Corrections after the first run

WD3 in the lattice missed its limit (2.4e-5). The map from the members of the frame to the panels follows the shear that the members give way to, and one of its three parts was made anew for every design while the others were kept. All three are those of the middle of the ranges now, and the derivative agrees. What that leaves out was measured on the spar at three designs: 5e-6 of the speed at most.
