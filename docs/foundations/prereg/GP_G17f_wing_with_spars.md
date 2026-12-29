# GP_G17f — Wings whose skin stands on spars, and a loss factor of the structure

## Need

`optimization.flutter.DesignedWing` took a flat plate or a frame. The wing of demonstrator D2 is a skin over a closed box: its lower skin and its spars do not touch the air of the lattice. With such a wing a second gap opened: its bending in its own plane, which the air of a lattice hardly feels, begins to grow at a low speed or at every speed when the structure has no damping at all, and a design would be made for a motion that no real wing has.

## Method

`skin`: the elements of the shell that carry the air; they lie in a plane, the others anywhere. `loss`: the stiffness is K (1 + ig) in the equation of the whole wing (`FlexibleWing.whole`), with the damping ratio g/2 for the modes that search for the edges; the left vector and the derivative with respect to a change of K follow.

## Sources

None beyond those of FD_E03 and FD_E07. A structure with K (1 + ig) is a common assumption for motions that neither grow nor fall.

## Known before this commit

All checks passed in a trial, after two changes: the first box was so stiff that its flutter lay beyond the reduced frequency 1, and a composite box without a loss factor grew at every speed from 0.5 m/s on, which is why `loss` was written. The box of metal of BW3 without damping: 104.4 m/s in its own plane (99.5 % of the kinetic energy) and 139.8 m/s in bending and torsion; the beam 142.8 m/s.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| BW1 | the flat wing of FD_E07 with all its elements given by number, in another order: all critical speeds as without; both kinds occur | 1e-9 | the same equations |
| BW2 | the air sees only nodes of the skin; a turn of the whole box about an axis along the span arrives as −(x − x₀)θ on every panel | equal; 1e-12 | motions go over exactly |
| BW3 | box of metal (span 1200, chord 120, box 60 × 8, walls 1 mm) as shells against a beam with the section by hand (Bernoulli, Bredt) in the same air: four frequencies; first flutter with less than a tenth of its energy in the plane; divergence | 3 %; 3 %; 4 % | slender, but its section can give way and the beam's cannot |
| BW4 | derivatives of `SpeedRatio` by the plies of skin, lower skin and spars at two random designs against differences; none is zero | 1e-5 | as in FD_E07 |
| BW5 | elements that do not lie in one plane, or none: refused | refused | |
| BW6 | Goland's wing with EI (1 + ig) and GJ (1 + ig), g = 0.02 and 0.1: speed and frequency against the exact equations integrated along the span; residual; dU/dg by the vectors against differences | 5e-3; 1e-10; 1e-5 | as WF1 of FD_E03 without a loss factor |
| BW7 | the box of BW3 with g = 0.01: the motion in its plane is gone, the first flutter is that of the beam | 5 % | the reason for `loss` |

## Falsifiers

A lift that a spar feels. A speed that the loss factor lowers for a motion of bending and torsion in BW6.

## What the tests can show

The structure of such a wing and its coupling to a flat lattice. The air knows nothing of the thickness of the wing or of the box under it, and nothing here was measured.
