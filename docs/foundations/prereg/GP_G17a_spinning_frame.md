# GP_G17a — A shaft of beams that turns

## Need

`fem.rotating` turns solids. A shaft that was found in a CAD part becomes a row of beams (`workflow.slender`), and nobody could ask it for its critical speeds. Demonstrator D6 needs that.

## Method

`fem.spinning_frame`: the gyroscopic matrix of the members from their polar moments with the shape functions of the mass matrix, seen from outside, discs at points, bearings as springs of the frame. Critical speeds from one Hermitian eigenproblem.

## Sources

Rotor dynamics as in every textbook (Jeffcott, Stodola and Green on the overhung disc), from memory; every number that is compared is derived in the test.

## Known before this commit

One trial on a round shaft on two pins: the first three pairs of whirl frequencies within 1e-3 to 1e-7 of the closed form, first critical speed within 2e-7.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SF1 | round shaft on two pins without shear, 24 members, three rates: forward and backward whirl of the first three orders, (ρA + ρIβ²)ω² ∓ 2ρIβ²Ωω = EIβ⁴ | 2e-3 | the third order bends over eight members |
| SF2 | its critical speeds √(EIβ⁴/(ρA − ρIβ²)), three orders | 1e-4 | 24 members with cubic functions carry three waves |
| SF3 | overhung disc on a shaft without mass, thin and thick discs: whirl at five rates against the roots of the 2 × 2 determinant; critical speeds; a thin disc has one forward critical speed, a thick one two | 1e-9 | exact with one member |
| SF4 | disc in the middle on bearings that differ in two directions: two critical speeds, orbit under an unbalance below, between and above them (forward, backward, forward) | 1e-9; sense of the orbit | the classic picture |
| SF5 | a stepped shaft with a disc, CAD part → `beam_of` → beams, against the solid of T10 cells that turns: first critical speed; whirl at 0.8 of it | 3 % | beams do not know the root of the disc |
| SF6 | spin the other way, axis turned in space, members given the other way round | the same frequencies to 1e-9, whirl with the other sign | the same equations in other axes |

## Falsifiers

A backward whirl that rises with the rate.

## What the tests can show

Small motions of beams at a constant rate. What the spin does to the stiffness of a disc is left out, and SF5 shows how much that is for one rotor.

## After the first run

`docs/olcumler/GP_G17a_ilk_kosu.txt`: SF1 and SF2 passed, the other three did not start, `mass_at` takes three moments of inertia and not a matrix. Then SF3 found a fault: turning about the axis has a frequency too, and its whirl was a quotient of rounding errors, so a torsion could stand among the forward critical speeds. Motions that move nothing across the axis have the whirl zero now. SF5 needs more memory than the other measurements left and ran later.

## Result

Second run `docs/olcumler/GP_G17a_ikinci_kosu.txt`: 6 passed, all limits kept. SF1 1.7e-5 (2e-3 allowed), SF2 at most 1.6e-5 for the third order (1e-4), SF3 5e-13, SF4 2e-10 with the orbit forward, backward and forward. SF5: the beams give a first critical speed of 1540 rad/s where the solid that turns gives 1503, 2.4 % more, and both whirls at 0.8 of it 2.4 % more (3 % allowed). That is what the root of the disc costs, which beams do not know.
