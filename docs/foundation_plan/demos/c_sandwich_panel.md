# C. Sandwich panel: bent, warmed, pressed, shaken, heard

Verdict: **PASS** · the full size · frozen numbers `0c943f123cb2a930` · python 3.11.18, numpy 1.26.4, scipy 1.12.0

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| C1 | deflection under an even pressure, layers drawn one by one, against bending and shear by hand | 8.345e-05 m | 8.3598e-05 | closed form | -0.18% | PASS |
| C2 | the same mesh in CalculiX: largest difference of the displacements | 6.1234e-08  | at most 1e-05 |  |  | PASS |
| C3 | deflection with one warm face | 0.0018129 m | 0.0018208 | closed form | -0.43% | PASS |
| C4 | first natural frequency | 234.56 Hz | 234.56 | closed form | +1.7e-05 | PASS |
| C5 | third natural frequency | 988.4 Hz | 986.31 | closed form | +0.21% | PASS |
| C6 | buckling load of the panel pressed on its faces | 3.787e+05 N/m | 3.7961e+05 | closed form | -0.24% | PASS |
| C7 | square of the first frequency at half of that load over the one without load | 0.50003  | 0.5 | closed form | +6.3e-05 | PASS |
| C8 | load at which the faces of a short piece wrinkle, drawn layers against the formula of the library | 8.4228e+05 N/m | 8.4898e+05 | this library | -0.79% | PASS |
| C9 | sound through the panel, drawn layers against one beam with the same stiffness: largest difference | 0.33473 dB | at most 1 |  |  | PASS |
| C10 | power that arrives less what is thrown back, let through and lost in the panel, over the first | 4.7165e-11  | at most 1e-06 |  |  | PASS |
| C11 | deflection with half as many cells | 8.345e-05 m | 8.345e-05 | this library | +1.8e-07 | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| bent | deflection | 8.345e-05 m |  | this library |
| bent | deflection coarser | 8.345e-05 m |  | this library |
| bent | deflection by hand | 8.3598e-05 m |  | closed form |
| bent | share of it by the shear of the core | 0.44078  |  | closed form |
| another program | calculix difference | 6.1234e-08  |  | another program |
| one warm face | warm deflection | 0.0018129 m |  | this library |
| one warm face | warm deflection by hand | 0.0018208 m |  | closed form |
| modes | frequency 1 | 234.56 Hz |  | this library |
| modes | frequency 1 by hand | 234.56 Hz |  | closed form |
| modes | frequency 2 | 612.67 Hz |  | this library |
| modes | frequency 2 by hand | 612.96 Hz |  | closed form |
| modes | frequency 3 | 988.4 Hz |  | this library |
| modes | frequency 3 by hand | 986.31 Hz |  | closed form |
| pressed | buckling | 3.787e+05 N/m |  | this library |
| pressed | buckling by hand | 3.7961e+05 N/m |  | closed form |
| pressed | softening | 0.50003  |  | this library |
| wrinkled | wrinkling | 8.4228e+05 N/m |  | this library |
| wrinkled | wrinkling by formula | 8.4898e+05 N/m |  | this library |
| wrinkled | wavelength by formula | 0.41888 m |  | this library |
| heard | sound that the panel keeps back, least | 3.8077 dB |  | this library |
| heard | sound that the panel keeps back, most | 32.717 dB |  | this library |
| heard | loss difference | 0.33473 dB |  | this library |
| heard | power balance | 4.7165e-11  |  | this library |

## Why these targets

- C1: within 0.02. the faces also bend for themselves at the ends
- C2: at most 1e-05. seven digits are printed
- C3: within 0.02. the core hardly stretches
- C4: within 0.02. rotary inertia is left out by hand
- C5: within 0.03. rotary inertia is left out by hand
- C6: within 0.02. Engesser's formula with the shear of the core
- C7: within 0.03. a straight line for equal shapes
- C8: within 0.05. 0.1 to 2.5 percent in three dimensions (SD5)
- C9: at most 1. the plan asks for 1 dB
- C10: at most 1e-06. one linear system
- C11: within 0.01. convergence

## Assumed

- All numbers of the materials are round and belong to no product: aluminium faces, a foam that is the same in all directions.
- Plane strain: a panel that is long in the third direction. The faces are glued without a layer of glue.
- A loss factor of 2 percent for the whole panel is a guess. The sound arrives at a right angle.

## Open

- An oriented honeycomb and its dimples: examples/foundations/composite_panel.py has one; the core here is a foam.
- Debonded faces and their growth: FD_L03 has a delamination model for layers, not for a soft core.
- Strength of this panel: no strength follows from a stiffness, and no allowable is given here.
- Measured bending stiffness, damping and loss of a panel like this: nothing here is validated.
