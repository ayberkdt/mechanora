# D2. A composite half wing: skin and box from CAD, shells and a beam, plies, vibration, flutter, thinner plies, back to CAD

Verdict: **PASS** · the full size · frozen numbers `0ce761bb0082d2c5` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| W1 | volume of the document as drawn against the section by hand times the span | 4.1888e+05 mm3 | 4.1888e+05 | closed form | -1.1e-16 | PASS |
| W2 | walls that were found: skin before, over and behind the box, lower skin, two spars | 6  | 6 | closed form | +0.0e+00 | PASS |
| W3 | area of the middle surfaces against that by hand | 5.998e+05 mm2 | 5.998e+05 | closed form | -2.2e-16 | PASS |
| W4 | in metal: first three frequencies of the shells against solids in NGSolve, hexahedra on the corners of the STEP file, largest difference | 0.010682  | at most 0.03 |  |  | PASS |
| W5 | in metal: first bending frequency of the beam against the shells | 2.1374 Hz | 2.1669 | this library | -1.36% | PASS |
| W6 | first bending frequency with plies against a beam with the moduli of the laminates by hand | 2.8763 Hz | 2.821 | closed form | +1.96% | PASS |
| W7 | lowest critical speed of the final wing on a finer mesh, with finer air and its own middle surfaces, over the required one | 1.0047  | at least 0.97 |  |  | PASS |
| W8 | deflection of the tip of the final wing over the one allowed | 0.97039  | at most 1.03 |  |  | PASS |
| W9 | mass of the final wing over that of even plies thickened by one factor until they keep all limits, the scan of many motions included | 0.8788  | at most 0.9 |  |  | PASS |
| W10 | flutter speed of the wing thickened by hand, by a V-g scan: our doublets against those of PanelAero on the same panels | 56.115 m/s | 56.221 | another program | -0.19% | PASS |
| W11 | walls of the final document against the plies, largest error of a thickness | 2.4869e-14 mm | at most 1e-06 |  |  | PASS |
| W12 | volume of the document that FreeCAD saved with the final walls over that by hand | 3.1718e+05 mm3 | 3.1718e+05 | closed form | -5.6e-16 | PASS |
| W13 | lowest speed at which any of many motions of the final wing flutters, by a V-g scan with finer air, over the required one | 1.0445  | at least 0.97 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| the document, drawn by FreeCAD | volume | 4.1888e+05 mm3 |  | this library |
| the document, drawn by FreeCAD | volume by hand | 4.1888e+05 mm3 |  | closed form |
| skin and spars | walls | 6  |  | this library |
| skin and spars | middle area | 5.998e+05 mm2 |  | this library |
| skin and spars | middle area by hand | 5.998e+05 mm2 |  | closed form |
| shells and a beam in metal | shell bending | 2.1669 Hz |  | this library |
| shells and a beam in metal | beam bending | 2.1374 Hz |  | this library |
| shells and a beam in metal | unknowns of the others | 44496  |  | another program |
| shells and a beam in metal | metal apart | 0.010682  |  | another program |
| plies, vibration, air | ply bending | 2.8763 Hz |  | this library |
| plies, vibration, air | ply bending by hand | 2.821 Hz |  | closed form |
| plies, vibration, air | first speed | 60.296 m/s |  | this library |
| plies, vibration, air | first mass | 659.18 g |  | this library |
| plies, vibration, air | first tip | 0.18338 m |  | this library |
| thicker by one factor, as by hand | factor by hand | 0.86406  |  | this library |
| thicker by one factor, as by hand | mass by hand | 569.57 g |  | this library |
| thicker by one factor, as by hand | speed by hand | 55.749 m/s |  | this library |
| thicker by one factor, as by hand | lowest flutter of many motions by hand | 56.73 m/s |  | this library |
| the thinnest plies that keep the speed | designs that were looked at | 53  |  | this library |
| the thinnest plies that keep the speed | turns | 2  |  | this library |
| the thinnest plies that keep the speed | feasible | 1  |  | this library |
| the thinnest plies that keep the speed | mass | 500.54 g |  | this library |
| the thinnest plies that keep the speed | mass ratio | 0.8788  |  | this library |
| back in FreeCAD, and analysed again from there | saved volume | 3.1718e+05 mm3 |  | another program |
| back in FreeCAD, and analysed again from there | final volume by hand | 3.1718e+05 mm3 |  | closed form |
| back in FreeCAD, and analysed again from there | thickness off | 2.4869e-14 mm |  | this library |
| back in FreeCAD, and analysed again from there | final speed | 55.26 m/s |  | this library |
| back in FreeCAD, and analysed again from there | final speed is flutter | 1  |  | this library |
| back in FreeCAD, and analysed again from there | speed used | 1.0047  |  | this library |
| back in FreeCAD, and analysed again from there | tip used | 0.97039  |  | this library |
| every motion of the final wing | lowest flutter of many motions | 57.447 m/s |  | this library |
| every motion of the final wing | many motions used | 1.0445  |  | this library |
| another program for the air | flutter | 56.115 m/s |  | this library |
| another program for the air | flutter by PanelAero | 56.221 m/s |  | another program |

## Why these targets

- W1: within 1e-09. the drawing arrives
- W2: within 0. as drawn
- W3: within 1e-09. walls end in the middle of the others
- W4: at most 0.03. the walls are 2000 times as long as thick
- W5: within 0.05. a beam does not know that the skin behind the box lags
- W6: within 0.06. as W5
- W7: at least 0.97. two lattices differ by 2 percent (FD_E03)
- W8: at most 1.03. as W7
- W9: at most 0.9. what somebody would do by hand
- W10: within 0.02. another program for the air
- W11: at most 1e-06. mm; the CAD model is what is built
- W12: within 1e-09. the design returns to where it came from
- W13: at least 0.97. the design looks at the lowest motions only, and the skin between and behind the spars has motions of its own

## Assumed

- Stiffnesses of IM7/8552 as measured in the source of the data file; density and two constants through the thickness are round numbers.
- Plies of any thickness; 0, 45 and -45 degrees, symmetric; the angle counts from the span.
- Air without viscosity on a flat plate: the box under the skin does not disturb it. A loss factor of 1 percent, a round number: without any the wing can seem to flutter in its own plane (GP_G17f).
- The root is held completely.

## Open

- Ribs, joints between skin and spars, buckling of the walls under the lift, strength, holes, a tip mass.
- Whole plies: a lay-up that can be made.
- No measured flutter speed of a wing like this one: nothing here is validated, and it is no clearance for flight.
