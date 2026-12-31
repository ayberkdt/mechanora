# D1. Satellite equipment bracket: a FreeCAD document, its features, stress and stiffness, lighter, back to FreeCAD, CalculiX

Verdict: **PASS** · the full size · frozen numbers `1566f4b13da7a249` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| A1 | volume of the document as drawn against the sum of its pieces by hand | 48977 mm3 | 48977 | closed form | -1.6e-08 | PASS |
| A2 | volume after STEP out of FreeCAD's shape and back | 48977 mm3 | 48977 | this library | +1.6e-08 | PASS |
| A3 | through holes that were recognized | 8  | 8 | closed form | +0.0e+00 | PASS |
| A4 | ribs that were recognized | 1  | at least 1 |  |  | PASS |
| A5 | mass of the final part over that of the first one with all three thicknesses raised by one factor until it keeps the limits | 0.86871  | at most 0.92 |  |  | PASS |
| A6 | largest stress away from holes, times the factor, over the yield stress, on a finer mesh | 0.38633  | at most 1.02 |  |  | PASS |
| A7 | compliance of the three cases over the limit, on a finer mesh | 1.0002  | at most 1.01 |  |  | PASS |
| A8 | first frequency with the equipment over the required one | 1.1879  | at least 1 |  |  | PASS |
| A9 | volume of the document that FreeCAD saved with the final dimensions over that of the part that was judged | 52761 mm3 | 52761 | this library | +2.2e-16 | PASS |
| A10 | displacements in CalculiX on a mesh that Netgen made of the final STEP file: largest one against ours | 0.20746 mm | 0.20892 | this library | -0.70% | PASS |
| A11 | natural frequency of the bare part in CalculiX on that mesh against ours | 1903.8 Hz | 1894.5 | this library | +0.49% | PASS |
| A12 | stresses of the cells that CalculiX prints against ours on the same mesh: largest difference over the largest stress | 1.9234e-07  | at most 0.001 |  |  | PASS |
| A13 | von Mises stress along the round corner between base and wall, mean of 24 places: CalculiX's displacements on Netgen's mesh against ours | 27.437 MPa | 26.555 | this library | +3.32% | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| the document, drawn by FreeCAD | volume | 48977 mm3 |  | this library |
| the document, drawn by FreeCAD | volume by hand | 48977 mm3 |  | closed form |
| STEP and features | volume from STEP | 48977 mm3 |  | this library |
| STEP and features | holes | 8  |  | this library |
| STEP and features | ribs | 1  |  | this library |
| the first part | first mass | 132.24 g |  | this library |
| the first part | first stress used | 0.76324  |  | this library |
| the first part | first compliance used | 1.8076  |  | this library |
| the first part | first frequency with equipment | 101.35 Hz |  | this library |
| thicker by one factor, as by hand | factor of the thicknesses | 1.2656  |  | this library |
| thicker by one factor, as by hand | mass by hand | 163.98 g |  | this library |
| its dimensions as variables | rounds | 8  |  | this library |
| its dimensions as variables | parts that FreeCAD drew | 125  |  | this library |
| its dimensions as variables | share of the mass that the derivatives still promise | 0  |  | this library |
| the final part on a finer mesh | final mass | 142.46 g |  | this library |
| the final part on a finer mesh | mass ratio | 0.86871  |  | this library |
| the final part on a finer mesh | stress used | 0.38633  |  | this library |
| the final part on a finer mesh | compliance used | 1.0002  |  | this library |
| the final part on a finer mesh | final volume | 52761 mm3 |  | this library |
| the final part on a finer mesh | frequency with equipment | 142.54 Hz |  | this library |
| the final part on a finer mesh | frequency margin | 1.1879  |  | this library |
| the final part on a finer mesh | our displacement | 0.20892 mm |  | this library |
| the final part on a finer mesh | bare frequency | 1894.5 Hz |  | this library |
| back to FreeCAD | saved volume | 52761 mm3 |  | another program |
| CalculiX on a mesh of Netgen | cells of Netgen | 21786  |  | another program |
| CalculiX on a mesh of Netgen | calculix displacement | 0.20746 mm |  | another program |
| CalculiX on a mesh of Netgen | calculix frequency | 1903.8 Hz |  | another program |
| CalculiX on a mesh of Netgen | stress of the cells apart | 1.9234e-07  |  | this library |
| CalculiX on a mesh of Netgen | our stress there | 26.555 MPa |  | this library |
| CalculiX on a mesh of Netgen | calculix stress | 27.437 MPa |  | another program |

## Why these targets

- A1: within 1e-06. the drawing arrives
- A2: within 1e-07. exchange
- A3: within 0. four bolts, four screws
- A4: at least 1. one is drawn
- A5: at most 0.92. what somebody would do by hand; the first part itself breaks the limit of stiffness
- A6: at most 1.02. two per cent for the change of mesh
- A7: at most 1.01. as A6
- A8: at least 1. what the part has to have
- A9: within 1e-06. the design returns to where it came from
- A10: within 0.02. another mesher and another solver
- A11: within 0.01. as A10
- A12: at most 0.001. the same cells
- A13: within 0.04. stresses converge more slowly than displacements

## Assumed

- The equipment is a rigid body that pushes on four screws like a plate on springs; the bolts to the panel hold their holes completely.
- Static loads of 25 g one after the other instead of a launch spectrum; no margin policy of an agency is claimed.
- Stress within one and a half cells of the holes is not judged: bolts are not modelled.

## Open

- Random vibration and fatigue, bearing stress in the holes, preload, thermal expansion against the panel.
- The part was not built or shaken.
