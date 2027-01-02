# D4. Stiffened panel between solid ends: middle surfaces, solid and shell in one model, buckling, imperfections, thicknesses

Verdict: **PASS** · the full size · frozen numbers `3bb52057dcde77cc` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| P1 | volume of the document as drawn against the sum of its pieces by hand | 4.0166e+05 mm3 | 4.0166e+05 | closed form | +0.0e+00 | PASS |
| P2 | thickness of skin and blades as found between their two sides, largest error | 0 mm | at most 1e-09 |  |  | PASS |
| P3 | mass of the joined model against that of the part | 1124.7 g | 1124.7 | this library | -4.4e-16 | PASS |
| P4 | buckling load of the first panel: joined model against cells of 1.5 times the size | 51596 N | 51952 | this library | -0.69% | PASS |
| P5 | shell alone between plates that stay straight against the joined model | 51550 N | 51596 | this library | -0.09% | PASS |
| P6 | load at which a nearly perfect panel loses its stiffness against the linear buckling load | 50896 N | 51550 | this library | -1.27% | PASS |
| P7 | load of the first yield with the largest deviation over that with the smallest | 1.0881  | at least 0.85 |  |  | PASS |
| P8 | mass between the ends of the final panel over that of the first one with both thicknesses raised by one factor | 0.94858  | at most 0.97 |  |  | PASS |
| P9 | buckling load of the final panel, joined model, over the required one | 0.98792  | at least 0.98 |  |  | PASS |
| P10 | buckling load of the final part in Netgen and NGSolve, solid all through, against the joined model | 62035 N | 61251 | this library | +1.28% | PASS |
| P11 | shortening of the final part under the service load in Netgen and NGSolve against the joined model | 0.39832 mm | 0.39805 | this library | +0.07% | PASS |
| P12 | load of the first yield of the final panel with the tolerated deviation over the service load | 1.8866  | at least 1 |  |  | PASS |
| P13 | volume of the document that FreeCAD saved with the final thicknesses over that of the part that was judged | 4.0291e+05 mm3 | 4.0291e+05 | this library | +0.0e+00 | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| the document, drawn by FreeCAD | volume | 4.0166e+05 mm3 |  | this library |
| the document, drawn by FreeCAD | volume by hand | 4.0166e+05 mm3 |  | closed form |
| walls, middles, one model | walls | 7  |  | this library |
| walls, middles, one model | thickness off | 0 mm |  | this library |
| walls, middles, one model | mass of the model | 1124.7 g |  | this library |
| walls, middles, one model | mass of the part | 1124.7 g |  | this library |
| walls, middles, one model | unknowns | 49233  |  | this library |
| the first panel | buckling first | 51596 N |  | this library |
| the first panel | second mode first | 52536 N |  | this library |
| the first panel | buckling coarser | 51952 N |  | this library |
| the first panel | buckling between plates | 51550 N |  | this library |
| small deviations from the drawing | first yield with a deviation of 0.05 mm | 92035 N |  | this library |
| small deviations from the drawing | first yield with a deviation of 0.2 mm | 92759 N |  | this library |
| small deviations from the drawing | first yield with a deviation of 0.5 mm | 97413 N |  | this library |
| small deviations from the drawing | first yield with a deviation of 1 mm | 99614 N |  | this library |
| small deviations from the drawing | first yield with a deviation of 1.6 mm | 1.0014e+05 N |  | this library |
| small deviations from the drawing | knee | 50896 N |  | this library |
| small deviations from the drawing | capacity ratio | 1.0881  |  | this library |
| small deviations from the drawing | largest rotation | 0.12061 rad |  | this library |
| thicker by one factor, as by hand | factor by hand | 1.0625  |  | this library |
| thicker by one factor, as by hand | mass by hand | 554.56 g |  | this library |
| two thicknesses with the least mass | panels that were drawn | 126  |  | this library |
| two thicknesses with the least mass | skin | 1.9378 mm |  | this library |
| two thicknesses with the least mass | blade | 0.85818 mm |  | this library |
| two thicknesses with the least mass | mass ratio | 0.94858  |  | this library |
| the final panel, back in FreeCAD | final volume | 4.0291e+05 mm3 |  | this library |
| the final panel, back in FreeCAD | saved volume | 4.0291e+05 mm3 |  | another program |
| the final panel, back in FreeCAD | buckling final | 61251 N |  | this library |
| the final panel, back in FreeCAD | buckling used | 0.98792  |  | this library |
| the final panel, back in FreeCAD | shortening | 0.39805 mm |  | this library |
| the final panel, back in FreeCAD | service used | 1.8866  |  | this library |
| Netgen and NGSolve on the final STEP file | unknowns of the others | 1.6723e+05  |  | another program |
| Netgen and NGSolve on the final STEP file | shortening by others | 0.39832 mm |  | another program |
| Netgen and NGSolve on the final STEP file | buckling by others | 62035 N |  | another program |

## Why these targets

- P1: within 1e-09. the drawing arrives
- P2: at most 1e-09. planes
- P3: within 0.01. blades of a shell reach to the middle of the skin
- P4: within 0.03. convergence
- P5: within 0.02. the ends are nearly rigid; the study and the imperfect panels use this model
- P6: within 0.04. two theories of one instant
- P7: at least 0.85. a flat panel is stable after its skin has buckled, unlike a cylinder
- P8: at most 0.97. what somebody would do by hand
- P9: at least 0.98. the study used another model and a coarser mesh
- P10: within 0.04. another mesh, another program, another theory of the thin walls
- P11: within 0.02. as P10
- P12: at least 1. what the panel has to carry
- P13: within 1e-09. the design returns to where it came from

## Assumed

- The ends sit on stiff plates that neither turn nor move sideways.
- The deviation has the shape of the first buckling mode. That is a bad shape, not the worst one.
- No residual stress; yielding ends the calculation, the reserve after it is not counted.
- Moderate rotations (von Karman) in the calculation of the panels with a deviation.

## Open

- Failure after yielding, crippling of the blades with plastic strain, damage, fatigue, joints.
- Measured deviations of real panels; nothing here was tested.
