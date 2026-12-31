# D8. A spring clip that has to hold but not too hard: tolerances, large deflections, reliability, robust sizes, FreeCAD, NGSolve

Verdict: **PASS** · the full size · frozen numbers `63e8f20cf18c5a1f` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| R1 | volume of the document as drawn against the sum of its pieces by hand | 3038.1 mm3 | 3038.1 | closed form | -1.1e-16 | PASS |
| R2 | force of the drawn clip on a finer mesh | 41.279 N | 41.156 | this library | +0.30% | PASS |
| R3 | force and stress of parts that the fitted surface has not seen, largest error | 0.019359  | at most 0.03 |  |  | PASS |
| R4 | share of parts at the optimum without tolerances that miss a limit, among parts drawn and calculated one by one | 0.46875  | at least 0.3 |  |  | PASS |
| R5 | probability that a part of the robust design misses a limit, upper end of the interval, by the fitted surface | 0.0021165  | at most 0.0045 |  |  | PASS |
| R6 | parts of the robust design that miss a limit, among those drawn and calculated one by one | 0  | at most 0 |  |  | PASS |
| R7 | spread of the force among these parts against the fitted surface | 1.2394 N | 1.4919 | this library | -16.92% | PASS |
| R8 | mass of the robust clip over that of the optimum without tolerances | 1.0171  | at most 1.5 |  |  | PASS |
| R9 | force of the robust clip in Netgen and NGSolve, large deflections written out there again, against ours | 36.057 N | 35.995 | this library | +0.17% | PASS |
| R10 | volume of the document that FreeCAD saved with the final sizes over that of the part that was judged | 2824 mm3 | 2824 | this library | +0.0e+00 | PASS |
| R11 | spread of the force from the form of the faces over that from the sizes | 0.59713  | at most 1 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| the document, drawn by FreeCAD | volume | 3038.1 mm3 |  | this library |
| the document, drawn by FreeCAD | volume by hand | 3038.1 mm3 |  | closed form |
| the drawn clip is mounted | force | 41.279 N |  | this library |
| the drawn clip is mounted | stress | 517.64 MPa |  | this library |
| the drawn clip is mounted | force of the linear theory | 40.274 N |  | this library |
| the drawn clip is mounted | force finer | 41.156 N |  | this library |
| clips all over the range | surface error | 0.019359  |  | this library |
| the lightest clip, without and with tolerances | thick, nominal | 1.2836 mm |  | this library |
| the lightest clip, without and with tolerances | width, nominal | 9 mm |  | this library |
| the lightest clip, without and with tolerances | thick, robust | 1.3364 mm |  | this library |
| the lightest clip, without and with tolerances | width, robust | 9 mm |  | this library |
| the lightest clip, without and with tolerances | price | 1.0171  |  | this library |
| the lightest clip, without and with tolerances | nominal probability | 0.50306  |  | this library |
| the lightest clip, without and with tolerances | robust probability | 0.0021165  |  | this library |
| parts drawn from the tolerances, one by one | nominal missed | 0.46875  |  | this library |
| parts drawn from the tolerances, one by one | robust missed | 0  |  | this library |
| parts drawn from the tolerances, one by one | spread drawn | 1.2394 N |  | this library |
| parts drawn from the tolerances, one by one | spread fitted | 1.4919 N |  | this library |
| the robust clip, back in FreeCAD | final volume | 2824 mm3 |  | this library |
| the robust clip, back in FreeCAD | saved volume | 2824 mm3 |  | another program |
| the robust clip, back in FreeCAD | mass | 23.439 g |  | this library |
| the robust clip, back in FreeCAD | force of the robust clip | 35.995 N |  | this library |
| the robust clip, back in FreeCAD | stress of the robust clip | 562.95 MPa |  | this library |
| faces that are not flat | spread from the form | 0.89085 N |  | this library |
| faces that are not flat | form over sizes | 0.59713  |  | this library |
| Netgen and NGSolve on the robust STEP file | force by others | 36.057 N |  | another program |

## Why these targets

- R1: within 1e-09. the drawing arrives
- R2: within 0.01. convergence
- R3: at most 0.03. leave one part out; a third of the smallest distance to a limit
- R4: at least 0.3. an optimum lies on its limits
- R5: at most 0.0045. three limits with 3 standard deviations each: 3 x 1.35e-3, and a tenth for the curvature
- R6: at most 0. none is expected in so few
- R7: within 0.5. the scatter of a standard deviation from few draws
- R8: at most 1.5. what safety may cost
- R9: within 0.015. another mesh and another program
- R10: within 1e-09. the design returns to where it came from
- R11: at most 1. the drawing's tolerances have to be the ones that count, or the wrong things are controlled

## Assumed

- Sizes are normal, centred on the drawing, with the tolerance at three standard deviations, and independent of each other.
- The alloy is elastic with a Saint Venant-Kirchhoff law; the force at the tip keeps its direction.
- The pad does not move at all. The hook is a force on the end face.

## Open

- Scatter of the modulus, relaxation, fatigue, contact at the hook, friction.
- A shop's real distribution: the probability is one of this model. No clip was measured.
