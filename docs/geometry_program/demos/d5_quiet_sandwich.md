# D5. A sandwich panel that lets less sound through: layers found in CAD, sound, three thicknesses, back to FreeCAD, NGSolve

Verdict: **PASS** · the full size · frozen numbers `dd7667da1cb445c8` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| Q1 | layers that were found, in their order | 3  | 3 | closed form | +0.0e+00 | PASS |
| Q2 | thickness of the layers against the drawing, largest error | 0 mm | at most 1e-09 |  |  | PASS |
| Q3 | sound that the first panel keeps back over the band: one beam against the drawn layers, difference | 0.002869 dB | at most 1 |  |  | PASS |
| Q4 | gain of the band against the first panel, same mass, by the beam | 10.029 dB | at least 6 |  |  | PASS |
| Q5 | the same gain with the layers drawn one by one, difference | 0.035727 dB | at most 1 |  |  | PASS |
| Q6 | sound that the final panel keeps back over the band, at more frequencies than the study looked at: difference | 0.0012191 dB | at most 0.3 |  |  | PASS |
| Q7 | mass of the final panel over that of the first one | 1  | at most 1.0001 |  |  | PASS |
| Q8 | deflection of the final panel over the one that is allowed | 1  | at most 1.0001 |  |  | PASS |
| Q9 | the final panel in NGSolve, layers read from the final STEP file, against the drawn layers here: largest difference over the band | 0.014277 dB | at most 1 |  |  | PASS |
| Q10 | power that arrives less what is thrown back, let through and lost in the panel, over the first | 6.7006e-10  | at most 1e-06 |  |  | PASS |
| Q11 | volume of the document that FreeCAD saved with the final thicknesses over that by hand | 1.9673e+06 mm3 | 1.9673e+06 | closed form | +2.2e-16 | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| layers of the drawing | layers in order | 3  |  | this library |
| layers of the drawing | thickness off | 0 mm |  | this library |
| the first panel is heard | band loss first | 9.5105 dB |  | this library |
| the first panel is heard | band loss first by layers | 9.5172 dB |  | this library |
| the first panel is heard | first apart | 0.002869 dB |  | this library |
| the first panel is heard | least loss first | 1.708 dB |  | this library |
| the final panel, layer by layer | power balance | 6.7006e-10  |  | this library |
| three thicknesses | designs that were looked at | 721  |  | this library |
| three thicknesses | front | 1.0814 mm |  | this library |
| three thicknesses | core | 7.6738 mm |  | this library |
| three thicknesses | back | 1.0814 mm |  | this library |
| three thicknesses | band loss | 19.54 dB |  | this library |
| three thicknesses | gain | 10.029 dB |  | this library |
| three thicknesses | mass ratio | 1  |  | this library |
| three thicknesses | deflection used | 1  |  | this library |
| three thicknesses | least loss | 13.765 dB |  | this library |
| three thicknesses | band loss finer | 19.541 dB |  | this library |
| three thicknesses | finer apart | 0.0012191 dB |  | this library |
| back in FreeCAD | saved volume | 1.9673e+06 mm3 |  | another program |
| back in FreeCAD | final volume by hand | 1.9673e+06 mm3 |  | closed form |
| the final panel, layer by layer | band loss by layers | 19.511 dB |  | this library |
| the final panel, layer by layer | gain by layers | 9.9935 dB |  | this library |
| the final panel, layer by layer | gains apart | 0.035727 dB |  | this library |
| NGSolve | others apart | 0.014277 dB |  | another program |

## Why these targets

- Q1: within 0. front, core, back
- Q2: at most 1e-09. planes
- Q3: at most 1. decibels; the study uses the beam
- Q4: at least 6. decibels; clearly heard
- Q5: at most 1. decibels; the study must not have found a fault of its model
- Q6: at most 0.3. decibels; no resonance between two frequencies
- Q7: at most 1.0001. a limit of the study
- Q8: at most 1.0001. a limit of the study
- Q9: at most 1. decibels; the same physics in another program
- Q10: at most 1e-06. one linear system
- Q11: within 1e-09. the design returns to where it came from

## Assumed

- Plane strain and a wave that arrives at a right angle: a panel in a room hears sound from all directions and has two widths.
- The ends are held across the panel. The layers stick to each other; nothing in the drawing says so.
- The loss factor stands for all losses and is a guess.

## Open

- Dilatational modes of the core are in the drawn layers, not in the beam of the study.
- Strength, dimples, fire, price. Measured transmission loss: nothing here is validated.
