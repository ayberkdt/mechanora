# D7. Camera arm: from a block with three bolts and a bore to a CAD part that others calculate

Verdict: **PASS** · the full size · frozen numbers `2a20c0bfaa40018c` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| T1 | CAD solid: number of closed bodies | 1  | 1 | closed form | +0.0e+00 | PASS |
| T2 | errors that the examination of the CAD part finds | 0  | at most 0 |  |  | PASS |
| T3 | exact faces (bolts, bore, bosses): largest distance or difference of radius from the drawn ones | 0 mm | at most 1e-06 |  |  | PASS |
| T4 | volume of the CAD part over that of the finished density | 0.99936  | 1 | closed form | -0.06% | PASS |
| T5 | volume that FreeCAD measures on the STEP file over ours | 1  | 1 | closed form | +1.0e-10 | PASS |
| T6 | compliance of the CAD part without correction over that of the density: what smoothing costs | 1.0026  | at most 1.05 |  |  | PASS |
| T7 | compliance with the corrected surface over that without | 0.88897  | at most 0.97 |  |  | PASS |
| T8 | compliance of the final part in Netgen and NGSolve over ours, larger difference of the two cases | 0.0030764  | at most 0.01 |  |  | PASS |
| T9 | first natural frequency in Netgen and NGSolve over ours | 4598.1 Hz | 4592.9 | this library | +0.11% | PASS |
| T10 | compliance in NGSolve on a finer mesh and on this one | 38.508 N mm | 38.478 | another program | +0.08% | PASS |
| T11 | stress of the working loads that a thousandth of the volume exceeds, times the factor, over the yield stress | 0.2862  | at most 1 |  |  | PASS |
| T12 | lowest frequency over the required one | 5.1033  | at least 1 |  |  | PASS |
| T13 | compliance of a plain ribbed arm of the same mass over that of the final part | 2.5709  | at least 1.3 |  |  | PASS |
| T14 | compliance of the final part over the least that any body of its volume can have which is held no further out than the bosses reach | 8.2493  | at least 1 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| densities | share of the block | 0.25695  |  | this library |
| smooth field | compliance of the density | 43.292 N mm |  | this library |
| CAD solid, corrected by its mechanics | cost of the CAD part | 1.0026  |  | this library |
| CAD solid, corrected by its mechanics | gain | 0.88897  |  | this library |
| CAD solid, corrected by its mechanics | volume kept | 0.99936  |  | this library |
| CAD solid, corrected by its mechanics | bodies | 1  |  | this library |
| CAD solid, corrected by its mechanics | errors | 0  |  | this library |
| CAD solid, corrected by its mechanics | faces | 1712  |  | this library |
| CAD solid, corrected by its mechanics | exact faces | 27  |  | this library |
| CAD solid, corrected by its mechanics | exact faces off | 0 mm |  | this library |
| mechanics of the final part | mass | 53.171 g |  | this library |
| mechanics of the final part | compliance | 38.587 N mm |  | this library |
| mechanics of the final part | over the least possible | 8.2493  |  | this library |
| mechanics of the final part | frequency | 4592.9 Hz |  | this library |
| mechanics of the final part | strength used | 0.2862  |  | this library |
| mechanics of the final part | frequency margin | 5.1033  |  | this library |
| mechanics of the final part | surface that hangs over by more than 45 degrees | 0.14689  |  | this library |
| in FreeCAD | volume in FreeCAD | 1  |  | another program |
| in Netgen and NGSolve | unknowns of NGSolve | 3.5835e+05  |  | another program |
| in Netgen and NGSolve | other compliance | 38.478 N mm |  | another program |
| in Netgen and NGSolve | other compliance off | 0.0030764  |  | another program |
| in Netgen and NGSolve | other frequency | 4598.1 Hz |  | another program |
| in Netgen and NGSolve | other compliance fine | 38.508 N mm |  | another program |
| a plain arm of the same mass | mass of the plain arm | 53.171 g |  | this library |
| a plain arm of the same mass | plain over final | 2.5709  |  | another program |

## Why these targets

- T1: within 0. one valid part
- T2: at most 0. a drawing that others can use
- T3: at most 1e-06. these are machined
- T4: within 0.02. mass is what was optimized
- T5: within 1e-05. another program reads the file
- T6: at most 1.05. five per cent is what a designer would take
- T7: at most 0.97. GP_G10d found more
- T8: at most 0.01. another mesh from the STEP file and another solver
- T9: within 0.01. as T8
- T10: within 0.01. convergence of the judge
- T11: at most 1. what the part has to have; single points at sharp corners of the bolts are not judged
- T12: at least 1. what the part has to have
- T13: at least 1.3. otherwise optimization is not worth it
- T14: at least 1. a part that is stiffer than possible has a wrong support; the reduced runs with the first drawing had one

## Assumed

- Linear material, small motions; bolts hold the walls of their holes in the bosses completely; the camera is a load, not a mass.
- The part is printed: overhang and supports are measured, not limited.

## Open

- Fatigue of printed aluminium, surface finish, bolts as bodies with preload.
- The camera's mass on the arm, which lowers the frequency.
- Nothing was built or measured.
