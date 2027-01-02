# A. Support of an instrument box: static, shaken, tired, lighter

Verdict: **PASS** · the full size · frozen numbers `7eacdfc29e8a097b` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| A1 | 15 g along each axis: largest stress times 1.25 over the yield stress | 0.060074  | at most 1 |  |  | PASS |
| A2 | reactions against mass times acceleration, worst axis | 1.1585e-11  | at most 1e-09 |  |  | PASS |
| A3 | the sheet without the box in CalculiX, static and natural frequencies on the same mesh: 1 where they agree | 1  | at least 1 |  |  | PASS |
| A4 | mass that the modes below 10 kHz carry, least of three axes | 0.94211  | at least 0.9 |  |  | PASS |
| A5 | first frequency on cells of 1.5 times the size | 217.91 Hz | 218.09 | this library | -0.08% | PASS |
| A6 | answer of the box in 20 to 2000 Hz: reduced to 6 + 6 unknowns against all, largest difference over the peak | 2.1104e-06  | at most 0.01 |  |  | PASS |
| A7 | acceleration of the box by its first mode against Miles' formula | 8.0577 g | 8.0664 | closed form | -0.11% | PASS |
| A8 | shock: largest acceleration of the box in time against the sum of the shock spectra | 49.743 g | at most 50.2945 |  |  | PASS |
| A9 | damage of the random load, three axes, over 1 | 3.3875e-10  | at most 0.25 |  |  | PASS |
| A10 | lightest support with a first frequency of 120 Hz and the static index: mass over the first design | 0.44145  | at most 0.95 |  |  | PASS |
| A11 | its first frequency on the finer mesh over 120 Hz | 0.99842  | at least 0.99 |  |  | PASS |
| A12 | its static index and its random damage on the finer mesh, the larger | 0.18468  | at most 1 |  |  | PASS |
| A13 | an even thinner wall of the first width with the same first frequency: its mass over that of the design | 1.463  | at least 1 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| static | largest static stress | 11.597 MPa | 1.7078 | this library |
| static | static index | 0.060074  | 0.0088464 | this library |
| static | mass of the sheet | 302.02 g |  | this library |
| static | reaction error | 1.1585e-11  |  | this library |
| another program | agrees in CalculiX | 1  |  | another program |
| modes | first frequency | 217.91 Hz |  | this library |
| modes | frequency 2 | 861.06 Hz |  | this library |
| modes | frequency 3 | 2034.6 Hz |  | this library |
| modes | frequency 4 | 2780.1 Hz |  | this library |
| modes | carried mass | 0.94211  |  | this library |
| modes | first frequency coarser | 218.09 Hz |  | this library |
| reduced model | unknowns of all | 4218  |  | this library |
| reduced model | unknowns of the reduced one | 12  |  | this library |
| reduced model | reduced difference | 2.1104e-06  |  | this library |
| shaken | acceleration of the box along x, rms | 10.951 g |  | this library |
| shaken | acceleration of the box along y, rms | 12.445 g |  | this library |
| shaken | acceleration of the box along z, rms | 22.029 g |  | this library |
| shaken | first mode rms | 8.0577 g |  | this library |
| shaken | miles rms | 8.0664 g |  | closed form |
| shaken | shock in time | 49.743 g |  | this library |
| shaken | shock by the sum of spectra | 50.294 g |  | this library |
| shaken | random damage | 3.3875e-10  |  | this library |
| lighter | designs looked at | 42  |  | this library |
| lighter | thickness | 6.3568 mm |  | this library |
| lighter | height | 50 mm |  | this library |
| lighter | lighter mass | 0.44145  |  | this library |
| lighter | lighter frequency | 0.99842  |  | this library |
| lighter | lighter index | 0.18468  |  | this library |
| lighter | baseline mass | 1.463  |  | this library |

## Why these targets

- A1: at most 1. A-basis yield stress of the record; the error of the mesh is added
- A2: at most 1e-09. equilibrium
- A3: at least 1. crosscheck: seven digits
- A4: at least 0.9. the usual 90 percent rule
- A5: within 0.02. convergence
- A6: at most 0.01. modes above twice the band are left out
- A7: within 0.1. Miles takes a flat spectrum up to infinity
- A8: at most 50.2945. the absolute sum is an upper bound
- A9: at most 0.25. a factor of 4 on the time; Dirlik's formula
- A10: at most 0.95. the first design was not made for it
- A11: at least 0.99. convergence
- A12: at most 1. all limits again on the design that is returned
- A13: at least 1. otherwise nothing was gained by the second variable

## Assumed

- The foot is glued to something that does not give way; bolts are not in this model (demonstrator E has one).
- The box is a rigid body with a mass and three moments of inertia, its cables have no stiffness.
- 2 % damping in every mode is a guess, and every number of the dynamics goes with it.
- The line of the load cycles is made up. The strengths of the record are A-basis values of a superseded handbook.

## Open

- The box in CalculiX: execution/calculix.py hands over no bodies at points, so the sheet alone is compared. Changed after the first run, which said so.
- Loads and spectra are made up; no test level of a launcher was used.
- Preload and slip of the bolts under vibration: not calculated together with the modes.
- Six axes at once: the three translations are shaken one after the other, rotations of the base are left out.
- No measured modes, damping or lives of this part exist: nothing here is validated.
