# D3. An angle on a base with two bolts: assembly from FreeCAD, contacts and bolts found, tightened, pulled, fatigue, CalculiX

Verdict: **FAIL** · the full size · frozen numbers `f5862ab7a6c3e65d` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| C1 | mass of the assembly against the sum of its pieces by hand | 1274.5 g | 1274.5 | closed form | +0.0e+00 | PASS |
| C2 | pairs of planes that touch | 5  | 5 | closed form | +0.0e+00 | PASS |
| C3 | bolts that were recognized, each through two holes with a seat at both ends | 2  | 2 | closed form | +0.0e+00 | PASS |
| C4 | area over which angle and base touch | 4009.9 mm2 | 4009.9 | closed form | +2.2e-16 | PASS |
| C5 | tension of the tightened bolts | 28000 N | 28000 | given | -6.7e-16 | PASS |
| C6 | forces and moments that are left over, worst state | 7.7801e-14  | at most 1e-07 |  |  | PASS |
| C7 | how deep a face lies in another, over the largest displacement | 3.3175e-16  | at most 1e-07 |  |  | PASS |
| C8 | force between the plates against preload of both bolts, tightened | 56000 N | 56000 | closed form | -1.2e-14 | PASS |
| C9 | moments on the angle alone in every state: load, heads and seam, what is left over the largest of them | 2.6144e-05  | at most 0.001 |  |  | PASS |
| C10 | rise of the bolt tension at full pull against cells of 1.4 times the size | 454.76 N | 462.83 | this library | -1.74% | PASS |
| C11 | displacements in CalculiX with its own contact, tightened and pulled: largest difference over the largest | 0.065494  | at most 0.03 |  |  | FAIL |
| C12 | tension of the pulled bolt in CalculiX | 28455 N | 28656 | another program | -0.70% | PASS |
| C13 | fully reversed amplitude that does the same at the worst place of the angle: search over planes against the direction in which the stress changes most, by hand | 178.42 MPa | 178.42 | closed form | -1.1e-16 | PASS |
| C14 | life of the angle, pulled and let go | 9.2445e+06 cycles | at least 1e+06 |  |  | PASS |
| C15 | life of the bolt from range of tension and bending on the area of the thread | 1.0151e+07 cycles | at least 1e+06 |  |  | PASS |
| C16 | stress range in the thread of the loose joint over that of the tight one | 4.1734  | at least 2 |  |  | PASS |
| C17 | amplitude that counts in the angle against cells of 1.4 times the size | 178.42 MPa | 176.73 | this library | +0.95% | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
|  | preload | 28000 N |  | given |
| assembly, drawn by FreeCAD | mass | 1274.5 g |  | this library |
| assembly, drawn by FreeCAD | mass by hand | 1274.5 g |  | closed form |
| assembly, drawn by FreeCAD | instances | 4  |  | this library |
| faces that touch, and bolts | planes that touch | 5  |  | this library |
| faces that touch, and bolts | bolts | 2  |  | this library |
| faces that touch, and bolts | seam | 4009.9 mm2 |  | this library |
| faces that touch, and bolts | seam by hand | 4009.9 mm2 |  | closed form |
| tightened and pulled | cells | 10432  |  | this library |
| tightened and pulled | conditions of contact | 3809  |  | this library |
| tightened and pulled | tension tightened | 28000 N |  | this library |
| tightened and pulled | balance error | 7.7801e-14  |  | this library |
| tightened and pulled | deepest | 3.3175e-16  |  | this library |
| tightened and pulled | force between the plates | 56000 N |  | this library |
| tightened and pulled | both preloads | 56000 N |  | closed form |
| tightened and pulled | moment left over | 2.6144e-05  |  | this library |
| tightened and pulled | tension at pull 0.25 | 27787 N |  | this library |
| tightened and pulled | bending of the shank at pull 0.25 | 847.87 N mm |  | this library |
| tightened and pulled | plates touch at pull 0.25 | 0.47381  |  | this library |
| tightened and pulled | tension at pull 0.5 | 27724 N |  | this library |
| tightened and pulled | bending of the shank at pull 0.5 | 831.65 N mm |  | this library |
| tightened and pulled | plates touch at pull 0.5 | 0.44059  |  | this library |
| tightened and pulled | tension at pull 0.75 | 27933 N |  | this library |
| tightened and pulled | bending of the shank at pull 0.75 | 1020.4 N mm |  | this library |
| tightened and pulled | plates touch at pull 0.75 | 0.40922  |  | this library |
| tightened and pulled | tension at pull 1 | 28455 N |  | this library |
| tightened and pulled | bending of the shank at pull 1 | 1919.5 N mm |  | this library |
| tightened and pulled | plates touch at pull 1 | 0.39862  |  | this library |
| tightened and pulled | tension pulled | 28455 N |  | this library |
| tightened and pulled | rise of the tension | 454.76 N |  | this library |
| tightened and pulled | largest pressure of the seam, tightened | 65.264 MPa |  | this library |
| tightened and pulled | displacement of the upper end | 0.91686 mm |  | this library |
| coarser | cells, coarser | 8710  |  | this library |
| coarser | rise coarser | 462.83 N |  | this library |
| coarser | amplitude that counts, coarser | 176.73 MPa |  | this library |
| tightened by feel | rise of the tension, loose | 2359.8 N |  | this library |
| tightened by feel | plates touch, loose | 0.33535  |  | this library |
| CalculiX | calculix displacement | 0.065494  |  | another program |
| CalculiX | tension tightened in CalculiX | 28139 N |  | another program |
| CalculiX | tension pulled in CalculiX | 28656 N |  | another program |
| fatigue | life of the angle | 9.2445e+06 cycles |  | this library |
| fatigue | damage of the angle | 1.0817e-07  |  | this library |
| fatigue | amplitude in the angle | 178.42 MPa |  | this library |
| fatigue | mean stress in the angle | -179.45 MPa |  | this library |
| fatigue | amplitude that counts | 178.42 MPa |  | this library |
| fatigue | amplitude by hand | 178.42 MPa |  | closed form |
| fatigue | stress range in the thread | 29.094 MPa |  | this library |
| fatigue | life of the bolt | 1.0151e+07 cycles |  | this library |
| fatigue | stress range in the thread, loose | 121.42 MPa |  | this library |
| fatigue | life of the bolt, loose | 1.3965e+05 cycles |  | this library |
| fatigue | range loose over tight | 4.1734  |  | this library |

## Why these targets

- C1: within 1e-09. the drawing arrives, with one bolt in two places
- C2: within 0. angle on base, two heads, two nuts
- C3: within 0. as drawn
- C4: within 1e-09. foot less two holes
- C5: within 1e-06. the force that is given
- C6: at most 1e-07. equilibrium
- C7: at most 1e-07. faces do not go through each other
- C8: within 1e-06. nothing else presses them
- C9: at most 0.001. equilibrium from the forces of the contacts, each taken at the place of its node
- C10: within 0.1. convergence of a small difference
- C11: at most 0.03. its contact is a stiff spring, ours is not
- C12: within 0.01. as C11
- C13: within 0.02. the stress at a free surface is nearly in one direction
- C14: at least 1e+06. what the joint has to have
- C15: at least 1e+06. what the joint has to have
- C16: at least 2. a joint that opens hands the load to its bolts
- C17: within 0.1. the life goes with a high power of it; added after the first run

## Assumed

- Head, shank and nut are one piece; threads and washers are left out.
- Friction is Coulomb's with one number on all faces.
- The curve of the angle is estimated from its tensile strength, the class of the thread is that of a standard; both are from memory and stand for no measured part.
- Small rotations; the faces keep the partners that they have on the drawing.

## Open

- Loosening, embedding, scatter of the preload by a torque, corrosion.
- The shank does not reach the hole at this load; if it did, that contact would have to be named, too (the model says so).
- Nothing here was measured on a joint.
