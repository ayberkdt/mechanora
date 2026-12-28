# E. Two plates on one bolt: tightened, pulled apart, let go, pushed aside

Verdict: **FAIL** · the full size · frozen numbers `5457521ec9f4a65d` · python 3.11.18, numpy 1.26.4, scipy 1.12.0

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| E1 | tension of the tightened bolt | 18000 N | 18000 | given | -3.1e-11 | PASS |
| E2 | forces and moments that are left over, worst state | 2.3313e-13  | at most 1e-08 |  |  | PASS |
| E3 | how deep a face lies in another, over the largest displacement | 6.7605e-13  | at most 1e-08 |  |  | PASS |
| E4 | force of a contact times its gap, over the largest of both | 1.7808e-12  | at most 1e-08 |  |  | PASS |
| E5 | stiffness that the tightening feels against springs in series with cones of 30 degrees | 3.9443e+05 N/mm | 4.2086e+05 | closed form | -6.28% | PASS |
| E6 | tension of the bolt when the plates have parted against the pull | 27000 N | 27000 | closed form | +3.6e-12 | PASS |
| E7 | tension after the pull is let go against that before it | 17223 N | 18000 | given | -4.32% | FAIL |
| E14 | the same in CalculiX; added after the first run had missed E7, before this was calculated | 17223 N | 17165 | another program | +0.34% | PASS |
| E15 | the joint without friction in CalculiX, contact between surfaces: largest difference of the displacements in four states; added to explain E9, its numbers were known | 0.0075521  | at most 0.01 |  |  | PASS |
| E8 | share of the pull that the bolt feels against cells of 1.5 times the size | -0.035994  | -0.036397 | this library | -1.11% | PASS |
| E9 | displacements in CalculiX, tightened and pulled: largest difference over the largest | 0.05462  | at most 0.03 |  |  | FAIL |
| E10 | tension of the pulled bolt in CalculiX | 18371 N | 18292 | another program | +0.43% | PASS |
| E11 | shortening of the bolt in space against that of the body of revolution | 0.043163 mm | 0.045636 | this library | -5.42% | FAIL |
| E12 | side force when all faces slide: friction under the head and between the plates | 5255 N | 5400 | closed form | -2.68% | PASS |
| E13 | side force less the friction between the plates and the shear of the bolt | 2.1629e-12  | at most 1e-06 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
|  | preload | 18000 N |  | given |
| tightened, pulled, let go | cells | 2390  |  | this library |
| tightened, pulled, let go | tension tightened | 18000 N |  | this library |
| tightened, pulled, let go | shortening | 0.045636 mm |  | this library |
| tightened, pulled, let go | balance error | 2.3313e-13  |  | this library |
| tightened, pulled, let go | deepest | 6.7605e-13  |  | this library |
| tightened, pulled, let go | force across a gap | 1.7808e-12  |  | this library |
| tightened, pulled, let go | stiffness | 3.9443e+05 N/mm |  | this library |
| tightened, pulled, let go | stiffness by hand | 4.2086e+05 N/mm |  | closed form |
| tightened, pulled, let go | tension at 0.25 of the preload | 17838 N |  | this library |
| tightened, pulled, let go | plates touch at 0.25 of the preload | 0.18423  |  | this library |
| tightened, pulled, let go | tension at 0.75 of the preload | 18371 N |  | this library |
| tightened, pulled, let go | plates touch at 0.75 of the preload | 0.049933  |  | this library |
| tightened, pulled, let go | tension at 1.5 of the preload | 27000 N |  | this library |
| tightened, pulled, let go | plates touch at 1.5 of the preload | 0  |  | this library |
| tightened, pulled, let go | tension apart | 27000 N |  | this library |
| tightened, pulled, let go | pull apart | 27000 N |  | closed form |
| tightened, pulled, let go | tension let go | 17223 N |  | this library |
| tightened, pulled, let go | largest pressure under the head | 305.29 MPa |  | this library |
| tightened, pulled, let go | share felt | -0.035994  |  | this library |
| coarser | share felt coarser | -0.036397  |  | this library |
| another program | tension pulled | 18371 N |  | this library |
| another program | calculix displacement | 0.05462  |  | another program |
| another program | tension tightened in CalculiX | 17957 N |  | another program |
| another program | tension pulled in CalculiX | 18292 N |  | another program |
| another program | tension let go in CalculiX | 17165 N |  | another program |
| without friction | tension let go without friction | 18000 N |  | this library |
| without friction | calculix displacement without friction | 0.0075521  |  | another program |
| pushed aside | cells in space | 4008  |  | this library |
| pushed aside | shortening in space | 0.043163 mm |  | this library |
| pushed aside | shortening, body of revolution on such cells | 0.043625 mm |  | this library |
| pushed aside | side force at 0.002 mm | 2736.7 N |  | this library |
| pushed aside | tension at 0.002 mm | 17981 N |  | this library |
| pushed aside | shank on the hole at 0.002 mm | 0 N |  | this library |
| pushed aside | side force at 0.05 mm | 4520.9 N |  | this library |
| pushed aside | tension at 0.05 mm | 17729 N |  | this library |
| pushed aside | shank on the hole at 0.05 mm | 0 N |  | this library |
| pushed aside | side force at 0.2 mm | 5255 N |  | this library |
| pushed aside | tension at 0.2 mm | 17517 N |  | this library |
| pushed aside | shank on the hole at 0.2 mm | 0 N |  | this library |
| pushed aside | side force at 1.3 mm | 60466 N |  | this library |
| pushed aside | tension at 1.3 mm | 20789 N |  | this library |
| pushed aside | shank on the hole at 1.3 mm | 57217 N |  | this library |
| pushed aside | side force left over | 2.1629e-12  |  | this library |
| pushed aside | side force sliding | 5255 N |  | this library |
| pushed aside | side force sliding by hand | 5400 N |  | closed form |
| other friction | side force at 0.2 mm with friction 0.1 | 3539 N |  | this library |
| other friction | side force at 0.2 mm with friction 0.2 | 6928.7 N |  | this library |

## Why these targets

- E1: within 1e-06. the force that is given
- E2: at most 1e-08. equilibrium
- E3: at most 1e-08. faces do not go through each other
- E4: at most 1e-08. a face that is apart does not press
- E5: within 0.25. the formula is a rule of thumb
- E6: within 1e-06. nothing else carries it
- E7: within 0.02. only friction remembers the way
- E14: within 0.02. is it friction, or our contact?
- E15: at most 0.01. with friction that contact of the program stops
- E8: within 0.05. convergence
- E9: at most 0.03. its contact is a stiff spring, ours is not
- E10: within 0.01. the same mesh, another contact
- E11: within 0.02. the same part on another kind of mesh
- E12: within 0.05. twice friction times preload; the tension changes a little
- E13: at most 1e-06. equilibrium of the upper plate

## Assumed

- Head, nut and shank are one piece: no thread, no washer, no yielding.
- Friction is Coulomb's with one number; what a torque would give is not asked.
- Small rotations; the faces keep the partners that they have on the drawing.

## Open

- Lives: no fatigue data of bolts are in the library, and none were made up. The change of the tension is given.
- Thread, stripping, loosening by vibration, relaxation, washers, several bolts.
- Preload by a torque: needs measured friction in the thread; core/bolted_joint.py has its scatter.
- Measured joints: nothing here is validated.
