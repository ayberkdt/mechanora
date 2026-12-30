# D6. Rotor of a small turbopump: axis and sections from CAD, beams and solid, whirl, heat, critical speed

Verdict: **PASS** · the full size · frozen numbers `0cbd9b60a9d6c9b6` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| S1 | axis found in the STEP file: largest distance from the drawn one | 2.1327e-14 mm | at most 1e-06 |  |  | PASS |
| S2 | sections found: largest error of area, moment of inertia and torsion constant of the four diameters | 1.6317e-05  | at most 0.002 |  |  | PASS |
| S3 | volume of the beams over that of the part | 1  | 1 | closed form | -2.9e-06 | PASS |
| S4 | first critical speed: beams against the solid | 1759.5 rad/s | 1703.4 | this library | +3.29% | PASS |
| S5 | first critical speed: solid on a coarser mesh | 1703.4 rad/s | 1704.7 | this library | -0.08% | PASS |
| S6 | forward and backward whirl at the running speed: beams against the solid, larger error | 0.032797  | at most 0.04 |  |  | PASS |
| S7 | whirl at the running speed in CalculiX: largest difference of the first two | 0.001418  | at most 0.01 |  |  | PASS |
| S8 | first bending frequency of the free rotor: beams and solid joined against the solid | 929.3 Hz | 930.09 | this library | -0.08% | PASS |
| S9 | unknowns of the joined model over those of the solid one | 0.63983  | at most 0.85 |  |  | PASS |
| S10 | hottest place of the shaft beside the disc against heat that flows along two bars | 183.12 K | 182.43 | closed form | +0.38% | PASS |
| S11 | heat that enters less heat that leaves, share | 7.9417e-14  | at most 1e-08 |  |  | PASS |
| S12 | critical speed warm over cold against the first-order change of the strain energy | 0.97746  | 0.9781 | closed form | -0.07% | PASS |
| S13 | critical speed cold over the running speed | 1.4812  | at least 1.2 |  |  | PASS |
| S14 | critical speed warm over the running speed | 1.4478  | at least 1.2 |  |  | PASS |
| S15 | von Mises stress under spin and heat over the yield stress | 0.14453  | at most 0.6667 |  |  | PASS |
| S16 | stress under spin and heat: this mesh and the coarser one | 0.14453  | 0.14976 | this library | -3.49% | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| drawing | faces | 20  |  | this library |
| drawing | mass | 8.2459 kg |  | this library |
| axis and sections | axis off | 2.1327e-14 mm |  | this library |
| axis and sections | sections off | 1.6317e-05  |  | this library |
| axis and sections | volume of the beams | 1  |  | this library |
| rotor of beams | critical beams | 1759.5 rad/s |  | this library |
| rotor of beams | backward whirl, beams | 1755.9 rad/s |  | this library |
| rotor of beams | forward whirl, beams | 1758.8 rad/s |  | this library |
| rotor of tetrahedra | critical solid | 1703.4 rad/s |  | this library |
| rotor of tetrahedra | unknowns of the solid | 63411  |  | this library |
| rotor of tetrahedra | whirl off | 0.032797  |  | this library |
| rotor of tetrahedra | critical coarser | 1704.7 rad/s |  | this library |
| rotor of tetrahedra | margin cold | 1.4812  |  | this library |
| rotor of tetrahedra | beams over solid | 1.0329  |  | this library |
| whirl in CalculiX | calculix whirl | 0.001418  |  | another program |
| beams joined to a solid disc | free mixed | 929.3 Hz |  | this library |
| beams joined to a solid disc | free solid | 930.09 Hz |  | this library |
| beams joined to a solid disc | unknowns share | 0.63983  |  | this library |
| heat | hub temperature | 183.12 K |  | this library |
| heat | hub temperature by hand | 182.43 K |  | closed form |
| heat | heat balance | 7.9417e-14  |  | this library |
| heat | hottest place | 221.53 K |  | this library |
| warm rotor | warm over cold | 0.97746  |  | this library |
| warm rotor | warm over cold by energy | 0.9781  |  | closed form |
| warm rotor | margin warm | 1.4478  |  | this library |
| spin and heat | stress used | 0.14453  |  | this library |
| spin and heat | stress used coarser | 0.14976  |  | this library |

## Why these targets

- S1: at most 1e-06. a body of revolution has its centroids on the axis
- S2: at most 0.002. sections are meshed; rings have closed forms
- S3: within 0.001. steps lie on stations
- S4: within 0.04. beams do not know the root of the disc and the shoulders
- S5: within 0.01. convergence
- S6: at most 0.04. as S4, with the gyroscope
- S7: at most 0.01. the same mesh, its own integration and its own bearings
- S8: within 0.02. the disc is solid in both
- S9: at most 0.85. otherwise it is not worth it
- S10: within 0.1. the shoulders spread the flow
- S11: at most 1e-08. one linear system
- S12: within 0.005. the change is a few per cent
- S13: at least 1.2. what the design has to have
- S14: at least 1.2. what the design has to have
- S15: at most 0.6667. a factor of 1.5
- S16: within 0.1. convergence at the bore of the disc

## Assumed

- Bearings are springs that act on the mean motion of a journal; oil films have cross-coupling and depend on the speed.
- Steel that loses the same share of its modulus for every kelvin; no creep, no plasticity.
- Heat enters evenly at the rim and leaves at the journals only.

## Open

- Blades, seals, unbalance limits, transients through a critical speed.
- No rotor like this one was run: nothing here is validated.
