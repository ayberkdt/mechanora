# D. Shaft with a disc: whirl, heat, stresses of the spin, relaxation

Verdict: **FAIL** · the full size · frozen numbers `390c3004073fcc47` · python 3.11.18, numpy 1.26.4, scipy 1.12.0

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| D1 | critical speed against a rigid disc on a shaft that bends beside it | 1089.4 rad/s | 1132.4 | closed form | -3.80% | PASS |
| D2 | speed at which the forward whirl meets the turning, from the motions at two rates | 1089.4 rad/s | 1089.4 | this library | +6.6e-08 | PASS |
| D3 | forward tilting of the disc at nine tenths of the critical speed | 4717.6 rad/s | 4962 | closed form | -4.93% | PASS |
| D4 | backward tilting there | 2905 rad/s | 3173 | closed form | -8.45% | FAIL |
| D5 | the four whirls in CalculiX: largest difference of a frequency | 0.0002534  | at most 0.01 |  |  | PASS |
| D6 | temperature of the shaft half way to the disc | 137.94 K | 137.93 | closed form | +2.9e-05 | PASS |
| D7 | heat that enters less heat that leaves | 5.2388e-13  | at most 1e-08 |  |  | PASS |
| D8 | critical speed warm over cold, against the first-order change from the strain energy | 0.95666  | 0.95786 | closed form | -0.13% | PASS |
| D9 | stress in the middle of the spinning disc | 7.4886 MPa | 7.4606 | closed form | +0.37% | PASS |
| D10 | hoop stress at the rim of a disc that is warmer outside | -125.55 MPa | -126 | closed form | -0.35% | PASS |
| D11 | the disc in CalculiX, spin and heat: largest difference of the displacements over the largest | 0.00015247  | at most 0.01 |  |  | PASS |
| D12 | stress that is left after the hold | 132.58 MPa | 132.44 | closed form | +0.10% | PASS |
| D13 | critical speed on a coarser mesh | 1089.4 rad/s | 1093.2 | this library | -0.34% | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| cold shaft | cells | 9536  |  | this library |
| cold shaft | critical speed | 1089.4 rad/s |  | this library |
| cold shaft | critical speed by hand | 1132.4 rad/s |  | closed form |
| cold shaft | critical speed coarser | 1093.2 rad/s |  | this library |
| whirl | crossing of the diagram | 1089.4 rad/s |  | this library |
| whirl | tilting backward | 2905 rad/s |  | this library |
| whirl | tilting backward by hand | 3173 rad/s |  | closed form |
| whirl | tilting forward | 4717.6 rad/s |  | this library |
| whirl | tilting forward by hand | 4962 rad/s |  | closed form |
| whirl in another program | calculix whirl | 0.0002534  |  | another program |
| warm shaft | hottest place above the ends | 304.87 K |  | this library |
| warm shaft | heat balance | 5.2388e-13  |  | this library |
| warm shaft | shaft temperature | 137.94 K |  | this library |
| warm shaft | shaft temperature by hand | 137.93 K |  | closed form |
| warm shaft | softest cell | 0.87815  |  | this library |
| warm shaft | warm over cold | 0.95666  |  | this library |
| warm shaft | warm over cold by energy | 0.95786  |  | closed form |
| disc | spin stress | 7.4886 MPa |  | this library |
| disc | spin stress by hand | 7.4606 MPa |  | closed form |
| disc | warm stress | -125.55 MPa |  | this library |
| disc | warm stress by hand | -126 MPa |  | closed form |
| disc in another program | calculix disc | 0.00015247  |  | another program |
| hold | relaxed stress | 132.58 MPa |  | this library |
| hold | relaxed stress by hand | 132.44 MPa |  | closed form |

## Why these targets

- D1: within 0.05. the shaft gives way a little inside the disc
- D2: within 0.001. two eigenproblems of the same rotor
- D3: within 0.05. as D1, with the gyroscope
- D4: within 0.05. as D3
- D5: at most 0.01. the same mesh, its own integration
- D6: within 0.005. heat flows along a bar
- D7: at most 1e-08. one linear system
- D8: within 0.005. the change is a few percent and its square is left out
- D9: within 0.02. a disc of a quarter of its radius in thickness is nearly thin
- D10: within 0.02. as D9, temperature with the square of the radius
- D11: at most 0.01. the same mesh, its own integration
- D12: within 0.01. Norton's law integrated by hand
- D13: within 0.02. convergence

## Assumed

- A made-up part and made-up loads: no real machine, no operating advice.
- Bearings that are stiff and the same in all directions; no oil film, no losses inside the shaft.
- The law of the creep is made up: its numbers belong to no steel.
- Young's modulus falls in a straight line with the temperature; Poisson's ratio, conductivity and expansion stay.

## Open

- A service cycle with heating, holding and cooling, and its lives: one hold at constant length only.
- Uneven bearings and shafts, films of oil, cracks: fem/rotating.py has them, they are not shown here.
- Measured whirl, temperatures or creep of such a part: nothing here is validated.
