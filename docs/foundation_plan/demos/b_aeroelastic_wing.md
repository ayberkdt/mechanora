# B. Composite wing that is swept forward: plies, steady air, divergence, flutter, gust

Verdict: **FAIL** · the full size · frozen numbers `8a8fbd4ad3e3d92b` · python 3.11.18, numpy 1.26.4, scipy 1.12.0

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| B1 | flutter speed of the airfoil on two springs | 101.83 m/s | 101.83 | closed form | +2.2e-16 | PASS |
| B2 | work of the air on the wing against twice its strain energy | 0.019839 J | 0.019839 | this library | +4.1e-11 | PASS |
| B3 | bending-twist coupling D16/D11 of the balanced plies over that of the tailored ones | 0.55089  | at most 0.5 |  |  | FAIL |
| B4 | tailored: lowest critical speed over the required one | 1.0491  | at least 0.97 |  |  | PASS |
| B5 | tailored: deflection of the tip over the one allowed | 0.98869  | at most 1.03 |  |  | PASS |
| B6 | tailored: lowest speed on this mesh and on the next coarser one | 1.0491  | 0.98591 | this library | +6.41% | FAIL |
| B7 | all counts of growing motions are sure: number of doubtful ones | 0  | at most 0 |  |  | PASS |
| B8 | largest growth of a followed motion below the required speed | -2.8033 1/s | at most 0 |  |  | PASS |
| B9 | after a push at 0.95 and 1.05 of the flutter speed: late over early size, below | 0.073829  | at most 0.9 |  |  | PASS |
| B10 | the same above | 20.421  | at least 1.1 |  |  | PASS |
| B11 | gust, the same plies without sweep: energy that is missing over the work of the air | 1.0318e-05  | at most 0.001 |  |  | PASS |
| B12 | gust: largest deflection of the tip with 8 modes against twice as many | 0.014597 m | 0.014618 | this library | -0.14% | PASS |
| B13 | flutter speed with the doublets of PanelAero on the same panels | 31.06 m/s | 31.139 | another program | -0.25% | PASS |
| B14 | mass of the tailored wing over the balanced one | 0.92895  | at most 0.96 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| airfoil on two springs | section speed | 101.83 m/s |  | this library |
| airfoil on two springs | section reference | 101.83 m/s |  | closed form |
| plies | D16 over D11, balanced | 0.2504  |  | this library |
| plies | D16 over D11, tailored | 0.45453  |  | this library |
| plies | coupling ratio | 0.55089  |  | this library |
| steady air | lift | 2.1573 N |  | this library |
| steady air | work of the air | 0.019839 J |  | this library |
| steady air | twice the energy | 0.019839 J |  | this library |
| steady air | tip of the wing in steady air | 0.028328 m |  | this library |
| critical speeds | mass, quasi-isotropic | 37.727 g |  | this library |
| critical speeds | lowest speed, quasi-isotropic | 30.662 m/s |  | this library |
| critical speeds | mass, balanced | 26.352 g |  | this library |
| critical speeds | lowest speed, balanced | 30.863 m/s |  | this library |
| critical speeds | mass, tailored | 24.48 g |  | this library |
| critical speeds | lowest speed, tailored | 31.473 m/s |  | this library |
| critical speeds | tailored speed | 1.0491  |  | this library |
| critical speeds | tailored speed coarser | 0.98591  |  | this library |
| critical speeds | tailored tip | 0.98869  |  | this library |
| critical speeds | mass ratio | 0.92895  |  | this library |
| another program | tailored flutter | 31.06 m/s |  | this library |
| critical speeds | flutter frequency | 40.07 Hz |  | this library |
| motions one by one | doubtful counts | 0  |  | this library |
| motions one by one | largest growth | -2.8033 1/s |  | this library |
| after a push | push below | 0.073829  |  | this library |
| after a push | push above | 20.421  |  | this library |
| gust | lowest speed without sweep | 23.276 m/s |  | this library |
| gust | gust tip | 0.014597 m |  | this library |
| gust | gust energy | 1.0318e-05  |  | this library |
| gust | gust tip more modes | 0.014618 m |  | this library |
| another program | panelaero flutter | 31.139 m/s |  | another program |
| another program | panelaero frequency | 42.558 Hz |  | another program |
| designs found again | mass found, balanced | 26.28 g |  | this library |
| designs found again | lowest speed of it, balanced | 30.698 m/s |  | this library |
| designs found again | mass found, tailored | 24.38 g |  | this library |
| designs found again | lowest speed of it, tailored | 31.291 m/s |  | this library |

## Why these targets

- B1: within 1e-07. the same forces, another way to the edge
- B2: within 1e-08. forces and motions go between the meshes with one matrix
- B3: at most 0.5. the tailoring is this number
- B4: at least 0.97. two lattices differ by 2 percent (FD_E03)
- B5: at most 1.03. as in FD_E07
- B6: within 0.05. convergence of structure, air and modes together
- B7: at most 0. Rouche's condition holds everywhere
- B8: at most 0. stable means that all of them fall
- B9: at most 0.9. time and frequency have to say the same
- B10: at least 1.1. time and frequency have to say the same
- B11: at most 0.001. trapezoidal rule over the steps
- B12: within 0.02. convergence
- B13: within 0.02. another program; 1 percent for a plain wing (FD_E03)
- B14: at most 0.96. 7 percent were found (FD_E07)

## Assumed

- Stiffnesses of IM7/8552 as measured in the source of the data file; density and two constants through the thickness are round numbers.
- Plies of any thickness and angle: a lay-up that can be made has whole plies.
- Air without viscosity and thickness of the wing, attached flow, no shock waves, no tunnel walls; no damping in the structure.

## Open

- A gust on the wing with its sweep: fem/flexible_wing.py has gusts only for strips that all meet it at once. Changed after the first run, which stopped there.
- Buckling of a skin panel: a plate wing has none.
- AGARD 445.6 is compared in FD_E03 with numbers that were not read in the report; it is not repeated here.
- Twist and camber of the wing, a fuselage, control surfaces.
- No measured flutter speed of a wing like this one: nothing here is validated, and it is no clearance for flight.
