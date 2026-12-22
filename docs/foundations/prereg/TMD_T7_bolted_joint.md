# TMD_T7 — bolted joints (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/core/bolted_joint.py`, post step `bolt_check` in `configuration/components/mechanical.py`; tests
`tests/toporlogy/test_bolted_joint.py`. Before this commit the code was imported, linted and type-checked and the tests
were collected; nothing was computed with it.

## Why

A bracket is held by bolts, and the optimiser changes how the load reaches them. The repository stopped at the fixed
nodes: nobody was told whether an M5 holds the finished part.

## Method

NASA-STD-5020B (read up to Section 4.4): preload range, load sharing with the factor nφ, margins for ultimate, yield,
separation and combined loading. Slip is derived here because the appendix that holds its formula was not read.
Stiffness: ISO stress area, pressure cone of 30°. Pattern: rigid part on equal bolts.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| BJ1 | stress areas M3 … M24, M8×1 | table of ISO 898-1 (from memory) | 0.5 % |
| BJ2 | cone and stack stiffness | numerical integral; finite-element fit of Wileman et al. (1991; from memory) | 1e-9, 1e-6; 25 % |
| BJ3 | bolt load over the external load, through separation, n = 1 and 0.5 | springs with a unilateral contact | 1e-12 |
| BJ4 | preload range, thermal preload | arithmetic in the test; two springs with compatibility | 1e-12 |
| BJ5 | margins | arithmetic in the test; reserve factor of the slip margin | 1e-12 |
| BJ6 | interaction curves at pure shear, pure tension, 0.6 of both | exact | 1e-12 |
| BJ7 | pattern of five bolts, any axis, any load | six-unknown rigid body on springs | 1e-10 |
| BJ8 | `bolt_check` on a finished design: reactions, distribution, units mm and m | equilibrium by hand | 1e-6 |
| BJ9 | refusals | named error | — |

Not in this slice: thread stripping, bolt fatigue, prying, finite-element contact of the joint, a comparison with a
bolt test.

Run: `python -m pytest tests/toporlogy/test_bolted_joint.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t7_ilk_kosu.txt`.
