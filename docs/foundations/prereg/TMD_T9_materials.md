# TMD_T9 — rate, temperature and failure of metals; slip and texture (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/core/johnson_cook.py`, `src/toporlogy/core/crystal.py`; tests `tests/toporlogy/test_johnson_cook.py`,
`tests/toporlogy/test_crystal.py`. Before this commit the code was imported, linted and type-checked and the tests were
collected; nothing was computed with it.

## Why

The plasticity models of the repository are rate-independent or viscoplastic at one temperature, and Hill48 took
coefficients from nowhere. Impact, machining and blade-off need rate, heat and failure; rolled sheet needs a way from
its texture to an anisotropic yield surface.

## Method

Johnson–Cook strength and failure as restated in DOT/FAA/AR-03/57 (read; constants of Ti-6Al-4V and 2024-T3 converted
from ksi), adiabatic heating, backward Euler radial return. Taylor–Bishop–Hill upper bound for cubic crystals with the
yield polytope computed from the slip systems; known averages are quoted from memory.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| JC1 | strength and failure law, limits, units of the cards | arithmetic; 159.246 ksi = 1097.96 MPa | 1e-14, 1e-5 |
| JC2 | isothermal tension at 0.5 and 2000 /s, both alloys, 40 steps | σ = σ_y(ε − σ/E) | 1e-3 |
| JC3 | adiabatic tension at 1000 /s: stress, heating, strain at the stress peak | ODE | 2e-3, 5e-3, 0.01; first order |
| JC4 | random strain paths: consistency, heat = χ × plastic work | — | 1e-10; 1e-12 |
| JC5 | rotated history | same history | 1e-10 |
| JC6 | failure in tension | ε_f(1/3) | 1e-3 |
| JC7, CR8 | refusals, rotations | — | — |
| CR1 | fcc single crystals along <100>, <110>, <111> | √6, 3√6/2, 3√6/2 | 1e-12 |
| CR2 | slip systems, yield vertices | 12, 12, 24, 48; 56 vertices for fcc (Bishop & Hill: 28 states and their opposites) | exact |
| CR3 | ⟨M⟩ of a random texture | 3.067 (fcc, bcc {110}), 2.754 (bcc, 48 systems) | 0.006 |
| CR4 | Sachs average; torsion | 2.238; 1.654 | 0.006; 0.005 |
| CR5 | largest work | least slip by linear programming | 1e-9 |
| CR6 | cube texture; random texture | r(0) = 1, r(45°) = 0; r = 1 | 1e-3; 0.05 |
| CR7 | Hill48 coefficients | the r-values they came from | 1e-12 |

Not in this slice: hardening of the slip systems, twinning, hexagonal metals, texture evolution, damage coupled to the
strength, a comparison with tests other than the quoted averages.

Run: `python -m pytest tests/toporlogy/test_johnson_cook.py tests/toporlogy/test_crystal.py -q -s -p no:randomly
-p no:cacheprovider`; log `docs/olcumler/tmd_t9_ilk_kosu.txt`.
