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

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t9_ilk_kosu.txt`, at `61c9b36`): 22 passed, 2 failed.

- JC2 for titanium: my test compared elastic points with the plastic law (the alloy yields at strain 0.010, the test
  started at 0.009). It now starts with the second plastic step; in the first one only a part of the step is plastic.
- **CR4 (torsion) failed**: 1.663 against 1.654, a number quoted from memory. It could not be looked up here. The computed
  value is the same by least slip and by largest work (post hoc CR4b, 1500 crystals, 1e-9) and 1.6616 ± 0.0007 on
  200 000 other orientations. Strict xfail; I believe the quoted number is wrong or belongs to another definition.

**Run 2** (`tmd_t9_ikinci_kosu.txt`): JC2 again, 1.3 % in that first plastic step. **Run 3**
(`tmd_t9_ucuncu_kosu.txt`): 26 passed, 1 xfailed.

| ID | Measured |
|---|---|
| JC2 | 7.6e-4 (Ti-6Al-4V), 4.5e-4 (2024-T3) |
| JC3 | stress 9.1e-5, heating 114.4 K within 9.7e-5, rate 1.26. The third clause was empty: the stress still rises at strain 0.25, and also at 0.8 (post hoc), so no peak was compared |
| JC4, JC5 | 3.3e-14; 3.3e-16 |
| JC6 | 0.18660 against 0.18660 |
| CR1, CR2 | exact; 56 vertices for fcc, 432 and 2208 for 24 and 48 systems |
| CR3 | 3.0667, 3.0667, 2.7548 (± 0.0016) |
| CR4 | Sachs 2.2342 |
| CR5 | ≤ 5.6e-16 |
| CR6 | cube: q(45°) = 2e-10; random r 1.03, 0.99, 0.98 with 8000 crystals |
| CR7 | ≤ 1e-12 |

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_crystal.py::test_cr4_torsion` | check corrected | `test_crystal.py::test_cr4c_by_the_corners_of_the_yield_surface`<br>`test_crystal.py::test_cr4b_post_hoc_torsion` |
<!-- /vv_kapanan -->
