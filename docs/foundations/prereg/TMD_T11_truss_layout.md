# TMD_T11 — layout optimisation of trusses and Michell's number (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/optimization/truss_layout.py`, post step `michell_reference` in `configuration/components/mechanical.py`;
tests `tests/toporlogy/test_truss_layout.py`. Before this commit the code was imported, linted and type-checked and the
tests were collected; nothing was solved.

## Why

"Converged" says that the optimiser stopped, not that the design is good. For compliance there is a reference that does
not come from the optimiser: the least-volume truss for the same load and supports.

## Method

Linear program over a ground structure with member adding (Dorn et al. 1964; Gilbert & Tyas 2003; from memory). The
optimum is proven by its dual in every run. Reference number c E V/W².

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| TL1 | load along a wall | two bars at 45°, W = 2 F d | 1e-9 |
| TL2 | certificate: duality gap, all virtual strains, equilibrium; plane, unequal limits, space, two load cases | — | 1e-6, 1e-7 |
| TL3 | force on a rigid circle, three polar grids | 2 F R ln(R/r₀) (Michell 1904) | from above, 2 % on the finest |
| TL4 | nested grids | — | volume never grows |
| TL5 | two alternative loads | sum of the optima for (f₁ ± f₂)/2 | 1e-7 |
| TL6 | member adding | all bars at once, with and without overlapping bars | 1e-7 |
| TL7 | L-shaped part | bars stay inside; not lighter than in the full square | — |
| TL8 | 60 × 30 cantilever at 30 % volume | c E V/W² | 0.9 … 1.4 |
| TL9 | refusals | named error | — |

Prediction (not a criterion): TL8 between 1.0 and 1.2.

Not in this slice: buckling of bars, joints, self-weight, crossing bars, a strict lower bound for the continuum.

Run: `python -m pytest tests/toporlogy/test_truss_layout.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t11_ilk_kosu.txt`.

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t11_ilk_kosu.txt`, at `80be368`): 9 passed, 3 failed.

- TL1: W was exact; the test counted two bars where the optimum is two chains of four grid-length bars.
- **TL3 did not finish** in 60 rounds: on a polar grid all collinear bars along a radius overlap, and the last rounds
  added a few bars each although the volume was optimal from round 2 on. Now only the nearest node in every direction is
  joined (any node set, not only grids), and when few bars violate, the next largest strains join too.
- **TL7: a real error**: bars crossed the empty corner, because passive void cells count as active in `Domain`. The part
  is now active and not void.

**Run 2** (`tmd_t11_ikinci_kosu.txt`): 12 passed. TL3 is 1.67, 1.35, 1.27 % above Michell's value and levels off: the
grids of the preregistration have no short bars at 45° to the radius. **Run 3** (`tmd_t11_ucuncu_kosu.txt`): 13 passed;
TL3b (post hoc) with grids that follow the spirals: 0.412 % and 0.103 %, second order towards 2 F R ln(R/r₀).

| ID | Measured |
|---|---|
| TL1 | 24.000000000000004 |
| TL2 | gap ≤ 1.8e-16, strain excess ≤ 1.4e-14, equilibrium ≤ 2.8e-16; 3 to 5 rounds |
| TL4 | 21.8056, 21.4516, 21.3004 |
| TL5, TL6 | equal to 1e-9 |
| TL7 | 36.00 in the L-shape, 23.82 in the full square |
| TL8 | c E V/W² = 1.214 (497 nodes, 360 bars); above the predicted 1.0 … 1.2 |

**Found by the example** `michell_cantilever2d`: with loaded nodes one element apart on a grid of stride 4 the first
ground structure held only the short bars between them, and doubling its length reached no other bar; the step ended
with "did not finish". The next shortest bar now sets the length; test TL7b.
