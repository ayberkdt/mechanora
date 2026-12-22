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
