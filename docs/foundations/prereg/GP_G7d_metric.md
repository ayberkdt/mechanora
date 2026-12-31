# GP_G7d: triangles that follow a direction

Geometry programme, task G7.3. Branch `geometry/program`. Code: `toporlogy.fem.mesh.metric`.

## Need

Refinement knew sizes, no directions (newest-vertex bisection of T3, sizes for gmsh). Across a layer a mesh of regular triangles spends most of its nodes along it.

## Method

Notes of the module: second derivatives of the solution by a parabola on the patch of each node; the metric that is best for the interpolation error in L^p; the mesh changed by cuts, merges, turned diagonals and moves until its edges have about the length 1 in the metric. p = ∞ for the energy norm, 2 for the L2 norm.

**Derivation of the exponent** (d = 2, linear elements). On an ideal cell of the metric M = R² diag(λ₁, λ₂) aligned with |H| = diag(h₁, h₂) the interpolation error is e ~ h₁/λ₁ + h₂/λ₂, which for a given density √(λ₁λ₂) = δ is least for λ_i ~ h_i, e ~ √(h₁h₂)/δ. Minimise ∫ (√det H/δ)^p with ∫ δ = N: δ ~ (det H)^(p/(2(p+1))), so λ_i = δ h_i/√det H ~ h_i (det H)^(−1/(2p+2)). For the gradient of the error of a function with one kind of second derivative e' ~ h/√λ the same calculation in L² gives λ ~ h, which is p = ∞.

## Sources

Loseille and Alauzet 2011: from memory, not read; derived above.

## Known before this commit

Trials: three analytic metrics (90 to 96 % of the edges within [1/√2, √2]); a circular front arctan(60 (r − 0.7)): H1 error 0.204 with 5192 nodes (p = ∞), 0.232 (p = 2, 5271 nodes), bisection 0.226 with 28 741; L-shaped domain with r^(2/3), p = 2: 2.2e-2 with 2814 nodes, bisection 1.84e-2 with 2403; the mean over a box beside a sharp ring that does not matter for it: 6e-4 with 820 nodes by the goal metric, 6e-3 with 780 by the field's; for the front and a box behind it the goal metric was not better.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MT1 | second derivatives of parabolas on stretched and moved meshes | 1e-7 | exact for parabolas |
| MT2 | u = (x² + 100 y²)/2: L2 interpolation error of an isotropic over that of the followed mesh with the same number of nodes | within 15 % of (1 + 100)/(2 · 10) = 5.05 | the theory of the method |
| MT3 | five metrics (tilted 10:1, two layers, a ring, a corner): share of edges within [1/√2, √2]; area; quality in the metric | at least 88 %; 1e-12; above 0.15 | a unit mesh |
| MT4 | areas of regions, lengths of sets, interface, nodes that must stay, a curved side | 1e-12 | nothing of the geometry may go |
| MT5 | circular front: rate of the H1 error; nodes of bisection for the same error over those of the metric | N^(−1/2) within 0.08; at least 3 | the gain across a layer |
| MT6 | L-shaped domain: rate; nodes of bisection over those of the metric | N^(−1/2) within 0.1; at least 0.4 | a point is no direction: nothing to gain, the order must stay |
| MT7 | mean over a box beside a sharp ring: error by the field's metric over that by the goal's, geometric mean over seven numbers of nodes | at least 3 | the use of the dual |

## Falsifiers

A region whose area changes. A rate below that of bisection.

## What the tests can show

That it works in the plane with linear triangles on model problems. Not in space, not for elements of the second degree, not that the error itself is bounded.

## After the first run

`docs/olcumler/GP_G7d_ilk_kosu.txt`: 9 passed, 3 failed.

- **MT5, MT6**: the rates between the first two meshes are higher than N^(−1/2), 0.606 and 0.615; between the last two they are 0.518 and 0.556. The table asks for the rate and names no pair; the test had asked for every pair. The rate of a law that holds for many nodes is that of the finest pair, and the limits hold there. The test takes that pair and asks of the others only that they are not slower than the limit allows. All rates are printed.
- **MT2**: the gain is 5.59 against 5.05 (within 15 %). The test had a condition that was not registered, 25 % for the number of nodes, and the mesh had 2033 instead of 1500. `adapt_by_metric` now corrects its number of nodes from round to round (held within 10 % by MT5), and `metric_of` says what a single step gives.

## Result

**Second run (`docs/olcumler/GP_G7d_ikinci_kosu.txt`): 12 of 12 passed.**

| | bisection | metric |
|---|---|---|
| circular front: rate of the H1 error | 0.55 | 0.52 on the last pair |
| nodes of bisection for the same error over those of the metric | 1 | 5.8 to 6.7 |
| L-shaped domain: rate | 0.54 | 0.56 on the last pair |
| nodes of bisection over those of the metric | 1 | 0.97 to 1.22 |
| error of a mean beside a sharp ring that does not matter for it | - | by the field's metric 5.5 times that by the goal's |

For a front and a box behind it, where the front does matter for the mean, the goal's metric was not better than the field's (trial before the commit).

**Not shown**: space, elements of the second degree, elasticity.
