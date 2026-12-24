# SE6 — cost of the finite-strain material laws (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; section 0.1 of the implementation program ("small-strain ve
finite-strain formülasyonları ayrı doğrulanmalı"). Production code: `core/spectral.py`, `core/finite_plasticity.py`,
`core/finite_viscoelastic.py`. Tests: `tests/toporlogy/test_finite_kernel.py`.

## Why

AC5 of SE4 answered a question of the program: the gain of SE1 to SE3 does depend on the problem. On the bar with 8 019 DOF it is 19 to 21
times for J2 (H8, T10), 15 for Drucker–Prager and only 3.4 for finite J2, because there the material law takes 81 % of the time: 47 µs
per point against 0.9 µs for small-strain J2. A profile showed two causes:

- the derivative of the matrix logarithm was built from six directional derivatives, each with its own eigendecomposition of the same matrix;
- three- and four-operand sums that run over all seven indices at once.

## Method

- One eigendecomposition gives log(b) and its derivative as a 9 × 9 matrix, (Q ⊗ Q) diag(D) (Q ⊗ Q)ᵀ.
- Every contraction has two factors and is a stack of small matrix products.
- The points are evaluated in blocks of 4 096, so the fourth-order arrays (650 bytes per point each) are never held for the whole mesh.
- exp(Δε) is computed where there is flow; elsewhere the old state was copied back already.

The equations do not change. Nothing was run before this commit except the profile of the old code.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| FK1 | `spectral_function_with_derivative`: log, exp, sqrt, inv_sqrt, power; n = 2, 3; distinct, two equal, all equal and nearly equal eigenvalues | `spectral_function`; `spectral_frechet` in random symmetric directions | value bit for bit; derivative ≤ 1e-13 relative |
| FK2 | update of finite J2, Perzyna, GTN and Maxwell from random committed states, elastic and plastic points | the previous update, written in the test | stress, state, energy, dissipation bit for bit; tangent ≤ 1e-12 |
| FK3 | contract form, 3-D and plane strain: S and ℂ | the previous pull-back, written in the test | S bit for bit; ℂ ≤ 1e-12 |
| FK4 | blocks: any block size gives the same result; temperatures per point are cut with the points; a point that fails in a later block raises the same error | one block | bit for bit |
| FK5 | negative control: the comparison of FK2 finds a tangent whose geometric term is missing | — | difference > 1e-3 |
| FK6 | time per point, finite J2 with tangent, 4 000 points | the previous update, in the same run | at least 2 times faster |

The existing tests of the laws (tangents against differences, energy, objectivity, FE bridge) have to pass unchanged.

## Acceptance

| ID | Question | Expected before the run |
|---|---|---|
| FA1 | bar with finite J2, 8 019 DOF (before: 9.1 s; old way 31.2 s) | at least 2 times faster than before |

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_finite_kernel.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/se6_ilk_kosu.txt`.
