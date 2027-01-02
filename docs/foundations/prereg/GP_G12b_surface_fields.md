# GP_G12b — Surfaces that are not as drawn

## Need

Real walls are not flat and real faces are not round, with a length over which the deviations hang together. Buckling modes as imperfections and measured deviations were there; random fields on faces were not.

## Method

`workflow.surface_fields`: a Gaussian field on the nodes of faces, by the eigenvectors of its covariance weighted with areas; heights that are measured at some nodes can be given. The mesh follows, with one face or with the whole wall.

## Sources

Ghanem and Spanos 1991 for the expansion and for its closed form with an exponential covariance on a line; from memory, derived again in the test.

## Known before this commit

Nothing was calculated with it.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| RF1 | covariance of 6000 samples on a plate, a cylinder and a ball at 300 pairs of nodes against the one asked for | 4 standard errors at 99 % of the pairs; none beyond 6 | the scatter of 6000 samples |
| RF2 | exponential covariance on a long narrow strip: the first five eigenvalues against the roots of the closed form on a line | 1.5 % | the strip is no line, and the nodes are 60 over five lengths |
| RF3 | given heights at ten nodes: every sample goes through them; the mean between them is that of the solution of the normal equations | 1e-6 of the size | the condition |
| RF4 | a strip column with a random bow (`whole`): deflection at half its Euler load by the second-order equation (K + P G) u = F on the bent mesh, against Σ a_k (P/P_k)/(1 − P/P_k) over the first four sine shapes of its bow, 12 samples | 3 % | the known shapes carry the effect |
| RF5 | the same column: load at which its fibre stress reaches 235 MPa, against Perry's formula with the amplitude of the first shape, 12 samples; the average knock-down | 4 % | the effect on strength |
| RF6 | wrong nodes, lengths, kernels | errors | |

## Falsifiers

A sample whose neighbours do not hang together.

## What the tests can show

That a field has the statistics that it is told, and that its effect on a column is that of its long waves. The length and size of real deviations are not known here.

## After the first run

`docs/olcumler/GP_G12ab_ilk_kosu.txt`: RF4 and RF5 did not run, the generator of boxes has no cells of twenty nodes; they use T10 now. Then:

* **RF5: missed, two of twelve columns, 8.3 % and 5.3 % weaker than Perry's formula with the first shape says.** It stays a failed check (strict xfail). A bow with a small first shape and larger second and third ones bends more than that shape alone. The same formula with the first four shapes of each bow is within 0.4 % for all twelve; that test was added afterwards. So the formula with one amplitude is not on the safe side for deviations of any form.
* **RF3**: the test had a limit of 3e-5 where this record says 1e-6 of the size, and the samples missed the given heights by 3e-5 of the size, from the small number that keeps the equations regular. The heights are held exactly now, and the test has the limit of the record.
* **RF1** ran on a plate and on a tube only; the ball was added.

## Result

Second run `docs/olcumler/GP_G12ab_ikinci_kosu.txt`: all checks but one. RF1: covariances on plate, tube and ball at 300 pairs, none beyond four standard errors. RF2: eigenvalues within 0.2 %. RF3: given heights to 2e-10. RF4: deflection of bowed columns against their first four sine shapes within 2.2 %. **RF5 missed**: two of twelve columns are 8.3 and 5.3 % weaker than Perry's formula with the first shape says (4 % asked); with four shapes the same formula is within 0.4 %.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_surface_fields.py::test_rf5_strength_by_perrys_formula` | check corrected | `test_surface_fields.py::test_rf5_strength_with_four_shapes` |
<!-- /vv_kapanan -->
