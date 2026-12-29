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
| RF1 | covariance of 6000 samples on a plate, a cylinder and a ball at 300 pairs of nodes against the one asked for | 4 standard errors at 99 % of the pairs; none beyond 6 | samples |
| RF2 | exponential covariance on a long narrow strip: the first five eigenvalues against the roots of the closed form on a line | 1.5 % | the strip is no line, and the nodes are 60 over five lengths |
| RF3 | given heights at ten nodes: every sample goes through them; the mean between them is that of the solution of the normal equations | 1e-6 of the size | the condition |
| RF4 | a strip column with a random bow (`whole`): deflection at half its Euler load by the second-order equation (K + P G) u = F on the bent mesh, against Σ a_k (P/P_k)/(1 − P/P_k) over the first four sine shapes of its bow, 12 samples | 3 % | the known shapes carry the effect |
| RF5 | the same column: load at which its fibre stress reaches 235 MPa, against Perry's formula with the amplitude of the first shape, 12 samples; the average knock-down | 4 % | the effect on strength |
| RF6 | wrong nodes, lengths, kernels | errors | |

## Falsifiers

A sample whose neighbours do not hang together.

## What the tests can show

That a field has the statistics that it is told, and that its effect on a column is that of its long waves. The length and size of real deviations are not known here.
