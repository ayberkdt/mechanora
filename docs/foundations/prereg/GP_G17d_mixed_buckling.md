# GP_G17d — Buckling of parts that are solid here and thin there, and panels between stiff plates

## Need

`workflow.mixed` joins solids, shells and beams and gives displacements and frequencies, but no buckling. Demonstrator D4, a stiffened panel with solid ends, needs it, and it needs the way of an imperfect panel whose ends move as plates.

## Method

`MixedPart.buckling`: stress stiffness of every piece under the case, ∫∇Nᵀσ∇N for solids (`fem.mesh.stability.stress_matrix`, the same as for one solid) and ∫N_αβ u,α·u,β for shells, both reduced by the conditions that join the pieces; the largest μ of −Gφ = μKφ. Beams have no stress stiffness here and are refused. `NonlinearShell(motions=T)`: unknowns x with u = T x, residual and tangent reduced by T.

## Sources

Euler's column; the two parts of the method stood in this library before. No new method.

## Known before this commit

One trial of all checks. The first draft of MB5 asked for a half of the stiffness, which belongs to sides that stay straight; those of this plate may wave.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MB1 | strap 10 × 2 without lateral strain, 25 mm solid, 80 mm shell, 25 mm solid, held at its foot and pressed at its top: Euler's load; the second factor is nine times the first; the same strap as one solid | 1 %; 1 %; 1 % | a slender column |
| MB2 | plate 120 × 80 × 1.5 between solid bars, all four sides guided by the bars or free: factor against the solid alone in Netgen and NGSolve | 3 % | the hybrid against another program on one part |
| MB3 | a part with a beam: refused | refused | |
| MB4 | `motions` that only pick the free unknowns: the same path as without | 1e-9 | the same equations |
| MB5 | square plate pressed between two plates that stay straight, sides free to wave in their plane, tiny imperfection: load at which its stiffness against shortening falls against the linear factor with the same motions; share of the stiffness that is left against 0.408; residual | 2 %; 0.02; 1e-8 | a thin plate buckles where the linear theory says; the share is a classic number (Hemp 1945, from memory: 0.408 with sides that wave, 0.5 with straight ones) |
| MB6 | `motions` with a row for a held displacement, or of another size: refused | refused | |

## Falsifiers

A factor of the hybrid far below that of the solid: a mode in the joint.

## What the tests can show

Elastic bifurcation under loads that keep their direction.

## Result

First run `docs/olcumler/GP_G17d_ilk_kosu.txt`: 4 passed, all limits kept. The strap of solid, shell and solid buckles at 68.140 N where Euler has 68.133 N. The plate between solid bars: factor 0.23569, by Netgen and NGSolve with solids all through 0.23621. After buckling the square plate keeps 0.4087 of its stiffness, 0.408 is the classic number.
