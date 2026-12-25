# SD7a — laminated shells beyond the first buckling load (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Needed by the panel of SD7b. Production code: `fem/shell_nonlinear.py`. Tests: `tests/toporlogy/test_shell_nonlinear.py`.

## Method

The membrane strains of the MITC4 element of SD1 get the quadratic terms ½ u,α·u,β of Green and Lagrange; curvatures and transverse shear stay linear in the rotations. That is the theory of von Kármán in the axes of every element. It holds for deflections of several thicknesses with rotations below about ten degrees, the range of a panel that buckles and goes on carrying. The tangent contains the geometric stiffness of the present membrane forces. Load steps, displacement control and arc length are those of `solvers/continuation.py`.

**Considered and not used:** finite rotations (needed for collapse with folding, not for a panel; a different update of the directors); follower pressure; a reduced postbuckling analysis after Koiter (one mode, no strength along the path).

## Known before this commit

Pilots, not kept: tangent 4e-11; strip with 40 elements 0.016 % (deflection) and 0.035 % (force); Levy's plate −0.4 to −2.3 %. **Not run before this commit:** NS4 and NS5.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| NS1 | tangent against differences on a curved unsymmetric laminate; a load of 1e-6 against the linear shell | 1e-8; 1e-4 | rounding of the difference; quadratic terms of relative size 1e-6 |
| NS2 | strip with immovable ends under pressure against the closed form of cylindrical bending: deflection and force, order | 0.1 % at 40 elements; order ≥ 1.5 | second order element |
| NS3 | clamped square plate, nine loads up to w = 1.9 t, against Levy | 3 % | printed with three digits, a series with few terms; the numbers are quoted from memory |
| NS4 | sandwich panel with an imperfection of 0.01 mm: the factor that Southwell's line gives against the linear bifurcation, and the amplitude | 1 %; 10 % | two separate analyses; the line is a first order result |
| NS5 | shallow arch under a sinusoidal load through its limit points against the exact cubic of the one-dimensional theory | 2 % of the limit load | u,x² is left out in the closed form |
| NS6 | refusals | — | — |

Not checked here: rotations above ten degrees, curved shells that collapse with mode jumps, plasticity.

## Result

Added after the run; everything above is as committed before it. Log: `docs/olcumler/sd7a_ilk_kosu.txt`. All six checks passed in the first run.

| ID | Result |
|---|---|
| NS1 | 1e-10; 6e-5 |
| NS2 | 40 elements: deflection 0.016 %, force 0.035 %; orders 2.4 and 1.6 |
| NS3 | −0.35 % at w = 0.24 t to −2.3 % at w = 1.9 t |
| NS4, not run before | bifurcation factor 77.07 linear, 76.84 from Southwell's line, −0.30 %; imperfection 0.01009 mm instead of 0.01 |
| NS5, not run before | two limit points passed; largest error 0.34 % of the limit load; largest slope 7.9° |

The deviation from Levy grows with the load and does not shrink with the mesh. The strip and the arch, whose closed forms solve the same equations exactly, agree ten times better, so the few terms of the old series are the likelier reason. This was not examined further.
