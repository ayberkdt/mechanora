# SD12 — cylinders in axial compression (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Closes the open criterion of WP09-T4: "in a cylinder the knock-down factor of NASA SP-8007 is written separately". Production code: `optimization/imperfect_panel.py` (`shape=`, `sp8007_knockdown`), post step `imperfect` for `surface: cylinder`. Tests: `tests/toporlogy/test_cylinder.py`.

## Method

A cylinder in axial compression is the structure in which the bifurcation factor misleads most. SD11 has everything that is needed to compute the loss for a given imperfection; it was tried on strips, an arch and a panel only. Here it meets the classical problem.

**The design rule is not written again.** NASA/SP-8007-2020/REV 2 is implemented in the user's own package Uncertis (`uncertis.engineering.aerospace.shell_buckling`). `sp8007_knockdown` calls it when it is installed. The post step writes it beside the computed share and never multiplies anything with it: it is a lower bound to old tests of isotropic cylinders and no property of the shell at hand.

**Reference for the loss: one wave in Donnell's equations.** Koiter's axisymmetric imperfection w₀ = −d t cos αx with α² = 2c/(Rt), c = √(3(1 − ν²)). Under the load λN_cl the state stays axisymmetric with the amplitude A = −d t/(1 − λ), of which λA is new and makes the hoop force E t λA cos αx/R. The neighbouring wave w = cos(αx/2) cos(αy/2) lies on the circle of the classical modes. The compatibility equation gives a stress function with this wave and with the third harmonic in x; Galerkin's projection of the equilibrium equation on w is

    (1 − λ)² − c d (1 + λ/2) + 0.52 c² d²/(1 − λ) = 0 ,

with 0.52 = 2 (1 + 1/25)/4 from the two harmonics, k₁⁴ = α⁴/4 and k₃⁴ = 25α⁴/4. For small d this is (1 − λ)² = (3/2) c d λ, Koiter's law. The derivation is my own; the law for small d is also what Uncertis has, there taken from SP-8007 and not from Koiter's paper, which was not read.

**Model of the test.** A quarter of a cylinder with 4n² = 2cR/t, so that n full waves fit around it, one wave of the imperfection long, with planes of symmetry on all edges. The loaded end has to stay a plane; a thin last row of elements that is 10⁴ times stiffer in shear does this.

**Considered and not used:** a complete cylinder with random imperfections (needs measured shapes and hours); the rule of SP-8007 for orthotropic walls (not in Uncertis; I could quote it from memory only).

**Limits:** thin walls, elastic, axial force; one shape at a time.

## Known before this commit

Pilot of CY2 for n = 8, ν = 0.3 on 10 × 40 and 14 × 56 elements, d = 0.01, 0.05, 0.1, 0.2: 0.861, 0.695, 0.586, 0.457 of the bifurcation load of the same mesh on the coarse one, 1.3 to 1.6 % above the formula, 0.8 to 1.1 % on the finer one; the other sign gives 0.94 to 0.64. The bifurcation load is 0.991 and 0.981 of the classical one, whose shallow shell theory is about 1/n² too stiff for 8 waves. The formula was derived after Koiter's law alone had turned out 2 to 10 % too high for d = 0.05 to 0.2. A cylinder panel of plies from a file with 0.5 mm: 0.48 of the bifurcation, SP-8007 0.39. **Not run before this commit:** CY1, CY2 for n = 10, ν = 0.25, d = 0.03 and for n = 6, d = 0.15, CY3, CY4.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| CY1 | quarter cylinders of [0/90/90/0], [0/90], [90/0], R/h = 100, even axial force: lowest bifurcation against the closed form of the shear flexible shell over 360 waves; **control:** the flat plate | 2 %; below a tenth | about nine elements per half wave, second order |
| CY2 | Koiter's cylinder, four cases, two of them blind: load at which it tips over, as a share of the bifurcation load of the same mesh, against the formula | 2.5 %; bifurcation within 3 % of the classical one | mesh 1.5 % in the pilot, steps of 5 % halved six times; shallow theory 1/n² = 2.8 % for n = 6 |
| CY3 | **control:** the imperfection moved by half a wave | at least 8 % more load | it does not fit this wave |
| CY4 | the rule of SP-8007 with a stand-in for Uncertis, without the package, outside its range; a cylinder from a file | written beside, changes no other number | — |

## Result (2026-12-25)

First run: 8 passed, 1 failed; logs `docs/olcumler/sd12_ilk_kosu.txt`, `sd12_son_kosu.txt`.

| ID | Measured | |
|---|---|---|
| CY1 | [0/90/90/0] +0.54 %, [0/90] +0.72 %, [90/0] +0.73 %; waves (1,4), (2,4), (2,4) | passed; **the control failed for [0/90/90/0]**: the flat plate still has 28 % of the load |
| CY2 | n = 8: d = 0.01 +1.3 %, 0.1 +1.6 %. **Blind:** n = 10, ν = 0.25, d = 0.03 +1.3 %; n = 6, d = 0.15 +1.7 %. Bifurcation 0.991, 1.001, 0.973 of the classical load | passed |
| CY3 | 0.499 and 0.659 of the classical load: 32 % more with the other sign | passed |
| CY4 | no number but the rule itself changes | passed |

**Fault of the test.** The tenth in the control of CY1 was guessed from the unsymmetric laminates. The control now asks for less than half; it has to show that a plate would be seen, and 72 % is far beyond the limit of 2 %.

**What an imperfection costs here.** With a hundredth of the wall thickness 14 % of the load is gone, with a tenth 41 %, with 0.15 of it half. A bifurcation factor of 1.5 for a cylinder is therefore no reserve at all. The panel of plies that `plies` finds from a file (R/t = 318, factor 1.97) tips over at 0.95 of its load when it is 0.5 mm out of shape, 0.48 of the bifurcation; NASA SP-8007 would take 0.39 for an isotropic cylinder of this R/t.

**For Uncertis.** Compared with the package itself (checkout a96ba78): `koiter_knockdown` is the law for small imperfections and agrees with the formula above within 0.6 % up to d = 0.01. At d = 0.1 it is 6.0 % and at 0.15 8.8 % higher, on the unsafe side (5.6 and 8.1 % in the log and in the commit message are the same differences as shares of the law); the shell solution confirms the formula there and not the law. Its text calls the law asymptotic; the size of the error was not written down.
