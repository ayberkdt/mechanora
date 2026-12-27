# M02: a yield stress that depends on the direction, in the analysis of a part

Task M02 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP03_Materials.md`, gate G2. Base commit `8b87218`.

## Need

The audit of 26 December 2026 for M02: J2 with saturation, Chaboche, Hill 1948, Perzyna and Drucker–Prager are there and were compared with NEML where that program has them; coefficients of Hill's law come from three measured yield stresses, and a blind comparison with a printed metal is on record (it failed). An analysis file cannot use a yield stress that depends on the direction. The plan asks for "Hill48/Barlat as data-supported alternatives", "calibratable models" and "rotated stress outputs", tests with "directional coupons", and accepts "closed-form cases 1e-5 stress/tangent".

What it means for a user today: printed and rolled metals yield 5 to 15 % earlier in one direction than in another. The library knows the law, but whoever analyses a part from a file has to leave it out or write Python.

## Method

- **`law: {type: hill, …}`** in analysis files (`configuration/analysis.py`), the law `Hill48` as it is, with straight and saturating hardening. The direction comes in one of three ways: `across` and `between` (yield stresses across the axis and at `angle` degrees from it, for a material that is the same all around its axis, `hill48_from_yields`), `r` (three r-values of a sheet, new `hill48_from_ratios`), or `coefficients`. `yield` is the yield stress along `axis`; `normal` is that of a sheet (default z). New `hill_axes` makes the rotation.
- **A stress on a plane**: `{stress: normal, direction: […]}` and `{stress: shear, direction: […]}` in results and limits, for the layers of a printed part, a glued joint or a weld (`stress_measure`).
- Large strains are refused, as for Chaboche. Plane stress goes through `PlaneStress`, as for every law.
- An example with published yield stresses, `examples/analysis/printed_lug.yaml`.

## Known before this commit

- One strip at 45° to the axis whose ends were kept straight gave a mean stress of 741.25 MPa where a free strip has 741.0; the difference is the shear that such ends hold back. That is why the strips below are held at two points only.
- The example was run twice: plastic strain at the bore 0.0076 built across the pull and 0.0090 along it, 412 cells T6, 9 iterations in ten steps.
- The formula of DY5 was derived here from the flow rule in plane strain; for r = 1 it is the known 2/√3 σ_y ln(b/a), which S04 measured with the same mesh at 0.99 to 1.01.
- Not run before this commit: `test_directional_yield.py`.

## Checks

`tests/toporlogy/test_directional_yield.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| DY1 | r-values given at 0, 45 and 90° come back from the flow rule written from the definition; three yield stresses likewise; the law of the library against that definition for random stresses and axes | 1e-13; axes 1e-14 | algebra of the quadratic form |
| DY2 | Strips along x from a file, the material turned by 0, 25, 45, 70 and 90°, pulled 8 % above their yield stress; sheet and printed metal, plane stress and in space: plastic strain, elongation, r-value | 1e-6 each | the state is the same everywhere and the hardening straight, so only the tolerance of Newton's method is left; the plan asks for 1e-5 |
| DY3 | A quarter of a plate with a hole, r = (1, 1, 1), three equal yield stresses and the coefficients of von Mises, against J2 with the same hardening | displacements 1e-9, plastic strain 1e-8 | the laws are the same then; both are solved to about 1e-10 |
| DY4 | A strip and its material turned together by 90°, loaded unevenly; the same strip with another direction | 1e-9 and 1e-8; more than 1 % different | nothing prefers a direction of space; the direction must matter |
| DY5 | Largest pressure of a tube of an ideal metal in plane strain, normal anisotropy r = 0.4, 1 and 4, against σ_y √(2 (1 + r)/(1 + 2 r)) ln(b/a) | 1 % | S04 met 1 % with these four cells for r = 1 |
| DY6 | Stress on a plane against its definition for random stresses; on a strip from a file with a limit that fails and one that holds | 1e-13 and 1e-7 (the root of a difference); 1e-9 of 100 MPa | algebra of a product; the root of a difference of squares keeps half of the digits |
| DY7 | Eleven mistakes in the law, large strains, a direction where none belongs or is missing; the example | each at its place; more plastic strain when built along the pull | the rules of this file; the metal yields earlier there |

**Falsifiers.** DY2 above 1e-4 at any angle. DY5 off by more than 3 % for r = 0.4 or 4 while r = 1 is right: then the flow through the thickness is wrong. DY4 above 1e-6.

## What the tests can show

DY1 and DY2 show that a file means what it says about directions, in closed forms. DY5 is a part in which the direction changes the answer and the answer is known. No other program was used: neither NEML 1.5.4 nor CalculiX 2.21 is known here to have this yield condition. How well Hill's law describes a real metal is another question; for printed IN625 the blind comparison `SB5b` answered it with a mean error of 23 MPa between the measured directions, and the example says so.

## Not here

Barlat's yield functions: the plan makes them depend on data, and there are none here that ask for more than three numbers. Hill's law with hardening that remembers its direction (backstress). A stiffness that depends on the direction beside a yield stress that does. Large strains, forming and necks. Finding the coefficients from the curves of strips in one fit (`toporlogy calibrate` knows bars of J2 and Chaboche only).

## Result

First run (`docs/olcumler/fd_m02_ilk_kosu.txt`): 38 passed, 2 failed. Both were faults of the tests: a key that the pieces of an outline do not have (DY3), and the place of a wrong r-value, which is `material.law.r.1` and not `material.law.r` (DY7). No limit was missed and none was changed. An older test (NH13 of T02) had `hill` as its example of a law that an analysis file does not know; it has `barlat` now. The full suite then found a fault of the new key `direction`: a result or limit without any known key ended in an exception and not in a problem with its place (`test_wrong_files.py`). It was repaired, and the files with wrong values now contain this law, a stress on a plane, a material card and the file of a calibration, where three more such places came to light.

| ID | Measured | Verdict |
|---|---|---|
| DY1 | within 1e-13 and 1e-14 | met |
| DY2 | plastic strain to all eight printed digits, elongation at most 1.2e-11, r-values to all seven printed digits, at all angles, in the plane and in space | met |
| DY3 | displacements at most 7.9e-16, plastic strain 1.4e-15 | met |
| DY4 | 5.3e-16; the same strip with the axis at 60° instead of 30° has 20 % less plastic strain | met |
| DY5 | 0.9984 for r = 0.4 and r = 1, 1.0000 for r = 4 of the formula | met |
| DY6 | as said | met |
| DY7 | as said; the lug of the example has a plastic strain of 0.0076 at its bore when it was built across the pull and 0.0090 when built along it | met |

**Falsifiers.** None spoke.

**State.** The acceptance of the plan is met: closed forms to better than 1e-5; the laws that NEML has were compared with it before (47 histories, `test_neml_crosscheck.py`); fit and held-out angles are separate in `SB5b`, where Hill's law did not describe the metal well between the measured directions. Barlat stays out until there are data that need it.
