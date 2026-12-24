# SC1 — the derivative of a material update (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP15-T2 of `docs/advanced_mechanics_materials_research/`, first step of
Sprint C in the implementation program (section 3.1, unified derivative contract). Production code: `core/update_derivative.py`. Tests:
`tests/toporlogy/test_update_derivative.py`.

## Why

A design or a parameter fit that depends on plasticity, creep or damage needs the derivative of the new state with respect to the old one. Until now one law of the library had it
(`J2Plasticity.evaluate_vjp`, in units of the modulus), and two design codes carried private copies of their law in torch. `HistoryProblem` therefore has no gradient at all.

## Method

Each law is written a second time, as equations r(z1; e, z0, θ) = 0 and σ(e, z0, z1, θ) in Mandel components. The converged result of the law is inserted, and the implicit function theorem gives the
derivative with respect to strain e, old state z0 and parameters θ. The partial derivatives are taken by complex steps of 1e-30. The iteration inside a law is not differentiated.

This is not a transcription of the update: the update works with a trial state and one scalar unknown, the equations with the full new state. So they check each other.

| Way | Laws | Accuracy |
|---|---|---|
| equations | 12: J2 (two unit systems), Perzyna, Drucker–Prager, Chaboche, Hill 1948, Norton, Norton–Bailey, creep with plasticity, two viscoelastic laws, damage | rounding |
| tangent | 9 without a state | that of the tangent |
| differences, only if asked for | 8, among them GTN and the four finite-strain laws with memory | about nine digits, no parameters |

A law of a user that is derived from one of the library counts as unknown. Nothing falls back to an approximate derivative by itself: it raises `DerivativeUnavailable`.

**Parameters** are offered where they are single numbers of the law; not offered: the coefficients of Hill's form, tensors, exponents of the clock in Norton–Bailey, activation energies.

**Known before this commit:** nothing was run but ruff, mypy and the list of laws without a state.

## Checks

Sixteen cases of the twelve laws, 60 points each, six steps along random paths that turn and unload. Drucker–Prager also reaches the apex.

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DC1 | the equations vanish at the result of the law, relative to the strain; same stress | 1e-11; 1e-12 | the laws stop their local iteration at 1e-12 to 1e-14 of the yield stress, which is 1e-15 as a strain against 1e-2 |
| DC2 | derivative of the stress by strain against the tangent of the law | 1e-9 | both exact; the tangent formulas subtract numbers of equal size next to the surface, which costs up to three digits |
| DC3 | strain, every state field and every parameter in random directions against fourth-order differences of the law, best of three steps, away from switches | 1e-6 | acceptance of WP15-T2; expected 1e-9 to 1e-7 |
| DC4 | product with the matrix and with its transpose: y·(D x) = (Dᵀ y)·x | 1e-12 of the sum of the absolute terms | rounding of a sum of 1e4 terms |
| DC5 | the table above, law by law; eight laws refuse without `differences=True` | exact | the user has to know what is approximated |
| DC6 | differences against equations for a law that has both, away from the surface | 1e-7 | fourth order with a relative step of 1e-4: 1e-16/1e-4 = 1e-12 from rounding, times the ratio of trial to yield stress and the curvature of the hardening law; two digits of margin |
| DC7 | five wrong equations miss DC1 by a wide margin: flow 1 % too small, no saturation, no recovery, direction from the old backstress, associated flow; one forgotten dependence passes DC1 and DC2 and fails DC3 | at least 1e-5 | negative controls; a million times the limit of DC1 |
| DC8 | `J2Plasticity.evaluate_vjp`, the closed form of the library since November | 1e-10 | independent code for the same derivative |
| DC9 | plane strain is the plane part of 3-D | bits; 1e-14 | same numbers |
| DC10 | 1e-6 of the yield stress above and below the surface: sign and size of the margin, derivative of that side | 1e-6 | the distance itself is 1e-6 of the yield stress |

**Expected difficulties:** Perzyna in the limit of slow loading, where the overstress is a small difference; Drucker–Prager at the apex, where the direction of flow is not defined by the
stress; damage with equal principal strains.

## Not in this slice

Finite-strain laws by equations; GTN by equations; the derivative by temperature; second derivatives; the use in a structure (SC2).

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sc1_ilk_kosu.txt`, at `324f3ab`): 69 passed, 15 failed. DC1, DC2, DC4, DC6, DC9 and DC10 held at once for all laws; the failures were in DC3, DC5, DC7 and DC8.

- **DC3 and DC8, flaw of the checks: states that a law cannot have.** The random changes of the plastic strain had a volume. The creep laws, `J2Plasticity`, the coupled law and the backstress of Chaboche are free of volume by
  construction, and what they answer to a volume is an accident of the algebra. The closed form of November and the new derivative agree for all other changes and differ in that one direction. The checks
  now change such fields without volume, and scalars in proportion to their value.
- **DC3, flaw of the check: division by nothing.** The plastic strain does not depend on the bulk modulus. The error of the differences was divided by that zero. An error now counts against the change of the same output with the strain, times 1e-4.
- **DC3, damage: found after the first two were repaired.** Where the damage does not grow, its old value and the damage that belongs to the old strain are equal, and the law takes the larger one. A change of one of them alone, or of the
  strength alone, is a step onto a switch. These points are left out of DC3; DC11 (added after run 1) goes along the whole path, where both change together.
- **DC7, a hole in DC3, found by the negative control.** After the first repair the planted fault "old backstress treated as a constant" passed: DC3 left out fields whose derivative was zero throughout, and that is just what
  this fault makes of it. The exception is gone, and the fault is seen.
- **DC5:** the list of law classes of the conformance suite does not hold Chaboche, whose state fields depend on the instance.
- **Run 3** (`docs/olcumler/sc1_son_kosu.txt`): 99 passed, 7 s.

| Check | Result |
|---|---|
| DC1 | equations ≤ 1.2e-13 of the strain (damage), the others ≤ 2.6e-14; stress ≤ 3.5e-16 |
| DC2 | ≤ 2.2e-15 |
| DC3 | ≤ 6.7e-10 (Hill, bulk modulus); strain and state ≤ 4.1e-10 |
| DC6 | 5.7e-11 at 56 of 60 points |
| DC7 | 1.9e-3 to 0.18 |
| DC8 | within 1e-10 for changes without volume |
| DC11 | parameters along six steps, products in reverse: ≤ 1.1e-11 for the 15 cases with parameters |

**The equations and the updates were written from different unknowns, and all twelve laws satisfy them to rounding.** That is also a check of the laws, and the first one by a second writing for the seven that were not compared with NEML.

**Cost** (one thread, 64 000 points, all of them flowing or not as in the tests): 11 to 69 µs per point for the first product of a step, 0.5 µs for a second one with stresses only; the law itself takes 1 to 40 µs.
Points where nothing evolves are left out of the expensive part.

**Not in this slice:** as registered. The derivative by differences was tried on one law only.
