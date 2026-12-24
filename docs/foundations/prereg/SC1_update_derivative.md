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
