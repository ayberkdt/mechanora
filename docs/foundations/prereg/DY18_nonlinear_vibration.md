# DY18 — vibrations whose frequency depends on their size: harmonic balance, branches, stability, small models of thin parts, sudden loads (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP04 (section 4.2). Production code: `solvers/periodic.py`, `solvers/sudden_load.py`, `fem/cubic_model.py`. Tests: `tests/toporlogy/test_nonlinear_vibration.py`.

## Need

Everything in WP01 to WP05 is linear. A thin panel that vibrates by its own thickness is a third stiffer than at rest, its resonance bends over, two motions exist at one frequency, and a sweep up finds another peak than a sweep down. The repository follows equilibrium paths of large displacements (`solvers/continuation.py`) and has no periodic motion, no stability of one, and no frequency over amplitude. A linear calculation gives no sign when it stops being true.

## Method

Harmonic balance with the force evaluated in time, for any smooth force with a tangent; branches by steps along the tangent with a length relative to the present size; multipliers from the monodromy matrix by Gauss collocation of order six. Free motions of a conservative system are written with cosines, which makes them a family with one parameter that the same method follows. A structure is brought to a few unknowns by its modes and the static answers of second order between them; with the law of St. Venant and Kirchhoff the small model is the polynomial of the mesh, computed, not fitted. Sudden loads: motion in time and bisection, with the energy criterion for one unknown.

**Considered and not used:** fitted polynomials from static solutions of a commercial kind (the exact ones cost less here); normal forms and multiple scales (they are approximations for small motions and serve as checks); a collocation of the motion itself (harmonics converge exponentially for smooth forces); quasi-periodic motions; contact and friction (forces with corners need many harmonics or another method).

**Limits:** small systems (dense algebra); smooth forces; material elastic; thin parts for the static derivatives, because the motion in the plane must be fast against the bending; shapes from the state at rest.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the three modules and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| NV1 | free motions of a hardening spring up to an amplitude of 3 and a softening one up to 0.9 against the elliptic integral, H = 1 to 15 | 1e-9 at H = 15, falling with H, below 3 % at H = 1 | the function is analytic; one harmonic is the usual approximation |
| NV2 | driven spring: twelve motions of the branch against shooting, their multipliers; folds and changes of stability; motion in time just beyond the upper fold | 1e-7, 1e-6; two folds, at the same places; 1e-5 | harmonics above 15; order six with 128 steps; theorem; 400 periods with a damping ratio of 0.05 |
| NV3 | spring without symmetry near a third and half of its frequency and close to it, against the motion in time, all harmonics; two wells: loss of stability at −1 | 1e-6; second and third harmonic above 0.3 of the first; real multiplier below −1 | 200 periods; that is what makes them worth a look; the kind that leads to twice the period |
| NV4 | Mathieu's equation: four sides of six limits of two tongues; losses | stable and unstable where the characteristic values say, 1e-5 beside them; q = 2ζ in the first order | the reference is SciPy's; textbook |
| NV5 | force, stiffness and energy of the small model against the mesh, four element types, large random motions; stiffness against differences; a rotation by 75 degrees | 1e-11; 1e-7; 1e-11 | the polynomial is exact; differences; the strain does not see a rotation |
| NV6 | hinged beam (one sine) against the elliptic integral; clamped solid beam 60 deep long, three modes and six derivatives, amplitudes 0.25, 0.5, 1 depths, against von Kármán's beam with four modes; without derivatives | 1e-8; first frequency 0.5 %, shift of the frequency 1 %; shift more than 1.2 times too large | rounding; shear; motion along the beam has inertia and the depth is finite; what is known as locking of a basis |
| NV7 | shallow arch, small model against all unknowns of the mesh, three sizes | softening, more than 3 % at the largest; difference 2 % of the shift | three modes and six derivatives stand for all others |
| NV8 | two coupled modes near 1 : 3 against shooting; the same far from it | 1e-7; third harmonic over the cube of the first at least three times larger | as NV2; the reason why the ratio of frequencies matters |
| NV9 | clamped beam with 1 % damping under loads that give 0.1, 0.3 and 1 depths linearly | 1 % at 0.1; at 1.0 two folds and a peak above 1.05 of the linear frequency; shift proportional to the square to 15 % | small motions are linear; the question of the program; first order of the shift |
| NV10 | one unknown: energy criterion against motions in time; arch: sudden against static limit; energy of the motion | 1e-6; between 0.5 and 1; 2 % | bisection; a sudden load is worse than a slow one, and the bound for a spring that softens; velocities from differences |
| NV11 | refusals | messages | |

## Result (2026-12-25)

First run: 5 passed, 6 failed; log `docs/olcumler/dy18_ilk_kosu.txt`. Last run: 12 of 12 (NV12 added afterwards), `dy18_son_kosu.txt`. Two defects of modules were repaired; the other failures were set-ups or limits of the checks.

| ID | Measured | |
|---|---|---|
| NV1 | hardening 1.7 % with one harmonic, 1.3e-3, 5.2e-5, 7.2e-8, 3.9e-12 with 3, 5, 9, 15; softening 8.6 %, 1.5 %, 1.3e-3, 8.8e-6, 4.8e-9, and 2.6e-12 with 21 | **missed as registered** for the softening spring (1e-9 at 15): 0.9 lies close to the amplitude 1 where the motion no longer returns, and the harmonics fall more slowly there |
| NV2 | 79 points; state 7.9e-12, multipliers 2.0e-10; folds at the points 31 and 49, changes of stability at the same; upper fold at ω = 1.776 with amplitude 1.725, two per cent beyond it the motion ends at 0.13177, the lower branch says 0.13177 | the first run read a maximum from 64 values in a period (1.7e-4) |
| NV3 | second harmonic 1.08 of the first at ω = 0.523, third harmonic 1.06 of the first at 0.462, a motion of 1.15 at a third of the drive's frequency: harmonics 4.8e-12, 9.0e-8, 1.1e-11; period doubling announced at 1.1723: 1 % above it the motion repeats after one period to 6e-12, 1.5 % below it only after two (1.5e-12, after one 0.17) | the registered frequencies were not those of the resonances, and the first two-well set-up had no motion to follow |
| NV4 | all 24 sides right; stable at ζ = 0.2, unstable at 0.1 for q = 0.3 | passed |
| NV5 | 5e-16, 1e-15, 4e-15; differences 4.6e-10; rotation 3e-18 | stiffness at rest of a curved mesh differed by 2.7e-4 from the model's own, which uses another quadrature; the module takes its own now |
| NV6 | hinged 1.0892, 1.3178, 1.6257 to 9e-9; clamped solid: first frequency −0.063 %, shift +0.39 % to +0.43 % too large, frequency ratio at one depth 1.2571 against 1.2560; without the static derivatives the shift is 2.3 to 2.8 times too large | passed |
| NV7 | 9 against 90 unknowns: 0.99469, 0.97171, 0.93353 against 0.99469, 0.97171, 0.93347 | failed first: the step from one size to the next was too long next to the snap |
| NV8 | 8.8e-11; third harmonic over the cube of the first mode 0.172 near 1 : 3 and 0.0068 far from it, 25 times | passed |
| NV9 | see the table | passed |
| NV10 | energy 0.1367187, motion in time between 0.1367187 and 0.1367188; arch: a sudden load snaps it at 0.788 to 0.790 of the static limit; energy kept to 5.7e-6 | failed first: whether the level was passed was read from the last value, which the event had put on the level itself; the module asks whether the motion was stopped |
| NV11 | refused | passed |
| NV12 (post hoc) | drag beside viscous damping: against shooting 1.5e-6, multipliers 2.1e-5; amplitudes equal those of the same loss in a cycle to 0.07 % | |

**What a linear calculation says of a clamped beam** (plane solid, length 60 depths, 1 % damping, load over the length, amplitudes in the middle in depths):

| Linear peak | Peak | Frequency of the peak over the linear one | Two motions between |
|---:|---:|---:|:---|
| 0.1 | 0.0997 | 1.0027 | nowhere |
| 0.3 | 0.293 | 1.023 | 1.0216 and 1.0240 |
| 1.0 | 0.848 | 1.177 | 1.054 and 1.177 |

Below a tenth of the depth the linear answer is good to 0.3 %. At a depth it finds the peak 15 % below the true frequency, and a sweep down never meets it.

**What follows for users.** Look at the amplitude of a linear result over the thickness of the part before trusting its frequency. For a small model of a thin part take the static derivatives of its modes, always: without them the stiffening is more than twice too large, which looks like a result.
