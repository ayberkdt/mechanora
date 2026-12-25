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
