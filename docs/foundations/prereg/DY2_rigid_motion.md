# DY2 — rotation of a rigid body: closed form, integrators, stability of a spin (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. Package EK of the structural dynamics program, and the item "Lie-group integration" of WP04. Production code: `core/rigid_motion.py`. Tests: `tests/toporlogy/test_rigid_motion.py`.

## Method

**Closed form.** The free motion of a body with three different moments in Jacobi functions, and its attitude with an elliptic integral of the third kind (Carlson's R_F and R_J from SciPy). The parameter of that integral depends on the moments alone, n = −J₃(J₂ − J₁)/(J₁(J₃ − J₂)), and the differences 2TJ₃ − H² and H² − 2TJ₁ are written as sums of positive terms; next to a steady spin nothing cancels. This is the reference of the integrators and needs no step size.

**Integrators.** Splitting of the kinetic energy into three rotations about single axes, composed symmetrically to orders 2, 4 and 6: explicit, keeps the angular momentum in space to rounding, and the energy only oscillates. For torques that depend on the rate: a Runge–Kutta method on the rotation group of order 4.

**Verdicts.** Growth or nutation about each principal axis; what is left when the body loses energy inside; the small rotations on a circular orbit in the gravity gradient.

**Considered and not used:** the discrete Moser–Veselov method (the same conservation, but an implicit equation in every step and order 2); quaternions (one more representation beside the rotation matrices and vectors that `core.tensor` has); a direct solution of the attitude by quadrature (the elliptic integral is exact).

**Limits:** rigid; losses give a verdict and no time constant; circular orbit, one gravity centre.

## Known before this commit

The module was imported and one motion printed: at t = 0 the attitude is the identity to 2e-16. The first version of the closed form subtracted 2TJ₃ − H² directly; it was replaced before any test because it cancels. **Not run before this commit:** every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DR1 | eight motions (both families, backwards, near the separatrix, oblate, prolate, almost steady, slender): start, Euler's equations and Ṙ = R ω̂ by differences, momentum in space, energy; DOP853 over 60 units of time | 1e-13; 1e-8; 1e-12; 1e-9 | rounding; fourth order differences with h = 1e-3; tolerance 1e-13 of the integrator times its error growth |
| DR2 | steady spins; ω returns after one and three periods; the separatrix ends at the middle axis | 1e-14; 1e-12; 1e-12 | rounding, phase of three periods |
| DR3 | turn about the angular momentum in one period against Montgomery's formula, with the solid angle from an integral over the curve; **control:** without the solid angle | 1e-10; at least 0.05 rad off | periodic trapezoidal rule converges exponentially |
| DR4 | orders 2, 4, 6 and 4; 20 000 steps: energy error late against early, momentum in space; **control:** the Runge–Kutta method drifts | 0.1 and 0.35; factor 1.5; 1e-11; at least 20 times | higher orders reach their slope only at small steps; bounded oscillation; rounding of 1e5 rotations |
| DR5 | torques in time, attitude and rate against DOP853 | order 4 ± 0.35, last error 1e-8 | higher orders reach their slope only at small steps |
| DR6 | growth about the middle axis and nutation about the others from the exact motion; a body with losses, started about its smallest moment | 1e-4 and 1e-8; direction 1e-6, momentum 1e-6, energy never grows | amplitude squared: 1e-6 grown by e^{…} and 1e-5; 200 units of time |
| DR7 | gravity torque on 60 masses at two distances; small rotations on an orbit against the full motion over three orbits; 3000 bodies against the inequalities of DeBra and Delp | 1e-3 with first order; 1e-3; at least 2997 agree | next term of the expansion is size over distance; amplitude 1e-5 against linear theory; bodies on the border |
| DR8 | refusals | — | — |

## Result (2026-12-25)

First run: 13 passed, 4 failed; log `docs/olcumler/dy2_ilk_kosu.txt`. Last run: 17 of 17, `dy2_son_kosu.txt`.

| ID | Measured | |
|---|---|---|
| DR1 | start 1.6e-15, Euler 1.2e-11 at most, Ṙ = R ω̂ 4.8e-9, momentum and energy 6.7e-15, DOP853 4.3e-10 | **missed as registered** next to the separatrix, see below |
| DR2 | on the separatrix the motion ends at the middle axis to 1e-16; period infinite | **missed as registered**, same cause |
| DR3 | Montgomery's angle 8.47, 12.78 and 8.88 rad, difference 5e-15; without the solid angle 0.11, 1.50 and 0.25 rad off | passed |
| DR4 | orders 1.97–1.99, 4.00, 5.97–5.99 and 4.02–4.04; after 20 000 steps the energy error of the splitting is 7.3e-8 as in the first 2 000, momentum in space 4.9e-14; the Runge–Kutta method: energy 2.7e-4 and growing in proportion to time, momentum 8e-5 | control **missed as registered** (factor 9.8, not 20), see below |
| DR5 | orders 4.00–4.06 and 4.00–4.01, last errors 2.8e-13 and 8.7e-12 | passed |
| DR6 | growth 4.4e-8, nutation 9e-12; with losses the body ends 4e-5 rad from its axis of the largest moment, momentum 5e-10, energy H²/2J₃ to 4e-10 | growth **missed as registered** (3.2e-4), see below |
| DR7 | torque 6.9e-4 and 6.9e-5 (first order), small rotations 9.8e-5, 3000 of 3000 bodies agree, 633 of them stable | passed |

**DR1 and DR2: a real defect of the first version.** It used SciPy's `ellipj`, `ellipk` and `ellipkinc`, which take the parameter m. Next to the separatrix 1 − m is 1e-9 and has lost its digits in m: the attitude was off by 2e-7 and its derivative by 1.5e-5, and with 1 − m = 1e-16 `ellipj` returned a rate of 1e84. That is the motion of a body spun about its middle axis, the case for which one asks. The module now carries 1 − m, computed from the state without cancellation, and has its own arithmetic–geometric mean of fifteen lines. The body that I had meant to lie on the separatrix did not (√3 is rounded); the check now uses moments and rates that are exact in binary.

**DR4 and DR6: two limits that I had set wrongly.** A drift in proportion to time is ten times larger over ten times the time, so the control asks for 5 and not 20. Between t = 5 and 6 the decaying solution is still there, e^(−2σt) = 1.7e-4; the growth is now read between 12 and 13, from a start of 1e-9. The limits of the method did not change.

**What follows for users.** For a free body the closed form is both faster and exact; the integrators are for torques. A Runge–Kutta method on the rotation group looks as good as the splitting for a few turns and is not after a thousand.
