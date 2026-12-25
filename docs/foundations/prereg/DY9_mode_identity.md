# DY9 — which mode is it: comparisons, crossing and veering, following, a frequency that belongs to a motion (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP01 of the structural dynamics program (complex, coordinate and subspace MAC, crossing, veering, switching, correspondence), findings F2 and F6 of the audit. Production code: `solvers/mode_identity.py`, `solvers/eigen.py:mac` (complex vectors), `optimization/mode_tracking.py:subspace_angle`, `optimization/dynamics.py:TrackedFrequency` with the response `tracked_frequency`. Tests: `tests/toporlogy/test_mode_identity.py`.

## Need

**F6.** `Eigenvalue(k)` and `Frequency(k)` belong to a place in a sorted list. An optimiser moves frequencies through each other; the response then belongs to another motion, and its derivative jumps. "Raise the frequency of the motion that couples with the control loop" cannot be asked. **F2.** `mode_tracking.subspace_angle` finds an angle from its cosine and cannot see one below 1e-8.

## Method

MAC for complex vectors, for spans and over the coordinates; the veering index of du Bois, Adhikari and Lieven; following along a parameter by the best total MAC with groups taken as spans and steps halved until every successor is clear.

**A frequency that belongs to a motion.** With s = M₀r from the first design and t_i = sᵀφ_i over the lowest n modes, λ_r = Σλ_it_i²/Σt_i². It is a function of the spectral projection, and in its derivative the divisions by λ_i − λ_j among the n modes cancel; the formula is derived in the module notes of `optimization/dynamics.py`. What is left needs one solution on the complement for each mode (DY6), with the factor that exists. At a crossing the function has a derivative where the sorted eigenvalue has a kink.

**Considered and not used:** choosing the mode of the largest MAC in each step (jumps when two modes share the motion); weights MAC^q (need the divisions by λ_i − λ_j); following in small steps along the path of the optimiser (its steps are not small).

**Limits:** the n modes end somewhere, and a motion that leaves them is refused; the motion is that of the first design unless a vector is given; `unclear` pairs are reported and not solved; the dependence factor counts the turning among the modes that are given.

## Known before this commit

`ruff` and `mypy`. **Not run before this commit:** the new functions and every test below. The derivation was done by hand.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DI1 | MAC and span MAC under phase, scale and turning, nested spans 1 and 1/3; F2: an angle of 1e-12 found; **control:** single MACs of a turned basis; a soft spot of a beam found by the coordinates of its slopes | 1e-12; 1e-3 of the angle; at most 0.9; lowest at most 0.9, median at least 0.95 | rounding with a condition of 10; rounding 1e-16 over 1e-12 |
| DI2 | two masses on springs: index at least 0.99 within 0.03 of equal masses, at most 0.05 at both ends, κ in closed form; without coupling it is zero | as stated; 1e-12; exact | published behaviour; rounding |
| DI3 | six curves that cross, hidden by a rotation, from nine values: every curve and every crossing; two that veer; an exchange within 1e-7; **control:** the sorted lists are off by 0.5 at least | 1e-9; exact | rounding of values up to 50 |
| DI4 | bar in space whose two bending frequencies cross: derivative of the tracked frequency against differences on both sides and at the crossing, place 1 before and 2 after; slopes of the first frequency differ by 30 % at least; general direction in all moduli and densities | 1e-6 | fourth order differences with 1e-4 |
| DI5 | study in space, second bending motion by number and by shape, 25 steps: a measurement; by shape it rises by 10 % at least and stays the largest part of the motion | — | — |
| DI6 | complex modes followed through a change of a damper; refusals | MAC at least 0.9 | the definition of a clear pair |

`test_mode_tracking.py` (MT1-MT6), `test_eigen.py` and `test_modal.py` must still pass with their old limits.

## Result (2026-12-25)

First run: 4 passed, 2 failed; log `docs/olcumler/dy9_ilk_kosu.txt`. Last run: 6 of 6, `dy9_son_kosu.txt`. **The definition of the tracked frequency was replaced after its measurement in DI5.**

| ID | Measured | |
|---|---|---|
| DI1 | phase 1.2e-15, turned span 2.8e-14, nested 1 and 1/3, angle 1e-12 to 7e-6 of itself (F2 repaired); worst single MAC of a turned basis 0.09 | the check of the coordinates was changed, see below |
| DI2 | index 0.9996 at equal masses, 0.0008 and 0.0099 at the ends, κ = ∓λ/4 in closed form; zero without the coupling | passed |
| DI3 | curves 1.5e-14; all six crossings from 101 values; the pair with a gap of 0.1 veers, eleven values instead of five | **missed as registered**: nine values show four of the six crossings |
| DI4 | final definition: 2.1e-9 at five places, the crossing included, 2.5e-10 in a general direction; the first frequency has the slopes −0.0017 and −0.0048 there. Registered definition: 1.7e-9 and 1.3e-9 | passed |
| DI5 | see below | measurement |
| DI6 | smallest MAC 0.9999; all refused | passed |

**DI5: the registered definition is differentiable and useless.** λ_r = Σλ_it_i²/Σt_i² is an arithmetic mean over a window of modes. An optimiser raises it by moving the motion into fast modes or out of the window, and leaves a slow remainder that hardly counts. With t_i = (M₀r)ᵀφ_i the motion of the void counted as well. In a bar of 144 elements the value fell from 0.0139 to 0.0050 and rose again; with 12 modes in the window it ended at a fifth of its best value, with a quarter of the motion left in the window. The derivative was right all the time.

The harmonic mean over all modes has none of this: 1/λ_r = Σ_i MAC_i/λ_i = rᵀMK⁻¹Mr / rᵀMr. It counts the slow part most, has no window, needs one static solution in place of an eigenvalue solution, and its derivative needs nothing more. This is Rayleigh's quotient with the deflection under the body's own inertia load; the identity with the sum over all modes is checked to 1e-3 in DI4. `tracked_frequency` is this now.

**The same bar, 60 steps for the lowest frequency** (grey designs of half the volume, and the same as 0/1 designs):

| Objective | Steps | Swing of f₁ in the second half | f₁ grey | f₁ as 0/1 |
|---|---:|---:|---:|---:|
| first frequency by number | 60 | 63 % | 0.01360 | 0.01199 |
| aggregate of four (KS) | 60 | 87 % | 0.01168 | 0.01225 |
| first bending motion | 36, stopped by itself | 0.2 % | 0.01779 | 0.01225 |

The grey values suggest a gain of 31 % and more. The 0/1 designs say what it is worth: nothing against the aggregate, 2 % against the number. What the motion brings is a smooth way to the same design, in fewer steps and without eigenvalue solutions. This is one small example.

**DI1.** Soft elements change the modes everywhere, so the median of the coordinate MAC was 0.93 and not 0.95 as I had guessed. The check is now one of the definition, one disagreeing coordinate among thirty, and the beam with the soft spot stays as a measurement: the lowest values lie at 10 to 12 beside the soft elements between 12 and 14.

**DI3.** Two curves that cross twice within one step are back in their places. Nobody who looks at the two ends can see it. The docstring of `crossings` says so.

**What follows for users.** Ask for a frequency by its number when a launcher forbids everything below 40 Hz; use the aggregate then. Ask for a motion when a motion matters. A derivative that agrees with differences does not make a formulation good.
