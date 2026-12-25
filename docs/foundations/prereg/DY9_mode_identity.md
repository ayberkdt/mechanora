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

## Result

*(after the first run)*
