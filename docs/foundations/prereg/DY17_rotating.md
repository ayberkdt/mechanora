# DY17 — structures that turn: whirl, critical speeds, blades, losses in a shaft, unround bearings, spinning bodies in space (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP06 (section 6.1) and the additional package (axes of rotation, momentum). Production code: `solvers/gyroscopic.py`, `fem/rotating.py`, post step `campbell`. Tests: `tests/toporlogy/test_rotating.py`.

## Need

DY1 to DY3 give mass, axes, momentum and the motion of a rigid body, and the rigid part of the motion of a flexible one at rest. Nothing knows that a turning structure has other frequencies than one at rest, that it can fail at a critical speed, or that a satellite which loses energy leaves the axis of its smallest moment (`core/rigid_motion.py` gives the verdict and says that it has no time constant). The program asks in WP06 for a study of feasibility with small models first.

## Method

The equations in the frame that turns, exact for the shape functions: Coriolis term, loss of stiffness, stress stiffness of the static answer to the spin. The matrices follow from the mass of the nodes, m ⊗ 1, for any solid element. A projected quadratic eigenproblem that is widened by residuals through one real factorisation gives the few lowest motions; the number of whirl frequencies below a limit is counted by negative pivots of a real symmetric matrix of twice the size. Critical speeds are eigenvalues of the form of a buckling problem. Bearings that differ by direction are treated by Hill's method on a few modes.

**Considered and not used:** rotor models of beams and discs in the fixed frame (they need a rotor that is round and a mesh of its own; here they are the reference); a Campbell diagram as the way to critical speeds (a search along curves; the eigenproblem is direct); a full time integration of a turning mesh in the fixed frame; following modes over the speed (DY9 does it for real modes; the diagram here is a set of points with the sense of the whirl).

**Limits:** solids, linear, constant rate, first order in the strain of the spin, viscous losses. No fluid, no contact, no gyroscopic terms of parts that turn at another rate. Shells have rotations as unknowns and are refused.

## Known before this commit

`ruff` and `mypy`. The half of the fast tests on the state after DY16 runs in the background. **Not run before this commit:** both modules, the step and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| RO1 | resultants of the load of the spin against mass, centre, inertia; symmetry; a body of random density: tilt with λ = iΩ and turn with λ = 0 are motions; wrong axis refused | 1e-12; 1e-12; 1e-10 | rounding; rounding; one linear solution with a condition number of 1e4 lies between |
| RO2 | nearly rigid body about its three principal axes against the nutation of a rigid one, two stiffnesses | error ratio 10 ± 0.1; extrapolated 1e-6; tilt 1e-7; turn 1e-4 | first order in 1/E; second order left; a double eigenvalue of the translation is split off; a double zero has half the digits, times the ratio of the frequencies |
| RO3 | slender turning beam against the theory with tension (Ritz method, 14 polynomials), Ωt/ω up to 12; motion in the plane; Southwell's line | 0.5 % at rest; 0.3 % for the ratio; ω²(flap) − ω²(lag) = Ω² to 0.5 %; 2 % | shear and the clamped end of a beam 60 long; what is left when that cancels; follows from the equations; the mode changes its form with the rate |
| RO4 | count against all eigenvalues of a structure with 144 unknowns at 39 places and three rates; the eight lowest; refusals | no wrong count; 1e-9; messages | the claim; backward error 1e-13 times a condition number; a number that means nothing must not appear |
| RO5 | overhung disc against the rotor with two degrees of freedom and gyroscopic moment; without the stress stiffness; critical speed; load that turns along | 0.2 %, whirl 0.1 %; at least 5 % wrong; 0.1 %, double, lowest frequency there 0.1 %; 1 % | the disc is 1e5 times stiffer than the shaft, not rigid; the moment comes from there; the same; amplification by 1/(1 − 0.81) |
| RO6 | disc on a shaft with losses: speed at which the whirl grows against ω₀(1 + c/(βk)); damping that stands still | 0.2 %; never grows | as RO5; it takes energy from every whirl |
| RO7 | round rotor on bearings with different directions against two oscillators seen from outside; flat shaft against the monodromy matrix; harmonics | 0.2 %; 1e-6 with 3 harmonics, 1e-7 with 5 | as RO5; terms fall like 1/(2jΩ)² of the coupling |
| RO8 | body in space with losses: sign and size of the growth against the energy lost, from one static solution | sign; 0.1 % for the stiffer body; ∝ β to 1 %, ∝ 1/E to 5 % of ten | the sign is the claim; second order in 1/E; perturbation theory |
| RO9 | thin ring: split of the two waves around against 4nΩ/(n² + 1), n = 2, 3, 4; frequency at rest | 0.5 %; 0.5 % | thickness 1/50 of the radius: 4e-4, and the mesh |
| RO10 | step of a study: metres and millimetres; margin, files; refusal | 1e-7 | rounding |

## Result (2026-12-25)

First run: 7 passed, 3 failed; log `docs/olcumler/dy17_ilk_kosu.txt`. Last run: 10 of 10, `dy17_son_kosu.txt`. No module was changed after the first run; the three failures and one test that proved nothing were mistakes of the tests, listed here.

| ID | Measured | |
|---|---|---|
| RO1 | 1.4e-15 and 3.6e-16; 0; tilt 2.0e-13, turn 1.7e-13, equilibrium 1.7e-14 | passed |
| RO2 | ratios 9.997, 9.998, 10.000; extrapolated 2.1e-9, 5.4e-9, 6.8e-11; tilt 5.3e-11; turn 0 | passed |
| RO3 | at rest −0.013 %; ratios within 5.5e-5 up to Ω√(ρAL⁴/EI) = 12, frequency 13.169 against 13.170; plane 8.9e-4; 1.1932 against 1.1930 | passed |
| RO4 | 0 wrong counts of 39; 1.0e-14 | passed |
| RO5 | whirl speeds 4.5e-7 or better at 0.3, 1 and 2.5 times the first frequency; whirl 4e-11 from ±1; without the stress stiffness 0.18 %, 2.1 % and 15.9 % wrong; critical speed 1.0395306 against 1.0395306; turning load 1.9e-6 | the first run compared the twisting of the shaft, which does not whirl, with the theory of bending |
| RO6 | threshold 2.1e-5, 5.3e-7, 6.8e-7; growth −0.0052 below, +0.0052 above (over ω₀); damping that stands still never makes it grow | the first run looked at the twisting too, which this damper does not feel: its real part is 0 to rounding |
| RO7 | 1.8e-8; with 1, 2, 3, 5 harmonics 3.6e-4, 5.5e-7, 7.9e-9, 7.9e-9 at a slow rate and 2.0e-3, 2.0e-8, 7.9e-9, 7.9e-9 at a fast one (then the tolerance of the time integration) | the first version compared exponents that do not feel the bearings and agreed to 1e-13 with one harmonic; it now compares the others |
| RO8 | about the axis of the **smallest** moment the motion grows (+5.84e-8), about that of the **largest** it dies out (−5.55e-8); against the energy lost 4.6e-5 and 3.9e-6 for the stiffer body; ∝ β and ∝ 1/E | passed |
| RO9 | split 1.59984, 1.19962, 0.94059 against 1.6, 1.2, 0.94118; frequency at rest 0.011 %, −0.010 %, −0.041 % | with 48 elements around the frequency was 2.6 to 3.3 % too high: one curved Q9 element through a thickness of 1/6.5 of its length locks; 96 give 0.2 %, 160 0.01 to 0.04 % |
| RO10 | 3.9e-13; files and refusal | passed |

**Numbers for users.**

* *The stress stiffness of a disc is part of its gyroscopic moment.* In the turning frame the Coriolis term and the softening alone give wrong whirl speeds for every disc that tilts, however stiff it is, because the resistance to tilting comes from the stress of the spin. `stress=False` is there to show this, not to be used.
* *An unround shaft between its two critical speeds grows by 0.18 ω₁ per unit of time* on the bearings of RO7: 17 % of a frequency, not a matter of damping.
* *A body in space has a time constant now.* `core/rigid_motion.spin_verdict` says which axis is safe; `RotatingStructure(...).modes(rate)` gives the rate at which it leaves the unsafe one, from the losses of its own material.

## Added later: the place of a bearing (RO12)

Found with demonstrator D6 of the geometry programme (2026-12-29). A bearing feels the mean motion of the nodes that it is given. The weights kept their centre on the axis, but along the axis it lay where the mean of the nodes lies: in an irregular mesh of a journal from 30 to 50 mm at 43 mm. The critical speed of the rotor changed by 2.5 % between two meshes for this reason alone. `Bearing(…, at=…)` puts the centre of the weights to a place along the axis; without it nothing has changed. RO12: a tilt about this place is not felt (1e-13), and a place that the nodes cannot have is an error. With it the critical speed of D6 changes by 0.1 % between the two meshes.
