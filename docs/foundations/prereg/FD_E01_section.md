# FD_E01 — an airfoil on two springs in a stream: divergence, flutter, gusts

Tasks E01, E02 and E06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** The library had no air that depends on the motion of a structure, and so neither divergence nor flutter.

**Method.** `core/unsteady_airfoil.py` (how the lift lags) and `fem/aeroelastic.py` (structures in a stream), module notes. The functions of Wagner and Küssner are written as integrals of falling exponentials with a positive weight; sums of a few decays with positive weights stand for them in time, so every model is stable and causal. All motions at one speed come from the eigenvalues of the states and are then improved on the equation with the exact function. The number of growing ones is claimed only where Rouché's condition holds on the imaginary axis. The class takes any number of motions, so wings use it too (FD_E05).

**Sources.** Theodorsen, Wagner, Küssner, Sears, Jones, Roger: from memory, not read (in the bibliography as such). The integrals are derived in the module notes. The references of the tests are in `tests/toporlogy/_aero_references.py`: the integral equation of the vorticity on a moving plate and its wake, solved with 200 and 400 points and extrapolated, gives the forces without any of these functions.

**Known before this commit.** Nothing of the two modules was run but the import, except that the ends of the decay rates were found beforehand by an own script (errors 1.3 % to 1e-5 for 2 to 16 terms, 6 % to 4e-4 for the gust). The reference alone was run: it agrees with Theodorsen's formula typed by hand to 3e-6, and it gave the flutter points of the three sections (2.1839, 2.9267 and the third), which are below divergence. For the first one Hodges and Pierce print 2.165 with an approximation of C(k), from memory.

| ID | Check | Limit | Reason |
|---|---|---|---|
| SE1 | divergence for 50 random sections, steady and unsteady flow; the plunge that goes with it; none for an axis before the quarter chord | 1e-9 | the plan's 1e-6, closed form |
| SE2 | steady flow: all eigenvalues at five speeds against the written determinant; density towards 0; speed towards 0 with the mass of the air | 1e-9; 1e-10; 1e-6 | closed form, the plan's 1e-6 |
| SE3 | C and S against Hankel functions; Wagner and Küssner against a numerical inverse transform; limits | 1e-12; 1e-4, 2e-3 | the transform of Küssner's function converges slowly |
| SE4 | sums of 2, 4, 8, 16 decays: error, positive weights, sums ½ and 1; not worse than Jones with 2 | 1e-3 with 8, 1e-4 with 16 (gust 1e-3) | known beforehand |
| SE5 | forces against the integral equation, three axes, four frequencies | 1e-4 | the reference is good to 3e-6 |
| SE6 | flutter of three sections: speed and frequency against the reduced frequency with the forces of the integral equation; residual; damping on both sides; numbers in the bracket | 1e-4; 1e-12; sign | the plan asks for 3 % and 1e-6 |
| SE7 | flutter speed with 2 to 16 decays: the reported one; the one of the states alone | 1e-9; 1e-3 with 8 | the exact function decides |
| SE8 | how many motions grow, 40 random sections at three speeds, against the turn of the exact determinant | no wrong one among those that are claimed; at most 6 not claimed | Rouché's condition |
| SE9 | steady flow: flutter that begins and ends, then divergence, from the discriminant; the text names the speeds looked at | 1e-6 | closed form; a double root moves as the square root of rounding |
| SE10 | plunge and pitch cross in frequency; each branch is one motion and one of the list | 1e-9 | identity of the branches |
| SE11 | airfoil that is held: lift after a sudden turn and in a sharp gust, place where the lift acts | 1e-3; 3e-3; 1e-6 | errors of 16 decays with a margin |
| SE12 | single gust below the flutter speed: time against the exact functions over frequencies; half the step; energy | 0.5 %; 1e-4; 1e-3 | the plan's 3 % |
| SE13 | no air: energy; with dampers | 1e-10; 1e-4 | exact steps; trapezoidal rule of the ledger |
| SE14 | load of a gust of 25 chords on an airfoil that may only rise, three masses, beside 0.88 μ/(5.3 + μ) | 5 % | a published fit, from memory |
| SE15 | spectra: total; Dryden's turbulence against Lyapunov's equation | 2e-3; 1 % | definitions; error of the decays |
| SE16 | refusals; a fit with common decays | as said; 0.05 of forces of about 10 | no silent answers |

**Falsifiers.** SE8: one wrong count that was claimed. SE5: a sign.

**What the tests can show.** That the linear theory is solved. Not that a wing flutters at this speed: thickness, separation, compressibility and the third dimension are not there, and no wind-tunnel test is compared.

**Not here.** Wings (FD_E03 to FD_E05), control surfaces, stall flutter, analysis files.
