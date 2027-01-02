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

## Result

Runs: `docs/olcumler/fd_e01_ilk_kosu.txt` (first), then the corrections below. First run: 12 passed, 6 failed. No limit was changed.

**What the first run corrected in the code.** The weights of Wagner's and Küssner's integrals were not a number at very large x, where the library function for the Bessel functions gives up (SE3, SE4, SE11). With two decays the edge of flutter lay outside the bracket that the states had given, and the exact point was thrown away (SE7): the number of growing motions is counted from the improved eigenvalues now, and is not claimed where the states have another number. The fit with common decays let two nearly equal terms grow against each other, up to 27 between the points with eight decays; the terms are held down now.

**Faults of the tests.** SE3: the rectangle rule instead of the trapezoidal one in the reference (the difference was exactly 1.59e-5 τ). SE10: plunge and pitch of the chosen section do not cross; another one was taken. SE11: the springs that hold the airfoil gave way a little, 3e-6 in the place of the lift; they are a hundred times stiffer now.

**A limit that is missed (SE16).** A fit with three decays is 0.38 off for forces of about 14, limit 0.05. Three decays cannot do better. With the six rates of Wagner's function and ten frequencies it is 6.3e-4 of the largest force (SE17, added afterwards, not blind).

| ID | Measured | Verdict |
|---|---|---|
| SE1 | 2.2e-16 | met |
| SE2 | 7e-16; 7e-15; 7e-16 | met |
| SE3 | 7e-16; Wagner 6.2e-7, Küssner 2.2e-5 | met after the corrections |
| SE4 | 1.26, 0.27, 0.034, 0.0010 % with 2, 4, 8, 16 decays (gust 6.3, 2.3, 0.52, 0.036 %); Jones 1.45 % | met |
| SE5 | 2.9e-6 | met |
| SE6 | speed 4.2e-7, 9.5e-8, 4.3e-7; frequency 3.2e-7; residual 2e-16; margin of the count at most 0.02; 2.1839 for the printed 2.165 | met |
| SE7 | reported speed the same to 1e-15 with 2 to 16 decays; of the states alone −0.74, −0.019, +0.027, +0.0005 % | met after the correction |
| SE8 | 120 counts, none wrong, none not claimed (0, 1, 2 and 3 growing) | met |
| SE9 | begins 1.52840, ends 3.26031, divergence 3.90814 | met |
| SE10 | the same to 2e-16 | met after the correction of the test |
| SE11 | 4.9e-6; 1.4e-4; 3e-8 | met after the corrections |
| SE12 | 0.037 %; step 8e-6; energy 8.5e-6; with four decays 2.9 % | met |
| SE13 | 2.1e-13; 2.5e-8 | met |
| SE14 | 0.567, 0.744, 0.835 for 0.575, 0.748, 0.836 | met, 1.5 % at most |
| SE15 | 4e-5; 0.065 % | met |
| SE16 | as said; the fit 0.38 | met; missed |
| SE17 | 6.3e-4; flutter speed 0.013 % | met |

**Falsifiers.** None spoke.

**State of E01, E02 and E06.** The criteria of the plan are met: divergence and roots 2e-16 (1e-6), residual 2e-16 (1e-6), flutter within 5e-7 of an independent solution (3 %), time against frequency 0.04 % (3 %). NOT VERIFIED: any wind-tunnel test; the printed numbers of Hodges and Pierce and of Pratt and Walker are from memory.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_aeroelastic_section.py::test_se16_a_fit_with_three_decays` | check corrected | `test_aeroelastic_section.py::test_se17_a_fit_with_six_decays` |
<!-- /vv_kapanan -->
