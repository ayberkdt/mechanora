# FD_L06 — laminates that are heated or cold and vibrate

Task L06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** A panel between supports that do not give way is pressed when it gets warm and stretched when it gets cold. That changes its natural frequencies, down to zero where it buckles. The laminated shell knew heat, vibration and buckling, each for itself.

**What was there.** `LaminatedShell` (statics with temperature, modes, buckling, forms of a mode for derivatives), `FrequencyRatio` and `BucklingRatio` with derivatives by angles and thicknesses (SD1, SD2), layered thin solid cells (FD_L02), `modes_under` for solids (FD_T05). None of it is written again.

**Method.** `LaminatedShell.modes(N=…)`: K + K_g(N) with the membrane forces of a solved state, a shift below the spectrum where the shell has buckled, and then a negative ω. `FrequencyRatio(under=[cases])` takes the state of its load cases, their temperatures included; the derivative goes through the forms of the modes and through the state. Below a quarter of the required f² the ratio goes on as a straight line, so that an optimizer finds its way back from a buckled design. In files: `{type: frequency, f_min: 60, under: [cold]}`.

**Sources.** Laminate theory, Timoshenko's strip of two metals (1925) and the supported plate under edge forces are textbook, from memory; the laminate theory of the tests is written out there again, without the library.

**Known before this commit.** Nothing of the new code was run but the import and the type checker.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LP1 | free unsymmetric laminates cooled by 100 degrees, crooked facets: strains and curvatures of laminate theory; two metals | 1e-6 | the exact solution is a constant strain |
| LP2 | supported cross-ply plate whose edges do not move, 0, 1/2, 9/10 and −1 of the critical heat: four frequencies on 24 × 24 facets; refinement | 2 %; 0.35 of the error | second order; thin plate, no shear in the closed form |
| LP3 | the lowest frequency where the shell buckles, just behind and far behind; residual of the modes | 1e-3; sign, 2e-4; 1e-6 | the same matrices |
| LP4 | derivatives by an angle and two thicknesses, two zones, curved and crooked, pressure and two temperatures, one of them behind buckling | 1e-5 | the plan's limit |
| LP5 | clamped plate of four plies, thin solid cells against the shell, cold and at half the critical heat | 2 % | two theories, two element families |
| LP6 | energy of the shell against that of its plies; membrane force through the border of two lay-ups | 1e-9; 2 % | identity; forces in the mean of a row of facets |
| LP7 | the same from a file, and an unknown case | as said | a file that works |
| LP8 | lightest panel with 60 per second, cold and heated | hot one more than 5 % heavier, frequency within 3 | the heat has to show |

**Falsifiers.** LP5: a difference that comes with the heat. LP4: any derivative that is off behind buckling only.

**What the tests can show.** That linear vibration about a flat heated state is solved. A real panel is not flat: with a deviation of half its thickness its frequency does not go to zero at the critical heat but turns up again.

**Not here.** The bent shape of a heated panel as the state of its vibration, damage in the plies, flutter of the heated panel.

## Added after the first run

LP5 compared a shell of 24 × 24 facets with 16 × 16 solid cells, and the difference is that of the meshes. LP9 was added when the numbers for finer meshes had been seen, so it is **not blind**.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LP9 | the plate of LP5 on two meshes of each kind, extrapolated for their second order: calm, pressed | 0.5 %; 1 % | what is left is the difference of the two theories |

## Result

Runs: `docs/olcumler/fd_l06_ilk_kosu.txt` (first), then the corrections below. In the first run LP1 passed and the others stopped at a sign. No limit was changed.

**Faults of the tests.** These plies get longer along their fibres in the cold (−5.5e-6 per degree), and a cross-ply plate of them is pressed when it is cooled, not when it is heated; the tests had the usual sign. LP6 forgot the energy of the plies that hold each other back when the temperature changes, 3 % here. LP7 took the example with edges that move in the plane, where cold presses nothing. In the code: a file could not have two entries of the same response; one that is taken under load cases has its own name now.

**A limit that is missed (LP5).** 16 × 16 solid cells and 24 × 24 facets are 3.7 % apart, and 5.6 % when they are pressed (limit 2 %). It is the error of the meshes: with 24 of both the first frequencies are 1126.6 and 1124.9, and the limits of two meshes each agree to 0.17 %, pressed 0.65 % (LP9, not blind).

| ID | Measured | Verdict |
|---|---|---|
| LP1 | 6e-11 and 3e-12; two metals 3e-12 | met |
| LP2 | 0.67, 0.80, 0.97, 0.57 % at 0, 1/2, 9/10 and −1 of the critical change; 0.19 to 0.22 of the error on half the facets | met after the correction of the test |
| LP3 | factor 6.715 for −6.648 degrees in the closed form (1.0 % mesh); 5.8e-7 of the first frequency there, negative behind; residual 2e-11 | met after the correction of the test |
| LP4 | 6e-11, 3e-11, 3e-11 | met |
| LP5 | 3.7 and 5.6 % | missed |
| LP6 | 2e-16; 4000 N/mm in every row of facets | met after the correction of the test |
| LP7 | 100.5 for 99.8 per second; as said | met after the correction of the test |
| LP8 | the cooled panel needs 4.2 times the mass; 60.0 per second | met |
| LP9 | 0.17 %; 0.65 % | met |

**Falsifiers.** None spoke: the difference of LP5 grows with the pressing because the lowest frequencies fall, and goes with the meshes.

**State of L06.** The criteria of the plan are met: energy 2e-16, convergence of second order, derivatives to 6e-11 (1e-5). The modes take the state that the statics found. NOT VERIFIED: a measured frequency of a heated panel.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_heated_laminates.py::test_lp5_layered_solid` | check corrected | `test_heated_laminates.py::test_lp9_layered_solid_in_the_limit` |
<!-- /vv_kapanan -->
