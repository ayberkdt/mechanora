# FD_V08 — six demonstrators

Task V08 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G6). The numbers of the parts, the targets with their limits and reasons, what is assumed and what stays open are in the files `examples/demonstrators/*.yaml`. They were committed with this text before any of the six had been run; their digest is in every report, and a test compares the two.

**Need.** Every slice so far showed one method on a problem made for it. Whether the methods work together on one part, in the order in which an engineer needs them, had not been shown.

**What was there.** All the methods. Nothing here is a new one: where a stage failed for want of something in the library, that is to be said and repaired there, not in the script.

**Method.** One script and one file for each part. The script goes through its stages and puts every number under a name with its origin: this library, a closed form, another program. A target compares two of them or one with a limit. A number that is missing makes its target NOT VERIFIED, never PASS (`examples/demonstrators/common.py`).

| | Part | Stages | From outside |
|---|---|---|---|
| A | support of an instrument box | static, modes, reduced model, random and shock, damage, lighter wall | CalculiX for static and modes; Miles; sum of shock spectra |
| B | tailored composite wing | sections, steady air, divergence, flutter, gust, plies against a balanced wing | PanelAero; closed forms |
| C | sandwich strip | layer by layer in bending, shear, wrinkling, heat, vibration, sound | closed forms; CalculiX |
| D | shaft with a disc | whirl, heat, warm shaft, spin and heat of the disc, relaxation | rigid disc on a shaft; CalculiX with Coriolis forces; closed forms |
| E | bolted plates | tightened, pulled apart, let go, pushed aside | springs in series; CalculiX with contact |
| F | lightest bracket | optimization, drawing, halved meshes, correction, stiffest rival | CalculiX on the mesh of the drawing |

**Sources.** Those of the slices that are used; no new ones.

**Known before this commit.** The methods are known from their slices. Of the parts themselves: the mesh of D and its number of cells; that CalculiX takes contact between bodies of revolution (a press fit, 0.1 % beside the closed form); of E the upper plate pushed aside on a coarse mesh by 0.2 mm, where both faces slid and the side force was 2.7 % below twice friction times preload, and by 1.3 mm, where the shank touched; of F ten iterations, in which all limits could be met at a third of the area. A, B and C had been written and not run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| A1 to F10 | the targets of the six files at the full size | as in the files | as in the files |
| VD1 | a target whose number is missing, not finite, beside a limit with an error of its own, against zero | NOT VERIFIED, FAIL or PASS as described | the report must not flatter |
| VD2 | the digest of each file is the one in the stored reports | equal | targets are not moved after the run |
| VD3 | the reduced size in other environments (Python 3.11 with SciPy 1.12, with NumPy 1.26) against the stored report of the reduced size | same verdicts; numbers without a search 1e-6, of designs 5 % | rounding; an optimizer may go another way |

## Added after the first run, before its own first run

| ID | Check | Limit | Reason |
|---|---|---|---|
| E14 | tension of the bolt after the pull was let go, in CalculiX | 2 % | E7 was missed: friction, or our contact? |
| E15 | the joint without friction in CalculiX with its contact between surfaces; **not** before its first run: added to explain E9 | 1 % | the two had been seen to differ by 1.4 % on the coarse and 0.8 % on the fine mesh |
| VD4 | a bearing on nodes that are not spread evenly around the axis does not feel the turning, and the body keeps two free motions; critical speed beside that with all nodes (`test_rotating.py`, RO11) | 1e-13; 2 % | in D the plain mean of an irregular mesh lay beside the axis and was taken for a support |
| VD6 | base motion of a part with a face that moves rigidly with a mass at a point: all modes against the whole matrices (`test_base_motion.py`, BM10) | 1e-9 | in A the box stood still beside its base; A7 had compared 0 with 0 and passed, which the report does not allow any more (VD1) |
| VD7 | a joint with friction 0.1, on which Newton's method goes round, has a state in balance within the cone of friction; two blocks solved with the slower method that takes over then and without it (`test_touching.py`, TF11) | 1e-9; 1e-8 | in E the states with friction 0.1 and 0.2 were refused |
| VD8 | the factors that correct a stress on the part may rise and never fall (`test_limit_states_of_a_design.py`, LS12) | 1e-12 | in F the notches came back every second round, and the round that held was luck: with other versions of NumPy and SciPy it was another one, or none |
| VD5 | a bolted joint with friction whose pull is let go again has a state in balance (`test_connections.py`, BJ12) | 1e-8 | in E the contact was refused: only the loads said what counts as small, and they had come back to nothing |

## Changed after the first run

The files of C and D are as they were committed. Three others had to change; what changed is written in them.

- **A**: CalculiX is handed no bodies at points, so A3 compares the sheet without its box.
- **B**: the gust is on the same plies without sweep. The library has gusts only for strips that all meet one at once. This wing gives way at a lower speed than the one it was designed for; at first it was flown at 24 m/s, where it flutters, and B12 was missed by 25 %. Now it flies at 0.8 of its own critical speed.
- **B**, later: the push is now an impulse across the tip. The one before was 0.001 in every mode, whose signs are those of the eigenvalue solver, so that another version of SciPy pushed another way.
- **F**, later: six rounds in place of four, and factors that do not fall (VD8).
- **F**: the part itself. The first bracket was loaded along its right edge, which the design left grey, and the drawing had no face for the load. Now a second hole with a ring of metal takes it. Buckling is asked of the finished part only, and the limit on the compliance is 45, not 100.

No limit was changed, and no target was taken out.

## Falsifiers

A target that is met on the reduced size and missed on the full one. A number of another program that moves away as the mesh gets finer.

## Not here

Measurements of any of the six parts. None was built. No target says that a part may be used.

## Result

Runs: `docs/olcumler/fd_v08_ilk_kosu.txt`; reports of the full size: [demonstrators](../../foundation_plan/demos/README.md).

| | Targets | Met | Missed | What was missed |
|---|---|---|---|---|
| A | 13 | 13 | | |
| B | 14 | 12 | B3, B6 | the balanced plies have 0.55 of the bending-twist coupling of the tailored ones, 0.5 were allowed; the lowest critical speed changes by 6.4 % from the coarser meshes to these, 5 % were allowed |
| C | 11 | 11 | | |
| D | 13 | 12 | D4 | the backward tilting is 8.4 % below the formula by hand, 5 % were allowed |
| E | 15 | 12 | E7, E9, E11 | after the pull was let go the bolt has 4.3 % less tension, 2 % were allowed; displacements in CalculiX differ by 5.5 %, 3 % were allowed; the shortening in space is 5.4 % smaller than that of the body of revolution, 2 % were allowed |
| F | 11 | 10 | F4 | the last design misses the conditions of an optimum by 19 %, 2 % were allowed |

| ID | Measured | Verdict |
|---|---|---|
| VD1 | as said, after a zero beside a zero had passed | met after the correction |
| VD2 | equal | met |
| VD3 | Python 3.11 with NumPy 1.26 in another installation: every digit the same. Python 3.13 with NumPy 2.5 and SciPy 1.18: A to E within 1.1e-8, their verdicts the same; F ends at another design, its worst value on the part is 0.857 beside 0.926 | met for A to E, **missed for F** with other versions |
| VD4 | turning felt 4e-17 (plain mean 0.23 beside the axis); critical speed 0.27 % beside that with all nodes | met (later) |
| VD5 | in balance to 1.4e-14 | met (later) |
| VD6 | 1.8e-10 | met (later) |
| VD7 | cone of friction 1.1e-12, first run 9.2e-9; the same state with and without the slower method to 9.2e-14 | met after the correction |
| VD8 | equal to all digits | met (later) |

**What the missed ones say.**

- B3: plies of +45 and -45 degrees at different heights couple bending and twist too. The expectation was wrong, not the wing.
- B6: the speed is not yet free of the mesh. The step to a still finer one is expected to be smaller, and was not taken.
- D4: the formula clamps the shaft at the face of the disc. In the solid the shaft gives way inside the disc, too. CalculiX has the same four frequencies to 0.03 % on the same mesh, so it is the formula.
- E7: friction between the plates and under the head holds on to a part of the way. CalculiX comes to 17.17 kN, ours to 17.22 kN of the 18 kN (E14); without friction nothing is lost. The expectation was wrong.
- E9: 4.2 % on the coarse and 5.5 % on the fine mesh. With friction the contact between surfaces of the other program stops, and only its older one of nodes on surfaces gets through. Without friction the better one runs, and there the two come closer with the mesh, 1.4 and 0.8 % (E15). The tension of the bolt agrees to 0.4 % in all states with friction.
- E11: the cells in space are five times as long. On a body of revolution with such cells the shortening is 0.04363 mm, 1.1 % from the 0.04316 mm in space.
- F4: every limit holds on the part, but the run ended by its count of iterations. It is a good bracket, not the lightest one.

**What the demonstrators found in the library**, all of it repaired before the numbers above, each with a test of its own:

1. A bolted joint with friction whose loads had come back to nothing was refused (E; VD5).
2. With friction 0.1 or 0.2 the choice of nodes that stick and slide went round in a circle, and the joint was refused (E; VD7).
3. A bearing on an irregular mesh held the turning of the shaft (D; VD4).
4. The base motion of a part with a rigid face left the face where it was: the stress of the sheet and the motion of the box were wrong without a word (A; VD6). It was found because the first report compared 0 with 0.
5. The rounds that correct a stress on the finished part forgot at once what they had corrected. The notch came back in every second round, and which round held was luck: of three runs, on two sizes and with two sets of versions, four rounds were enough in one. Now a factor does not fall any more, and in all four runs a part holds after three or four corrections (F; VD8).

Two gaps were found and stay open: no gust on a wing whose strips do not meet it at once, and no bodies at points in the files for CalculiX.

**Falsifiers.** One spoke: E9 moves away from CalculiX as the mesh gets finer. What was found about it stands above; a contact between surfaces with friction in another program is still to be compared. No target is met on the reduced size and missed on the full one.

**Another environment.** The first try with Python 3.13 had five of the six against it. In B the push was 0.001 in every mode, and the signs of modes are those of the eigenvalue solver: the script was wrong. In C, D and E numbers that are errors themselves, 1e-9 and the like, were held against each other as if they were results; the test now compares their verdicts, and everything else as registered. F is different: its run ends by its count of iterations, and what it has then follows the rounding errors. With other versions the second part has 1.62 times the allowed stress in place of 1.14, and five rounds are needed in place of four. The part that holds has the same area to 0.7 % and the same verdicts, but the 5 % that were registered are missed, and the test says so (xfail with other versions than those of the report).

**State of V08.** The criterion of the plan is met: six demonstrators on frozen numbers, each with numbers from outside, targets met or missed as written, and the fields that are not there named. Simulation only: nothing was built or measured, no data were held back because there are none, and no part may be used on the strength of this.

## Addition, 1 January 2027: A and F again

A consists of thin solid cells. Their shear across the wall is now taken at the height of the point and not in the middle of the cell (`FD_C04_thin_cells.md`), which counts in its bend: the first frequency is 217.9 Hz for 216.6, the second 861 for 844, and since the spectrum falls from 800 Hz on, the box feels 12.4 g along y for 15.8. All 13 targets are met as before.

F solves its subproblems to the end now and was run with Python 3.13, NumPy 2.5 and SciPy 1.17, the versions of its kept report from now on.

| F | Kept until now (Python 3.11) | The same code, Python 3.13 | Subproblems finished, Python 3.13 |
|---|---|---|---|
| full: area of the rounds | 0.173, 0.180, 0.181, **0.182** | 0.173, 0.181, 0.181, 0.182, **0.193** | 0.173, 0.181, 0.181, 0.182, **0.196** |
| full: worst value on the part | 0.90 | 0.91 | 0.87 |
| full: narrowest gap (F9, at least 1.0 mm) | 1.02 | 0.83, missed | 0.28, missed |
| reduced: area, worst value | 0.202, 0.93 | 0.201, 0.86 | 0.208, 1.02 |

The first three corrections give the same areas in all three columns. Whether the third one holds or a fourth is needed is decided by where the last notch lies, and that follows the rounding errors, as was said above. So F4 stays missed and F9 is missed too: the width of a gap was never asked of the design. The lightest part that holds is not what such a run finds; it finds one that holds.
